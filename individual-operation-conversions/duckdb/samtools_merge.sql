-- Native merge reference order: first dictionary, then new names from later inputs.
CREATE OR REPLACE TEMP TABLE _merge_references AS
WITH references_in AS (
    SELECT *,1 AS source FROM sam1_references
    UNION ALL SELECT *,2 FROM sam2_references
), first_occurrence AS (
    SELECT * FROM references_in
    QUALIFY row_number() OVER (PARTITION BY RNAME ORDER BY source,ref_order) = 1
)
SELECT RNAME,sequence_length,row_number() OVER (ORDER BY source,ref_order) AS ref_order
FROM first_occurrence;

-- htslib's srand48/lrand48 stream, independently implemented with 48-bit arithmetic.
-- SET VARIABLE samtools_merge_seed=42 corresponds to native samtools merge -s 42.
CREATE OR REPLACE TEMP MACRO _merge_lrand48(s) AS
    ((25214903917::UHUGEINT * s::UHUGEINT + 11::UHUGEINT) % 281474976710656::UHUGEINT)::UBIGINT;
CREATE OR REPLACE TEMP TABLE _merge_headers AS
WITH headers_in AS (
    SELECT *,1 AS source FROM sam1_header UNION ALL SELECT *,2 FROM sam2_header
), ids AS (
    SELECT source,line,_row_id,line[2:3] AS kind,
           regexp_extract(line,'(?:^|\t)ID:([^\t]+)',1) AS old_id
    FROM headers_in WHERE line[:3] IN ('@RG','@PG')
)
SELECT *,row_number() OVER (ORDER BY source,CASE WHEN kind='RG' THEN 0 ELSE 1 END,_row_id) AS idx
FROM ids;

CREATE OR REPLACE TEMP TABLE _merge_id_map AS
WITH RECURSIVE seed AS (
    SELECT ((((COALESCE(getvariable('samtools_merge_seed')::HUGEINT,
                        floor(epoch(current_timestamp))::HUGEINT) % 4294967296)
               + 4294967296) % 4294967296)::UBIGINT << 16) | 13070::UBIGINT AS rng
),
assigned(j,rng,seen,retry,emitted,mapped) AS (
    SELECT 1::BIGINT,rng,[]::VARCHAR[],false,NULL::BIGINT,NULL::VARCHAR FROM seed
    UNION ALL
    SELECT CASE WHEN c.collision THEN a.j ELSE a.j+1 END,n.next_rng,
           CASE WHEN c.collision THEN a.seen ELSE list_append(a.seen,h.kind || ':' || c.candidate) END,
           c.collision,CASE WHEN c.collision THEN NULL ELSE h.idx END,c.candidate
    FROM assigned a JOIN _merge_headers h ON h.idx=a.j,
    LATERAL (SELECT a.retry OR list_contains(a.seen,h.kind || ':' || h.old_id) AS rename) r,
    LATERAL (SELECT CASE WHEN r.rename THEN _merge_lrand48(a.rng) ELSE a.rng END AS next_rng) n,
    LATERAL (SELECT CASE WHEN r.rename THEN h.old_id || '-' || upper(to_hex(n.next_rng >> 17))
                        ELSE h.old_id END AS candidate) v,
    LATERAL (SELECT v.candidate,list_contains(a.seen,h.kind || ':' || v.candidate) AS collision) c
)
SELECT h.*,a.mapped AS new_id FROM assigned a JOIN _merge_headers h ON h.idx=a.emitted;

-- Preserve native aux ordering: remove RG/PG and append their translated values.
-- Native merge drops an RG/PG alignment tag with no corresponding input header ID.
CREATE OR REPLACE TEMP TABLE _merge_records AS
WITH records AS (
    SELECT *,1 AS source,_row_id - (SELECT min(_row_id) FROM sam1) + 1 AS input_id FROM sam1
    UNION ALL
    SELECT *,2 AS source,_row_id - (SELECT min(_row_id) FROM sam2) + 1 AS input_id FROM sam2
), parsed AS (
    SELECT *,list_first(list_filter(tags,lambda t: t[:3]='RG:'))[6:] AS rg_id,
             list_first(list_filter(tags,lambda t: t[:3]='PG:'))[6:] AS pg_id
    FROM records
)
SELECT a.* EXCLUDE (rg_id,pg_id) REPLACE (
    CASE WHEN a.RNEXT=a.RNAME AND a.RNAME!='*' THEN '=' ELSE a.RNEXT END AS RNEXT,
    list_concat(list_filter(a.tags,lambda t: t[:2] NOT IN ('RG','PG')),
        CASE WHEN rg.new_id IS NULL THEN []::VARCHAR[] ELSE ['RG:Z:' || rg.new_id] END,
        CASE WHEN pg.new_id IS NULL THEN []::VARCHAR[] ELSE ['PG:Z:' || pg.new_id] END) AS tags
),COALESCE(r.ref_order,4294967296)::BIGINT AS _tid,(a.FLAG & 16) AS _reverse
FROM parsed a LEFT JOIN _merge_references r USING (RNAME)
LEFT JOIN _merge_id_map rg ON rg.source=a.source AND rg.kind='RG' AND rg.old_id=a.rg_id
LEFT JOIN _merge_id_map pg ON pg.source=a.source AND pg.kind='PG' AND pg.old_id=a.pg_id;

-- Header metadata is available to an exporter in this same connection. The main
-- query result remains alignment records; command-specific @PG additions are omitted.
CREATE OR REPLACE TEMP TABLE samtools_merge_header AS
WITH headers_in AS (
    SELECT *,1 AS source FROM sam1_header UNION ALL SELECT *,2 FROM sam2_header
), fixed_ids AS (
    SELECT m.source,m.kind,m.idx,array_to_string(list_transform(string_split(m.line,chr(9)),lambda f:
        CASE WHEN starts_with(f,'ID:') THEN 'ID:' || m.new_id
             WHEN m.kind='RG' AND starts_with(f,'PG:') THEN 'PG:' || COALESCE(p.new_id,f[4:])
             WHEN m.kind='PG' AND starts_with(f,'PP:') THEN 'PP:' || COALESCE(p.new_id,f[4:]) ELSE f END),chr(9)) AS line
    FROM _merge_id_map m LEFT JOIN _merge_id_map p ON p.source=m.source AND p.kind='PG'
        AND p.old_id=regexp_extract(m.line,CASE WHEN m.kind='RG' THEN '(?:^|\t)PG:([^\t]+)'
                                             ELSE '(?:^|\t)PP:([^\t]+)' END,1)
), lines AS (
    SELECT line,0 AS section,_row_id AS ord FROM headers_in WHERE starts_with(line,'@HD' || chr(9))
    QUALIFY row_number() OVER (ORDER BY source,_row_id)=1
    UNION ALL
    SELECT h.line,1,r.ref_order FROM _merge_references r JOIN headers_in h
        ON starts_with(h.line,'@SQ' || chr(9)) AND regexp_extract(h.line,'(?:^|\t)SN:([^\t]+)',1)=r.RNAME
    QUALIFY row_number() OVER (PARTITION BY r.RNAME ORDER BY h.source,h._row_id)=1
    UNION ALL SELECT line,CASE WHEN kind='RG' THEN 2 ELSE 3 END,idx FROM fixed_ids
    UNION ALL SELECT line,4,source*1000000000+_row_id FROM headers_in WHERE starts_with(line,'@CO')
)
SELECT line,row_number() OVER (ORDER BY section,ord) AS _row_id FROM lines;

SET VARIABLE _merge_sorted = (
    -- The CLI requires each input sorted by its dictionary. Detect remapping
    -- that breaks that order using the small dictionaries, not a read-wide window.
    WITH references_in AS (
        SELECT *,1 AS source FROM sam1_references UNION ALL SELECT *,2 FROM sam2_references
    )
    SELECT NOT EXISTS (
        SELECT 1 FROM (
            SELECT m.ref_order AS k,
                   lag(m.ref_order) OVER (PARTITION BY r.source ORDER BY r.ref_order) AS previous
            FROM references_in r JOIN _merge_references m USING (RNAME)
        ) WHERE k <= previous
    )
);

SET VARIABLE _merge_query = CASE WHEN getvariable('_merge_sorted') THEN 'SELECT * EXCLUDE (_row_id,source,input_id,_tid,_reverse)
        FROM _merge_records ORDER BY _tid,POS,_reverse,source,input_id'
                               ELSE '
WITH RECURSIVE emitted(step,ai,bi,source,input_id) AS (
    SELECT 0,1::BIGINT,1::BIGINT,NULL::INTEGER,NULL::BIGINT
    UNION ALL
    SELECT e.step+1,e.ai+CASE WHEN pick.take_a THEN 1 ELSE 0 END,
           e.bi+CASE WHEN pick.take_a THEN 0 ELSE 1 END,
           CASE WHEN pick.take_a THEN 1 ELSE 2 END,
           CASE WHEN pick.take_a THEN e.ai ELSE e.bi END
    FROM emitted e LEFT JOIN _merge_records a ON a.source=1 AND a.input_id=e.ai
    LEFT JOIN _merge_records b ON b.source=2 AND b.input_id=e.bi,
    LATERAL (SELECT a.input_id IS NOT NULL AND
        (b.input_id IS NULL OR row(a._tid,a.POS,a._reverse) <= row(b._tid,b.POS,b._reverse)) AS take_a) pick
    WHERE a.input_id IS NOT NULL OR b.input_id IS NOT NULL
)
SELECT r.* EXCLUDE (_row_id,source,input_id,_tid,_reverse) FROM emitted e
JOIN _merge_records r ON r.source=e.source AND r.input_id=e.input_id ORDER BY e.step
' END;
SELECT * FROM query(getvariable('_merge_query'));
