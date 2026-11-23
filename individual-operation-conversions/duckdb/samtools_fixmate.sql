-- Native default fixmate record semantics, including CIGAR sanitization.
CREATE OR REPLACE TEMP TABLE _fixmate_validation AS
SELECT CASE WHEN EXISTS (SELECT 1 FROM sam_header
    WHERE starts_with(line,'@HD' || chr(9)) AND regexp_matches(line,'(?:^|\t)SO:coordinate(?:\t|$)'))
    THEN error('Coordinate sorted, require grouped/sorted by queryname') ELSE 'ok' END AS validation;

CREATE OR REPLACE TEMP TABLE _fixmate_cigar_cache AS
SELECT CIGAR,regexp_extract_all(CIGAR,'[0-9]+[MIDNSHP=X]') AS tokens,
 greatest(1,COALESCE(list_sum(list_transform(regexp_extract_all(CIGAR,'[0-9]+[MDN=X]'),lambda t: t[:-2]::BIGINT)),0)) AS ref_span
FROM (SELECT DISTINCT CIGAR FROM sam);

-- Sanitize before mate repair, as native fixmate does. Only alignments crossing
-- a reference boundary are expanded into CIGAR operations.
CREATE OR REPLACE TEMP TABLE _fixmate_clean AS
WITH prepared AS (
    SELECT s.*,r.sequence_length AS rlen,c.tokens,COALESCE(c.ref_span,1) AS ref_span
    FROM sam s LEFT JOIN sam_references r USING(RNAME) LEFT JOIN _fixmate_cigar_cache c USING(CIGAR)
),
located AS (
    SELECT * REPLACE (
        CASE WHEN RNAME = '*' OR POS = 0 OR ((FLAG & 4) = 0 AND POS - 1 >= rlen)
             THEN FLAG | 4 ELSE FLAG END AS FLAG,
        CASE WHEN (FLAG & 4) = 0 AND POS - 1 >= rlen THEN '*' ELSE RNAME END AS RNAME,
        CASE WHEN RNAME = '*' OR ((FLAG & 4) = 0 AND POS - 1 >= rlen) THEN 0 ELSE POS END AS POS
    ) FROM prepared
),
operations AS (
    SELECT s._row_id,s.POS,s.rlen,op,ord,op[:-2]::BIGINT AS n,
        CASE WHEN right(op,1) IN ('M','D','N','=','X') THEN op[:-2]::BIGINT ELSE 0 END AS ref_n
    FROM located s,unnest(s.tokens) WITH ORDINALITY AS t(op,ord)
    WHERE (s.FLAG & 4) = 0 AND s.POS > 0 AND s.POS - 1 + s.ref_span > s.rlen
),
positions AS (
    SELECT *,COALESCE(sum(ref_n) OVER (PARTITION BY _row_id ORDER BY ord
        ROWS BETWEEN UNBOUNDED PRECEDING AND 1 PRECEDING),0) AS ref_before FROM operations
),
crossing AS (
    SELECT *,rlen - (POS - 1 + ref_before) AS remaining FROM positions
    WHERE POS - 1 + ref_before + ref_n > rlen
    QUALIFY row_number() OVER (PARTITION BY _row_id ORDER BY ord) = 1
)
SELECT s.* EXCLUDE (rlen,tokens,ref_span) REPLACE (
    CASE WHEN c.remaining = 0 THEN (s.FLAG | 4) & ~2 ELSE s.FLAG END AS FLAG,
    CASE WHEN (s.FLAG & 4) != 0 OR c.remaining = 0 THEN 0 ELSE s.MAPQ END AS MAPQ,
    CASE WHEN (s.FLAG & 4) != 0 OR c.remaining = 0 THEN '*'
         WHEN c._row_id IS NOT NULL THEN
             array_to_string(s.tokens[:c.ord-1],'') || c.remaining || right(c.op,1) ||
             (c.n - c.remaining + COALESCE(list_sum(list_transform(s.tokens[c.ord+1:],
                 lambda t: CASE WHEN right(t,1) = 'H' THEN 0 ELSE t[:-2]::BIGINT END)),0)) || 'S' ||
             array_to_string(list_filter(s.tokens[c.ord+1:],lambda t: right(t,1) = 'H'),'')
         ELSE s.CIGAR END AS CIGAR,
    CASE WHEN (s.FLAG & 4) != 0 OR c.remaining = 0
         THEN list_filter(s.tags,lambda t: t[:2] NOT IN ('NM','MD','CG','SM')) ELSE s.tags END AS tags
) FROM located s LEFT JOIN crossing c USING (_row_id);

CREATE OR REPLACE TEMP TABLE _fixmate_final_spans AS
SELECT CIGAR,greatest(1,COALESCE(list_sum(list_transform(regexp_extract_all(CIGAR,'[0-9]+[MDN=X]'),lambda t: t[:-2]::BIGINT)),0)) AS ref_span
FROM (SELECT DISTINCT CIGAR FROM _fixmate_clean);
WITH clean AS NOT MATERIALIZED (SELECT * FROM _fixmate_clean),
primary_marks AS (
 SELECT _row_id,QNAME,lead(_row_id) OVER w AS next_primary,row_number() OVER w AS primary_rank,
 CASE WHEN lag(QNAME) OVER w=QNAME THEN 0 ELSE 1 END AS new_run
 FROM clean WHERE (FLAG & (256|2048))=0 WINDOW w AS (ORDER BY _row_id)
), primary_keys AS MATERIALIZED (
 SELECT _row_id,next_primary,primary_rank,
 max(CASE WHEN new_run=1 THEN primary_rank ELSE 0 END) OVER(ORDER BY _row_id ROWS UNBOUNDED PRECEDING) AS run_base FROM primary_marks
), pair_ids AS (
 SELECT a._row_id,a.next_primary,b._row_id AS mate_id FROM primary_keys a LEFT JOIN primary_keys b
 ON a.run_base=b.run_base AND (a.primary_rank-a.run_base)//2=(b.primary_rank-b.run_base)//2 AND a.primary_rank<>b.primary_rank
), paired AS (
 SELECT a.*,k.next_primary,k.mate_id,b.FLAG AS mf,b.RNAME AS mr,b.POS AS mp,b.CIGAR AS mc,b.MAPQ AS mq,
 a.POS-1+CASE WHEN (a.FLAG & 16)<>0 THEN COALESCE(fa.ref_span,1) ELSE 0 END AS five,
 b.POS-1+CASE WHEN (b.FLAG & 16)<>0 THEN COALESCE(fb.ref_span,1) ELSE 0 END AS mate_five
 FROM pair_ids k JOIN clean a ON k._row_id=a._row_id LEFT JOIN clean b ON k.mate_id=b._row_id
 LEFT JOIN _fixmate_final_spans fa ON a.CIGAR=fa.CIGAR LEFT JOIN _fixmate_final_spans fb ON b.CIGAR=fb.CIGAR
), synced AS (
    SELECT *,
        CASE WHEN mate_id IS NULL THEN FLAG & ~(1 | 2 | 32)
             ELSE ((FLAG | 1) & ~32) | CASE WHEN (mf & 16) != 0 THEN 32 ELSE 0 END
                  | CASE WHEN (mf & 4) != 0 THEN 8 ELSE 0 END END AS new_flag,
        CASE WHEN mate_id IS NOT NULL AND (FLAG & 4) != 0 AND (mf & 4) = 0 THEN mr ELSE RNAME END AS new_ref,
        CASE WHEN mate_id IS NOT NULL AND (FLAG & 4) != 0 AND (mf & 4) = 0 THEN mp ELSE POS END AS new_pos,
        CASE WHEN mate_id IS NOT NULL AND (mf & 4) != 0 AND (FLAG & 4) = 0 THEN RNAME ELSE mr END AS mate_ref,
        CASE WHEN mate_id IS NOT NULL AND (mf & 4) != 0 AND (FLAG & 4) = 0 THEN POS ELSE mp END AS mate_pos,
        CASE WHEN mate_id IS NOT NULL THEN greatest(_row_id,mate_id)
             ELSE COALESCE(next_primary,(SELECT max(_row_id)+1 FROM sam)) END AS emit_at
    FROM paired
), records AS (
    SELECT QNAME,
        CASE WHEN mate_id IS NOT NULL AND NOT (
            RNAME = mr AND (FLAG & 4) = 0 AND (mf & 4) = 0 AND
            CASE WHEN five < mate_five OR (five = mate_five AND _row_id < mate_id)
                 THEN (FLAG & 16) = 0 AND (mf & 16) != 0
                 ELSE (mf & 16) = 0 AND (FLAG & 16) != 0 END
        ) THEN new_flag & ~2 ELSE new_flag END AS FLAG,
        CASE WHEN mate_id IS NULL AND next_primary IS NULL AND (new_flag & 4) != 0 THEN '*' ELSE new_ref END AS RNAME,
        CASE WHEN mate_id IS NULL AND next_primary IS NULL AND (new_flag & 4) != 0 THEN 0 ELSE new_pos END AS POS,
        MAPQ,CIGAR,
        CASE WHEN mate_id IS NULL OR mate_ref = '*' THEN '*'
             WHEN mate_ref = new_ref THEN '=' ELSE mate_ref END AS RNEXT,
        COALESCE(mate_pos,0) AS PNEXT,
        CASE WHEN mate_id IS NOT NULL AND new_ref = mate_ref
                  AND (new_flag & (4 | 8)) = 0 AND (mf & (4 | 8)) = 0
             THEN mate_five - five ELSE 0 END::BIGINT AS TLEN,SEQ,QUAL,
        CASE WHEN mate_id IS NULL THEN tags ELSE
            list_concat(
                list_filter(tags,lambda x: NOT ((x[:2] = 'MQ' AND (mf & 4) = 0)
                    OR (x[:2] = 'MC' AND ((FLAG & 4) = 0 OR (mf & 4) = 0)))),
                CASE WHEN (mf & 4) = 0 THEN ['MQ:i:' || mq] ELSE []::VARCHAR[] END,
                CASE WHEN (FLAG & 4) = 0 OR (mf & 4) = 0 THEN ['MC:Z:' || mc] ELSE []::VARCHAR[] END
            ) END AS tags,emit_at,_row_id
    FROM synced
    UNION ALL
    SELECT QNAME,FLAG,RNAME,POS,MAPQ,CIGAR,RNEXT,PNEXT,TLEN,SEQ,QUAL,tags,_row_id,_row_id
    FROM clean WHERE (FLAG & (256 | 2048)) != 0
)
SELECT * EXCLUDE (emit_at,_row_id) FROM records ORDER BY emit_at,_row_id;
