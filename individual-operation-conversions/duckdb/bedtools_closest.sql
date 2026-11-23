SET merge_join_threshold=0;
SET nested_loop_join_threshold=0;
SET asof_loop_join_threshold=0;
SET VARIABLE _cpu_closest_has_b=(SELECT EXISTS(SELECT 1 FROM bed2));
-- Empty B must not bind or require genome_offsets.
SET VARIABLE _cpu_overlap_query=CASE WHEN getvariable('_cpu_closest_has_b') THEN 'WITH a_coords AS NOT MATERIALIZED (
    SELECT a.*,a.chromStart + c.base AS _start,a.chromEnd + c.base AS _end
    FROM bed1 a JOIN genome_offsets c USING (chrom)
),
b_coords AS NOT MATERIALIZED (
    SELECT b.*,b.chromStart + c.base AS _start,b.chromEnd + c.base AS _end
    FROM bed2 b JOIN genome_offsets c USING (chrom)
)
SELECT a._row_id AS a_id,b._row_id AS b_id FROM a_coords a JOIN b_coords b ON a._start<b._end AND b._start<a._end' ELSE 'SELECT NULL::BIGINT AS a_id,NULL::BIGINT AS b_id WHERE false' END;
CREATE OR REPLACE TEMP TABLE _cpu_closest_overlap AS SELECT * FROM query(getvariable('_cpu_overlap_query'));
CREATE OR REPLACE TEMP TABLE _cpu_closest_covered AS SELECT DISTINCT a_id FROM _cpu_closest_overlap;
CREATE OR REPLACE TEMP TABLE _cpu_closest_unmatched AS
 SELECT a._row_id,a.chrom,a.chromStart,a.chromEnd FROM bed1 a ANTI JOIN _cpu_closest_covered o ON a._row_id=o.a_id WHERE getvariable('_cpu_closest_has_b');
CREATE OR REPLACE TEMP TABLE _cpu_closest_nearest AS
WITH left_ends AS (SELECT DISTINCT chrom,chromEnd FROM bed2),right_starts AS (SELECT DISTINCT chrom,chromStart FROM bed2)
SELECT a.*,least(COALESCE(a.chromStart-l.chromEnd+1,9223372036854775807),COALESCE(r.chromStart-a.chromEnd+1,9223372036854775807)) AS distance,l.chromEnd AS left_end,r.chromStart AS right_start
FROM _cpu_closest_unmatched a ASOF LEFT JOIN left_ends l ON a.chrom=l.chrom AND a.chromStart>=l.chromEnd
 ASOF LEFT JOIN right_starts r ON a.chrom=r.chrom AND a.chromEnd<=r.chromStart;
SET VARIABLE _closest_query=CASE WHEN getvariable('_cpu_closest_has_b') THEN 'WITH hits AS (
 SELECT a_id,b_id FROM _cpu_closest_overlap
 UNION ALL SELECT n._row_id,b._row_id FROM _cpu_closest_nearest n JOIN bed2 b ON n.chrom=b.chrom AND b.chromEnd=n.left_end AND n.chromStart-b.chromEnd+1=n.distance
 UNION ALL SELECT n._row_id,b._row_id FROM _cpu_closest_nearest n JOIN bed2 b ON n.chrom=b.chrom AND b.chromStart=n.right_start AND b.chromStart-n.chromEnd+1=n.distance
)
SELECT a.chrom, a.chromStart, a.chromEnd, a.name, a.score, a.strand,
    COALESCE(b.chrom, ''.'') AS b_chrom, COALESCE(b.chromStart, -1) AS b_start,
    COALESCE(b.chromEnd, -1) AS b_end, COALESCE(b.name, ''.'') AS b_name,
    COALESCE(b.score, -1) AS b_score, COALESCE(b.strand, ''.'') AS b_strand
FROM bed1 a LEFT JOIN hits h ON a._row_id = h.a_id
LEFT JOIN bed2 b ON h.b_id = b._row_id ORDER BY a._row_id, b._row_id' ELSE 'SELECT chrom,chromStart,chromEnd,name,score,strand,
        ''.'' AS b_chrom,-1::BIGINT AS b_start,-1::BIGINT AS b_end
        FROM bed1 ORDER BY _row_id' END;
SELECT * FROM query(getvariable('_closest_query'));
