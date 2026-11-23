-- Experimental fast path: valid only when each chromosome is one input run.
-- The GPU computes the guard together with the result. A caller MUST reject
-- this fast path if any contiguous flag is false; do not merge separate runs.
-- Input row IDs are the unique, consecutive IDs assigned by read_bed.sql.
WITH stats AS MATERIALIZED (
    SELECT chrom, count(chromStart) AS n, min(_row_id) AS first_id,
           max(_row_id) AS last_id, count(*) AS records
    FROM bed GROUP BY chrom
)
SELECT chrom, n, first_id, last_id-first_id+1=records AS contiguous
FROM stats ORDER BY first_id;
