-- GenomicSQLite 0.9.4 / SQLite SQL; use the bundled runtime.py helpers.
WITH marked AS (
    SELECT *, CASE WHEN chromStart <= MAX(chromEnd) OVER (
        PARTITION BY chrom ORDER BY chromStart, _row_id
        ROWS BETWEEN UNBOUNDED PRECEDING AND 1 PRECEDING
    ) THEN 0 ELSE 1 END AS new_cluster FROM bed
)
SELECT chrom, chromStart, chromEnd, name, score, strand, SUM(new_cluster) OVER (
    ORDER BY _row_id ROWS UNBOUNDED PRECEDING) AS cluster_id
FROM marked ORDER BY _row_id;
