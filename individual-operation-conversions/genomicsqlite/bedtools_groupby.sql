-- GenomicSQLite 0.9.4 / SQLite SQL; use the bundled runtime.py helpers.
-- groupby groups consecutive equal keys, without implicitly sorting its input.
WITH marked AS (
    SELECT *, CASE WHEN lag(chrom) OVER (ORDER BY _row_id) = chrom THEN 0 ELSE 1 END AS new_group
    FROM bed
), grouped AS (
    SELECT *, sum(new_group) OVER (ORDER BY _row_id ROWS UNBOUNDED PRECEDING) AS grp FROM marked
)
SELECT chrom,count(chromStart) AS count FROM grouped GROUP BY grp,chrom ORDER BY grp;
