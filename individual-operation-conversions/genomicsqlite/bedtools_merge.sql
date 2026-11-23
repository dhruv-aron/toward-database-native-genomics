-- GenomicSQLite 0.9.4 / SQLite SQL; use the bundled runtime.py helpers.
WITH m AS(WITH marked AS (
    SELECT chrom,chromStart,chromEnd,_row_id,
       CASE WHEN chromStart<=max(chromEnd) OVER(PARTITION BY chrom ORDER BY chromStart,chromEnd,_row_id
           ROWS BETWEEN UNBOUNDED PRECEDING AND 1 PRECEDING) THEN 0 ELSE 1 END AS new_group FROM bed
), grouped AS (
    SELECT *,sum(new_group) OVER(PARTITION BY chrom ORDER BY chromStart,chromEnd,_row_id ROWS UNBOUNDED PRECEDING) AS grp FROM marked
), result AS (
    SELECT chrom,min(chromStart) AS chromStart,max(chromEnd) AS chromEnd FROM grouped GROUP BY chrom,grp
) SELECT row_number() OVER(ORDER BY chrom,chromStart) AS _row_id,* FROM result), c AS(SELECT chrom,min(_row_id) AS ord FROM bed GROUP BY chrom) SELECT m.chrom,m.chromStart,m.chromEnd FROM m JOIN c USING(chrom) ORDER BY c.ord,m.chromStart;
