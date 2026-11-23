-- GenomicSQLite 0.9.4 / SQLite SQL; use the bundled runtime.py helpers.
DROP TABLE IF EXISTS temp._jaccard_a;
CREATE TEMP TABLE _jaccard_a AS
WITH marked AS (
    SELECT chrom,chromStart,chromEnd,_row_id,
       CASE WHEN chromStart<=max(chromEnd) OVER(PARTITION BY chrom ORDER BY chromStart,chromEnd,_row_id
           ROWS BETWEEN UNBOUNDED PRECEDING AND 1 PRECEDING) THEN 0 ELSE 1 END AS new_group FROM bed1
), grouped AS (
    SELECT *,sum(new_group) OVER(PARTITION BY chrom ORDER BY chromStart,chromEnd,_row_id ROWS UNBOUNDED PRECEDING) AS grp FROM marked
), result AS (
    SELECT chrom,min(chromStart) AS chromStart,max(chromEnd) AS chromEnd FROM grouped GROUP BY chrom,grp
) SELECT row_number() OVER(ORDER BY chrom,chromStart) AS _row_id,* FROM result;
SELECT gs_gri('_jaccard_a');
DROP TABLE IF EXISTS temp._jaccard_b;
CREATE TEMP TABLE _jaccard_b AS
WITH marked AS (
    SELECT chrom,chromStart,chromEnd,_row_id,
       CASE WHEN chromStart<=max(chromEnd) OVER(PARTITION BY chrom ORDER BY chromStart,chromEnd,_row_id
           ROWS BETWEEN UNBOUNDED PRECEDING AND 1 PRECEDING) THEN 0 ELSE 1 END AS new_group FROM bed2
), grouped AS (
    SELECT *,sum(new_group) OVER(PARTITION BY chrom ORDER BY chromStart,chromEnd,_row_id ROWS UNBOUNDED PRECEDING) AS grp FROM marked
), result AS (
    SELECT chrom,min(chromStart) AS chromStart,max(chromEnd) AS chromEnd FROM grouped GROUP BY chrom,grp
) SELECT row_number() OVER(ORDER BY chrom,chromStart) AS _row_id,* FROM result;
SELECT gs_gri('_jaccard_b');

WITH intersection AS(SELECT coalesce(sum(min(a.chromEnd,b.chromEnd)-max(a.chromStart,b.chromStart)),0) AS bp,count(*) AS n
 FROM _jaccard_a a JOIN _jaccard_b b ON b.rowid IN genomic_range_rowids('_jaccard_b',a.chrom,a.chromStart,a.chromEnd) AND CAST(b.chrom AS BLOB)=CAST(a.chrom AS BLOB) AND b.chromStart<a.chromEnd AND b.chromEnd>a.chromStart),totals AS(
 SELECT *,coalesce((SELECT sum(chromEnd-chromStart) FROM _jaccard_a),0)+coalesce((SELECT sum(chromEnd-chromStart) FROM _jaccard_b),0)-bp AS u FROM intersection)
SELECT bp AS intersection,u AS "union",CASE WHEN u=0 THEN 'nan' ELSE gs_printf('%.6g',gs_div(bp,u)) END AS jaccard,n AS n_intersections FROM totals;
