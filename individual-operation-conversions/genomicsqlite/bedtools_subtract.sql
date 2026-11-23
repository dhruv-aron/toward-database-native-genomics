-- GenomicSQLite 0.9.4 / SQLite SQL; use the bundled runtime.py helpers.
DROP TABLE IF EXISTS temp._subtract_b;
CREATE TEMP TABLE _subtract_b AS
WITH marked AS (
    SELECT chrom,chromStart,chromEnd,_row_id,
       CASE WHEN chromStart<=max(chromEnd) OVER(PARTITION BY chrom ORDER BY chromStart,chromEnd,_row_id
           ROWS BETWEEN UNBOUNDED PRECEDING AND 1 PRECEDING) THEN 0 ELSE 1 END AS new_group FROM bed2
), grouped AS (
    SELECT *,sum(new_group) OVER(PARTITION BY chrom ORDER BY chromStart,chromEnd,_row_id ROWS UNBOUNDED PRECEDING) AS grp FROM marked
), result AS (
    SELECT chrom,min(chromStart) AS chromStart,max(chromEnd) AS chromEnd FROM grouped GROUP BY chrom,grp
) SELECT row_number() OVER(ORDER BY chrom,chromStart) AS _row_id,* FROM result;
SELECT gs_gri('_subtract_b');

WITH regions AS(SELECT a._row_id,max(a.chromStart,b.chromStart) AS s,min(a.chromEnd,b.chromEnd) AS e FROM bed1 a JOIN _subtract_b b ON b.rowid IN genomic_range_rowids('_subtract_b',a.chrom,a.chromStart,a.chromEnd) AND CAST(b.chrom AS BLOB)=CAST(a.chrom AS BLOB) AND b.chromStart<a.chromEnd AND b.chromEnd>a.chromStart),
gaps AS(SELECT _row_id,lag(e) OVER(PARTITION BY _row_id ORDER BY s) AS previous,s AS end_pos FROM regions
 UNION ALL SELECT _row_id,max(e),NULL FROM regions GROUP BY _row_id),fragments AS(
 SELECT a._row_id,coalesce(g.previous,a.chromStart) AS s,coalesce(g.end_pos,a.chromEnd) AS e FROM bed1 a LEFT JOIN gaps g USING(_row_id))
SELECT a.chrom,f.s AS chromStart,f.e AS chromEnd,a.name,a.score,a.strand FROM fragments f JOIN bed1 a USING(_row_id) WHERE f.e>f.s ORDER BY a._row_id,f.s;
