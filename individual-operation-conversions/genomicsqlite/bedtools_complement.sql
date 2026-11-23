-- GenomicSQLite 0.9.4 / SQLite SQL; use the bundled runtime.py helpers.
WITH m AS(WITH marked AS (
    SELECT chrom,chromStart,chromEnd,_row_id,
       CASE WHEN chromStart<=max(chromEnd) OVER(PARTITION BY chrom ORDER BY chromStart,chromEnd,_row_id
           ROWS BETWEEN UNBOUNDED PRECEDING AND 1 PRECEDING) THEN 0 ELSE 1 END AS new_group FROM bed
), grouped AS (
    SELECT *,sum(new_group) OVER(PARTITION BY chrom ORDER BY chromStart,chromEnd,_row_id ROWS UNBOUNDED PRECEDING) AS grp FROM marked
), result AS (
    SELECT chrom,min(chromStart) AS chromStart,max(chromEnd) AS chromEnd FROM grouped GROUP BY chrom,grp
) SELECT row_number() OVER(ORDER BY chrom,chromStart) AS _row_id,* FROM result), gaps AS (
 SELECT chrom,lag(chromEnd,1,0) OVER(PARTITION BY chrom ORDER BY chromStart) AS s,chromStart AS e FROM m
), tails AS(SELECT chrom,max(chromEnd) AS last_end FROM m GROUP BY chrom), results AS(
 SELECT chrom,s,e FROM gaps WHERE e>s
 UNION ALL SELECT g.chrom,coalesce(t.last_end,0),g.size FROM genome g LEFT JOIN tails t USING(chrom) WHERE coalesce(t.last_end,0)<g.size
) SELECT r.chrom,r.s AS chromStart,r.e AS chromEnd FROM results r JOIN genome g USING(chrom) ORDER BY g._row_id,r.s;
