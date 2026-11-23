-- GenomicSQLite 0.9.4 / SQLite SQL; use the bundled runtime.py helpers.
DROP TABLE IF EXISTS temp._reldist_b;
CREATE TEMP TABLE _reldist_b AS SELECT chrom,gs_midpoint32(chromStart,chromEnd) AS mid,_row_id FROM bed2;
CREATE INDEX _reldist_b_mid ON _reldist_b(chrom,mid,_row_id);
WITH a AS(SELECT chrom,(chromStart+chromEnd)/2 AS mid FROM bed1),ranked AS(
 SELECT *,row_number() OVER(PARTITION BY chrom ORDER BY mid,_row_id) AS rn FROM _reldist_b),
first_two AS(SELECT chrom,min(mid) AS first_mid,max(mid) AS second_mid FROM ranked WHERE rn<=2 GROUP BY chrom HAVING count(*)=2),
located AS(SELECT a.*, (SELECT max(mid) FROM _reldist_b WHERE chrom=a.chrom AND mid<a.mid) AS l,
 (SELECT min(mid) FROM _reldist_b WHERE chrom=a.chrom AND mid>=a.mid) AS r FROM a),
neighbors AS(SELECT a.mid,coalesce(a.l,f.first_mid) AS left_mid,CASE WHEN a.l IS NULL THEN f.second_mid ELSE a.r END AS right_mid FROM located a LEFT JOIN first_two f USING(chrom)),
distances AS(SELECT CASE WHEN min(mid-left_mid,right_mid-mid)=0 THEN 0.0 ELSE gs_div(min(mid-left_mid,right_mid-mid),right_mid-left_mid) END AS distance
 FROM neighbors WHERE left_mid<=mid AND right_mid>=mid),bins AS(SELECT floor(distance*100)/100.0 AS reldist FROM distances),
counts AS(SELECT reldist,count(*) AS n FROM bins GROUP BY reldist)
SELECT gs_printf('%.2f',reldist) AS reldist,n AS count,sum(n) OVER() AS total,gs_printf('%.3f',gs_div(n,sum(n) OVER())) AS fraction FROM counts ORDER BY reldist;
