-- GenomicSQLite 0.9.4 / SQLite SQL; use the bundled runtime.py helpers.
DROP TABLE IF EXISTS temp._rng_genome;
CREATE TEMP TABLE _rng_genome AS SELECT *,sum(size) OVER(ORDER BY _row_id ROWS UNBOUNDED PRECEDING)-size AS base,
 sum(size) OVER(ORDER BY _row_id ROWS UNBOUNDED PRECEDING) AS end_pos FROM genome;
CREATE UNIQUE INDEX _rng_genome_end ON _rng_genome(end_pos);
DROP TABLE IF EXISTS temp._rng_params;
CREATE TEMP TABLE _rng_params AS SELECT coalesce(gs_var('bedtools_seed'),gs_default_seed()) AS seed,
 (SELECT sum(size) FROM genome) AS total_size,coalesce(gs_var('bedtools_length'),100) AS length,
 coalesce(gs_var('bedtools_count'),10000) AS n;

SELECT gs_require(length>0 AND n>=0 AND EXISTS(SELECT 1 FROM genome WHERE size>=length),'No chromosome can hold requested random interval') FROM _rng_params;
WITH RECURSIVE draws(i,draw,c,s,waiting,emitted,ec,es,strand) AS(
 SELECT 1,0,NULL,NULL,0,NULL,NULL,NULL,NULL
 UNION ALL SELECT q.i+CASE WHEN (q.waiting AND gs_rand_range(p.seed,q.draw+1,CASE WHEN q.waiting THEN 2 ELSE p.total_size END) IS NOT NULL) THEN 1 ELSE 0 END,q.draw+1,
 CASE WHEN (gs_rand_range(p.seed,q.draw+1,CASE WHEN q.waiting THEN 2 ELSE p.total_size END) IS NOT NULL AND NOT q.waiting AND gs_rand_range(p.seed,q.draw+1,CASE WHEN q.waiting THEN 2 ELSE p.total_size END)-g.base+p.length<=g.size) THEN g._row_id ELSE q.c END,CASE WHEN (gs_rand_range(p.seed,q.draw+1,CASE WHEN q.waiting THEN 2 ELSE p.total_size END) IS NOT NULL AND NOT q.waiting AND gs_rand_range(p.seed,q.draw+1,CASE WHEN q.waiting THEN 2 ELSE p.total_size END)-g.base+p.length<=g.size) THEN gs_rand_range(p.seed,q.draw+1,CASE WHEN q.waiting THEN 2 ELSE p.total_size END)-g.base ELSE q.s END,
 CASE WHEN (q.waiting AND gs_rand_range(p.seed,q.draw+1,CASE WHEN q.waiting THEN 2 ELSE p.total_size END) IS NOT NULL) THEN 0 WHEN (gs_rand_range(p.seed,q.draw+1,CASE WHEN q.waiting THEN 2 ELSE p.total_size END) IS NOT NULL AND NOT q.waiting AND gs_rand_range(p.seed,q.draw+1,CASE WHEN q.waiting THEN 2 ELSE p.total_size END)-g.base+p.length<=g.size) THEN 1 ELSE q.waiting END,
 CASE WHEN (q.waiting AND gs_rand_range(p.seed,q.draw+1,CASE WHEN q.waiting THEN 2 ELSE p.total_size END) IS NOT NULL) THEN q.i END,CASE WHEN (q.waiting AND gs_rand_range(p.seed,q.draw+1,CASE WHEN q.waiting THEN 2 ELSE p.total_size END) IS NOT NULL) THEN q.c END,CASE WHEN (q.waiting AND gs_rand_range(p.seed,q.draw+1,CASE WHEN q.waiting THEN 2 ELSE p.total_size END) IS NOT NULL) THEN q.s END,
 CASE WHEN (q.waiting AND gs_rand_range(p.seed,q.draw+1,CASE WHEN q.waiting THEN 2 ELSE p.total_size END) IS NOT NULL) THEN CASE WHEN gs_rand_range(p.seed,q.draw+1,CASE WHEN q.waiting THEN 2 ELSE p.total_size END)=1 THEN '+' ELSE '-' END END
 FROM draws q CROSS JOIN _rng_params p LEFT JOIN _rng_genome g ON g.end_pos=(
 SELECT min(end_pos) FROM _rng_genome WHERE end_pos>gs_rand_range(p.seed,q.draw+1,p.total_size)) WHERE q.i<=p.n
)
SELECT g.chrom,q.es AS chromStart,q.es+p.length AS chromEnd,q.emitted AS name,p.length AS score,q.strand
FROM draws q CROSS JOIN _rng_params p JOIN _rng_genome g ON g._row_id=q.ec WHERE q.emitted IS NOT NULL ORDER BY q.emitted;
