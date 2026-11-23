-- GenomicSQLite 0.9.4 / SQLite SQL; use the bundled runtime.py helpers.
DROP TABLE IF EXISTS temp._rng_genome;
CREATE TEMP TABLE _rng_genome AS SELECT *,sum(size) OVER(ORDER BY _row_id ROWS UNBOUNDED PRECEDING)-size AS base,
 sum(size) OVER(ORDER BY _row_id ROWS UNBOUNDED PRECEDING) AS end_pos FROM genome;
CREATE UNIQUE INDEX _rng_genome_end ON _rng_genome(end_pos);
DROP TABLE IF EXISTS temp._rng_params;
CREATE TEMP TABLE _rng_params AS SELECT coalesce(gs_var('bedtools_seed'),gs_default_seed()) AS seed,
 (SELECT sum(size) FROM genome) AS total_size,coalesce(gs_var('bedtools_length'),100) AS length,
 coalesce(gs_var('bedtools_count'),10000) AS n;

DROP TABLE IF EXISTS temp._shuffle_input;
CREATE TEMP TABLE _shuffle_input AS SELECT chrom,chromStart,chromEnd,name,score,strand,row_number() OVER(ORDER BY _row_id) AS id FROM bed;
CREATE UNIQUE INDEX _shuffle_input_id ON _shuffle_input(id);
DROP TABLE IF EXISTS temp._shuffle_placements;
CREATE TEMP TABLE _shuffle_placements AS
WITH RECURSIVE draws(i,draw,tries,emitted,c,s,ok) AS(
 SELECT 1,0,0,NULL,NULL,NULL,NULL
 UNION ALL SELECT q.i+CASE WHEN (gs_rand_range(p.seed,q.draw+1,p.total_size) IS NOT NULL AND (q.tries+1>1000 OR gs_rand_range(p.seed,q.draw+1,p.total_size)-g.base+i.chromEnd-i.chromStart<=g.size)) THEN 1 ELSE 0 END,q.draw+1,
 CASE WHEN (gs_rand_range(p.seed,q.draw+1,p.total_size) IS NOT NULL AND (q.tries+1>1000 OR gs_rand_range(p.seed,q.draw+1,p.total_size)-g.base+i.chromEnd-i.chromStart<=g.size)) THEN 0 WHEN gs_rand_range(p.seed,q.draw+1,p.total_size) IS NOT NULL THEN q.tries+1 ELSE q.tries END,
 CASE WHEN (gs_rand_range(p.seed,q.draw+1,p.total_size) IS NOT NULL AND (q.tries+1>1000 OR gs_rand_range(p.seed,q.draw+1,p.total_size)-g.base+i.chromEnd-i.chromStart<=g.size)) THEN q.i END,CASE WHEN (gs_rand_range(p.seed,q.draw+1,p.total_size) IS NOT NULL AND (q.tries+1>1000 OR gs_rand_range(p.seed,q.draw+1,p.total_size)-g.base+i.chromEnd-i.chromStart<=g.size)) THEN g._row_id END,CASE WHEN (gs_rand_range(p.seed,q.draw+1,p.total_size) IS NOT NULL AND (q.tries+1>1000 OR gs_rand_range(p.seed,q.draw+1,p.total_size)-g.base+i.chromEnd-i.chromStart<=g.size)) THEN gs_rand_range(p.seed,q.draw+1,p.total_size)-g.base END,
 CASE WHEN (gs_rand_range(p.seed,q.draw+1,p.total_size) IS NOT NULL AND (q.tries+1>1000 OR gs_rand_range(p.seed,q.draw+1,p.total_size)-g.base+i.chromEnd-i.chromStart<=g.size)) THEN q.tries+1<=1000 END
 FROM draws q JOIN _shuffle_input i ON i.id=q.i CROSS JOIN _rng_params p LEFT JOIN _rng_genome g ON g.end_pos=(
 SELECT min(end_pos) FROM _rng_genome WHERE end_pos>gs_rand_range(p.seed,q.draw+1,p.total_size))
)
SELECT emitted AS id,c,s,ok FROM draws WHERE emitted IS NOT NULL;
CREATE UNIQUE INDEX _shuffle_placements_id ON _shuffle_placements(id);
DROP TABLE IF EXISTS temp.bedtools_shuffle_failures;
CREATE TEMP TABLE bedtools_shuffle_failures AS SELECT i.* FROM _shuffle_placements p JOIN _shuffle_input i USING(id) WHERE NOT p.ok;
SELECT g.chrom,p.s AS chromStart,p.s+i.chromEnd-i.chromStart AS chromEnd,i.name,i.score,i.strand
FROM _shuffle_placements p JOIN _shuffle_input i USING(id) JOIN _rng_genome g ON g._row_id=p.c WHERE p.ok ORDER BY p.id;
