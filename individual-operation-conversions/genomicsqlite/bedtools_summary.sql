-- GenomicSQLite 0.9.4 / SQLite SQL; use the bundled runtime.py helpers.
WITH stats AS (
    SELECT chrom,count(*) AS n,sum(chromEnd-chromStart) AS bp,
           min(chromEnd-chromStart) AS lo,max(chromEnd-chromStart) AS hi,
           avg(chromEnd-chromStart) AS mean FROM bed GROUP BY chrom
), totals AS (
    SELECT (SELECT sum(size) FROM genome) AS genome_bp,
           (SELECT count(*) FROM bed) AS n,
           COALESCE((SELECT sum(chromEnd-chromStart) FROM bed),0) AS bp
), results AS (
    SELECT g.chrom,g.size AS chrom_length,COALESCE(s.n,0) AS num_ivls,
           COALESCE(s.bp,0) AS total_ivl_bp,
           gs_printf('%.9f',(1.0*g.size)/t.genome_bp) AS chrom_frac_genome,
           CASE WHEN s.n IS NULL THEN '0.000000000' ELSE gs_printf('%.9f',(1.0*s.n)/t.n) END AS frac_all_ivls,
           CASE WHEN s.n IS NULL THEN '0.000000000' ELSE gs_printf('%.9f',(1.0*s.bp)/t.bp) END AS frac_all_bp,
           COALESCE(s.lo,-1) AS min,COALESCE(s.hi,-1) AS max,
           CASE WHEN s.n IS NULL THEN '-1' ELSE gs_printf('%.9f',s.mean) END AS mean,
           g._row_id AS ord
    FROM genome g LEFT JOIN stats s USING (chrom) CROSS JOIN totals t
    UNION ALL
    SELECT 'all',genome_bp,n,bp,'1.0','1.0','1.0',
           COALESCE((SELECT min(lo) FROM stats),9223372036854775807),COALESCE((SELECT max(hi) FROM stats),0),
           CASE WHEN n=0 THEN '-nan' ELSE gs_printf('%.9f',(1.0*bp)/n) END,(SELECT max(_row_id)+1 FROM genome) FROM totals
)
SELECT chrom,chrom_length,num_ivls,total_ivl_bp,chrom_frac_genome,frac_all_ivls,frac_all_bp,min,max,mean FROM results ORDER BY ord;
