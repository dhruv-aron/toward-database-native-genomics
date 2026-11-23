WITH stats AS (
    SELECT chrom,count(*) AS n,sum(chromEnd-chromStart) AS bp,
           min(chromEnd-chromStart) AS lo,max(chromEnd-chromStart) AS hi,
           avg(chromEnd-chromStart) AS mean FROM bed GROUP BY chrom
), totals AS (
    SELECT (SELECT sum(size) FROM genome) AS genome_bp,
           COALESCE((SELECT sum(n) FROM stats),0)::BIGINT AS n,
           COALESCE((SELECT sum(bp) FROM stats),0) AS bp
), results AS (
    SELECT g.chrom,g.size AS chrom_length,COALESCE(s.n,0) AS num_ivls,
           COALESCE(s.bp,0) AS total_ivl_bp,
           printf('%.9f',g.size::DOUBLE/t.genome_bp) AS chrom_frac_genome,
           CASE WHEN s.n IS NULL THEN '0.000000000' ELSE printf('%.9f',s.n::DOUBLE/t.n) END AS frac_all_ivls,
           CASE WHEN s.n IS NULL THEN '0.000000000' ELSE printf('%.9f',s.bp::DOUBLE/t.bp) END AS frac_all_bp,
           COALESCE(s.lo,-1) AS min,COALESCE(s.hi,-1) AS max,
           CASE WHEN s.n IS NULL THEN '-1' ELSE printf('%.9f',s.mean) END AS mean,
           g._row_id AS ord
    FROM genome g LEFT JOIN stats s USING (chrom) CROSS JOIN totals t
    UNION ALL
    SELECT 'all',genome_bp,n,bp,'1.0','1.0','1.0',
           COALESCE((SELECT min(lo) FROM stats),9223372036854775807),COALESCE((SELECT max(hi) FROM stats),0),
           printf('%.9f',bp::DOUBLE/n),(SELECT max(_row_id)+1 FROM genome) FROM totals
)
SELECT * EXCLUDE (ord) FROM results ORDER BY ord;
