-- Sirius stable 8d17afec / DuckDB 1.5.6. Run prepare_rewrites.prepare() before loading Sirius.
-- Export fractions and means with %.9f; all-row fractions are 1.0 and absent chromosome means are -1.
WITH stats AS (
        SELECT chrom,count(*) AS n,sum(chromEnd-chromStart)::BIGINT AS bp,
            min(chromEnd-chromStart) AS lo,max(chromEnd-chromStart) AS hi,
            avg(chromEnd-chromStart) AS mean FROM bed GROUP BY chrom),
    contributions AS (
        SELECT sum(size)::BIGINT AS genome_bp,0::BIGINT AS n,0::BIGINT AS bp,
            9223372036854775807::BIGINT AS lo,0::BIGINT AS hi,max(_row_id) AS last_id FROM genome
        UNION ALL SELECT 0,COALESCE(sum(n),0)::BIGINT,COALESCE(sum(bp),0)::BIGINT,
            COALESCE(min(lo),9223372036854775807),COALESCE(max(hi),0),0 FROM stats),
    totals AS (SELECT sum(genome_bp)::BIGINT AS genome_bp,sum(n)::BIGINT AS n,sum(bp)::BIGINT AS bp,
        min(lo) AS lo,max(hi) AS hi,max(last_id) AS last_id FROM contributions),
    results AS (
        SELECT g.chrom,g.size AS chrom_length,(CASE WHEN s.n IS NULL THEN 0 ELSE s.n END) AS num_ivls,(CASE WHEN s.bp IS NULL THEN 0 ELSE s.bp END) AS total_ivl_bp,
            g.size::DOUBLE/t.genome_bp AS chrom_frac_genome,
            CASE WHEN s.n IS NULL THEN 0.0 ELSE s.n::DOUBLE/t.n END AS frac_all_ivls,
            CASE WHEN s.n IS NULL THEN 0.0 ELSE s.bp::DOUBLE/t.bp END AS frac_all_bp,
            (CASE WHEN s.lo IS NULL THEN -1 ELSE s.lo END) AS min,(CASE WHEN s.hi IS NULL THEN -1 ELSE s.hi END) AS max,s.mean,
            g._row_id AS ord,0 AS section
        FROM genome g LEFT JOIN stats s USING (chrom) JOIN totals t ON g._row_id<=t.last_id
        UNION ALL SELECT 'all',genome_bp,n,bp,1.0,1.0,1.0,lo,hi,bp::DOUBLE/n,last_id+1,1 FROM totals)
    SELECT * EXCLUDE (ord,section) FROM results ORDER BY section,ord;
