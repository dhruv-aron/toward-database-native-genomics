-- Sirius stable 8d17afec / DuckDB 1.5.6. Run prepare_rewrites.prepare() before loading Sirius.
SELECT b.chrom,
        CASE WHEN b.chromStart<100 THEN 0 ELSE b.chromStart-100 END::INTEGER AS chromStart,
        CASE WHEN b.chromEnd+100>g.size THEN g.size ELSE b.chromEnd+100 END::INTEGER AS chromEnd,
        b.name,b.score::INTEGER AS score,b.strand FROM (SELECT * FROM bed WHERE _row_id>=__LO__ AND _row_id<__HI__) b JOIN genome g USING (chrom) ORDER BY b._row_id;
