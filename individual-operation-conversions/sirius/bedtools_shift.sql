-- Sirius stable 8d17afec / DuckDB 1.5.6. Run prepare_rewrites.prepare() before loading Sirius.
WITH shifted AS (
        SELECT b.*,g.size,chromStart+CASE WHEN strand='-' THEN -50 ELSE 100 END AS s,
            chromEnd+CASE WHEN strand='-' THEN -50 ELSE 100 END AS e
        FROM (SELECT * FROM bed WHERE _row_id>=__LO__ AND _row_id<__HI__) b JOIN genome g USING (chrom))
        SELECT chrom,CASE WHEN s<0 THEN 0 WHEN s>size-1 THEN size-1 ELSE s END::INTEGER AS chromStart,
            CASE WHEN e<1 THEN 1 WHEN e>size THEN size ELSE e END::INTEGER AS chromEnd,name,score::INTEGER AS score,strand
        FROM shifted ORDER BY _row_id;
