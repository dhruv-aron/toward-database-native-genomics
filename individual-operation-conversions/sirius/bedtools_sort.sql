-- Sirius stable 8d17afec / DuckDB 1.5.6. Run prepare_rewrites.prepare() before loading Sirius.
SELECT chrom,chromStart,chromEnd,name,score,strand FROM bed_shuffled ORDER BY chrom,chromStart,_row_id;
