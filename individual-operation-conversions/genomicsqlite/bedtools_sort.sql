-- GenomicSQLite 0.9.4 / SQLite SQL; use the bundled runtime.py helpers.
SELECT chrom,chromStart,chromEnd,name,score,strand FROM bed_shuffled ORDER BY chrom,chromStart,_row_id;
