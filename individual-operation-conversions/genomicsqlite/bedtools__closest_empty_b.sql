-- GenomicSQLite 0.9.4 / SQLite SQL; use the bundled runtime.py helpers.
SELECT chrom,chromStart,chromEnd,name,score,strand,'.' AS b_chrom,-1 AS b_start,-1 AS b_end FROM bed1 ORDER BY _row_id;
