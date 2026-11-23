-- GenomicSQLite 0.9.4 / SQLite SQL; use the bundled runtime.py helpers.
WITH RECURSIVE windows(id,chrom,s,e) AS(
 SELECT _row_id,chrom,chromStart,chromEnd FROM bed
 UNION ALL SELECT id,chrom,s+1000,e FROM windows WHERE s+1000<e
) SELECT chrom,s AS chromStart,min(s+1000,e) AS chromEnd FROM windows ORDER BY id,s;
