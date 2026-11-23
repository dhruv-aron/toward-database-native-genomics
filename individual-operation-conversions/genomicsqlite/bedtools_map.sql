-- GenomicSQLite 0.9.4 / SQLite SQL; use the bundled runtime.py helpers.
WITH mapped AS(SELECT a._row_id,avg(b.score) AS mean FROM bed1 a JOIN bed2 b ON b.rowid IN genomic_range_rowids('bed2',a.chrom,a.chromStart,a.chromEnd) AND CAST(b.chrom AS BLOB)=CAST(a.chrom AS BLOB) AND b.chromStart<a.chromEnd AND b.chromEnd>a.chromStart GROUP BY a._row_id)
SELECT a.chrom,a.chromStart,a.chromEnd,a.name,a.score,a.strand,CASE WHEN m._row_id IS NULL THEN '.' ELSE gs_printf('%.10g',m.mean) END AS result FROM bed1 a LEFT JOIN mapped m USING(_row_id) ORDER BY a._row_id;
