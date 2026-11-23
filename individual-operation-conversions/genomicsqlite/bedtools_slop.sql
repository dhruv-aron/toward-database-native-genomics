-- GenomicSQLite 0.9.4 / SQLite SQL; use the bundled runtime.py helpers.
SELECT b.chrom, max(0,b.chromStart - 100) AS chromStart,
       min(g.size,b.chromEnd + 100) AS chromEnd, b.name,b.score,b.strand
FROM bed b JOIN genome g USING (chrom) ORDER BY b._row_id;
