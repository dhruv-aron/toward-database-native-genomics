-- GenomicSQLite 0.9.4 / SQLite SQL; use the bundled runtime.py helpers.
SELECT b.chrom,
       min(g.size - 1, max(0,b.chromStart + CASE WHEN b.strand = '-' THEN -50 ELSE 100 END)) AS chromStart,
       min(g.size, max(1,b.chromEnd + CASE WHEN b.strand = '-' THEN -50 ELSE 100 END)) AS chromEnd,
       b.name,b.score,b.strand
FROM bed b JOIN genome g USING (chrom) ORDER BY b._row_id;
