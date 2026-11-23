-- GenomicSQLite 0.9.4 / SQLite SQL; use the bundled runtime.py helpers.
WITH flanks AS (
    SELECT b.chrom,max(0,b.chromStart - 100) AS s,b.chromStart AS e,
           b.name,b.score,b.strand,b._row_id,1 AS side
    FROM bed b JOIN genome g USING (chrom)
    UNION ALL
    SELECT b.chrom,b.chromEnd,min(g.size,b.chromEnd + 100),
           b.name,b.score,b.strand,b._row_id,2
    FROM bed b JOIN genome g USING (chrom)
)
SELECT chrom,s AS chromStart,e AS chromEnd,name,score,strand
FROM flanks WHERE e > s ORDER BY _row_id,side;
