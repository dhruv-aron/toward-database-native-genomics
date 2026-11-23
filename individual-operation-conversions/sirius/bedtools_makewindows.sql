-- Sirius stable 8d17afec / DuckDB 1.5.6. Run prepare_rewrites.prepare() before loading Sirius.
-- sirius_numbers is a primitive 0..N sequence loaded by prepare_rewrites.py.
SELECT b.chrom,b.chromStart+n.n*1000 AS chromStart,
        CASE WHEN b.chromStart+(n.n+1)*1000>b.chromEnd THEN b.chromEnd ELSE b.chromStart+(n.n+1)*1000 END AS chromEnd
        FROM bed b JOIN sirius_numbers n ON n.n<=(b.chromEnd-b.chromStart-1)//1000 ORDER BY b._row_id,n.n;
