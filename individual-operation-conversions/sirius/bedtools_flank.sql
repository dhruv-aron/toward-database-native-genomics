WITH inputs AS MATERIALIZED (
 SELECT b.*,g.size FROM bed b JOIN genome g USING(chrom) WHERE b._row_id>=__LO__ AND b._row_id<__HI__)
SELECT b.chrom,
 CASE WHEN t.side=1 THEN CASE WHEN b.chromStart<100 THEN 0 ELSE b.chromStart-100 END ELSE b.chromEnd END::INTEGER AS chromStart,
 CASE WHEN t.side=1 THEN b.chromStart ELSE CASE WHEN b.chromEnd+100>b.size THEN b.size ELSE b.chromEnd+100 END END::INTEGER AS chromEnd,
 b.name,b.score::INTEGER AS score,b.strand
FROM inputs b JOIN opt_sides t ON b._row_id%1=t.k
WHERE (t.side=1 AND b.chromStart>0) OR (t.side=2 AND b.chromEnd<b.size)
ORDER BY b._row_id*2+t.side;
