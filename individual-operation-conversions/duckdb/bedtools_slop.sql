SELECT b.chrom, greatest(0,b.chromStart - 100) AS chromStart,
       least(g.size,b.chromEnd + 100) AS chromEnd, b.name,b.score,b.strand
FROM bed b JOIN genome g USING (chrom) ORDER BY b._row_id;
