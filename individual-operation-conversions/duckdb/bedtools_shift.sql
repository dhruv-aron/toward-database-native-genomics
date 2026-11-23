SELECT b.chrom,
       least(g.size - 1, greatest(0,b.chromStart + CASE WHEN b.strand = '-' THEN -50 ELSE 100 END)) AS chromStart,
       least(g.size, greatest(1,b.chromEnd + CASE WHEN b.strand = '-' THEN -50 ELSE 100 END)) AS chromEnd,
       b.name,b.score,b.strand
FROM bed b JOIN genome g USING (chrom) ORDER BY b._row_id;
