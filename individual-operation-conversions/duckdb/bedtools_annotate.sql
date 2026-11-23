WITH a_events AS (SELECT chrom,chromStart AS pos,1 AS delta FROM bed1 UNION ALL SELECT chrom,chromEnd,-1 FROM bed1),
a_points AS (SELECT chrom,pos,sum(delta)::BIGINT AS delta FROM a_events GROUP BY chrom,pos),
a_depth AS (SELECT chrom,pos,(sum(delta) OVER w)::BIGINT AS depth,lead(pos,1,pos) OVER w AS next_pos FROM a_points
 WINDOW w AS (PARTITION BY chrom ORDER BY pos ROWS UNBOUNDED PRECEDING)),
a_profile AS MATERIALIZED (SELECT chrom,pos,depth,COALESCE(sum(CASE WHEN depth>0 THEN next_pos-pos ELSE 0 END)
 OVER (PARTITION BY chrom ORDER BY pos ROWS BETWEEN UNBOUNDED PRECEDING AND 1 PRECEDING),0)::BIGINT AS covered_before FROM a_depth),
a_coverage AS (SELECT a._row_id,
 COALESCE(e.covered_before+CASE WHEN e.depth>0 THEN a.chromEnd-e.pos ELSE 0 END,0)-
 COALESCE(s.covered_before+CASE WHEN s.depth>0 THEN a.chromStart-s.pos ELSE 0 END,0) AS bases_covered
 FROM bed a ASOF LEFT JOIN a_profile s ON a.chrom=s.chrom AND a.chromStart>=s.pos
 ASOF LEFT JOIN a_profile e ON a.chrom=e.chrom AND a.chromEnd>=e.pos),
b_events AS (SELECT chrom,chromStart AS pos,1 AS delta FROM bed2 UNION ALL SELECT chrom,chromEnd,-1 FROM bed2),
b_points AS (SELECT chrom,pos,sum(delta)::BIGINT AS delta FROM b_events GROUP BY chrom,pos),
b_depth AS (SELECT chrom,pos,(sum(delta) OVER w)::BIGINT AS depth,lead(pos,1,pos) OVER w AS next_pos FROM b_points
 WINDOW w AS (PARTITION BY chrom ORDER BY pos ROWS UNBOUNDED PRECEDING)),
b_profile AS MATERIALIZED (SELECT chrom,pos,depth,COALESCE(sum(CASE WHEN depth>0 THEN next_pos-pos ELSE 0 END)
 OVER (PARTITION BY chrom ORDER BY pos ROWS BETWEEN UNBOUNDED PRECEDING AND 1 PRECEDING),0)::BIGINT AS covered_before FROM b_depth),
b_coverage AS (SELECT a._row_id,
 COALESCE(e.covered_before+CASE WHEN e.depth>0 THEN a.chromEnd-e.pos ELSE 0 END,0)-
 COALESCE(s.covered_before+CASE WHEN s.depth>0 THEN a.chromStart-s.pos ELSE 0 END,0) AS bases_covered
 FROM bed a ASOF LEFT JOIN b_profile s ON a.chrom=s.chrom AND a.chromStart>=s.pos
 ASOF LEFT JOIN b_profile e ON a.chrom=e.chrom AND a.chromEnd>=e.pos),
binned AS (SELECT *,CASE WHEN (chromStart >> 14) = ((chromEnd-1) >> 14) THEN 299503 + (chromStart >> 14) WHEN (chromStart >> 17) = ((chromEnd-1) >> 17) THEN 37359 + (chromStart >> 17) WHEN (chromStart >> 20) = ((chromEnd-1) >> 20) THEN 4681 + (chromStart >> 20) WHEN (chromStart >> 23) = ((chromEnd-1) >> 23) THEN 585 + (chromStart >> 23) WHEN (chromStart >> 26) = ((chromEnd-1) >> 26) THEN 73 + (chromStart >> 26) WHEN (chromStart >> 29) = ((chromEnd-1) >> 29) THEN 9 + (chromStart >> 29) WHEN (chromStart >> 32) = ((chromEnd-1) >> 32) THEN 1 + (chromStart >> 32) WHEN (chromStart >> 35) = ((chromEnd-1) >> 35) THEN 0 + (chromStart >> 35) ELSE error('annotate: interval exceeds native binning range') END AS _bin FROM bed)
SELECT m.chrom, m.chromStart, m.chromEnd, m.name, m.score, m.strand,
       printf('%.6f',a.bases_covered::DOUBLE / (m.chromEnd - m.chromStart)) AS frac_a,
       printf('%.6f',b.bases_covered::DOUBLE / (m.chromEnd - m.chromStart)) AS frac_b
FROM binned m JOIN a_coverage a USING (_row_id) JOIN b_coverage b USING (_row_id)
ORDER BY m.chrom,m._bin,m._row_id;
