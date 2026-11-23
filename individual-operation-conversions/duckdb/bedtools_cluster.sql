WITH marked AS (
 SELECT _row_id,CASE WHEN chromStart<=max(chromEnd) OVER(PARTITION BY chrom ORDER BY chromStart,_row_id ROWS BETWEEN UNBOUNDED PRECEDING AND 1 PRECEDING) THEN 0 ELSE 1 END AS new_cluster FROM bed
),clusters AS (
 SELECT _row_id,(sum(new_cluster) OVER(ORDER BY _row_id ROWS UNBOUNDED PRECEDING))::BIGINT AS cluster_id FROM marked
)
SELECT b.chrom,b.chromStart,b.chromEnd,b.name,b.score,b.strand,c.cluster_id::HUGEINT AS cluster_id
FROM bed b JOIN clusters c USING(_row_id) ORDER BY b._row_id;
