WITH b_marked AS (
    SELECT chrom, chromStart, chromEnd, _row_id,
        CASE WHEN chromStart <= MAX(chromEnd) OVER (
            PARTITION BY chrom ORDER BY chromStart
            ROWS BETWEEN UNBOUNDED PRECEDING AND 1 PRECEDING
        ) THEN 0 ELSE 1 END AS new_group
    FROM bed
),
b_groups AS (
    SELECT *, SUM(new_group) OVER (
        PARTITION BY chrom ORDER BY chromStart
        RANGE UNBOUNDED PRECEDING
    )::BIGINT AS group_id FROM b_marked
),
b_merged AS (
    SELECT chrom, MIN(chromStart) AS chromStart, MAX(chromEnd) AS chromEnd
    FROM b_groups GROUP BY chrom, group_id
),
gaps AS (
    SELECT chrom,lag(chromEnd,1,0) OVER (PARTITION BY chrom ORDER BY chromStart) AS s,
           chromStart AS e FROM b_merged
),
tails AS (SELECT chrom,max(chromEnd) AS last_end FROM b_merged GROUP BY chrom),
results AS (
    SELECT chrom,s,e FROM gaps WHERE e > s
    UNION ALL
    SELECT g.chrom,COALESCE(t.last_end,0),g.size FROM genome g LEFT JOIN tails t USING (chrom)
    WHERE COALESCE(t.last_end,0) < g.size
)
SELECT r.chrom,r.s AS chromStart,r.e AS chromEnd FROM results r
JOIN genome g USING (chrom) ORDER BY g._row_id,r.s;
