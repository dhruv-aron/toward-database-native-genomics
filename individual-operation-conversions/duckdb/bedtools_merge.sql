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
chrom_order AS (SELECT chrom,min(_row_id) AS ord FROM bed GROUP BY chrom)
SELECT b.* FROM b_merged b JOIN chrom_order c USING (chrom) ORDER BY c.ord,b.chromStart;
