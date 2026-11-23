-- Keep small estimated intermediates eligible for two-predicate IE_JOIN.
SET merge_join_threshold=0;
SET nested_loop_join_threshold=0;

-- Merge B once; each uncovered segment is a single output fragment.
CREATE OR REPLACE TEMP TABLE _bedtools_subtract_b AS
WITH b_marked AS NOT MATERIALIZED (
    SELECT chrom, chromStart, chromEnd, _row_id,
        CASE WHEN chromStart <= MAX(chromEnd) OVER (
            PARTITION BY chrom ORDER BY chromStart, chromEnd, _row_id
            ROWS BETWEEN UNBOUNDED PRECEDING AND 1 PRECEDING
        ) THEN 0 ELSE 1 END AS new_group
    FROM bed2
),
b_groups AS NOT MATERIALIZED (
    SELECT *, SUM(new_group) OVER (
        PARTITION BY chrom ORDER BY chromStart, chromEnd, _row_id
        ROWS UNBOUNDED PRECEDING
    ) AS group_id FROM b_marked
),
b_merged AS NOT MATERIALIZED (
    SELECT chrom, MIN(chromStart) AS chromStart, MAX(chromEnd) AS chromEnd
    FROM b_groups GROUP BY chrom, group_id
) SELECT * FROM b_merged;
WITH a_coords AS NOT MATERIALIZED (
    SELECT a.*,a.chromStart + c.base AS _start,a.chromEnd + c.base AS _end
    FROM bed1 a JOIN genome_offsets c USING (chrom)
),
b_coords AS NOT MATERIALIZED (
    SELECT b.*,b.chromStart + c.base AS _start,b.chromEnd + c.base AS _end
    FROM _bedtools_subtract_b b JOIN genome_offsets c USING (chrom)
),
overlap_regions AS NOT MATERIALIZED (
    SELECT a._row_id, greatest(a.chromStart,b.chromStart) AS s,
           least(a.chromEnd,b.chromEnd) AS e
    FROM a_coords a JOIN b_coords b ON a._start < b._end AND b._start < a._end
),
gaps AS NOT MATERIALIZED (
    SELECT _row_id, lag(e) OVER (PARTITION BY _row_id ORDER BY s) AS prev_end,
           s AS end_pos FROM overlap_regions
    UNION ALL SELECT _row_id, max(e), NULL FROM overlap_regions GROUP BY _row_id
),
fragments AS NOT MATERIALIZED (
    SELECT a._row_id, COALESCE(g.prev_end,a.chromStart) AS s,
           COALESCE(g.end_pos,a.chromEnd) AS e
    FROM bed1 a LEFT JOIN gaps g USING (_row_id)
)
SELECT a.chrom, f.s AS chromStart, f.e AS chromEnd, a.name, a.score, a.strand
FROM fragments f JOIN bed1 a USING (_row_id)
WHERE f.e > f.s ORDER BY a._row_id, f.s;
