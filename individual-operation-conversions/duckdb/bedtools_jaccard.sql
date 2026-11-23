-- Keep small estimated intermediates eligible for two-predicate IE_JOIN.
SET merge_join_threshold=0;
SET nested_loop_join_threshold=0;

-- Materialize each merged set once; table statistics keep IE_JOIN available.
CREATE OR REPLACE TEMP TABLE _bedtools_jaccard_a AS
WITH a_marked AS NOT MATERIALIZED (
    SELECT chrom, chromStart, chromEnd, _row_id,
        CASE WHEN chromStart <= MAX(chromEnd) OVER (
            PARTITION BY chrom ORDER BY chromStart
            ROWS BETWEEN UNBOUNDED PRECEDING AND 1 PRECEDING
        ) THEN 0 ELSE 1 END AS new_group
    FROM bed1
),
a_groups AS NOT MATERIALIZED (
    SELECT *, SUM(new_group) OVER (
        PARTITION BY chrom ORDER BY chromStart
        RANGE UNBOUNDED PRECEDING
    )::BIGINT AS group_id FROM a_marked
),
a_merged AS NOT MATERIALIZED (
    SELECT chrom, MIN(chromStart) AS chromStart, MAX(chromEnd) AS chromEnd
    FROM a_groups GROUP BY chrom, group_id
) SELECT * FROM a_merged;
CREATE OR REPLACE TEMP TABLE _bedtools_jaccard_b AS
WITH b_marked AS NOT MATERIALIZED (
    SELECT chrom, chromStart, chromEnd, _row_id,
        CASE WHEN chromStart <= MAX(chromEnd) OVER (
            PARTITION BY chrom ORDER BY chromStart
            ROWS BETWEEN UNBOUNDED PRECEDING AND 1 PRECEDING
        ) THEN 0 ELSE 1 END AS new_group
    FROM bed2
),
b_groups AS NOT MATERIALIZED (
    SELECT *, SUM(new_group) OVER (
        PARTITION BY chrom ORDER BY chromStart
        RANGE UNBOUNDED PRECEDING
    )::BIGINT AS group_id FROM b_marked
),
b_merged AS NOT MATERIALIZED (
    SELECT chrom, MIN(chromStart) AS chromStart, MAX(chromEnd) AS chromEnd
    FROM b_groups GROUP BY chrom, group_id
) SELECT * FROM b_merged;
WITH a_coords AS NOT MATERIALIZED (
    SELECT a.*,a.chromStart + c.base AS _start,a.chromEnd + c.base AS _end
    FROM _bedtools_jaccard_a a JOIN genome_offsets c USING (chrom)
),
b_coords AS NOT MATERIALIZED (
    SELECT b.*,b.chromStart + c.base AS _start,b.chromEnd + c.base AS _end
    FROM _bedtools_jaccard_b b JOIN genome_offsets c USING (chrom)
),
intersection AS NOT MATERIALIZED (
    SELECT COALESCE(sum(least(a.chromEnd,b.chromEnd) - greatest(a.chromStart,b.chromStart)),0) AS bases,
           count(*) AS n
    FROM a_coords a JOIN b_coords b ON a._start < b._end AND b._start < a._end
),
totals AS NOT MATERIALIZED (
    SELECT COALESCE((SELECT sum(chromEnd - chromStart) FROM _bedtools_jaccard_a),0)
         + COALESCE((SELECT sum(chromEnd - chromStart) FROM _bedtools_jaccard_b),0) - bases AS union_bases,
           bases, n FROM intersection
)
SELECT bases AS intersection, union_bases AS "union",
       CASE WHEN union_bases = 0 THEN 'nan' ELSE printf('%.6g', bases::DOUBLE / union_bases) END AS jaccard,
       n AS n_intersections FROM totals;
