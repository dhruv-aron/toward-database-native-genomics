WITH b_events AS (
    SELECT chrom, chromStart AS pos, 1 AS starts, 0 AS ends FROM bed2
    UNION ALL
    SELECT chrom, chromEnd AS pos, 0 AS starts, 1 AS ends FROM bed2
),
b_points AS (
    SELECT chrom, pos, SUM(starts)::BIGINT AS starts, SUM(ends)::BIGINT AS ends
    FROM b_events GROUP BY chrom, pos
),
b_depth AS (
    SELECT *,
        (SUM(starts) OVER w)::BIGINT AS nstarts, (SUM(ends) OVER w)::BIGINT AS nends,
        (SUM(starts - ends) OVER w)::BIGINT AS depth,
        LEAD(pos, 1, pos) OVER w AS next_pos
    FROM b_points
    WINDOW w AS (PARTITION BY chrom ORDER BY pos ROWS UNBOUNDED PRECEDING)
),
b_profile AS (
    SELECT *, COALESCE(SUM(CASE WHEN depth > 0 THEN next_pos - pos ELSE 0 END)
        OVER (PARTITION BY chrom ORDER BY pos
              ROWS BETWEEN UNBOUNDED PRECEDING AND 1 PRECEDING), 0)::BIGINT AS covered_before
    FROM b_depth
),
b_coverage AS (
    SELECT a._row_id,
        (COALESCE(e.nstarts - CASE WHEN e.pos = a.chromEnd THEN e.starts ELSE 0 END, 0)
            - COALESCE(s.nends, 0))::HUGEINT AS overlap_count,
        (COALESCE(e.covered_before + CASE WHEN e.depth > 0 THEN a.chromEnd - e.pos ELSE 0 END, 0)
            - COALESCE(s.covered_before + CASE WHEN s.depth > 0 THEN a.chromStart - s.pos ELSE 0 END, 0))
            ::HUGEINT AS bases_covered
    FROM bed1 a
    ASOF LEFT JOIN b_profile s ON a.chrom = s.chrom AND a.chromStart >= s.pos
    ASOF LEFT JOIN b_profile e ON a.chrom = e.chrom AND a.chromEnd >= e.pos
)
SELECT a.chrom, a.chromStart, a.chromEnd, a.name, a.score, a.strand,
       b.overlap_count, b.bases_covered, a.chromEnd - a.chromStart AS interval_length,
       printf('%.7f',(b.bases_covered::FLOAT / (a.chromEnd - a.chromStart)::FLOAT)::FLOAT::DOUBLE) AS frac_covered
FROM bed1 a JOIN b_coverage b USING (_row_id) ORDER BY a._row_id;
