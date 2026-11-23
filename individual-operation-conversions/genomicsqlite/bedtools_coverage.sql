-- GenomicSQLite 0.9.4 / SQLite SQL; use the bundled runtime.py helpers.
DROP TABLE IF EXISTS temp._coverage_profile;
CREATE TEMP TABLE _coverage_profile AS
WITH events AS (
 SELECT chrom,chromStart AS pos,1 AS starts,0 AS ends FROM bed2
 UNION ALL SELECT chrom,chromEnd,0,1 FROM bed2
), points AS (SELECT chrom,pos,sum(starts) AS starts,sum(ends) AS ends FROM events GROUP BY chrom,pos),
depth AS (
 SELECT *,sum(starts) OVER w AS nstarts,sum(ends) OVER w AS nends,sum(starts-ends) OVER w AS depth,
 lead(pos,1,pos) OVER w AS next_pos FROM points WINDOW w AS(PARTITION BY chrom ORDER BY pos ROWS UNBOUNDED PRECEDING)
)
SELECT *,coalesce(sum(CASE WHEN depth>0 THEN next_pos-pos ELSE 0 END) OVER(PARTITION BY chrom ORDER BY pos
 ROWS BETWEEN UNBOUNDED PRECEDING AND 1 PRECEDING),0) AS covered_before FROM depth;
CREATE UNIQUE INDEX _coverage_profile_point ON _coverage_profile(chrom,pos);

WITH c AS(
SELECT a._row_id,
 coalesce(e.nstarts-CASE WHEN e.pos=a.chromEnd THEN e.starts ELSE 0 END,0)-coalesce(s.nends,0) AS overlap_count,
 coalesce(e.covered_before+CASE WHEN e.depth>0 THEN a.chromEnd-e.pos ELSE 0 END,0)
 -coalesce(s.covered_before+CASE WHEN s.depth>0 THEN a.chromStart-s.pos ELSE 0 END,0) AS bases_covered
FROM bed1 a
LEFT JOIN _coverage_profile s ON s.chrom=a.chrom AND s.pos=(SELECT max(pos) FROM _coverage_profile WHERE chrom=a.chrom AND pos<=a.chromStart)
LEFT JOIN _coverage_profile e ON e.chrom=a.chrom AND e.pos=(SELECT max(pos) FROM _coverage_profile WHERE chrom=a.chrom AND pos<=a.chromEnd)
)
SELECT a.chrom,a.chromStart,a.chromEnd,a.name,a.score,a.strand,c.overlap_count,c.bases_covered,a.chromEnd-a.chromStart AS length,
 gs_printf('%.7f',gs_f32_div(c.bases_covered,a.chromEnd-a.chromStart)) AS fraction
FROM bed1 a JOIN c USING(_row_id) ORDER BY a._row_id;
