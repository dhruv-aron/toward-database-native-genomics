-- GenomicSQLite 0.9.4 / SQLite SQL; use the bundled runtime.py helpers.
DROP TABLE IF EXISTS temp._annotate_a;
CREATE TEMP TABLE _annotate_a AS
WITH events AS (
 SELECT chrom,chromStart AS pos,1 AS starts,0 AS ends FROM bed1
 UNION ALL SELECT chrom,chromEnd,0,1 FROM bed1
), points AS (SELECT chrom,pos,sum(starts) AS starts,sum(ends) AS ends FROM events GROUP BY chrom,pos),
depth AS (
 SELECT *,sum(starts) OVER w AS nstarts,sum(ends) OVER w AS nends,sum(starts-ends) OVER w AS depth,
 lead(pos,1,pos) OVER w AS next_pos FROM points WINDOW w AS(PARTITION BY chrom ORDER BY pos ROWS UNBOUNDED PRECEDING)
)
SELECT *,coalesce(sum(CASE WHEN depth>0 THEN next_pos-pos ELSE 0 END) OVER(PARTITION BY chrom ORDER BY pos
 ROWS BETWEEN UNBOUNDED PRECEDING AND 1 PRECEDING),0) AS covered_before FROM depth;
CREATE UNIQUE INDEX _annotate_a_point ON _annotate_a(chrom,pos);

DROP TABLE IF EXISTS temp._annotate_b;
CREATE TEMP TABLE _annotate_b AS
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
CREATE UNIQUE INDEX _annotate_b_point ON _annotate_b(chrom,pos);

WITH a AS(
SELECT a._row_id,
 coalesce(e.nstarts-CASE WHEN e.pos=a.chromEnd THEN e.starts ELSE 0 END,0)-coalesce(s.nends,0) AS overlap_count,
 coalesce(e.covered_before+CASE WHEN e.depth>0 THEN a.chromEnd-e.pos ELSE 0 END,0)
 -coalesce(s.covered_before+CASE WHEN s.depth>0 THEN a.chromStart-s.pos ELSE 0 END,0) AS bases_covered
FROM bed a
LEFT JOIN _annotate_a s ON s.chrom=a.chrom AND s.pos=(SELECT max(pos) FROM _annotate_a WHERE chrom=a.chrom AND pos<=a.chromStart)
LEFT JOIN _annotate_a e ON e.chrom=a.chrom AND e.pos=(SELECT max(pos) FROM _annotate_a WHERE chrom=a.chrom AND pos<=a.chromEnd)
),b AS(
SELECT a._row_id,
 coalesce(e.nstarts-CASE WHEN e.pos=a.chromEnd THEN e.starts ELSE 0 END,0)-coalesce(s.nends,0) AS overlap_count,
 coalesce(e.covered_before+CASE WHEN e.depth>0 THEN a.chromEnd-e.pos ELSE 0 END,0)
 -coalesce(s.covered_before+CASE WHEN s.depth>0 THEN a.chromStart-s.pos ELSE 0 END,0) AS bases_covered
FROM bed a
LEFT JOIN _annotate_b s ON s.chrom=a.chrom AND s.pos=(SELECT max(pos) FROM _annotate_b WHERE chrom=a.chrom AND pos<=a.chromStart)
LEFT JOIN _annotate_b e ON e.chrom=a.chrom AND e.pos=(SELECT max(pos) FROM _annotate_b WHERE chrom=a.chrom AND pos<=a.chromEnd)
)
SELECT m.chrom,m.chromStart,m.chromEnd,m.name,m.score,m.strand,gs_printf('%.6f',gs_div(a.bases_covered,m.chromEnd-m.chromStart)) AS frac_a,
 gs_printf('%.6f',gs_div(b.bases_covered,m.chromEnd-m.chromStart)) AS frac_b
FROM bed m JOIN a USING(_row_id) JOIN b USING(_row_id) ORDER BY m.chrom,gs_bin(m.chromStart,m.chromEnd),m._row_id;
