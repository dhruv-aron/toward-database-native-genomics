-- GenomicSQLite 0.9.4 / SQLite SQL; use the bundled runtime.py helpers.
SELECT gs_require(EXISTS(SELECT 1 FROM bed1) OR EXISTS(SELECT 1 FROM bed2),'multiinter requires at least one interval');
WITH RECURSIVE a_chroms AS (
    SELECT chrom,row_number() OVER (ORDER BY ord) AS idx
    FROM (SELECT chrom,min(_row_id) AS ord FROM bed1 GROUP BY chrom)
), b_chroms AS (
    SELECT chrom,row_number() OVER (ORDER BY ord) AS idx
    FROM (SELECT chrom,min(_row_id) AS ord FROM bed2 GROUP BY chrom)
),
chrom_stream(step,ai,bi,chrom,a_used,b_used) AS (
    SELECT 0,1,1,NULL,NULL,NULL
    UNION ALL
    SELECT s.step+1,s.ai + CASE WHEN a.chrom = gs_least(a.chrom,b.chrom) THEN 1 ELSE 0 END,
           s.bi + CASE WHEN b.chrom = gs_least(a.chrom,b.chrom) THEN 1 ELSE 0 END,
           gs_least(a.chrom,b.chrom),
           CASE WHEN a.chrom = gs_least(a.chrom,b.chrom) THEN a.idx END,
           CASE WHEN b.chrom = gs_least(a.chrom,b.chrom) THEN b.idx END
    FROM chrom_stream s LEFT JOIN a_chroms a ON s.ai = a.idx
    LEFT JOIN b_chroms b ON s.bi = b.idx WHERE a.chrom IS NOT NULL OR b.chrom IS NOT NULL
),
input_intervals AS (
    SELECT a.*,s.step,1 AS file FROM bed1 a JOIN a_chroms c USING (chrom)
    JOIN chrom_stream s ON s.a_used = c.idx
    UNION ALL
    SELECT b.*,s.step,2 FROM bed2 b JOIN b_chroms c USING (chrom)
    JOIN chrom_stream s ON s.b_used = c.idx
),
events AS (
    SELECT step,chrom,chromStart AS pos,(file=1) AS d1,(file=2) AS d2 FROM input_intervals
    UNION ALL
    SELECT step,chrom,chromEnd,-(file=1),-(file=2) FROM input_intervals
),
points AS (SELECT step,chrom,pos,sum(d1) AS d1,sum(d2) AS d2 FROM events GROUP BY step,chrom,pos),
segments AS (
    SELECT step,chrom, pos AS s, lead(pos) OVER depth_window AS e,
        (sum(d1) OVER depth_window > 0) AS f1, (sum(d2) OVER depth_window > 0) AS f2
    FROM points WINDOW depth_window AS (PARTITION BY step,chrom ORDER BY pos ROWS UNBOUNDED PRECEDING)
),
marked AS (
    SELECT *, CASE WHEN lag(f1) OVER membership_window = f1 AND lag(f2) OVER membership_window = f2
        THEN 0 ELSE 1 END AS new_group FROM segments
    WINDOW membership_window AS (PARTITION BY step,chrom ORDER BY s)
),
grouped AS (
    SELECT *, sum(new_group) OVER (PARTITION BY step,chrom ORDER BY s ROWS UNBOUNDED PRECEDING) AS grp
    FROM marked
)
SELECT chrom, min(s) AS chromStart, max(e) AS chromEnd, f1 + f2 AS num_sources,
       CASE WHEN f1 = 1 AND f2 = 1 THEN '1,2' WHEN f1 = 1 THEN '1' ELSE '2' END AS source_list,
       f1 AS file1, f2 AS file2
FROM grouped WHERE e > s AND f1 + f2 > 0 GROUP BY step,chrom,grp,f1,f2
ORDER BY step,chromStart;
