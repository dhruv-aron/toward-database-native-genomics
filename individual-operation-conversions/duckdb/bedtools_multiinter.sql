-- Sweep events, then coalesce adjacent segments with identical file membership.
-- Native 2.31.1 crashes on two empty files; reject that undefined case explicitly.
SELECT CASE WHEN NOT EXISTS (SELECT 1 FROM bed1) AND NOT EXISTS (SELECT 1 FROM bed2)
    THEN error('multiinter requires at least one interval') ELSE 'ok' END AS validation;
WITH RECURSIVE a_chroms AS (
    SELECT chrom,row_number() OVER (ORDER BY ord) AS idx
    FROM (SELECT chrom,min(_row_id) AS ord FROM bed1 GROUP BY chrom)
), b_chroms AS (
    SELECT chrom,row_number() OVER (ORDER BY ord) AS idx
    FROM (SELECT chrom,min(_row_id) AS ord FROM bed2 GROUP BY chrom)
),
chrom_stream(step,ai,bi,chrom,a_used,b_used) AS (
    SELECT 0,1::BIGINT,1::BIGINT,NULL::VARCHAR,NULL::BIGINT,NULL::BIGINT
    UNION ALL
    SELECT s.step+1,s.ai + CASE WHEN a.chrom = least(a.chrom,b.chrom) THEN 1 ELSE 0 END,
           s.bi + CASE WHEN b.chrom = least(a.chrom,b.chrom) THEN 1 ELSE 0 END,
           least(a.chrom,b.chrom),
           CASE WHEN a.chrom = least(a.chrom,b.chrom) THEN a.idx END,
           CASE WHEN b.chrom = least(a.chrom,b.chrom) THEN b.idx END
    FROM chrom_stream s LEFT JOIN a_chroms a ON s.ai = a.idx
    LEFT JOIN b_chroms b ON s.bi = b.idx WHERE a.chrom IS NOT NULL OR b.chrom IS NOT NULL
),
input_intervals AS (
 SELECT s.step,a.chromStart,a.chromEnd,1 AS file FROM bed1 a JOIN a_chroms c USING(chrom) JOIN chrom_stream s ON s.a_used=c.idx
 UNION ALL SELECT s.step,b.chromStart,b.chromEnd,2 AS file FROM bed2 b JOIN b_chroms c USING(chrom) JOIN chrom_stream s ON s.b_used=c.idx
), events AS (
 SELECT step,chromStart AS pos,(file=1)::INTEGER AS d1,(file=2)::INTEGER AS d2 FROM input_intervals
 UNION ALL SELECT step,chromEnd,-(file=1)::INTEGER,-(file=2)::INTEGER FROM input_intervals
), points AS (SELECT step,pos,sum(d1) AS d1,sum(d2) AS d2 FROM events GROUP BY step,pos),
 depths AS (
 SELECT *,lead(pos) OVER w AS e,sum(d1) OVER w AS depth1,sum(d2) OVER w AS depth2
 FROM points WINDOW w AS (PARTITION BY step ORDER BY pos ROWS UNBOUNDED PRECEDING)
), grouped AS (
 SELECT step,pos AS s,e,(depth1>0)::INTEGER AS f1,(depth2>0)::INTEGER AS f2,
 sum(CASE WHEN (depth1>0)<>(depth1-d1>0) OR (depth2>0)<>(depth2-d2>0) THEN 1 ELSE 0 END)
 OVER (PARTITION BY step ORDER BY pos ROWS UNBOUNDED PRECEDING) AS grp FROM depths
)
SELECT c.chrom,min(g.s) AS chromStart,max(g.e) AS chromEnd,g.f1+g.f2 AS num_sources,
 CASE WHEN g.f1=1 AND g.f2=1 THEN '1,2' WHEN g.f1=1 THEN '1' ELSE '2' END AS source_list,g.f1 AS file1,g.f2 AS file2
FROM grouped g JOIN chrom_stream c ON g.step=c.step WHERE g.e>g.s AND g.f1+g.f2>0
GROUP BY g.step,c.chrom,g.grp,g.f1,g.f2 ORDER BY g.step,chromStart;
