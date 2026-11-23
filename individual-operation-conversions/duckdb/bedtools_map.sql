-- Exact integer aggregates: a B interval overlaps A iff its start is
-- before A.end and its end is after A.start. Prefix differences count each
-- overlap once, including duplicate intervals, without enumerating all pairs.
SET asof_loop_join_threshold=0;
WITH starts AS MATERIALIZED (
 SELECT b.chromStart+g.base AS p,sum(b.score::HUGEINT) AS score,count(*) AS n
 FROM bed2 b JOIN genome_offsets g USING(chrom) GROUP BY p
),ends AS MATERIALIZED (
 SELECT b.chromEnd+g.base AS p,sum(b.score::HUGEINT) AS score,count(*) AS n
 FROM bed2 b JOIN genome_offsets g USING(chrom) GROUP BY p
),sp AS MATERIALIZED (
 SELECT p,sum(score) OVER(ORDER BY p) AS score,sum(n) OVER(ORDER BY p) AS n FROM starts
),ep AS MATERIALIZED (
 SELECT p,sum(score) OVER(ORDER BY p) AS score,sum(n) OVER(ORDER BY p) AS n FROM ends
),a AS MATERIALIZED (
 SELECT b._row_id,b.chromStart+g.base AS s,b.chromEnd+g.base AS e FROM bed1 b JOIN genome_offsets g USING(chrom)
),totals AS (
 SELECT a._row_id,COALESCE(sp.score,0)-COALESCE(ep.score,0) AS score,COALESCE(sp.n,0)-COALESCE(ep.n,0) AS n
 FROM a ASOF LEFT JOIN sp ON a.e>sp.p ASOF LEFT JOIN ep ON a.s>=ep.p
)
SELECT a.chrom,a.chromStart,a.chromEnd,a.name,a.score,a.strand,
 CASE WHEN t.n IS NULL OR t.n=0 THEN '.' ELSE printf('%.10g',t.score::DOUBLE/t.n::DOUBLE) END AS result
FROM bed1 a LEFT JOIN totals t USING(_row_id) ORDER BY a._row_id;
