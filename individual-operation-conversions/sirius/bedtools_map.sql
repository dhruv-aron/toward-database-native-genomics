-- Requires the separately timed GPU bounds guard in benchmark_resident.py.
-- Positive, nonnegative-coordinate intervals of length <= 128 can overlap
-- only intervals whose starting bins differ by at most one. Every B record
-- belongs to one bin, so the three disjoint probes preserve pair multiplicity.
WITH a AS MATERIALIZED (
    SELECT b._row_id AS a_id,b.chrom,b.chromStart AS s,b.chromEnd AS e
    FROM bed1 b JOIN genome_offsets g USING(chrom)
), b AS MATERIALIZED (
    SELECT b.chrom,b.chromStart AS s,b.chromEnd AS e,b.score,
           b.chromStart//128 AS cell
    FROM bed2 b JOIN genome_offsets g USING(chrom)
), probes AS (
    SELECT *,s//128-1 AS cell FROM a
    UNION ALL SELECT *,s//128 AS cell FROM a
    UNION ALL SELECT *,s//128+1 AS cell FROM a
), means AS (
    SELECT p.a_id,avg(b.score) AS mean
    FROM probes p JOIN b ON p.chrom=b.chrom AND p.cell=b.cell
    WHERE p.s<b.e AND b.s<p.e GROUP BY p.a_id
)
SELECT a.chrom,a.chromStart,a.chromEnd,a.name,a.score,a.strand,m.mean AS result
FROM bed1 a LEFT JOIN means m ON a._row_id=m.a_id ORDER BY a._row_id;
