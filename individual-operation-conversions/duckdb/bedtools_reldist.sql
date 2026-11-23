-- Strict bedtools 2.31.1 compatibility: narrow B summed endpoints to signed
-- 32-bit before division, including the native large-coordinate overflow behavior.
WITH a AS (SELECT chrom,(chromStart + chromEnd) // 2 AS mid FROM bed1),
b AS (
    SELECT chrom,
        (CASE WHEN summed >= 2147483648 THEN summed - 4294967296 ELSE summed END) // 2 AS mid,
        _row_id FROM (
            SELECT chrom,((chromStart::HUGEINT + chromEnd) % 4294967296)::BIGINT AS summed,_row_id
            FROM bed2
        )
),
first_two AS (
 SELECT chrom,min(mid) AS first_mid,list_extract(min(mid,2),2) AS second_mid FROM b GROUP BY chrom HAVING count(*)>=2
),
neighbors AS (
    SELECT a.mid,COALESCE(l.mid,f.first_mid) AS left_mid,
           CASE WHEN l.mid IS NULL THEN f.second_mid ELSE r.mid END AS right_mid
    FROM a
    ASOF LEFT JOIN b l ON a.chrom = l.chrom AND a.mid > l.mid
    ASOF LEFT JOIN b r ON a.chrom = r.chrom AND a.mid <= r.mid
    LEFT JOIN first_two f ON a.chrom = f.chrom
),
distances AS (
    SELECT CASE WHEN least(mid-left_mid,right_mid-mid) = 0 THEN 0.0
                ELSE least(mid-left_mid,right_mid-mid)::DOUBLE / (right_mid-left_mid) END AS distance
    FROM neighbors WHERE left_mid <= mid AND right_mid >= mid
),
bins AS (SELECT floor(distance * 100) / 100 AS reldist FROM distances),
counts AS (SELECT reldist,count(*) AS n FROM bins GROUP BY reldist)
SELECT printf('%.2f',reldist) AS reldist,n AS count,sum(n) OVER () AS total,
       printf('%.3f',n::DOUBLE / sum(n) OVER ()) AS fraction FROM counts ORDER BY reldist;
