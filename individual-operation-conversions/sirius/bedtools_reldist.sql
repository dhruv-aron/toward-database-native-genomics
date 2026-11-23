WITH _sirius_reldist_a AS MATERIALIZED (
SELECT *, (chromStart+chromEnd)//2 AS mid FROM bed1
),
_sirius_reldist_b AS MATERIALIZED (
SELECT *,
        (CASE WHEN summed>=2147483648 THEN summed-4294967296 ELSE summed END)//2 AS mid FROM (
        SELECT *,((chromStart%4294967296+chromEnd%4294967296)%4294967296)::BIGINT AS summed FROM bed2) t
),
_sirius_reldist_b_points AS MATERIALIZED (
SELECT chrom,mid+2147483648 AS pos FROM _sirius_reldist_b GROUP BY chrom,mid
),
_sirius_reldist_b_reverse AS MATERIALIZED (
SELECT chrom,4294967295-pos AS pos FROM _sirius_reldist_b_points
),
_sirius_reldist_a_points AS MATERIALIZED (
SELECT chrom,mid+2147483648 AS pos FROM _sirius_reldist_a
        WHERE mid<=2147483647 GROUP BY chrom,mid
),
_sirius_reldist_a_reverse AS MATERIALIZED (
SELECT chrom,4294967295-pos AS pos FROM _sirius_reldist_a_points
),
_sirius_reldist_prev AS MATERIALIZED (
WITH point_input AS MATERIALIZED (SELECT * FROM _sirius_reldist_b_reverse),
request_input AS MATERIALIZED (SELECT * FROM _sirius_reldist_a_reverse),
node0 AS MATERIALIZED (SELECT chrom,pos//16 AS parent,pos%16 AS child,pos FROM point_input),
node1 AS MATERIALIZED (SELECT chrom,parent//16 AS parent,parent%16 AS child,min(pos) AS pos FROM node0 GROUP BY 1,2,3),
node2 AS MATERIALIZED (SELECT chrom,parent//16 AS parent,parent%16 AS child,min(pos) AS pos FROM node1 GROUP BY 1,2,3),
node3 AS MATERIALIZED (SELECT chrom,parent//16 AS parent,parent%16 AS child,min(pos) AS pos FROM node2 GROUP BY 1,2,3),
node4 AS MATERIALIZED (SELECT chrom,parent//16 AS parent,parent%16 AS child,min(pos) AS pos FROM node3 GROUP BY 1,2,3),
node5 AS MATERIALIZED (SELECT chrom,parent//16 AS parent,parent%16 AS child,min(pos) AS pos FROM node4 GROUP BY 1,2,3),
node6 AS MATERIALIZED (SELECT chrom,parent//16 AS parent,parent%16 AS child,min(pos) AS pos FROM node5 GROUP BY 1,2,3),
node7 AS MATERIALIZED (SELECT chrom,parent//16 AS parent,parent%16 AS child,min(pos) AS pos FROM node6 GROUP BY 1,2,3),
req0 AS MATERIALIZED (SELECT chrom,pos,pos//16 AS parent,pos%16 AS child FROM request_input),
candidates0 AS MATERIALIZED (
            SELECT p.chrom,p.pos AS s,p.child AS pc,b.child AS bc,b.pos AS e
            FROM req0 p JOIN node0 b ON p.chrom=b.chrom AND p.parent=b.parent
            WHERE p.child<15 AND b.child>0),
hit0 AS MATERIALIZED (SELECT chrom,s,min(e) AS e FROM candidates0 WHERE pc<bc GROUP BY chrom,s),
req1 AS MATERIALIZED (
                SELECT p.chrom,p.pos,p.pos//256 AS parent,(p.pos//16)%16 AS child
                FROM req0 p LEFT JOIN hit0 h ON p.chrom=h.chrom AND p.pos=h.s WHERE h.s IS NULL),
candidates1 AS MATERIALIZED (
            SELECT p.chrom,p.pos AS s,p.child AS pc,b.child AS bc,b.pos AS e
            FROM req1 p JOIN node1 b ON p.chrom=b.chrom AND p.parent=b.parent
            WHERE p.child<15 AND b.child>0),
hit1 AS MATERIALIZED (SELECT chrom,s,min(e) AS e FROM candidates1 WHERE pc<bc GROUP BY chrom,s),
req2 AS MATERIALIZED (
                SELECT p.chrom,p.pos,p.pos//4096 AS parent,(p.pos//256)%16 AS child
                FROM req1 p LEFT JOIN hit1 h ON p.chrom=h.chrom AND p.pos=h.s WHERE h.s IS NULL),
candidates2 AS MATERIALIZED (
            SELECT p.chrom,p.pos AS s,p.child AS pc,b.child AS bc,b.pos AS e
            FROM req2 p JOIN node2 b ON p.chrom=b.chrom AND p.parent=b.parent
            WHERE p.child<15 AND b.child>0),
hit2 AS MATERIALIZED (SELECT chrom,s,min(e) AS e FROM candidates2 WHERE pc<bc GROUP BY chrom,s),
req3 AS MATERIALIZED (
                SELECT p.chrom,p.pos,p.pos//65536 AS parent,(p.pos//4096)%16 AS child
                FROM req2 p LEFT JOIN hit2 h ON p.chrom=h.chrom AND p.pos=h.s WHERE h.s IS NULL),
candidates3 AS MATERIALIZED (
            SELECT p.chrom,p.pos AS s,p.child AS pc,b.child AS bc,b.pos AS e
            FROM req3 p JOIN node3 b ON p.chrom=b.chrom AND p.parent=b.parent
            WHERE p.child<15 AND b.child>0),
hit3 AS MATERIALIZED (SELECT chrom,s,min(e) AS e FROM candidates3 WHERE pc<bc GROUP BY chrom,s),
req4 AS MATERIALIZED (
                SELECT p.chrom,p.pos,p.pos//1048576 AS parent,(p.pos//65536)%16 AS child
                FROM req3 p LEFT JOIN hit3 h ON p.chrom=h.chrom AND p.pos=h.s WHERE h.s IS NULL),
candidates4 AS MATERIALIZED (
            SELECT p.chrom,p.pos AS s,p.child AS pc,b.child AS bc,b.pos AS e
            FROM req4 p JOIN node4 b ON p.chrom=b.chrom AND p.parent=b.parent
            WHERE p.child<15 AND b.child>0),
hit4 AS MATERIALIZED (SELECT chrom,s,min(e) AS e FROM candidates4 WHERE pc<bc GROUP BY chrom,s),
req5 AS MATERIALIZED (
                SELECT p.chrom,p.pos,p.pos//16777216 AS parent,(p.pos//1048576)%16 AS child
                FROM req4 p LEFT JOIN hit4 h ON p.chrom=h.chrom AND p.pos=h.s WHERE h.s IS NULL),
candidates5 AS MATERIALIZED (
            SELECT p.chrom,p.pos AS s,p.child AS pc,b.child AS bc,b.pos AS e
            FROM req5 p JOIN node5 b ON p.chrom=b.chrom AND p.parent=b.parent
            WHERE p.child<15 AND b.child>0),
hit5 AS MATERIALIZED (SELECT chrom,s,min(e) AS e FROM candidates5 WHERE pc<bc GROUP BY chrom,s),
req6 AS MATERIALIZED (
                SELECT p.chrom,p.pos,p.pos//268435456 AS parent,(p.pos//16777216)%16 AS child
                FROM req5 p LEFT JOIN hit5 h ON p.chrom=h.chrom AND p.pos=h.s WHERE h.s IS NULL),
candidates6 AS MATERIALIZED (
            SELECT p.chrom,p.pos AS s,p.child AS pc,b.child AS bc,b.pos AS e
            FROM req6 p JOIN node6 b ON p.chrom=b.chrom AND p.parent=b.parent
            WHERE p.child<15 AND b.child>0),
hit6 AS MATERIALIZED (SELECT chrom,s,min(e) AS e FROM candidates6 WHERE pc<bc GROUP BY chrom,s),
req7 AS MATERIALIZED (
                SELECT p.chrom,p.pos,p.pos//4294967296 AS parent,(p.pos//268435456)%16 AS child
                FROM req6 p LEFT JOIN hit6 h ON p.chrom=h.chrom AND p.pos=h.s WHERE h.s IS NULL),
candidates7 AS MATERIALIZED (
            SELECT p.chrom,p.pos AS s,p.child AS pc,b.child AS bc,b.pos AS e
            FROM req7 p JOIN node7 b ON p.chrom=b.chrom AND p.parent=b.parent
            WHERE p.child<15 AND b.child>0),
hit7 AS MATERIALIZED (SELECT chrom,s,min(e) AS e FROM candidates7 WHERE pc<bc GROUP BY chrom,s)
SELECT chrom,s,e FROM hit0
UNION ALL
SELECT chrom,s,e FROM hit1
UNION ALL
SELECT chrom,s,e FROM hit2
UNION ALL
SELECT chrom,s,e FROM hit3
UNION ALL
SELECT chrom,s,e FROM hit4
UNION ALL
SELECT chrom,s,e FROM hit5
UNION ALL
SELECT chrom,s,e FROM hit6
UNION ALL
SELECT chrom,s,e FROM hit7
),
_sirius_reldist_next AS MATERIALIZED (
WITH point_input AS MATERIALIZED (SELECT * FROM _sirius_reldist_b_points),
request_input AS MATERIALIZED (SELECT * FROM _sirius_reldist_a_points),
node0 AS MATERIALIZED (SELECT chrom,pos//16 AS parent,pos%16 AS child,pos FROM point_input),
node1 AS MATERIALIZED (SELECT chrom,parent//16 AS parent,parent%16 AS child,min(pos) AS pos FROM node0 GROUP BY 1,2,3),
node2 AS MATERIALIZED (SELECT chrom,parent//16 AS parent,parent%16 AS child,min(pos) AS pos FROM node1 GROUP BY 1,2,3),
node3 AS MATERIALIZED (SELECT chrom,parent//16 AS parent,parent%16 AS child,min(pos) AS pos FROM node2 GROUP BY 1,2,3),
node4 AS MATERIALIZED (SELECT chrom,parent//16 AS parent,parent%16 AS child,min(pos) AS pos FROM node3 GROUP BY 1,2,3),
node5 AS MATERIALIZED (SELECT chrom,parent//16 AS parent,parent%16 AS child,min(pos) AS pos FROM node4 GROUP BY 1,2,3),
node6 AS MATERIALIZED (SELECT chrom,parent//16 AS parent,parent%16 AS child,min(pos) AS pos FROM node5 GROUP BY 1,2,3),
node7 AS MATERIALIZED (SELECT chrom,parent//16 AS parent,parent%16 AS child,min(pos) AS pos FROM node6 GROUP BY 1,2,3),
req0 AS MATERIALIZED (SELECT chrom,pos,pos//16 AS parent,pos%16 AS child FROM request_input),
candidates0 AS MATERIALIZED (
            SELECT p.chrom,p.pos AS s,p.child AS pc,b.child AS bc,b.pos AS e
            FROM req0 p JOIN node0 b ON p.chrom=b.chrom AND p.parent=b.parent
            WHERE p.child<15 AND b.child>0),
hit0 AS MATERIALIZED (SELECT chrom,s,min(e) AS e FROM candidates0 WHERE pc<bc GROUP BY chrom,s),
req1 AS MATERIALIZED (
                SELECT p.chrom,p.pos,p.pos//256 AS parent,(p.pos//16)%16 AS child
                FROM req0 p LEFT JOIN hit0 h ON p.chrom=h.chrom AND p.pos=h.s WHERE h.s IS NULL),
candidates1 AS MATERIALIZED (
            SELECT p.chrom,p.pos AS s,p.child AS pc,b.child AS bc,b.pos AS e
            FROM req1 p JOIN node1 b ON p.chrom=b.chrom AND p.parent=b.parent
            WHERE p.child<15 AND b.child>0),
hit1 AS MATERIALIZED (SELECT chrom,s,min(e) AS e FROM candidates1 WHERE pc<bc GROUP BY chrom,s),
req2 AS MATERIALIZED (
                SELECT p.chrom,p.pos,p.pos//4096 AS parent,(p.pos//256)%16 AS child
                FROM req1 p LEFT JOIN hit1 h ON p.chrom=h.chrom AND p.pos=h.s WHERE h.s IS NULL),
candidates2 AS MATERIALIZED (
            SELECT p.chrom,p.pos AS s,p.child AS pc,b.child AS bc,b.pos AS e
            FROM req2 p JOIN node2 b ON p.chrom=b.chrom AND p.parent=b.parent
            WHERE p.child<15 AND b.child>0),
hit2 AS MATERIALIZED (SELECT chrom,s,min(e) AS e FROM candidates2 WHERE pc<bc GROUP BY chrom,s),
req3 AS MATERIALIZED (
                SELECT p.chrom,p.pos,p.pos//65536 AS parent,(p.pos//4096)%16 AS child
                FROM req2 p LEFT JOIN hit2 h ON p.chrom=h.chrom AND p.pos=h.s WHERE h.s IS NULL),
candidates3 AS MATERIALIZED (
            SELECT p.chrom,p.pos AS s,p.child AS pc,b.child AS bc,b.pos AS e
            FROM req3 p JOIN node3 b ON p.chrom=b.chrom AND p.parent=b.parent
            WHERE p.child<15 AND b.child>0),
hit3 AS MATERIALIZED (SELECT chrom,s,min(e) AS e FROM candidates3 WHERE pc<bc GROUP BY chrom,s),
req4 AS MATERIALIZED (
                SELECT p.chrom,p.pos,p.pos//1048576 AS parent,(p.pos//65536)%16 AS child
                FROM req3 p LEFT JOIN hit3 h ON p.chrom=h.chrom AND p.pos=h.s WHERE h.s IS NULL),
candidates4 AS MATERIALIZED (
            SELECT p.chrom,p.pos AS s,p.child AS pc,b.child AS bc,b.pos AS e
            FROM req4 p JOIN node4 b ON p.chrom=b.chrom AND p.parent=b.parent
            WHERE p.child<15 AND b.child>0),
hit4 AS MATERIALIZED (SELECT chrom,s,min(e) AS e FROM candidates4 WHERE pc<bc GROUP BY chrom,s),
req5 AS MATERIALIZED (
                SELECT p.chrom,p.pos,p.pos//16777216 AS parent,(p.pos//1048576)%16 AS child
                FROM req4 p LEFT JOIN hit4 h ON p.chrom=h.chrom AND p.pos=h.s WHERE h.s IS NULL),
candidates5 AS MATERIALIZED (
            SELECT p.chrom,p.pos AS s,p.child AS pc,b.child AS bc,b.pos AS e
            FROM req5 p JOIN node5 b ON p.chrom=b.chrom AND p.parent=b.parent
            WHERE p.child<15 AND b.child>0),
hit5 AS MATERIALIZED (SELECT chrom,s,min(e) AS e FROM candidates5 WHERE pc<bc GROUP BY chrom,s),
req6 AS MATERIALIZED (
                SELECT p.chrom,p.pos,p.pos//268435456 AS parent,(p.pos//16777216)%16 AS child
                FROM req5 p LEFT JOIN hit5 h ON p.chrom=h.chrom AND p.pos=h.s WHERE h.s IS NULL),
candidates6 AS MATERIALIZED (
            SELECT p.chrom,p.pos AS s,p.child AS pc,b.child AS bc,b.pos AS e
            FROM req6 p JOIN node6 b ON p.chrom=b.chrom AND p.parent=b.parent
            WHERE p.child<15 AND b.child>0),
hit6 AS MATERIALIZED (SELECT chrom,s,min(e) AS e FROM candidates6 WHERE pc<bc GROUP BY chrom,s),
req7 AS MATERIALIZED (
                SELECT p.chrom,p.pos,p.pos//4294967296 AS parent,(p.pos//268435456)%16 AS child
                FROM req6 p LEFT JOIN hit6 h ON p.chrom=h.chrom AND p.pos=h.s WHERE h.s IS NULL),
candidates7 AS MATERIALIZED (
            SELECT p.chrom,p.pos AS s,p.child AS pc,b.child AS bc,b.pos AS e
            FROM req7 p JOIN node7 b ON p.chrom=b.chrom AND p.parent=b.parent
            WHERE p.child<15 AND b.child>0),
hit7 AS MATERIALIZED (SELECT chrom,s,min(e) AS e FROM candidates7 WHERE pc<bc GROUP BY chrom,s)
SELECT chrom,s,e FROM hit0
UNION ALL
SELECT chrom,s,e FROM hit1
UNION ALL
SELECT chrom,s,e FROM hit2
UNION ALL
SELECT chrom,s,e FROM hit3
UNION ALL
SELECT chrom,s,e FROM hit4
UNION ALL
SELECT chrom,s,e FROM hit5
UNION ALL
SELECT chrom,s,e FROM hit6
UNION ALL
SELECT chrom,s,e FROM hit7
),
_sirius_reldist_first_mid AS MATERIALIZED (
SELECT chrom,min(mid) AS mid FROM _sirius_reldist_b GROUP BY chrom
),
_sirius_reldist_first AS MATERIALIZED (
SELECT b.chrom,b.mid,min(b._row_id) AS id FROM _sirius_reldist_b b
        JOIN _sirius_reldist_first_mid f ON b.chrom=f.chrom AND b.mid=f.mid GROUP BY b.chrom,b.mid
),
_sirius_reldist_first_two AS MATERIALIZED (
WITH candidates AS MATERIALIZED (
  SELECT f.chrom,f.mid,f.id,b.mid AS b_mid,b._row_id
  FROM _sirius_reldist_first f JOIN _sirius_reldist_b b ON b.chrom=f.chrom)
  SELECT chrom,mid AS first_mid,min(b_mid) AS second_mid FROM candidates
  WHERE _row_id<>id GROUP BY chrom,mid
)
SELECT * FROM (
-- Sirius stable 8d17afec / DuckDB 1.5.6. Run prepare_rewrites.prepare() before loading Sirius.
-- Export reldist with %.2f and fraction with %.3f.
SELECT * FROM (WITH _gpu_input_0 AS MATERIALIZED (SELECT * FROM _sirius_reldist_a),
_gpu_input_1 AS MATERIALIZED (SELECT * FROM _sirius_reldist_prev),
_gpu_input_2 AS MATERIALIZED (SELECT * FROM _sirius_reldist_next),
_gpu_input_3 AS MATERIALIZED (SELECT * FROM _sirius_reldist_b_points),
_gpu_input_4 AS MATERIALIZED (SELECT * FROM _sirius_reldist_first_two)
SELECT * FROM (WITH neighbors AS (
        SELECT a.mid,COALESCE(2147483647-l.e,f.first_mid) AS left_mid,
            CASE WHEN l.e IS NULL THEN f.second_mid
                WHEN exact.pos IS NOT NULL THEN a.mid ELSE r.e-2147483648 END AS right_mid
        FROM _gpu_input_0 a
        LEFT JOIN _gpu_input_1 l ON a.chrom=l.chrom AND 2147483647-a.mid=l.s
        LEFT JOIN _gpu_input_2 r ON a.chrom=r.chrom AND a.mid+2147483648=r.s
        LEFT JOIN _gpu_input_3 exact ON exact.chrom=a.chrom AND exact.pos=a.mid+2147483648
        LEFT JOIN _gpu_input_4 f ON f.chrom=a.chrom
    ), distances AS (SELECT CASE WHEN mid-left_mid<right_mid-mid THEN mid-left_mid ELSE right_mid-mid END AS d,
        right_mid-left_mid AS span FROM neighbors WHERE left_mid<=mid AND right_mid>=mid),
    distances_scaled AS (SELECT CASE WHEN d=0 THEN 0.0 ELSE (d::DOUBLE/span)*100 END AS scaled FROM distances),
    bins AS (SELECT b.bin FROM distances_scaled d JOIN sirius_reldist_bins b
        ON d.scaled>=b.bin AND d.scaled<b.bin+1),
    counts AS (SELECT bin,count(*) AS n FROM bins GROUP BY bin),
    totals AS (SELECT sum(n)::BIGINT AS n,max(bin) AS last_bin FROM counts)
    SELECT c.bin::DOUBLE/100 AS reldist,c.n AS count,t.n AS total,c.n::DOUBLE/t.n AS fraction
    FROM counts c JOIN totals t ON c.bin<=t.last_bin ORDER BY c.bin) AS _gpu_body) AS _nonempty_input WHERE _sirius_has_bed1() AND _sirius_has_bed2()
) _flat_result;
