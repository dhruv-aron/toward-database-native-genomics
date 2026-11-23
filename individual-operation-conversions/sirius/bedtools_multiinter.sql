WITH meta_a AS MATERIALIZED (SELECT chrom AS label,min(_row_id)::BIGINT AS cursor FROM bed1 GROUP BY chrom),
meta_b AS MATERIALIZED (SELECT chrom AS label,min(_row_id)::BIGINT AS cursor FROM bed2 GROUP BY chrom),
a_points AS MATERIALIZED (SELECT 0::BIGINT AS chrom,cursor AS pos FROM meta_a),
b_points AS MATERIALIZED (SELECT 0::BIGINT AS chrom,cursor AS pos FROM meta_b),
next_a AS MATERIALIZED (WITH point_input AS MATERIALIZED (SELECT * FROM a_points),
node0 AS MATERIALIZED (SELECT chrom,pos//16 AS parent,pos%16 AS child,pos FROM point_input),
node1 AS MATERIALIZED (SELECT chrom,parent//16 AS parent,parent%16 AS child,min(pos) AS pos FROM node0 GROUP BY 1,2,3),
node2 AS MATERIALIZED (SELECT chrom,parent//16 AS parent,parent%16 AS child,min(pos) AS pos FROM node1 GROUP BY 1,2,3),
node3 AS MATERIALIZED (SELECT chrom,parent//16 AS parent,parent%16 AS child,min(pos) AS pos FROM node2 GROUP BY 1,2,3),
node4 AS MATERIALIZED (SELECT chrom,parent//16 AS parent,parent%16 AS child,min(pos) AS pos FROM node3 GROUP BY 1,2,3),
node5 AS MATERIALIZED (SELECT chrom,parent//16 AS parent,parent%16 AS child,min(pos) AS pos FROM node4 GROUP BY 1,2,3),
node6 AS MATERIALIZED (SELECT chrom,parent//16 AS parent,parent%16 AS child,min(pos) AS pos FROM node5 GROUP BY 1,2,3),
req0 AS MATERIALIZED (SELECT chrom,pos,pos//16 AS parent,pos%16 AS child FROM point_input),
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
hit6 AS MATERIALIZED (SELECT chrom,s,min(e) AS e FROM candidates6 WHERE pc<bc GROUP BY chrom,s)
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
SELECT chrom,s,e FROM hit6),
next_b AS MATERIALIZED (WITH point_input AS MATERIALIZED (SELECT * FROM b_points),
node0 AS MATERIALIZED (SELECT chrom,pos//16 AS parent,pos%16 AS child,pos FROM point_input),
node1 AS MATERIALIZED (SELECT chrom,parent//16 AS parent,parent%16 AS child,min(pos) AS pos FROM node0 GROUP BY 1,2,3),
node2 AS MATERIALIZED (SELECT chrom,parent//16 AS parent,parent%16 AS child,min(pos) AS pos FROM node1 GROUP BY 1,2,3),
node3 AS MATERIALIZED (SELECT chrom,parent//16 AS parent,parent%16 AS child,min(pos) AS pos FROM node2 GROUP BY 1,2,3),
node4 AS MATERIALIZED (SELECT chrom,parent//16 AS parent,parent%16 AS child,min(pos) AS pos FROM node3 GROUP BY 1,2,3),
node5 AS MATERIALIZED (SELECT chrom,parent//16 AS parent,parent%16 AS child,min(pos) AS pos FROM node4 GROUP BY 1,2,3),
node6 AS MATERIALIZED (SELECT chrom,parent//16 AS parent,parent%16 AS child,min(pos) AS pos FROM node5 GROUP BY 1,2,3),
req0 AS MATERIALIZED (SELECT chrom,pos,pos//16 AS parent,pos%16 AS child FROM point_input),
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
hit6 AS MATERIALIZED (SELECT chrom,s,min(e) AS e FROM candidates6 WHERE pc<bc GROUP BY chrom,s)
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
SELECT chrom,s,e FROM hit6),
all_a AS MATERIALIZED (SELECT m.label,m.cursor,
 CASE WHEN n.e IS NULL THEN 268435455::BIGINT ELSE n.e END AS successor,0::BIGINT AS is_end
 FROM meta_a m LEFT JOIN next_a n ON m.cursor=n.s
 UNION ALL SELECT label,cursor,successor,is_end FROM opt_stream_end),
all_b AS MATERIALIZED (SELECT m.label,m.cursor,
 CASE WHEN n.e IS NULL THEN 268435455::BIGINT ELSE n.e END AS successor,0::BIGINT AS is_end
 FROM meta_b m LEFT JOIN next_b n ON m.cursor=n.s
 UNION ALL SELECT label,cursor,successor,is_end FROM opt_stream_end),
grid AS MATERIALIZED (SELECT a.label AS alabel,b.label AS blabel,a.cursor AS ac,b.cursor AS bc,a.successor AS anext,b.successor AS bnext,a.is_end AS aend,b.is_end AS bend,
 CASE WHEN a.is_end=0 AND (b.is_end=1 OR a.label<=b.label) THEN 1 ELSE 0 END AS take_a,
 CASE WHEN b.is_end=0 AND (a.is_end=1 OR b.label<=a.label) THEN 1 ELSE 0 END AS take_b
 FROM all_a a JOIN all_b b ON a.cursor%1=b.cursor%1),
node0 AS MATERIALIZED (SELECT ac*268435456+bc AS state_id,
 (CASE WHEN take_a=1 THEN anext ELSE ac END)*268435456+(CASE WHEN take_b=1 THEN bnext ELSE bc END) AS next_id,
 CASE WHEN aend=1 AND bend=1 THEN 0::BIGINT ELSE 1::BIGINT END AS distance,
 CASE WHEN take_a=1 THEN ac ELSE 268435455::BIGINT END AS a_chosen,
 CASE WHEN take_b=1 THEN bc ELSE 268435455::BIGINT END AS b_chosen,
 CASE WHEN take_a=1 THEN alabel ELSE blabel END AS label FROM grid),
jump1 AS MATERIALIZED (SELECT a.state_id,b.next_id,a.distance+b.distance AS distance FROM node0 a JOIN node0 b ON a.next_id=b.state_id),
jump2 AS MATERIALIZED (SELECT a.state_id,b.next_id,a.distance+b.distance AS distance FROM jump1 a JOIN jump1 b ON a.next_id=b.state_id),
jump3 AS MATERIALIZED (SELECT a.state_id,b.next_id,a.distance+b.distance AS distance FROM jump2 a JOIN jump2 b ON a.next_id=b.state_id),
jump4 AS MATERIALIZED (SELECT a.state_id,b.next_id,a.distance+b.distance AS distance FROM jump3 a JOIN jump3 b ON a.next_id=b.state_id),
jump5 AS MATERIALIZED (SELECT a.state_id,b.next_id,a.distance+b.distance AS distance FROM jump4 a JOIN jump4 b ON a.next_id=b.state_id),
jump6 AS MATERIALIZED (SELECT a.state_id,b.next_id,a.distance+b.distance AS distance FROM jump5 a JOIN jump5 b ON a.next_id=b.state_id),
jump7 AS MATERIALIZED (SELECT a.state_id,b.next_id,a.distance+b.distance AS distance FROM jump6 a JOIN jump6 b ON a.next_id=b.state_id),
jump8 AS MATERIALIZED (SELECT a.state_id,b.next_id,a.distance+b.distance AS distance FROM jump7 a JOIN jump7 b ON a.next_id=b.state_id),
jump9 AS MATERIALIZED (SELECT a.state_id,b.next_id,a.distance+b.distance AS distance FROM jump8 a JOIN jump8 b ON a.next_id=b.state_id),
start_cursor AS MATERIALIZED (SELECT
 min(CASE WHEN source=1 THEN cursor ELSE 268435455::BIGINT END)*268435456+
 min(CASE WHEN source=2 THEN cursor ELSE 268435455::BIGINT END) AS state_id
 FROM (SELECT cursor,1 AS source FROM all_a UNION ALL SELECT cursor,2 AS source FROM all_b)),
start AS MATERIALIZED (SELECT s.state_id,n.distance FROM start_cursor s JOIN jump9 n ON s.state_id=n.state_id),
req0 AS MATERIALIZED (SELECT s.state_id,n.n AS step FROM start s JOIN opt_stream_numbers n ON n.n<s.distance),
req1 AS MATERIALIZED (SELECT CASE WHEN (q.step//1)%2=1 THEN n.next_id ELSE q.state_id END AS state_id,q.step
 FROM req0 q JOIN node0 n ON q.state_id=n.state_id),
req2 AS MATERIALIZED (SELECT CASE WHEN (q.step//2)%2=1 THEN n.next_id ELSE q.state_id END AS state_id,q.step
 FROM req1 q JOIN jump1 n ON q.state_id=n.state_id),
req3 AS MATERIALIZED (SELECT CASE WHEN (q.step//4)%2=1 THEN n.next_id ELSE q.state_id END AS state_id,q.step
 FROM req2 q JOIN jump2 n ON q.state_id=n.state_id),
req4 AS MATERIALIZED (SELECT CASE WHEN (q.step//8)%2=1 THEN n.next_id ELSE q.state_id END AS state_id,q.step
 FROM req3 q JOIN jump3 n ON q.state_id=n.state_id),
req5 AS MATERIALIZED (SELECT CASE WHEN (q.step//16)%2=1 THEN n.next_id ELSE q.state_id END AS state_id,q.step
 FROM req4 q JOIN jump4 n ON q.state_id=n.state_id),
req6 AS MATERIALIZED (SELECT CASE WHEN (q.step//32)%2=1 THEN n.next_id ELSE q.state_id END AS state_id,q.step
 FROM req5 q JOIN jump5 n ON q.state_id=n.state_id),
req7 AS MATERIALIZED (SELECT CASE WHEN (q.step//64)%2=1 THEN n.next_id ELSE q.state_id END AS state_id,q.step
 FROM req6 q JOIN jump6 n ON q.state_id=n.state_id),
req8 AS MATERIALIZED (SELECT CASE WHEN (q.step//128)%2=1 THEN n.next_id ELSE q.state_id END AS state_id,q.step
 FROM req7 q JOIN jump7 n ON q.state_id=n.state_id),
req9 AS MATERIALIZED (SELECT CASE WHEN (q.step//256)%2=1 THEN n.next_id ELSE q.state_id END AS state_id,q.step
 FROM req8 q JOIN jump8 n ON q.state_id=n.state_id),
stream AS MATERIALIZED (SELECT q.step,n.a_chosen,n.b_chosen,n.label FROM req9 q JOIN node0 n ON q.state_id=n.state_id),
assigned_a AS MATERIALIZED (SELECT s.step AS chrom,b.chromStart,b.chromEnd FROM bed1 b JOIN meta_a a ON b.chrom=a.label JOIN stream s ON a.cursor=s.a_chosen),
assigned_b AS MATERIALIZED (SELECT s.step AS chrom,b.chromStart,b.chromEnd FROM bed2 b JOIN meta_b a ON b.chrom=a.label JOIN stream s ON a.cursor=s.b_chosen),
events AS MATERIALIZED (
 SELECT chrom,chromStart AS pos,1::BIGINT AS d1,0::BIGINT AS d2 FROM assigned_a
 UNION ALL SELECT chrom,chromEnd,-1::BIGINT,0::BIGINT FROM assigned_a
 UNION ALL SELECT chrom,chromStart,0::BIGINT,1::BIGINT FROM assigned_b
 UNION ALL SELECT chrom,chromEnd,0::BIGINT,-1::BIGINT FROM assigned_b),
points AS MATERIALIZED (SELECT chrom,pos,sum(d1)::BIGINT AS d1,sum(d2)::BIGINT AS d2 FROM events GROUP BY chrom,pos),
positions AS MATERIALIZED (SELECT chrom,pos FROM points),
points1 AS MATERIALIZED (SELECT chrom,pos,d1 AS delta FROM points),
points2 AS MATERIALIZED (SELECT chrom,pos,d2 AS delta FROM points),
depth1 AS MATERIALIZED (WITH points AS MATERIALIZED (SELECT * FROM points1),
bins AS MATERIALIZED (SELECT chrom,pos//8 AS bin,sum(delta)::BIGINT AS n,sum(CASE WHEN pos%8<=0 THEN delta ELSE 0 END)::BIGINT AS p0, sum(CASE WHEN pos%8<=1 THEN delta ELSE 0 END)::BIGINT AS p1, sum(CASE WHEN pos%8<=2 THEN delta ELSE 0 END)::BIGINT AS p2, sum(CASE WHEN pos%8<=3 THEN delta ELSE 0 END)::BIGINT AS p3, sum(CASE WHEN pos%8<=4 THEN delta ELSE 0 END)::BIGINT AS p4, sum(CASE WHEN pos%8<=5 THEN delta ELSE 0 END)::BIGINT AS p5, sum(CASE WHEN pos%8<=6 THEN delta ELSE 0 END)::BIGINT AS p6 FROM points GROUP BY chrom,bin),
rank0 AS MATERIALIZED (SELECT chrom,bin,0::BIGINT AS rank FROM bins),
prefix0 AS MATERIALIZED (SELECT chrom,bin//8 AS parent,sum(n)::BIGINT AS n,sum(CASE WHEN bin%8<1 THEN n ELSE 0 END)::BIGINT AS p1, sum(CASE WHEN bin%8<2 THEN n ELSE 0 END)::BIGINT AS p2, sum(CASE WHEN bin%8<3 THEN n ELSE 0 END)::BIGINT AS p3, sum(CASE WHEN bin%8<4 THEN n ELSE 0 END)::BIGINT AS p4, sum(CASE WHEN bin%8<5 THEN n ELSE 0 END)::BIGINT AS p5, sum(CASE WHEN bin%8<6 THEN n ELSE 0 END)::BIGINT AS p6, sum(CASE WHEN bin%8<7 THEN n ELSE 0 END)::BIGINT AS p7 FROM bins GROUP BY 1,2),
rank1 AS MATERIALIZED (SELECT q.chrom,q.bin,q.rank+(CASE WHEN (q.bin//1)%8=0 THEN 0::BIGINT WHEN (q.bin//1)%8=1 THEN p.p1 WHEN (q.bin//1)%8=2 THEN p.p2 WHEN (q.bin//1)%8=3 THEN p.p3 WHEN (q.bin//1)%8=4 THEN p.p4 WHEN (q.bin//1)%8=5 THEN p.p5 WHEN (q.bin//1)%8=6 THEN p.p6 ELSE p.p7 END) AS rank FROM rank0 q JOIN prefix0 p ON q.chrom=p.chrom AND q.bin//8=p.parent),
prefix1 AS MATERIALIZED (SELECT chrom,parent//8 AS parent,sum(n)::BIGINT AS n,sum(CASE WHEN parent%8<1 THEN n ELSE 0 END)::BIGINT AS p1, sum(CASE WHEN parent%8<2 THEN n ELSE 0 END)::BIGINT AS p2, sum(CASE WHEN parent%8<3 THEN n ELSE 0 END)::BIGINT AS p3, sum(CASE WHEN parent%8<4 THEN n ELSE 0 END)::BIGINT AS p4, sum(CASE WHEN parent%8<5 THEN n ELSE 0 END)::BIGINT AS p5, sum(CASE WHEN parent%8<6 THEN n ELSE 0 END)::BIGINT AS p6, sum(CASE WHEN parent%8<7 THEN n ELSE 0 END)::BIGINT AS p7 FROM prefix0 GROUP BY 1,2),
rank2 AS MATERIALIZED (SELECT q.chrom,q.bin,q.rank+(CASE WHEN (q.bin//8)%8=0 THEN 0::BIGINT WHEN (q.bin//8)%8=1 THEN p.p1 WHEN (q.bin//8)%8=2 THEN p.p2 WHEN (q.bin//8)%8=3 THEN p.p3 WHEN (q.bin//8)%8=4 THEN p.p4 WHEN (q.bin//8)%8=5 THEN p.p5 WHEN (q.bin//8)%8=6 THEN p.p6 ELSE p.p7 END) AS rank FROM rank1 q JOIN prefix1 p ON q.chrom=p.chrom AND q.bin//64=p.parent),
prefix2 AS MATERIALIZED (SELECT chrom,parent//8 AS parent,sum(n)::BIGINT AS n,sum(CASE WHEN parent%8<1 THEN n ELSE 0 END)::BIGINT AS p1, sum(CASE WHEN parent%8<2 THEN n ELSE 0 END)::BIGINT AS p2, sum(CASE WHEN parent%8<3 THEN n ELSE 0 END)::BIGINT AS p3, sum(CASE WHEN parent%8<4 THEN n ELSE 0 END)::BIGINT AS p4, sum(CASE WHEN parent%8<5 THEN n ELSE 0 END)::BIGINT AS p5, sum(CASE WHEN parent%8<6 THEN n ELSE 0 END)::BIGINT AS p6, sum(CASE WHEN parent%8<7 THEN n ELSE 0 END)::BIGINT AS p7 FROM prefix1 GROUP BY 1,2),
rank3 AS MATERIALIZED (SELECT q.chrom,q.bin,q.rank+(CASE WHEN (q.bin//64)%8=0 THEN 0::BIGINT WHEN (q.bin//64)%8=1 THEN p.p1 WHEN (q.bin//64)%8=2 THEN p.p2 WHEN (q.bin//64)%8=3 THEN p.p3 WHEN (q.bin//64)%8=4 THEN p.p4 WHEN (q.bin//64)%8=5 THEN p.p5 WHEN (q.bin//64)%8=6 THEN p.p6 ELSE p.p7 END) AS rank FROM rank2 q JOIN prefix2 p ON q.chrom=p.chrom AND q.bin//512=p.parent),
prefix3 AS MATERIALIZED (SELECT chrom,parent//8 AS parent,sum(n)::BIGINT AS n,sum(CASE WHEN parent%8<1 THEN n ELSE 0 END)::BIGINT AS p1, sum(CASE WHEN parent%8<2 THEN n ELSE 0 END)::BIGINT AS p2, sum(CASE WHEN parent%8<3 THEN n ELSE 0 END)::BIGINT AS p3, sum(CASE WHEN parent%8<4 THEN n ELSE 0 END)::BIGINT AS p4, sum(CASE WHEN parent%8<5 THEN n ELSE 0 END)::BIGINT AS p5, sum(CASE WHEN parent%8<6 THEN n ELSE 0 END)::BIGINT AS p6, sum(CASE WHEN parent%8<7 THEN n ELSE 0 END)::BIGINT AS p7 FROM prefix2 GROUP BY 1,2),
rank4 AS MATERIALIZED (SELECT q.chrom,q.bin,q.rank+(CASE WHEN (q.bin//512)%8=0 THEN 0::BIGINT WHEN (q.bin//512)%8=1 THEN p.p1 WHEN (q.bin//512)%8=2 THEN p.p2 WHEN (q.bin//512)%8=3 THEN p.p3 WHEN (q.bin//512)%8=4 THEN p.p4 WHEN (q.bin//512)%8=5 THEN p.p5 WHEN (q.bin//512)%8=6 THEN p.p6 ELSE p.p7 END) AS rank FROM rank3 q JOIN prefix3 p ON q.chrom=p.chrom AND q.bin//4096=p.parent),
prefix4 AS MATERIALIZED (SELECT chrom,parent//8 AS parent,sum(n)::BIGINT AS n,sum(CASE WHEN parent%8<1 THEN n ELSE 0 END)::BIGINT AS p1, sum(CASE WHEN parent%8<2 THEN n ELSE 0 END)::BIGINT AS p2, sum(CASE WHEN parent%8<3 THEN n ELSE 0 END)::BIGINT AS p3, sum(CASE WHEN parent%8<4 THEN n ELSE 0 END)::BIGINT AS p4, sum(CASE WHEN parent%8<5 THEN n ELSE 0 END)::BIGINT AS p5, sum(CASE WHEN parent%8<6 THEN n ELSE 0 END)::BIGINT AS p6, sum(CASE WHEN parent%8<7 THEN n ELSE 0 END)::BIGINT AS p7 FROM prefix3 GROUP BY 1,2),
rank5 AS MATERIALIZED (SELECT q.chrom,q.bin,q.rank+(CASE WHEN (q.bin//4096)%8=0 THEN 0::BIGINT WHEN (q.bin//4096)%8=1 THEN p.p1 WHEN (q.bin//4096)%8=2 THEN p.p2 WHEN (q.bin//4096)%8=3 THEN p.p3 WHEN (q.bin//4096)%8=4 THEN p.p4 WHEN (q.bin//4096)%8=5 THEN p.p5 WHEN (q.bin//4096)%8=6 THEN p.p6 ELSE p.p7 END) AS rank FROM rank4 q JOIN prefix4 p ON q.chrom=p.chrom AND q.bin//32768=p.parent),
prefix5 AS MATERIALIZED (SELECT chrom,parent//8 AS parent,sum(n)::BIGINT AS n,sum(CASE WHEN parent%8<1 THEN n ELSE 0 END)::BIGINT AS p1, sum(CASE WHEN parent%8<2 THEN n ELSE 0 END)::BIGINT AS p2, sum(CASE WHEN parent%8<3 THEN n ELSE 0 END)::BIGINT AS p3, sum(CASE WHEN parent%8<4 THEN n ELSE 0 END)::BIGINT AS p4, sum(CASE WHEN parent%8<5 THEN n ELSE 0 END)::BIGINT AS p5, sum(CASE WHEN parent%8<6 THEN n ELSE 0 END)::BIGINT AS p6, sum(CASE WHEN parent%8<7 THEN n ELSE 0 END)::BIGINT AS p7 FROM prefix4 GROUP BY 1,2),
rank6 AS MATERIALIZED (SELECT q.chrom,q.bin,q.rank+(CASE WHEN (q.bin//32768)%8=0 THEN 0::BIGINT WHEN (q.bin//32768)%8=1 THEN p.p1 WHEN (q.bin//32768)%8=2 THEN p.p2 WHEN (q.bin//32768)%8=3 THEN p.p3 WHEN (q.bin//32768)%8=4 THEN p.p4 WHEN (q.bin//32768)%8=5 THEN p.p5 WHEN (q.bin//32768)%8=6 THEN p.p6 ELSE p.p7 END) AS rank FROM rank5 q JOIN prefix5 p ON q.chrom=p.chrom AND q.bin//262144=p.parent),
prefix6 AS MATERIALIZED (SELECT chrom,parent//8 AS parent,sum(n)::BIGINT AS n,sum(CASE WHEN parent%8<1 THEN n ELSE 0 END)::BIGINT AS p1, sum(CASE WHEN parent%8<2 THEN n ELSE 0 END)::BIGINT AS p2, sum(CASE WHEN parent%8<3 THEN n ELSE 0 END)::BIGINT AS p3, sum(CASE WHEN parent%8<4 THEN n ELSE 0 END)::BIGINT AS p4, sum(CASE WHEN parent%8<5 THEN n ELSE 0 END)::BIGINT AS p5, sum(CASE WHEN parent%8<6 THEN n ELSE 0 END)::BIGINT AS p6, sum(CASE WHEN parent%8<7 THEN n ELSE 0 END)::BIGINT AS p7 FROM prefix5 GROUP BY 1,2),
rank7 AS MATERIALIZED (SELECT q.chrom,q.bin,q.rank+(CASE WHEN (q.bin//262144)%8=0 THEN 0::BIGINT WHEN (q.bin//262144)%8=1 THEN p.p1 WHEN (q.bin//262144)%8=2 THEN p.p2 WHEN (q.bin//262144)%8=3 THEN p.p3 WHEN (q.bin//262144)%8=4 THEN p.p4 WHEN (q.bin//262144)%8=5 THEN p.p5 WHEN (q.bin//262144)%8=6 THEN p.p6 ELSE p.p7 END) AS rank FROM rank6 q JOIN prefix6 p ON q.chrom=p.chrom AND q.bin//2097152=p.parent),
prefix7 AS MATERIALIZED (SELECT chrom,parent//8 AS parent,sum(n)::BIGINT AS n,sum(CASE WHEN parent%8<1 THEN n ELSE 0 END)::BIGINT AS p1, sum(CASE WHEN parent%8<2 THEN n ELSE 0 END)::BIGINT AS p2, sum(CASE WHEN parent%8<3 THEN n ELSE 0 END)::BIGINT AS p3, sum(CASE WHEN parent%8<4 THEN n ELSE 0 END)::BIGINT AS p4, sum(CASE WHEN parent%8<5 THEN n ELSE 0 END)::BIGINT AS p5, sum(CASE WHEN parent%8<6 THEN n ELSE 0 END)::BIGINT AS p6, sum(CASE WHEN parent%8<7 THEN n ELSE 0 END)::BIGINT AS p7 FROM prefix6 GROUP BY 1,2),
rank8 AS MATERIALIZED (SELECT q.chrom,q.bin,q.rank+(CASE WHEN (q.bin//2097152)%8=0 THEN 0::BIGINT WHEN (q.bin//2097152)%8=1 THEN p.p1 WHEN (q.bin//2097152)%8=2 THEN p.p2 WHEN (q.bin//2097152)%8=3 THEN p.p3 WHEN (q.bin//2097152)%8=4 THEN p.p4 WHEN (q.bin//2097152)%8=5 THEN p.p5 WHEN (q.bin//2097152)%8=6 THEN p.p6 ELSE p.p7 END) AS rank FROM rank7 q JOIN prefix7 p ON q.chrom=p.chrom AND q.bin//16777216=p.parent),
prefix8 AS MATERIALIZED (SELECT chrom,parent//8 AS parent,sum(n)::BIGINT AS n,sum(CASE WHEN parent%8<1 THEN n ELSE 0 END)::BIGINT AS p1, sum(CASE WHEN parent%8<2 THEN n ELSE 0 END)::BIGINT AS p2, sum(CASE WHEN parent%8<3 THEN n ELSE 0 END)::BIGINT AS p3, sum(CASE WHEN parent%8<4 THEN n ELSE 0 END)::BIGINT AS p4, sum(CASE WHEN parent%8<5 THEN n ELSE 0 END)::BIGINT AS p5, sum(CASE WHEN parent%8<6 THEN n ELSE 0 END)::BIGINT AS p6, sum(CASE WHEN parent%8<7 THEN n ELSE 0 END)::BIGINT AS p7 FROM prefix7 GROUP BY 1,2),
rank9 AS MATERIALIZED (SELECT q.chrom,q.bin,q.rank+(CASE WHEN (q.bin//16777216)%8=0 THEN 0::BIGINT WHEN (q.bin//16777216)%8=1 THEN p.p1 WHEN (q.bin//16777216)%8=2 THEN p.p2 WHEN (q.bin//16777216)%8=3 THEN p.p3 WHEN (q.bin//16777216)%8=4 THEN p.p4 WHEN (q.bin//16777216)%8=5 THEN p.p5 WHEN (q.bin//16777216)%8=6 THEN p.p6 ELSE p.p7 END) AS rank FROM rank8 q JOIN prefix8 p ON q.chrom=p.chrom AND q.bin//134217728=p.parent)
SELECT p.chrom,p.pos,q.rank+(CASE WHEN p.pos%8=0 THEN b.p0 WHEN p.pos%8=1 THEN b.p1 WHEN p.pos%8=2 THEN b.p2 WHEN p.pos%8=3 THEN b.p3 WHEN p.pos%8=4 THEN b.p4 WHEN p.pos%8=5 THEN b.p5 WHEN p.pos%8=6 THEN b.p6 ELSE b.n END) AS depth FROM points p JOIN bins b ON p.chrom=b.chrom AND p.pos//8=b.bin JOIN rank9 q ON b.chrom=q.chrom AND b.bin=q.bin),
depth2 AS MATERIALIZED (WITH points AS MATERIALIZED (SELECT * FROM points2),
bins AS MATERIALIZED (SELECT chrom,pos//8 AS bin,sum(delta)::BIGINT AS n,sum(CASE WHEN pos%8<=0 THEN delta ELSE 0 END)::BIGINT AS p0, sum(CASE WHEN pos%8<=1 THEN delta ELSE 0 END)::BIGINT AS p1, sum(CASE WHEN pos%8<=2 THEN delta ELSE 0 END)::BIGINT AS p2, sum(CASE WHEN pos%8<=3 THEN delta ELSE 0 END)::BIGINT AS p3, sum(CASE WHEN pos%8<=4 THEN delta ELSE 0 END)::BIGINT AS p4, sum(CASE WHEN pos%8<=5 THEN delta ELSE 0 END)::BIGINT AS p5, sum(CASE WHEN pos%8<=6 THEN delta ELSE 0 END)::BIGINT AS p6 FROM points GROUP BY chrom,bin),
rank0 AS MATERIALIZED (SELECT chrom,bin,0::BIGINT AS rank FROM bins),
prefix0 AS MATERIALIZED (SELECT chrom,bin//8 AS parent,sum(n)::BIGINT AS n,sum(CASE WHEN bin%8<1 THEN n ELSE 0 END)::BIGINT AS p1, sum(CASE WHEN bin%8<2 THEN n ELSE 0 END)::BIGINT AS p2, sum(CASE WHEN bin%8<3 THEN n ELSE 0 END)::BIGINT AS p3, sum(CASE WHEN bin%8<4 THEN n ELSE 0 END)::BIGINT AS p4, sum(CASE WHEN bin%8<5 THEN n ELSE 0 END)::BIGINT AS p5, sum(CASE WHEN bin%8<6 THEN n ELSE 0 END)::BIGINT AS p6, sum(CASE WHEN bin%8<7 THEN n ELSE 0 END)::BIGINT AS p7 FROM bins GROUP BY 1,2),
rank1 AS MATERIALIZED (SELECT q.chrom,q.bin,q.rank+(CASE WHEN (q.bin//1)%8=0 THEN 0::BIGINT WHEN (q.bin//1)%8=1 THEN p.p1 WHEN (q.bin//1)%8=2 THEN p.p2 WHEN (q.bin//1)%8=3 THEN p.p3 WHEN (q.bin//1)%8=4 THEN p.p4 WHEN (q.bin//1)%8=5 THEN p.p5 WHEN (q.bin//1)%8=6 THEN p.p6 ELSE p.p7 END) AS rank FROM rank0 q JOIN prefix0 p ON q.chrom=p.chrom AND q.bin//8=p.parent),
prefix1 AS MATERIALIZED (SELECT chrom,parent//8 AS parent,sum(n)::BIGINT AS n,sum(CASE WHEN parent%8<1 THEN n ELSE 0 END)::BIGINT AS p1, sum(CASE WHEN parent%8<2 THEN n ELSE 0 END)::BIGINT AS p2, sum(CASE WHEN parent%8<3 THEN n ELSE 0 END)::BIGINT AS p3, sum(CASE WHEN parent%8<4 THEN n ELSE 0 END)::BIGINT AS p4, sum(CASE WHEN parent%8<5 THEN n ELSE 0 END)::BIGINT AS p5, sum(CASE WHEN parent%8<6 THEN n ELSE 0 END)::BIGINT AS p6, sum(CASE WHEN parent%8<7 THEN n ELSE 0 END)::BIGINT AS p7 FROM prefix0 GROUP BY 1,2),
rank2 AS MATERIALIZED (SELECT q.chrom,q.bin,q.rank+(CASE WHEN (q.bin//8)%8=0 THEN 0::BIGINT WHEN (q.bin//8)%8=1 THEN p.p1 WHEN (q.bin//8)%8=2 THEN p.p2 WHEN (q.bin//8)%8=3 THEN p.p3 WHEN (q.bin//8)%8=4 THEN p.p4 WHEN (q.bin//8)%8=5 THEN p.p5 WHEN (q.bin//8)%8=6 THEN p.p6 ELSE p.p7 END) AS rank FROM rank1 q JOIN prefix1 p ON q.chrom=p.chrom AND q.bin//64=p.parent),
prefix2 AS MATERIALIZED (SELECT chrom,parent//8 AS parent,sum(n)::BIGINT AS n,sum(CASE WHEN parent%8<1 THEN n ELSE 0 END)::BIGINT AS p1, sum(CASE WHEN parent%8<2 THEN n ELSE 0 END)::BIGINT AS p2, sum(CASE WHEN parent%8<3 THEN n ELSE 0 END)::BIGINT AS p3, sum(CASE WHEN parent%8<4 THEN n ELSE 0 END)::BIGINT AS p4, sum(CASE WHEN parent%8<5 THEN n ELSE 0 END)::BIGINT AS p5, sum(CASE WHEN parent%8<6 THEN n ELSE 0 END)::BIGINT AS p6, sum(CASE WHEN parent%8<7 THEN n ELSE 0 END)::BIGINT AS p7 FROM prefix1 GROUP BY 1,2),
rank3 AS MATERIALIZED (SELECT q.chrom,q.bin,q.rank+(CASE WHEN (q.bin//64)%8=0 THEN 0::BIGINT WHEN (q.bin//64)%8=1 THEN p.p1 WHEN (q.bin//64)%8=2 THEN p.p2 WHEN (q.bin//64)%8=3 THEN p.p3 WHEN (q.bin//64)%8=4 THEN p.p4 WHEN (q.bin//64)%8=5 THEN p.p5 WHEN (q.bin//64)%8=6 THEN p.p6 ELSE p.p7 END) AS rank FROM rank2 q JOIN prefix2 p ON q.chrom=p.chrom AND q.bin//512=p.parent),
prefix3 AS MATERIALIZED (SELECT chrom,parent//8 AS parent,sum(n)::BIGINT AS n,sum(CASE WHEN parent%8<1 THEN n ELSE 0 END)::BIGINT AS p1, sum(CASE WHEN parent%8<2 THEN n ELSE 0 END)::BIGINT AS p2, sum(CASE WHEN parent%8<3 THEN n ELSE 0 END)::BIGINT AS p3, sum(CASE WHEN parent%8<4 THEN n ELSE 0 END)::BIGINT AS p4, sum(CASE WHEN parent%8<5 THEN n ELSE 0 END)::BIGINT AS p5, sum(CASE WHEN parent%8<6 THEN n ELSE 0 END)::BIGINT AS p6, sum(CASE WHEN parent%8<7 THEN n ELSE 0 END)::BIGINT AS p7 FROM prefix2 GROUP BY 1,2),
rank4 AS MATERIALIZED (SELECT q.chrom,q.bin,q.rank+(CASE WHEN (q.bin//512)%8=0 THEN 0::BIGINT WHEN (q.bin//512)%8=1 THEN p.p1 WHEN (q.bin//512)%8=2 THEN p.p2 WHEN (q.bin//512)%8=3 THEN p.p3 WHEN (q.bin//512)%8=4 THEN p.p4 WHEN (q.bin//512)%8=5 THEN p.p5 WHEN (q.bin//512)%8=6 THEN p.p6 ELSE p.p7 END) AS rank FROM rank3 q JOIN prefix3 p ON q.chrom=p.chrom AND q.bin//4096=p.parent),
prefix4 AS MATERIALIZED (SELECT chrom,parent//8 AS parent,sum(n)::BIGINT AS n,sum(CASE WHEN parent%8<1 THEN n ELSE 0 END)::BIGINT AS p1, sum(CASE WHEN parent%8<2 THEN n ELSE 0 END)::BIGINT AS p2, sum(CASE WHEN parent%8<3 THEN n ELSE 0 END)::BIGINT AS p3, sum(CASE WHEN parent%8<4 THEN n ELSE 0 END)::BIGINT AS p4, sum(CASE WHEN parent%8<5 THEN n ELSE 0 END)::BIGINT AS p5, sum(CASE WHEN parent%8<6 THEN n ELSE 0 END)::BIGINT AS p6, sum(CASE WHEN parent%8<7 THEN n ELSE 0 END)::BIGINT AS p7 FROM prefix3 GROUP BY 1,2),
rank5 AS MATERIALIZED (SELECT q.chrom,q.bin,q.rank+(CASE WHEN (q.bin//4096)%8=0 THEN 0::BIGINT WHEN (q.bin//4096)%8=1 THEN p.p1 WHEN (q.bin//4096)%8=2 THEN p.p2 WHEN (q.bin//4096)%8=3 THEN p.p3 WHEN (q.bin//4096)%8=4 THEN p.p4 WHEN (q.bin//4096)%8=5 THEN p.p5 WHEN (q.bin//4096)%8=6 THEN p.p6 ELSE p.p7 END) AS rank FROM rank4 q JOIN prefix4 p ON q.chrom=p.chrom AND q.bin//32768=p.parent),
prefix5 AS MATERIALIZED (SELECT chrom,parent//8 AS parent,sum(n)::BIGINT AS n,sum(CASE WHEN parent%8<1 THEN n ELSE 0 END)::BIGINT AS p1, sum(CASE WHEN parent%8<2 THEN n ELSE 0 END)::BIGINT AS p2, sum(CASE WHEN parent%8<3 THEN n ELSE 0 END)::BIGINT AS p3, sum(CASE WHEN parent%8<4 THEN n ELSE 0 END)::BIGINT AS p4, sum(CASE WHEN parent%8<5 THEN n ELSE 0 END)::BIGINT AS p5, sum(CASE WHEN parent%8<6 THEN n ELSE 0 END)::BIGINT AS p6, sum(CASE WHEN parent%8<7 THEN n ELSE 0 END)::BIGINT AS p7 FROM prefix4 GROUP BY 1,2),
rank6 AS MATERIALIZED (SELECT q.chrom,q.bin,q.rank+(CASE WHEN (q.bin//32768)%8=0 THEN 0::BIGINT WHEN (q.bin//32768)%8=1 THEN p.p1 WHEN (q.bin//32768)%8=2 THEN p.p2 WHEN (q.bin//32768)%8=3 THEN p.p3 WHEN (q.bin//32768)%8=4 THEN p.p4 WHEN (q.bin//32768)%8=5 THEN p.p5 WHEN (q.bin//32768)%8=6 THEN p.p6 ELSE p.p7 END) AS rank FROM rank5 q JOIN prefix5 p ON q.chrom=p.chrom AND q.bin//262144=p.parent),
prefix6 AS MATERIALIZED (SELECT chrom,parent//8 AS parent,sum(n)::BIGINT AS n,sum(CASE WHEN parent%8<1 THEN n ELSE 0 END)::BIGINT AS p1, sum(CASE WHEN parent%8<2 THEN n ELSE 0 END)::BIGINT AS p2, sum(CASE WHEN parent%8<3 THEN n ELSE 0 END)::BIGINT AS p3, sum(CASE WHEN parent%8<4 THEN n ELSE 0 END)::BIGINT AS p4, sum(CASE WHEN parent%8<5 THEN n ELSE 0 END)::BIGINT AS p5, sum(CASE WHEN parent%8<6 THEN n ELSE 0 END)::BIGINT AS p6, sum(CASE WHEN parent%8<7 THEN n ELSE 0 END)::BIGINT AS p7 FROM prefix5 GROUP BY 1,2),
rank7 AS MATERIALIZED (SELECT q.chrom,q.bin,q.rank+(CASE WHEN (q.bin//262144)%8=0 THEN 0::BIGINT WHEN (q.bin//262144)%8=1 THEN p.p1 WHEN (q.bin//262144)%8=2 THEN p.p2 WHEN (q.bin//262144)%8=3 THEN p.p3 WHEN (q.bin//262144)%8=4 THEN p.p4 WHEN (q.bin//262144)%8=5 THEN p.p5 WHEN (q.bin//262144)%8=6 THEN p.p6 ELSE p.p7 END) AS rank FROM rank6 q JOIN prefix6 p ON q.chrom=p.chrom AND q.bin//2097152=p.parent),
prefix7 AS MATERIALIZED (SELECT chrom,parent//8 AS parent,sum(n)::BIGINT AS n,sum(CASE WHEN parent%8<1 THEN n ELSE 0 END)::BIGINT AS p1, sum(CASE WHEN parent%8<2 THEN n ELSE 0 END)::BIGINT AS p2, sum(CASE WHEN parent%8<3 THEN n ELSE 0 END)::BIGINT AS p3, sum(CASE WHEN parent%8<4 THEN n ELSE 0 END)::BIGINT AS p4, sum(CASE WHEN parent%8<5 THEN n ELSE 0 END)::BIGINT AS p5, sum(CASE WHEN parent%8<6 THEN n ELSE 0 END)::BIGINT AS p6, sum(CASE WHEN parent%8<7 THEN n ELSE 0 END)::BIGINT AS p7 FROM prefix6 GROUP BY 1,2),
rank8 AS MATERIALIZED (SELECT q.chrom,q.bin,q.rank+(CASE WHEN (q.bin//2097152)%8=0 THEN 0::BIGINT WHEN (q.bin//2097152)%8=1 THEN p.p1 WHEN (q.bin//2097152)%8=2 THEN p.p2 WHEN (q.bin//2097152)%8=3 THEN p.p3 WHEN (q.bin//2097152)%8=4 THEN p.p4 WHEN (q.bin//2097152)%8=5 THEN p.p5 WHEN (q.bin//2097152)%8=6 THEN p.p6 ELSE p.p7 END) AS rank FROM rank7 q JOIN prefix7 p ON q.chrom=p.chrom AND q.bin//16777216=p.parent),
prefix8 AS MATERIALIZED (SELECT chrom,parent//8 AS parent,sum(n)::BIGINT AS n,sum(CASE WHEN parent%8<1 THEN n ELSE 0 END)::BIGINT AS p1, sum(CASE WHEN parent%8<2 THEN n ELSE 0 END)::BIGINT AS p2, sum(CASE WHEN parent%8<3 THEN n ELSE 0 END)::BIGINT AS p3, sum(CASE WHEN parent%8<4 THEN n ELSE 0 END)::BIGINT AS p4, sum(CASE WHEN parent%8<5 THEN n ELSE 0 END)::BIGINT AS p5, sum(CASE WHEN parent%8<6 THEN n ELSE 0 END)::BIGINT AS p6, sum(CASE WHEN parent%8<7 THEN n ELSE 0 END)::BIGINT AS p7 FROM prefix7 GROUP BY 1,2),
rank9 AS MATERIALIZED (SELECT q.chrom,q.bin,q.rank+(CASE WHEN (q.bin//16777216)%8=0 THEN 0::BIGINT WHEN (q.bin//16777216)%8=1 THEN p.p1 WHEN (q.bin//16777216)%8=2 THEN p.p2 WHEN (q.bin//16777216)%8=3 THEN p.p3 WHEN (q.bin//16777216)%8=4 THEN p.p4 WHEN (q.bin//16777216)%8=5 THEN p.p5 WHEN (q.bin//16777216)%8=6 THEN p.p6 ELSE p.p7 END) AS rank FROM rank8 q JOIN prefix8 p ON q.chrom=p.chrom AND q.bin//134217728=p.parent)
SELECT p.chrom,p.pos,q.rank+(CASE WHEN p.pos%8=0 THEN b.p0 WHEN p.pos%8=1 THEN b.p1 WHEN p.pos%8=2 THEN b.p2 WHEN p.pos%8=3 THEN b.p3 WHEN p.pos%8=4 THEN b.p4 WHEN p.pos%8=5 THEN b.p5 WHEN p.pos%8=6 THEN b.p6 ELSE b.n END) AS depth FROM points p JOIN bins b ON p.chrom=b.chrom AND p.pos//8=b.bin JOIN rank9 q ON b.chrom=q.chrom AND b.bin=q.bin),
depths AS MATERIALIZED (SELECT a.chrom,a.pos,CASE WHEN a.depth>0 THEN 1 ELSE 0 END AS f1,CASE WHEN b.depth>0 THEN 1 ELSE 0 END AS f2 FROM depth1 a JOIN depth2 b ON a.chrom=b.chrom AND a.pos=b.pos),
segments AS MATERIALIZED (WITH point_input AS MATERIALIZED (SELECT * FROM positions),
node0 AS MATERIALIZED (SELECT chrom,pos//16 AS parent,pos%16 AS child,pos FROM point_input),
node1 AS MATERIALIZED (SELECT chrom,parent//16 AS parent,parent%16 AS child,min(pos) AS pos FROM node0 GROUP BY 1,2,3),
node2 AS MATERIALIZED (SELECT chrom,parent//16 AS parent,parent%16 AS child,min(pos) AS pos FROM node1 GROUP BY 1,2,3),
node3 AS MATERIALIZED (SELECT chrom,parent//16 AS parent,parent%16 AS child,min(pos) AS pos FROM node2 GROUP BY 1,2,3),
node4 AS MATERIALIZED (SELECT chrom,parent//16 AS parent,parent%16 AS child,min(pos) AS pos FROM node3 GROUP BY 1,2,3),
node5 AS MATERIALIZED (SELECT chrom,parent//16 AS parent,parent%16 AS child,min(pos) AS pos FROM node4 GROUP BY 1,2,3),
node6 AS MATERIALIZED (SELECT chrom,parent//16 AS parent,parent%16 AS child,min(pos) AS pos FROM node5 GROUP BY 1,2,3),
req0 AS MATERIALIZED (SELECT chrom,pos,pos//16 AS parent,pos%16 AS child FROM point_input),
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
hit6 AS MATERIALIZED (SELECT chrom,s,min(e) AS e FROM candidates6 WHERE pc<bc GROUP BY chrom,s)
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
SELECT chrom,s,e FROM hit6),
boundaries AS MATERIALIZED (SELECT c.chrom,c.pos,c.f1,c.f2 FROM depths c
 LEFT JOIN segments s ON c.chrom=s.chrom AND c.pos=s.e
 LEFT JOIN depths p ON s.chrom=p.chrom AND s.s=p.pos
 WHERE p.pos IS NULL OR c.f1<>p.f1 OR c.f2<>p.f2),
boundary_positions AS MATERIALIZED (SELECT chrom,pos FROM boundaries),
run_segments AS MATERIALIZED (WITH point_input AS MATERIALIZED (SELECT * FROM boundary_positions),
node0 AS MATERIALIZED (SELECT chrom,pos//16 AS parent,pos%16 AS child,pos FROM point_input),
node1 AS MATERIALIZED (SELECT chrom,parent//16 AS parent,parent%16 AS child,min(pos) AS pos FROM node0 GROUP BY 1,2,3),
node2 AS MATERIALIZED (SELECT chrom,parent//16 AS parent,parent%16 AS child,min(pos) AS pos FROM node1 GROUP BY 1,2,3),
node3 AS MATERIALIZED (SELECT chrom,parent//16 AS parent,parent%16 AS child,min(pos) AS pos FROM node2 GROUP BY 1,2,3),
node4 AS MATERIALIZED (SELECT chrom,parent//16 AS parent,parent%16 AS child,min(pos) AS pos FROM node3 GROUP BY 1,2,3),
node5 AS MATERIALIZED (SELECT chrom,parent//16 AS parent,parent%16 AS child,min(pos) AS pos FROM node4 GROUP BY 1,2,3),
node6 AS MATERIALIZED (SELECT chrom,parent//16 AS parent,parent%16 AS child,min(pos) AS pos FROM node5 GROUP BY 1,2,3),
req0 AS MATERIALIZED (SELECT chrom,pos,pos//16 AS parent,pos%16 AS child FROM point_input),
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
hit6 AS MATERIALIZED (SELECT chrom,s,min(e) AS e FROM candidates6 WHERE pc<bc GROUP BY chrom,s)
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
SELECT chrom,s,e FROM hit6)
SELECT o.label AS chrom,s.s AS chromStart,s.e AS chromEnd,b.f1+b.f2 AS num_sources,
 CASE WHEN b.f1=1 AND b.f2=1 THEN '1,2' WHEN b.f1=1 THEN '1' ELSE '2' END AS source_list,
 b.f1 AS file1,b.f2 AS file2
 FROM boundaries b JOIN run_segments s ON b.chrom=s.chrom AND b.pos=s.s JOIN stream o ON b.chrom=o.step
 WHERE s.e>s.s AND b.f1+b.f2>0 ORDER BY o.step,s.s;
