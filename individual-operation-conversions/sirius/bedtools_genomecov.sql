WITH _sirius_genome_points AS MATERIALIZED (
WITH events AS (
 SELECT chrom,chromStart AS pos,1::BIGINT AS delta FROM bed
 UNION ALL SELECT chrom,chromEnd,-1::BIGINT FROM bed
 UNION ALL SELECT chrom,0::BIGINT,0::BIGINT FROM genome
 UNION ALL SELECT chrom,size,0::BIGINT FROM genome)
 SELECT chrom,pos,sum(delta)::BIGINT AS delta FROM events GROUP BY chrom,pos
),
_sirius_genome_segments AS MATERIALIZED (
WITH point_input AS MATERIALIZED (SELECT * FROM _sirius_genome_points),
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
SELECT chrom,s,e FROM hit6
),
_sirius_genome_depth AS MATERIALIZED (
WITH points AS MATERIALIZED (SELECT * FROM _sirius_genome_points),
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
SELECT p.chrom,p.pos,q.rank+(CASE WHEN p.pos%8=0 THEN b.p0 WHEN p.pos%8=1 THEN b.p1 WHEN p.pos%8=2 THEN b.p2 WHEN p.pos%8=3 THEN b.p3 WHEN p.pos%8=4 THEN b.p4 WHEN p.pos%8=5 THEN b.p5 WHEN p.pos%8=6 THEN b.p6 ELSE b.n END) AS depth FROM points p JOIN bins b ON p.chrom=b.chrom AND p.pos//8=b.bin JOIN rank9 q ON b.chrom=q.chrom AND b.bin=q.bin
)
SELECT * FROM (
-- Sirius stable 8d17afec / DuckDB 1.5.6. Run prepare_rewrites.prepare() before loading Sirius.
-- Export fraction with %.6g.
WITH _gpu_input_0 AS MATERIALIZED (SELECT * FROM _sirius_genome_segments),
_gpu_input_1 AS MATERIALIZED (SELECT * FROM _sirius_genome_depth)
SELECT * FROM (WITH input_order AS MATERIALIZED (
            SELECT chrom,min(_row_id) AS ord FROM bed GROUP BY chrom),
        lengths AS MATERIALIZED (
            SELECT s.chrom,d.depth,sum(s.e-s.s)::BIGINT AS bases
            FROM _gpu_input_0 s JOIN _gpu_input_1 d ON s.chrom=d.chrom AND s.s=d.pos
            GROUP BY s.chrom,d.depth),
        reference_order AS MATERIALIZED (
            SELECT g.chrom,g.size,CASE WHEN o.ord IS NULL THEN 1 ELSE 0 END AS absent,
                (CASE WHEN o.ord IS NULL THEN g._row_id ELSE o.ord END) AS chrom_order
            FROM genome g LEFT JOIN input_order o ON o.chrom=g.chrom),
        histogram AS MATERIALIZED (
            SELECT l.chrom,l.depth,l.bases,r.size,r.absent,r.chrom_order
            FROM lengths l JOIN reference_order r ON l.chrom=r.chrom),
        totals AS MATERIALIZED (SELECT sum(size)::BIGINT AS size,min(0-_row_id)::BIGINT AS min_depth FROM genome),
        whole_counts AS MATERIALIZED (SELECT depth,sum(bases)::BIGINT AS bases FROM histogram GROUP BY depth),
        whole AS MATERIALIZED (SELECT h.depth,h.bases,t.size
            FROM whole_counts h JOIN totals t ON h.depth>=t.min_depth), combined AS (
            SELECT chrom,depth,bases,size,absent,chrom_order,0 AS section FROM histogram
            UNION ALL SELECT 'genome',depth,bases,size,0,0::BIGINT,1 FROM whole)
        SELECT chrom,depth,bases,size,(bases::FLOAT/size::FLOAT)::FLOAT::DOUBLE AS fraction
        FROM combined ORDER BY section,absent,chrom_order,depth) AS _gpu_body
) _flat_result;
