WITH _sirius_bed_start_points AS MATERIALIZED (
SELECT chrom,chromStart AS pos FROM bed GROUP BY chrom,chromStart
),
_sirius_bed_start_probes AS MATERIALIZED (
WITH p AS MATERIALIZED (SELECT * FROM _sirius_bed_start_points)
        SELECT chrom,pos AS pos,pos AS point,128::BIGINT AS _width,(pos)//128 AS _cell FROM p
        UNION ALL SELECT chrom,pos AS pos,pos AS point,128::BIGINT AS _width,(pos)//128-1 AS _cell FROM p
),
_sirius_bed_index AS MATERIALIZED (
SELECT chrom,chromStart,chromEnd,_row_id,128::BIGINT AS _width,chromStart//128 AS _cell FROM bed
),
_sirius_bed_starts AS MATERIALIZED (
WITH candidates AS MATERIALIZED (
 SELECT p.chrom,p.pos,b.chromStart AS bs,b.chromEnd AS be
 FROM _sirius_bed_start_probes p JOIN _sirius_bed_index b
 ON p.chrom=b.chrom AND p._width=b._width AND p._cell=b._cell),
 covered AS MATERIALIZED (SELECT chrom,pos FROM candidates
 WHERE bs < pos AND be >= pos GROUP BY chrom,pos)
 SELECT p.chrom,p.pos FROM _sirius_bed_start_points p LEFT JOIN covered c ON p.chrom=c.chrom AND p.pos=c.pos
 WHERE c.pos IS NULL
),
_sirius_cluster_marks AS MATERIALIZED (
WITH _gpu_input_0 AS MATERIALIZED (SELECT * FROM _sirius_bed_starts)
SELECT * FROM (SELECT 'global' AS chrom,min(b._row_id) AS pos
        FROM bed b JOIN _gpu_input_0 s ON b.chrom=s.chrom AND b.chromStart=s.pos
        GROUP BY b.chrom,b.chromStart) AS _gpu_body
),
_sirius_cluster_ids AS MATERIALIZED (
WITH marks AS MATERIALIZED (SELECT pos,pos//16 AS block,pos%16 AS child FROM _sirius_cluster_marks),
leaf AS MATERIALIZED (SELECT m.block,count(*)::BIGINT AS n,sum(w.weight)::BIGINT AS mask
            FROM marks m JOIN opt_weights w ON m.child=w.child GROUP BY m.block),
blocks AS MATERIALIZED (SELECT _row_id//16 AS block FROM bed GROUP BY 1),
rank0 AS MATERIALIZED (SELECT block,0::BIGINT AS rank FROM blocks),
prefix0 AS MATERIALIZED (SELECT block//16 AS parent,sum(n)::BIGINT AS n,sum(CASE WHEN block%16<1 THEN n ELSE 0 END)::BIGINT AS p1, sum(CASE WHEN block%16<2 THEN n ELSE 0 END)::BIGINT AS p2, sum(CASE WHEN block%16<3 THEN n ELSE 0 END)::BIGINT AS p3, sum(CASE WHEN block%16<4 THEN n ELSE 0 END)::BIGINT AS p4, sum(CASE WHEN block%16<5 THEN n ELSE 0 END)::BIGINT AS p5, sum(CASE WHEN block%16<6 THEN n ELSE 0 END)::BIGINT AS p6, sum(CASE WHEN block%16<7 THEN n ELSE 0 END)::BIGINT AS p7, sum(CASE WHEN block%16<8 THEN n ELSE 0 END)::BIGINT AS p8, sum(CASE WHEN block%16<9 THEN n ELSE 0 END)::BIGINT AS p9, sum(CASE WHEN block%16<10 THEN n ELSE 0 END)::BIGINT AS p10, sum(CASE WHEN block%16<11 THEN n ELSE 0 END)::BIGINT AS p11, sum(CASE WHEN block%16<12 THEN n ELSE 0 END)::BIGINT AS p12, sum(CASE WHEN block%16<13 THEN n ELSE 0 END)::BIGINT AS p13, sum(CASE WHEN block%16<14 THEN n ELSE 0 END)::BIGINT AS p14, sum(CASE WHEN block%16<15 THEN n ELSE 0 END)::BIGINT AS p15 FROM leaf GROUP BY 1),
rank1 AS MATERIALIZED (SELECT q.block,
            q.rank+CASE WHEN p.parent IS NULL THEN 0::BIGINT ELSE (CASE WHEN (q.block//1)%16=0 THEN 0::BIGINT WHEN (q.block//1)%16=1 THEN p.p1 WHEN (q.block//1)%16=2 THEN p.p2 WHEN (q.block//1)%16=3 THEN p.p3 WHEN (q.block//1)%16=4 THEN p.p4 WHEN (q.block//1)%16=5 THEN p.p5 WHEN (q.block//1)%16=6 THEN p.p6 WHEN (q.block//1)%16=7 THEN p.p7 WHEN (q.block//1)%16=8 THEN p.p8 WHEN (q.block//1)%16=9 THEN p.p9 WHEN (q.block//1)%16=10 THEN p.p10 WHEN (q.block//1)%16=11 THEN p.p11 WHEN (q.block//1)%16=12 THEN p.p12 WHEN (q.block//1)%16=13 THEN p.p13 WHEN (q.block//1)%16=14 THEN p.p14 ELSE p.p15 END) END AS rank
            FROM rank0 q LEFT JOIN prefix0 p ON q.block//16=p.parent),
prefix1 AS MATERIALIZED (SELECT parent//16 AS parent,sum(n)::BIGINT AS n,sum(CASE WHEN parent%16<1 THEN n ELSE 0 END)::BIGINT AS p1, sum(CASE WHEN parent%16<2 THEN n ELSE 0 END)::BIGINT AS p2, sum(CASE WHEN parent%16<3 THEN n ELSE 0 END)::BIGINT AS p3, sum(CASE WHEN parent%16<4 THEN n ELSE 0 END)::BIGINT AS p4, sum(CASE WHEN parent%16<5 THEN n ELSE 0 END)::BIGINT AS p5, sum(CASE WHEN parent%16<6 THEN n ELSE 0 END)::BIGINT AS p6, sum(CASE WHEN parent%16<7 THEN n ELSE 0 END)::BIGINT AS p7, sum(CASE WHEN parent%16<8 THEN n ELSE 0 END)::BIGINT AS p8, sum(CASE WHEN parent%16<9 THEN n ELSE 0 END)::BIGINT AS p9, sum(CASE WHEN parent%16<10 THEN n ELSE 0 END)::BIGINT AS p10, sum(CASE WHEN parent%16<11 THEN n ELSE 0 END)::BIGINT AS p11, sum(CASE WHEN parent%16<12 THEN n ELSE 0 END)::BIGINT AS p12, sum(CASE WHEN parent%16<13 THEN n ELSE 0 END)::BIGINT AS p13, sum(CASE WHEN parent%16<14 THEN n ELSE 0 END)::BIGINT AS p14, sum(CASE WHEN parent%16<15 THEN n ELSE 0 END)::BIGINT AS p15 FROM prefix0 GROUP BY 1),
rank2 AS MATERIALIZED (SELECT q.block,
            q.rank+CASE WHEN p.parent IS NULL THEN 0::BIGINT ELSE (CASE WHEN (q.block//16)%16=0 THEN 0::BIGINT WHEN (q.block//16)%16=1 THEN p.p1 WHEN (q.block//16)%16=2 THEN p.p2 WHEN (q.block//16)%16=3 THEN p.p3 WHEN (q.block//16)%16=4 THEN p.p4 WHEN (q.block//16)%16=5 THEN p.p5 WHEN (q.block//16)%16=6 THEN p.p6 WHEN (q.block//16)%16=7 THEN p.p7 WHEN (q.block//16)%16=8 THEN p.p8 WHEN (q.block//16)%16=9 THEN p.p9 WHEN (q.block//16)%16=10 THEN p.p10 WHEN (q.block//16)%16=11 THEN p.p11 WHEN (q.block//16)%16=12 THEN p.p12 WHEN (q.block//16)%16=13 THEN p.p13 WHEN (q.block//16)%16=14 THEN p.p14 ELSE p.p15 END) END AS rank
            FROM rank1 q LEFT JOIN prefix1 p ON q.block//256=p.parent),
prefix2 AS MATERIALIZED (SELECT parent//16 AS parent,sum(n)::BIGINT AS n,sum(CASE WHEN parent%16<1 THEN n ELSE 0 END)::BIGINT AS p1, sum(CASE WHEN parent%16<2 THEN n ELSE 0 END)::BIGINT AS p2, sum(CASE WHEN parent%16<3 THEN n ELSE 0 END)::BIGINT AS p3, sum(CASE WHEN parent%16<4 THEN n ELSE 0 END)::BIGINT AS p4, sum(CASE WHEN parent%16<5 THEN n ELSE 0 END)::BIGINT AS p5, sum(CASE WHEN parent%16<6 THEN n ELSE 0 END)::BIGINT AS p6, sum(CASE WHEN parent%16<7 THEN n ELSE 0 END)::BIGINT AS p7, sum(CASE WHEN parent%16<8 THEN n ELSE 0 END)::BIGINT AS p8, sum(CASE WHEN parent%16<9 THEN n ELSE 0 END)::BIGINT AS p9, sum(CASE WHEN parent%16<10 THEN n ELSE 0 END)::BIGINT AS p10, sum(CASE WHEN parent%16<11 THEN n ELSE 0 END)::BIGINT AS p11, sum(CASE WHEN parent%16<12 THEN n ELSE 0 END)::BIGINT AS p12, sum(CASE WHEN parent%16<13 THEN n ELSE 0 END)::BIGINT AS p13, sum(CASE WHEN parent%16<14 THEN n ELSE 0 END)::BIGINT AS p14, sum(CASE WHEN parent%16<15 THEN n ELSE 0 END)::BIGINT AS p15 FROM prefix1 GROUP BY 1),
rank3 AS MATERIALIZED (SELECT q.block,
            q.rank+CASE WHEN p.parent IS NULL THEN 0::BIGINT ELSE (CASE WHEN (q.block//256)%16=0 THEN 0::BIGINT WHEN (q.block//256)%16=1 THEN p.p1 WHEN (q.block//256)%16=2 THEN p.p2 WHEN (q.block//256)%16=3 THEN p.p3 WHEN (q.block//256)%16=4 THEN p.p4 WHEN (q.block//256)%16=5 THEN p.p5 WHEN (q.block//256)%16=6 THEN p.p6 WHEN (q.block//256)%16=7 THEN p.p7 WHEN (q.block//256)%16=8 THEN p.p8 WHEN (q.block//256)%16=9 THEN p.p9 WHEN (q.block//256)%16=10 THEN p.p10 WHEN (q.block//256)%16=11 THEN p.p11 WHEN (q.block//256)%16=12 THEN p.p12 WHEN (q.block//256)%16=13 THEN p.p13 WHEN (q.block//256)%16=14 THEN p.p14 ELSE p.p15 END) END AS rank
            FROM rank2 q LEFT JOIN prefix2 p ON q.block//4096=p.parent),
prefix3 AS MATERIALIZED (SELECT parent//16 AS parent,sum(n)::BIGINT AS n,sum(CASE WHEN parent%16<1 THEN n ELSE 0 END)::BIGINT AS p1, sum(CASE WHEN parent%16<2 THEN n ELSE 0 END)::BIGINT AS p2, sum(CASE WHEN parent%16<3 THEN n ELSE 0 END)::BIGINT AS p3, sum(CASE WHEN parent%16<4 THEN n ELSE 0 END)::BIGINT AS p4, sum(CASE WHEN parent%16<5 THEN n ELSE 0 END)::BIGINT AS p5, sum(CASE WHEN parent%16<6 THEN n ELSE 0 END)::BIGINT AS p6, sum(CASE WHEN parent%16<7 THEN n ELSE 0 END)::BIGINT AS p7, sum(CASE WHEN parent%16<8 THEN n ELSE 0 END)::BIGINT AS p8, sum(CASE WHEN parent%16<9 THEN n ELSE 0 END)::BIGINT AS p9, sum(CASE WHEN parent%16<10 THEN n ELSE 0 END)::BIGINT AS p10, sum(CASE WHEN parent%16<11 THEN n ELSE 0 END)::BIGINT AS p11, sum(CASE WHEN parent%16<12 THEN n ELSE 0 END)::BIGINT AS p12, sum(CASE WHEN parent%16<13 THEN n ELSE 0 END)::BIGINT AS p13, sum(CASE WHEN parent%16<14 THEN n ELSE 0 END)::BIGINT AS p14, sum(CASE WHEN parent%16<15 THEN n ELSE 0 END)::BIGINT AS p15 FROM prefix2 GROUP BY 1),
rank4 AS MATERIALIZED (SELECT q.block,
            q.rank+CASE WHEN p.parent IS NULL THEN 0::BIGINT ELSE (CASE WHEN (q.block//4096)%16=0 THEN 0::BIGINT WHEN (q.block//4096)%16=1 THEN p.p1 WHEN (q.block//4096)%16=2 THEN p.p2 WHEN (q.block//4096)%16=3 THEN p.p3 WHEN (q.block//4096)%16=4 THEN p.p4 WHEN (q.block//4096)%16=5 THEN p.p5 WHEN (q.block//4096)%16=6 THEN p.p6 WHEN (q.block//4096)%16=7 THEN p.p7 WHEN (q.block//4096)%16=8 THEN p.p8 WHEN (q.block//4096)%16=9 THEN p.p9 WHEN (q.block//4096)%16=10 THEN p.p10 WHEN (q.block//4096)%16=11 THEN p.p11 WHEN (q.block//4096)%16=12 THEN p.p12 WHEN (q.block//4096)%16=13 THEN p.p13 WHEN (q.block//4096)%16=14 THEN p.p14 ELSE p.p15 END) END AS rank
            FROM rank3 q LEFT JOIN prefix3 p ON q.block//65536=p.parent),
prefix4 AS MATERIALIZED (SELECT parent//16 AS parent,sum(n)::BIGINT AS n,sum(CASE WHEN parent%16<1 THEN n ELSE 0 END)::BIGINT AS p1, sum(CASE WHEN parent%16<2 THEN n ELSE 0 END)::BIGINT AS p2, sum(CASE WHEN parent%16<3 THEN n ELSE 0 END)::BIGINT AS p3, sum(CASE WHEN parent%16<4 THEN n ELSE 0 END)::BIGINT AS p4, sum(CASE WHEN parent%16<5 THEN n ELSE 0 END)::BIGINT AS p5, sum(CASE WHEN parent%16<6 THEN n ELSE 0 END)::BIGINT AS p6, sum(CASE WHEN parent%16<7 THEN n ELSE 0 END)::BIGINT AS p7, sum(CASE WHEN parent%16<8 THEN n ELSE 0 END)::BIGINT AS p8, sum(CASE WHEN parent%16<9 THEN n ELSE 0 END)::BIGINT AS p9, sum(CASE WHEN parent%16<10 THEN n ELSE 0 END)::BIGINT AS p10, sum(CASE WHEN parent%16<11 THEN n ELSE 0 END)::BIGINT AS p11, sum(CASE WHEN parent%16<12 THEN n ELSE 0 END)::BIGINT AS p12, sum(CASE WHEN parent%16<13 THEN n ELSE 0 END)::BIGINT AS p13, sum(CASE WHEN parent%16<14 THEN n ELSE 0 END)::BIGINT AS p14, sum(CASE WHEN parent%16<15 THEN n ELSE 0 END)::BIGINT AS p15 FROM prefix3 GROUP BY 1),
rank5 AS MATERIALIZED (SELECT q.block,
            q.rank+CASE WHEN p.parent IS NULL THEN 0::BIGINT ELSE (CASE WHEN (q.block//65536)%16=0 THEN 0::BIGINT WHEN (q.block//65536)%16=1 THEN p.p1 WHEN (q.block//65536)%16=2 THEN p.p2 WHEN (q.block//65536)%16=3 THEN p.p3 WHEN (q.block//65536)%16=4 THEN p.p4 WHEN (q.block//65536)%16=5 THEN p.p5 WHEN (q.block//65536)%16=6 THEN p.p6 WHEN (q.block//65536)%16=7 THEN p.p7 WHEN (q.block//65536)%16=8 THEN p.p8 WHEN (q.block//65536)%16=9 THEN p.p9 WHEN (q.block//65536)%16=10 THEN p.p10 WHEN (q.block//65536)%16=11 THEN p.p11 WHEN (q.block//65536)%16=12 THEN p.p12 WHEN (q.block//65536)%16=13 THEN p.p13 WHEN (q.block//65536)%16=14 THEN p.p14 ELSE p.p15 END) END AS rank
            FROM rank4 q LEFT JOIN prefix4 p ON q.block//1048576=p.parent),
prefix5 AS MATERIALIZED (SELECT parent//16 AS parent,sum(n)::BIGINT AS n,sum(CASE WHEN parent%16<1 THEN n ELSE 0 END)::BIGINT AS p1, sum(CASE WHEN parent%16<2 THEN n ELSE 0 END)::BIGINT AS p2, sum(CASE WHEN parent%16<3 THEN n ELSE 0 END)::BIGINT AS p3, sum(CASE WHEN parent%16<4 THEN n ELSE 0 END)::BIGINT AS p4, sum(CASE WHEN parent%16<5 THEN n ELSE 0 END)::BIGINT AS p5, sum(CASE WHEN parent%16<6 THEN n ELSE 0 END)::BIGINT AS p6, sum(CASE WHEN parent%16<7 THEN n ELSE 0 END)::BIGINT AS p7, sum(CASE WHEN parent%16<8 THEN n ELSE 0 END)::BIGINT AS p8, sum(CASE WHEN parent%16<9 THEN n ELSE 0 END)::BIGINT AS p9, sum(CASE WHEN parent%16<10 THEN n ELSE 0 END)::BIGINT AS p10, sum(CASE WHEN parent%16<11 THEN n ELSE 0 END)::BIGINT AS p11, sum(CASE WHEN parent%16<12 THEN n ELSE 0 END)::BIGINT AS p12, sum(CASE WHEN parent%16<13 THEN n ELSE 0 END)::BIGINT AS p13, sum(CASE WHEN parent%16<14 THEN n ELSE 0 END)::BIGINT AS p14, sum(CASE WHEN parent%16<15 THEN n ELSE 0 END)::BIGINT AS p15 FROM prefix4 GROUP BY 1),
rank6 AS MATERIALIZED (SELECT q.block,
            q.rank+CASE WHEN p.parent IS NULL THEN 0::BIGINT ELSE (CASE WHEN (q.block//1048576)%16=0 THEN 0::BIGINT WHEN (q.block//1048576)%16=1 THEN p.p1 WHEN (q.block//1048576)%16=2 THEN p.p2 WHEN (q.block//1048576)%16=3 THEN p.p3 WHEN (q.block//1048576)%16=4 THEN p.p4 WHEN (q.block//1048576)%16=5 THEN p.p5 WHEN (q.block//1048576)%16=6 THEN p.p6 WHEN (q.block//1048576)%16=7 THEN p.p7 WHEN (q.block//1048576)%16=8 THEN p.p8 WHEN (q.block//1048576)%16=9 THEN p.p9 WHEN (q.block//1048576)%16=10 THEN p.p10 WHEN (q.block//1048576)%16=11 THEN p.p11 WHEN (q.block//1048576)%16=12 THEN p.p12 WHEN (q.block//1048576)%16=13 THEN p.p13 WHEN (q.block//1048576)%16=14 THEN p.p14 ELSE p.p15 END) END AS rank
            FROM rank5 q LEFT JOIN prefix5 p ON q.block//16777216=p.parent),
rows AS MATERIALIZED (SELECT b._row_id,q.rank,b._row_id%16 AS child,
        CASE WHEN l.mask IS NULL THEN 0::BIGINT ELSE l.mask END AS mask
        FROM bed b JOIN rank6 q ON b._row_id//16=q.block LEFT JOIN leaf l ON q.block=l.block)
SELECT r._row_id,r.rank+t.n AS cluster_id
        FROM rows r JOIN opt_prefix16 t ON r.mask=t.mask AND r.child=t.child
)
SELECT * FROM (
-- Sirius stable 8d17afec / DuckDB 1.5.6. Run prepare_rewrites.prepare() before loading Sirius.
SELECT * FROM (WITH _gpu_input_0 AS MATERIALIZED (SELECT * FROM _sirius_cluster_ids)
SELECT * FROM (SELECT b.chrom,b.chromStart,b.chromEnd,b.name,b.score,b.strand,c.cluster_id
        FROM bed b JOIN _gpu_input_0 c USING (_row_id) ORDER BY b._row_id) AS _gpu_body) AS _nonempty_input WHERE _sirius_has_bed()
) _flat_result;
