WITH _sirius_bed2_start_points AS MATERIALIZED (
SELECT chrom,chromStart AS pos FROM bed2 GROUP BY chrom,chromStart
),
_sirius_bed2_start_probes AS MATERIALIZED (
WITH p AS MATERIALIZED (SELECT * FROM _sirius_bed2_start_points)
        SELECT chrom,pos AS pos,pos AS point,128::BIGINT AS _width,(pos)//128 AS _cell FROM p
        UNION ALL SELECT chrom,pos AS pos,pos AS point,128::BIGINT AS _width,(pos)//128-1 AS _cell FROM p
),
_sirius_bed2_index AS MATERIALIZED (
SELECT chrom,chromStart,chromEnd,_row_id,128::BIGINT AS _width,chromStart//128 AS _cell FROM bed2
),
_sirius_bed2_starts AS MATERIALIZED (
WITH candidates AS MATERIALIZED (
 SELECT p.chrom,p.pos,b.chromStart AS bs,b.chromEnd AS be
 FROM _sirius_bed2_start_probes p JOIN _sirius_bed2_index b
 ON p.chrom=b.chrom AND p._width=b._width AND p._cell=b._cell),
 covered AS MATERIALIZED (SELECT chrom,pos FROM candidates
 WHERE bs < pos AND be >= pos GROUP BY chrom,pos)
 SELECT p.chrom,p.pos FROM _sirius_bed2_start_points p LEFT JOIN covered c ON p.chrom=c.chrom AND p.pos=c.pos
 WHERE c.pos IS NULL
),
_sirius_bed2_end_points AS MATERIALIZED (
SELECT chrom,chromEnd AS pos FROM bed2 GROUP BY chrom,chromEnd
),
_sirius_bed2_end_probes AS MATERIALIZED (
WITH p AS MATERIALIZED (SELECT * FROM _sirius_bed2_end_points)
        SELECT chrom,pos AS pos,pos AS point,128::BIGINT AS _width,(pos)//128 AS _cell FROM p
        UNION ALL SELECT chrom,pos AS pos,pos AS point,128::BIGINT AS _width,(pos)//128-1 AS _cell FROM p
),
_sirius_bed2_ends AS MATERIALIZED (
WITH candidates AS MATERIALIZED (
 SELECT p.chrom,p.pos,b.chromStart AS bs,b.chromEnd AS be
 FROM _sirius_bed2_end_probes p JOIN _sirius_bed2_index b
 ON p.chrom=b.chrom AND p._width=b._width AND p._cell=b._cell),
 covered AS MATERIALIZED (SELECT chrom,pos FROM candidates
 WHERE bs <= pos AND be > pos GROUP BY chrom,pos)
 SELECT p.chrom,p.pos FROM _sirius_bed2_end_points p LEFT JOIN covered c ON p.chrom=c.chrom AND p.pos=c.pos
 WHERE c.pos IS NULL
),
_sirius_bed2_gap_points AS MATERIALIZED (
SELECT chrom,pos FROM (
 SELECT chrom,pos FROM _sirius_bed2_starts UNION ALL SELECT chrom,pos FROM _sirius_bed2_ends
 UNION ALL SELECT chrom,0::BIGINT FROM genome UNION ALL SELECT chrom,size FROM genome) t GROUP BY chrom,pos
),
_sirius_bed2_gap_pairs AS MATERIALIZED (
WITH point_input AS MATERIALIZED (SELECT * FROM _sirius_bed2_gap_points),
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
_sirius_bed2_gap_origins AS MATERIALIZED (
SELECT chrom,pos FROM (
 SELECT chrom,pos FROM _sirius_bed2_ends UNION ALL SELECT chrom,0::BIGINT FROM genome) t GROUP BY chrom,pos
),
_sirius_bed2_gap_probes AS MATERIALIZED (
WITH p AS MATERIALIZED (SELECT * FROM _sirius_bed2_gap_origins)
        SELECT chrom,pos AS pos,pos AS point,128::BIGINT AS _width,(pos)//128 AS _cell FROM p
        UNION ALL SELECT chrom,pos AS pos,pos AS point,128::BIGINT AS _width,(pos)//128-1 AS _cell FROM p
),
_sirius_bed2_uncovered_origins AS MATERIALIZED (
WITH candidates AS MATERIALIZED (
 SELECT p.chrom,p.pos,b.chromStart AS bs,b.chromEnd AS be
 FROM _sirius_bed2_gap_probes p JOIN _sirius_bed2_index b
 ON p.chrom=b.chrom AND p._width=b._width AND p._cell=b._cell),
 covered AS MATERIALIZED (SELECT chrom,pos FROM candidates
 WHERE bs <= pos AND be > pos GROUP BY chrom,pos)
 SELECT p.chrom,p.pos FROM _sirius_bed2_gap_origins p LEFT JOIN covered c ON p.chrom=c.chrom AND p.pos=c.pos
 WHERE c.pos IS NULL
),
_sirius_bed2_gaps AS MATERIALIZED (
WITH _gpu_input_0 AS MATERIALIZED (SELECT * FROM _sirius_bed2_gap_pairs),
_gpu_input_1 AS MATERIALIZED (SELECT * FROM _sirius_bed2_uncovered_origins)
SELECT * FROM (SELECT g.chrom,g.s AS chromStart,g.e AS chromEnd
 FROM _gpu_input_0 g JOIN _gpu_input_1 u ON g.chrom=u.chrom AND g.s=u.pos WHERE g.e>g.s) AS _gpu_body
),
_sirius_bed2_gaps_ids AS MATERIALIZED (
SELECT b.*,b.chromStart+g.base AS _row_id
                FROM _sirius_bed2_gaps b JOIN genome_offsets g USING (chrom)
),
_sirius_a_gaps_b AS MATERIALIZED (
WITH left_input AS MATERIALIZED (SELECT * FROM bed1),
 right_input AS MATERIALIZED (SELECT * FROM _sirius_bed2_gaps_ids),
 li AS (SELECT *,_sirius_width(chromStart,chromEnd) AS _width,
 _sirius_cell(chromStart,_sirius_width(chromStart,chromEnd)) AS _cell FROM left_input),
 ri AS (SELECT *,_sirius_width(chromStart,chromEnd) AS _width,
 _sirius_cell(chromStart,_sirius_width(chromStart,chromEnd)) AS _cell FROM right_input),
 lp AS (SELECT chrom,chromStart AS pos,_row_id AS id,128::BIGINT AS _width,chromStart // 128 AS _cell FROM left_input
UNION ALL
SELECT chrom,chromStart AS pos,_row_id AS id,1024::BIGINT AS _width,chromStart // 1024 AS _cell FROM left_input
UNION ALL
SELECT chrom,chromStart AS pos,_row_id AS id,8192::BIGINT AS _width,chromStart // 8192 AS _cell FROM left_input
UNION ALL
SELECT chrom,chromStart AS pos,_row_id AS id,65536::BIGINT AS _width,chromStart // 65536 AS _cell FROM left_input
UNION ALL
SELECT chrom,chromStart AS pos,_row_id AS id,524288::BIGINT AS _width,chromStart // 524288 AS _cell FROM left_input
UNION ALL
SELECT chrom,chromStart AS pos,_row_id AS id,4194304::BIGINT AS _width,chromStart // 4194304 AS _cell FROM left_input
UNION ALL
SELECT chrom,chromStart AS pos,_row_id AS id,33554432::BIGINT AS _width,chromStart // 33554432 AS _cell FROM left_input
UNION ALL
SELECT chrom,chromStart AS pos,_row_id AS id,268435456::BIGINT AS _width,chromStart // 268435456 AS _cell FROM left_input),rp AS (SELECT chrom,chromStart AS pos,_row_id AS id,128::BIGINT AS _width,chromStart // 128 AS _cell FROM right_input
UNION ALL
SELECT chrom,chromStart AS pos,_row_id AS id,1024::BIGINT AS _width,chromStart // 1024 AS _cell FROM right_input
UNION ALL
SELECT chrom,chromStart AS pos,_row_id AS id,8192::BIGINT AS _width,chromStart // 8192 AS _cell FROM right_input
UNION ALL
SELECT chrom,chromStart AS pos,_row_id AS id,65536::BIGINT AS _width,chromStart // 65536 AS _cell FROM right_input
UNION ALL
SELECT chrom,chromStart AS pos,_row_id AS id,524288::BIGINT AS _width,chromStart // 524288 AS _cell FROM right_input
UNION ALL
SELECT chrom,chromStart AS pos,_row_id AS id,4194304::BIGINT AS _width,chromStart // 4194304 AS _cell FROM right_input
UNION ALL
SELECT chrom,chromStart AS pos,_row_id AS id,33554432::BIGINT AS _width,chromStart // 33554432 AS _cell FROM right_input
UNION ALL
SELECT chrom,chromStart AS pos,_row_id AS id,268435456::BIGINT AS _width,chromStart // 268435456 AS _cell FROM right_input),
 lc AS MATERIALIZED (SELECT p.id AS a_id,b._row_id AS b_id,p.pos AS s,b.chromStart AS bs,b.chromEnd AS be
 FROM lp p JOIN ri b ON p.chrom=b.chrom AND p._width=b._width AND p._cell=b._cell),
 lh AS MATERIALIZED (SELECT a_id,b_id,s,be FROM lc WHERE bs<=s AND be>s),
 rc AS MATERIALIZED (SELECT a._row_id AS a_id,p.id AS b_id,p.pos AS s,a.chromStart AS bs,a.chromEnd AS be
 FROM rp p JOIN li a ON p.chrom=a.chrom AND p._width=a._width AND p._cell=a._cell),
 rh AS MATERIALIZED (SELECT a_id,b_id,s,be FROM rc WHERE bs<s AND be>s)
 SELECT h.a_id,h.b_id,h.s,CASE WHEN a.chromEnd<h.be THEN a.chromEnd ELSE h.be END AS e
 FROM lh h JOIN left_input a ON a._row_id=h.a_id
 UNION ALL
 SELECT h.a_id,h.b_id,h.s,CASE WHEN b.chromEnd<h.be THEN b.chromEnd ELSE h.be END AS e
 FROM rh h JOIN right_input b ON b._row_id=h.b_id
)
SELECT * FROM (
-- Sirius stable 8d17afec / DuckDB 1.5.6. Run prepare_rewrites.prepare() before loading Sirius.
SELECT * FROM (WITH _gpu_input_0 AS MATERIALIZED (SELECT * FROM _sirius_a_gaps_b)
SELECT * FROM (SELECT a.chrom,h.s AS chromStart,h.e AS chromEnd,a.name,a.score,a.strand
            FROM _gpu_input_0 h JOIN bed1 a ON a._row_id=h.a_id
            ORDER BY a._row_id,h.s) AS _gpu_body) AS _nonempty_input WHERE _sirius_has_bed1()
) _flat_result;
