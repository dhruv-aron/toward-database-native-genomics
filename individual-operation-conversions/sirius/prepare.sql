-- Catalog definitions only; execute BEFORE loading Sirius.
-- Views/macros expand into the GPU SELECT; no coverage/merge result is cached.
CREATE OR REPLACE TEMP MACRO _sirius_width(s,e) AS (CASE WHEN s // 128 = e // 128 THEN 128::BIGINT WHEN s // 1024 = e // 1024 THEN 1024::BIGINT WHEN s // 8192 = e // 8192 THEN 8192::BIGINT WHEN s // 65536 = e // 65536 THEN 65536::BIGINT WHEN s // 524288 = e // 524288 THEN 524288::BIGINT WHEN s // 4194304 = e // 4194304 THEN 4194304::BIGINT WHEN s // 33554432 = e // 33554432 THEN 33554432::BIGINT WHEN s // 268435456 = e // 268435456 THEN 268435456::BIGINT WHEN s // 2147483648 = e // 2147483648 THEN 2147483648::BIGINT WHEN s // 17179869184 = e // 17179869184 THEN 17179869184::BIGINT ELSE 0::BIGINT END);
CREATE OR REPLACE TEMP MACRO _sirius_cell(p,w) AS (CASE WHEN w=0 THEN 0::BIGINT ELSE p // w END);
CREATE OR REPLACE TEMP VIEW _sirius_bed_index AS
SELECT *, _sirius_width(chromStart, chromEnd) AS _width,
        _sirius_cell(chromStart, _sirius_width(chromStart, chromEnd)) AS _cell
        FROM bed;

CREATE OR REPLACE TEMP VIEW _sirius_bed_start_points AS
SELECT chrom,chromStart AS pos FROM bed GROUP BY chrom,chromStart;

CREATE OR REPLACE TEMP VIEW _sirius_bed_end_points AS
SELECT chrom,chromEnd AS pos FROM bed GROUP BY chrom,chromEnd;

CREATE OR REPLACE TEMP VIEW _sirius_bed_start_probes AS
WITH probe_input AS MATERIALIZED (SELECT * FROM _sirius_bed_start_points)
SELECT chrom,pos AS pos,pos AS point,128::BIGINT AS _width,(pos) // 128 AS _cell FROM probe_input
UNION ALL
SELECT chrom,pos AS pos,pos AS point,1024::BIGINT AS _width,(pos) // 1024 AS _cell FROM probe_input
UNION ALL
SELECT chrom,pos AS pos,pos AS point,8192::BIGINT AS _width,(pos) // 8192 AS _cell FROM probe_input
UNION ALL
SELECT chrom,pos AS pos,pos AS point,65536::BIGINT AS _width,(pos) // 65536 AS _cell FROM probe_input
UNION ALL
SELECT chrom,pos AS pos,pos AS point,524288::BIGINT AS _width,(pos) // 524288 AS _cell FROM probe_input
UNION ALL
SELECT chrom,pos AS pos,pos AS point,4194304::BIGINT AS _width,(pos) // 4194304 AS _cell FROM probe_input
UNION ALL
SELECT chrom,pos AS pos,pos AS point,33554432::BIGINT AS _width,(pos) // 33554432 AS _cell FROM probe_input
UNION ALL
SELECT chrom,pos AS pos,pos AS point,268435456::BIGINT AS _width,(pos) // 268435456 AS _cell FROM probe_input
UNION ALL
SELECT chrom,pos AS pos,pos AS point,2147483648::BIGINT AS _width,(pos) // 2147483648 AS _cell FROM probe_input
UNION ALL
SELECT chrom,pos AS pos,pos AS point,17179869184::BIGINT AS _width,(pos) // 17179869184 AS _cell FROM probe_input
UNION ALL
SELECT chrom,pos AS pos,pos AS point,0::BIGINT AS _width,0::BIGINT AS _cell FROM probe_input;

CREATE OR REPLACE TEMP VIEW _sirius_bed_end_probes AS
WITH probe_input AS MATERIALIZED (SELECT * FROM _sirius_bed_end_points)
SELECT chrom,pos AS pos,pos AS point,128::BIGINT AS _width,(pos) // 128 AS _cell FROM probe_input
UNION ALL
SELECT chrom,pos AS pos,pos AS point,1024::BIGINT AS _width,(pos) // 1024 AS _cell FROM probe_input
UNION ALL
SELECT chrom,pos AS pos,pos AS point,8192::BIGINT AS _width,(pos) // 8192 AS _cell FROM probe_input
UNION ALL
SELECT chrom,pos AS pos,pos AS point,65536::BIGINT AS _width,(pos) // 65536 AS _cell FROM probe_input
UNION ALL
SELECT chrom,pos AS pos,pos AS point,524288::BIGINT AS _width,(pos) // 524288 AS _cell FROM probe_input
UNION ALL
SELECT chrom,pos AS pos,pos AS point,4194304::BIGINT AS _width,(pos) // 4194304 AS _cell FROM probe_input
UNION ALL
SELECT chrom,pos AS pos,pos AS point,33554432::BIGINT AS _width,(pos) // 33554432 AS _cell FROM probe_input
UNION ALL
SELECT chrom,pos AS pos,pos AS point,268435456::BIGINT AS _width,(pos) // 268435456 AS _cell FROM probe_input
UNION ALL
SELECT chrom,pos AS pos,pos AS point,2147483648::BIGINT AS _width,(pos) // 2147483648 AS _cell FROM probe_input
UNION ALL
SELECT chrom,pos AS pos,pos AS point,17179869184::BIGINT AS _width,(pos) // 17179869184 AS _cell FROM probe_input
UNION ALL
SELECT chrom,pos AS pos,pos AS point,0::BIGINT AS _width,0::BIGINT AS _cell FROM probe_input;

CREATE OR REPLACE TEMP VIEW _sirius_bed_starts AS
WITH candidates AS MATERIALIZED (
 SELECT p.chrom,p.pos,b.chromStart AS bs,b.chromEnd AS be
 FROM _sirius_bed_start_probes p JOIN _sirius_bed_index b
 ON p.chrom=b.chrom AND p._width=b._width AND p._cell=b._cell),
 covered AS MATERIALIZED (SELECT chrom,pos FROM candidates
 WHERE bs < pos AND be >= pos GROUP BY chrom,pos)
 SELECT p.chrom,p.pos FROM _sirius_bed_start_points p LEFT JOIN covered c ON p.chrom=c.chrom AND p.pos=c.pos
 WHERE c.pos IS NULL;

CREATE OR REPLACE TEMP VIEW _sirius_bed_ends AS
WITH candidates AS MATERIALIZED (
 SELECT p.chrom,p.pos,b.chromStart AS bs,b.chromEnd AS be
 FROM _sirius_bed_end_probes p JOIN _sirius_bed_index b
 ON p.chrom=b.chrom AND p._width=b._width AND p._cell=b._cell),
 covered AS MATERIALIZED (SELECT chrom,pos FROM candidates
 WHERE bs <= pos AND be > pos GROUP BY chrom,pos)
 SELECT p.chrom,p.pos FROM _sirius_bed_end_points p LEFT JOIN covered c ON p.chrom=c.chrom AND p.pos=c.pos
 WHERE c.pos IS NULL;

CREATE OR REPLACE TEMP VIEW _sirius_bed_merged_pairs AS
WITH point_input AS MATERIALIZED (SELECT * FROM _sirius_bed_ends),
 request_input AS MATERIALIZED (SELECT * FROM _sirius_bed_starts), buckets AS (
 SELECT chrom,level,parent,child,min(pos) AS pos FROM (SELECT chrom,pos AS pos,0 AS level,(pos) // 16 AS parent,((pos) // 1) % 16 AS child FROM point_input
UNION ALL
SELECT chrom,pos AS pos,1 AS level,(pos) // 256 AS parent,((pos) // 16) % 16 AS child FROM point_input
UNION ALL
SELECT chrom,pos AS pos,2 AS level,(pos) // 4096 AS parent,((pos) // 256) % 16 AS child FROM point_input
UNION ALL
SELECT chrom,pos AS pos,3 AS level,(pos) // 65536 AS parent,((pos) // 4096) % 16 AS child FROM point_input
UNION ALL
SELECT chrom,pos AS pos,4 AS level,(pos) // 1048576 AS parent,((pos) // 65536) % 16 AS child FROM point_input
UNION ALL
SELECT chrom,pos AS pos,5 AS level,(pos) // 16777216 AS parent,((pos) // 1048576) % 16 AS child FROM point_input
UNION ALL
SELECT chrom,pos AS pos,6 AS level,(pos) // 268435456 AS parent,((pos) // 16777216) % 16 AS child FROM point_input
UNION ALL
SELECT chrom,pos AS pos,7 AS level,(pos) // 4294967296 AS parent,((pos) // 268435456) % 16 AS child FROM point_input
UNION ALL
SELECT chrom,pos AS pos,8 AS level,(pos) // 68719476736 AS parent,((pos) // 4294967296) % 16 AS child FROM point_input
UNION ALL
SELECT chrom,pos AS pos,9 AS level,(pos) // 1099511627776 AS parent,((pos) // 68719476736) % 16 AS child FROM point_input
UNION ALL
SELECT chrom,pos AS pos,10 AS level,(pos) // 17592186044416 AS parent,((pos) // 1099511627776) % 16 AS child FROM point_input
UNION ALL
SELECT chrom,pos AS pos,11 AS level,(pos) // 281474976710656 AS parent,((pos) // 17592186044416) % 16 AS child FROM point_input
UNION ALL
SELECT chrom,pos AS pos,12 AS level,(pos) // 4503599627370496 AS parent,((pos) // 281474976710656) % 16 AS child FROM point_input
UNION ALL
SELECT chrom,pos AS pos,13 AS level,(pos) // 72057594037927936 AS parent,((pos) // 4503599627370496) % 16 AS child FROM point_input
UNION ALL
SELECT chrom,pos AS pos,14 AS level,(pos) // 1152921504606846976 AS parent,((pos) // 72057594037927936) % 16 AS child FROM point_input
UNION ALL
SELECT chrom,pos AS pos,15 AS level,0::BIGINT AS parent,((pos) // 1152921504606846976) % 16 AS child FROM point_input) r
 GROUP BY chrom,level,parent,child), probes AS (SELECT chrom,pos AS pos,0 AS level,(pos) // 16 AS parent,((pos) // 1) % 16 AS child FROM request_input
UNION ALL
SELECT chrom,pos AS pos,1 AS level,(pos) // 256 AS parent,((pos) // 16) % 16 AS child FROM request_input
UNION ALL
SELECT chrom,pos AS pos,2 AS level,(pos) // 4096 AS parent,((pos) // 256) % 16 AS child FROM request_input
UNION ALL
SELECT chrom,pos AS pos,3 AS level,(pos) // 65536 AS parent,((pos) // 4096) % 16 AS child FROM request_input
UNION ALL
SELECT chrom,pos AS pos,4 AS level,(pos) // 1048576 AS parent,((pos) // 65536) % 16 AS child FROM request_input
UNION ALL
SELECT chrom,pos AS pos,5 AS level,(pos) // 16777216 AS parent,((pos) // 1048576) % 16 AS child FROM request_input
UNION ALL
SELECT chrom,pos AS pos,6 AS level,(pos) // 268435456 AS parent,((pos) // 16777216) % 16 AS child FROM request_input
UNION ALL
SELECT chrom,pos AS pos,7 AS level,(pos) // 4294967296 AS parent,((pos) // 268435456) % 16 AS child FROM request_input
UNION ALL
SELECT chrom,pos AS pos,8 AS level,(pos) // 68719476736 AS parent,((pos) // 4294967296) % 16 AS child FROM request_input
UNION ALL
SELECT chrom,pos AS pos,9 AS level,(pos) // 1099511627776 AS parent,((pos) // 68719476736) % 16 AS child FROM request_input
UNION ALL
SELECT chrom,pos AS pos,10 AS level,(pos) // 17592186044416 AS parent,((pos) // 1099511627776) % 16 AS child FROM request_input
UNION ALL
SELECT chrom,pos AS pos,11 AS level,(pos) // 281474976710656 AS parent,((pos) // 17592186044416) % 16 AS child FROM request_input
UNION ALL
SELECT chrom,pos AS pos,12 AS level,(pos) // 4503599627370496 AS parent,((pos) // 281474976710656) % 16 AS child FROM request_input
UNION ALL
SELECT chrom,pos AS pos,13 AS level,(pos) // 72057594037927936 AS parent,((pos) // 4503599627370496) % 16 AS child FROM request_input
UNION ALL
SELECT chrom,pos AS pos,14 AS level,(pos) // 1152921504606846976 AS parent,((pos) // 72057594037927936) % 16 AS child FROM request_input
UNION ALL
SELECT chrom,pos AS pos,15 AS level,0::BIGINT AS parent,((pos) // 1152921504606846976) % 16 AS child FROM request_input),
 candidates AS MATERIALIZED (
 SELECT p.chrom,p.pos AS s,p.child AS p_child,b.child AS b_child,b.pos AS e
 FROM probes p JOIN buckets b ON p.chrom=b.chrom AND p.level=b.level AND p.parent=b.parent
 WHERE p.child<15 AND b.child>0)
 SELECT chrom,s,min(e) AS e FROM candidates WHERE p_child<b_child GROUP BY chrom,s;

CREATE OR REPLACE TEMP VIEW _sirius_bed_merged AS
SELECT chrom,s AS chromStart,e AS chromEnd FROM _sirius_bed_merged_pairs;

CREATE OR REPLACE TEMP VIEW _sirius_bed_gap_points AS
SELECT chrom,pos FROM (
 SELECT chrom,pos FROM _sirius_bed_starts UNION ALL SELECT chrom,pos FROM _sirius_bed_ends
 UNION ALL SELECT chrom,0::BIGINT FROM genome UNION ALL SELECT chrom,size FROM genome) t GROUP BY chrom,pos;

CREATE OR REPLACE TEMP VIEW _sirius_bed_gap_pairs AS
WITH point_input AS MATERIALIZED (SELECT * FROM _sirius_bed_gap_points),
 request_input AS MATERIALIZED (SELECT * FROM _sirius_bed_gap_points), buckets AS (
 SELECT chrom,level,parent,child,min(pos) AS pos FROM (SELECT chrom,pos AS pos,0 AS level,(pos) // 16 AS parent,((pos) // 1) % 16 AS child FROM point_input
UNION ALL
SELECT chrom,pos AS pos,1 AS level,(pos) // 256 AS parent,((pos) // 16) % 16 AS child FROM point_input
UNION ALL
SELECT chrom,pos AS pos,2 AS level,(pos) // 4096 AS parent,((pos) // 256) % 16 AS child FROM point_input
UNION ALL
SELECT chrom,pos AS pos,3 AS level,(pos) // 65536 AS parent,((pos) // 4096) % 16 AS child FROM point_input
UNION ALL
SELECT chrom,pos AS pos,4 AS level,(pos) // 1048576 AS parent,((pos) // 65536) % 16 AS child FROM point_input
UNION ALL
SELECT chrom,pos AS pos,5 AS level,(pos) // 16777216 AS parent,((pos) // 1048576) % 16 AS child FROM point_input
UNION ALL
SELECT chrom,pos AS pos,6 AS level,(pos) // 268435456 AS parent,((pos) // 16777216) % 16 AS child FROM point_input
UNION ALL
SELECT chrom,pos AS pos,7 AS level,(pos) // 4294967296 AS parent,((pos) // 268435456) % 16 AS child FROM point_input
UNION ALL
SELECT chrom,pos AS pos,8 AS level,(pos) // 68719476736 AS parent,((pos) // 4294967296) % 16 AS child FROM point_input
UNION ALL
SELECT chrom,pos AS pos,9 AS level,(pos) // 1099511627776 AS parent,((pos) // 68719476736) % 16 AS child FROM point_input
UNION ALL
SELECT chrom,pos AS pos,10 AS level,(pos) // 17592186044416 AS parent,((pos) // 1099511627776) % 16 AS child FROM point_input
UNION ALL
SELECT chrom,pos AS pos,11 AS level,(pos) // 281474976710656 AS parent,((pos) // 17592186044416) % 16 AS child FROM point_input
UNION ALL
SELECT chrom,pos AS pos,12 AS level,(pos) // 4503599627370496 AS parent,((pos) // 281474976710656) % 16 AS child FROM point_input
UNION ALL
SELECT chrom,pos AS pos,13 AS level,(pos) // 72057594037927936 AS parent,((pos) // 4503599627370496) % 16 AS child FROM point_input
UNION ALL
SELECT chrom,pos AS pos,14 AS level,(pos) // 1152921504606846976 AS parent,((pos) // 72057594037927936) % 16 AS child FROM point_input
UNION ALL
SELECT chrom,pos AS pos,15 AS level,0::BIGINT AS parent,((pos) // 1152921504606846976) % 16 AS child FROM point_input) r
 GROUP BY chrom,level,parent,child), probes AS (SELECT chrom,pos AS pos,0 AS level,(pos) // 16 AS parent,((pos) // 1) % 16 AS child FROM request_input
UNION ALL
SELECT chrom,pos AS pos,1 AS level,(pos) // 256 AS parent,((pos) // 16) % 16 AS child FROM request_input
UNION ALL
SELECT chrom,pos AS pos,2 AS level,(pos) // 4096 AS parent,((pos) // 256) % 16 AS child FROM request_input
UNION ALL
SELECT chrom,pos AS pos,3 AS level,(pos) // 65536 AS parent,((pos) // 4096) % 16 AS child FROM request_input
UNION ALL
SELECT chrom,pos AS pos,4 AS level,(pos) // 1048576 AS parent,((pos) // 65536) % 16 AS child FROM request_input
UNION ALL
SELECT chrom,pos AS pos,5 AS level,(pos) // 16777216 AS parent,((pos) // 1048576) % 16 AS child FROM request_input
UNION ALL
SELECT chrom,pos AS pos,6 AS level,(pos) // 268435456 AS parent,((pos) // 16777216) % 16 AS child FROM request_input
UNION ALL
SELECT chrom,pos AS pos,7 AS level,(pos) // 4294967296 AS parent,((pos) // 268435456) % 16 AS child FROM request_input
UNION ALL
SELECT chrom,pos AS pos,8 AS level,(pos) // 68719476736 AS parent,((pos) // 4294967296) % 16 AS child FROM request_input
UNION ALL
SELECT chrom,pos AS pos,9 AS level,(pos) // 1099511627776 AS parent,((pos) // 68719476736) % 16 AS child FROM request_input
UNION ALL
SELECT chrom,pos AS pos,10 AS level,(pos) // 17592186044416 AS parent,((pos) // 1099511627776) % 16 AS child FROM request_input
UNION ALL
SELECT chrom,pos AS pos,11 AS level,(pos) // 281474976710656 AS parent,((pos) // 17592186044416) % 16 AS child FROM request_input
UNION ALL
SELECT chrom,pos AS pos,12 AS level,(pos) // 4503599627370496 AS parent,((pos) // 281474976710656) % 16 AS child FROM request_input
UNION ALL
SELECT chrom,pos AS pos,13 AS level,(pos) // 72057594037927936 AS parent,((pos) // 4503599627370496) % 16 AS child FROM request_input
UNION ALL
SELECT chrom,pos AS pos,14 AS level,(pos) // 1152921504606846976 AS parent,((pos) // 72057594037927936) % 16 AS child FROM request_input
UNION ALL
SELECT chrom,pos AS pos,15 AS level,0::BIGINT AS parent,((pos) // 1152921504606846976) % 16 AS child FROM request_input),
 candidates AS MATERIALIZED (
 SELECT p.chrom,p.pos AS s,p.child AS p_child,b.child AS b_child,b.pos AS e
 FROM probes p JOIN buckets b ON p.chrom=b.chrom AND p.level=b.level AND p.parent=b.parent
 WHERE p.child<15 AND b.child>0)
 SELECT chrom,s,min(e) AS e FROM candidates WHERE p_child<b_child GROUP BY chrom,s;

CREATE OR REPLACE TEMP VIEW _sirius_bed_gap_origins AS
SELECT chrom,pos FROM (
 SELECT chrom,pos FROM _sirius_bed_ends UNION ALL SELECT chrom,0::BIGINT FROM genome) t GROUP BY chrom,pos;

CREATE OR REPLACE TEMP VIEW _sirius_bed_gap_probes AS
WITH probe_input AS MATERIALIZED (SELECT * FROM _sirius_bed_gap_origins)
SELECT chrom,pos AS pos,pos AS point,128::BIGINT AS _width,(pos) // 128 AS _cell FROM probe_input
UNION ALL
SELECT chrom,pos AS pos,pos AS point,1024::BIGINT AS _width,(pos) // 1024 AS _cell FROM probe_input
UNION ALL
SELECT chrom,pos AS pos,pos AS point,8192::BIGINT AS _width,(pos) // 8192 AS _cell FROM probe_input
UNION ALL
SELECT chrom,pos AS pos,pos AS point,65536::BIGINT AS _width,(pos) // 65536 AS _cell FROM probe_input
UNION ALL
SELECT chrom,pos AS pos,pos AS point,524288::BIGINT AS _width,(pos) // 524288 AS _cell FROM probe_input
UNION ALL
SELECT chrom,pos AS pos,pos AS point,4194304::BIGINT AS _width,(pos) // 4194304 AS _cell FROM probe_input
UNION ALL
SELECT chrom,pos AS pos,pos AS point,33554432::BIGINT AS _width,(pos) // 33554432 AS _cell FROM probe_input
UNION ALL
SELECT chrom,pos AS pos,pos AS point,268435456::BIGINT AS _width,(pos) // 268435456 AS _cell FROM probe_input
UNION ALL
SELECT chrom,pos AS pos,pos AS point,2147483648::BIGINT AS _width,(pos) // 2147483648 AS _cell FROM probe_input
UNION ALL
SELECT chrom,pos AS pos,pos AS point,17179869184::BIGINT AS _width,(pos) // 17179869184 AS _cell FROM probe_input
UNION ALL
SELECT chrom,pos AS pos,pos AS point,0::BIGINT AS _width,0::BIGINT AS _cell FROM probe_input;

CREATE OR REPLACE TEMP VIEW _sirius_bed_uncovered_origins AS
WITH candidates AS MATERIALIZED (
 SELECT p.chrom,p.pos,b.chromStart AS bs,b.chromEnd AS be
 FROM _sirius_bed_gap_probes p JOIN _sirius_bed_index b
 ON p.chrom=b.chrom AND p._width=b._width AND p._cell=b._cell),
 covered AS MATERIALIZED (SELECT chrom,pos FROM candidates
 WHERE bs <= pos AND be > pos GROUP BY chrom,pos)
 SELECT p.chrom,p.pos FROM _sirius_bed_gap_origins p LEFT JOIN covered c ON p.chrom=c.chrom AND p.pos=c.pos
 WHERE c.pos IS NULL;

CREATE OR REPLACE TEMP VIEW _sirius_bed_gaps AS
WITH _gpu_input_0 AS MATERIALIZED (SELECT * FROM _sirius_bed_gap_pairs),
_gpu_input_1 AS MATERIALIZED (SELECT * FROM _sirius_bed_uncovered_origins)
SELECT * FROM (SELECT g.chrom,g.s AS chromStart,g.e AS chromEnd
 FROM _gpu_input_0 g JOIN _gpu_input_1 u ON g.chrom=u.chrom AND g.s=u.pos WHERE g.e>g.s) AS _gpu_body;

CREATE OR REPLACE TEMP VIEW _sirius_bed1_index AS
SELECT *, _sirius_width(chromStart, chromEnd) AS _width,
        _sirius_cell(chromStart, _sirius_width(chromStart, chromEnd)) AS _cell
        FROM bed1;

CREATE OR REPLACE TEMP VIEW _sirius_bed1_start_points AS
SELECT chrom,chromStart AS pos FROM bed1 GROUP BY chrom,chromStart;

CREATE OR REPLACE TEMP VIEW _sirius_bed1_end_points AS
SELECT chrom,chromEnd AS pos FROM bed1 GROUP BY chrom,chromEnd;

CREATE OR REPLACE TEMP VIEW _sirius_bed1_start_probes AS
WITH probe_input AS MATERIALIZED (SELECT * FROM _sirius_bed1_start_points)
SELECT chrom,pos AS pos,pos AS point,128::BIGINT AS _width,(pos) // 128 AS _cell FROM probe_input
UNION ALL
SELECT chrom,pos AS pos,pos AS point,1024::BIGINT AS _width,(pos) // 1024 AS _cell FROM probe_input
UNION ALL
SELECT chrom,pos AS pos,pos AS point,8192::BIGINT AS _width,(pos) // 8192 AS _cell FROM probe_input
UNION ALL
SELECT chrom,pos AS pos,pos AS point,65536::BIGINT AS _width,(pos) // 65536 AS _cell FROM probe_input
UNION ALL
SELECT chrom,pos AS pos,pos AS point,524288::BIGINT AS _width,(pos) // 524288 AS _cell FROM probe_input
UNION ALL
SELECT chrom,pos AS pos,pos AS point,4194304::BIGINT AS _width,(pos) // 4194304 AS _cell FROM probe_input
UNION ALL
SELECT chrom,pos AS pos,pos AS point,33554432::BIGINT AS _width,(pos) // 33554432 AS _cell FROM probe_input
UNION ALL
SELECT chrom,pos AS pos,pos AS point,268435456::BIGINT AS _width,(pos) // 268435456 AS _cell FROM probe_input
UNION ALL
SELECT chrom,pos AS pos,pos AS point,2147483648::BIGINT AS _width,(pos) // 2147483648 AS _cell FROM probe_input
UNION ALL
SELECT chrom,pos AS pos,pos AS point,17179869184::BIGINT AS _width,(pos) // 17179869184 AS _cell FROM probe_input
UNION ALL
SELECT chrom,pos AS pos,pos AS point,0::BIGINT AS _width,0::BIGINT AS _cell FROM probe_input;

CREATE OR REPLACE TEMP VIEW _sirius_bed1_end_probes AS
WITH probe_input AS MATERIALIZED (SELECT * FROM _sirius_bed1_end_points)
SELECT chrom,pos AS pos,pos AS point,128::BIGINT AS _width,(pos) // 128 AS _cell FROM probe_input
UNION ALL
SELECT chrom,pos AS pos,pos AS point,1024::BIGINT AS _width,(pos) // 1024 AS _cell FROM probe_input
UNION ALL
SELECT chrom,pos AS pos,pos AS point,8192::BIGINT AS _width,(pos) // 8192 AS _cell FROM probe_input
UNION ALL
SELECT chrom,pos AS pos,pos AS point,65536::BIGINT AS _width,(pos) // 65536 AS _cell FROM probe_input
UNION ALL
SELECT chrom,pos AS pos,pos AS point,524288::BIGINT AS _width,(pos) // 524288 AS _cell FROM probe_input
UNION ALL
SELECT chrom,pos AS pos,pos AS point,4194304::BIGINT AS _width,(pos) // 4194304 AS _cell FROM probe_input
UNION ALL
SELECT chrom,pos AS pos,pos AS point,33554432::BIGINT AS _width,(pos) // 33554432 AS _cell FROM probe_input
UNION ALL
SELECT chrom,pos AS pos,pos AS point,268435456::BIGINT AS _width,(pos) // 268435456 AS _cell FROM probe_input
UNION ALL
SELECT chrom,pos AS pos,pos AS point,2147483648::BIGINT AS _width,(pos) // 2147483648 AS _cell FROM probe_input
UNION ALL
SELECT chrom,pos AS pos,pos AS point,17179869184::BIGINT AS _width,(pos) // 17179869184 AS _cell FROM probe_input
UNION ALL
SELECT chrom,pos AS pos,pos AS point,0::BIGINT AS _width,0::BIGINT AS _cell FROM probe_input;

CREATE OR REPLACE TEMP VIEW _sirius_bed1_starts AS
WITH candidates AS MATERIALIZED (
 SELECT p.chrom,p.pos,b.chromStart AS bs,b.chromEnd AS be
 FROM _sirius_bed1_start_probes p JOIN _sirius_bed1_index b
 ON p.chrom=b.chrom AND p._width=b._width AND p._cell=b._cell),
 covered AS MATERIALIZED (SELECT chrom,pos FROM candidates
 WHERE bs < pos AND be >= pos GROUP BY chrom,pos)
 SELECT p.chrom,p.pos FROM _sirius_bed1_start_points p LEFT JOIN covered c ON p.chrom=c.chrom AND p.pos=c.pos
 WHERE c.pos IS NULL;

CREATE OR REPLACE TEMP VIEW _sirius_bed1_ends AS
WITH candidates AS MATERIALIZED (
 SELECT p.chrom,p.pos,b.chromStart AS bs,b.chromEnd AS be
 FROM _sirius_bed1_end_probes p JOIN _sirius_bed1_index b
 ON p.chrom=b.chrom AND p._width=b._width AND p._cell=b._cell),
 covered AS MATERIALIZED (SELECT chrom,pos FROM candidates
 WHERE bs <= pos AND be > pos GROUP BY chrom,pos)
 SELECT p.chrom,p.pos FROM _sirius_bed1_end_points p LEFT JOIN covered c ON p.chrom=c.chrom AND p.pos=c.pos
 WHERE c.pos IS NULL;

CREATE OR REPLACE TEMP VIEW _sirius_bed1_merged_pairs AS
WITH point_input AS MATERIALIZED (SELECT * FROM _sirius_bed1_ends),
 request_input AS MATERIALIZED (SELECT * FROM _sirius_bed1_starts), buckets AS (
 SELECT chrom,level,parent,child,min(pos) AS pos FROM (SELECT chrom,pos AS pos,0 AS level,(pos) // 16 AS parent,((pos) // 1) % 16 AS child FROM point_input
UNION ALL
SELECT chrom,pos AS pos,1 AS level,(pos) // 256 AS parent,((pos) // 16) % 16 AS child FROM point_input
UNION ALL
SELECT chrom,pos AS pos,2 AS level,(pos) // 4096 AS parent,((pos) // 256) % 16 AS child FROM point_input
UNION ALL
SELECT chrom,pos AS pos,3 AS level,(pos) // 65536 AS parent,((pos) // 4096) % 16 AS child FROM point_input
UNION ALL
SELECT chrom,pos AS pos,4 AS level,(pos) // 1048576 AS parent,((pos) // 65536) % 16 AS child FROM point_input
UNION ALL
SELECT chrom,pos AS pos,5 AS level,(pos) // 16777216 AS parent,((pos) // 1048576) % 16 AS child FROM point_input
UNION ALL
SELECT chrom,pos AS pos,6 AS level,(pos) // 268435456 AS parent,((pos) // 16777216) % 16 AS child FROM point_input
UNION ALL
SELECT chrom,pos AS pos,7 AS level,(pos) // 4294967296 AS parent,((pos) // 268435456) % 16 AS child FROM point_input
UNION ALL
SELECT chrom,pos AS pos,8 AS level,(pos) // 68719476736 AS parent,((pos) // 4294967296) % 16 AS child FROM point_input
UNION ALL
SELECT chrom,pos AS pos,9 AS level,(pos) // 1099511627776 AS parent,((pos) // 68719476736) % 16 AS child FROM point_input
UNION ALL
SELECT chrom,pos AS pos,10 AS level,(pos) // 17592186044416 AS parent,((pos) // 1099511627776) % 16 AS child FROM point_input
UNION ALL
SELECT chrom,pos AS pos,11 AS level,(pos) // 281474976710656 AS parent,((pos) // 17592186044416) % 16 AS child FROM point_input
UNION ALL
SELECT chrom,pos AS pos,12 AS level,(pos) // 4503599627370496 AS parent,((pos) // 281474976710656) % 16 AS child FROM point_input
UNION ALL
SELECT chrom,pos AS pos,13 AS level,(pos) // 72057594037927936 AS parent,((pos) // 4503599627370496) % 16 AS child FROM point_input
UNION ALL
SELECT chrom,pos AS pos,14 AS level,(pos) // 1152921504606846976 AS parent,((pos) // 72057594037927936) % 16 AS child FROM point_input
UNION ALL
SELECT chrom,pos AS pos,15 AS level,0::BIGINT AS parent,((pos) // 1152921504606846976) % 16 AS child FROM point_input) r
 GROUP BY chrom,level,parent,child), probes AS (SELECT chrom,pos AS pos,0 AS level,(pos) // 16 AS parent,((pos) // 1) % 16 AS child FROM request_input
UNION ALL
SELECT chrom,pos AS pos,1 AS level,(pos) // 256 AS parent,((pos) // 16) % 16 AS child FROM request_input
UNION ALL
SELECT chrom,pos AS pos,2 AS level,(pos) // 4096 AS parent,((pos) // 256) % 16 AS child FROM request_input
UNION ALL
SELECT chrom,pos AS pos,3 AS level,(pos) // 65536 AS parent,((pos) // 4096) % 16 AS child FROM request_input
UNION ALL
SELECT chrom,pos AS pos,4 AS level,(pos) // 1048576 AS parent,((pos) // 65536) % 16 AS child FROM request_input
UNION ALL
SELECT chrom,pos AS pos,5 AS level,(pos) // 16777216 AS parent,((pos) // 1048576) % 16 AS child FROM request_input
UNION ALL
SELECT chrom,pos AS pos,6 AS level,(pos) // 268435456 AS parent,((pos) // 16777216) % 16 AS child FROM request_input
UNION ALL
SELECT chrom,pos AS pos,7 AS level,(pos) // 4294967296 AS parent,((pos) // 268435456) % 16 AS child FROM request_input
UNION ALL
SELECT chrom,pos AS pos,8 AS level,(pos) // 68719476736 AS parent,((pos) // 4294967296) % 16 AS child FROM request_input
UNION ALL
SELECT chrom,pos AS pos,9 AS level,(pos) // 1099511627776 AS parent,((pos) // 68719476736) % 16 AS child FROM request_input
UNION ALL
SELECT chrom,pos AS pos,10 AS level,(pos) // 17592186044416 AS parent,((pos) // 1099511627776) % 16 AS child FROM request_input
UNION ALL
SELECT chrom,pos AS pos,11 AS level,(pos) // 281474976710656 AS parent,((pos) // 17592186044416) % 16 AS child FROM request_input
UNION ALL
SELECT chrom,pos AS pos,12 AS level,(pos) // 4503599627370496 AS parent,((pos) // 281474976710656) % 16 AS child FROM request_input
UNION ALL
SELECT chrom,pos AS pos,13 AS level,(pos) // 72057594037927936 AS parent,((pos) // 4503599627370496) % 16 AS child FROM request_input
UNION ALL
SELECT chrom,pos AS pos,14 AS level,(pos) // 1152921504606846976 AS parent,((pos) // 72057594037927936) % 16 AS child FROM request_input
UNION ALL
SELECT chrom,pos AS pos,15 AS level,0::BIGINT AS parent,((pos) // 1152921504606846976) % 16 AS child FROM request_input),
 candidates AS MATERIALIZED (
 SELECT p.chrom,p.pos AS s,p.child AS p_child,b.child AS b_child,b.pos AS e
 FROM probes p JOIN buckets b ON p.chrom=b.chrom AND p.level=b.level AND p.parent=b.parent
 WHERE p.child<15 AND b.child>0)
 SELECT chrom,s,min(e) AS e FROM candidates WHERE p_child<b_child GROUP BY chrom,s;

CREATE OR REPLACE TEMP VIEW _sirius_bed1_merged AS
SELECT chrom,s AS chromStart,e AS chromEnd FROM _sirius_bed1_merged_pairs;

CREATE OR REPLACE TEMP VIEW _sirius_bed1_gap_points AS
SELECT chrom,pos FROM (
 SELECT chrom,pos FROM _sirius_bed1_starts UNION ALL SELECT chrom,pos FROM _sirius_bed1_ends
 UNION ALL SELECT chrom,0::BIGINT FROM genome UNION ALL SELECT chrom,size FROM genome) t GROUP BY chrom,pos;

CREATE OR REPLACE TEMP VIEW _sirius_bed1_gap_pairs AS
WITH point_input AS MATERIALIZED (SELECT * FROM _sirius_bed1_gap_points),
 request_input AS MATERIALIZED (SELECT * FROM _sirius_bed1_gap_points), buckets AS (
 SELECT chrom,level,parent,child,min(pos) AS pos FROM (SELECT chrom,pos AS pos,0 AS level,(pos) // 16 AS parent,((pos) // 1) % 16 AS child FROM point_input
UNION ALL
SELECT chrom,pos AS pos,1 AS level,(pos) // 256 AS parent,((pos) // 16) % 16 AS child FROM point_input
UNION ALL
SELECT chrom,pos AS pos,2 AS level,(pos) // 4096 AS parent,((pos) // 256) % 16 AS child FROM point_input
UNION ALL
SELECT chrom,pos AS pos,3 AS level,(pos) // 65536 AS parent,((pos) // 4096) % 16 AS child FROM point_input
UNION ALL
SELECT chrom,pos AS pos,4 AS level,(pos) // 1048576 AS parent,((pos) // 65536) % 16 AS child FROM point_input
UNION ALL
SELECT chrom,pos AS pos,5 AS level,(pos) // 16777216 AS parent,((pos) // 1048576) % 16 AS child FROM point_input
UNION ALL
SELECT chrom,pos AS pos,6 AS level,(pos) // 268435456 AS parent,((pos) // 16777216) % 16 AS child FROM point_input
UNION ALL
SELECT chrom,pos AS pos,7 AS level,(pos) // 4294967296 AS parent,((pos) // 268435456) % 16 AS child FROM point_input
UNION ALL
SELECT chrom,pos AS pos,8 AS level,(pos) // 68719476736 AS parent,((pos) // 4294967296) % 16 AS child FROM point_input
UNION ALL
SELECT chrom,pos AS pos,9 AS level,(pos) // 1099511627776 AS parent,((pos) // 68719476736) % 16 AS child FROM point_input
UNION ALL
SELECT chrom,pos AS pos,10 AS level,(pos) // 17592186044416 AS parent,((pos) // 1099511627776) % 16 AS child FROM point_input
UNION ALL
SELECT chrom,pos AS pos,11 AS level,(pos) // 281474976710656 AS parent,((pos) // 17592186044416) % 16 AS child FROM point_input
UNION ALL
SELECT chrom,pos AS pos,12 AS level,(pos) // 4503599627370496 AS parent,((pos) // 281474976710656) % 16 AS child FROM point_input
UNION ALL
SELECT chrom,pos AS pos,13 AS level,(pos) // 72057594037927936 AS parent,((pos) // 4503599627370496) % 16 AS child FROM point_input
UNION ALL
SELECT chrom,pos AS pos,14 AS level,(pos) // 1152921504606846976 AS parent,((pos) // 72057594037927936) % 16 AS child FROM point_input
UNION ALL
SELECT chrom,pos AS pos,15 AS level,0::BIGINT AS parent,((pos) // 1152921504606846976) % 16 AS child FROM point_input) r
 GROUP BY chrom,level,parent,child), probes AS (SELECT chrom,pos AS pos,0 AS level,(pos) // 16 AS parent,((pos) // 1) % 16 AS child FROM request_input
UNION ALL
SELECT chrom,pos AS pos,1 AS level,(pos) // 256 AS parent,((pos) // 16) % 16 AS child FROM request_input
UNION ALL
SELECT chrom,pos AS pos,2 AS level,(pos) // 4096 AS parent,((pos) // 256) % 16 AS child FROM request_input
UNION ALL
SELECT chrom,pos AS pos,3 AS level,(pos) // 65536 AS parent,((pos) // 4096) % 16 AS child FROM request_input
UNION ALL
SELECT chrom,pos AS pos,4 AS level,(pos) // 1048576 AS parent,((pos) // 65536) % 16 AS child FROM request_input
UNION ALL
SELECT chrom,pos AS pos,5 AS level,(pos) // 16777216 AS parent,((pos) // 1048576) % 16 AS child FROM request_input
UNION ALL
SELECT chrom,pos AS pos,6 AS level,(pos) // 268435456 AS parent,((pos) // 16777216) % 16 AS child FROM request_input
UNION ALL
SELECT chrom,pos AS pos,7 AS level,(pos) // 4294967296 AS parent,((pos) // 268435456) % 16 AS child FROM request_input
UNION ALL
SELECT chrom,pos AS pos,8 AS level,(pos) // 68719476736 AS parent,((pos) // 4294967296) % 16 AS child FROM request_input
UNION ALL
SELECT chrom,pos AS pos,9 AS level,(pos) // 1099511627776 AS parent,((pos) // 68719476736) % 16 AS child FROM request_input
UNION ALL
SELECT chrom,pos AS pos,10 AS level,(pos) // 17592186044416 AS parent,((pos) // 1099511627776) % 16 AS child FROM request_input
UNION ALL
SELECT chrom,pos AS pos,11 AS level,(pos) // 281474976710656 AS parent,((pos) // 17592186044416) % 16 AS child FROM request_input
UNION ALL
SELECT chrom,pos AS pos,12 AS level,(pos) // 4503599627370496 AS parent,((pos) // 281474976710656) % 16 AS child FROM request_input
UNION ALL
SELECT chrom,pos AS pos,13 AS level,(pos) // 72057594037927936 AS parent,((pos) // 4503599627370496) % 16 AS child FROM request_input
UNION ALL
SELECT chrom,pos AS pos,14 AS level,(pos) // 1152921504606846976 AS parent,((pos) // 72057594037927936) % 16 AS child FROM request_input
UNION ALL
SELECT chrom,pos AS pos,15 AS level,0::BIGINT AS parent,((pos) // 1152921504606846976) % 16 AS child FROM request_input),
 candidates AS MATERIALIZED (
 SELECT p.chrom,p.pos AS s,p.child AS p_child,b.child AS b_child,b.pos AS e
 FROM probes p JOIN buckets b ON p.chrom=b.chrom AND p.level=b.level AND p.parent=b.parent
 WHERE p.child<15 AND b.child>0)
 SELECT chrom,s,min(e) AS e FROM candidates WHERE p_child<b_child GROUP BY chrom,s;

CREATE OR REPLACE TEMP VIEW _sirius_bed1_gap_origins AS
SELECT chrom,pos FROM (
 SELECT chrom,pos FROM _sirius_bed1_ends UNION ALL SELECT chrom,0::BIGINT FROM genome) t GROUP BY chrom,pos;

CREATE OR REPLACE TEMP VIEW _sirius_bed1_gap_probes AS
WITH probe_input AS MATERIALIZED (SELECT * FROM _sirius_bed1_gap_origins)
SELECT chrom,pos AS pos,pos AS point,128::BIGINT AS _width,(pos) // 128 AS _cell FROM probe_input
UNION ALL
SELECT chrom,pos AS pos,pos AS point,1024::BIGINT AS _width,(pos) // 1024 AS _cell FROM probe_input
UNION ALL
SELECT chrom,pos AS pos,pos AS point,8192::BIGINT AS _width,(pos) // 8192 AS _cell FROM probe_input
UNION ALL
SELECT chrom,pos AS pos,pos AS point,65536::BIGINT AS _width,(pos) // 65536 AS _cell FROM probe_input
UNION ALL
SELECT chrom,pos AS pos,pos AS point,524288::BIGINT AS _width,(pos) // 524288 AS _cell FROM probe_input
UNION ALL
SELECT chrom,pos AS pos,pos AS point,4194304::BIGINT AS _width,(pos) // 4194304 AS _cell FROM probe_input
UNION ALL
SELECT chrom,pos AS pos,pos AS point,33554432::BIGINT AS _width,(pos) // 33554432 AS _cell FROM probe_input
UNION ALL
SELECT chrom,pos AS pos,pos AS point,268435456::BIGINT AS _width,(pos) // 268435456 AS _cell FROM probe_input
UNION ALL
SELECT chrom,pos AS pos,pos AS point,2147483648::BIGINT AS _width,(pos) // 2147483648 AS _cell FROM probe_input
UNION ALL
SELECT chrom,pos AS pos,pos AS point,17179869184::BIGINT AS _width,(pos) // 17179869184 AS _cell FROM probe_input
UNION ALL
SELECT chrom,pos AS pos,pos AS point,0::BIGINT AS _width,0::BIGINT AS _cell FROM probe_input;

CREATE OR REPLACE TEMP VIEW _sirius_bed1_uncovered_origins AS
WITH candidates AS MATERIALIZED (
 SELECT p.chrom,p.pos,b.chromStart AS bs,b.chromEnd AS be
 FROM _sirius_bed1_gap_probes p JOIN _sirius_bed1_index b
 ON p.chrom=b.chrom AND p._width=b._width AND p._cell=b._cell),
 covered AS MATERIALIZED (SELECT chrom,pos FROM candidates
 WHERE bs <= pos AND be > pos GROUP BY chrom,pos)
 SELECT p.chrom,p.pos FROM _sirius_bed1_gap_origins p LEFT JOIN covered c ON p.chrom=c.chrom AND p.pos=c.pos
 WHERE c.pos IS NULL;

CREATE OR REPLACE TEMP VIEW _sirius_bed1_gaps AS
WITH _gpu_input_0 AS MATERIALIZED (SELECT * FROM _sirius_bed1_gap_pairs),
_gpu_input_1 AS MATERIALIZED (SELECT * FROM _sirius_bed1_uncovered_origins)
SELECT * FROM (SELECT g.chrom,g.s AS chromStart,g.e AS chromEnd
 FROM _gpu_input_0 g JOIN _gpu_input_1 u ON g.chrom=u.chrom AND g.s=u.pos WHERE g.e>g.s) AS _gpu_body;

CREATE OR REPLACE TEMP VIEW _sirius_bed2_index AS
SELECT *, _sirius_width(chromStart, chromEnd) AS _width,
        _sirius_cell(chromStart, _sirius_width(chromStart, chromEnd)) AS _cell
        FROM bed2;

CREATE OR REPLACE TEMP VIEW _sirius_bed2_start_points AS
SELECT chrom,chromStart AS pos FROM bed2 GROUP BY chrom,chromStart;

CREATE OR REPLACE TEMP VIEW _sirius_bed2_end_points AS
SELECT chrom,chromEnd AS pos FROM bed2 GROUP BY chrom,chromEnd;

CREATE OR REPLACE TEMP VIEW _sirius_bed2_start_probes AS
WITH probe_input AS MATERIALIZED (SELECT * FROM _sirius_bed2_start_points)
SELECT chrom,pos AS pos,pos AS point,128::BIGINT AS _width,(pos) // 128 AS _cell FROM probe_input
UNION ALL
SELECT chrom,pos AS pos,pos AS point,1024::BIGINT AS _width,(pos) // 1024 AS _cell FROM probe_input
UNION ALL
SELECT chrom,pos AS pos,pos AS point,8192::BIGINT AS _width,(pos) // 8192 AS _cell FROM probe_input
UNION ALL
SELECT chrom,pos AS pos,pos AS point,65536::BIGINT AS _width,(pos) // 65536 AS _cell FROM probe_input
UNION ALL
SELECT chrom,pos AS pos,pos AS point,524288::BIGINT AS _width,(pos) // 524288 AS _cell FROM probe_input
UNION ALL
SELECT chrom,pos AS pos,pos AS point,4194304::BIGINT AS _width,(pos) // 4194304 AS _cell FROM probe_input
UNION ALL
SELECT chrom,pos AS pos,pos AS point,33554432::BIGINT AS _width,(pos) // 33554432 AS _cell FROM probe_input
UNION ALL
SELECT chrom,pos AS pos,pos AS point,268435456::BIGINT AS _width,(pos) // 268435456 AS _cell FROM probe_input
UNION ALL
SELECT chrom,pos AS pos,pos AS point,2147483648::BIGINT AS _width,(pos) // 2147483648 AS _cell FROM probe_input
UNION ALL
SELECT chrom,pos AS pos,pos AS point,17179869184::BIGINT AS _width,(pos) // 17179869184 AS _cell FROM probe_input
UNION ALL
SELECT chrom,pos AS pos,pos AS point,0::BIGINT AS _width,0::BIGINT AS _cell FROM probe_input;

CREATE OR REPLACE TEMP VIEW _sirius_bed2_end_probes AS
WITH probe_input AS MATERIALIZED (SELECT * FROM _sirius_bed2_end_points)
SELECT chrom,pos AS pos,pos AS point,128::BIGINT AS _width,(pos) // 128 AS _cell FROM probe_input
UNION ALL
SELECT chrom,pos AS pos,pos AS point,1024::BIGINT AS _width,(pos) // 1024 AS _cell FROM probe_input
UNION ALL
SELECT chrom,pos AS pos,pos AS point,8192::BIGINT AS _width,(pos) // 8192 AS _cell FROM probe_input
UNION ALL
SELECT chrom,pos AS pos,pos AS point,65536::BIGINT AS _width,(pos) // 65536 AS _cell FROM probe_input
UNION ALL
SELECT chrom,pos AS pos,pos AS point,524288::BIGINT AS _width,(pos) // 524288 AS _cell FROM probe_input
UNION ALL
SELECT chrom,pos AS pos,pos AS point,4194304::BIGINT AS _width,(pos) // 4194304 AS _cell FROM probe_input
UNION ALL
SELECT chrom,pos AS pos,pos AS point,33554432::BIGINT AS _width,(pos) // 33554432 AS _cell FROM probe_input
UNION ALL
SELECT chrom,pos AS pos,pos AS point,268435456::BIGINT AS _width,(pos) // 268435456 AS _cell FROM probe_input
UNION ALL
SELECT chrom,pos AS pos,pos AS point,2147483648::BIGINT AS _width,(pos) // 2147483648 AS _cell FROM probe_input
UNION ALL
SELECT chrom,pos AS pos,pos AS point,17179869184::BIGINT AS _width,(pos) // 17179869184 AS _cell FROM probe_input
UNION ALL
SELECT chrom,pos AS pos,pos AS point,0::BIGINT AS _width,0::BIGINT AS _cell FROM probe_input;

CREATE OR REPLACE TEMP VIEW _sirius_bed2_starts AS
WITH candidates AS MATERIALIZED (
 SELECT p.chrom,p.pos,b.chromStart AS bs,b.chromEnd AS be
 FROM _sirius_bed2_start_probes p JOIN _sirius_bed2_index b
 ON p.chrom=b.chrom AND p._width=b._width AND p._cell=b._cell),
 covered AS MATERIALIZED (SELECT chrom,pos FROM candidates
 WHERE bs < pos AND be >= pos GROUP BY chrom,pos)
 SELECT p.chrom,p.pos FROM _sirius_bed2_start_points p LEFT JOIN covered c ON p.chrom=c.chrom AND p.pos=c.pos
 WHERE c.pos IS NULL;

CREATE OR REPLACE TEMP VIEW _sirius_bed2_ends AS
WITH candidates AS MATERIALIZED (
 SELECT p.chrom,p.pos,b.chromStart AS bs,b.chromEnd AS be
 FROM _sirius_bed2_end_probes p JOIN _sirius_bed2_index b
 ON p.chrom=b.chrom AND p._width=b._width AND p._cell=b._cell),
 covered AS MATERIALIZED (SELECT chrom,pos FROM candidates
 WHERE bs <= pos AND be > pos GROUP BY chrom,pos)
 SELECT p.chrom,p.pos FROM _sirius_bed2_end_points p LEFT JOIN covered c ON p.chrom=c.chrom AND p.pos=c.pos
 WHERE c.pos IS NULL;

CREATE OR REPLACE TEMP VIEW _sirius_bed2_merged_pairs AS
WITH point_input AS MATERIALIZED (SELECT * FROM _sirius_bed2_ends),
 request_input AS MATERIALIZED (SELECT * FROM _sirius_bed2_starts), buckets AS (
 SELECT chrom,level,parent,child,min(pos) AS pos FROM (SELECT chrom,pos AS pos,0 AS level,(pos) // 16 AS parent,((pos) // 1) % 16 AS child FROM point_input
UNION ALL
SELECT chrom,pos AS pos,1 AS level,(pos) // 256 AS parent,((pos) // 16) % 16 AS child FROM point_input
UNION ALL
SELECT chrom,pos AS pos,2 AS level,(pos) // 4096 AS parent,((pos) // 256) % 16 AS child FROM point_input
UNION ALL
SELECT chrom,pos AS pos,3 AS level,(pos) // 65536 AS parent,((pos) // 4096) % 16 AS child FROM point_input
UNION ALL
SELECT chrom,pos AS pos,4 AS level,(pos) // 1048576 AS parent,((pos) // 65536) % 16 AS child FROM point_input
UNION ALL
SELECT chrom,pos AS pos,5 AS level,(pos) // 16777216 AS parent,((pos) // 1048576) % 16 AS child FROM point_input
UNION ALL
SELECT chrom,pos AS pos,6 AS level,(pos) // 268435456 AS parent,((pos) // 16777216) % 16 AS child FROM point_input
UNION ALL
SELECT chrom,pos AS pos,7 AS level,(pos) // 4294967296 AS parent,((pos) // 268435456) % 16 AS child FROM point_input
UNION ALL
SELECT chrom,pos AS pos,8 AS level,(pos) // 68719476736 AS parent,((pos) // 4294967296) % 16 AS child FROM point_input
UNION ALL
SELECT chrom,pos AS pos,9 AS level,(pos) // 1099511627776 AS parent,((pos) // 68719476736) % 16 AS child FROM point_input
UNION ALL
SELECT chrom,pos AS pos,10 AS level,(pos) // 17592186044416 AS parent,((pos) // 1099511627776) % 16 AS child FROM point_input
UNION ALL
SELECT chrom,pos AS pos,11 AS level,(pos) // 281474976710656 AS parent,((pos) // 17592186044416) % 16 AS child FROM point_input
UNION ALL
SELECT chrom,pos AS pos,12 AS level,(pos) // 4503599627370496 AS parent,((pos) // 281474976710656) % 16 AS child FROM point_input
UNION ALL
SELECT chrom,pos AS pos,13 AS level,(pos) // 72057594037927936 AS parent,((pos) // 4503599627370496) % 16 AS child FROM point_input
UNION ALL
SELECT chrom,pos AS pos,14 AS level,(pos) // 1152921504606846976 AS parent,((pos) // 72057594037927936) % 16 AS child FROM point_input
UNION ALL
SELECT chrom,pos AS pos,15 AS level,0::BIGINT AS parent,((pos) // 1152921504606846976) % 16 AS child FROM point_input) r
 GROUP BY chrom,level,parent,child), probes AS (SELECT chrom,pos AS pos,0 AS level,(pos) // 16 AS parent,((pos) // 1) % 16 AS child FROM request_input
UNION ALL
SELECT chrom,pos AS pos,1 AS level,(pos) // 256 AS parent,((pos) // 16) % 16 AS child FROM request_input
UNION ALL
SELECT chrom,pos AS pos,2 AS level,(pos) // 4096 AS parent,((pos) // 256) % 16 AS child FROM request_input
UNION ALL
SELECT chrom,pos AS pos,3 AS level,(pos) // 65536 AS parent,((pos) // 4096) % 16 AS child FROM request_input
UNION ALL
SELECT chrom,pos AS pos,4 AS level,(pos) // 1048576 AS parent,((pos) // 65536) % 16 AS child FROM request_input
UNION ALL
SELECT chrom,pos AS pos,5 AS level,(pos) // 16777216 AS parent,((pos) // 1048576) % 16 AS child FROM request_input
UNION ALL
SELECT chrom,pos AS pos,6 AS level,(pos) // 268435456 AS parent,((pos) // 16777216) % 16 AS child FROM request_input
UNION ALL
SELECT chrom,pos AS pos,7 AS level,(pos) // 4294967296 AS parent,((pos) // 268435456) % 16 AS child FROM request_input
UNION ALL
SELECT chrom,pos AS pos,8 AS level,(pos) // 68719476736 AS parent,((pos) // 4294967296) % 16 AS child FROM request_input
UNION ALL
SELECT chrom,pos AS pos,9 AS level,(pos) // 1099511627776 AS parent,((pos) // 68719476736) % 16 AS child FROM request_input
UNION ALL
SELECT chrom,pos AS pos,10 AS level,(pos) // 17592186044416 AS parent,((pos) // 1099511627776) % 16 AS child FROM request_input
UNION ALL
SELECT chrom,pos AS pos,11 AS level,(pos) // 281474976710656 AS parent,((pos) // 17592186044416) % 16 AS child FROM request_input
UNION ALL
SELECT chrom,pos AS pos,12 AS level,(pos) // 4503599627370496 AS parent,((pos) // 281474976710656) % 16 AS child FROM request_input
UNION ALL
SELECT chrom,pos AS pos,13 AS level,(pos) // 72057594037927936 AS parent,((pos) // 4503599627370496) % 16 AS child FROM request_input
UNION ALL
SELECT chrom,pos AS pos,14 AS level,(pos) // 1152921504606846976 AS parent,((pos) // 72057594037927936) % 16 AS child FROM request_input
UNION ALL
SELECT chrom,pos AS pos,15 AS level,0::BIGINT AS parent,((pos) // 1152921504606846976) % 16 AS child FROM request_input),
 candidates AS MATERIALIZED (
 SELECT p.chrom,p.pos AS s,p.child AS p_child,b.child AS b_child,b.pos AS e
 FROM probes p JOIN buckets b ON p.chrom=b.chrom AND p.level=b.level AND p.parent=b.parent
 WHERE p.child<15 AND b.child>0)
 SELECT chrom,s,min(e) AS e FROM candidates WHERE p_child<b_child GROUP BY chrom,s;

CREATE OR REPLACE TEMP VIEW _sirius_bed2_merged AS
SELECT chrom,s AS chromStart,e AS chromEnd FROM _sirius_bed2_merged_pairs;

CREATE OR REPLACE TEMP VIEW _sirius_bed2_gap_points AS
SELECT chrom,pos FROM (
 SELECT chrom,pos FROM _sirius_bed2_starts UNION ALL SELECT chrom,pos FROM _sirius_bed2_ends
 UNION ALL SELECT chrom,0::BIGINT FROM genome UNION ALL SELECT chrom,size FROM genome) t GROUP BY chrom,pos;

CREATE OR REPLACE TEMP VIEW _sirius_bed2_gap_pairs AS
WITH point_input AS MATERIALIZED (SELECT * FROM _sirius_bed2_gap_points),
 request_input AS MATERIALIZED (SELECT * FROM _sirius_bed2_gap_points), buckets AS (
 SELECT chrom,level,parent,child,min(pos) AS pos FROM (SELECT chrom,pos AS pos,0 AS level,(pos) // 16 AS parent,((pos) // 1) % 16 AS child FROM point_input
UNION ALL
SELECT chrom,pos AS pos,1 AS level,(pos) // 256 AS parent,((pos) // 16) % 16 AS child FROM point_input
UNION ALL
SELECT chrom,pos AS pos,2 AS level,(pos) // 4096 AS parent,((pos) // 256) % 16 AS child FROM point_input
UNION ALL
SELECT chrom,pos AS pos,3 AS level,(pos) // 65536 AS parent,((pos) // 4096) % 16 AS child FROM point_input
UNION ALL
SELECT chrom,pos AS pos,4 AS level,(pos) // 1048576 AS parent,((pos) // 65536) % 16 AS child FROM point_input
UNION ALL
SELECT chrom,pos AS pos,5 AS level,(pos) // 16777216 AS parent,((pos) // 1048576) % 16 AS child FROM point_input
UNION ALL
SELECT chrom,pos AS pos,6 AS level,(pos) // 268435456 AS parent,((pos) // 16777216) % 16 AS child FROM point_input
UNION ALL
SELECT chrom,pos AS pos,7 AS level,(pos) // 4294967296 AS parent,((pos) // 268435456) % 16 AS child FROM point_input
UNION ALL
SELECT chrom,pos AS pos,8 AS level,(pos) // 68719476736 AS parent,((pos) // 4294967296) % 16 AS child FROM point_input
UNION ALL
SELECT chrom,pos AS pos,9 AS level,(pos) // 1099511627776 AS parent,((pos) // 68719476736) % 16 AS child FROM point_input
UNION ALL
SELECT chrom,pos AS pos,10 AS level,(pos) // 17592186044416 AS parent,((pos) // 1099511627776) % 16 AS child FROM point_input
UNION ALL
SELECT chrom,pos AS pos,11 AS level,(pos) // 281474976710656 AS parent,((pos) // 17592186044416) % 16 AS child FROM point_input
UNION ALL
SELECT chrom,pos AS pos,12 AS level,(pos) // 4503599627370496 AS parent,((pos) // 281474976710656) % 16 AS child FROM point_input
UNION ALL
SELECT chrom,pos AS pos,13 AS level,(pos) // 72057594037927936 AS parent,((pos) // 4503599627370496) % 16 AS child FROM point_input
UNION ALL
SELECT chrom,pos AS pos,14 AS level,(pos) // 1152921504606846976 AS parent,((pos) // 72057594037927936) % 16 AS child FROM point_input
UNION ALL
SELECT chrom,pos AS pos,15 AS level,0::BIGINT AS parent,((pos) // 1152921504606846976) % 16 AS child FROM point_input) r
 GROUP BY chrom,level,parent,child), probes AS (SELECT chrom,pos AS pos,0 AS level,(pos) // 16 AS parent,((pos) // 1) % 16 AS child FROM request_input
UNION ALL
SELECT chrom,pos AS pos,1 AS level,(pos) // 256 AS parent,((pos) // 16) % 16 AS child FROM request_input
UNION ALL
SELECT chrom,pos AS pos,2 AS level,(pos) // 4096 AS parent,((pos) // 256) % 16 AS child FROM request_input
UNION ALL
SELECT chrom,pos AS pos,3 AS level,(pos) // 65536 AS parent,((pos) // 4096) % 16 AS child FROM request_input
UNION ALL
SELECT chrom,pos AS pos,4 AS level,(pos) // 1048576 AS parent,((pos) // 65536) % 16 AS child FROM request_input
UNION ALL
SELECT chrom,pos AS pos,5 AS level,(pos) // 16777216 AS parent,((pos) // 1048576) % 16 AS child FROM request_input
UNION ALL
SELECT chrom,pos AS pos,6 AS level,(pos) // 268435456 AS parent,((pos) // 16777216) % 16 AS child FROM request_input
UNION ALL
SELECT chrom,pos AS pos,7 AS level,(pos) // 4294967296 AS parent,((pos) // 268435456) % 16 AS child FROM request_input
UNION ALL
SELECT chrom,pos AS pos,8 AS level,(pos) // 68719476736 AS parent,((pos) // 4294967296) % 16 AS child FROM request_input
UNION ALL
SELECT chrom,pos AS pos,9 AS level,(pos) // 1099511627776 AS parent,((pos) // 68719476736) % 16 AS child FROM request_input
UNION ALL
SELECT chrom,pos AS pos,10 AS level,(pos) // 17592186044416 AS parent,((pos) // 1099511627776) % 16 AS child FROM request_input
UNION ALL
SELECT chrom,pos AS pos,11 AS level,(pos) // 281474976710656 AS parent,((pos) // 17592186044416) % 16 AS child FROM request_input
UNION ALL
SELECT chrom,pos AS pos,12 AS level,(pos) // 4503599627370496 AS parent,((pos) // 281474976710656) % 16 AS child FROM request_input
UNION ALL
SELECT chrom,pos AS pos,13 AS level,(pos) // 72057594037927936 AS parent,((pos) // 4503599627370496) % 16 AS child FROM request_input
UNION ALL
SELECT chrom,pos AS pos,14 AS level,(pos) // 1152921504606846976 AS parent,((pos) // 72057594037927936) % 16 AS child FROM request_input
UNION ALL
SELECT chrom,pos AS pos,15 AS level,0::BIGINT AS parent,((pos) // 1152921504606846976) % 16 AS child FROM request_input),
 candidates AS MATERIALIZED (
 SELECT p.chrom,p.pos AS s,p.child AS p_child,b.child AS b_child,b.pos AS e
 FROM probes p JOIN buckets b ON p.chrom=b.chrom AND p.level=b.level AND p.parent=b.parent
 WHERE p.child<15 AND b.child>0)
 SELECT chrom,s,min(e) AS e FROM candidates WHERE p_child<b_child GROUP BY chrom,s;

CREATE OR REPLACE TEMP VIEW _sirius_bed2_gap_origins AS
SELECT chrom,pos FROM (
 SELECT chrom,pos FROM _sirius_bed2_ends UNION ALL SELECT chrom,0::BIGINT FROM genome) t GROUP BY chrom,pos;

CREATE OR REPLACE TEMP VIEW _sirius_bed2_gap_probes AS
WITH probe_input AS MATERIALIZED (SELECT * FROM _sirius_bed2_gap_origins)
SELECT chrom,pos AS pos,pos AS point,128::BIGINT AS _width,(pos) // 128 AS _cell FROM probe_input
UNION ALL
SELECT chrom,pos AS pos,pos AS point,1024::BIGINT AS _width,(pos) // 1024 AS _cell FROM probe_input
UNION ALL
SELECT chrom,pos AS pos,pos AS point,8192::BIGINT AS _width,(pos) // 8192 AS _cell FROM probe_input
UNION ALL
SELECT chrom,pos AS pos,pos AS point,65536::BIGINT AS _width,(pos) // 65536 AS _cell FROM probe_input
UNION ALL
SELECT chrom,pos AS pos,pos AS point,524288::BIGINT AS _width,(pos) // 524288 AS _cell FROM probe_input
UNION ALL
SELECT chrom,pos AS pos,pos AS point,4194304::BIGINT AS _width,(pos) // 4194304 AS _cell FROM probe_input
UNION ALL
SELECT chrom,pos AS pos,pos AS point,33554432::BIGINT AS _width,(pos) // 33554432 AS _cell FROM probe_input
UNION ALL
SELECT chrom,pos AS pos,pos AS point,268435456::BIGINT AS _width,(pos) // 268435456 AS _cell FROM probe_input
UNION ALL
SELECT chrom,pos AS pos,pos AS point,2147483648::BIGINT AS _width,(pos) // 2147483648 AS _cell FROM probe_input
UNION ALL
SELECT chrom,pos AS pos,pos AS point,17179869184::BIGINT AS _width,(pos) // 17179869184 AS _cell FROM probe_input
UNION ALL
SELECT chrom,pos AS pos,pos AS point,0::BIGINT AS _width,0::BIGINT AS _cell FROM probe_input;

CREATE OR REPLACE TEMP VIEW _sirius_bed2_uncovered_origins AS
WITH candidates AS MATERIALIZED (
 SELECT p.chrom,p.pos,b.chromStart AS bs,b.chromEnd AS be
 FROM _sirius_bed2_gap_probes p JOIN _sirius_bed2_index b
 ON p.chrom=b.chrom AND p._width=b._width AND p._cell=b._cell),
 covered AS MATERIALIZED (SELECT chrom,pos FROM candidates
 WHERE bs <= pos AND be > pos GROUP BY chrom,pos)
 SELECT p.chrom,p.pos FROM _sirius_bed2_gap_origins p LEFT JOIN covered c ON p.chrom=c.chrom AND p.pos=c.pos
 WHERE c.pos IS NULL;

CREATE OR REPLACE TEMP VIEW _sirius_bed2_gaps AS
WITH _gpu_input_0 AS MATERIALIZED (SELECT * FROM _sirius_bed2_gap_pairs),
_gpu_input_1 AS MATERIALIZED (SELECT * FROM _sirius_bed2_uncovered_origins)
SELECT * FROM (SELECT g.chrom,g.s AS chromStart,g.e AS chromEnd
 FROM _gpu_input_0 g JOIN _gpu_input_1 u ON g.chrom=u.chrom AND g.s=u.pos WHERE g.e>g.s) AS _gpu_body;

CREATE OR REPLACE TEMP VIEW _sirius_ab AS
WITH left_input AS MATERIALIZED (SELECT * FROM bed1),
 right_input AS MATERIALIZED (SELECT * FROM bed2),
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
SELECT chrom,chromStart AS pos,_row_id AS id,268435456::BIGINT AS _width,chromStart // 268435456 AS _cell FROM left_input
UNION ALL
SELECT chrom,chromStart AS pos,_row_id AS id,2147483648::BIGINT AS _width,chromStart // 2147483648 AS _cell FROM left_input
UNION ALL
SELECT chrom,chromStart AS pos,_row_id AS id,17179869184::BIGINT AS _width,chromStart // 17179869184 AS _cell FROM left_input
UNION ALL
SELECT chrom,chromStart AS pos,_row_id AS id,0::BIGINT AS _width,0::BIGINT AS _cell FROM left_input),rp AS (SELECT chrom,chromStart AS pos,_row_id AS id,128::BIGINT AS _width,chromStart // 128 AS _cell FROM right_input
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
SELECT chrom,chromStart AS pos,_row_id AS id,268435456::BIGINT AS _width,chromStart // 268435456 AS _cell FROM right_input
UNION ALL
SELECT chrom,chromStart AS pos,_row_id AS id,2147483648::BIGINT AS _width,chromStart // 2147483648 AS _cell FROM right_input
UNION ALL
SELECT chrom,chromStart AS pos,_row_id AS id,17179869184::BIGINT AS _width,chromStart // 17179869184 AS _cell FROM right_input
UNION ALL
SELECT chrom,chromStart AS pos,_row_id AS id,0::BIGINT AS _width,0::BIGINT AS _cell FROM right_input),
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
 FROM rh h JOIN right_input b ON b._row_id=h.b_id;

CREATE OR REPLACE TEMP VIEW _sirius_bed_merged_ids AS
SELECT b.*,b.chromStart+g.base AS _row_id
                FROM _sirius_bed_merged b JOIN genome_offsets g USING (chrom);

CREATE OR REPLACE TEMP VIEW _sirius_bed_gaps_ids AS
SELECT b.*,b.chromStart+g.base AS _row_id
                FROM _sirius_bed_gaps b JOIN genome_offsets g USING (chrom);

CREATE OR REPLACE TEMP VIEW _sirius_bed1_merged_ids AS
SELECT b.*,b.chromStart+g.base AS _row_id
                FROM _sirius_bed1_merged b JOIN genome_offsets g USING (chrom);

CREATE OR REPLACE TEMP VIEW _sirius_bed1_gaps_ids AS
SELECT b.*,b.chromStart+g.base AS _row_id
                FROM _sirius_bed1_gaps b JOIN genome_offsets g USING (chrom);

CREATE OR REPLACE TEMP VIEW _sirius_bed2_merged_ids AS
SELECT b.*,b.chromStart+g.base AS _row_id
                FROM _sirius_bed2_merged b JOIN genome_offsets g USING (chrom);

CREATE OR REPLACE TEMP VIEW _sirius_bed2_gaps_ids AS
SELECT b.*,b.chromStart+g.base AS _row_id
                FROM _sirius_bed2_gaps b JOIN genome_offsets g USING (chrom);

CREATE OR REPLACE TEMP VIEW _sirius_a_union_b AS
WITH left_input AS MATERIALIZED (SELECT * FROM bed1),
 right_input AS MATERIALIZED (SELECT * FROM _sirius_bed2_merged_ids),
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
SELECT chrom,chromStart AS pos,_row_id AS id,268435456::BIGINT AS _width,chromStart // 268435456 AS _cell FROM left_input
UNION ALL
SELECT chrom,chromStart AS pos,_row_id AS id,2147483648::BIGINT AS _width,chromStart // 2147483648 AS _cell FROM left_input
UNION ALL
SELECT chrom,chromStart AS pos,_row_id AS id,17179869184::BIGINT AS _width,chromStart // 17179869184 AS _cell FROM left_input
UNION ALL
SELECT chrom,chromStart AS pos,_row_id AS id,0::BIGINT AS _width,0::BIGINT AS _cell FROM left_input),rp AS (SELECT chrom,chromStart AS pos,_row_id AS id,128::BIGINT AS _width,chromStart // 128 AS _cell FROM right_input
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
SELECT chrom,chromStart AS pos,_row_id AS id,268435456::BIGINT AS _width,chromStart // 268435456 AS _cell FROM right_input
UNION ALL
SELECT chrom,chromStart AS pos,_row_id AS id,2147483648::BIGINT AS _width,chromStart // 2147483648 AS _cell FROM right_input
UNION ALL
SELECT chrom,chromStart AS pos,_row_id AS id,17179869184::BIGINT AS _width,chromStart // 17179869184 AS _cell FROM right_input
UNION ALL
SELECT chrom,chromStart AS pos,_row_id AS id,0::BIGINT AS _width,0::BIGINT AS _cell FROM right_input),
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
 FROM rh h JOIN right_input b ON b._row_id=h.b_id;

CREATE OR REPLACE TEMP VIEW _sirius_full_union_a AS
WITH left_input AS MATERIALIZED (SELECT * FROM bed),
 right_input AS MATERIALIZED (SELECT * FROM _sirius_bed1_merged_ids),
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
SELECT chrom,chromStart AS pos,_row_id AS id,268435456::BIGINT AS _width,chromStart // 268435456 AS _cell FROM left_input
UNION ALL
SELECT chrom,chromStart AS pos,_row_id AS id,2147483648::BIGINT AS _width,chromStart // 2147483648 AS _cell FROM left_input
UNION ALL
SELECT chrom,chromStart AS pos,_row_id AS id,17179869184::BIGINT AS _width,chromStart // 17179869184 AS _cell FROM left_input
UNION ALL
SELECT chrom,chromStart AS pos,_row_id AS id,0::BIGINT AS _width,0::BIGINT AS _cell FROM left_input),rp AS (SELECT chrom,chromStart AS pos,_row_id AS id,128::BIGINT AS _width,chromStart // 128 AS _cell FROM right_input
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
SELECT chrom,chromStart AS pos,_row_id AS id,268435456::BIGINT AS _width,chromStart // 268435456 AS _cell FROM right_input
UNION ALL
SELECT chrom,chromStart AS pos,_row_id AS id,2147483648::BIGINT AS _width,chromStart // 2147483648 AS _cell FROM right_input
UNION ALL
SELECT chrom,chromStart AS pos,_row_id AS id,17179869184::BIGINT AS _width,chromStart // 17179869184 AS _cell FROM right_input
UNION ALL
SELECT chrom,chromStart AS pos,_row_id AS id,0::BIGINT AS _width,0::BIGINT AS _cell FROM right_input),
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
 FROM rh h JOIN right_input b ON b._row_id=h.b_id;

CREATE OR REPLACE TEMP VIEW _sirius_full_union_b AS
WITH left_input AS MATERIALIZED (SELECT * FROM bed),
 right_input AS MATERIALIZED (SELECT * FROM _sirius_bed2_merged_ids),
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
SELECT chrom,chromStart AS pos,_row_id AS id,268435456::BIGINT AS _width,chromStart // 268435456 AS _cell FROM left_input
UNION ALL
SELECT chrom,chromStart AS pos,_row_id AS id,2147483648::BIGINT AS _width,chromStart // 2147483648 AS _cell FROM left_input
UNION ALL
SELECT chrom,chromStart AS pos,_row_id AS id,17179869184::BIGINT AS _width,chromStart // 17179869184 AS _cell FROM left_input
UNION ALL
SELECT chrom,chromStart AS pos,_row_id AS id,0::BIGINT AS _width,0::BIGINT AS _cell FROM left_input),rp AS (SELECT chrom,chromStart AS pos,_row_id AS id,128::BIGINT AS _width,chromStart // 128 AS _cell FROM right_input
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
SELECT chrom,chromStart AS pos,_row_id AS id,268435456::BIGINT AS _width,chromStart // 268435456 AS _cell FROM right_input
UNION ALL
SELECT chrom,chromStart AS pos,_row_id AS id,2147483648::BIGINT AS _width,chromStart // 2147483648 AS _cell FROM right_input
UNION ALL
SELECT chrom,chromStart AS pos,_row_id AS id,17179869184::BIGINT AS _width,chromStart // 17179869184 AS _cell FROM right_input
UNION ALL
SELECT chrom,chromStart AS pos,_row_id AS id,0::BIGINT AS _width,0::BIGINT AS _cell FROM right_input),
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
 FROM rh h JOIN right_input b ON b._row_id=h.b_id;

CREATE OR REPLACE TEMP VIEW _sirius_union_ab AS
WITH left_input AS MATERIALIZED (SELECT * FROM _sirius_bed1_merged_ids),
 right_input AS MATERIALIZED (SELECT * FROM _sirius_bed2_merged_ids),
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
SELECT chrom,chromStart AS pos,_row_id AS id,268435456::BIGINT AS _width,chromStart // 268435456 AS _cell FROM left_input
UNION ALL
SELECT chrom,chromStart AS pos,_row_id AS id,2147483648::BIGINT AS _width,chromStart // 2147483648 AS _cell FROM left_input
UNION ALL
SELECT chrom,chromStart AS pos,_row_id AS id,17179869184::BIGINT AS _width,chromStart // 17179869184 AS _cell FROM left_input
UNION ALL
SELECT chrom,chromStart AS pos,_row_id AS id,0::BIGINT AS _width,0::BIGINT AS _cell FROM left_input),rp AS (SELECT chrom,chromStart AS pos,_row_id AS id,128::BIGINT AS _width,chromStart // 128 AS _cell FROM right_input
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
SELECT chrom,chromStart AS pos,_row_id AS id,268435456::BIGINT AS _width,chromStart // 268435456 AS _cell FROM right_input
UNION ALL
SELECT chrom,chromStart AS pos,_row_id AS id,2147483648::BIGINT AS _width,chromStart // 2147483648 AS _cell FROM right_input
UNION ALL
SELECT chrom,chromStart AS pos,_row_id AS id,17179869184::BIGINT AS _width,chromStart // 17179869184 AS _cell FROM right_input
UNION ALL
SELECT chrom,chromStart AS pos,_row_id AS id,0::BIGINT AS _width,0::BIGINT AS _cell FROM right_input),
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
 FROM rh h JOIN right_input b ON b._row_id=h.b_id;

CREATE OR REPLACE TEMP VIEW _sirius_a_gaps_b AS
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
SELECT chrom,chromStart AS pos,_row_id AS id,268435456::BIGINT AS _width,chromStart // 268435456 AS _cell FROM left_input
UNION ALL
SELECT chrom,chromStart AS pos,_row_id AS id,2147483648::BIGINT AS _width,chromStart // 2147483648 AS _cell FROM left_input
UNION ALL
SELECT chrom,chromStart AS pos,_row_id AS id,17179869184::BIGINT AS _width,chromStart // 17179869184 AS _cell FROM left_input
UNION ALL
SELECT chrom,chromStart AS pos,_row_id AS id,0::BIGINT AS _width,0::BIGINT AS _cell FROM left_input),rp AS (SELECT chrom,chromStart AS pos,_row_id AS id,128::BIGINT AS _width,chromStart // 128 AS _cell FROM right_input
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
SELECT chrom,chromStart AS pos,_row_id AS id,268435456::BIGINT AS _width,chromStart // 268435456 AS _cell FROM right_input
UNION ALL
SELECT chrom,chromStart AS pos,_row_id AS id,2147483648::BIGINT AS _width,chromStart // 2147483648 AS _cell FROM right_input
UNION ALL
SELECT chrom,chromStart AS pos,_row_id AS id,17179869184::BIGINT AS _width,chromStart // 17179869184 AS _cell FROM right_input
UNION ALL
SELECT chrom,chromStart AS pos,_row_id AS id,0::BIGINT AS _width,0::BIGINT AS _cell FROM right_input),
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
 FROM rh h JOIN right_input b ON b._row_id=h.b_id;

CREATE OR REPLACE TEMP VIEW _sirius_window_a AS
SELECT * REPLACE (chromStart-1000 AS chromStart,chromEnd+1000 AS chromEnd) FROM bed1;

CREATE OR REPLACE TEMP VIEW _sirius_window AS
WITH left_input AS MATERIALIZED (SELECT * FROM _sirius_window_a),
 right_input AS MATERIALIZED (SELECT * FROM bed2),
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
SELECT chrom,chromStart AS pos,_row_id AS id,268435456::BIGINT AS _width,chromStart // 268435456 AS _cell FROM left_input
UNION ALL
SELECT chrom,chromStart AS pos,_row_id AS id,2147483648::BIGINT AS _width,chromStart // 2147483648 AS _cell FROM left_input
UNION ALL
SELECT chrom,chromStart AS pos,_row_id AS id,17179869184::BIGINT AS _width,chromStart // 17179869184 AS _cell FROM left_input
UNION ALL
SELECT chrom,chromStart AS pos,_row_id AS id,0::BIGINT AS _width,0::BIGINT AS _cell FROM left_input),rp AS (SELECT chrom,chromStart AS pos,_row_id AS id,128::BIGINT AS _width,chromStart // 128 AS _cell FROM right_input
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
SELECT chrom,chromStart AS pos,_row_id AS id,268435456::BIGINT AS _width,chromStart // 268435456 AS _cell FROM right_input
UNION ALL
SELECT chrom,chromStart AS pos,_row_id AS id,2147483648::BIGINT AS _width,chromStart // 2147483648 AS _cell FROM right_input
UNION ALL
SELECT chrom,chromStart AS pos,_row_id AS id,17179869184::BIGINT AS _width,chromStart // 17179869184 AS _cell FROM right_input
UNION ALL
SELECT chrom,chromStart AS pos,_row_id AS id,0::BIGINT AS _width,0::BIGINT AS _cell FROM right_input),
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
 FROM rh h JOIN right_input b ON b._row_id=h.b_id;

CREATE OR REPLACE TEMP VIEW _sirius_cluster_marks AS
WITH _gpu_input_0 AS MATERIALIZED (SELECT * FROM _sirius_bed_starts)
SELECT * FROM (SELECT 'global' AS chrom,min(b._row_id) AS pos
        FROM bed b JOIN _gpu_input_0 s ON b.chrom=s.chrom AND b.chromStart=s.pos
        GROUP BY b.chrom,b.chromStart) AS _gpu_body;

CREATE OR REPLACE TEMP VIEW _sirius_record_ids AS
SELECT 'global' AS chrom,_row_id AS pos FROM bed;

CREATE OR REPLACE TEMP VIEW _sirius_cluster_ids AS
WITH marks AS MATERIALIZED (SELECT * FROM _sirius_cluster_marks),
        requests AS MATERIALIZED (SELECT * FROM _sirius_record_ids), buckets AS (
        SELECT chrom,level,parent,child,count(*) AS n FROM (SELECT chrom,pos AS pos,0 AS level,(pos) // 16 AS parent,((pos) // 1) % 16 AS child FROM marks
UNION ALL
SELECT chrom,pos AS pos,1 AS level,(pos) // 256 AS parent,((pos) // 16) % 16 AS child FROM marks
UNION ALL
SELECT chrom,pos AS pos,2 AS level,(pos) // 4096 AS parent,((pos) // 256) % 16 AS child FROM marks
UNION ALL
SELECT chrom,pos AS pos,3 AS level,(pos) // 65536 AS parent,((pos) // 4096) % 16 AS child FROM marks
UNION ALL
SELECT chrom,pos AS pos,4 AS level,(pos) // 1048576 AS parent,((pos) // 65536) % 16 AS child FROM marks
UNION ALL
SELECT chrom,pos AS pos,5 AS level,(pos) // 16777216 AS parent,((pos) // 1048576) % 16 AS child FROM marks
UNION ALL
SELECT chrom,pos AS pos,6 AS level,(pos) // 268435456 AS parent,((pos) // 16777216) % 16 AS child FROM marks
UNION ALL
SELECT chrom,pos AS pos,7 AS level,(pos) // 4294967296 AS parent,((pos) // 268435456) % 16 AS child FROM marks
UNION ALL
SELECT chrom,pos AS pos,8 AS level,(pos) // 68719476736 AS parent,((pos) // 4294967296) % 16 AS child FROM marks
UNION ALL
SELECT chrom,pos AS pos,9 AS level,(pos) // 1099511627776 AS parent,((pos) // 68719476736) % 16 AS child FROM marks
UNION ALL
SELECT chrom,pos AS pos,10 AS level,(pos) // 17592186044416 AS parent,((pos) // 1099511627776) % 16 AS child FROM marks
UNION ALL
SELECT chrom,pos AS pos,11 AS level,(pos) // 281474976710656 AS parent,((pos) // 17592186044416) % 16 AS child FROM marks
UNION ALL
SELECT chrom,pos AS pos,12 AS level,(pos) // 4503599627370496 AS parent,((pos) // 281474976710656) % 16 AS child FROM marks
UNION ALL
SELECT chrom,pos AS pos,13 AS level,(pos) // 72057594037927936 AS parent,((pos) // 4503599627370496) % 16 AS child FROM marks
UNION ALL
SELECT chrom,pos AS pos,14 AS level,(pos) // 1152921504606846976 AS parent,((pos) // 72057594037927936) % 16 AS child FROM marks
UNION ALL
SELECT chrom,pos AS pos,15 AS level,0::BIGINT AS parent,((pos) // 1152921504606846976) % 16 AS child FROM marks) r
        GROUP BY chrom,level,parent,child
    ), probes AS (SELECT chrom,pos AS pos,0 AS level,(pos) // 16 AS parent,((pos) // 1) % 16 AS child FROM requests
UNION ALL
SELECT chrom,pos AS pos,1 AS level,(pos) // 256 AS parent,((pos) // 16) % 16 AS child FROM requests
UNION ALL
SELECT chrom,pos AS pos,2 AS level,(pos) // 4096 AS parent,((pos) // 256) % 16 AS child FROM requests
UNION ALL
SELECT chrom,pos AS pos,3 AS level,(pos) // 65536 AS parent,((pos) // 4096) % 16 AS child FROM requests
UNION ALL
SELECT chrom,pos AS pos,4 AS level,(pos) // 1048576 AS parent,((pos) // 65536) % 16 AS child FROM requests
UNION ALL
SELECT chrom,pos AS pos,5 AS level,(pos) // 16777216 AS parent,((pos) // 1048576) % 16 AS child FROM requests
UNION ALL
SELECT chrom,pos AS pos,6 AS level,(pos) // 268435456 AS parent,((pos) // 16777216) % 16 AS child FROM requests
UNION ALL
SELECT chrom,pos AS pos,7 AS level,(pos) // 4294967296 AS parent,((pos) // 268435456) % 16 AS child FROM requests
UNION ALL
SELECT chrom,pos AS pos,8 AS level,(pos) // 68719476736 AS parent,((pos) // 4294967296) % 16 AS child FROM requests
UNION ALL
SELECT chrom,pos AS pos,9 AS level,(pos) // 1099511627776 AS parent,((pos) // 68719476736) % 16 AS child FROM requests
UNION ALL
SELECT chrom,pos AS pos,10 AS level,(pos) // 17592186044416 AS parent,((pos) // 1099511627776) % 16 AS child FROM requests
UNION ALL
SELECT chrom,pos AS pos,11 AS level,(pos) // 281474976710656 AS parent,((pos) // 17592186044416) % 16 AS child FROM requests
UNION ALL
SELECT chrom,pos AS pos,12 AS level,(pos) // 4503599627370496 AS parent,((pos) // 281474976710656) % 16 AS child FROM requests
UNION ALL
SELECT chrom,pos AS pos,13 AS level,(pos) // 72057594037927936 AS parent,((pos) // 4503599627370496) % 16 AS child FROM requests
UNION ALL
SELECT chrom,pos AS pos,14 AS level,(pos) // 1152921504606846976 AS parent,((pos) // 72057594037927936) % 16 AS child FROM requests
UNION ALL
SELECT chrom,pos AS pos,15 AS level,0::BIGINT AS parent,((pos) // 1152921504606846976) % 16 AS child FROM requests), candidates AS MATERIALIZED (
   SELECT p.pos,p.child AS p_child,b.child AS b_child,b.n AS b_n
   FROM probes p JOIN buckets b ON p.level=b.level AND p.parent=b.parent
   WHERE p.child>0 AND b.child<15),
   before AS (SELECT pos,sum(b_n)::BIGINT AS n FROM candidates WHERE p_child>b_child GROUP BY pos
  ) SELECT b._row_id,(CASE WHEN p.n IS NULL THEN 0 ELSE p.n END)+CASE WHEN m.pos IS NULL THEN 0 ELSE 1 END AS cluster_id
        FROM bed b LEFT JOIN before p ON b._row_id=p.pos LEFT JOIN _sirius_cluster_marks m ON b._row_id=m.pos;

CREATE OR REPLACE TEMP VIEW _sirius_next_record AS
WITH point_input AS MATERIALIZED (SELECT * FROM _sirius_record_ids),
 request_input AS MATERIALIZED (SELECT * FROM _sirius_record_ids), buckets AS (
 SELECT chrom,level,parent,child,min(pos) AS pos FROM (SELECT chrom,pos AS pos,0 AS level,(pos) // 16 AS parent,((pos) // 1) % 16 AS child FROM point_input
UNION ALL
SELECT chrom,pos AS pos,1 AS level,(pos) // 256 AS parent,((pos) // 16) % 16 AS child FROM point_input
UNION ALL
SELECT chrom,pos AS pos,2 AS level,(pos) // 4096 AS parent,((pos) // 256) % 16 AS child FROM point_input
UNION ALL
SELECT chrom,pos AS pos,3 AS level,(pos) // 65536 AS parent,((pos) // 4096) % 16 AS child FROM point_input
UNION ALL
SELECT chrom,pos AS pos,4 AS level,(pos) // 1048576 AS parent,((pos) // 65536) % 16 AS child FROM point_input
UNION ALL
SELECT chrom,pos AS pos,5 AS level,(pos) // 16777216 AS parent,((pos) // 1048576) % 16 AS child FROM point_input
UNION ALL
SELECT chrom,pos AS pos,6 AS level,(pos) // 268435456 AS parent,((pos) // 16777216) % 16 AS child FROM point_input
UNION ALL
SELECT chrom,pos AS pos,7 AS level,(pos) // 4294967296 AS parent,((pos) // 268435456) % 16 AS child FROM point_input
UNION ALL
SELECT chrom,pos AS pos,8 AS level,(pos) // 68719476736 AS parent,((pos) // 4294967296) % 16 AS child FROM point_input
UNION ALL
SELECT chrom,pos AS pos,9 AS level,(pos) // 1099511627776 AS parent,((pos) // 68719476736) % 16 AS child FROM point_input
UNION ALL
SELECT chrom,pos AS pos,10 AS level,(pos) // 17592186044416 AS parent,((pos) // 1099511627776) % 16 AS child FROM point_input
UNION ALL
SELECT chrom,pos AS pos,11 AS level,(pos) // 281474976710656 AS parent,((pos) // 17592186044416) % 16 AS child FROM point_input
UNION ALL
SELECT chrom,pos AS pos,12 AS level,(pos) // 4503599627370496 AS parent,((pos) // 281474976710656) % 16 AS child FROM point_input
UNION ALL
SELECT chrom,pos AS pos,13 AS level,(pos) // 72057594037927936 AS parent,((pos) // 4503599627370496) % 16 AS child FROM point_input
UNION ALL
SELECT chrom,pos AS pos,14 AS level,(pos) // 1152921504606846976 AS parent,((pos) // 72057594037927936) % 16 AS child FROM point_input
UNION ALL
SELECT chrom,pos AS pos,15 AS level,0::BIGINT AS parent,((pos) // 1152921504606846976) % 16 AS child FROM point_input) r
 GROUP BY chrom,level,parent,child), probes AS (SELECT chrom,pos AS pos,0 AS level,(pos) // 16 AS parent,((pos) // 1) % 16 AS child FROM request_input
UNION ALL
SELECT chrom,pos AS pos,1 AS level,(pos) // 256 AS parent,((pos) // 16) % 16 AS child FROM request_input
UNION ALL
SELECT chrom,pos AS pos,2 AS level,(pos) // 4096 AS parent,((pos) // 256) % 16 AS child FROM request_input
UNION ALL
SELECT chrom,pos AS pos,3 AS level,(pos) // 65536 AS parent,((pos) // 4096) % 16 AS child FROM request_input
UNION ALL
SELECT chrom,pos AS pos,4 AS level,(pos) // 1048576 AS parent,((pos) // 65536) % 16 AS child FROM request_input
UNION ALL
SELECT chrom,pos AS pos,5 AS level,(pos) // 16777216 AS parent,((pos) // 1048576) % 16 AS child FROM request_input
UNION ALL
SELECT chrom,pos AS pos,6 AS level,(pos) // 268435456 AS parent,((pos) // 16777216) % 16 AS child FROM request_input
UNION ALL
SELECT chrom,pos AS pos,7 AS level,(pos) // 4294967296 AS parent,((pos) // 268435456) % 16 AS child FROM request_input
UNION ALL
SELECT chrom,pos AS pos,8 AS level,(pos) // 68719476736 AS parent,((pos) // 4294967296) % 16 AS child FROM request_input
UNION ALL
SELECT chrom,pos AS pos,9 AS level,(pos) // 1099511627776 AS parent,((pos) // 68719476736) % 16 AS child FROM request_input
UNION ALL
SELECT chrom,pos AS pos,10 AS level,(pos) // 17592186044416 AS parent,((pos) // 1099511627776) % 16 AS child FROM request_input
UNION ALL
SELECT chrom,pos AS pos,11 AS level,(pos) // 281474976710656 AS parent,((pos) // 17592186044416) % 16 AS child FROM request_input
UNION ALL
SELECT chrom,pos AS pos,12 AS level,(pos) // 4503599627370496 AS parent,((pos) // 281474976710656) % 16 AS child FROM request_input
UNION ALL
SELECT chrom,pos AS pos,13 AS level,(pos) // 72057594037927936 AS parent,((pos) // 4503599627370496) % 16 AS child FROM request_input
UNION ALL
SELECT chrom,pos AS pos,14 AS level,(pos) // 1152921504606846976 AS parent,((pos) // 72057594037927936) % 16 AS child FROM request_input
UNION ALL
SELECT chrom,pos AS pos,15 AS level,0::BIGINT AS parent,((pos) // 1152921504606846976) % 16 AS child FROM request_input),
 candidates AS MATERIALIZED (
 SELECT p.chrom,p.pos AS s,p.child AS p_child,b.child AS b_child,b.pos AS e
 FROM probes p JOIN buckets b ON p.chrom=b.chrom AND p.level=b.level AND p.parent=b.parent
 WHERE p.child<15 AND b.child>0)
 SELECT chrom,s,min(e) AS e FROM candidates WHERE p_child<b_child GROUP BY chrom,s;

CREATE OR REPLACE TEMP VIEW _sirius_group_starts AS
SELECT b._row_id AS pos,'global' AS chrom FROM bed b
        LEFT JOIN _sirius_next_record n ON b._row_id=n.e LEFT JOIN bed prev ON prev._row_id=n.s
        WHERE prev.chrom IS NULL OR prev.chrom<>b.chrom;

CREATE OR REPLACE TEMP VIEW _sirius_group_ids AS
WITH marks AS MATERIALIZED (SELECT * FROM _sirius_group_starts),
        requests AS MATERIALIZED (SELECT * FROM _sirius_record_ids), buckets AS (
        SELECT level,parent,child,max(pos) AS pos FROM (SELECT chrom,pos AS pos,0 AS level,(pos) // 16 AS parent,((pos) // 1) % 16 AS child FROM marks
UNION ALL
SELECT chrom,pos AS pos,1 AS level,(pos) // 256 AS parent,((pos) // 16) % 16 AS child FROM marks
UNION ALL
SELECT chrom,pos AS pos,2 AS level,(pos) // 4096 AS parent,((pos) // 256) % 16 AS child FROM marks
UNION ALL
SELECT chrom,pos AS pos,3 AS level,(pos) // 65536 AS parent,((pos) // 4096) % 16 AS child FROM marks
UNION ALL
SELECT chrom,pos AS pos,4 AS level,(pos) // 1048576 AS parent,((pos) // 65536) % 16 AS child FROM marks
UNION ALL
SELECT chrom,pos AS pos,5 AS level,(pos) // 16777216 AS parent,((pos) // 1048576) % 16 AS child FROM marks
UNION ALL
SELECT chrom,pos AS pos,6 AS level,(pos) // 268435456 AS parent,((pos) // 16777216) % 16 AS child FROM marks
UNION ALL
SELECT chrom,pos AS pos,7 AS level,(pos) // 4294967296 AS parent,((pos) // 268435456) % 16 AS child FROM marks
UNION ALL
SELECT chrom,pos AS pos,8 AS level,(pos) // 68719476736 AS parent,((pos) // 4294967296) % 16 AS child FROM marks
UNION ALL
SELECT chrom,pos AS pos,9 AS level,(pos) // 1099511627776 AS parent,((pos) // 68719476736) % 16 AS child FROM marks
UNION ALL
SELECT chrom,pos AS pos,10 AS level,(pos) // 17592186044416 AS parent,((pos) // 1099511627776) % 16 AS child FROM marks
UNION ALL
SELECT chrom,pos AS pos,11 AS level,(pos) // 281474976710656 AS parent,((pos) // 17592186044416) % 16 AS child FROM marks
UNION ALL
SELECT chrom,pos AS pos,12 AS level,(pos) // 4503599627370496 AS parent,((pos) // 281474976710656) % 16 AS child FROM marks
UNION ALL
SELECT chrom,pos AS pos,13 AS level,(pos) // 72057594037927936 AS parent,((pos) // 4503599627370496) % 16 AS child FROM marks
UNION ALL
SELECT chrom,pos AS pos,14 AS level,(pos) // 1152921504606846976 AS parent,((pos) // 72057594037927936) % 16 AS child FROM marks
UNION ALL
SELECT chrom,pos AS pos,15 AS level,0::BIGINT AS parent,((pos) // 1152921504606846976) % 16 AS child FROM marks) r
        GROUP BY level,parent,child
    ), probes AS (SELECT chrom,pos AS pos,0 AS level,(pos) // 16 AS parent,((pos) // 1) % 16 AS child FROM requests
UNION ALL
SELECT chrom,pos AS pos,1 AS level,(pos) // 256 AS parent,((pos) // 16) % 16 AS child FROM requests
UNION ALL
SELECT chrom,pos AS pos,2 AS level,(pos) // 4096 AS parent,((pos) // 256) % 16 AS child FROM requests
UNION ALL
SELECT chrom,pos AS pos,3 AS level,(pos) // 65536 AS parent,((pos) // 4096) % 16 AS child FROM requests
UNION ALL
SELECT chrom,pos AS pos,4 AS level,(pos) // 1048576 AS parent,((pos) // 65536) % 16 AS child FROM requests
UNION ALL
SELECT chrom,pos AS pos,5 AS level,(pos) // 16777216 AS parent,((pos) // 1048576) % 16 AS child FROM requests
UNION ALL
SELECT chrom,pos AS pos,6 AS level,(pos) // 268435456 AS parent,((pos) // 16777216) % 16 AS child FROM requests
UNION ALL
SELECT chrom,pos AS pos,7 AS level,(pos) // 4294967296 AS parent,((pos) // 268435456) % 16 AS child FROM requests
UNION ALL
SELECT chrom,pos AS pos,8 AS level,(pos) // 68719476736 AS parent,((pos) // 4294967296) % 16 AS child FROM requests
UNION ALL
SELECT chrom,pos AS pos,9 AS level,(pos) // 1099511627776 AS parent,((pos) // 68719476736) % 16 AS child FROM requests
UNION ALL
SELECT chrom,pos AS pos,10 AS level,(pos) // 17592186044416 AS parent,((pos) // 1099511627776) % 16 AS child FROM requests
UNION ALL
SELECT chrom,pos AS pos,11 AS level,(pos) // 281474976710656 AS parent,((pos) // 17592186044416) % 16 AS child FROM requests
UNION ALL
SELECT chrom,pos AS pos,12 AS level,(pos) // 4503599627370496 AS parent,((pos) // 281474976710656) % 16 AS child FROM requests
UNION ALL
SELECT chrom,pos AS pos,13 AS level,(pos) // 72057594037927936 AS parent,((pos) // 4503599627370496) % 16 AS child FROM requests
UNION ALL
SELECT chrom,pos AS pos,14 AS level,(pos) // 1152921504606846976 AS parent,((pos) // 72057594037927936) % 16 AS child FROM requests
UNION ALL
SELECT chrom,pos AS pos,15 AS level,0::BIGINT AS parent,((pos) // 1152921504606846976) % 16 AS child FROM requests), candidates AS MATERIALIZED (
   SELECT p.pos,p.child AS p_child,b.child AS b_child,b.pos AS b_pos
   FROM probes p JOIN buckets b ON p.level=b.level AND p.parent=b.parent
   WHERE p.child>0 AND b.child<15),
   before AS (SELECT pos,max(b_pos) AS grp FROM candidates WHERE p_child>b_child GROUP BY pos
  ) SELECT b._row_id,CASE WHEN m.pos IS NOT NULL THEN m.pos ELSE p.grp END AS grp
        FROM bed b LEFT JOIN before p ON b._row_id=p.pos LEFT JOIN _sirius_group_starts m ON b._row_id=m.pos;

CREATE OR REPLACE TEMP VIEW _sirius_b_ends_mirrored AS
SELECT chrom,9223372036854775807-chromEnd AS pos
        FROM bed2 GROUP BY chrom,chromEnd;

CREATE OR REPLACE TEMP VIEW _sirius_a_starts_mirrored AS
SELECT chrom,9223372036854775807-chromStart AS pos
        FROM bed1 GROUP BY chrom,chromStart;

CREATE OR REPLACE TEMP VIEW _sirius_closest_left AS
WITH point_input AS MATERIALIZED (SELECT * FROM _sirius_b_ends_mirrored),
 request_input AS MATERIALIZED (SELECT * FROM _sirius_a_starts_mirrored), buckets AS (
 SELECT chrom,level,parent,child,min(pos) AS pos FROM (SELECT chrom,pos AS pos,0 AS level,(pos) // 16 AS parent,((pos) // 1) % 16 AS child FROM point_input
UNION ALL
SELECT chrom,pos AS pos,1 AS level,(pos) // 256 AS parent,((pos) // 16) % 16 AS child FROM point_input
UNION ALL
SELECT chrom,pos AS pos,2 AS level,(pos) // 4096 AS parent,((pos) // 256) % 16 AS child FROM point_input
UNION ALL
SELECT chrom,pos AS pos,3 AS level,(pos) // 65536 AS parent,((pos) // 4096) % 16 AS child FROM point_input
UNION ALL
SELECT chrom,pos AS pos,4 AS level,(pos) // 1048576 AS parent,((pos) // 65536) % 16 AS child FROM point_input
UNION ALL
SELECT chrom,pos AS pos,5 AS level,(pos) // 16777216 AS parent,((pos) // 1048576) % 16 AS child FROM point_input
UNION ALL
SELECT chrom,pos AS pos,6 AS level,(pos) // 268435456 AS parent,((pos) // 16777216) % 16 AS child FROM point_input
UNION ALL
SELECT chrom,pos AS pos,7 AS level,(pos) // 4294967296 AS parent,((pos) // 268435456) % 16 AS child FROM point_input
UNION ALL
SELECT chrom,pos AS pos,8 AS level,(pos) // 68719476736 AS parent,((pos) // 4294967296) % 16 AS child FROM point_input
UNION ALL
SELECT chrom,pos AS pos,9 AS level,(pos) // 1099511627776 AS parent,((pos) // 68719476736) % 16 AS child FROM point_input
UNION ALL
SELECT chrom,pos AS pos,10 AS level,(pos) // 17592186044416 AS parent,((pos) // 1099511627776) % 16 AS child FROM point_input
UNION ALL
SELECT chrom,pos AS pos,11 AS level,(pos) // 281474976710656 AS parent,((pos) // 17592186044416) % 16 AS child FROM point_input
UNION ALL
SELECT chrom,pos AS pos,12 AS level,(pos) // 4503599627370496 AS parent,((pos) // 281474976710656) % 16 AS child FROM point_input
UNION ALL
SELECT chrom,pos AS pos,13 AS level,(pos) // 72057594037927936 AS parent,((pos) // 4503599627370496) % 16 AS child FROM point_input
UNION ALL
SELECT chrom,pos AS pos,14 AS level,(pos) // 1152921504606846976 AS parent,((pos) // 72057594037927936) % 16 AS child FROM point_input
UNION ALL
SELECT chrom,pos AS pos,15 AS level,0::BIGINT AS parent,((pos) // 1152921504606846976) % 16 AS child FROM point_input) r
 GROUP BY chrom,level,parent,child), probes AS (SELECT chrom,pos AS pos,0 AS level,(pos) // 16 AS parent,((pos) // 1) % 16 AS child FROM request_input
UNION ALL
SELECT chrom,pos AS pos,1 AS level,(pos) // 256 AS parent,((pos) // 16) % 16 AS child FROM request_input
UNION ALL
SELECT chrom,pos AS pos,2 AS level,(pos) // 4096 AS parent,((pos) // 256) % 16 AS child FROM request_input
UNION ALL
SELECT chrom,pos AS pos,3 AS level,(pos) // 65536 AS parent,((pos) // 4096) % 16 AS child FROM request_input
UNION ALL
SELECT chrom,pos AS pos,4 AS level,(pos) // 1048576 AS parent,((pos) // 65536) % 16 AS child FROM request_input
UNION ALL
SELECT chrom,pos AS pos,5 AS level,(pos) // 16777216 AS parent,((pos) // 1048576) % 16 AS child FROM request_input
UNION ALL
SELECT chrom,pos AS pos,6 AS level,(pos) // 268435456 AS parent,((pos) // 16777216) % 16 AS child FROM request_input
UNION ALL
SELECT chrom,pos AS pos,7 AS level,(pos) // 4294967296 AS parent,((pos) // 268435456) % 16 AS child FROM request_input
UNION ALL
SELECT chrom,pos AS pos,8 AS level,(pos) // 68719476736 AS parent,((pos) // 4294967296) % 16 AS child FROM request_input
UNION ALL
SELECT chrom,pos AS pos,9 AS level,(pos) // 1099511627776 AS parent,((pos) // 68719476736) % 16 AS child FROM request_input
UNION ALL
SELECT chrom,pos AS pos,10 AS level,(pos) // 17592186044416 AS parent,((pos) // 1099511627776) % 16 AS child FROM request_input
UNION ALL
SELECT chrom,pos AS pos,11 AS level,(pos) // 281474976710656 AS parent,((pos) // 17592186044416) % 16 AS child FROM request_input
UNION ALL
SELECT chrom,pos AS pos,12 AS level,(pos) // 4503599627370496 AS parent,((pos) // 281474976710656) % 16 AS child FROM request_input
UNION ALL
SELECT chrom,pos AS pos,13 AS level,(pos) // 72057594037927936 AS parent,((pos) // 4503599627370496) % 16 AS child FROM request_input
UNION ALL
SELECT chrom,pos AS pos,14 AS level,(pos) // 1152921504606846976 AS parent,((pos) // 72057594037927936) % 16 AS child FROM request_input
UNION ALL
SELECT chrom,pos AS pos,15 AS level,0::BIGINT AS parent,((pos) // 1152921504606846976) % 16 AS child FROM request_input),
 candidates AS MATERIALIZED (
 SELECT p.chrom,p.pos AS s,p.child AS p_child,b.child AS b_child,b.pos AS e
 FROM probes p JOIN buckets b ON p.chrom=b.chrom AND p.level=b.level AND p.parent=b.parent
 WHERE p.child<15 AND b.child>0)
 SELECT chrom,s,min(e) AS e FROM candidates WHERE p_child<b_child GROUP BY chrom,s;

CREATE OR REPLACE TEMP VIEW _sirius_b_start_coords AS
SELECT chrom,chromStart AS pos FROM bed2 GROUP BY chrom,chromStart;

CREATE OR REPLACE TEMP VIEW _sirius_a_end_coords AS
SELECT chrom,chromEnd AS pos FROM bed1 GROUP BY chrom,chromEnd;

CREATE OR REPLACE TEMP VIEW _sirius_closest_right AS
WITH point_input AS MATERIALIZED (SELECT * FROM _sirius_b_start_coords),
 request_input AS MATERIALIZED (SELECT * FROM _sirius_a_end_coords), buckets AS (
 SELECT chrom,level,parent,child,min(pos) AS pos FROM (SELECT chrom,pos AS pos,0 AS level,(pos) // 16 AS parent,((pos) // 1) % 16 AS child FROM point_input
UNION ALL
SELECT chrom,pos AS pos,1 AS level,(pos) // 256 AS parent,((pos) // 16) % 16 AS child FROM point_input
UNION ALL
SELECT chrom,pos AS pos,2 AS level,(pos) // 4096 AS parent,((pos) // 256) % 16 AS child FROM point_input
UNION ALL
SELECT chrom,pos AS pos,3 AS level,(pos) // 65536 AS parent,((pos) // 4096) % 16 AS child FROM point_input
UNION ALL
SELECT chrom,pos AS pos,4 AS level,(pos) // 1048576 AS parent,((pos) // 65536) % 16 AS child FROM point_input
UNION ALL
SELECT chrom,pos AS pos,5 AS level,(pos) // 16777216 AS parent,((pos) // 1048576) % 16 AS child FROM point_input
UNION ALL
SELECT chrom,pos AS pos,6 AS level,(pos) // 268435456 AS parent,((pos) // 16777216) % 16 AS child FROM point_input
UNION ALL
SELECT chrom,pos AS pos,7 AS level,(pos) // 4294967296 AS parent,((pos) // 268435456) % 16 AS child FROM point_input
UNION ALL
SELECT chrom,pos AS pos,8 AS level,(pos) // 68719476736 AS parent,((pos) // 4294967296) % 16 AS child FROM point_input
UNION ALL
SELECT chrom,pos AS pos,9 AS level,(pos) // 1099511627776 AS parent,((pos) // 68719476736) % 16 AS child FROM point_input
UNION ALL
SELECT chrom,pos AS pos,10 AS level,(pos) // 17592186044416 AS parent,((pos) // 1099511627776) % 16 AS child FROM point_input
UNION ALL
SELECT chrom,pos AS pos,11 AS level,(pos) // 281474976710656 AS parent,((pos) // 17592186044416) % 16 AS child FROM point_input
UNION ALL
SELECT chrom,pos AS pos,12 AS level,(pos) // 4503599627370496 AS parent,((pos) // 281474976710656) % 16 AS child FROM point_input
UNION ALL
SELECT chrom,pos AS pos,13 AS level,(pos) // 72057594037927936 AS parent,((pos) // 4503599627370496) % 16 AS child FROM point_input
UNION ALL
SELECT chrom,pos AS pos,14 AS level,(pos) // 1152921504606846976 AS parent,((pos) // 72057594037927936) % 16 AS child FROM point_input
UNION ALL
SELECT chrom,pos AS pos,15 AS level,0::BIGINT AS parent,((pos) // 1152921504606846976) % 16 AS child FROM point_input) r
 GROUP BY chrom,level,parent,child), probes AS (SELECT chrom,pos AS pos,0 AS level,(pos) // 16 AS parent,((pos) // 1) % 16 AS child FROM request_input
UNION ALL
SELECT chrom,pos AS pos,1 AS level,(pos) // 256 AS parent,((pos) // 16) % 16 AS child FROM request_input
UNION ALL
SELECT chrom,pos AS pos,2 AS level,(pos) // 4096 AS parent,((pos) // 256) % 16 AS child FROM request_input
UNION ALL
SELECT chrom,pos AS pos,3 AS level,(pos) // 65536 AS parent,((pos) // 4096) % 16 AS child FROM request_input
UNION ALL
SELECT chrom,pos AS pos,4 AS level,(pos) // 1048576 AS parent,((pos) // 65536) % 16 AS child FROM request_input
UNION ALL
SELECT chrom,pos AS pos,5 AS level,(pos) // 16777216 AS parent,((pos) // 1048576) % 16 AS child FROM request_input
UNION ALL
SELECT chrom,pos AS pos,6 AS level,(pos) // 268435456 AS parent,((pos) // 16777216) % 16 AS child FROM request_input
UNION ALL
SELECT chrom,pos AS pos,7 AS level,(pos) // 4294967296 AS parent,((pos) // 268435456) % 16 AS child FROM request_input
UNION ALL
SELECT chrom,pos AS pos,8 AS level,(pos) // 68719476736 AS parent,((pos) // 4294967296) % 16 AS child FROM request_input
UNION ALL
SELECT chrom,pos AS pos,9 AS level,(pos) // 1099511627776 AS parent,((pos) // 68719476736) % 16 AS child FROM request_input
UNION ALL
SELECT chrom,pos AS pos,10 AS level,(pos) // 17592186044416 AS parent,((pos) // 1099511627776) % 16 AS child FROM request_input
UNION ALL
SELECT chrom,pos AS pos,11 AS level,(pos) // 281474976710656 AS parent,((pos) // 17592186044416) % 16 AS child FROM request_input
UNION ALL
SELECT chrom,pos AS pos,12 AS level,(pos) // 4503599627370496 AS parent,((pos) // 281474976710656) % 16 AS child FROM request_input
UNION ALL
SELECT chrom,pos AS pos,13 AS level,(pos) // 72057594037927936 AS parent,((pos) // 4503599627370496) % 16 AS child FROM request_input
UNION ALL
SELECT chrom,pos AS pos,14 AS level,(pos) // 1152921504606846976 AS parent,((pos) // 72057594037927936) % 16 AS child FROM request_input
UNION ALL
SELECT chrom,pos AS pos,15 AS level,0::BIGINT AS parent,((pos) // 1152921504606846976) % 16 AS child FROM request_input),
 candidates AS MATERIALIZED (
 SELECT p.chrom,p.pos AS s,p.child AS p_child,b.child AS b_child,b.pos AS e
 FROM probes p JOIN buckets b ON p.chrom=b.chrom AND p.level=b.level AND p.parent=b.parent
 WHERE p.child<15 AND b.child>0)
 SELECT chrom,s,min(e) AS e FROM candidates WHERE p_child<b_child GROUP BY chrom,s;

CREATE OR REPLACE TEMP VIEW _sirius_closest_candidates AS
WITH _gpu_input_0 AS MATERIALIZED (SELECT * FROM _sirius_ab),
_gpu_input_1 AS MATERIALIZED (SELECT * FROM _sirius_closest_left),
_gpu_input_2 AS MATERIALIZED (SELECT * FROM _sirius_closest_right)
SELECT * FROM (SELECT h.a_id,h.b_id,0::BIGINT AS distance FROM _gpu_input_0 h
        UNION ALL
        SELECT a._row_id,b._row_id,1::BIGINT FROM bed1 a JOIN bed2 b ON a.chrom=b.chrom AND a.chromStart=b.chromEnd
        UNION ALL
        SELECT a._row_id,b._row_id,1::BIGINT FROM bed1 a JOIN bed2 b ON a.chrom=b.chrom AND a.chromEnd=b.chromStart
        UNION ALL
        SELECT a._row_id,b._row_id,a.chromStart-b.chromEnd+1 FROM bed1 a JOIN _gpu_input_1 l
            ON a.chrom=l.chrom AND 9223372036854775807-a.chromStart=l.s
            JOIN bed2 b ON b.chrom=l.chrom AND b.chromEnd=9223372036854775807-l.e
        UNION ALL
        SELECT a._row_id,b._row_id,b.chromStart-a.chromEnd+1 FROM bed1 a JOIN _gpu_input_2 r
            ON a.chrom=r.chrom AND a.chromEnd=r.s JOIN bed2 b ON b.chrom=r.chrom AND b.chromStart=r.e) AS _gpu_body;

CREATE OR REPLACE TEMP VIEW _sirius_reldist_a AS
SELECT *, (chromStart+chromEnd)//2 AS mid FROM bed1;

CREATE OR REPLACE TEMP VIEW _sirius_reldist_b AS
SELECT *,
        (CASE WHEN summed>=2147483648 THEN summed-4294967296 ELSE summed END)//2 AS mid FROM (
        SELECT *,((chromStart%4294967296+chromEnd%4294967296)%4294967296)::BIGINT AS summed FROM bed2) t;

CREATE OR REPLACE TEMP VIEW _sirius_reldist_b_points AS
SELECT chrom,mid+2147483648 AS pos FROM _sirius_reldist_b GROUP BY chrom,mid;

CREATE OR REPLACE TEMP VIEW _sirius_reldist_a_points AS
SELECT chrom,mid+2147483648 AS pos FROM _sirius_reldist_a
        WHERE mid<=2147483647 GROUP BY chrom,mid;

CREATE OR REPLACE TEMP VIEW _sirius_reldist_next AS
WITH point_input AS MATERIALIZED (SELECT * FROM _sirius_reldist_b_points),
 request_input AS MATERIALIZED (SELECT * FROM _sirius_reldist_a_points), buckets AS (
 SELECT chrom,level,parent,child,min(pos) AS pos FROM (SELECT chrom,pos AS pos,0 AS level,(pos) // 16 AS parent,((pos) // 1) % 16 AS child FROM point_input
UNION ALL
SELECT chrom,pos AS pos,1 AS level,(pos) // 256 AS parent,((pos) // 16) % 16 AS child FROM point_input
UNION ALL
SELECT chrom,pos AS pos,2 AS level,(pos) // 4096 AS parent,((pos) // 256) % 16 AS child FROM point_input
UNION ALL
SELECT chrom,pos AS pos,3 AS level,(pos) // 65536 AS parent,((pos) // 4096) % 16 AS child FROM point_input
UNION ALL
SELECT chrom,pos AS pos,4 AS level,(pos) // 1048576 AS parent,((pos) // 65536) % 16 AS child FROM point_input
UNION ALL
SELECT chrom,pos AS pos,5 AS level,(pos) // 16777216 AS parent,((pos) // 1048576) % 16 AS child FROM point_input
UNION ALL
SELECT chrom,pos AS pos,6 AS level,(pos) // 268435456 AS parent,((pos) // 16777216) % 16 AS child FROM point_input
UNION ALL
SELECT chrom,pos AS pos,7 AS level,(pos) // 4294967296 AS parent,((pos) // 268435456) % 16 AS child FROM point_input
UNION ALL
SELECT chrom,pos AS pos,8 AS level,(pos) // 68719476736 AS parent,((pos) // 4294967296) % 16 AS child FROM point_input
UNION ALL
SELECT chrom,pos AS pos,9 AS level,(pos) // 1099511627776 AS parent,((pos) // 68719476736) % 16 AS child FROM point_input
UNION ALL
SELECT chrom,pos AS pos,10 AS level,(pos) // 17592186044416 AS parent,((pos) // 1099511627776) % 16 AS child FROM point_input
UNION ALL
SELECT chrom,pos AS pos,11 AS level,(pos) // 281474976710656 AS parent,((pos) // 17592186044416) % 16 AS child FROM point_input
UNION ALL
SELECT chrom,pos AS pos,12 AS level,(pos) // 4503599627370496 AS parent,((pos) // 281474976710656) % 16 AS child FROM point_input
UNION ALL
SELECT chrom,pos AS pos,13 AS level,(pos) // 72057594037927936 AS parent,((pos) // 4503599627370496) % 16 AS child FROM point_input
UNION ALL
SELECT chrom,pos AS pos,14 AS level,(pos) // 1152921504606846976 AS parent,((pos) // 72057594037927936) % 16 AS child FROM point_input
UNION ALL
SELECT chrom,pos AS pos,15 AS level,0::BIGINT AS parent,((pos) // 1152921504606846976) % 16 AS child FROM point_input) r
 GROUP BY chrom,level,parent,child), probes AS (SELECT chrom,pos AS pos,0 AS level,(pos) // 16 AS parent,((pos) // 1) % 16 AS child FROM request_input
UNION ALL
SELECT chrom,pos AS pos,1 AS level,(pos) // 256 AS parent,((pos) // 16) % 16 AS child FROM request_input
UNION ALL
SELECT chrom,pos AS pos,2 AS level,(pos) // 4096 AS parent,((pos) // 256) % 16 AS child FROM request_input
UNION ALL
SELECT chrom,pos AS pos,3 AS level,(pos) // 65536 AS parent,((pos) // 4096) % 16 AS child FROM request_input
UNION ALL
SELECT chrom,pos AS pos,4 AS level,(pos) // 1048576 AS parent,((pos) // 65536) % 16 AS child FROM request_input
UNION ALL
SELECT chrom,pos AS pos,5 AS level,(pos) // 16777216 AS parent,((pos) // 1048576) % 16 AS child FROM request_input
UNION ALL
SELECT chrom,pos AS pos,6 AS level,(pos) // 268435456 AS parent,((pos) // 16777216) % 16 AS child FROM request_input
UNION ALL
SELECT chrom,pos AS pos,7 AS level,(pos) // 4294967296 AS parent,((pos) // 268435456) % 16 AS child FROM request_input
UNION ALL
SELECT chrom,pos AS pos,8 AS level,(pos) // 68719476736 AS parent,((pos) // 4294967296) % 16 AS child FROM request_input
UNION ALL
SELECT chrom,pos AS pos,9 AS level,(pos) // 1099511627776 AS parent,((pos) // 68719476736) % 16 AS child FROM request_input
UNION ALL
SELECT chrom,pos AS pos,10 AS level,(pos) // 17592186044416 AS parent,((pos) // 1099511627776) % 16 AS child FROM request_input
UNION ALL
SELECT chrom,pos AS pos,11 AS level,(pos) // 281474976710656 AS parent,((pos) // 17592186044416) % 16 AS child FROM request_input
UNION ALL
SELECT chrom,pos AS pos,12 AS level,(pos) // 4503599627370496 AS parent,((pos) // 281474976710656) % 16 AS child FROM request_input
UNION ALL
SELECT chrom,pos AS pos,13 AS level,(pos) // 72057594037927936 AS parent,((pos) // 4503599627370496) % 16 AS child FROM request_input
UNION ALL
SELECT chrom,pos AS pos,14 AS level,(pos) // 1152921504606846976 AS parent,((pos) // 72057594037927936) % 16 AS child FROM request_input
UNION ALL
SELECT chrom,pos AS pos,15 AS level,0::BIGINT AS parent,((pos) // 1152921504606846976) % 16 AS child FROM request_input),
 candidates AS MATERIALIZED (
 SELECT p.chrom,p.pos AS s,p.child AS p_child,b.child AS b_child,b.pos AS e
 FROM probes p JOIN buckets b ON p.chrom=b.chrom AND p.level=b.level AND p.parent=b.parent
 WHERE p.child<15 AND b.child>0)
 SELECT chrom,s,min(e) AS e FROM candidates WHERE p_child<b_child GROUP BY chrom,s;

CREATE OR REPLACE TEMP VIEW _sirius_reldist_b_reverse AS
SELECT chrom,4294967295-pos AS pos FROM _sirius_reldist_b_points;

CREATE OR REPLACE TEMP VIEW _sirius_reldist_a_reverse AS
SELECT chrom,4294967295-pos AS pos FROM _sirius_reldist_a_points;

CREATE OR REPLACE TEMP VIEW _sirius_reldist_prev AS
WITH point_input AS MATERIALIZED (SELECT * FROM _sirius_reldist_b_reverse),
 request_input AS MATERIALIZED (SELECT * FROM _sirius_reldist_a_reverse), buckets AS (
 SELECT chrom,level,parent,child,min(pos) AS pos FROM (SELECT chrom,pos AS pos,0 AS level,(pos) // 16 AS parent,((pos) // 1) % 16 AS child FROM point_input
UNION ALL
SELECT chrom,pos AS pos,1 AS level,(pos) // 256 AS parent,((pos) // 16) % 16 AS child FROM point_input
UNION ALL
SELECT chrom,pos AS pos,2 AS level,(pos) // 4096 AS parent,((pos) // 256) % 16 AS child FROM point_input
UNION ALL
SELECT chrom,pos AS pos,3 AS level,(pos) // 65536 AS parent,((pos) // 4096) % 16 AS child FROM point_input
UNION ALL
SELECT chrom,pos AS pos,4 AS level,(pos) // 1048576 AS parent,((pos) // 65536) % 16 AS child FROM point_input
UNION ALL
SELECT chrom,pos AS pos,5 AS level,(pos) // 16777216 AS parent,((pos) // 1048576) % 16 AS child FROM point_input
UNION ALL
SELECT chrom,pos AS pos,6 AS level,(pos) // 268435456 AS parent,((pos) // 16777216) % 16 AS child FROM point_input
UNION ALL
SELECT chrom,pos AS pos,7 AS level,(pos) // 4294967296 AS parent,((pos) // 268435456) % 16 AS child FROM point_input
UNION ALL
SELECT chrom,pos AS pos,8 AS level,(pos) // 68719476736 AS parent,((pos) // 4294967296) % 16 AS child FROM point_input
UNION ALL
SELECT chrom,pos AS pos,9 AS level,(pos) // 1099511627776 AS parent,((pos) // 68719476736) % 16 AS child FROM point_input
UNION ALL
SELECT chrom,pos AS pos,10 AS level,(pos) // 17592186044416 AS parent,((pos) // 1099511627776) % 16 AS child FROM point_input
UNION ALL
SELECT chrom,pos AS pos,11 AS level,(pos) // 281474976710656 AS parent,((pos) // 17592186044416) % 16 AS child FROM point_input
UNION ALL
SELECT chrom,pos AS pos,12 AS level,(pos) // 4503599627370496 AS parent,((pos) // 281474976710656) % 16 AS child FROM point_input
UNION ALL
SELECT chrom,pos AS pos,13 AS level,(pos) // 72057594037927936 AS parent,((pos) // 4503599627370496) % 16 AS child FROM point_input
UNION ALL
SELECT chrom,pos AS pos,14 AS level,(pos) // 1152921504606846976 AS parent,((pos) // 72057594037927936) % 16 AS child FROM point_input
UNION ALL
SELECT chrom,pos AS pos,15 AS level,0::BIGINT AS parent,((pos) // 1152921504606846976) % 16 AS child FROM point_input) r
 GROUP BY chrom,level,parent,child), probes AS (SELECT chrom,pos AS pos,0 AS level,(pos) // 16 AS parent,((pos) // 1) % 16 AS child FROM request_input
UNION ALL
SELECT chrom,pos AS pos,1 AS level,(pos) // 256 AS parent,((pos) // 16) % 16 AS child FROM request_input
UNION ALL
SELECT chrom,pos AS pos,2 AS level,(pos) // 4096 AS parent,((pos) // 256) % 16 AS child FROM request_input
UNION ALL
SELECT chrom,pos AS pos,3 AS level,(pos) // 65536 AS parent,((pos) // 4096) % 16 AS child FROM request_input
UNION ALL
SELECT chrom,pos AS pos,4 AS level,(pos) // 1048576 AS parent,((pos) // 65536) % 16 AS child FROM request_input
UNION ALL
SELECT chrom,pos AS pos,5 AS level,(pos) // 16777216 AS parent,((pos) // 1048576) % 16 AS child FROM request_input
UNION ALL
SELECT chrom,pos AS pos,6 AS level,(pos) // 268435456 AS parent,((pos) // 16777216) % 16 AS child FROM request_input
UNION ALL
SELECT chrom,pos AS pos,7 AS level,(pos) // 4294967296 AS parent,((pos) // 268435456) % 16 AS child FROM request_input
UNION ALL
SELECT chrom,pos AS pos,8 AS level,(pos) // 68719476736 AS parent,((pos) // 4294967296) % 16 AS child FROM request_input
UNION ALL
SELECT chrom,pos AS pos,9 AS level,(pos) // 1099511627776 AS parent,((pos) // 68719476736) % 16 AS child FROM request_input
UNION ALL
SELECT chrom,pos AS pos,10 AS level,(pos) // 17592186044416 AS parent,((pos) // 1099511627776) % 16 AS child FROM request_input
UNION ALL
SELECT chrom,pos AS pos,11 AS level,(pos) // 281474976710656 AS parent,((pos) // 17592186044416) % 16 AS child FROM request_input
UNION ALL
SELECT chrom,pos AS pos,12 AS level,(pos) // 4503599627370496 AS parent,((pos) // 281474976710656) % 16 AS child FROM request_input
UNION ALL
SELECT chrom,pos AS pos,13 AS level,(pos) // 72057594037927936 AS parent,((pos) // 4503599627370496) % 16 AS child FROM request_input
UNION ALL
SELECT chrom,pos AS pos,14 AS level,(pos) // 1152921504606846976 AS parent,((pos) // 72057594037927936) % 16 AS child FROM request_input
UNION ALL
SELECT chrom,pos AS pos,15 AS level,0::BIGINT AS parent,((pos) // 1152921504606846976) % 16 AS child FROM request_input),
 candidates AS MATERIALIZED (
 SELECT p.chrom,p.pos AS s,p.child AS p_child,b.child AS b_child,b.pos AS e
 FROM probes p JOIN buckets b ON p.chrom=b.chrom AND p.level=b.level AND p.parent=b.parent
 WHERE p.child<15 AND b.child>0)
 SELECT chrom,s,min(e) AS e FROM candidates WHERE p_child<b_child GROUP BY chrom,s;

CREATE OR REPLACE TEMP VIEW _sirius_reldist_first_mid AS
SELECT chrom,min(mid) AS mid FROM _sirius_reldist_b GROUP BY chrom;

CREATE OR REPLACE TEMP VIEW _sirius_reldist_first AS
SELECT b.chrom,b.mid,min(b._row_id) AS id FROM _sirius_reldist_b b
        JOIN _sirius_reldist_first_mid f ON b.chrom=f.chrom AND b.mid=f.mid GROUP BY b.chrom,b.mid;

CREATE OR REPLACE TEMP VIEW _sirius_reldist_first_two AS
WITH candidates AS MATERIALIZED (
  SELECT f.chrom,f.mid,f.id,b.mid AS b_mid,b._row_id
  FROM _sirius_reldist_first f JOIN _sirius_reldist_b b ON b.chrom=f.chrom)
  SELECT chrom,mid AS first_mid,min(b_mid) AS second_mid FROM candidates
  WHERE _row_id<>id GROUP BY chrom,mid;

CREATE OR REPLACE TEMP VIEW _sirius_genome_points AS
SELECT chrom,pos FROM (
        SELECT chrom,chromStart AS pos FROM bed UNION ALL SELECT chrom,chromEnd FROM bed
        UNION ALL SELECT chrom,0::BIGINT FROM genome UNION ALL SELECT chrom,size FROM genome) t GROUP BY chrom,pos;

CREATE OR REPLACE TEMP VIEW _sirius_genome_segments AS
WITH point_input AS MATERIALIZED (SELECT * FROM _sirius_genome_points),
 request_input AS MATERIALIZED (SELECT * FROM _sirius_genome_points), buckets AS (
 SELECT chrom,level,parent,child,min(pos) AS pos FROM (SELECT chrom,pos AS pos,0 AS level,(pos) // 16 AS parent,((pos) // 1) % 16 AS child FROM point_input
UNION ALL
SELECT chrom,pos AS pos,1 AS level,(pos) // 256 AS parent,((pos) // 16) % 16 AS child FROM point_input
UNION ALL
SELECT chrom,pos AS pos,2 AS level,(pos) // 4096 AS parent,((pos) // 256) % 16 AS child FROM point_input
UNION ALL
SELECT chrom,pos AS pos,3 AS level,(pos) // 65536 AS parent,((pos) // 4096) % 16 AS child FROM point_input
UNION ALL
SELECT chrom,pos AS pos,4 AS level,(pos) // 1048576 AS parent,((pos) // 65536) % 16 AS child FROM point_input
UNION ALL
SELECT chrom,pos AS pos,5 AS level,(pos) // 16777216 AS parent,((pos) // 1048576) % 16 AS child FROM point_input
UNION ALL
SELECT chrom,pos AS pos,6 AS level,(pos) // 268435456 AS parent,((pos) // 16777216) % 16 AS child FROM point_input
UNION ALL
SELECT chrom,pos AS pos,7 AS level,(pos) // 4294967296 AS parent,((pos) // 268435456) % 16 AS child FROM point_input
UNION ALL
SELECT chrom,pos AS pos,8 AS level,(pos) // 68719476736 AS parent,((pos) // 4294967296) % 16 AS child FROM point_input
UNION ALL
SELECT chrom,pos AS pos,9 AS level,(pos) // 1099511627776 AS parent,((pos) // 68719476736) % 16 AS child FROM point_input
UNION ALL
SELECT chrom,pos AS pos,10 AS level,(pos) // 17592186044416 AS parent,((pos) // 1099511627776) % 16 AS child FROM point_input
UNION ALL
SELECT chrom,pos AS pos,11 AS level,(pos) // 281474976710656 AS parent,((pos) // 17592186044416) % 16 AS child FROM point_input
UNION ALL
SELECT chrom,pos AS pos,12 AS level,(pos) // 4503599627370496 AS parent,((pos) // 281474976710656) % 16 AS child FROM point_input
UNION ALL
SELECT chrom,pos AS pos,13 AS level,(pos) // 72057594037927936 AS parent,((pos) // 4503599627370496) % 16 AS child FROM point_input
UNION ALL
SELECT chrom,pos AS pos,14 AS level,(pos) // 1152921504606846976 AS parent,((pos) // 72057594037927936) % 16 AS child FROM point_input
UNION ALL
SELECT chrom,pos AS pos,15 AS level,0::BIGINT AS parent,((pos) // 1152921504606846976) % 16 AS child FROM point_input) r
 GROUP BY chrom,level,parent,child), probes AS (SELECT chrom,pos AS pos,0 AS level,(pos) // 16 AS parent,((pos) // 1) % 16 AS child FROM request_input
UNION ALL
SELECT chrom,pos AS pos,1 AS level,(pos) // 256 AS parent,((pos) // 16) % 16 AS child FROM request_input
UNION ALL
SELECT chrom,pos AS pos,2 AS level,(pos) // 4096 AS parent,((pos) // 256) % 16 AS child FROM request_input
UNION ALL
SELECT chrom,pos AS pos,3 AS level,(pos) // 65536 AS parent,((pos) // 4096) % 16 AS child FROM request_input
UNION ALL
SELECT chrom,pos AS pos,4 AS level,(pos) // 1048576 AS parent,((pos) // 65536) % 16 AS child FROM request_input
UNION ALL
SELECT chrom,pos AS pos,5 AS level,(pos) // 16777216 AS parent,((pos) // 1048576) % 16 AS child FROM request_input
UNION ALL
SELECT chrom,pos AS pos,6 AS level,(pos) // 268435456 AS parent,((pos) // 16777216) % 16 AS child FROM request_input
UNION ALL
SELECT chrom,pos AS pos,7 AS level,(pos) // 4294967296 AS parent,((pos) // 268435456) % 16 AS child FROM request_input
UNION ALL
SELECT chrom,pos AS pos,8 AS level,(pos) // 68719476736 AS parent,((pos) // 4294967296) % 16 AS child FROM request_input
UNION ALL
SELECT chrom,pos AS pos,9 AS level,(pos) // 1099511627776 AS parent,((pos) // 68719476736) % 16 AS child FROM request_input
UNION ALL
SELECT chrom,pos AS pos,10 AS level,(pos) // 17592186044416 AS parent,((pos) // 1099511627776) % 16 AS child FROM request_input
UNION ALL
SELECT chrom,pos AS pos,11 AS level,(pos) // 281474976710656 AS parent,((pos) // 17592186044416) % 16 AS child FROM request_input
UNION ALL
SELECT chrom,pos AS pos,12 AS level,(pos) // 4503599627370496 AS parent,((pos) // 281474976710656) % 16 AS child FROM request_input
UNION ALL
SELECT chrom,pos AS pos,13 AS level,(pos) // 72057594037927936 AS parent,((pos) // 4503599627370496) % 16 AS child FROM request_input
UNION ALL
SELECT chrom,pos AS pos,14 AS level,(pos) // 1152921504606846976 AS parent,((pos) // 72057594037927936) % 16 AS child FROM request_input
UNION ALL
SELECT chrom,pos AS pos,15 AS level,0::BIGINT AS parent,((pos) // 1152921504606846976) % 16 AS child FROM request_input),
 candidates AS MATERIALIZED (
 SELECT p.chrom,p.pos AS s,p.child AS p_child,b.child AS b_child,b.pos AS e
 FROM probes p JOIN buckets b ON p.chrom=b.chrom AND p.level=b.level AND p.parent=b.parent
 WHERE p.child<15 AND b.child>0)
 SELECT chrom,s,min(e) AS e FROM candidates WHERE p_child<b_child GROUP BY chrom,s;

CREATE OR REPLACE TEMP VIEW _sirius_genome_probes AS
WITH probe_input AS MATERIALIZED (SELECT * FROM _sirius_genome_points)
SELECT chrom,pos AS pos,pos AS point,128::BIGINT AS _width,(pos) // 128 AS _cell FROM probe_input
UNION ALL
SELECT chrom,pos AS pos,pos AS point,1024::BIGINT AS _width,(pos) // 1024 AS _cell FROM probe_input
UNION ALL
SELECT chrom,pos AS pos,pos AS point,8192::BIGINT AS _width,(pos) // 8192 AS _cell FROM probe_input
UNION ALL
SELECT chrom,pos AS pos,pos AS point,65536::BIGINT AS _width,(pos) // 65536 AS _cell FROM probe_input
UNION ALL
SELECT chrom,pos AS pos,pos AS point,524288::BIGINT AS _width,(pos) // 524288 AS _cell FROM probe_input
UNION ALL
SELECT chrom,pos AS pos,pos AS point,4194304::BIGINT AS _width,(pos) // 4194304 AS _cell FROM probe_input
UNION ALL
SELECT chrom,pos AS pos,pos AS point,33554432::BIGINT AS _width,(pos) // 33554432 AS _cell FROM probe_input
UNION ALL
SELECT chrom,pos AS pos,pos AS point,268435456::BIGINT AS _width,(pos) // 268435456 AS _cell FROM probe_input
UNION ALL
SELECT chrom,pos AS pos,pos AS point,2147483648::BIGINT AS _width,(pos) // 2147483648 AS _cell FROM probe_input
UNION ALL
SELECT chrom,pos AS pos,pos AS point,17179869184::BIGINT AS _width,(pos) // 17179869184 AS _cell FROM probe_input
UNION ALL
SELECT chrom,pos AS pos,pos AS point,0::BIGINT AS _width,0::BIGINT AS _cell FROM probe_input;

CREATE OR REPLACE TEMP VIEW _sirius_genome_depth AS
WITH candidates AS MATERIALIZED (
  SELECT p.chrom,p.pos,b._row_id,b.chromStart AS bs,b.chromEnd AS be
  FROM _sirius_genome_probes p JOIN _sirius_bed_index b
  ON p.chrom=b.chrom AND p._width=b._width AND p._cell=b._cell),
  covered AS MATERIALIZED (SELECT chrom,pos,count(_row_id) AS depth FROM candidates
  WHERE bs<=pos AND be>pos GROUP BY chrom,pos)
  SELECT p.chrom,p.pos,CASE WHEN c.depth IS NULL THEN 0::BIGINT ELSE c.depth END AS depth
  FROM _sirius_genome_points p LEFT JOIN covered c ON p.chrom=c.chrom AND p.pos=c.pos;
