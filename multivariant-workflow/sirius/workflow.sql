SET threads=8;
SET memory_limit='40GB';
SET temp_directory='@OUTPUT@/spill';
LOAD '@EXTENSION@';
SET enable_duckdb_fallback=false;
SET sirius_log_flush_seconds=1;
SET disabled_optimizers='compressed_materialization,in_clause,late_materialization,cte_filter_pusher,common_subplan,cte_inlining';
SET gpu_execution=false;
.mode tabs
.headers off
.nullvalue \N
.output /dev/null
SET gpu_execution=false;
CREATE TEMP VIEW alignments AS SELECT * FROM read_parquet('@REPRESENTATION@/alignments.parquet');
SET gpu_execution=false;
CREATE TEMP VIEW raw_variants AS SELECT * FROM read_parquet('@REPRESENTATION@/raw_variants.parquet') WHERE _row_id>0;
SET gpu_execution=false;
CREATE TEMP VIEW gene_tss AS SELECT * FROM read_parquet('@REPRESENTATION@/gene_tss.parquet') WHERE _row_id>0;
SET gpu_execution=false;
CREATE TEMP VIEW filtered_alignments AS SELECT * FROM alignments WHERE mapq>=30 AND (flag//4)%2=0 AND (flag//8)%2=0 AND (flag//256)%2=0 AND (flag//512)%2=0 AND (flag//1024)%2=0 AND (flag//2048)%2=0 AND start0>=0 AND end0>start0;
SET gpu_execution=false;
CREATE OR REPLACE TEMP VIEW bed AS SELECT source_id AS _row_id,chrom,
        start0 AS chromStart,end0 AS chromEnd,''::VARCHAR AS name,0::BIGINT AS score,'+'::VARCHAR AS strand FROM raw_peaks;

SET gpu_execution=false;
CREATE OR REPLACE TEMP VIEW _sirius_bed_end_points AS
SELECT chrom,chromEnd AS pos FROM bed GROUP BY chrom,chromEnd;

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

CREATE OR REPLACE TEMP MACRO _sirius_width(s,e) AS (CASE WHEN s // 128 = e // 128 THEN 128::BIGINT WHEN s // 1024 = e // 1024 THEN 1024::BIGINT WHEN s // 8192 = e // 8192 THEN 8192::BIGINT WHEN s // 65536 = e // 65536 THEN 65536::BIGINT WHEN s // 524288 = e // 524288 THEN 524288::BIGINT WHEN s // 4194304 = e // 4194304 THEN 4194304::BIGINT WHEN s // 33554432 = e // 33554432 THEN 33554432::BIGINT WHEN s // 268435456 = e // 268435456 THEN 268435456::BIGINT WHEN s // 2147483648 = e // 2147483648 THEN 2147483648::BIGINT WHEN s // 17179869184 = e // 17179869184 THEN 17179869184::BIGINT ELSE 0::BIGINT END);

CREATE OR REPLACE TEMP MACRO _sirius_cell(p,w) AS (CASE WHEN w=0 THEN 0::BIGINT ELSE p // w END);

CREATE OR REPLACE TEMP VIEW _sirius_bed_index AS
SELECT *, _sirius_width(chromStart, chromEnd) AS _width,
        _sirius_cell(chromStart, _sirius_width(chromStart, chromEnd)) AS _cell
        FROM bed;

CREATE OR REPLACE TEMP VIEW _sirius_bed_ends AS
WITH candidates AS MATERIALIZED (
 SELECT p.chrom,p.pos,b.chromStart AS bs,b.chromEnd AS be
 FROM _sirius_bed_end_probes p JOIN _sirius_bed_index b
 ON p.chrom=b.chrom AND p._width=b._width AND p._cell=b._cell),
 covered AS MATERIALIZED (SELECT chrom,pos FROM candidates
 WHERE bs <= pos AND be > pos GROUP BY chrom,pos)
 SELECT p.chrom,p.pos FROM _sirius_bed_end_points p LEFT JOIN covered c ON p.chrom=c.chrom AND p.pos=c.pos
 WHERE c.pos IS NULL;

CREATE OR REPLACE TEMP VIEW _sirius_bed_start_points AS
SELECT chrom,chromStart AS pos FROM bed GROUP BY chrom,chromStart;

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

CREATE OR REPLACE TEMP VIEW _sirius_bed_starts AS
WITH candidates AS MATERIALIZED (
 SELECT p.chrom,p.pos,b.chromStart AS bs,b.chromEnd AS be
 FROM _sirius_bed_start_probes p JOIN _sirius_bed_index b
 ON p.chrom=b.chrom AND p._width=b._width AND p._cell=b._cell),
 covered AS MATERIALIZED (SELECT chrom,pos FROM candidates
 WHERE bs < pos AND be >= pos GROUP BY chrom,pos)
 SELECT p.chrom,p.pos FROM _sirius_bed_start_points p LEFT JOIN covered c ON p.chrom=c.chrom AND p.pos=c.pos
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

SET gpu_execution=true;
.output "@OUTPUT@/peaks.stage.tsv"
.print "chrom	start0	end0"
SELECT chrom,chromStart AS start0,chromEnd AS end0 FROM _sirius_bed_merged;
.output /dev/null
SET gpu_execution=false;
COPY (SELECT *,true AS _present FROM (SELECT *,chrom||':'||start0::VARCHAR||':'||end0::VARCHAR AS peak_id FROM read_csv('@OUTPUT@/peaks.stage.tsv',delim='	',header=true,quote='',escape='',nullstr='\N',columns={'chrom':'VARCHAR','start0':'BIGINT','end0':'BIGINT'})) data UNION ALL SELECT '__workflow_empty_guard'::VARCHAR,0::BIGINT,1::BIGINT,''::VARCHAR,false) TO '@OUTPUT@/peaks.parquet' (FORMAT PARQUET);
CREATE OR REPLACE TEMP VIEW peaks AS SELECT * EXCLUDE (_present) FROM read_parquet('@OUTPUT@/peaks.parquet') WHERE _present;
SET gpu_execution=true;
.output "@OUTPUT@/alignment_summary_part_0.stage.tsv"
.print "record_type	peak_id	sample_id	alignment_count"
WITH p AS MATERIALIZED (
        SELECT peak_id,chrom,start0,end0,_width,
               CASE WHEN _width=0 THEN 0::BIGINT ELSE start0//_width END AS _cell
        FROM (SELECT peak_id,chrom,start0,end0,CASE WHEN start0//128=(end0-1)//128 THEN 128::BIGINT WHEN start0//1024=(end0-1)//1024 THEN 1024::BIGINT WHEN start0//8192=(end0-1)//8192 THEN 8192::BIGINT WHEN start0//65536=(end0-1)//65536 THEN 65536::BIGINT WHEN start0//524288=(end0-1)//524288 THEN 524288::BIGINT WHEN start0//4194304=(end0-1)//4194304 THEN 4194304::BIGINT WHEN start0//33554432=(end0-1)//33554432 THEN 33554432::BIGINT WHEN start0//268435456=(end0-1)//268435456 THEN 268435456::BIGINT WHEN start0//2147483648=(end0-1)//2147483648 THEN 2147483648::BIGINT ELSE 0::BIGINT END AS _width FROM peaks) pi),
        a AS MATERIALIZED (
        SELECT sample_id,chrom,start0,end0,alignment_id,_width,
               CASE WHEN _width=0 THEN 0::BIGINT ELSE start0//_width END AS _cell
        FROM (SELECT sample_id,chrom,start0,end0,length(alignment_id) AS alignment_id,
                     CASE WHEN start0//128=(end0-1)//128 THEN 128::BIGINT WHEN start0//1024=(end0-1)//1024 THEN 1024::BIGINT WHEN start0//8192=(end0-1)//8192 THEN 8192::BIGINT WHEN start0//65536=(end0-1)//65536 THEN 65536::BIGINT WHEN start0//524288=(end0-1)//524288 THEN 524288::BIGINT WHEN start0//4194304=(end0-1)//4194304 THEN 4194304::BIGINT WHEN start0//33554432=(end0-1)//33554432 THEN 33554432::BIGINT WHEN start0//268435456=(end0-1)//268435456 THEN 268435456::BIGINT WHEN start0//2147483648=(end0-1)//2147483648 THEN 2147483648::BIGINT ELSE 0::BIGINT END AS _width FROM (SELECT * FROM filtered_alignments WHERE sample_id='k562_r1')) ai),
        partial_hits AS (SELECT p.peak_id,a.sample_id,count(*)::BIGINT AS alignment_count
            FROM p JOIN a ON p.chrom=a.chrom AND a._width=128 AND a._cell=p.start0//128
            WHERE a.start0<=p.start0 AND a.end0>p.start0
            GROUP BY p.peak_id,a.sample_id UNION ALL SELECT p.peak_id,a.sample_id,count(*)::BIGINT AS alignment_count
            FROM a JOIN p ON a.chrom=p.chrom AND p._width=128 AND p._cell=a.start0//128
            WHERE p.start0<a.start0 AND p.end0>a.start0
            GROUP BY p.peak_id,a.sample_id UNION ALL SELECT p.peak_id,a.sample_id,count(*)::BIGINT AS alignment_count
            FROM p JOIN a ON p.chrom=a.chrom AND a._width=1024 AND a._cell=p.start0//1024
            WHERE a.start0<=p.start0 AND a.end0>p.start0
            GROUP BY p.peak_id,a.sample_id UNION ALL SELECT p.peak_id,a.sample_id,count(*)::BIGINT AS alignment_count
            FROM a JOIN p ON a.chrom=p.chrom AND p._width=1024 AND p._cell=a.start0//1024
            WHERE p.start0<a.start0 AND p.end0>a.start0
            GROUP BY p.peak_id,a.sample_id UNION ALL SELECT p.peak_id,a.sample_id,count(*)::BIGINT AS alignment_count
            FROM p JOIN a ON p.chrom=a.chrom AND a._width=8192 AND a._cell=p.start0//8192
            WHERE a.start0<=p.start0 AND a.end0>p.start0
            GROUP BY p.peak_id,a.sample_id UNION ALL SELECT p.peak_id,a.sample_id,count(*)::BIGINT AS alignment_count
            FROM a JOIN p ON a.chrom=p.chrom AND p._width=8192 AND p._cell=a.start0//8192
            WHERE p.start0<a.start0 AND p.end0>a.start0
            GROUP BY p.peak_id,a.sample_id UNION ALL SELECT p.peak_id,a.sample_id,count(*)::BIGINT AS alignment_count
            FROM p JOIN a ON p.chrom=a.chrom AND a._width=65536 AND a._cell=p.start0//65536
            WHERE a.start0<=p.start0 AND a.end0>p.start0
            GROUP BY p.peak_id,a.sample_id UNION ALL SELECT p.peak_id,a.sample_id,count(*)::BIGINT AS alignment_count
            FROM a JOIN p ON a.chrom=p.chrom AND p._width=65536 AND p._cell=a.start0//65536
            WHERE p.start0<a.start0 AND p.end0>a.start0
            GROUP BY p.peak_id,a.sample_id UNION ALL SELECT p.peak_id,a.sample_id,count(*)::BIGINT AS alignment_count
            FROM p JOIN a ON p.chrom=a.chrom AND a._width=524288 AND a._cell=p.start0//524288
            WHERE a.start0<=p.start0 AND a.end0>p.start0
            GROUP BY p.peak_id,a.sample_id UNION ALL SELECT p.peak_id,a.sample_id,count(*)::BIGINT AS alignment_count
            FROM a JOIN p ON a.chrom=p.chrom AND p._width=524288 AND p._cell=a.start0//524288
            WHERE p.start0<a.start0 AND p.end0>a.start0
            GROUP BY p.peak_id,a.sample_id UNION ALL SELECT p.peak_id,a.sample_id,count(*)::BIGINT AS alignment_count
            FROM p JOIN a ON p.chrom=a.chrom AND a._width=4194304 AND a._cell=p.start0//4194304
            WHERE a.start0<=p.start0 AND a.end0>p.start0
            GROUP BY p.peak_id,a.sample_id UNION ALL SELECT p.peak_id,a.sample_id,count(*)::BIGINT AS alignment_count
            FROM a JOIN p ON a.chrom=p.chrom AND p._width=4194304 AND p._cell=a.start0//4194304
            WHERE p.start0<a.start0 AND p.end0>a.start0
            GROUP BY p.peak_id,a.sample_id UNION ALL SELECT p.peak_id,a.sample_id,count(*)::BIGINT AS alignment_count
            FROM p JOIN a ON p.chrom=a.chrom AND a._width=33554432 AND a._cell=p.start0//33554432
            WHERE a.start0<=p.start0 AND a.end0>p.start0
            GROUP BY p.peak_id,a.sample_id UNION ALL SELECT p.peak_id,a.sample_id,count(*)::BIGINT AS alignment_count
            FROM a JOIN p ON a.chrom=p.chrom AND p._width=33554432 AND p._cell=a.start0//33554432
            WHERE p.start0<a.start0 AND p.end0>a.start0
            GROUP BY p.peak_id,a.sample_id UNION ALL SELECT p.peak_id,a.sample_id,count(*)::BIGINT AS alignment_count
            FROM p JOIN a ON p.chrom=a.chrom AND a._width=268435456 AND a._cell=p.start0//268435456
            WHERE a.start0<=p.start0 AND a.end0>p.start0
            GROUP BY p.peak_id,a.sample_id UNION ALL SELECT p.peak_id,a.sample_id,count(*)::BIGINT AS alignment_count
            FROM a JOIN p ON a.chrom=p.chrom AND p._width=268435456 AND p._cell=a.start0//268435456
            WHERE p.start0<a.start0 AND p.end0>a.start0
            GROUP BY p.peak_id,a.sample_id UNION ALL SELECT p.peak_id,a.sample_id,count(*)::BIGINT AS alignment_count
            FROM p JOIN a ON p.chrom=a.chrom AND a._width=2147483648 AND a._cell=p.start0//2147483648
            WHERE a.start0<=p.start0 AND a.end0>p.start0
            GROUP BY p.peak_id,a.sample_id UNION ALL SELECT p.peak_id,a.sample_id,count(*)::BIGINT AS alignment_count
            FROM a JOIN p ON a.chrom=p.chrom AND p._width=2147483648 AND p._cell=a.start0//2147483648
            WHERE p.start0<a.start0 AND p.end0>a.start0
            GROUP BY p.peak_id,a.sample_id UNION ALL SELECT p.peak_id,a.sample_id,count(*)::BIGINT AS alignment_count
            FROM p JOIN a ON p.chrom=a.chrom AND a._width=0 AND a._cell=0::BIGINT
            WHERE a.start0<=p.start0 AND a.end0>p.start0
            GROUP BY p.peak_id,a.sample_id UNION ALL SELECT p.peak_id,a.sample_id,count(*)::BIGINT AS alignment_count
            FROM a JOIN p ON a.chrom=p.chrom AND p._width=0 AND p._cell=0::BIGINT
            WHERE p.start0<a.start0 AND p.end0>a.start0
            GROUP BY p.peak_id,a.sample_id),
        hit_counts AS (SELECT peak_id,sample_id,sum(alignment_count)::BIGINT AS alignment_count
                      FROM partial_hits GROUP BY peak_id,sample_id),
        library_counts AS (SELECT sample_id,count(alignment_id)::BIGINT AS retained_alignment_count
                           FROM a GROUP BY sample_id)
        SELECT 0::BIGINT AS record_type,peak_id,sample_id,alignment_count FROM hit_counts
        UNION ALL
        SELECT 1::BIGINT,''::VARCHAR,s.sample_id,
               coalesce(l.retained_alignment_count,0)::BIGINT
        FROM samples s LEFT JOIN library_counts l USING(sample_id);
.output /dev/null
SET gpu_execution=false;
COPY (SELECT *,true AS _present FROM (SELECT * FROM read_csv('@OUTPUT@/alignment_summary_part_0.stage.tsv',delim='	',header=true,quote='',escape='',nullstr='\N',columns={'record_type':'BIGINT','peak_id':'VARCHAR','sample_id':'VARCHAR','alignment_count':'BIGINT'})) data UNION ALL SELECT 0::BIGINT,''::VARCHAR,''::VARCHAR,0::BIGINT,false) TO '@OUTPUT@/alignment_summary_part_0.parquet' (FORMAT PARQUET);
CREATE OR REPLACE TEMP VIEW alignment_summary_part_0 AS SELECT * EXCLUDE (_present) FROM read_parquet('@OUTPUT@/alignment_summary_part_0.parquet') WHERE _present;
SET gpu_execution=true;
.output "@OUTPUT@/alignment_summary_part_1.stage.tsv"
.print "record_type	peak_id	sample_id	alignment_count"
WITH p AS MATERIALIZED (
        SELECT peak_id,chrom,start0,end0,_width,
               CASE WHEN _width=0 THEN 0::BIGINT ELSE start0//_width END AS _cell
        FROM (SELECT peak_id,chrom,start0,end0,CASE WHEN start0//128=(end0-1)//128 THEN 128::BIGINT WHEN start0//1024=(end0-1)//1024 THEN 1024::BIGINT WHEN start0//8192=(end0-1)//8192 THEN 8192::BIGINT WHEN start0//65536=(end0-1)//65536 THEN 65536::BIGINT WHEN start0//524288=(end0-1)//524288 THEN 524288::BIGINT WHEN start0//4194304=(end0-1)//4194304 THEN 4194304::BIGINT WHEN start0//33554432=(end0-1)//33554432 THEN 33554432::BIGINT WHEN start0//268435456=(end0-1)//268435456 THEN 268435456::BIGINT WHEN start0//2147483648=(end0-1)//2147483648 THEN 2147483648::BIGINT ELSE 0::BIGINT END AS _width FROM peaks) pi),
        a AS MATERIALIZED (
        SELECT sample_id,chrom,start0,end0,alignment_id,_width,
               CASE WHEN _width=0 THEN 0::BIGINT ELSE start0//_width END AS _cell
        FROM (SELECT sample_id,chrom,start0,end0,length(alignment_id) AS alignment_id,
                     CASE WHEN start0//128=(end0-1)//128 THEN 128::BIGINT WHEN start0//1024=(end0-1)//1024 THEN 1024::BIGINT WHEN start0//8192=(end0-1)//8192 THEN 8192::BIGINT WHEN start0//65536=(end0-1)//65536 THEN 65536::BIGINT WHEN start0//524288=(end0-1)//524288 THEN 524288::BIGINT WHEN start0//4194304=(end0-1)//4194304 THEN 4194304::BIGINT WHEN start0//33554432=(end0-1)//33554432 THEN 33554432::BIGINT WHEN start0//268435456=(end0-1)//268435456 THEN 268435456::BIGINT WHEN start0//2147483648=(end0-1)//2147483648 THEN 2147483648::BIGINT ELSE 0::BIGINT END AS _width FROM (SELECT * FROM filtered_alignments WHERE sample_id='k562_r2')) ai),
        partial_hits AS (SELECT p.peak_id,a.sample_id,count(*)::BIGINT AS alignment_count
            FROM p JOIN a ON p.chrom=a.chrom AND a._width=128 AND a._cell=p.start0//128
            WHERE a.start0<=p.start0 AND a.end0>p.start0
            GROUP BY p.peak_id,a.sample_id UNION ALL SELECT p.peak_id,a.sample_id,count(*)::BIGINT AS alignment_count
            FROM a JOIN p ON a.chrom=p.chrom AND p._width=128 AND p._cell=a.start0//128
            WHERE p.start0<a.start0 AND p.end0>a.start0
            GROUP BY p.peak_id,a.sample_id UNION ALL SELECT p.peak_id,a.sample_id,count(*)::BIGINT AS alignment_count
            FROM p JOIN a ON p.chrom=a.chrom AND a._width=1024 AND a._cell=p.start0//1024
            WHERE a.start0<=p.start0 AND a.end0>p.start0
            GROUP BY p.peak_id,a.sample_id UNION ALL SELECT p.peak_id,a.sample_id,count(*)::BIGINT AS alignment_count
            FROM a JOIN p ON a.chrom=p.chrom AND p._width=1024 AND p._cell=a.start0//1024
            WHERE p.start0<a.start0 AND p.end0>a.start0
            GROUP BY p.peak_id,a.sample_id UNION ALL SELECT p.peak_id,a.sample_id,count(*)::BIGINT AS alignment_count
            FROM p JOIN a ON p.chrom=a.chrom AND a._width=8192 AND a._cell=p.start0//8192
            WHERE a.start0<=p.start0 AND a.end0>p.start0
            GROUP BY p.peak_id,a.sample_id UNION ALL SELECT p.peak_id,a.sample_id,count(*)::BIGINT AS alignment_count
            FROM a JOIN p ON a.chrom=p.chrom AND p._width=8192 AND p._cell=a.start0//8192
            WHERE p.start0<a.start0 AND p.end0>a.start0
            GROUP BY p.peak_id,a.sample_id UNION ALL SELECT p.peak_id,a.sample_id,count(*)::BIGINT AS alignment_count
            FROM p JOIN a ON p.chrom=a.chrom AND a._width=65536 AND a._cell=p.start0//65536
            WHERE a.start0<=p.start0 AND a.end0>p.start0
            GROUP BY p.peak_id,a.sample_id UNION ALL SELECT p.peak_id,a.sample_id,count(*)::BIGINT AS alignment_count
            FROM a JOIN p ON a.chrom=p.chrom AND p._width=65536 AND p._cell=a.start0//65536
            WHERE p.start0<a.start0 AND p.end0>a.start0
            GROUP BY p.peak_id,a.sample_id UNION ALL SELECT p.peak_id,a.sample_id,count(*)::BIGINT AS alignment_count
            FROM p JOIN a ON p.chrom=a.chrom AND a._width=524288 AND a._cell=p.start0//524288
            WHERE a.start0<=p.start0 AND a.end0>p.start0
            GROUP BY p.peak_id,a.sample_id UNION ALL SELECT p.peak_id,a.sample_id,count(*)::BIGINT AS alignment_count
            FROM a JOIN p ON a.chrom=p.chrom AND p._width=524288 AND p._cell=a.start0//524288
            WHERE p.start0<a.start0 AND p.end0>a.start0
            GROUP BY p.peak_id,a.sample_id UNION ALL SELECT p.peak_id,a.sample_id,count(*)::BIGINT AS alignment_count
            FROM p JOIN a ON p.chrom=a.chrom AND a._width=4194304 AND a._cell=p.start0//4194304
            WHERE a.start0<=p.start0 AND a.end0>p.start0
            GROUP BY p.peak_id,a.sample_id UNION ALL SELECT p.peak_id,a.sample_id,count(*)::BIGINT AS alignment_count
            FROM a JOIN p ON a.chrom=p.chrom AND p._width=4194304 AND p._cell=a.start0//4194304
            WHERE p.start0<a.start0 AND p.end0>a.start0
            GROUP BY p.peak_id,a.sample_id UNION ALL SELECT p.peak_id,a.sample_id,count(*)::BIGINT AS alignment_count
            FROM p JOIN a ON p.chrom=a.chrom AND a._width=33554432 AND a._cell=p.start0//33554432
            WHERE a.start0<=p.start0 AND a.end0>p.start0
            GROUP BY p.peak_id,a.sample_id UNION ALL SELECT p.peak_id,a.sample_id,count(*)::BIGINT AS alignment_count
            FROM a JOIN p ON a.chrom=p.chrom AND p._width=33554432 AND p._cell=a.start0//33554432
            WHERE p.start0<a.start0 AND p.end0>a.start0
            GROUP BY p.peak_id,a.sample_id UNION ALL SELECT p.peak_id,a.sample_id,count(*)::BIGINT AS alignment_count
            FROM p JOIN a ON p.chrom=a.chrom AND a._width=268435456 AND a._cell=p.start0//268435456
            WHERE a.start0<=p.start0 AND a.end0>p.start0
            GROUP BY p.peak_id,a.sample_id UNION ALL SELECT p.peak_id,a.sample_id,count(*)::BIGINT AS alignment_count
            FROM a JOIN p ON a.chrom=p.chrom AND p._width=268435456 AND p._cell=a.start0//268435456
            WHERE p.start0<a.start0 AND p.end0>a.start0
            GROUP BY p.peak_id,a.sample_id UNION ALL SELECT p.peak_id,a.sample_id,count(*)::BIGINT AS alignment_count
            FROM p JOIN a ON p.chrom=a.chrom AND a._width=2147483648 AND a._cell=p.start0//2147483648
            WHERE a.start0<=p.start0 AND a.end0>p.start0
            GROUP BY p.peak_id,a.sample_id UNION ALL SELECT p.peak_id,a.sample_id,count(*)::BIGINT AS alignment_count
            FROM a JOIN p ON a.chrom=p.chrom AND p._width=2147483648 AND p._cell=a.start0//2147483648
            WHERE p.start0<a.start0 AND p.end0>a.start0
            GROUP BY p.peak_id,a.sample_id UNION ALL SELECT p.peak_id,a.sample_id,count(*)::BIGINT AS alignment_count
            FROM p JOIN a ON p.chrom=a.chrom AND a._width=0 AND a._cell=0::BIGINT
            WHERE a.start0<=p.start0 AND a.end0>p.start0
            GROUP BY p.peak_id,a.sample_id UNION ALL SELECT p.peak_id,a.sample_id,count(*)::BIGINT AS alignment_count
            FROM a JOIN p ON a.chrom=p.chrom AND p._width=0 AND p._cell=0::BIGINT
            WHERE p.start0<a.start0 AND p.end0>a.start0
            GROUP BY p.peak_id,a.sample_id),
        hit_counts AS (SELECT peak_id,sample_id,sum(alignment_count)::BIGINT AS alignment_count
                      FROM partial_hits GROUP BY peak_id,sample_id),
        library_counts AS (SELECT sample_id,count(alignment_id)::BIGINT AS retained_alignment_count
                           FROM a GROUP BY sample_id)
        SELECT 0::BIGINT AS record_type,peak_id,sample_id,alignment_count FROM hit_counts
        UNION ALL
        SELECT 1::BIGINT,''::VARCHAR,s.sample_id,
               coalesce(l.retained_alignment_count,0)::BIGINT
        FROM samples s LEFT JOIN library_counts l USING(sample_id);
.output /dev/null
SET gpu_execution=false;
COPY (SELECT *,true AS _present FROM (SELECT * FROM read_csv('@OUTPUT@/alignment_summary_part_1.stage.tsv',delim='	',header=true,quote='',escape='',nullstr='\N',columns={'record_type':'BIGINT','peak_id':'VARCHAR','sample_id':'VARCHAR','alignment_count':'BIGINT'})) data UNION ALL SELECT 0::BIGINT,''::VARCHAR,''::VARCHAR,0::BIGINT,false) TO '@OUTPUT@/alignment_summary_part_1.parquet' (FORMAT PARQUET);
CREATE OR REPLACE TEMP VIEW alignment_summary_part_1 AS SELECT * EXCLUDE (_present) FROM read_parquet('@OUTPUT@/alignment_summary_part_1.parquet') WHERE _present;
SET gpu_execution=true;
.output "@OUTPUT@/alignment_summary_part_2.stage.tsv"
.print "record_type	peak_id	sample_id	alignment_count"
WITH p AS MATERIALIZED (
        SELECT peak_id,chrom,start0,end0,_width,
               CASE WHEN _width=0 THEN 0::BIGINT ELSE start0//_width END AS _cell
        FROM (SELECT peak_id,chrom,start0,end0,CASE WHEN start0//128=(end0-1)//128 THEN 128::BIGINT WHEN start0//1024=(end0-1)//1024 THEN 1024::BIGINT WHEN start0//8192=(end0-1)//8192 THEN 8192::BIGINT WHEN start0//65536=(end0-1)//65536 THEN 65536::BIGINT WHEN start0//524288=(end0-1)//524288 THEN 524288::BIGINT WHEN start0//4194304=(end0-1)//4194304 THEN 4194304::BIGINT WHEN start0//33554432=(end0-1)//33554432 THEN 33554432::BIGINT WHEN start0//268435456=(end0-1)//268435456 THEN 268435456::BIGINT WHEN start0//2147483648=(end0-1)//2147483648 THEN 2147483648::BIGINT ELSE 0::BIGINT END AS _width FROM peaks) pi),
        a AS MATERIALIZED (
        SELECT sample_id,chrom,start0,end0,alignment_id,_width,
               CASE WHEN _width=0 THEN 0::BIGINT ELSE start0//_width END AS _cell
        FROM (SELECT sample_id,chrom,start0,end0,length(alignment_id) AS alignment_id,
                     CASE WHEN start0//128=(end0-1)//128 THEN 128::BIGINT WHEN start0//1024=(end0-1)//1024 THEN 1024::BIGINT WHEN start0//8192=(end0-1)//8192 THEN 8192::BIGINT WHEN start0//65536=(end0-1)//65536 THEN 65536::BIGINT WHEN start0//524288=(end0-1)//524288 THEN 524288::BIGINT WHEN start0//4194304=(end0-1)//4194304 THEN 4194304::BIGINT WHEN start0//33554432=(end0-1)//33554432 THEN 33554432::BIGINT WHEN start0//268435456=(end0-1)//268435456 THEN 268435456::BIGINT WHEN start0//2147483648=(end0-1)//2147483648 THEN 2147483648::BIGINT ELSE 0::BIGINT END AS _width FROM (SELECT * FROM filtered_alignments WHERE sample_id='k562_r3')) ai),
        partial_hits AS (SELECT p.peak_id,a.sample_id,count(*)::BIGINT AS alignment_count
            FROM p JOIN a ON p.chrom=a.chrom AND a._width=128 AND a._cell=p.start0//128
            WHERE a.start0<=p.start0 AND a.end0>p.start0
            GROUP BY p.peak_id,a.sample_id UNION ALL SELECT p.peak_id,a.sample_id,count(*)::BIGINT AS alignment_count
            FROM a JOIN p ON a.chrom=p.chrom AND p._width=128 AND p._cell=a.start0//128
            WHERE p.start0<a.start0 AND p.end0>a.start0
            GROUP BY p.peak_id,a.sample_id UNION ALL SELECT p.peak_id,a.sample_id,count(*)::BIGINT AS alignment_count
            FROM p JOIN a ON p.chrom=a.chrom AND a._width=1024 AND a._cell=p.start0//1024
            WHERE a.start0<=p.start0 AND a.end0>p.start0
            GROUP BY p.peak_id,a.sample_id UNION ALL SELECT p.peak_id,a.sample_id,count(*)::BIGINT AS alignment_count
            FROM a JOIN p ON a.chrom=p.chrom AND p._width=1024 AND p._cell=a.start0//1024
            WHERE p.start0<a.start0 AND p.end0>a.start0
            GROUP BY p.peak_id,a.sample_id UNION ALL SELECT p.peak_id,a.sample_id,count(*)::BIGINT AS alignment_count
            FROM p JOIN a ON p.chrom=a.chrom AND a._width=8192 AND a._cell=p.start0//8192
            WHERE a.start0<=p.start0 AND a.end0>p.start0
            GROUP BY p.peak_id,a.sample_id UNION ALL SELECT p.peak_id,a.sample_id,count(*)::BIGINT AS alignment_count
            FROM a JOIN p ON a.chrom=p.chrom AND p._width=8192 AND p._cell=a.start0//8192
            WHERE p.start0<a.start0 AND p.end0>a.start0
            GROUP BY p.peak_id,a.sample_id UNION ALL SELECT p.peak_id,a.sample_id,count(*)::BIGINT AS alignment_count
            FROM p JOIN a ON p.chrom=a.chrom AND a._width=65536 AND a._cell=p.start0//65536
            WHERE a.start0<=p.start0 AND a.end0>p.start0
            GROUP BY p.peak_id,a.sample_id UNION ALL SELECT p.peak_id,a.sample_id,count(*)::BIGINT AS alignment_count
            FROM a JOIN p ON a.chrom=p.chrom AND p._width=65536 AND p._cell=a.start0//65536
            WHERE p.start0<a.start0 AND p.end0>a.start0
            GROUP BY p.peak_id,a.sample_id UNION ALL SELECT p.peak_id,a.sample_id,count(*)::BIGINT AS alignment_count
            FROM p JOIN a ON p.chrom=a.chrom AND a._width=524288 AND a._cell=p.start0//524288
            WHERE a.start0<=p.start0 AND a.end0>p.start0
            GROUP BY p.peak_id,a.sample_id UNION ALL SELECT p.peak_id,a.sample_id,count(*)::BIGINT AS alignment_count
            FROM a JOIN p ON a.chrom=p.chrom AND p._width=524288 AND p._cell=a.start0//524288
            WHERE p.start0<a.start0 AND p.end0>a.start0
            GROUP BY p.peak_id,a.sample_id UNION ALL SELECT p.peak_id,a.sample_id,count(*)::BIGINT AS alignment_count
            FROM p JOIN a ON p.chrom=a.chrom AND a._width=4194304 AND a._cell=p.start0//4194304
            WHERE a.start0<=p.start0 AND a.end0>p.start0
            GROUP BY p.peak_id,a.sample_id UNION ALL SELECT p.peak_id,a.sample_id,count(*)::BIGINT AS alignment_count
            FROM a JOIN p ON a.chrom=p.chrom AND p._width=4194304 AND p._cell=a.start0//4194304
            WHERE p.start0<a.start0 AND p.end0>a.start0
            GROUP BY p.peak_id,a.sample_id UNION ALL SELECT p.peak_id,a.sample_id,count(*)::BIGINT AS alignment_count
            FROM p JOIN a ON p.chrom=a.chrom AND a._width=33554432 AND a._cell=p.start0//33554432
            WHERE a.start0<=p.start0 AND a.end0>p.start0
            GROUP BY p.peak_id,a.sample_id UNION ALL SELECT p.peak_id,a.sample_id,count(*)::BIGINT AS alignment_count
            FROM a JOIN p ON a.chrom=p.chrom AND p._width=33554432 AND p._cell=a.start0//33554432
            WHERE p.start0<a.start0 AND p.end0>a.start0
            GROUP BY p.peak_id,a.sample_id UNION ALL SELECT p.peak_id,a.sample_id,count(*)::BIGINT AS alignment_count
            FROM p JOIN a ON p.chrom=a.chrom AND a._width=268435456 AND a._cell=p.start0//268435456
            WHERE a.start0<=p.start0 AND a.end0>p.start0
            GROUP BY p.peak_id,a.sample_id UNION ALL SELECT p.peak_id,a.sample_id,count(*)::BIGINT AS alignment_count
            FROM a JOIN p ON a.chrom=p.chrom AND p._width=268435456 AND p._cell=a.start0//268435456
            WHERE p.start0<a.start0 AND p.end0>a.start0
            GROUP BY p.peak_id,a.sample_id UNION ALL SELECT p.peak_id,a.sample_id,count(*)::BIGINT AS alignment_count
            FROM p JOIN a ON p.chrom=a.chrom AND a._width=2147483648 AND a._cell=p.start0//2147483648
            WHERE a.start0<=p.start0 AND a.end0>p.start0
            GROUP BY p.peak_id,a.sample_id UNION ALL SELECT p.peak_id,a.sample_id,count(*)::BIGINT AS alignment_count
            FROM a JOIN p ON a.chrom=p.chrom AND p._width=2147483648 AND p._cell=a.start0//2147483648
            WHERE p.start0<a.start0 AND p.end0>a.start0
            GROUP BY p.peak_id,a.sample_id UNION ALL SELECT p.peak_id,a.sample_id,count(*)::BIGINT AS alignment_count
            FROM p JOIN a ON p.chrom=a.chrom AND a._width=0 AND a._cell=0::BIGINT
            WHERE a.start0<=p.start0 AND a.end0>p.start0
            GROUP BY p.peak_id,a.sample_id UNION ALL SELECT p.peak_id,a.sample_id,count(*)::BIGINT AS alignment_count
            FROM a JOIN p ON a.chrom=p.chrom AND p._width=0 AND p._cell=0::BIGINT
            WHERE p.start0<a.start0 AND p.end0>a.start0
            GROUP BY p.peak_id,a.sample_id),
        hit_counts AS (SELECT peak_id,sample_id,sum(alignment_count)::BIGINT AS alignment_count
                      FROM partial_hits GROUP BY peak_id,sample_id),
        library_counts AS (SELECT sample_id,count(alignment_id)::BIGINT AS retained_alignment_count
                           FROM a GROUP BY sample_id)
        SELECT 0::BIGINT AS record_type,peak_id,sample_id,alignment_count FROM hit_counts
        UNION ALL
        SELECT 1::BIGINT,''::VARCHAR,s.sample_id,
               coalesce(l.retained_alignment_count,0)::BIGINT
        FROM samples s LEFT JOIN library_counts l USING(sample_id);
.output /dev/null
SET gpu_execution=false;
COPY (SELECT *,true AS _present FROM (SELECT * FROM read_csv('@OUTPUT@/alignment_summary_part_2.stage.tsv',delim='	',header=true,quote='',escape='',nullstr='\N',columns={'record_type':'BIGINT','peak_id':'VARCHAR','sample_id':'VARCHAR','alignment_count':'BIGINT'})) data UNION ALL SELECT 0::BIGINT,''::VARCHAR,''::VARCHAR,0::BIGINT,false) TO '@OUTPUT@/alignment_summary_part_2.parquet' (FORMAT PARQUET);
CREATE OR REPLACE TEMP VIEW alignment_summary_part_2 AS SELECT * EXCLUDE (_present) FROM read_parquet('@OUTPUT@/alignment_summary_part_2.parquet') WHERE _present;
SET gpu_execution=true;
.output "@OUTPUT@/alignment_summary_part_3.stage.tsv"
.print "record_type	peak_id	sample_id	alignment_count"
WITH p AS MATERIALIZED (
        SELECT peak_id,chrom,start0,end0,_width,
               CASE WHEN _width=0 THEN 0::BIGINT ELSE start0//_width END AS _cell
        FROM (SELECT peak_id,chrom,start0,end0,CASE WHEN start0//128=(end0-1)//128 THEN 128::BIGINT WHEN start0//1024=(end0-1)//1024 THEN 1024::BIGINT WHEN start0//8192=(end0-1)//8192 THEN 8192::BIGINT WHEN start0//65536=(end0-1)//65536 THEN 65536::BIGINT WHEN start0//524288=(end0-1)//524288 THEN 524288::BIGINT WHEN start0//4194304=(end0-1)//4194304 THEN 4194304::BIGINT WHEN start0//33554432=(end0-1)//33554432 THEN 33554432::BIGINT WHEN start0//268435456=(end0-1)//268435456 THEN 268435456::BIGINT WHEN start0//2147483648=(end0-1)//2147483648 THEN 2147483648::BIGINT ELSE 0::BIGINT END AS _width FROM peaks) pi),
        a AS MATERIALIZED (
        SELECT sample_id,chrom,start0,end0,alignment_id,_width,
               CASE WHEN _width=0 THEN 0::BIGINT ELSE start0//_width END AS _cell
        FROM (SELECT sample_id,chrom,start0,end0,length(alignment_id) AS alignment_id,
                     CASE WHEN start0//128=(end0-1)//128 THEN 128::BIGINT WHEN start0//1024=(end0-1)//1024 THEN 1024::BIGINT WHEN start0//8192=(end0-1)//8192 THEN 8192::BIGINT WHEN start0//65536=(end0-1)//65536 THEN 65536::BIGINT WHEN start0//524288=(end0-1)//524288 THEN 524288::BIGINT WHEN start0//4194304=(end0-1)//4194304 THEN 4194304::BIGINT WHEN start0//33554432=(end0-1)//33554432 THEN 33554432::BIGINT WHEN start0//268435456=(end0-1)//268435456 THEN 268435456::BIGINT WHEN start0//2147483648=(end0-1)//2147483648 THEN 2147483648::BIGINT ELSE 0::BIGINT END AS _width FROM (SELECT * FROM filtered_alignments WHERE sample_id='hepg2_r1')) ai),
        partial_hits AS (SELECT p.peak_id,a.sample_id,count(*)::BIGINT AS alignment_count
            FROM p JOIN a ON p.chrom=a.chrom AND a._width=128 AND a._cell=p.start0//128
            WHERE a.start0<=p.start0 AND a.end0>p.start0
            GROUP BY p.peak_id,a.sample_id UNION ALL SELECT p.peak_id,a.sample_id,count(*)::BIGINT AS alignment_count
            FROM a JOIN p ON a.chrom=p.chrom AND p._width=128 AND p._cell=a.start0//128
            WHERE p.start0<a.start0 AND p.end0>a.start0
            GROUP BY p.peak_id,a.sample_id UNION ALL SELECT p.peak_id,a.sample_id,count(*)::BIGINT AS alignment_count
            FROM p JOIN a ON p.chrom=a.chrom AND a._width=1024 AND a._cell=p.start0//1024
            WHERE a.start0<=p.start0 AND a.end0>p.start0
            GROUP BY p.peak_id,a.sample_id UNION ALL SELECT p.peak_id,a.sample_id,count(*)::BIGINT AS alignment_count
            FROM a JOIN p ON a.chrom=p.chrom AND p._width=1024 AND p._cell=a.start0//1024
            WHERE p.start0<a.start0 AND p.end0>a.start0
            GROUP BY p.peak_id,a.sample_id UNION ALL SELECT p.peak_id,a.sample_id,count(*)::BIGINT AS alignment_count
            FROM p JOIN a ON p.chrom=a.chrom AND a._width=8192 AND a._cell=p.start0//8192
            WHERE a.start0<=p.start0 AND a.end0>p.start0
            GROUP BY p.peak_id,a.sample_id UNION ALL SELECT p.peak_id,a.sample_id,count(*)::BIGINT AS alignment_count
            FROM a JOIN p ON a.chrom=p.chrom AND p._width=8192 AND p._cell=a.start0//8192
            WHERE p.start0<a.start0 AND p.end0>a.start0
            GROUP BY p.peak_id,a.sample_id UNION ALL SELECT p.peak_id,a.sample_id,count(*)::BIGINT AS alignment_count
            FROM p JOIN a ON p.chrom=a.chrom AND a._width=65536 AND a._cell=p.start0//65536
            WHERE a.start0<=p.start0 AND a.end0>p.start0
            GROUP BY p.peak_id,a.sample_id UNION ALL SELECT p.peak_id,a.sample_id,count(*)::BIGINT AS alignment_count
            FROM a JOIN p ON a.chrom=p.chrom AND p._width=65536 AND p._cell=a.start0//65536
            WHERE p.start0<a.start0 AND p.end0>a.start0
            GROUP BY p.peak_id,a.sample_id UNION ALL SELECT p.peak_id,a.sample_id,count(*)::BIGINT AS alignment_count
            FROM p JOIN a ON p.chrom=a.chrom AND a._width=524288 AND a._cell=p.start0//524288
            WHERE a.start0<=p.start0 AND a.end0>p.start0
            GROUP BY p.peak_id,a.sample_id UNION ALL SELECT p.peak_id,a.sample_id,count(*)::BIGINT AS alignment_count
            FROM a JOIN p ON a.chrom=p.chrom AND p._width=524288 AND p._cell=a.start0//524288
            WHERE p.start0<a.start0 AND p.end0>a.start0
            GROUP BY p.peak_id,a.sample_id UNION ALL SELECT p.peak_id,a.sample_id,count(*)::BIGINT AS alignment_count
            FROM p JOIN a ON p.chrom=a.chrom AND a._width=4194304 AND a._cell=p.start0//4194304
            WHERE a.start0<=p.start0 AND a.end0>p.start0
            GROUP BY p.peak_id,a.sample_id UNION ALL SELECT p.peak_id,a.sample_id,count(*)::BIGINT AS alignment_count
            FROM a JOIN p ON a.chrom=p.chrom AND p._width=4194304 AND p._cell=a.start0//4194304
            WHERE p.start0<a.start0 AND p.end0>a.start0
            GROUP BY p.peak_id,a.sample_id UNION ALL SELECT p.peak_id,a.sample_id,count(*)::BIGINT AS alignment_count
            FROM p JOIN a ON p.chrom=a.chrom AND a._width=33554432 AND a._cell=p.start0//33554432
            WHERE a.start0<=p.start0 AND a.end0>p.start0
            GROUP BY p.peak_id,a.sample_id UNION ALL SELECT p.peak_id,a.sample_id,count(*)::BIGINT AS alignment_count
            FROM a JOIN p ON a.chrom=p.chrom AND p._width=33554432 AND p._cell=a.start0//33554432
            WHERE p.start0<a.start0 AND p.end0>a.start0
            GROUP BY p.peak_id,a.sample_id UNION ALL SELECT p.peak_id,a.sample_id,count(*)::BIGINT AS alignment_count
            FROM p JOIN a ON p.chrom=a.chrom AND a._width=268435456 AND a._cell=p.start0//268435456
            WHERE a.start0<=p.start0 AND a.end0>p.start0
            GROUP BY p.peak_id,a.sample_id UNION ALL SELECT p.peak_id,a.sample_id,count(*)::BIGINT AS alignment_count
            FROM a JOIN p ON a.chrom=p.chrom AND p._width=268435456 AND p._cell=a.start0//268435456
            WHERE p.start0<a.start0 AND p.end0>a.start0
            GROUP BY p.peak_id,a.sample_id UNION ALL SELECT p.peak_id,a.sample_id,count(*)::BIGINT AS alignment_count
            FROM p JOIN a ON p.chrom=a.chrom AND a._width=2147483648 AND a._cell=p.start0//2147483648
            WHERE a.start0<=p.start0 AND a.end0>p.start0
            GROUP BY p.peak_id,a.sample_id UNION ALL SELECT p.peak_id,a.sample_id,count(*)::BIGINT AS alignment_count
            FROM a JOIN p ON a.chrom=p.chrom AND p._width=2147483648 AND p._cell=a.start0//2147483648
            WHERE p.start0<a.start0 AND p.end0>a.start0
            GROUP BY p.peak_id,a.sample_id UNION ALL SELECT p.peak_id,a.sample_id,count(*)::BIGINT AS alignment_count
            FROM p JOIN a ON p.chrom=a.chrom AND a._width=0 AND a._cell=0::BIGINT
            WHERE a.start0<=p.start0 AND a.end0>p.start0
            GROUP BY p.peak_id,a.sample_id UNION ALL SELECT p.peak_id,a.sample_id,count(*)::BIGINT AS alignment_count
            FROM a JOIN p ON a.chrom=p.chrom AND p._width=0 AND p._cell=0::BIGINT
            WHERE p.start0<a.start0 AND p.end0>a.start0
            GROUP BY p.peak_id,a.sample_id),
        hit_counts AS (SELECT peak_id,sample_id,sum(alignment_count)::BIGINT AS alignment_count
                      FROM partial_hits GROUP BY peak_id,sample_id),
        library_counts AS (SELECT sample_id,count(alignment_id)::BIGINT AS retained_alignment_count
                           FROM a GROUP BY sample_id)
        SELECT 0::BIGINT AS record_type,peak_id,sample_id,alignment_count FROM hit_counts
        UNION ALL
        SELECT 1::BIGINT,''::VARCHAR,s.sample_id,
               coalesce(l.retained_alignment_count,0)::BIGINT
        FROM samples s LEFT JOIN library_counts l USING(sample_id);
.output /dev/null
SET gpu_execution=false;
COPY (SELECT *,true AS _present FROM (SELECT * FROM read_csv('@OUTPUT@/alignment_summary_part_3.stage.tsv',delim='	',header=true,quote='',escape='',nullstr='\N',columns={'record_type':'BIGINT','peak_id':'VARCHAR','sample_id':'VARCHAR','alignment_count':'BIGINT'})) data UNION ALL SELECT 0::BIGINT,''::VARCHAR,''::VARCHAR,0::BIGINT,false) TO '@OUTPUT@/alignment_summary_part_3.parquet' (FORMAT PARQUET);
CREATE OR REPLACE TEMP VIEW alignment_summary_part_3 AS SELECT * EXCLUDE (_present) FROM read_parquet('@OUTPUT@/alignment_summary_part_3.parquet') WHERE _present;
SET gpu_execution=true;
.output "@OUTPUT@/alignment_summary_part_4.stage.tsv"
.print "record_type	peak_id	sample_id	alignment_count"
WITH p AS MATERIALIZED (
        SELECT peak_id,chrom,start0,end0,_width,
               CASE WHEN _width=0 THEN 0::BIGINT ELSE start0//_width END AS _cell
        FROM (SELECT peak_id,chrom,start0,end0,CASE WHEN start0//128=(end0-1)//128 THEN 128::BIGINT WHEN start0//1024=(end0-1)//1024 THEN 1024::BIGINT WHEN start0//8192=(end0-1)//8192 THEN 8192::BIGINT WHEN start0//65536=(end0-1)//65536 THEN 65536::BIGINT WHEN start0//524288=(end0-1)//524288 THEN 524288::BIGINT WHEN start0//4194304=(end0-1)//4194304 THEN 4194304::BIGINT WHEN start0//33554432=(end0-1)//33554432 THEN 33554432::BIGINT WHEN start0//268435456=(end0-1)//268435456 THEN 268435456::BIGINT WHEN start0//2147483648=(end0-1)//2147483648 THEN 2147483648::BIGINT ELSE 0::BIGINT END AS _width FROM peaks) pi),
        a AS MATERIALIZED (
        SELECT sample_id,chrom,start0,end0,alignment_id,_width,
               CASE WHEN _width=0 THEN 0::BIGINT ELSE start0//_width END AS _cell
        FROM (SELECT sample_id,chrom,start0,end0,length(alignment_id) AS alignment_id,
                     CASE WHEN start0//128=(end0-1)//128 THEN 128::BIGINT WHEN start0//1024=(end0-1)//1024 THEN 1024::BIGINT WHEN start0//8192=(end0-1)//8192 THEN 8192::BIGINT WHEN start0//65536=(end0-1)//65536 THEN 65536::BIGINT WHEN start0//524288=(end0-1)//524288 THEN 524288::BIGINT WHEN start0//4194304=(end0-1)//4194304 THEN 4194304::BIGINT WHEN start0//33554432=(end0-1)//33554432 THEN 33554432::BIGINT WHEN start0//268435456=(end0-1)//268435456 THEN 268435456::BIGINT WHEN start0//2147483648=(end0-1)//2147483648 THEN 2147483648::BIGINT ELSE 0::BIGINT END AS _width FROM (SELECT * FROM filtered_alignments WHERE sample_id='hepg2_r2')) ai),
        partial_hits AS (SELECT p.peak_id,a.sample_id,count(*)::BIGINT AS alignment_count
            FROM p JOIN a ON p.chrom=a.chrom AND a._width=128 AND a._cell=p.start0//128
            WHERE a.start0<=p.start0 AND a.end0>p.start0
            GROUP BY p.peak_id,a.sample_id UNION ALL SELECT p.peak_id,a.sample_id,count(*)::BIGINT AS alignment_count
            FROM a JOIN p ON a.chrom=p.chrom AND p._width=128 AND p._cell=a.start0//128
            WHERE p.start0<a.start0 AND p.end0>a.start0
            GROUP BY p.peak_id,a.sample_id UNION ALL SELECT p.peak_id,a.sample_id,count(*)::BIGINT AS alignment_count
            FROM p JOIN a ON p.chrom=a.chrom AND a._width=1024 AND a._cell=p.start0//1024
            WHERE a.start0<=p.start0 AND a.end0>p.start0
            GROUP BY p.peak_id,a.sample_id UNION ALL SELECT p.peak_id,a.sample_id,count(*)::BIGINT AS alignment_count
            FROM a JOIN p ON a.chrom=p.chrom AND p._width=1024 AND p._cell=a.start0//1024
            WHERE p.start0<a.start0 AND p.end0>a.start0
            GROUP BY p.peak_id,a.sample_id UNION ALL SELECT p.peak_id,a.sample_id,count(*)::BIGINT AS alignment_count
            FROM p JOIN a ON p.chrom=a.chrom AND a._width=8192 AND a._cell=p.start0//8192
            WHERE a.start0<=p.start0 AND a.end0>p.start0
            GROUP BY p.peak_id,a.sample_id UNION ALL SELECT p.peak_id,a.sample_id,count(*)::BIGINT AS alignment_count
            FROM a JOIN p ON a.chrom=p.chrom AND p._width=8192 AND p._cell=a.start0//8192
            WHERE p.start0<a.start0 AND p.end0>a.start0
            GROUP BY p.peak_id,a.sample_id UNION ALL SELECT p.peak_id,a.sample_id,count(*)::BIGINT AS alignment_count
            FROM p JOIN a ON p.chrom=a.chrom AND a._width=65536 AND a._cell=p.start0//65536
            WHERE a.start0<=p.start0 AND a.end0>p.start0
            GROUP BY p.peak_id,a.sample_id UNION ALL SELECT p.peak_id,a.sample_id,count(*)::BIGINT AS alignment_count
            FROM a JOIN p ON a.chrom=p.chrom AND p._width=65536 AND p._cell=a.start0//65536
            WHERE p.start0<a.start0 AND p.end0>a.start0
            GROUP BY p.peak_id,a.sample_id UNION ALL SELECT p.peak_id,a.sample_id,count(*)::BIGINT AS alignment_count
            FROM p JOIN a ON p.chrom=a.chrom AND a._width=524288 AND a._cell=p.start0//524288
            WHERE a.start0<=p.start0 AND a.end0>p.start0
            GROUP BY p.peak_id,a.sample_id UNION ALL SELECT p.peak_id,a.sample_id,count(*)::BIGINT AS alignment_count
            FROM a JOIN p ON a.chrom=p.chrom AND p._width=524288 AND p._cell=a.start0//524288
            WHERE p.start0<a.start0 AND p.end0>a.start0
            GROUP BY p.peak_id,a.sample_id UNION ALL SELECT p.peak_id,a.sample_id,count(*)::BIGINT AS alignment_count
            FROM p JOIN a ON p.chrom=a.chrom AND a._width=4194304 AND a._cell=p.start0//4194304
            WHERE a.start0<=p.start0 AND a.end0>p.start0
            GROUP BY p.peak_id,a.sample_id UNION ALL SELECT p.peak_id,a.sample_id,count(*)::BIGINT AS alignment_count
            FROM a JOIN p ON a.chrom=p.chrom AND p._width=4194304 AND p._cell=a.start0//4194304
            WHERE p.start0<a.start0 AND p.end0>a.start0
            GROUP BY p.peak_id,a.sample_id UNION ALL SELECT p.peak_id,a.sample_id,count(*)::BIGINT AS alignment_count
            FROM p JOIN a ON p.chrom=a.chrom AND a._width=33554432 AND a._cell=p.start0//33554432
            WHERE a.start0<=p.start0 AND a.end0>p.start0
            GROUP BY p.peak_id,a.sample_id UNION ALL SELECT p.peak_id,a.sample_id,count(*)::BIGINT AS alignment_count
            FROM a JOIN p ON a.chrom=p.chrom AND p._width=33554432 AND p._cell=a.start0//33554432
            WHERE p.start0<a.start0 AND p.end0>a.start0
            GROUP BY p.peak_id,a.sample_id UNION ALL SELECT p.peak_id,a.sample_id,count(*)::BIGINT AS alignment_count
            FROM p JOIN a ON p.chrom=a.chrom AND a._width=268435456 AND a._cell=p.start0//268435456
            WHERE a.start0<=p.start0 AND a.end0>p.start0
            GROUP BY p.peak_id,a.sample_id UNION ALL SELECT p.peak_id,a.sample_id,count(*)::BIGINT AS alignment_count
            FROM a JOIN p ON a.chrom=p.chrom AND p._width=268435456 AND p._cell=a.start0//268435456
            WHERE p.start0<a.start0 AND p.end0>a.start0
            GROUP BY p.peak_id,a.sample_id UNION ALL SELECT p.peak_id,a.sample_id,count(*)::BIGINT AS alignment_count
            FROM p JOIN a ON p.chrom=a.chrom AND a._width=2147483648 AND a._cell=p.start0//2147483648
            WHERE a.start0<=p.start0 AND a.end0>p.start0
            GROUP BY p.peak_id,a.sample_id UNION ALL SELECT p.peak_id,a.sample_id,count(*)::BIGINT AS alignment_count
            FROM a JOIN p ON a.chrom=p.chrom AND p._width=2147483648 AND p._cell=a.start0//2147483648
            WHERE p.start0<a.start0 AND p.end0>a.start0
            GROUP BY p.peak_id,a.sample_id UNION ALL SELECT p.peak_id,a.sample_id,count(*)::BIGINT AS alignment_count
            FROM p JOIN a ON p.chrom=a.chrom AND a._width=0 AND a._cell=0::BIGINT
            WHERE a.start0<=p.start0 AND a.end0>p.start0
            GROUP BY p.peak_id,a.sample_id UNION ALL SELECT p.peak_id,a.sample_id,count(*)::BIGINT AS alignment_count
            FROM a JOIN p ON a.chrom=p.chrom AND p._width=0 AND p._cell=0::BIGINT
            WHERE p.start0<a.start0 AND p.end0>a.start0
            GROUP BY p.peak_id,a.sample_id),
        hit_counts AS (SELECT peak_id,sample_id,sum(alignment_count)::BIGINT AS alignment_count
                      FROM partial_hits GROUP BY peak_id,sample_id),
        library_counts AS (SELECT sample_id,count(alignment_id)::BIGINT AS retained_alignment_count
                           FROM a GROUP BY sample_id)
        SELECT 0::BIGINT AS record_type,peak_id,sample_id,alignment_count FROM hit_counts
        UNION ALL
        SELECT 1::BIGINT,''::VARCHAR,s.sample_id,
               coalesce(l.retained_alignment_count,0)::BIGINT
        FROM samples s LEFT JOIN library_counts l USING(sample_id);
.output /dev/null
SET gpu_execution=false;
COPY (SELECT *,true AS _present FROM (SELECT * FROM read_csv('@OUTPUT@/alignment_summary_part_4.stage.tsv',delim='	',header=true,quote='',escape='',nullstr='\N',columns={'record_type':'BIGINT','peak_id':'VARCHAR','sample_id':'VARCHAR','alignment_count':'BIGINT'})) data UNION ALL SELECT 0::BIGINT,''::VARCHAR,''::VARCHAR,0::BIGINT,false) TO '@OUTPUT@/alignment_summary_part_4.parquet' (FORMAT PARQUET);
CREATE OR REPLACE TEMP VIEW alignment_summary_part_4 AS SELECT * EXCLUDE (_present) FROM read_parquet('@OUTPUT@/alignment_summary_part_4.parquet') WHERE _present;
SET gpu_execution=true;
.output "@OUTPUT@/alignment_summary_part_5.stage.tsv"
.print "record_type	peak_id	sample_id	alignment_count"
WITH p AS MATERIALIZED (
        SELECT peak_id,chrom,start0,end0,_width,
               CASE WHEN _width=0 THEN 0::BIGINT ELSE start0//_width END AS _cell
        FROM (SELECT peak_id,chrom,start0,end0,CASE WHEN start0//128=(end0-1)//128 THEN 128::BIGINT WHEN start0//1024=(end0-1)//1024 THEN 1024::BIGINT WHEN start0//8192=(end0-1)//8192 THEN 8192::BIGINT WHEN start0//65536=(end0-1)//65536 THEN 65536::BIGINT WHEN start0//524288=(end0-1)//524288 THEN 524288::BIGINT WHEN start0//4194304=(end0-1)//4194304 THEN 4194304::BIGINT WHEN start0//33554432=(end0-1)//33554432 THEN 33554432::BIGINT WHEN start0//268435456=(end0-1)//268435456 THEN 268435456::BIGINT WHEN start0//2147483648=(end0-1)//2147483648 THEN 2147483648::BIGINT ELSE 0::BIGINT END AS _width FROM peaks) pi),
        a AS MATERIALIZED (
        SELECT sample_id,chrom,start0,end0,alignment_id,_width,
               CASE WHEN _width=0 THEN 0::BIGINT ELSE start0//_width END AS _cell
        FROM (SELECT sample_id,chrom,start0,end0,length(alignment_id) AS alignment_id,
                     CASE WHEN start0//128=(end0-1)//128 THEN 128::BIGINT WHEN start0//1024=(end0-1)//1024 THEN 1024::BIGINT WHEN start0//8192=(end0-1)//8192 THEN 8192::BIGINT WHEN start0//65536=(end0-1)//65536 THEN 65536::BIGINT WHEN start0//524288=(end0-1)//524288 THEN 524288::BIGINT WHEN start0//4194304=(end0-1)//4194304 THEN 4194304::BIGINT WHEN start0//33554432=(end0-1)//33554432 THEN 33554432::BIGINT WHEN start0//268435456=(end0-1)//268435456 THEN 268435456::BIGINT WHEN start0//2147483648=(end0-1)//2147483648 THEN 2147483648::BIGINT ELSE 0::BIGINT END AS _width FROM (SELECT * FROM filtered_alignments WHERE sample_id='hepg2_r3')) ai),
        partial_hits AS (SELECT p.peak_id,a.sample_id,count(*)::BIGINT AS alignment_count
            FROM p JOIN a ON p.chrom=a.chrom AND a._width=128 AND a._cell=p.start0//128
            WHERE a.start0<=p.start0 AND a.end0>p.start0
            GROUP BY p.peak_id,a.sample_id UNION ALL SELECT p.peak_id,a.sample_id,count(*)::BIGINT AS alignment_count
            FROM a JOIN p ON a.chrom=p.chrom AND p._width=128 AND p._cell=a.start0//128
            WHERE p.start0<a.start0 AND p.end0>a.start0
            GROUP BY p.peak_id,a.sample_id UNION ALL SELECT p.peak_id,a.sample_id,count(*)::BIGINT AS alignment_count
            FROM p JOIN a ON p.chrom=a.chrom AND a._width=1024 AND a._cell=p.start0//1024
            WHERE a.start0<=p.start0 AND a.end0>p.start0
            GROUP BY p.peak_id,a.sample_id UNION ALL SELECT p.peak_id,a.sample_id,count(*)::BIGINT AS alignment_count
            FROM a JOIN p ON a.chrom=p.chrom AND p._width=1024 AND p._cell=a.start0//1024
            WHERE p.start0<a.start0 AND p.end0>a.start0
            GROUP BY p.peak_id,a.sample_id UNION ALL SELECT p.peak_id,a.sample_id,count(*)::BIGINT AS alignment_count
            FROM p JOIN a ON p.chrom=a.chrom AND a._width=8192 AND a._cell=p.start0//8192
            WHERE a.start0<=p.start0 AND a.end0>p.start0
            GROUP BY p.peak_id,a.sample_id UNION ALL SELECT p.peak_id,a.sample_id,count(*)::BIGINT AS alignment_count
            FROM a JOIN p ON a.chrom=p.chrom AND p._width=8192 AND p._cell=a.start0//8192
            WHERE p.start0<a.start0 AND p.end0>a.start0
            GROUP BY p.peak_id,a.sample_id UNION ALL SELECT p.peak_id,a.sample_id,count(*)::BIGINT AS alignment_count
            FROM p JOIN a ON p.chrom=a.chrom AND a._width=65536 AND a._cell=p.start0//65536
            WHERE a.start0<=p.start0 AND a.end0>p.start0
            GROUP BY p.peak_id,a.sample_id UNION ALL SELECT p.peak_id,a.sample_id,count(*)::BIGINT AS alignment_count
            FROM a JOIN p ON a.chrom=p.chrom AND p._width=65536 AND p._cell=a.start0//65536
            WHERE p.start0<a.start0 AND p.end0>a.start0
            GROUP BY p.peak_id,a.sample_id UNION ALL SELECT p.peak_id,a.sample_id,count(*)::BIGINT AS alignment_count
            FROM p JOIN a ON p.chrom=a.chrom AND a._width=524288 AND a._cell=p.start0//524288
            WHERE a.start0<=p.start0 AND a.end0>p.start0
            GROUP BY p.peak_id,a.sample_id UNION ALL SELECT p.peak_id,a.sample_id,count(*)::BIGINT AS alignment_count
            FROM a JOIN p ON a.chrom=p.chrom AND p._width=524288 AND p._cell=a.start0//524288
            WHERE p.start0<a.start0 AND p.end0>a.start0
            GROUP BY p.peak_id,a.sample_id UNION ALL SELECT p.peak_id,a.sample_id,count(*)::BIGINT AS alignment_count
            FROM p JOIN a ON p.chrom=a.chrom AND a._width=4194304 AND a._cell=p.start0//4194304
            WHERE a.start0<=p.start0 AND a.end0>p.start0
            GROUP BY p.peak_id,a.sample_id UNION ALL SELECT p.peak_id,a.sample_id,count(*)::BIGINT AS alignment_count
            FROM a JOIN p ON a.chrom=p.chrom AND p._width=4194304 AND p._cell=a.start0//4194304
            WHERE p.start0<a.start0 AND p.end0>a.start0
            GROUP BY p.peak_id,a.sample_id UNION ALL SELECT p.peak_id,a.sample_id,count(*)::BIGINT AS alignment_count
            FROM p JOIN a ON p.chrom=a.chrom AND a._width=33554432 AND a._cell=p.start0//33554432
            WHERE a.start0<=p.start0 AND a.end0>p.start0
            GROUP BY p.peak_id,a.sample_id UNION ALL SELECT p.peak_id,a.sample_id,count(*)::BIGINT AS alignment_count
            FROM a JOIN p ON a.chrom=p.chrom AND p._width=33554432 AND p._cell=a.start0//33554432
            WHERE p.start0<a.start0 AND p.end0>a.start0
            GROUP BY p.peak_id,a.sample_id UNION ALL SELECT p.peak_id,a.sample_id,count(*)::BIGINT AS alignment_count
            FROM p JOIN a ON p.chrom=a.chrom AND a._width=268435456 AND a._cell=p.start0//268435456
            WHERE a.start0<=p.start0 AND a.end0>p.start0
            GROUP BY p.peak_id,a.sample_id UNION ALL SELECT p.peak_id,a.sample_id,count(*)::BIGINT AS alignment_count
            FROM a JOIN p ON a.chrom=p.chrom AND p._width=268435456 AND p._cell=a.start0//268435456
            WHERE p.start0<a.start0 AND p.end0>a.start0
            GROUP BY p.peak_id,a.sample_id UNION ALL SELECT p.peak_id,a.sample_id,count(*)::BIGINT AS alignment_count
            FROM p JOIN a ON p.chrom=a.chrom AND a._width=2147483648 AND a._cell=p.start0//2147483648
            WHERE a.start0<=p.start0 AND a.end0>p.start0
            GROUP BY p.peak_id,a.sample_id UNION ALL SELECT p.peak_id,a.sample_id,count(*)::BIGINT AS alignment_count
            FROM a JOIN p ON a.chrom=p.chrom AND p._width=2147483648 AND p._cell=a.start0//2147483648
            WHERE p.start0<a.start0 AND p.end0>a.start0
            GROUP BY p.peak_id,a.sample_id UNION ALL SELECT p.peak_id,a.sample_id,count(*)::BIGINT AS alignment_count
            FROM p JOIN a ON p.chrom=a.chrom AND a._width=0 AND a._cell=0::BIGINT
            WHERE a.start0<=p.start0 AND a.end0>p.start0
            GROUP BY p.peak_id,a.sample_id UNION ALL SELECT p.peak_id,a.sample_id,count(*)::BIGINT AS alignment_count
            FROM a JOIN p ON a.chrom=p.chrom AND p._width=0 AND p._cell=0::BIGINT
            WHERE p.start0<a.start0 AND p.end0>a.start0
            GROUP BY p.peak_id,a.sample_id),
        hit_counts AS (SELECT peak_id,sample_id,sum(alignment_count)::BIGINT AS alignment_count
                      FROM partial_hits GROUP BY peak_id,sample_id),
        library_counts AS (SELECT sample_id,count(alignment_id)::BIGINT AS retained_alignment_count
                           FROM a GROUP BY sample_id)
        SELECT 0::BIGINT AS record_type,peak_id,sample_id,alignment_count FROM hit_counts
        UNION ALL
        SELECT 1::BIGINT,''::VARCHAR,s.sample_id,
               coalesce(l.retained_alignment_count,0)::BIGINT
        FROM samples s LEFT JOIN library_counts l USING(sample_id);
.output /dev/null
SET gpu_execution=false;
COPY (SELECT *,true AS _present FROM (SELECT * FROM read_csv('@OUTPUT@/alignment_summary_part_5.stage.tsv',delim='	',header=true,quote='',escape='',nullstr='\N',columns={'record_type':'BIGINT','peak_id':'VARCHAR','sample_id':'VARCHAR','alignment_count':'BIGINT'})) data UNION ALL SELECT 0::BIGINT,''::VARCHAR,''::VARCHAR,0::BIGINT,false) TO '@OUTPUT@/alignment_summary_part_5.parquet' (FORMAT PARQUET);
CREATE OR REPLACE TEMP VIEW alignment_summary_part_5 AS SELECT * EXCLUDE (_present) FROM read_parquet('@OUTPUT@/alignment_summary_part_5.parquet') WHERE _present;
SET gpu_execution=true;
.output "@OUTPUT@/alignment_summary.stage.tsv"
.print "record_type	peak_id	sample_id	alignment_count"
WITH partial_summaries AS MATERIALIZED (SELECT * FROM alignment_summary_part_0 UNION ALL SELECT * FROM alignment_summary_part_1 UNION ALL SELECT * FROM alignment_summary_part_2 UNION ALL SELECT * FROM alignment_summary_part_3 UNION ALL SELECT * FROM alignment_summary_part_4 UNION ALL SELECT * FROM alignment_summary_part_5)
        SELECT record_type,peak_id,sample_id,alignment_count
        FROM partial_summaries WHERE record_type=0
        UNION ALL
        SELECT 1::BIGINT,''::VARCHAR,sample_id,sum(alignment_count)::BIGINT
        FROM partial_summaries WHERE record_type=1 GROUP BY sample_id;
.output /dev/null
SET gpu_execution=false;
COPY (SELECT *,true AS _present FROM (SELECT * FROM read_csv('@OUTPUT@/alignment_summary.stage.tsv',delim='	',header=true,quote='',escape='',nullstr='\N',columns={'record_type':'BIGINT','peak_id':'VARCHAR','sample_id':'VARCHAR','alignment_count':'BIGINT'})) data UNION ALL SELECT 0::BIGINT,''::VARCHAR,''::VARCHAR,0::BIGINT,false) TO '@OUTPUT@/alignment_summary.parquet' (FORMAT PARQUET);
CREATE OR REPLACE TEMP VIEW alignment_summary AS SELECT * EXCLUDE (_present) FROM read_parquet('@OUTPUT@/alignment_summary.parquet') WHERE _present;
SET gpu_execution=false;
CREATE TEMP VIEW coverage_hits AS SELECT peak_id,sample_id,alignment_count FROM alignment_summary WHERE record_type=0;
SET gpu_execution=false;
CREATE TEMP VIEW library_sizes AS SELECT sample_id,alignment_count AS retained_alignment_count FROM alignment_summary WHERE record_type=1;
SELECT CASE WHEN EXISTS(SELECT 1 FROM library_sizes WHERE retained_alignment_count=0) THEN error('Zero library') ELSE 1 END;
SET gpu_execution=true;
.output "@OUTPUT@/coverage.stage.tsv"
.print "peak_id	chrom	start0	end0	sample_id	alignment_count"
SELECT p.peak_id,p.chrom,p.start0,p.end0,'k562_r1'::VARCHAR AS sample_id,
                coalesce(h.alignment_count,0)::BIGINT AS alignment_count FROM peaks p LEFT JOIN coverage_hits h
                ON p.peak_id=h.peak_id AND h.sample_id='k562_r1' UNION ALL SELECT p.peak_id,p.chrom,p.start0,p.end0,'k562_r2'::VARCHAR AS sample_id,
                coalesce(h.alignment_count,0)::BIGINT AS alignment_count FROM peaks p LEFT JOIN coverage_hits h
                ON p.peak_id=h.peak_id AND h.sample_id='k562_r2' UNION ALL SELECT p.peak_id,p.chrom,p.start0,p.end0,'k562_r3'::VARCHAR AS sample_id,
                coalesce(h.alignment_count,0)::BIGINT AS alignment_count FROM peaks p LEFT JOIN coverage_hits h
                ON p.peak_id=h.peak_id AND h.sample_id='k562_r3' UNION ALL SELECT p.peak_id,p.chrom,p.start0,p.end0,'hepg2_r1'::VARCHAR AS sample_id,
                coalesce(h.alignment_count,0)::BIGINT AS alignment_count FROM peaks p LEFT JOIN coverage_hits h
                ON p.peak_id=h.peak_id AND h.sample_id='hepg2_r1' UNION ALL SELECT p.peak_id,p.chrom,p.start0,p.end0,'hepg2_r2'::VARCHAR AS sample_id,
                coalesce(h.alignment_count,0)::BIGINT AS alignment_count FROM peaks p LEFT JOIN coverage_hits h
                ON p.peak_id=h.peak_id AND h.sample_id='hepg2_r2' UNION ALL SELECT p.peak_id,p.chrom,p.start0,p.end0,'hepg2_r3'::VARCHAR AS sample_id,
                coalesce(h.alignment_count,0)::BIGINT AS alignment_count FROM peaks p LEFT JOIN coverage_hits h
                ON p.peak_id=h.peak_id AND h.sample_id='hepg2_r3';
.output /dev/null
SET gpu_execution=false;
COPY (SELECT *,true AS _present FROM (SELECT * FROM read_csv('@OUTPUT@/coverage.stage.tsv',delim='	',header=true,quote='',escape='',nullstr='\N',columns={'peak_id':'VARCHAR','chrom':'VARCHAR','start0':'BIGINT','end0':'BIGINT','sample_id':'VARCHAR','alignment_count':'BIGINT'})) data UNION ALL SELECT ''::VARCHAR,'__workflow_empty_guard'::VARCHAR,0::BIGINT,1::BIGINT,''::VARCHAR,0::BIGINT,false) TO '@OUTPUT@/coverage.parquet' (FORMAT PARQUET);
CREATE OR REPLACE TEMP VIEW coverage AS SELECT * EXCLUDE (_present) FROM read_parquet('@OUTPUT@/coverage.parquet') WHERE _present;
SET gpu_execution=true;
.output "@OUTPUT@/sample_scores.stage.tsv"
.print "peak_id	chrom	start0	end0	sample_id	alignment_count	cell_type	replicate_id	retained_alignment_count	rpkm"
SELECT v.*,s.cell_type,s.replicate_id,l.retained_alignment_count,
            1e9*v.alignment_count/(1.0*l.retained_alignment_count*(v.end0-v.start0)) AS rpkm
            FROM coverage v JOIN library_sizes l USING(sample_id) JOIN samples s USING(sample_id);
.output /dev/null
SET gpu_execution=false;
COPY (SELECT *,true AS _present FROM (SELECT * FROM read_csv('@OUTPUT@/sample_scores.stage.tsv',delim='	',header=true,quote='',escape='',nullstr='\N',columns={'peak_id':'VARCHAR','chrom':'VARCHAR','start0':'BIGINT','end0':'BIGINT','sample_id':'VARCHAR','alignment_count':'BIGINT','cell_type':'VARCHAR','replicate_id':'VARCHAR','retained_alignment_count':'BIGINT','rpkm':'DOUBLE'})) data UNION ALL SELECT ''::VARCHAR,'__workflow_empty_guard'::VARCHAR,0::BIGINT,1::BIGINT,''::VARCHAR,0::BIGINT,''::VARCHAR,''::VARCHAR,0::BIGINT,0::DOUBLE,false) TO '@OUTPUT@/sample_scores.parquet' (FORMAT PARQUET);
CREATE OR REPLACE TEMP VIEW sample_scores AS SELECT * EXCLUDE (_present) FROM read_parquet('@OUTPUT@/sample_scores.parquet') WHERE _present;
SET gpu_execution=true;
.output "@OUTPUT@/group_scores.stage.tsv"
.print "cell_type	peak_id	chrom	start0	end0	replicate_count	total_count	mean_rpkm	min_rpkm	max_rpkm	supported_replicates"
SELECT cell_type,peak_id,chrom,start0,end0,count(*) AS replicate_count,
                sum(alignment_count)::BIGINT AS total_count,avg(rpkm) AS mean_rpkm,min(rpkm) AS min_rpkm,max(rpkm) AS max_rpkm,
                sum(CASE WHEN alignment_count>=10 AND rpkm>=1.0 THEN 1 ELSE 0 END)::BIGINT AS supported_replicates
                FROM sample_scores GROUP BY cell_type,peak_id,chrom,start0,end0;
.output /dev/null
SET gpu_execution=false;
COPY (SELECT *,true AS _present FROM (SELECT * FROM read_csv('@OUTPUT@/group_scores.stage.tsv',delim='	',header=true,quote='',escape='',nullstr='\N',columns={'cell_type':'VARCHAR','peak_id':'VARCHAR','chrom':'VARCHAR','start0':'BIGINT','end0':'BIGINT','replicate_count':'BIGINT','total_count':'BIGINT','mean_rpkm':'DOUBLE','min_rpkm':'DOUBLE','max_rpkm':'DOUBLE','supported_replicates':'BIGINT'})) data UNION ALL SELECT ''::VARCHAR,''::VARCHAR,'__workflow_empty_guard'::VARCHAR,0::BIGINT,1::BIGINT,0::BIGINT,0::BIGINT,0::DOUBLE,0::DOUBLE,0::DOUBLE,0::BIGINT,false) TO '@OUTPUT@/group_scores.parquet' (FORMAT PARQUET);
CREATE OR REPLACE TEMP VIEW group_scores AS SELECT * EXCLUDE (_present) FROM read_parquet('@OUTPUT@/group_scores.parquet') WHERE _present;
SET gpu_execution=true;
.output "@OUTPUT@/replicate_support.stage.tsv"
.print "peak_id	target_supported_replicates	comparator_supported_replicates"
SELECT t.peak_id,t.supported_replicates AS target_supported_replicates,
                h.supported_replicates AS comparator_supported_replicates FROM group_scores t JOIN group_scores h USING(peak_id)
                WHERE t.cell_type='K562' AND h.cell_type='HepG2';
.output /dev/null
SET gpu_execution=false;
COPY (SELECT *,true AS _present FROM (SELECT * FROM read_csv('@OUTPUT@/replicate_support.stage.tsv',delim='	',header=true,quote='',escape='',nullstr='\N',columns={'peak_id':'VARCHAR','target_supported_replicates':'BIGINT','comparator_supported_replicates':'BIGINT'})) data UNION ALL SELECT ''::VARCHAR,0::BIGINT,0::BIGINT,false) TO '@OUTPUT@/replicate_support.parquet' (FORMAT PARQUET);
CREATE OR REPLACE TEMP VIEW replicate_support AS SELECT * EXCLUDE (_present) FROM read_parquet('@OUTPUT@/replicate_support.parquet') WHERE _present;
SET gpu_execution=true;
.output "@OUTPUT@/peak_scores.stage.tsv"
.print "peak_id	chrom	start0	end0	target_count	comparator_count	target_rpkm	comparator_rpkm	ratio"
SELECT t.peak_id,t.chrom,t.start0,t.end0,t.total_count AS target_count,h.total_count AS comparator_count,
                t.mean_rpkm AS target_rpkm,h.mean_rpkm AS comparator_rpkm,
                (t.mean_rpkm+0.1)/(h.mean_rpkm+0.1) AS ratio
                FROM group_scores t JOIN group_scores h USING(peak_id) WHERE t.cell_type='K562' AND h.cell_type='HepG2';
.output /dev/null
SET gpu_execution=false;
COPY (SELECT *,true AS _present FROM (SELECT * FROM read_csv('@OUTPUT@/peak_scores.stage.tsv',delim='	',header=true,quote='',escape='',nullstr='\N',columns={'peak_id':'VARCHAR','chrom':'VARCHAR','start0':'BIGINT','end0':'BIGINT','target_count':'BIGINT','comparator_count':'BIGINT','target_rpkm':'DOUBLE','comparator_rpkm':'DOUBLE','ratio':'DOUBLE'})) data UNION ALL SELECT ''::VARCHAR,'__workflow_empty_guard'::VARCHAR,0::BIGINT,1::BIGINT,0::BIGINT,0::BIGINT,0::DOUBLE,0::DOUBLE,0::DOUBLE,false) TO '@OUTPUT@/peak_scores.parquet' (FORMAT PARQUET);
CREATE OR REPLACE TEMP VIEW peak_scores AS SELECT * EXCLUDE (_present) FROM read_parquet('@OUTPUT@/peak_scores.parquet') WHERE _present;
SET gpu_execution=true;
.output "@OUTPUT@/selected_peaks.stage.tsv"
.print "peak_id	chrom	start0	end0	target_count	comparator_count	target_rpkm	comparator_rpkm	ratio"
SELECT p.* FROM peak_scores p WHERE target_count>=10 AND target_rpkm>=1.0
            AND ratio>4.0 AND p.peak_id IN (SELECT peak_id FROM replicate_support WHERE target_supported_replicates>=2);
.output /dev/null
SET gpu_execution=false;
COPY (SELECT *,true AS _present FROM (SELECT * FROM read_csv('@OUTPUT@/selected_peaks.stage.tsv',delim='	',header=true,quote='',escape='',nullstr='\N',columns={'peak_id':'VARCHAR','chrom':'VARCHAR','start0':'BIGINT','end0':'BIGINT','target_count':'BIGINT','comparator_count':'BIGINT','target_rpkm':'DOUBLE','comparator_rpkm':'DOUBLE','ratio':'DOUBLE'})) data UNION ALL SELECT ''::VARCHAR,'__workflow_empty_guard'::VARCHAR,0::BIGINT,1::BIGINT,0::BIGINT,0::BIGINT,0::DOUBLE,0::DOUBLE,0::DOUBLE,false) TO '@OUTPUT@/selected_peaks.parquet' (FORMAT PARQUET);
CREATE OR REPLACE TEMP VIEW selected_peaks AS SELECT * EXCLUDE (_present) FROM read_parquet('@OUTPUT@/selected_peaks.parquet') WHERE _present;
SET gpu_execution=false;
CREATE TEMP VIEW rare_variants AS SELECT * FROM raw_variants WHERE filter_status='PASS'
            AND ref IN ('A','C','G','T') AND alt IN ('A','C','G','T') AND ref<>alt AND af_valid AND af BETWEEN 0 AND 0.01;
SET gpu_execution=true;
.output "@OUTPUT@/candidates.stage.tsv"
.print "variant_id	chrom	variant_start0	variant_end0	ref	alt	af	peak_id	_row_id"
WITH pi AS MATERIALIZED (SELECT *,CASE WHEN start0//128=(end0-1)//128 THEN 128::BIGINT WHEN start0//1024=(end0-1)//1024 THEN 1024::BIGINT WHEN start0//8192=(end0-1)//8192 THEN 8192::BIGINT WHEN start0//65536=(end0-1)//65536 THEN 65536::BIGINT WHEN start0//524288=(end0-1)//524288 THEN 524288::BIGINT WHEN start0//4194304=(end0-1)//4194304 THEN 4194304::BIGINT WHEN start0//33554432=(end0-1)//33554432 THEN 33554432::BIGINT WHEN start0//268435456=(end0-1)//268435456 THEN 268435456::BIGINT WHEN start0//2147483648=(end0-1)//2147483648 THEN 2147483648::BIGINT ELSE 0::BIGINT END AS _width FROM selected_peaks),
            p AS MATERIALIZED (SELECT *,CASE WHEN _width=0 THEN 0::BIGINT ELSE start0//_width END AS _cell FROM pi)
            SELECT v.variant_id,v.chrom,v.start0 AS variant_start0,v.end0 AS variant_end0,v.ref,v.alt,v.af,p.peak_id,v._row_id
                FROM rare_variants v JOIN p ON v.chrom=p.chrom AND p._width=128 AND p._cell=v.start0//128
                WHERE v.start0>=p.start0 AND v.start0<p.end0 UNION ALL SELECT v.variant_id,v.chrom,v.start0 AS variant_start0,v.end0 AS variant_end0,v.ref,v.alt,v.af,p.peak_id,v._row_id
                FROM rare_variants v JOIN p ON v.chrom=p.chrom AND p._width=1024 AND p._cell=v.start0//1024
                WHERE v.start0>=p.start0 AND v.start0<p.end0 UNION ALL SELECT v.variant_id,v.chrom,v.start0 AS variant_start0,v.end0 AS variant_end0,v.ref,v.alt,v.af,p.peak_id,v._row_id
                FROM rare_variants v JOIN p ON v.chrom=p.chrom AND p._width=8192 AND p._cell=v.start0//8192
                WHERE v.start0>=p.start0 AND v.start0<p.end0 UNION ALL SELECT v.variant_id,v.chrom,v.start0 AS variant_start0,v.end0 AS variant_end0,v.ref,v.alt,v.af,p.peak_id,v._row_id
                FROM rare_variants v JOIN p ON v.chrom=p.chrom AND p._width=65536 AND p._cell=v.start0//65536
                WHERE v.start0>=p.start0 AND v.start0<p.end0 UNION ALL SELECT v.variant_id,v.chrom,v.start0 AS variant_start0,v.end0 AS variant_end0,v.ref,v.alt,v.af,p.peak_id,v._row_id
                FROM rare_variants v JOIN p ON v.chrom=p.chrom AND p._width=524288 AND p._cell=v.start0//524288
                WHERE v.start0>=p.start0 AND v.start0<p.end0 UNION ALL SELECT v.variant_id,v.chrom,v.start0 AS variant_start0,v.end0 AS variant_end0,v.ref,v.alt,v.af,p.peak_id,v._row_id
                FROM rare_variants v JOIN p ON v.chrom=p.chrom AND p._width=4194304 AND p._cell=v.start0//4194304
                WHERE v.start0>=p.start0 AND v.start0<p.end0 UNION ALL SELECT v.variant_id,v.chrom,v.start0 AS variant_start0,v.end0 AS variant_end0,v.ref,v.alt,v.af,p.peak_id,v._row_id
                FROM rare_variants v JOIN p ON v.chrom=p.chrom AND p._width=33554432 AND p._cell=v.start0//33554432
                WHERE v.start0>=p.start0 AND v.start0<p.end0 UNION ALL SELECT v.variant_id,v.chrom,v.start0 AS variant_start0,v.end0 AS variant_end0,v.ref,v.alt,v.af,p.peak_id,v._row_id
                FROM rare_variants v JOIN p ON v.chrom=p.chrom AND p._width=268435456 AND p._cell=v.start0//268435456
                WHERE v.start0>=p.start0 AND v.start0<p.end0 UNION ALL SELECT v.variant_id,v.chrom,v.start0 AS variant_start0,v.end0 AS variant_end0,v.ref,v.alt,v.af,p.peak_id,v._row_id
                FROM rare_variants v JOIN p ON v.chrom=p.chrom AND p._width=2147483648 AND p._cell=v.start0//2147483648
                WHERE v.start0>=p.start0 AND v.start0<p.end0 UNION ALL SELECT v.variant_id,v.chrom,v.start0 AS variant_start0,v.end0 AS variant_end0,v.ref,v.alt,v.af,p.peak_id,v._row_id
                FROM rare_variants v JOIN p ON v.chrom=p.chrom AND p._width=0 AND p._cell=0::BIGINT
                WHERE v.start0>=p.start0 AND v.start0<p.end0;
.output /dev/null
SET gpu_execution=false;
COPY (SELECT *,true AS _present FROM (SELECT * FROM read_csv('@OUTPUT@/candidates.stage.tsv',delim='	',header=true,quote='',escape='',nullstr='\N',columns={'variant_id':'VARCHAR','chrom':'VARCHAR','variant_start0':'BIGINT','variant_end0':'BIGINT','ref':'VARCHAR','alt':'VARCHAR','af':'DOUBLE','peak_id':'VARCHAR','_row_id':'BIGINT'})) data UNION ALL SELECT ''::VARCHAR,'__workflow_empty_guard'::VARCHAR,0::BIGINT,1::BIGINT,''::VARCHAR,''::VARCHAR,0::DOUBLE,''::VARCHAR,-1::BIGINT,false) TO '@OUTPUT@/candidates.parquet' (FORMAT PARQUET);
CREATE OR REPLACE TEMP VIEW candidates AS SELECT * EXCLUDE (_present) FROM read_parquet('@OUTPUT@/candidates.parquet') WHERE _present;
SET gpu_execution=false;
CREATE TEMP VIEW eligible_genes AS SELECT * FROM gene_tss;
SET gpu_execution=false;
CREATE OR REPLACE TEMP VIEW bed1 AS SELECT _row_id AS _row_id,chrom,
        variant_start0 AS chromStart,variant_end0 AS chromEnd,''::VARCHAR AS name,0::BIGINT AS score,'+'::VARCHAR AS strand FROM read_parquet('@OUTPUT@/candidates.parquet');

SET gpu_execution=false;
CREATE OR REPLACE TEMP VIEW bed2 AS SELECT _row_id AS _row_id,chrom,
        start0 AS chromStart,end0 AS chromEnd,''::VARCHAR AS name,0::BIGINT AS score,'+'::VARCHAR AS strand FROM read_parquet('@REPRESENTATION@/gene_tss.parquet');

SET gpu_execution=false;
CREATE TEMP MACRO _sirius_has_bed2() AS TRUE;
SET gpu_execution=false;
CREATE OR REPLACE TEMP MACRO _sirius_width(s,e) AS (CASE WHEN s // 128 = e // 128 THEN 128::BIGINT WHEN s // 1024 = e // 1024 THEN 1024::BIGINT WHEN s // 8192 = e // 8192 THEN 8192::BIGINT WHEN s // 65536 = e // 65536 THEN 65536::BIGINT WHEN s // 524288 = e // 524288 THEN 524288::BIGINT WHEN s // 4194304 = e // 4194304 THEN 4194304::BIGINT WHEN s // 33554432 = e // 33554432 THEN 33554432::BIGINT WHEN s // 268435456 = e // 268435456 THEN 268435456::BIGINT WHEN s // 2147483648 = e // 2147483648 THEN 2147483648::BIGINT WHEN s // 17179869184 = e // 17179869184 THEN 17179869184::BIGINT ELSE 0::BIGINT END);

CREATE OR REPLACE TEMP MACRO _sirius_cell(p,w) AS (CASE WHEN w=0 THEN 0::BIGINT ELSE p // w END);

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
_gpu_input_2 AS MATERIALIZED (SELECT * FROM _sirius_closest_right),
_workflow_left_lookup AS MATERIALIZED (
 SELECT a._row_id AS a_id,a.chrom,a.chromStart AS a_start,
        9223372036854775807-l.e AS gene_end
 FROM bed1 a JOIN _gpu_input_1 l
 ON a.chrom=l.chrom AND 9223372036854775807-a.chromStart=l.s),
_workflow_right_lookup AS MATERIALIZED (
 SELECT a._row_id AS a_id,a.chrom,a.chromEnd AS a_end,r.e AS gene_start
 FROM bed1 a JOIN _gpu_input_2 r
 ON a.chrom=r.chrom AND a.chromEnd=r.s)
SELECT h.a_id,h.b_id,0::BIGINT AS distance FROM _gpu_input_0 h
UNION ALL
SELECT a._row_id,b._row_id,1::BIGINT
 FROM bed1 a JOIN bed2 b ON a.chrom=b.chrom AND a.chromStart=b.chromEnd
UNION ALL
SELECT a._row_id,b._row_id,1::BIGINT
 FROM bed1 a JOIN bed2 b ON a.chrom=b.chrom AND a.chromEnd=b.chromStart
UNION ALL
SELECT l.a_id,b._row_id,l.a_start-b.chromEnd+1
 FROM _workflow_left_lookup l JOIN bed2 b
 ON b.chrom=l.chrom AND b.chromEnd=l.gene_end
UNION ALL
SELECT r.a_id,b._row_id,b.chromStart-r.a_end+1
 FROM _workflow_right_lookup r JOIN bed2 b
 ON b.chrom=r.chrom AND b.chromStart=r.gene_start;

SET gpu_execution=true;
.output "@OUTPUT@/nearest_genes.stage.tsv"
.print "variant_id	peak_id	gene_id	distance"
WITH nearest AS (SELECT a_id,min(distance) AS distance FROM _sirius_closest_candidates GROUP BY a_id),
            hits AS (SELECT k.a_id,k.b_id FROM _sirius_closest_candidates k JOIN nearest n ON k.a_id=n.a_id AND k.distance=n.distance),
            measurements AS MATERIALIZED (SELECT h.a_id,h.b_id,
            CASE WHEN a.chromStart>=b.chromStart THEN a.chromStart-b.chromStart ELSE b.chromStart-a.chromStart END AS exact_distance
            FROM hits h JOIN bed1 a ON a._row_id=h.a_id JOIN bed2 b ON b._row_id=h.b_id)
            SELECT c.variant_id,c.peak_id,g.gene_id,m.exact_distance AS distance
            FROM candidates c JOIN measurements m ON c._row_id=m.a_id JOIN eligible_genes g ON g._row_id=m.b_id;
.output /dev/null
SET gpu_execution=false;
COPY (SELECT *,true AS _present FROM (SELECT * FROM read_csv('@OUTPUT@/nearest_genes.stage.tsv',delim='	',header=true,quote='',escape='',nullstr='\N',columns={'variant_id':'VARCHAR','peak_id':'VARCHAR','gene_id':'VARCHAR','distance':'BIGINT'})) data UNION ALL SELECT ''::VARCHAR,''::VARCHAR,''::VARCHAR,0::BIGINT,false) TO '@OUTPUT@/nearest_genes.parquet' (FORMAT PARQUET);
CREATE OR REPLACE TEMP VIEW nearest_genes AS SELECT * EXCLUDE (_present) FROM read_parquet('@OUTPUT@/nearest_genes.parquet') WHERE _present;
SET gpu_execution=true;
.output "@OUTPUT@/final_detail.stage.tsv"
.print "variant_id	chrom	variant_start0	ref	alt	af	peak_id	peak_start0	peak_end0	target_count	comparator_count	target_rpkm	comparator_rpkm	ratio	gene_id	gene_name	gene_type	strand	tss_start0	tss_end0	distance"
SELECT c.variant_id,c.chrom,c.variant_start0,c.ref,c.alt,c.af,c.peak_id,p.start0 AS peak_start0,
            p.end0 AS peak_end0,p.target_count,p.comparator_count,p.target_rpkm,p.comparator_rpkm,p.ratio,
            g.gene_id,g.gene_name,g.gene_type,g.strand,g.start0 AS tss_start0,g.end0 AS tss_end0,n.distance
            FROM nearest_genes n JOIN candidates c ON n.variant_id=c.variant_id AND n.peak_id=c.peak_id
            JOIN selected_peaks p ON c.peak_id=p.peak_id JOIN gene_tss g ON n.gene_id=g.gene_id
            WHERE n.distance<=50000;
.output /dev/null
SET gpu_execution=false;
COPY (SELECT *,true AS _present FROM (SELECT * FROM read_csv('@OUTPUT@/final_detail.stage.tsv',delim='	',header=true,quote='',escape='',nullstr='\N',columns={'variant_id':'VARCHAR','chrom':'VARCHAR','variant_start0':'BIGINT','ref':'VARCHAR','alt':'VARCHAR','af':'DOUBLE','peak_id':'VARCHAR','peak_start0':'BIGINT','peak_end0':'BIGINT','target_count':'BIGINT','comparator_count':'BIGINT','target_rpkm':'DOUBLE','comparator_rpkm':'DOUBLE','ratio':'DOUBLE','gene_id':'VARCHAR','gene_name':'VARCHAR','gene_type':'VARCHAR','strand':'VARCHAR','tss_start0':'BIGINT','tss_end0':'BIGINT','distance':'BIGINT'})) data UNION ALL SELECT ''::VARCHAR,'__workflow_empty_guard'::VARCHAR,0::BIGINT,''::VARCHAR,''::VARCHAR,0::DOUBLE,''::VARCHAR,0::BIGINT,0::BIGINT,0::BIGINT,0::BIGINT,0::DOUBLE,0::DOUBLE,0::DOUBLE,''::VARCHAR,''::VARCHAR,''::VARCHAR,''::VARCHAR,0::BIGINT,0::BIGINT,0::BIGINT,false) TO '@OUTPUT@/final_detail.parquet' (FORMAT PARQUET);
CREATE OR REPLACE TEMP VIEW final_detail AS SELECT * EXCLUDE (_present) FROM read_parquet('@OUTPUT@/final_detail.parquet') WHERE _present;
SET gpu_execution=true;
.output "@OUTPUT@/detailed.tsv"
.print "variant_id	chrom	variant_start0	ref	alt	af	peak_id	peak_start0	peak_end0	target_count	comparator_count	target_rpkm	comparator_rpkm	ratio	gene_id	gene_name	gene_type	strand	tss_start0	tss_end0	distance"
SELECT d.variant_id,d.chrom,d.variant_start0,d.ref,d.alt,d.af,d.peak_id,d.peak_start0,d.peak_end0,d.target_count,d.comparator_count,d.target_rpkm,d.comparator_rpkm,d.ratio,d.gene_id,d.gene_name,d.gene_type,d.strand,d.tss_start0,d.tss_end0,d.distance FROM final_detail d
            JOIN chromosomes ch USING(chrom) ORDER BY ch.chrom_order,d.variant_start0,d.variant_id,d.peak_start0,d.peak_id,d.distance,d.gene_id;
.output /dev/null
SET gpu_execution=true;
.output "@OUTPUT@/genes.tsv"
.print "gene_id	gene_name	gene_type	distinct_variants	variant_peak_gene_pairs"
SELECT gene_id,gene_name,gene_type,count(DISTINCT variant_id)::BIGINT AS distinct_variants,
            count(*)::BIGINT AS variant_peak_gene_pairs FROM final_detail GROUP BY gene_id,gene_name,gene_type ORDER BY gene_id;
.output /dev/null
SET gpu_execution=true;
.output "@OUTPUT@/variant_rejections.tsv"
.print "reason	count"
SELECT reason,count(*)::BIGINT AS count FROM (SELECT CASE WHEN filter_status<>'PASS' THEN 'not_exact_PASS'
            WHEN ref NOT IN ('A','C','G','T') OR alt NOT IN ('A','C','G','T') OR ref=alt THEN 'not_biallelic_ACGT_SNP'
            WHEN NOT af_valid THEN 'missing_or_invalid_AF' WHEN af>0.01 THEN 'AF_above_cutoff' ELSE NULL END AS reason
            FROM raw_variants) v WHERE reason IS NOT NULL GROUP BY reason ORDER BY reason;
.output /dev/null
SET gpu_execution=true;
.output "@OUTPUT@/sample_scores.tsv"
.print "sample_id	cell_type	replicate_id	peak_id	chrom	start0	end0	alignment_count	retained_alignment_count	rpkm"
SELECT sample_id,cell_type,replicate_id,peak_id,chrom,start0,end0,alignment_count,retained_alignment_count,rpkm FROM sample_scores ORDER BY sample_id,peak_id;
.output /dev/null
SET gpu_execution=true;
.output "@OUTPUT@/group_scores.tsv"
.print "cell_type	peak_id	chrom	start0	end0	replicate_count	total_count	mean_rpkm	min_rpkm	max_rpkm	supported_replicates"
SELECT * FROM group_scores ORDER BY cell_type,peak_id;
.output /dev/null
SET gpu_execution=true;
.output "@OUTPUT@/replicate_support.tsv"
.print "peak_id	target_supported_replicates	comparator_supported_replicates"
SELECT * FROM replicate_support ORDER BY peak_id;
.output /dev/null
SET gpu_execution=true;
.output "@OUTPUT@/libraries.tsv"
.print "sample_id	retained_alignment_count"
SELECT * FROM library_sizes ORDER BY sample_id;
.output /dev/null
SET gpu_execution=false;
SELECT 1;
