-- Independent, seed-compatible bedtools 2.31.1 placement and retry semantics.

CREATE OR REPLACE TEMP MACRO _compat_mt_mix(v) AS
    xor(v >> 1, CASE WHEN (v & 1::UBIGINT) != 0 THEN 13043109905998158313::UBIGINT ELSE 0::UBIGINT END);
CREATE OR REPLACE TEMP MACRO _compat_mt_temper1(v) AS xor(v,(v >> 29) & 6148914691236517205::UBIGINT);
CREATE OR REPLACE TEMP MACRO _compat_mt_temper2(v) AS
    xor(v,((v::UHUGEINT << 17) & 8202884508482404352::UHUGEINT)::UBIGINT);
CREATE OR REPLACE TEMP MACRO _compat_mt_temper3(v) AS
    xor(v,((v::UHUGEINT << 37) & 18444473444759240704::UHUGEINT)::UBIGINT);
CREATE OR REPLACE TEMP MACRO _compat_mt_temper4(v) AS xor(v,v >> 43);
CREATE OR REPLACE TEMP MACRO _compat_mt_temper(p) AS
    list_transform(p,lambda v: _compat_mt_temper4(_compat_mt_temper3(_compat_mt_temper2(_compat_mt_temper1(v)))));
CREATE OR REPLACE TEMP MACRO _compat_mt_seed(seed_value) AS TABLE
WITH RECURSIVE initialized(i,v) AS (
    SELECT 0,seed_value::UBIGINT
    UNION ALL
    SELECT i+1,((6364136223846793005::UHUGEINT * xor(v,v >> 62)::UHUGEINT + (i+1)::UHUGEINT)
                    % 18446744073709551616::UHUGEINT)::UBIGINT
    FROM initialized WHERE i < 311
)
SELECT list(v ORDER BY i) AS state FROM initialized;
CREATE OR REPLACE TEMP MACRO _compat_mt_first(p) AS
    list_transform(range(1,157),lambda i:
            xor(p[i+156],_compat_mt_mix((p[i] & 18446744071562067968::UBIGINT)
                                      | (p[i+1] & 2147483647::UBIGINT))));
CREATE OR REPLACE TEMP MACRO _compat_mt_rest(p,f) AS
    list_concat(f,
        list_transform(range(157,312),lambda i:
            xor(f[i-156],_compat_mt_mix((p[i] & 18446744071562067968::UBIGINT)
                                      | (p[i+1] & 2147483647::UBIGINT)))),
        [xor(f[156],_compat_mt_mix((p[312] & 18446744071562067968::UBIGINT)
                                  | (f[1] & 2147483647::UBIGINT)))]);
CREATE OR REPLACE TEMP MACRO _compat_mt_next(p) AS _compat_mt_rest(p,_compat_mt_first(p));

CREATE OR REPLACE TEMP TABLE _compat_bed_seed AS
WITH selected AS (
    SELECT COALESCE(getvariable('bedtools_seed')::HUGEINT,
                    floor(epoch(current_timestamp))::HUGEINT + floor(random()*2147483648)::HUGEINT) AS seed
), narrowed AS (SELECT ((seed % 4294967296)+4294967296)%4294967296 AS seed FROM selected)
SELECT CASE WHEN seed >= 2147483648 THEN seed::UHUGEINT + 18446744069414584320::UHUGEINT
            ELSE seed::UHUGEINT END::UBIGINT AS seed FROM narrowed;

-- SQL variables correspond to native -seed, -l, and -n. Unset seed remains random.
CREATE OR REPLACE TEMP TABLE _compat_rng_validation AS
SELECT CASE WHEN EXISTS (SELECT 1 FROM genome
    WHERE size >= COALESCE(getvariable('bedtools_length')::BIGINT,100)) THEN 'ok'
    ELSE error('No chromosome can hold the requested random interval') END AS validation;
CREATE OR REPLACE TEMP TABLE _compat_rng_params AS
WITH arrays AS (
WITH bounds AS (
    SELECT *,sum(size) OVER (ORDER BY _row_id ROWS UNBOUNDED PRECEDING) AS end_pos FROM genome
)
SELECT 'random' AS mode,[]::BIGINT[] AS lengths,
    COALESCE(getvariable('bedtools_length')::BIGINT,100) AS interval_len,
    COALESCE(getvariable('bedtools_count')::BIGINT,10000) AS target_n,
    list((end_pos-size)::BIGINT ORDER BY _row_id) AS bases,
    list(size ORDER BY _row_id) AS sizes,list(end_pos::BIGINT ORDER BY _row_id) AS ends,
    sum(size)::BIGINT AS total_size FROM bounds
)
SELECT *,list_transform(range(16,len(ends)+16,16),lambda j:ends[least(j,len(ends))]) AS chunk_ends FROM arrays;

CREATE OR REPLACE TEMP MACRO _compat_output_empty() AS
    []::STRUCT(id BIGINT,c BIGINT,s BIGINT,strand VARCHAR,ok BOOLEAN)[];
CREATE OR REPLACE TEMP MACRO _compat_acc(k,attempts,pending,pending_c,pending_s,output_rows) AS
    struct_pack(v := 0::UBIGINT,gi := 0::BIGINT,pos := 0::BIGINT,size := 0::BIGINT,
        idx := k::BIGINT,tries := attempts::INTEGER,waiting := pending::BOOLEAN,
        pc := pending_c::BIGINT,ps := pending_s::BIGINT,"out" := output_rows);
CREATE OR REPLACE TEMP MACRO _compat_draw_at(value,chrom_i,g_bases,g_sizes,total_size) AS
    struct_pack(v := value::UBIGINT,gi := chrom_i::BIGINT,
        pos := (value % total_size::UBIGINT)::BIGINT - g_bases[chrom_i],size := g_sizes[chrom_i]::BIGINT,
        idx := 0::BIGINT,tries := 0::INTEGER,waiting := false,pc := 0::BIGINT,ps := 0::BIGINT,
        "out" := _compat_output_empty());
CREATE OR REPLACE TEMP MACRO _cpu_random_chr_at(value,ends,total,ci) AS
 (ci-1)*16+list_position(list_transform(ends[(ci-1)*16+1:ci*16],lambda e:e>(value%total::UBIGINT)::BIGINT),true);
CREATE OR REPLACE TEMP MACRO _cpu_random_chr(value,ends,total,chunk_ends) AS
 _cpu_random_chr_at(value,ends,total,list_position(list_transform(chunk_ends,lambda e:e>(value%total::UBIGINT)::BIGINT),true));
CREATE OR REPLACE TEMP MACRO _compat_draw(value,g_bases,g_sizes,g_ends,total_size,g_chunks) AS
 _compat_draw_at(value,_cpu_random_chr(value,g_ends,total_size,g_chunks),g_bases,g_sizes,total_size);
CREATE OR REPLACE TEMP MACRO _compat_emit(a,chrom_i,start_pos,new_strand,accepted) AS
    _compat_acc(a.idx+1,0,false,0,0,list_append(a.out,
        struct_pack(id := a.idx,c := chrom_i::BIGINT,s := start_pos::BIGINT,
                    strand := new_strand::VARCHAR,ok := accepted::BOOLEAN)));
CREATE OR REPLACE TEMP MACRO _compat_step(a,d,mode,lengths,interval_len,total_size,target_n) AS
    CASE WHEN a.idx > target_n THEN a
         WHEN d.v >= (18446744073709551615::UBIGINT - 18446744073709551615::UBIGINT %
                      (CASE WHEN mode = 'random' AND a.waiting THEN 2 ELSE total_size END)::UBIGINT) THEN a
         WHEN mode = 'random' AND a.waiting THEN
             _compat_emit(a,a.pc,a.ps,CASE WHEN d.v % 2 = 1 THEN '+' ELSE '-' END,true)
         WHEN mode = 'random' THEN
             CASE WHEN d.pos + interval_len <= d.size
                  THEN _compat_acc(a.idx,0,true,d.gi,d.pos,a.out) ELSE a END
         WHEN a.tries + 1 > 1000 THEN _compat_emit(a,d.gi,d.pos,NULL,false)
         WHEN d.pos + lengths[a.idx] <= d.size THEN _compat_emit(a,d.gi,d.pos,NULL,true)
         ELSE _compat_acc(a.idx,a.tries+1,false,0,0,a.out)
    END;
CREATE OR REPLACE TEMP MACRO _compat_batch(values_in,carry,mode,lengths,interval_len,g_bases,g_sizes,g_ends,total_size,g_chunks,target_n) AS
    list_reduce(list_transform(values_in,lambda v: _compat_draw(v,g_bases,g_sizes,g_ends,total_size,g_chunks)),
        lambda a,d: _compat_step(a,d,mode,lengths,interval_len,total_size,target_n),carry);

CREATE OR REPLACE TEMP TABLE _compat_placements AS
WITH RECURSIVE seeded AS (
    SELECT state FROM _compat_mt_seed((SELECT seed FROM _compat_bed_seed))
),
batches(batch,state,carry) AS (
    SELECT 0,state,_compat_acc(1,0,false,0,0,_compat_output_empty()) FROM seeded
    UNION ALL
    SELECT b.batch+1,_compat_mt_next(b.state),
        _compat_batch(_compat_mt_temper(_compat_mt_next(b.state)),
            _compat_acc(b.carry.idx,b.carry.tries,b.carry.waiting,b.carry.pc,b.carry.ps,_compat_output_empty()),
            p.mode,p.lengths,p.interval_len,p.bases,p.sizes,p.ends,p.total_size,p.chunk_ends,p.target_n)
    FROM batches b CROSS JOIN _compat_rng_params p WHERE b.carry.idx <= p.target_n
)
SELECT placed.* FROM batches,unnest(carry.out) AS t(placed);

SELECT g.chrom,p.s AS chromStart,p.s + r.interval_len AS chromEnd,p.id AS name,
       r.interval_len AS score,p.strand
FROM _compat_placements p CROSS JOIN _compat_rng_params r
JOIN (SELECT *,row_number() OVER (ORDER BY _row_id) AS chrom_i FROM genome) g ON g.chrom_i = p.c
WHERE p.ok ORDER BY p.id;
