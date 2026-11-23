-- Avoid speculative overflow in the no-retry proof; the exact fallback retains the original state machine.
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

-- Keep native input order. Native maxTries=1000 may skip records after 1001 draws.
CREATE OR REPLACE TEMP TABLE _compat_shuffle_inputs AS
SELECT *,row_number() OVER (ORDER BY _row_id) AS id FROM bed;
CREATE OR REPLACE TEMP TABLE _compat_rng_params AS
WITH arrays AS (
WITH bounds AS (
    SELECT *,sum(size) OVER (ORDER BY _row_id ROWS UNBOUNDED PRECEDING) AS end_pos FROM genome
)
SELECT 'shuffle' AS mode,
    0::BIGINT AS interval_len,(SELECT count(*) FROM bed) AS target_n,
    list((end_pos-size)::BIGINT ORDER BY _row_id) AS bases,
    list(size ORDER BY _row_id) AS sizes,list(end_pos::BIGINT ORDER BY _row_id) AS ends,
    sum(size)::BIGINT AS total_size FROM bounds
)
SELECT *,list_transform(range(16,len(ends)+16,16),lambda j:ends[least(j,len(ends))]) AS chunk_ends FROM arrays;

-- Store bounded length blocks, never one giant list scanned per recursion.
CREATE OR REPLACE TEMP TABLE _cpu_shuffle_length_blocks AS
WITH blocks AS (
 SELECT (id-1)//312 AS block_id,list((chromEnd-chromStart)::BIGINT ORDER BY id) AS lengths
 FROM _compat_shuffle_inputs GROUP BY block_id
)
SELECT block_id,list_concat(lengths,lead(lengths,1,[]::BIGINT[]) OVER(ORDER BY block_id)) AS lengths FROM blocks;
CREATE INDEX _cpu_shuffle_length_lookup ON _cpu_shuffle_length_blocks(block_id);
SET index_scan_percentage=1;
SET index_scan_max_count=100000000;

-- Each emitted record consumes one input ID. Its ID is implicit in emission
-- order; a signed 1..312 word index records placement and success exactly.
CREATE OR REPLACE TEMP MACRO _compact_acc(k,t,o) AS struct_pack(
 v:=0::UBIGINT,gi:=0::BIGINT,pos:=0::BIGINT,size:=0::BIGINT,word:=0::INTEGER,
 idx:=k::BIGINT,tries:=t::INTEGER,"out":=o);
CREATE OR REPLACE TEMP MACRO _compact_raw_at(value,ci,bases,sizes,total) AS
 struct_pack(v:=value::UBIGINT,gi:=ci::BIGINT,pos:=(value%total::UBIGINT)::BIGINT-bases[ci],size:=sizes[ci]::BIGINT);
CREATE OR REPLACE TEMP MACRO _compact_chr_at(value,ends,total,ci) AS
 (ci-1)*16+list_position(list_transform(ends[(ci-1)*16+1:ci*16],lambda e:e>(value%total::UBIGINT)::BIGINT),true);
CREATE OR REPLACE TEMP MACRO _compact_chr(value,ends,total,chunk_ends) AS
 _compact_chr_at(value,ends,total,list_position(list_transform(chunk_ends,lambda e:e>(value%total::UBIGINT)::BIGINT),true));
CREATE OR REPLACE TEMP MACRO _compact_raw(value,bases,sizes,ends,total,chunk_ends) AS
 _compact_raw_at(value,_compact_chr(value,ends,total,chunk_ends),bases,sizes,total);
CREATE OR REPLACE TEMP MACRO _compact_draw(r,j) AS struct_pack(
 v:=r.v,gi:=r.gi,pos:=r.pos,size:=r.size,word:=j::INTEGER,idx:=0::BIGINT,tries:=0::INTEGER,"out":=[]::INTEGER[]);
CREATE OR REPLACE TEMP MACRO _compact_emit(a,d,ok) AS
 _compact_acc(a.idx+1,0,list_append(a.out,CASE WHEN ok THEN d.word ELSE -d.word END));
CREATE OR REPLACE TEMP MACRO _compact_step(a,d,lengths,base,total,target) AS
 CASE WHEN a.idx>target THEN a
 WHEN d.v>=(18446744073709551615::UBIGINT-18446744073709551615::UBIGINT%total::UBIGINT) THEN a
 WHEN a.tries+1>1000 THEN _compact_emit(a,d,false)
 WHEN d.pos+lengths[a.idx-base+1]<=d.size THEN _compact_emit(a,d,true)
 ELSE _compact_acc(a.idx,a.tries+1,a.out) END;
-- Most blocks need no retries. Prove every draw succeeds for its exact input
-- length, then emit the same word indices directly; otherwise use the exact
-- sequential state machine, including carried retries and the 1001st draw.
CREATE OR REPLACE TEMP MACRO _compact_batch(raw,carry,lengths,base,total,target) AS
 CASE WHEN carry.tries<1000 AND list_bool_and(list_transform(range(1,len(raw)+1),lambda j:
   carry.idx+j-1>target OR (raw[j].v<(18446744073709551615::UBIGINT-18446744073709551615::UBIGINT%total::UBIGINT)
   AND lengths[j]<=raw[j].size-raw[j].pos)))
 THEN _compact_acc(least(carry.idx+len(raw),target+1),0,range(1,least(len(raw),target-carry.idx+1)+1)::INTEGER[])
 ELSE list_reduce(list_transform(range(1,len(raw)+1),lambda j:_compact_draw(raw[j],j)),
 lambda a,d:_compact_step(a,d,lengths,base,total,target),carry) END;
CREATE OR REPLACE TEMP TABLE _compat_placements AS
WITH RECURSIVE seeded AS (SELECT state FROM _compat_mt_seed((SELECT seed FROM _compat_bed_seed))),
batches(batch,state,carry,base_id,raw) AS (
 SELECT 0,state,_compact_acc(1,0,[]::INTEGER[]),1::BIGINT,
 []::STRUCT(v UBIGINT,gi BIGINT,pos BIGINT,size BIGINT)[] FROM seeded
 UNION ALL (
  WITH active AS MATERIALIZED (
   SELECT b.* FROM batches b CROSS JOIN _compat_rng_params p WHERE b.carry.idx<=p.target_n
  ), first_half AS MATERIALIZED (SELECT *,_compat_mt_first(state) AS f FROM active),
  next_state AS MATERIALIZED (SELECT batch,carry,_compat_mt_rest(state,f) AS state FROM first_half),
  draws AS MATERIALIZED (
   SELECT n.*,list_transform(_compat_mt_temper(state),lambda v:_compact_raw(v,p.bases,p.sizes,p.ends,p.total_size,p.chunk_ends)) AS raw,
   l.lengths[(n.carry.idx-1)%312+1:(n.carry.idx-1)%312+312] AS lengths,p.total_size,p.target_n
   FROM next_state n CROSS JOIN _compat_rng_params p
   JOIN _cpu_shuffle_length_blocks l ON l.block_id=(n.carry.idx-1)//312
  )
  SELECT batch+1,state,_compact_batch(raw,_compact_acc(carry.idx,carry.tries,[]::INTEGER[]),lengths,carry.idx,total_size,target_n),carry.idx,raw FROM draws
 )
)
SELECT (b.base_id+u.ord-1)::BIGINT AS id,(b.raw[abs(u.code)]).gi AS c,(b.raw[abs(u.code)]).pos AS s,
 NULL::VARCHAR AS strand,(u.code>0) AS ok
FROM batches b,unnest(b.carry.out) WITH ORDINALITY AS u(code,ord);

-- Inspect this temporary table for native "tried 1000 potential loci" omissions.
CREATE OR REPLACE TEMP TABLE bedtools_shuffle_failures AS
SELECT i.* FROM _compat_placements p JOIN _compat_shuffle_inputs i USING (id) WHERE NOT p.ok;
SELECT g.chrom,p.s AS chromStart,p.s + (i.chromEnd-i.chromStart) AS chromEnd,i.name,i.score,i.strand
FROM _compat_placements p JOIN _compat_shuffle_inputs i USING (id)
JOIN (SELECT *,row_number() OVER (ORDER BY _row_id) AS chrom_i FROM genome) g ON g.chrom_i = p.c
WHERE p.ok ORDER BY p.id;
