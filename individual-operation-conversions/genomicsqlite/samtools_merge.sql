-- GenomicSQLite 0.9.4 / SQLite SQL; use the bundled runtime.py helpers.
DROP TABLE IF EXISTS temp._merge_references;
CREATE TEMP TABLE _merge_references AS WITH all_refs AS(SELECT *,1 AS source FROM sam1_references UNION ALL SELECT *,2 FROM sam2_references),
first_refs AS(SELECT *,row_number() OVER(PARTITION BY RNAME ORDER BY source,ref_order) AS occurrence FROM all_refs)
SELECT RNAME,sequence_length,row_number() OVER(ORDER BY source,ref_order) AS ref_order FROM first_refs WHERE occurrence=1;
CREATE UNIQUE INDEX _merge_reference_name ON _merge_references(RNAME);
DROP TABLE IF EXISTS temp._merge_headers;
CREATE TEMP TABLE _merge_headers AS WITH all_headers AS(SELECT *,1 AS source FROM sam1_header UNION ALL SELECT *,2 FROM sam2_header),
ids AS(SELECT source,line,_row_id,substr(line,2,2) AS kind,gs_header(line,'ID') AS old_id FROM all_headers WHERE substr(line,1,3) IN('@RG','@PG'))
SELECT *,row_number() OVER(ORDER BY source,CASE WHEN kind='RG' THEN 0 ELSE 1 END,_row_id) AS idx FROM ids;
CREATE UNIQUE INDEX _merge_headers_idx ON _merge_headers(idx);
DROP TABLE IF EXISTS temp._merge_id_map;
CREATE TEMP TABLE _merge_id_map AS WITH RECURSIVE assigned(j,state) AS(
 SELECT 1,json_object('rng',((coalesce(gs_var('samtools_merge_seed'),cast(strftime('%s','now') AS INTEGER))&4294967295)<<16)|13070,'seen',json('[]'),'retry',0)
 UNION ALL SELECT a.j+CASE WHEN json_extract(gs_merge_candidate(json_extract(a.state,'$.rng'),json_extract(a.state,'$.seen'),h.kind,h.old_id,json_extract(a.state,'$.retry')),'$.collision') THEN 0 ELSE 1 END,
 json_object('rng',json_extract(gs_merge_candidate(json_extract(a.state,'$.rng'),json_extract(a.state,'$.seen'),h.kind,h.old_id,json_extract(a.state,'$.retry')),'$.rng'),'seen',json(CASE WHEN json_extract(gs_merge_candidate(json_extract(a.state,'$.rng'),json_extract(a.state,'$.seen'),h.kind,h.old_id,json_extract(a.state,'$.retry')),'$.collision') THEN json_extract(a.state,'$.seen') ELSE json_insert(json_extract(a.state,'$.seen'),'$[#]',h.kind||':'||json_extract(gs_merge_candidate(json_extract(a.state,'$.rng'),json_extract(a.state,'$.seen'),h.kind,h.old_id,json_extract(a.state,'$.retry')),'$.candidate')) END),
 'retry',json_extract(gs_merge_candidate(json_extract(a.state,'$.rng'),json_extract(a.state,'$.seen'),h.kind,h.old_id,json_extract(a.state,'$.retry')),'$.collision'),'emitted',CASE WHEN NOT json_extract(gs_merge_candidate(json_extract(a.state,'$.rng'),json_extract(a.state,'$.seen'),h.kind,h.old_id,json_extract(a.state,'$.retry')),'$.collision') THEN h.idx END,'mapped',json_extract(gs_merge_candidate(json_extract(a.state,'$.rng'),json_extract(a.state,'$.seen'),h.kind,h.old_id,json_extract(a.state,'$.retry')),'$.candidate')) FROM assigned a JOIN _merge_headers h ON h.idx=a.j
) SELECT h.*,json_extract(a.state,'$.mapped') AS new_id FROM assigned a JOIN _merge_headers h ON h.idx=json_extract(a.state,'$.emitted');
CREATE UNIQUE INDEX _merge_id_mapping ON _merge_id_map(source,kind,old_id);
DROP TABLE IF EXISTS temp._merge_records;
CREATE TEMP TABLE _merge_records AS WITH records AS(SELECT *,1 AS source,_row_id-(SELECT min(_row_id) FROM sam1)+1 AS input_id FROM sam1
 UNION ALL SELECT *,2,_row_id-(SELECT min(_row_id) FROM sam2)+1 FROM sam2)
SELECT a.QNAME,a.FLAG,a.RNAME,a.POS,a.MAPQ,a.CIGAR,CASE WHEN a.RNEXT=a.RNAME AND a.RNAME!='*' THEN '=' ELSE a.RNEXT END AS RNEXT,a.PNEXT,a.TLEN,a.SEQ,a.QUAL,gs_tags_edit(a.tags,'["RG","PG"]',json_array(CASE WHEN rg.new_id IS NOT NULL THEN 'RG:Z:'||rg.new_id END,CASE WHEN pg.new_id IS NOT NULL THEN 'PG:Z:'||pg.new_id END)) AS tags,a._row_id,a.source,a.input_id,coalesce(r.ref_order,4294967296) AS _tid,(a.FLAG&16) AS _reverse
FROM records a LEFT JOIN _merge_references r USING(RNAME)
LEFT JOIN _merge_id_map rg ON rg.source=a.source AND rg.kind='RG' AND rg.old_id=gs_tag(a.tags,'RG')
LEFT JOIN _merge_id_map pg ON pg.source=a.source AND pg.kind='PG' AND pg.old_id=gs_tag(a.tags,'PG');
CREATE UNIQUE INDEX _merge_records_id ON _merge_records(source,input_id);
CREATE INDEX _merge_records_coordinates ON _merge_records(_tid,POS,_reverse,source,input_id);
DROP TABLE IF EXISTS temp.samtools_merge_header;
CREATE TEMP TABLE samtools_merge_header AS WITH headers AS(SELECT *,1 AS source FROM sam1_header UNION ALL SELECT *,2 FROM sam2_header),
hd AS(SELECT *,row_number() OVER(ORDER BY source,_row_id) AS chosen FROM headers WHERE substr(line,1,4)='@HD'||char(9)),
sq AS(SELECT h.line,r.ref_order,row_number() OVER(PARTITION BY r.RNAME ORDER BY h.source,h._row_id) AS chosen FROM _merge_references r JOIN headers h ON substr(h.line,1,4)='@SQ'||char(9) AND gs_header(h.line,'SN')=r.RNAME),
fixed AS(SELECT m.kind,m.idx,gs_header_edit(m.line,m.new_id,coalesce(p.new_id,gs_header(m.line,CASE WHEN m.kind='RG' THEN 'PG' ELSE 'PP' END))) AS line
 FROM _merge_id_map m LEFT JOIN _merge_id_map p ON p.source=m.source AND p.kind='PG' AND p.old_id=gs_header(m.line,CASE WHEN m.kind='RG' THEN 'PG' ELSE 'PP' END)),
lines AS(SELECT line,0 AS section,_row_id AS ord FROM hd WHERE chosen=1
 UNION ALL SELECT line,1,ref_order FROM sq WHERE chosen=1
 UNION ALL SELECT line,CASE WHEN kind='RG' THEN 2 ELSE 3 END,idx FROM fixed
 UNION ALL SELECT line,4,source*1000000000+_row_id FROM headers WHERE substr(line,1,3)='@CO')
SELECT line,row_number() OVER(ORDER BY section,ord) AS _row_id FROM lines;
DROP TABLE IF EXISTS temp._merge_sorted;
CREATE TEMP TABLE _merge_sorted AS WITH refs AS(SELECT *,1 AS source FROM sam1_references UNION ALL SELECT *,2 FROM sam2_references),
remapped AS(SELECT m.ref_order AS k,lag(m.ref_order) OVER(PARTITION BY r.source ORDER BY r.ref_order) AS previous FROM refs r JOIN _merge_references m USING(RNAME))
SELECT NOT EXISTS(SELECT 1 FROM remapped WHERE k<=previous) AS monotonic;
WITH RECURSIVE emitted(step,ai,bi,source,input_id) AS(
 SELECT 0,1,1,NULL,NULL WHERE NOT(SELECT monotonic FROM _merge_sorted)
 UNION ALL SELECT e.step+1,e.ai+CASE WHEN (a.input_id IS NOT NULL AND (b.input_id IS NULL OR (a._tid,a.POS,a._reverse)<=(b._tid,b.POS,b._reverse))) THEN 1 ELSE 0 END,e.bi+CASE WHEN (a.input_id IS NOT NULL AND (b.input_id IS NULL OR (a._tid,a.POS,a._reverse)<=(b._tid,b.POS,b._reverse))) THEN 0 ELSE 1 END,
 CASE WHEN (a.input_id IS NOT NULL AND (b.input_id IS NULL OR (a._tid,a.POS,a._reverse)<=(b._tid,b.POS,b._reverse))) THEN 1 ELSE 2 END,CASE WHEN (a.input_id IS NOT NULL AND (b.input_id IS NULL OR (a._tid,a.POS,a._reverse)<=(b._tid,b.POS,b._reverse))) THEN e.ai ELSE e.bi END
 FROM emitted e LEFT JOIN _merge_records a ON a.source=1 AND a.input_id=e.ai LEFT JOIN _merge_records b ON b.source=2 AND b.input_id=e.bi WHERE a.input_id IS NOT NULL OR b.input_id IS NOT NULL
),result AS(
 SELECT QNAME,FLAG,RNAME,POS,MAPQ,CIGAR,RNEXT,PNEXT,TLEN,SEQ,QUAL,tags,row_number() OVER(ORDER BY _tid,POS,_reverse,source,input_id) AS ord FROM _merge_records WHERE (SELECT monotonic FROM _merge_sorted)
 UNION ALL SELECT r.QNAME,r.FLAG,r.RNAME,r.POS,r.MAPQ,r.CIGAR,r.RNEXT,r.PNEXT,r.TLEN,r.SEQ,r.QUAL,r.tags,e.step FROM emitted e JOIN _merge_records r ON r.source=e.source AND r.input_id=e.input_id
) SELECT QNAME,FLAG,RNAME,POS,MAPQ,CIGAR,RNEXT,PNEXT,TLEN,SEQ,QUAL,tags FROM result ORDER BY ord;
