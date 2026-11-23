-- GenomicSQLite 0.9.4 / SQLite SQL; use the bundled runtime.py helpers.
-- @fixmate-input: runtime prefers separately loaded sam_fixmate when available.
SELECT gs_require(NOT EXISTS(SELECT 1 FROM sam_header WHERE substr(line,1,4)='@HD'||char(9) AND gs_header(line,'SO')='coordinate'),'Coordinate sorted, require grouped/sorted by queryname');
DROP TABLE IF EXISTS temp._fixmate_sanitized;
CREATE TEMP TABLE _fixmate_sanitized AS SELECT s._row_id,gs_sanitize(s.FLAG,s.RNAME,s.POS,s.MAPQ,s.CIGAR,s.tags,r.sequence_length) AS cleaned FROM sam s LEFT JOIN sam_references r USING(RNAME);
DROP TABLE IF EXISTS temp._fixmate_clean;
CREATE TEMP TABLE _fixmate_clean AS SELECT s._row_id,s.QNAME,json_extract(c.cleaned,'$.FLAG') AS FLAG,json_extract(c.cleaned,'$.RNAME') AS RNAME,
 json_extract(c.cleaned,'$.POS') AS POS,json_extract(c.cleaned,'$.MAPQ') AS MAPQ,json_extract(c.cleaned,'$.CIGAR') AS CIGAR,s.RNEXT,s.PNEXT,s.TLEN,s.SEQ,s.QUAL,
 json_extract(c.cleaned,'$.tags') AS tags FROM sam s JOIN _fixmate_sanitized c USING(_row_id);
CREATE UNIQUE INDEX _fixmate_clean_id ON _fixmate_clean(_row_id);
WITH clean AS(SELECT * FROM _fixmate_clean),primary_marks AS(
 SELECT *,lead(_row_id) OVER(ORDER BY _row_id) AS next_primary,CASE WHEN lag(QNAME) OVER(ORDER BY _row_id)=QNAME THEN 0 ELSE 1 END AS new_run FROM clean WHERE (FLAG&(256|2048))=0
),primary_runs AS(SELECT *,sum(new_run) OVER(ORDER BY _row_id ROWS UNBOUNDED PRECEDING) AS run_id FROM primary_marks),
primary_order AS(SELECT *,row_number() OVER(PARTITION BY run_id ORDER BY _row_id) AS rn FROM primary_runs),paired AS(
 SELECT a.*,b._row_id AS mate_id,b.FLAG AS mf,b.RNAME AS mr,b.POS AS mp,b.CIGAR AS mc,b.MAPQ AS mq,
 a.POS-1+CASE WHEN a.FLAG&16 THEN gs_cigar_span(a.CIGAR) ELSE 0 END AS five,
 b.POS-1+CASE WHEN b.FLAG&16 THEN gs_cigar_span(b.CIGAR) ELSE 0 END AS mate_five
 FROM primary_order a LEFT JOIN primary_order b ON a.run_id=b.run_id AND b.rn=a.rn+CASE WHEN a.rn%2=1 THEN 1 ELSE -1 END
),synced AS(
 SELECT *,CASE WHEN mate_id IS NULL THEN FLAG&~(1|2|32) ELSE ((FLAG|1)&~32)|CASE WHEN mf&16 THEN 32 ELSE 0 END|CASE WHEN mf&4 THEN 8 ELSE 0 END END AS new_flag,
 CASE WHEN mate_id IS NOT NULL AND FLAG&4 AND (mf&4)=0 THEN mr ELSE RNAME END AS new_ref,
 CASE WHEN mate_id IS NOT NULL AND FLAG&4 AND (mf&4)=0 THEN mp ELSE POS END AS new_pos,
 CASE WHEN mate_id IS NOT NULL AND mf&4 AND (FLAG&4)=0 THEN RNAME ELSE mr END AS mate_ref,
 CASE WHEN mate_id IS NOT NULL AND mf&4 AND (FLAG&4)=0 THEN POS ELSE mp END AS mate_pos,
 CASE WHEN mate_id IS NOT NULL THEN max(_row_id,mate_id) ELSE coalesce(next_primary,(SELECT max(_row_id)+1 FROM sam)) END AS emit_at FROM paired
),records AS(
 SELECT QNAME,CASE WHEN mate_id IS NOT NULL AND NOT(RNAME=mr AND (FLAG&4)=0 AND (mf&4)=0 AND
 CASE WHEN five<mate_five OR (five=mate_five AND _row_id<mate_id) THEN (FLAG&16)=0 AND (mf&16)!=0 ELSE (mf&16)=0 AND (FLAG&16)!=0 END) THEN new_flag&~2 ELSE new_flag END AS FLAG,
 CASE WHEN mate_id IS NULL AND next_primary IS NULL AND new_flag&4 THEN '*' ELSE new_ref END AS RNAME,
 CASE WHEN mate_id IS NULL AND next_primary IS NULL AND new_flag&4 THEN 0 ELSE new_pos END AS POS,MAPQ,CIGAR,
 CASE WHEN mate_id IS NULL OR mate_ref='*' THEN '*' WHEN mate_ref=new_ref THEN '=' ELSE mate_ref END AS RNEXT,coalesce(mate_pos,0) AS PNEXT,
 CASE WHEN mate_id IS NOT NULL AND new_ref=mate_ref AND (new_flag&(4|8))=0 AND (mf&(4|8))=0 THEN mate_five-five ELSE 0 END AS TLEN,SEQ,QUAL,
 CASE WHEN mate_id IS NULL THEN tags ELSE gs_tags_edit(tags,json_array(CASE WHEN (mf&4)=0 THEN 'MQ' END,CASE WHEN (FLAG&4)=0 OR (mf&4)=0 THEN 'MC' END),
 json_array(CASE WHEN (mf&4)=0 THEN 'MQ:i:'||mq END,CASE WHEN (FLAG&4)=0 OR (mf&4)=0 THEN 'MC:Z:'||mc END)) END AS tags,emit_at,_row_id FROM synced
 UNION ALL SELECT QNAME,FLAG,RNAME,POS,MAPQ,CIGAR,RNEXT,PNEXT,TLEN,SEQ,QUAL,tags,_row_id,_row_id FROM clean WHERE (FLAG&(256|2048))!=0
) SELECT QNAME,FLAG,RNAME,POS,MAPQ,CIGAR,RNEXT,PNEXT,TLEN,SEQ,QUAL,tags FROM records ORDER BY emit_at,_row_id;
