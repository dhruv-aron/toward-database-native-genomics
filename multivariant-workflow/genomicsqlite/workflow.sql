.bail on
.load "@EXTENSION@"
.open "file:@DATABASE@?vfs=zstd&outer_cache_size=-65536&threads=8&mode=ro&outer_page_size=32768&level=6"
PRAGMA page_size=16384; PRAGMA cache_size=-983040; PRAGMA journal_mode=MEMORY; PRAGMA max_page_count=2147483646; PRAGMA secure_delete=ON; PRAGMA threads=8;
.output /dev/null
PRAGMA temp_store=FILE;
CREATE TEMP TABLE assertions (ok INTEGER CHECK(ok=1));
INSERT INTO assertions SELECT NOT EXISTS(SELECT 1 FROM raw_variants WHERE start0 IS NULL OR end0 IS NULL OR start0<0 OR end0<>start0+1);
INSERT INTO assertions SELECT NOT EXISTS(SELECT 1 FROM gene_tss WHERE start0 IS NULL OR end0 IS NULL OR start0<0 OR end0<>start0+1);
CREATE TEMP TABLE library_sizes AS
WITH counts AS (SELECT sample_id,count(alignment_id) AS retained_alignment_count
            FROM alignments WHERE mapq>=30 AND (flag & 3852)=0 AND start0>=0 AND end0>start0 GROUP BY sample_id)
            SELECT s.sample_id,coalesce(c.retained_alignment_count,0) AS retained_alignment_count
            FROM samples s LEFT JOIN counts c USING(sample_id);
INSERT INTO assertions SELECT NOT EXISTS(SELECT 1 FROM library_sizes WHERE retained_alignment_count=0);
CREATE TEMP TABLE peaks AS
WITH unique_peaks AS (SELECT DISTINCT chrom,start0,end0 FROM raw_peaks),
            preceding AS (SELECT *,max(end0) OVER (PARTITION BY chrom ORDER BY start0,end0
            ROWS BETWEEN UNBOUNDED PRECEDING AND 1 PRECEDING) AS previous_end FROM unique_peaks),
            grouped AS (SELECT *,sum(CASE WHEN previous_end IS NULL OR start0>previous_end THEN 1 ELSE 0 END)
            OVER (PARTITION BY chrom ORDER BY start0,end0 ROWS UNBOUNDED PRECEDING) AS group_id FROM preceding)
            SELECT chrom,min(start0) AS start0,max(end0) AS end0,
            chrom||':'||min(start0)||':'||max(end0) AS peak_id FROM grouped GROUP BY chrom,group_id;
CREATE TEMP TABLE coverage AS
WITH hits AS (SELECT p.peak_id,a.sample_id,count(a.alignment_id) AS alignment_count
            FROM peaks p CROSS JOIN alignments a ON a.rowid IN genomic_range_rowids('alignments',p.chrom,p.start0,p.end0)
            WHERE CAST(a.chrom AS BLOB)=CAST(p.chrom AS BLOB) AND a.start0<p.end0 AND a.end0>p.start0
            AND a.mapq>=30 AND (a.flag & 3852)=0 AND a.start0>=0 AND a.end0>a.start0 GROUP BY p.peak_id,a.sample_id)
            SELECT p.peak_id,p.chrom,p.start0,p.end0,s.sample_id,coalesce(h.alignment_count,0) AS alignment_count
            FROM peaks p CROSS JOIN samples s LEFT JOIN hits h ON h.peak_id=p.peak_id AND h.sample_id=s.sample_id;
CREATE TEMP TABLE sample_scores AS
SELECT v.*,s.cell_type,s.replicate_id,l.retained_alignment_count,
            1e9*v.alignment_count/(1.0*l.retained_alignment_count*(v.end0-v.start0)) AS rpkm
            FROM coverage v JOIN library_sizes l USING(sample_id) JOIN samples s USING(sample_id);
CREATE TEMP TABLE group_scores AS
SELECT cell_type,peak_id,chrom,start0,end0,count(*) AS replicate_count,
                sum(alignment_count) AS total_count,avg(rpkm) AS mean_rpkm,min(rpkm) AS min_rpkm,max(rpkm) AS max_rpkm,
                sum(CASE WHEN alignment_count>=10 AND rpkm>=1.0 THEN 1 ELSE 0 END) AS supported_replicates
                FROM sample_scores GROUP BY cell_type,peak_id,chrom,start0,end0;
CREATE TEMP TABLE replicate_support AS
SELECT t.peak_id,t.supported_replicates AS target_supported_replicates,
                h.supported_replicates AS comparator_supported_replicates FROM group_scores t JOIN group_scores h USING(peak_id)
                WHERE t.cell_type='K562' AND h.cell_type='HepG2';
CREATE TEMP TABLE peak_scores AS
SELECT t.peak_id,t.chrom,t.start0,t.end0,t.total_count AS target_count,h.total_count AS comparator_count,
                t.mean_rpkm AS target_rpkm,h.mean_rpkm AS comparator_rpkm,
                (t.mean_rpkm+0.1)/(h.mean_rpkm+0.1) AS ratio
                FROM group_scores t JOIN group_scores h USING(peak_id) WHERE t.cell_type='K562' AND h.cell_type='HepG2';
CREATE TEMP TABLE selected_peaks AS
SELECT p.* FROM peak_scores p WHERE target_count>=10 AND target_rpkm>=1.0
            AND ratio>4.0 AND p.peak_id IN (SELECT peak_id FROM replicate_support WHERE target_supported_replicates>=2);
CREATE UNIQUE INDEX temp.selected_idx ON selected_peaks(peak_id);
CREATE TEMP TABLE candidates AS
SELECT v.variant_id,v.chrom,v.start0 AS variant_start0,v.end0 AS variant_end0,v.ref,v.alt,v.af,p.peak_id
            FROM selected_peaks p CROSS JOIN raw_variants v ON v.rowid IN genomic_range_rowids('raw_variants',p.chrom,p.start0,p.end0)
            WHERE CAST(v.chrom AS BLOB)=CAST(p.chrom AS BLOB) AND v.start0<p.end0 AND v.end0>p.start0
            AND v.filter_status='PASS' AND v.ref IN ('A','C','G','T') AND v.alt IN ('A','C','G','T') AND v.ref<>v.alt
            AND v.af_valid AND v.af BETWEEN 0 AND 0.01;
CREATE INDEX temp.candidates_idx ON candidates(variant_id,peak_id);
CREATE TEMP TABLE gene_positions AS
SELECT DISTINCT chrom,start0 AS tss_pos FROM gene_tss;
CREATE UNIQUE INDEX temp.positions_idx ON gene_positions(chrom,tss_pos);
CREATE TEMP TABLE nearest_loci AS
WITH loci AS (SELECT DISTINCT chrom,variant_start0 FROM candidates), lookups AS (
            SELECT v.*,(SELECT max(tss_pos) FROM gene_positions g WHERE g.chrom=v.chrom AND g.tss_pos<=v.variant_start0) AS left_pos,
            (SELECT min(tss_pos) FROM gene_positions g WHERE g.chrom=v.chrom AND g.tss_pos>=v.variant_start0) AS right_pos FROM loci v)
            SELECT *,min(coalesce(variant_start0-left_pos,9223372036854775807),
            coalesce(right_pos-variant_start0,9223372036854775807)) AS distance FROM lookups;
CREATE TEMP TABLE nearest_hit_positions AS
SELECT chrom,variant_start0,left_pos AS tss_pos,distance FROM nearest_loci
            WHERE left_pos IS NOT NULL AND variant_start0-left_pos=distance UNION ALL
            SELECT chrom,variant_start0,right_pos AS tss_pos,distance FROM nearest_loci
            WHERE right_pos IS NOT NULL AND right_pos-variant_start0=distance AND right_pos IS NOT left_pos;
CREATE TEMP TABLE nearest_genes AS
SELECT c.variant_id,c.peak_id,g.gene_id,h.distance FROM candidates c
            JOIN nearest_hit_positions h ON c.chrom=h.chrom AND c.variant_start0=h.variant_start0
            JOIN gene_tss g ON g.chrom=h.chrom AND g.start0=h.tss_pos;
CREATE TEMP TABLE final_detail AS
SELECT c.variant_id,c.chrom,c.variant_start0,c.ref,c.alt,c.af,c.peak_id,p.start0 AS peak_start0,
            p.end0 AS peak_end0,p.target_count,p.comparator_count,p.target_rpkm,p.comparator_rpkm,p.ratio,
            g.gene_id,g.gene_name,g.gene_type,g.strand,g.start0 AS tss_start0,g.end0 AS tss_end0,n.distance
            FROM nearest_genes n JOIN candidates c ON n.variant_id=c.variant_id AND n.peak_id=c.peak_id
            JOIN selected_peaks p ON c.peak_id=p.peak_id JOIN gene_tss g ON n.gene_id=g.gene_id
            WHERE n.distance<=50000;
.mode tabs
.headers off
.nullvalue \N
.output "@OUTPUT@/detailed.tsv"
.print "variant_id	chrom	variant_start0	ref	alt	af	peak_id	peak_start0	peak_end0	target_count	comparator_count	target_rpkm	comparator_rpkm	ratio	gene_id	gene_name	gene_type	strand	tss_start0	tss_end0	distance"
SELECT d.variant_id,d.chrom,d.variant_start0,d.ref,d.alt,printf('%.17g',d.af) AS af,d.peak_id,d.peak_start0,d.peak_end0,d.target_count,d.comparator_count,printf('%.17g',d.target_rpkm) AS target_rpkm,printf('%.17g',d.comparator_rpkm) AS comparator_rpkm,printf('%.17g',d.ratio) AS ratio,d.gene_id,d.gene_name,d.gene_type,d.strand,d.tss_start0,d.tss_end0,d.distance FROM final_detail d
            JOIN chromosomes ch USING(chrom) ORDER BY ch.chrom_order,d.variant_start0,d.variant_id,d.peak_start0,d.peak_id,d.distance,d.gene_id;
.output /dev/null
.output "@OUTPUT@/genes.tsv"
.print "gene_id	gene_name	gene_type	distinct_variants	variant_peak_gene_pairs"
SELECT gene_id,gene_name,gene_type,count(DISTINCT variant_id) AS distinct_variants,
            count(*) AS variant_peak_gene_pairs FROM final_detail GROUP BY gene_id,gene_name,gene_type ORDER BY gene_id;
.output /dev/null
.output "@OUTPUT@/variant_rejections.tsv"
.print "reason	count"
SELECT reason,count(*) AS count FROM (SELECT CASE WHEN filter_status<>'PASS' THEN 'not_exact_PASS'
            WHEN ref NOT IN ('A','C','G','T') OR alt NOT IN ('A','C','G','T') OR ref=alt THEN 'not_biallelic_ACGT_SNP'
            WHEN NOT af_valid THEN 'missing_or_invalid_AF' WHEN af>0.01 THEN 'AF_above_cutoff' ELSE NULL END AS reason
            FROM raw_variants) v WHERE reason IS NOT NULL GROUP BY reason ORDER BY reason;
.output /dev/null
.output "@OUTPUT@/sample_scores.tsv"
.print "sample_id	cell_type	replicate_id	peak_id	chrom	start0	end0	alignment_count	retained_alignment_count	rpkm"
SELECT sample_id,cell_type,replicate_id,peak_id,chrom,start0,end0,alignment_count,retained_alignment_count,rpkm FROM sample_scores ORDER BY sample_id,peak_id;
.output /dev/null
.output "@OUTPUT@/group_scores.tsv"
.print "cell_type	peak_id	chrom	start0	end0	replicate_count	total_count	mean_rpkm	min_rpkm	max_rpkm	supported_replicates"
SELECT * FROM group_scores ORDER BY cell_type,peak_id;
.output /dev/null
.output "@OUTPUT@/replicate_support.tsv"
.print "peak_id	target_supported_replicates	comparator_supported_replicates"
SELECT * FROM replicate_support ORDER BY peak_id;
.output /dev/null
.output "@OUTPUT@/libraries.tsv"
.print "sample_id	retained_alignment_count"
SELECT * FROM library_sizes ORDER BY sample_id;
.output /dev/null
