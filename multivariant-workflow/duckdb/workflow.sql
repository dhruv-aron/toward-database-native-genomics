SET threads=8;
SET memory_limit='40GB';
SET temp_directory='@OUTPUT@/spill';
SELECT CASE WHEN EXISTS(SELECT 1 FROM raw_variants WHERE start0 IS NULL OR end0 IS NULL OR start0<0 OR end0<>start0+1)
      THEN error('Optimized workflow requires canonical one-base variant intervals') ELSE 1 END;
    SELECT CASE WHEN EXISTS(SELECT 1 FROM gene_tss WHERE start0 IS NULL OR end0 IS NULL OR start0<0 OR end0<>start0+1)
      THEN error('Optimized workflow requires canonical one-base gene TSS intervals') ELSE 1 END;
    CREATE TEMP TABLE filtered_alignments AS
SELECT sample_id,chrom,start0,end0,
          (alignment_id IS NOT NULL)::BIGINT AS count_weight FROM alignments WHERE mapq>=30 AND (flag & 3852)=0 AND start0>=0 AND end0>start0;
CREATE TEMP TABLE library_sizes AS
SELECT s.sample_id,coalesce(sum(a.count_weight),0)::BIGINT AS retained_alignment_count
          FROM samples s LEFT JOIN filtered_alignments a USING(sample_id) GROUP BY s.sample_id;
SELECT CASE WHEN EXISTS(SELECT 1 FROM library_sizes WHERE retained_alignment_count=0) THEN error('Zero retained library size in configured chromosome scope') ELSE 1 END;
CREATE TEMP TABLE peaks AS
WITH unique_peaks AS (
        SELECT DISTINCT chrom,start0,end0 FROM raw_peaks
    ), preceding AS (
        SELECT *,max(end0) OVER (PARTITION BY chrom ORDER BY start0,end0
          ROWS BETWEEN UNBOUNDED PRECEDING AND 1 PRECEDING) AS previous_end
        FROM unique_peaks
    ), grouped AS (
        SELECT *,sum(CASE WHEN previous_end IS NULL OR start0>previous_end THEN 1 ELSE 0 END)
          OVER (PARTITION BY chrom ORDER BY start0,end0 ROWS UNBOUNDED PRECEDING) AS group_id
        FROM preceding
    ), merged AS (
        SELECT chrom,min(start0)::BIGINT AS start0,max(end0)::BIGINT AS end0
        FROM grouped GROUP BY chrom,group_id
    )
    SELECT chrom,start0,end0,chrom||':'||start0||':'||end0 AS peak_id,
      row_number() OVER (PARTITION BY chrom ORDER BY start0,end0)::BIGINT AS peak_index
    FROM merged;
SELECT CASE WHEN EXISTS(SELECT 1 FROM (
      SELECT start0,max(end0) OVER (PARTITION BY chrom ORDER BY start0,end0
        ROWS BETWEEN UNBOUNDED PRECEDING AND 1 PRECEDING) AS preceding_end FROM peaks
      ) p WHERE start0<preceding_end) THEN error('Optimized point overlap requires disjoint merged peaks') ELSE 1 END;
    CREATE TEMP TABLE coverage_span_groups AS
SELECT a.sample_id,a.chrom,
                first_peak.peak_index AS first_index,last_peak.peak_index AS last_index,
                sum(a.count_weight)::BIGINT AS alignment_weight
              FROM filtered_alignments a
              ASOF LEFT JOIN peaks first_peak ON a.chrom=first_peak.chrom AND a.start0<first_peak.end0
              ASOF LEFT JOIN peaks last_peak ON a.chrom=last_peak.chrom AND a.end0>last_peak.start0
              WHERE first_peak.peak_index IS NOT NULL AND last_peak.peak_index IS NOT NULL
                AND first_peak.peak_index<=last_peak.peak_index
              GROUP BY a.sample_id,a.chrom,first_peak.peak_index,last_peak.peak_index;
CREATE TEMP TABLE coverage AS
WITH events AS (
                SELECT sample_id,chrom,first_index AS peak_index,alignment_weight AS delta FROM coverage_span_groups
                UNION ALL
                SELECT sample_id,chrom,last_index+1 AS peak_index,-alignment_weight AS delta FROM coverage_span_groups
              ), deltas AS (
                SELECT sample_id,chrom,peak_index,sum(delta)::BIGINT AS delta
                FROM events GROUP BY sample_id,chrom,peak_index
              )
              SELECT p.peak_id,p.chrom,p.start0,p.end0,s.sample_id,
                sum(coalesce(d.delta,0)) OVER (PARTITION BY s.sample_id,p.chrom ORDER BY p.peak_index
                  ROWS UNBOUNDED PRECEDING)::BIGINT AS alignment_count
              FROM peaks p CROSS JOIN samples s LEFT JOIN deltas d
                ON d.sample_id=s.sample_id AND d.chrom=p.chrom AND d.peak_index=p.peak_index;
DROP TABLE filtered_alignments;
DROP TABLE coverage_span_groups;
CREATE TEMP TABLE sample_scores AS
SELECT v.*,s.cell_type,s.replicate_id,l.retained_alignment_count,
                    1e9*v.alignment_count::DOUBLE/(l.retained_alignment_count::DOUBLE*(v.end0-v.start0)::DOUBLE) AS rpkm
                    FROM coverage v JOIN library_sizes l USING(sample_id) JOIN samples s USING(sample_id);
DROP TABLE coverage;
CREATE TEMP TABLE group_scores AS
SELECT cell_type,peak_id,chrom,start0,end0,
                    count(*)::BIGINT AS replicate_count,sum(alignment_count)::BIGINT AS total_count,
                    avg(rpkm) AS mean_rpkm,min(rpkm) AS min_rpkm,max(rpkm) AS max_rpkm,
                    count(*) FILTER (WHERE alignment_count>=10 AND rpkm>=1.0)::BIGINT AS supported_replicates
                    FROM sample_scores GROUP BY cell_type,peak_id,chrom,start0,end0;
CREATE TEMP TABLE replicate_support AS
SELECT t.peak_id,t.supported_replicates AS target_supported_replicates,
                    h.supported_replicates AS comparator_supported_replicates
                    FROM group_scores t JOIN group_scores h USING(peak_id)
                    WHERE t.cell_type='K562' AND h.cell_type='HepG2';
CREATE TEMP TABLE peak_scores AS
SELECT t.peak_id,t.chrom,t.start0,t.end0,t.total_count AS target_count,h.total_count AS comparator_count,
                t.mean_rpkm AS target_rpkm,h.mean_rpkm AS comparator_rpkm,
                (t.mean_rpkm+0.1)/(h.mean_rpkm+0.1) AS ratio
                FROM group_scores t JOIN group_scores h USING(peak_id)
                WHERE t.cell_type='K562' AND h.cell_type='HepG2';
CREATE TEMP TABLE selected_peaks AS
SELECT p.* FROM peak_scores p JOIN replicate_support r USING(peak_id)
                WHERE p.target_count>=10 AND p.target_rpkm>=1.0
                AND p.ratio>4.0 AND r.target_supported_replicates>=2;
CREATE TEMP VIEW rare_variants AS
SELECT * FROM raw_variants WHERE filter_status='PASS' AND ref IN ('A','C','G','T') AND alt IN ('A','C','G','T') AND ref<>alt AND af_valid AND isfinite(af) AND af BETWEEN 0 AND 0.01;
CREATE TEMP VIEW eligible_genes AS
SELECT * FROM gene_tss ;
CREATE TEMP TABLE candidates AS
SELECT v.variant_id,v.chrom,v.start0 AS variant_start0,v.end0 AS variant_end0,
            v.ref,v.alt,v.af,p.peak_id
          FROM rare_variants v ASOF JOIN selected_peaks p ON v.chrom=p.chrom AND v.start0>=p.start0
          WHERE v.start0<p.end0;
CREATE TEMP TABLE gene_positions AS
SELECT DISTINCT chrom,start0 AS tss_pos FROM eligible_genes;
CREATE TEMP TABLE nearest_loci AS
WITH loci AS (SELECT DISTINCT chrom,variant_start0 FROM candidates), lookups AS (
            SELECT v.chrom,v.variant_start0,l.tss_pos AS left_pos,r.tss_pos AS right_pos
            FROM loci v ASOF LEFT JOIN gene_positions l ON v.chrom=l.chrom AND v.variant_start0>=l.tss_pos
              ASOF LEFT JOIN gene_positions r ON v.chrom=r.chrom AND v.variant_start0<=r.tss_pos
          )
          SELECT *,least(coalesce(variant_start0-left_pos,9223372036854775807),
            coalesce(right_pos-variant_start0,9223372036854775807))::BIGINT AS distance FROM lookups;
CREATE TEMP VIEW nearest_hit_positions AS
SELECT chrom,variant_start0,left_pos AS tss_pos,distance FROM nearest_loci
            WHERE left_pos IS NOT NULL AND variant_start0-left_pos=distance
          UNION ALL
          SELECT chrom,variant_start0,right_pos AS tss_pos,distance FROM nearest_loci
            WHERE right_pos IS NOT NULL AND right_pos-variant_start0=distance AND right_pos IS DISTINCT FROM left_pos;
CREATE TEMP TABLE nearest_genes AS
SELECT c.variant_id,c.peak_id,g.gene_id,h.distance
          FROM candidates c JOIN nearest_hit_positions h ON c.chrom=h.chrom AND c.variant_start0=h.variant_start0
          JOIN eligible_genes g ON g.chrom=h.chrom AND g.start0=h.tss_pos;
CREATE TEMP TABLE final_detail AS
SELECT c.variant_id,c.chrom,c.variant_start0,c.ref,c.alt,c.af,
            c.peak_id,p.start0 AS peak_start0,p.end0 AS peak_end0,p.target_count,p.comparator_count,
            p.target_rpkm,p.comparator_rpkm,p.ratio,g.gene_id,g.gene_name,g.gene_type,g.strand,
            g.start0 AS tss_start0,g.end0 AS tss_end0,n.distance
          FROM nearest_genes n JOIN candidates c ON n.variant_id=c.variant_id AND n.peak_id=c.peak_id
          JOIN selected_peaks p ON c.peak_id=p.peak_id JOIN eligible_genes g ON n.gene_id=g.gene_id
          WHERE n.distance<=50000;
COPY (SELECT d.variant_id,d.chrom,d.variant_start0,d.ref,d.alt,d.af,d.peak_id,d.peak_start0,d.peak_end0,d.target_count,d.comparator_count,d.target_rpkm,d.comparator_rpkm,d.ratio,d.gene_id,d.gene_name,d.gene_type,d.strand,d.tss_start0,d.tss_end0,d.distance FROM final_detail d JOIN chromosomes ch USING(chrom) ORDER BY ch.chrom_order,d.variant_start0,d.variant_id,d.peak_start0,d.peak_id,d.distance,d.gene_id) TO '@OUTPUT@/detailed.tsv' (FORMAT CSV, DELIMITER '	', HEADER true, QUOTE '', ESCAPE '', NULL '\N');
COPY (SELECT gene_id,gene_name,gene_type,count(DISTINCT variant_id)::BIGINT AS distinct_variants,count(*)::BIGINT AS variant_peak_gene_pairs FROM final_detail GROUP BY gene_id,gene_name,gene_type ORDER BY gene_id) TO '@OUTPUT@/genes.tsv' (FORMAT CSV, DELIMITER '	', HEADER true, QUOTE '', ESCAPE '', NULL '\N');
COPY (SELECT reason,count(*)::BIGINT AS count FROM (SELECT CASE WHEN filter_status<>'PASS' THEN 'not_exact_PASS' WHEN NOT regexp_full_match(ref,'[ACGT]') OR NOT regexp_full_match(alt,'[ACGT]') OR ref=alt THEN 'not_biallelic_ACGT_SNP' WHEN NOT af_valid THEN 'missing_or_invalid_AF' WHEN af>0.01 THEN 'AF_above_cutoff' ELSE NULL END AS reason FROM raw_variants) v WHERE reason IS NOT NULL GROUP BY reason ORDER BY reason) TO '@OUTPUT@/variant_rejections.tsv' (FORMAT CSV, DELIMITER '	', HEADER true, QUOTE '', ESCAPE '', NULL '\N');
COPY (SELECT sample_id,cell_type,replicate_id,peak_id,chrom,start0,end0,alignment_count,retained_alignment_count,rpkm FROM sample_scores ORDER BY sample_id,peak_id) TO '@OUTPUT@/sample_scores.tsv' (FORMAT CSV, DELIMITER '	', HEADER true, QUOTE '', ESCAPE '', NULL '\N');
COPY (SELECT * FROM group_scores ORDER BY cell_type,peak_id) TO '@OUTPUT@/group_scores.tsv' (FORMAT CSV, DELIMITER '	', HEADER true, QUOTE '', ESCAPE '', NULL '\N');
COPY (SELECT * FROM replicate_support ORDER BY peak_id) TO '@OUTPUT@/replicate_support.tsv' (FORMAT CSV, DELIMITER '	', HEADER true, QUOTE '', ESCAPE '', NULL '\N');
COPY (SELECT * FROM library_sizes ORDER BY sample_id) TO '@OUTPUT@/libraries.tsv' (FORMAT CSV, DELIMITER '	', HEADER true, QUOTE '', ESCAPE '', NULL '\N');
