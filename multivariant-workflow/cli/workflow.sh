#!/usr/bin/env bash
set -euo pipefail
export LC_ALL=C
# SAMtools/BEDtools workflow. Only Bash, awk and standard Unix tools are needed.
# Six samples; GRCh38 autosomes; K562 versus HepG2.
if [[ ${1:-} != --execute ]]; then
  printf '%s\n' 'Prepared workflow only. Pass --execute to run these commands.' >&2
  exit 2
fi
workflow_script_dir=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)
workflow_prepared_default=../../data/prepared
workflow_out_default=../../output/cli
workflow_prepared=${WORKFLOW_PREPARED_DIR:-$workflow_prepared_default}
workflow_out=${WORKFLOW_OUTPUT_DIR:-$workflow_out_default}
workflow_trace=${WORKFLOW_TRACE:-0}
workflow_cli_mode=${WORKFLOW_CLI_MODE:-streamed}
[[ $workflow_trace == 0 || $workflow_trace == 1 ]] || { printf "%s\n" "Invalid WORKFLOW_TRACE" >&2; exit 2; }
[[ $workflow_cli_mode == streamed || $workflow_cli_mode == staged ]] || { printf "%s\n" "Invalid WORKFLOW_CLI_MODE" >&2; exit 2; }
[[ ! -e "$workflow_out"/detailed.tsv ]] || { printf "%s\n" "Output already exists" >&2; exit 2; }
mkdir -p "$workflow_out"
# awk supplies scalar arithmetic and TSV/BED formatting around the native tools.
workflow_tabular() {
  local workflow_operation=$1
  shift
  local workflow_adapter="$workflow_script_dir/scope_cli.awk"
  if [[ $workflow_operation == score ]]; then workflow_adapter="$workflow_script_dir/scope_scores.awk"; fi
  awk -v operation="$workflow_operation" -v out="$workflow_out" -v prepared="$workflow_prepared" -v trace="$workflow_trace" \
    -v target_sample=K562 -v comparator_sample=HepG2 \
    -v minimum_count=10 -v minimum_rpkm=1.0 -v minimum_ratio=4.0 \
    -v pseudocount=0.1 -v af_max=0.01 -v maximum_distance=50000 \
    -v coding_before_nearest=0 -v minimum_support=2 -f "$workflow_adapter" "$@"
}
# Merge overlapping and book-ended BED3 intervals with the configured chromosome order.
bedtools sort -i "$workflow_prepared"/raw_peaks.bed -g "$workflow_prepared"/genome.tsv | bedtools merge -i stdin | workflow_tabular peaks > "$workflow_out"/union_peaks.bed
# k562_r1: alignment-record filter; native -@ is additional compression threads.
samtools view --no-PG -@ 7 -b -q 30 -F 3852 -o "$workflow_out"/k562_r1.filtered.bam "$workflow_prepared"/k562_r1.bam
samtools quickcheck -v "$workflow_out"/k562_r1.filtered.bam
samtools view -c "$workflow_out"/k562_r1.filtered.bam > "$workflow_out"/k562_r1.count.txt
bedtools coverage -a "$workflow_out"/union_peaks.bed -b "$workflow_out"/k562_r1.filtered.bam -counts -sorted -g "$workflow_prepared"/genome.tsv > "$workflow_out"/k562_r1.coverage.bed
if [[ $workflow_trace == 1 ]]; then
  samtools view "$workflow_out"/k562_r1.filtered.bam | workflow_tabular retained > "$workflow_out"/k562_r1.retained.tsv
fi
if [[ $workflow_cli_mode == streamed ]]; then rm -- "$workflow_out"/k562_r1.filtered.bam; fi
# k562_r2: alignment-record filter; native -@ is additional compression threads.
samtools view --no-PG -@ 7 -b -q 30 -F 3852 -o "$workflow_out"/k562_r2.filtered.bam "$workflow_prepared"/k562_r2.bam
samtools quickcheck -v "$workflow_out"/k562_r2.filtered.bam
samtools view -c "$workflow_out"/k562_r2.filtered.bam > "$workflow_out"/k562_r2.count.txt
bedtools coverage -a "$workflow_out"/union_peaks.bed -b "$workflow_out"/k562_r2.filtered.bam -counts -sorted -g "$workflow_prepared"/genome.tsv > "$workflow_out"/k562_r2.coverage.bed
if [[ $workflow_trace == 1 ]]; then
  samtools view "$workflow_out"/k562_r2.filtered.bam | workflow_tabular retained > "$workflow_out"/k562_r2.retained.tsv
fi
if [[ $workflow_cli_mode == streamed ]]; then rm -- "$workflow_out"/k562_r2.filtered.bam; fi
# k562_r3: alignment-record filter; native -@ is additional compression threads.
samtools view --no-PG -@ 7 -b -q 30 -F 3852 -o "$workflow_out"/k562_r3.filtered.bam "$workflow_prepared"/k562_r3.bam
samtools quickcheck -v "$workflow_out"/k562_r3.filtered.bam
samtools view -c "$workflow_out"/k562_r3.filtered.bam > "$workflow_out"/k562_r3.count.txt
bedtools coverage -a "$workflow_out"/union_peaks.bed -b "$workflow_out"/k562_r3.filtered.bam -counts -sorted -g "$workflow_prepared"/genome.tsv > "$workflow_out"/k562_r3.coverage.bed
if [[ $workflow_trace == 1 ]]; then
  samtools view "$workflow_out"/k562_r3.filtered.bam | workflow_tabular retained > "$workflow_out"/k562_r3.retained.tsv
fi
if [[ $workflow_cli_mode == streamed ]]; then rm -- "$workflow_out"/k562_r3.filtered.bam; fi
# hepg2_r1: alignment-record filter; native -@ is additional compression threads.
samtools view --no-PG -@ 7 -b -q 30 -F 3852 -o "$workflow_out"/hepg2_r1.filtered.bam "$workflow_prepared"/hepg2_r1.bam
samtools quickcheck -v "$workflow_out"/hepg2_r1.filtered.bam
samtools view -c "$workflow_out"/hepg2_r1.filtered.bam > "$workflow_out"/hepg2_r1.count.txt
bedtools coverage -a "$workflow_out"/union_peaks.bed -b "$workflow_out"/hepg2_r1.filtered.bam -counts -sorted -g "$workflow_prepared"/genome.tsv > "$workflow_out"/hepg2_r1.coverage.bed
if [[ $workflow_trace == 1 ]]; then
  samtools view "$workflow_out"/hepg2_r1.filtered.bam | workflow_tabular retained > "$workflow_out"/hepg2_r1.retained.tsv
fi
if [[ $workflow_cli_mode == streamed ]]; then rm -- "$workflow_out"/hepg2_r1.filtered.bam; fi
# hepg2_r2: alignment-record filter; native -@ is additional compression threads.
samtools view --no-PG -@ 7 -b -q 30 -F 3852 -o "$workflow_out"/hepg2_r2.filtered.bam "$workflow_prepared"/hepg2_r2.bam
samtools quickcheck -v "$workflow_out"/hepg2_r2.filtered.bam
samtools view -c "$workflow_out"/hepg2_r2.filtered.bam > "$workflow_out"/hepg2_r2.count.txt
bedtools coverage -a "$workflow_out"/union_peaks.bed -b "$workflow_out"/hepg2_r2.filtered.bam -counts -sorted -g "$workflow_prepared"/genome.tsv > "$workflow_out"/hepg2_r2.coverage.bed
if [[ $workflow_trace == 1 ]]; then
  samtools view "$workflow_out"/hepg2_r2.filtered.bam | workflow_tabular retained > "$workflow_out"/hepg2_r2.retained.tsv
fi
if [[ $workflow_cli_mode == streamed ]]; then rm -- "$workflow_out"/hepg2_r2.filtered.bam; fi
# hepg2_r3: alignment-record filter; native -@ is additional compression threads.
samtools view --no-PG -@ 7 -b -q 30 -F 3852 -o "$workflow_out"/hepg2_r3.filtered.bam "$workflow_prepared"/hepg2_r3.bam
samtools quickcheck -v "$workflow_out"/hepg2_r3.filtered.bam
samtools view -c "$workflow_out"/hepg2_r3.filtered.bam > "$workflow_out"/hepg2_r3.count.txt
bedtools coverage -a "$workflow_out"/union_peaks.bed -b "$workflow_out"/hepg2_r3.filtered.bam -counts -sorted -g "$workflow_prepared"/genome.tsv > "$workflow_out"/hepg2_r3.coverage.bed
if [[ $workflow_trace == 1 ]]; then
  samtools view "$workflow_out"/hepg2_r3.filtered.bam | workflow_tabular retained > "$workflow_out"/hepg2_r3.retained.tsv
fi
if [[ $workflow_cli_mode == streamed ]]; then rm -- "$workflow_out"/hepg2_r3.filtered.bam; fi
workflow_tabular score < /dev/null | bedtools sort -i stdin -g "$workflow_prepared"/genome.tsv > "$workflow_out"/selected_peaks.bed
workflow_tabular genes "$workflow_prepared"/gene_tss.tsv | bedtools sort -i stdin -g "$workflow_prepared"/genome.tsv > "$workflow_out"/gene_tss.sorted.bed
# Only call closest when a candidate exists; preserve a streamed candidate path.
# BEDtools can finish after its final B interval. Drain remaining A rows
# so the upstream filter reaches EOF and completes its rejection audit.
workflow_intersect() {
  bedtools intersect -a stdin -b "$workflow_out"/selected_peaks.bed -wa -wb -sorted -g "$workflow_prepared"/genome.tsv || return $?
  cat > /dev/null
}
workflow_closest() {
  local workflow_first_candidate
  if IFS= read -r workflow_first_candidate; then
    { printf "%s\n" "$workflow_first_candidate"; cat; } | bedtools closest -a stdin -b "$workflow_out"/gene_tss.sorted.bed -g "$workflow_prepared"/genome.tsv -d -t all
  fi
}
{
  printf "%s\n" 'variant_id	chrom	variant_start0	ref	alt	af	peak_id	peak_start0	peak_end0	target_count	comparator_count	target_rpkm	comparator_rpkm	ratio	gene_id	gene_name	gene_type	strand	tss_start0	tss_end0	distance'
if [[ ! -s "$workflow_out"/selected_peaks.bed ]]; then
  workflow_tabular rare "$workflow_prepared"/raw_variants.tsv > /dev/null
  workflow_tabular candidates < /dev/null > /dev/null
  workflow_tabular annotate < /dev/null
elif [[ -s "$workflow_out"/gene_tss.sorted.bed ]]; then
  if [[ $workflow_cli_mode == staged ]]; then
    workflow_tabular rare "$workflow_prepared"/raw_variants.tsv | workflow_intersect | workflow_tabular candidates | bedtools sort -i stdin -g "$workflow_prepared"/genome.tsv > "$workflow_out"/candidates.sorted.bed
    workflow_closest < "$workflow_out"/candidates.sorted.bed | workflow_tabular annotate
  else
    workflow_tabular rare "$workflow_prepared"/raw_variants.tsv | workflow_intersect | workflow_tabular candidates | bedtools sort -i stdin -g "$workflow_prepared"/genome.tsv | workflow_closest | workflow_tabular annotate
  fi
else
  workflow_tabular rare "$workflow_prepared"/raw_variants.tsv | workflow_intersect | workflow_tabular candidates | bedtools sort -i stdin -g "$workflow_prepared"/genome.tsv | workflow_tabular empty-genes | workflow_tabular annotate
fi
  # Sort with the seven canonical keys, then remove those temporary key columns.
} | { IFS= read -r workflow_header; printf "%s\n" "$workflow_header"; sort -t $'\t' -k1,1n -k2,2n -k3,3 -k4,4n -k5,5 -k6,6n -k7,7 | cut -f8-; } > "$workflow_out"/detailed.tsv
{
  printf "%s\n" 'gene_id	gene_name	gene_type	distinct_variants	variant_peak_gene_pairs'
  sort -t $'\t' -k1,1 "$workflow_out"/genes.data.tsv
} > "$workflow_out"/genes.tsv
rm -- "$workflow_out"/genes.data.tsv
if [[ $workflow_trace == 1 ]]; then
  printf "%s\n" 'alignment_id	sample_id	chrom	start0	end0	flag	mapq' > "$workflow_out"/retained.tsv
  tail -n +2 "$workflow_out"/k562_r1.retained.tsv >> "$workflow_out"/retained.tsv
  tail -n +2 "$workflow_out"/k562_r2.retained.tsv >> "$workflow_out"/retained.tsv
  tail -n +2 "$workflow_out"/k562_r3.retained.tsv >> "$workflow_out"/retained.tsv
  tail -n +2 "$workflow_out"/hepg2_r1.retained.tsv >> "$workflow_out"/retained.tsv
  tail -n +2 "$workflow_out"/hepg2_r2.retained.tsv >> "$workflow_out"/retained.tsv
  tail -n +2 "$workflow_out"/hepg2_r3.retained.tsv >> "$workflow_out"/retained.tsv
  { printf "%s\n" 'chrom	start0	end0	peak_id'; cat "$workflow_out"/union_peaks.bed; } > "$workflow_out"/peaks.tsv
fi
