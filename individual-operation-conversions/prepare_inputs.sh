#!/usr/bin/env bash
# Untimed format conversion; input BAM subsets/partitions come from the authors.
set -euo pipefail
cd -- "${1:-../../data}"
for name in processed processed1 processed2 shuffled fixmate; do
  samtools view -h "$name.bam" > "$name.sam"
done
for name in processed processed1 processed2 shuffled; do
  bedtools bamtobed -i "$name.bam" > "$name.bed"
done
samtools view -H processed.bam | awk -F '\t' '
  $1=="@SQ" {name=""; length=""; for(i=2;i<=NF;i++) {
    if($i~/^SN:/) name=substr($i,4); if($i~/^LN:/) length=substr($i,4)
  } print name "\t" length}' > genome.txt
