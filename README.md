# Paper benchmark artifacts

This repository contains the SQL queries, benchmark runners, input-preparation scripts, and configuration
for the numbers and benchmarks discussed in the "Towards Database-Native Genomics: A Vision for Declarative Genomic Analysis" [paper](https://arxiv.org/abs/2611.31893).

The [individual-operation-conversions/](individual-operation-conversions/) directory contains the artifacts for the first main experiment in the paper (converting individual SAMtools/BEDtools operations to various SQL engines, displayed through fig. 2-4).

The [multivariant-workflow/](multivariant-workflow/) directory contains the preparation and benchmark scripts utilized for the second main experiment (implementing the combined multivariant workflow through the various SQL engines, displayed in fig. 5).

Each directory's README describes the datasets, how to obtain them, and how to
run the scripts using relative paths.
