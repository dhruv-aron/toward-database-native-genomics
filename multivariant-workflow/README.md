# Multivariant workflow

The four backend directories (cli, duckdb, genomicsqlite, and sirius) contain the executed analysis SQL or shell/AWK.

**Datasets.** GRCh38 autosomes 1–22; three K562 and three HepG2 ATAC-seq replicates:

| Replicate | ENCODE BAM | Matched peaks |
| --- | --- | --- |
| K562 1 | ENCFF804MXV | ENCFF993BAP |
| K562 2 | ENCFF237LMR | ENCFF771HDN |
| K562 3 | ENCFF834HWH | ENCFF433EPT |
| HepG2 1 | ENCFF939JOT | ENCFF919RKQ |
| HepG2 2 | ENCFF095VYO | ENCFF576UEM |
| HepG2 3 | ENCFF290SKT | ENCFF161ZZX |

Also used: 22 annotated VCFs from the
[IGSR/NYGC 20201028 collection](https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/data_collections/1000G_2504_high_coverage/working/20201028_3202_raw_GT_with_annot/)
and [GENCODE v50](https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_50/)
`gencode.v50.annotation.gtf.gz`. `downloads.tsv` lists the exact 35 files
(126.1 GB), URLs and checksums; `datasets.json` defines sample/analysis parameters.

**Run from this directory.** Install SAMtools/BEDtools, DuckDB 1.5.6,
GenomicSQLite 0.9.4 (Python package and SQLite extension), and the compatible
Sirius requires a compatible NVIDIA GPU/driver with CUDA 13
support and its matching DuckDB/Python build
(commit `8d17afec481c56903b61b74a9787423b470298a1`).

Examples:
```bash
bash download_inputs.sh --execute --destination ../../data
python prepare_inputs.py --data ../../data --out ../../data/prepared
python run_benchmark.py duckdb --load
python run_benchmark.py genomicsqlite --load
python run_benchmark.py sirius --load
python run_benchmark.py cli
python run_benchmark.py duckdb
python run_benchmark.py genomicsqlite --extension ../../extensions/libgenomicsqlite.so
python run_benchmark.py sirius --extension ../../extensions/sirius.duckdb_extension
```

Each backend runs an initial (excluded) warm-up and five measured fresh invocations.
The timer includes analysis and final output, but the initial shared preparation/loading is
excluded. DuckDB uses eight threads/40 GB, please see `sirius/sirius.yaml` for the comprehensive Sirius settings (with Parquet input
representations and SSD spill). The runner outputs go to `../../output/`, outside this package.
The SQL, parser and loaders retain the benchmark's filtering, multiplicity,
replicate normalization and allele-frequency rules, not including any data or saved results.
