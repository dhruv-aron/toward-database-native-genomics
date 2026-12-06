# Individual operations

Artifacts for Section IV-B (Figures 2-4) of
[Toward Database-Native Genomics: A Vision for Declarative Genomic Analytics](https://arxiv.org/abs/2611.31893).

## Files

- `duckdb/`, `genomicsqlite/`, `sirius/`: operation SQL, loaders, and Sirius batch templates.
- [operations.json](operations.json): corresponding native SAMtools/BEDtools commands.
- [prepare_inputs.sh](prepare_inputs.sh): format conversion;
  [run_benchmark.py](run_benchmark.py) and [run_sirius.py](run_sirius.py): benchmark runners.

## Data and preparation

`processed.bam` is the primary coordinate-sorted benchmark input (being a randomly selected 10% subset of the
[SamQL dataset](https://pmc.ncbi.nlm.nih.gov/articles/PMC8487582/)), thus containing 22,889,866 alignment records. 
For two-file operations, its records were name-collated, split into two equal halves, and coordinate-sorted to produce `processed1.bam` and `processed2.bam`, each containing 11,444,933 records. 
`shuffled.bam` is the collated version used for sort benchmarks; `fixmate.bam` is a name-collated input specifically for fixmate.
The exact BAM files used can be found at [this Google Drive folder](https://drive.google.com/drive/folders/1yjZZTkjd9tUPvluX3bHW0dwCh7trdabz?usp=drive_link).

If these five BAMs are placed in `../../data/`, `prepare_inputs.sh` can generate SAM files
with `samtools view -h`, BED6 files with `bedtools bamtobed` (except for fixmate),
and `genome.txt` from the main BAM's reference names and lengths. Native SAMtools
reads BAM, while the SQL counterparts load the corresponding SAM. BEDtools and its SQL counterparts use BED.

## Run

To run, use Linux with Bash, Python 3, SAMtools, BEDtools, DuckDB 1.5.6 (CLI and Python
package), and GenomicSQLite 0.9.4. Sirius requires a compatible NVIDIA GPU/driver with CUDA 13
support and its matching DuckDB/Python build
(commit `8d17afec481c56903b61b74a9787423b470298a1`).

Example runs from this directory:

```bash
bash prepare_inputs.sh ../../data
python run_benchmark.py duckdb bedtools --load --database ../../data/bed.duckdb
python run_benchmark.py genomicsqlite bedtools --load --database ../../data/bed.gsql
python run_benchmark.py cli bedtools merge
python run_benchmark.py duckdb bedtools merge --database ../../data/bed.duckdb
python run_benchmark.py genomicsqlite bedtools merge --database ../../data/bed.gsql
python run_benchmark.py duckdb-native bedtools merge --database ../../data/bed.duckdb
python run_sirius.py bedtools merge --database ../../data/bed.duckdb \
  --extension ../../extensions/sirius.duckdb_extension
```

Replace `bedtools` with `samtools` to load/run that family, using separate database
paths. Choose operations from `operations.json`, and use `--data` for another input directory.

Preparation/loading is untimed. CLI, GenomicSQLite, and DuckDB benchmarks
include output consumption and prewarm/lock input pages.
`duckdb-native` and Sirius time execution and native result consumption, excluding
setup, compilation, and text export. DuckDB uses eight threads/40 GB, while Sirius
settings are in [sirius.yaml](sirius.yaml).

Sirius does not support BEDtools random/shuffle or SAMtools fixmate/merge/reset.
