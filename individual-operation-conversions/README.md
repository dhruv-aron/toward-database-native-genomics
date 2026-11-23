# Individual operations

`duckdb/`, `genomicsqlite/` and `sirius/` contain the SQL used for the paper's
operation comparisons, including loaders and Sirius batch templates. Scripts
are in this directory. The runners are condensed from the benchmark harness;
historical controllers, logs and validation records are omitted.

**Inputs.** The benchmark uses 22,889,866 alignment records, prepared as
`processed`, `processed1`, `processed2` and `shuffled` BAM/SAM/BED files,
`fixmate.bam`/`.sam`, and `genome.txt`. The numbered files partition the input.
The exact derived subset must be obtained from the authors: no verified public
URL for it was retained. Upstream provenance is discussed in the
[SamQL study](https://pmc.ncbi.nlm.nih.gov/articles/PMC8487582/); the retained BAM
header also identifies ENCODE FASTQs ENCFF962SRP and ENCFF420XJE.
`processed.bam` SHA-256:
`7d53bea422213081a67e4fe5b524015d5323a1da47811d31bd19a0bb0605bc98`.

**Run.** Install SAMtools, BEDtools, DuckDB 1.5.6 and GenomicSQLite 0.9.4.
Sirius additionally requires its matching DuckDB/Python build, CUDA 13 and a
compatible NVIDIA GPU/driver (Sirius commit `8d17afec481c56903b61b74a9787423b470298a1`).
From this directory, place inputs in `../../data/` and run, for example:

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

Use `samtools` instead of `bedtools` to load/run that family. `operations.json`
records the native commands; SQL filenames identify the corresponding operation.
Loading is untimed. CLI/GenomicSQLite/DuckDB full invocations prewarm and lock
input pages (raise the OS memlock limit; `--code-file` adds shared libraries).
The DuckDB/Sirius comparison instead times native execution and complete chunk
consumption, excluding preparation, compilation and text export; inputs are
prewarmed, with operation-dependent Sirius GPU pinning. DuckDB uses eight threads
and 40 GB; Sirius resource limits are in `sirius.yaml`.

Sirius batch bounds and guards are retained in `run_sirius.py`; SAM part files
show the issued queries. Five operations are unsupported: BEDtools random/shuffle
and SAMtools fixmate/merge/reset. IGV/links SQL returns records for client formatting,
which is outside the native execution timer. No datasets or saved results are included.
