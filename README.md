# Paper benchmark artifacts

SQL queries, benchmark runners, input-preparation scripts, and configuration
for the paper's main benchmark figures.

- [individual-operation-conversions/](individual-operation-conversions/):
  individual SAMtools/BEDtools operations. SQL is grouped under `duckdb/`,
  `genomicsqlite/`, and `sirius/`; scripts are alongside this directory's README.
- [multivariant-workflow/](multivariant-workflow/): the combined workflow.
  Backend implementations are under `cli/`, `duckdb/`, `genomicsqlite/`, and
  `sirius/`; preparation and benchmark scripts are in the workflow directory.

Each directory's README describes the datasets, how to obtain them, and how to
run the scripts using relative paths.
