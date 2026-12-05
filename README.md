# Experiment 01: Reference Panel Size Scaling (REF_05 to REF_20)

**Status:** Core structure initialized — awaiting HPC `/scratch` scripts and final benchmark tables.

- **Interactive Experiment Page:** https://refscaff-bench.github.io/projects/exp-01/
- **Documentation Guide:** https://refscaff-bench.github.io/docs/experiments/exp_01_reference_count.html
- **Core Pipeline:** https://github.com/refscaff-bench/core-framework

## Drop-In Directory Layout
- `workflow/` — Experiment-specific Snakemake rules or cluster submission scripts
- `scripts/` — Metric aggregation and statistical analysis scripts
- `config/` — Experiment parameter grids and sample manifests
- `results/summary_tables/` — Final aggregated `TSV`/`CSV` metrics (automatically synced to the web portal)
- `results/figures/` — Publication-grade vector/raster plots
- `data/raw/` — Local sequence staging (ignored by Git)
