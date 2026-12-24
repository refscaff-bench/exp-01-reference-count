# RefScaff-Bench Experiment 01: Same-Species Reference Panel Size Scaling (`REF_01` to `REF_20`)

This repository benchmarks reference-guided bacterial genome scaffolding across nested panels of 1 to 20 independent same-species complete genomes (`REF_01 ⊂ REF_05 ⊂ REF_10 ⊂ REF_15 ⊂ REF_20`) spanning 13 bacterial Classes and 9 Phyla, evaluated with MeDuSa, Multi-CSAR, and Ragout v2.3 in `core-framework v1.0.1` (`195/195` jobs completed).

Project page: https://refscaff-bench.github.io/projects/exp-01/ | Documentation: https://refscaff-bench.github.io/docs/experiments/exp_01_reference_count.html | Core pipeline: https://github.com/refscaff-bench/core-framework

## Repository layout

```text
exp-01-reference-count/
├── CITATION.cff                      # CFF 1.2.0 citation metadata (v1.0.0)
├── LICENSE                           # MIT License
├── README.md                         # Benchmark summary, tables, and reproduction guide
├── config/
│   ├── 01_pairs.yaml                 # Chapter 1 NCBI GenBank discovery rules
│   ├── 02_refs.yaml                  # Chapter 2 metadata anti-leakage and panel rules
│   └── 03_scaffolding/               # Portable core-framework v1.0.1 config and sample sheet
├── docs/
│   └── METHODOLOGY.md                # End-to-end protocol, statistical framework, and references
├── notebooks/
│   ├── Chapter1.ipynb                # GenBank EDA, pair discovery, and 13-Class cohort staging
│   ├── Chapter2.ipynb                # Anti-leakage audit and nested random panel stability
│   └── Chapter3.ipynb                # Statistical tests, sensitivity audit, and figures
├── results/
│   ├── 01_pair_discovery/            # 15-step filtering funnel, 13 verified targets, provenance
│   ├── 02_reference_selection/       # 260-guide manifest, post-hoc skani audit, provenance
│   ├── 03_scaffolding/
│   │   ├── provenance/               # Resolved config and SHA-256 run provenance (v1.0.1)
│   │   └── summary_tables/           # QUAST metrics (325 rows), failure audit (195 rows), portal JSON
│   ├── 04_statistical_analysis/      # Master table, Friedman/Wilcoxon, sensitivity, covariates, provenance
│   └── figures/                      # Publication PDF/PNG figures (ch1_*, ch2_*, ch3_*)
├── scripts/
│   ├── 01_pair_discovery/            # Offline GenBank screening and target verification scripts
│   ├── 02_reference_selection/       # Seeded pool sampling and skani/QC panel staging
│   ├── 03_scaffolding/               # Portable config generator and udocker launcher (v1.0.1)
│   └── 04_statistical_analysis/      # Deterministic Chapter 3 statistical analysis pipeline
└── workflow/
    └── 02_download_refs.smk          # Snakemake workflow for Chapter 2 reference staging
```

## Benchmark stages and results

| Chapter | Scope | Main metrics |
| :--- | :--- | :--- |
| Chapter 1: Cohort discovery | `3,569,441` latest GenBank assemblies (`147,291` version-history records) screened for contrasting isolate upgrades (`> 10` contigs and scaffolds to `Complete/Chr`, `≤ 10` contigs) and dual `exp-01`/`exp-02` eligibility (`≥ 20` independent guides each) | `3,369` verified pairs to `1,950` dual-eligible to `13` representative genera (`1` per qualifying bacterial Class, spanning all `9` Phyla; `17–314` draft seqs; `99.97%–100.00%` target-GT `skani` ANI) |
| Chapter 2: Nested reference panels | Pure metadata anti-leakage (excluding target prefix, paired `GCA_`/`GCF_`, draft and GT BioProjects, and draft and GT BioSamples), `[0.70, 1.30]` size parity, deterministic random draw (`REF_05 ⊂ REF_10 ⊂ REF_15 ⊂ REF_20`), post-hoc report-only `skani v0.3.2` | `260/260` staged guides (`13 × 20`, `0` leaks, `0` DL/QC fails, `RANDOM_METADATA_CLEAN`); covers both monomorphic pathogens (`>99.9%` ANI) and *B. fragilis* Division I/II complex (`87.34%` median ANI) |
| Chapter 3: Execution (`core-framework v1.0.1`) | `13` Classes × `5` tiers (`REF_01`, `REF_05`, `REF_10`, `REF_15`, `REF_20`) × `3` scaffolders (`MeDuSa`, `Multi-CSAR`, `Ragout v2.3`), `include_unplaced: true` | `195/195` `SUCCESS` (`exit_code = 0`, `0` timeouts); `27.44 h` cumulative wall time (Ragout `24.05 h` [`87.7%`], MeDuSa `2.15 h` [`7.8%`], Multi-CSAR `1.24 h` [`4.5%`]) |
| Chapter 3: Statistical synthesis | Non-parametric Friedman + Kendall's `W`, paired Wilcoxon + Holm-Bonferroni + rank-biserial `r`, sensitivity cohorts (`n = 13`, `n = 12` no *B. fragilis*, `n = 10` no monomorphs), and Spearman covariates | Multi-CSAR is the only tool with significant positive scaling (`W = 0.352`, `p_adj = 0.00214`, `REF_10 = 0.4176`, `REF_20 = 0.3500`) and fastest runtime (`111.0 s` at `REF_20`, `17.4×` faster than Ragout); MeDuSa plateaus flat (`W = 0.074`, `p_adj = 0.427`) with highest misassemblies (`13–15`); Ragout leads `REF_01` (`0.3757`) then declines monotonically (`W = 0.735`, `p_adj = 3.06e-7`, `REF_20 = 0.1341`, `7,266 N's/100 kbp`) while retaining `98.22%` genome fraction |

## Headline scaling summary (`n = 13` bacterial Classes)

Values are median (`IQR`) across all 13 bacterial Classes (`results/04_statistical_analysis/condition_tool_summary.tsv`).

| Scaffolder | Tier | `auNGA_norm` | `NGA50` (kb) | Misassemblies | Genome frac. (%) | `N's / 100 kbp` | Wall time (s) |
| :--- | :--- | :--- | ---: | :--- | ---: | ---: | ---: |
| Target (draft) | `TARGET` | `0.0756 (0.0274–0.1232)` | `141.9` | `1.0 (0.0–4.0)` | `98.23` | `0.0` | `-` |
| MeDuSa | `REF_01` | `0.2047 (0.0486–0.3752)` | `455.5` | `14.0 (10.0–46.0)` | `98.24` | `97.8` | `11.0` |
| MeDuSa | `REF_05` | `0.2013 (0.0978–0.3457)` | `480.3` | `14.0 (11.0–37.0)` | `98.24` | `104.0` | `45.6` |
| MeDuSa | `REF_10` | `0.2013 (0.0970–0.3802)` | `514.4` | `15.0 (10.0–43.0)` | `98.24` | `104.0` | `86.8` |
| MeDuSa | `REF_15` | `0.2013 (0.0834–0.3780)` | `503.5` | `13.0 (10.0–38.0)` | `98.24` | `104.0` | `129.5` |
| MeDuSa | `REF_20` | `0.2013 (0.0827–0.3802)` | `503.5` | `13.0 (10.0–38.0)` | `98.24` | `104.0` | `178.2` |
| Multi-CSAR | `REF_01` | `0.3145 (0.0907–0.4176)` | `868.3` | `8.0 (4.0–28.0)` | `97.32` | `190.8` | `5.6` |
| Multi-CSAR | `REF_05` | `0.3207 (0.1105–0.4788)` | `868.4` | `7.0 (3.0–16.0)` | `97.97` | `200.1` | `27.9` |
| Multi-CSAR | `REF_10` | `0.4176 (0.1157–0.4947)` | `919.0` | `8.0 (5.0–16.0)` | `98.07` | `204.5` | `54.4` |
| Multi-CSAR | `REF_15` | `0.3494 (0.1171–0.5329)` | `1,155.0` | `9.0 (4.0–14.0)` | `98.09` | `198.2` | `79.4` |
| Multi-CSAR | `REF_20` | `0.3500 (0.1342–0.9800)` | `920.0` | `8.0 (5.0–15.0)` | `98.09` | `201.4` | `111.0` |
| Ragout v2.3 | `REF_01` | `0.3757 (0.1425–0.5779)` | `1,156.4` | `7.0 (4.0–14.0)` | `98.24` | `3,311.8` | `85.2` |
| Ragout v2.3 | `REF_05` | `0.2477 (0.1299–0.4386)` | `631.0` | `5.0 (3.0–12.0)` | `98.24` | `3,767.2` | `358.9` |
| Ragout v2.3 | `REF_10` | `0.2147 (0.0979–0.3451)` | `517.9` | `7.0 (3.0–12.0)` | `98.22` | `6,730.8` | `763.9` |
| Ragout v2.3 | `REF_15` | `0.1472 (0.0951–0.3452)` | `471.9` | `7.0 (3.0–12.0)` | `98.22` | `6,509.9` | `1,223.3` |
| Ragout v2.3 | `REF_20` | `0.1341 (0.0794–0.3020)` | `362.4` | `7.0 (3.0–17.0)` | `98.22` | `7,265.6` | `1,928.4` |

## Reproducing the workflow

1. Chapter 1, GenBank pair discovery and target staging:

```bash
python3 scripts/01_pair_discovery/discover_ncbi_pairs.py --config config/01_pairs.yaml
python3 scripts/01_pair_discovery/stage_and_verify_targets.py --config config/01_pairs.yaml
```

2. Chapter 2, anti-leakage panel selection and staging (Snakemake):

```bash
snakemake -s workflow/02_download_refs.smk --configfile config/02_refs.yaml --cores 4
```

3. Chapter 3, containerized scaffolding benchmark (`core-framework v1.0.1` via `udocker`):

```bash
python3 scripts/03_scaffolding/generate_scaffolding_config.py
bash scripts/03_scaffolding/run_exp01_udocker.sh --production --cores 8
```

4. Chapter 3, statistical analysis and notebook rendering:

```bash
python3 scripts/04_statistical_analysis/analyze_exp01_results.py
jupyter nbconvert --to notebook --execute --inplace notebooks/Chapter3.ipynb
```

## Data availability and citation

Source code for release `v1.0.0` is licensed under the MIT License (`LICENSE`) for archival via GitHub-Zenodo integration. Citation metadata is provided in `CITATION.cff`.

Staged FASTAs for reproducing Chapter 3 without re-querying NCBI reside under `data/targets/draft/` (`13` draft assemblies), `data/targets/ground_truth/` (`13` finished ground-truth assemblies), and `data/references/panels/<base_accession>/` (`260` same-species guide assemblies across `13` target directories). All SHA-256 digests are recorded in `results/01_pair_discovery/provenance.json` and `results/02_reference_selection/reference_panel_manifest.tsv`. The raw target drafts, ground-truth genomes, and all `260` reference FASTAs can also be retrieved from the public NCBI GenBank accessions listed in `results/01_pair_discovery/verified_13_targets.tsv` and `results/02_reference_selection/reference_panel_manifest.tsv`.

Large per-job scaffolding directories (`results/03_scaffolding/work/`), per-sample diagnostic plots (`results/03_scaffolding/plots/`), and the standalone HTML report (`results/03_scaffolding/report/`) are excluded via `.gitignore`. All lightweight summary tables, SHA-256 provenance JSONs, statistical outputs (`results/04_statistical_analysis/`), and publication figures (`results/figures/`) are tracked in this repository.

## External dependencies

Rerunning from raw inputs requires:
- `Python >= 3.11` (`pandas`, `numpy`, `scipy`, `matplotlib`, `seaborn`, `pyyaml`, `jupyter`)
- `Snakemake >= 9`, `NCBI datasets`, and `skani v0.3.2`
- `udocker` (or Docker/Singularity) with `ghcr.io/refscaff-bench/core-framework:1.0.1` (bundling `MeDuSa`, `Multi-CSAR`, `Ragout v2.3`, and `QUAST`)
