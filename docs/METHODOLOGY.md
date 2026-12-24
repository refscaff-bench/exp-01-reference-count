# Methodology: Reference panel size scaling (`exp-01-reference-count`)

This document describes the discovery, anti-leakage, containerized execution, evaluation, and statistical methods for RefScaff-Bench Experiment 01 across Chapters 1 to 3 (`config/01_pairs.yaml`, `config/02_refs.yaml`, and `config/03_scaffolding/config.yaml`).

---

## 1. GenBank discovery and 13-Class cohort construction

Target discovery and reference pool screening run offline against a frozen NCBI GenBank Assembly snapshot (Kitts et al., 2016) with `3,569,441` latest assemblies, `147,291` version-history records across `62,530` multi-version accession prefixes, and `335,995` high-quality (HQ) latest genomes (`Complete Genome` or `Chromosome`, `1–10` contigs). The full 15-step filtering ledger is stored in `results/01_pair_discovery/filtering_funnel.tsv`.

Target pairs are built from GenBank version upgrades of the same physical isolate (`v1 -> latest`). Real draft-to-complete upgrades retain assembly artifacts absent from synthetic contig splits, including collapsed repeats, GC dropouts, mobile-element breakpoints, and gap-length shifts.

| Stage | Operational criterion | Retained scale | Taxonomic breadth |
| :--- | :--- | ---: | :--- |
| Stage 1: Verified bacterial contrasting isolates | Version upgrade from `Contig` or `Scaffold` (`> 10` contigs and `> 10` scaffolds) to `Complete Genome` or `Chromosome` (`≤ 10` contigs); length parity within `[0.85, 1.15]`; concrete `infraspecific_name` or `isolate` metadata; non-MAG; all TaxID ranks included | 3,369 pairs | 812 species · 328 genera · 37 Classes · 22 Phyla |
| Stage 2: Dual-eligible reference pool gate | Independent HQ references (`latest`, `Complete Genome`/`Chromosome`, `1–10` contigs) passing four-key metadata exclusion: `≥ 20` same-species guides (`exp-01`) and `≥ 20` named cross-species guides (`exp-02`) | 1,950 pairs | 156 species · 65 genera · 13 Classes · 9 Phyla |
| Stage 3: All eligible bacterial Classes | Stratification by bacterial Class (mapping blank `Mycoplasmatota` class annotation to `Mollicutes`) to keep all qualifying Class and Phylum diversity | 13 Classes | 65 dual-eligible genera · 9 Phyla |
| Stage 4: Unified stratified cohort | One genus per Class maximizing bottleneck pool size `min(max_exp01, max_exp02_named)`; median-`draft_contigs` pair; FASTA-verified (`17–314` draft sequences, exact bp parity, `skani` ANI `99.97%–100.00%` to finished ground truth) | 13 target pairs | 13 genera · 13 Classes · 9 Phyla (`100%` Class coverage) |

### All-rank taxonomy inclusion

After NCBI stopped routinely assigning new strain-level TaxIDs in 2014 in favor of BioProject, BioSample, and Assembly records (Federhen et al., 2014; Schoch et al., 2020), newer isolate submissions generally carry `rank == "species"` TaxIDs with explicit strain or isolate fields. In the Stage 1 bacterial pairs (`results/01_pair_discovery/taxid_rank_policy_audit.tsv`), `species`-rank entries have `99.96%` concrete metadata completeness and a median draft release year of `2021` (`3.57%` released in or before `2014`), whereas `strain`-rank entries have a median release year of `2012` (`89.11%` released in or before `2014`). Keeping all TaxID ranks while requiring concrete isolate metadata and excluding metagenome-derived assemblies preserves both recent sequencing chemistry and taxonomic coverage.

### Class-stratified cohort balancing

Selecting one representative genus per qualifying bacterial Class reduces NCBI sampling skew toward *Gammaproteobacteria* and *Bacilli* while keeping multi-tool, multi-tier runtime manageable. The cohort size (`n = 13`) equals the number of bacterial Classes passing the dual-experiment eligibility criteria across all `9` Phyla.

---

## 2. Metadata anti-leakage, nested panel construction, and post-hoc `skani` audit

To vary reference panel count $k \in \{1, 5, 10, 15, 20\}$ without arbitrary sequence-identity cutoffs or re-sampling variance (Weber et al., 2019; Mangul et al., 2019), Chapter 2 constructs strictly nested same-species panels (`REF_01 ⊂ REF_05 ⊂ REF_10 ⊂ REF_15 ⊂ REF_20`) with metadata anti-leakage followed by post-hoc genomic auditing.

### Four-key metadata exclusion

Candidate same-species HQ reference genomes (`latest`, `Complete Genome` or `Chromosome`, `1–10` contigs, reference-to-ground-truth length ratio within `[0.70, 1.30]`, excluding RefSeq `metagenome` and `contaminated` flags) are removed offline whenever they match any of four provenance keys linking them to the target isolate:
1. Target `base_accession` prefix (`GCA_<9-digit>`).
2. Paired `gbrs_paired_asm` mirror accession prefix (`GCA_`/`GCF_`).
3. Either the draft or ground-truth `BioProject` accession.
4. Either the draft or ground-truth `BioSample` accession.

### Deterministic nested sampling

From each target's clean metadata pool, candidates are shuffled with a seeded random permutation (`seed = 42 + crc32(base_accession)`). The first `20` valid, FASTA-verified assemblies are staged as zero-padded guides (`ref_01_*.fna` through `ref_20_*.fna`). Across all `13` targets, `260/260` staged guides carry `RANDOM_METADATA_CLEAN` status, with `0` self-prefix, BioProject, or BioSample overlaps and `0` download or FASTA QC failures (`results/02_reference_selection/panel_audit_summary.tsv`). Because each tier takes the prefix `ref_01..ref_k`, panel membership is nested (`REF_01 ⊂ REF_05 ⊂ REF_10 ⊂ REF_15 ⊂ REF_20`).

### Post-hoc `skani` audit

Sequence similarity between every staged guide and its target ground truth is measured post-hoc using `skani v0.3.2` (Shaw & Yu, 2023) in `report-only` mode, with zero candidate rejection, zero backfill, and zero ANI threshold tuning. This keeps natural bacterial population structure across the `~95%` prokaryotic species boundary (Jain et al., 2018). Independent BioProject isolates of genetically monomorphic pathogens naturally share `> 99%` ANI (Achtman, 2008), as seen for *Bordetella pertussis* (`GCA_050359825`), *Brucella melitensis* (`GCA_052976585`), *Chlamydia psittaci* (`GCA_002844715`), and *Mycobacterium tuberculosis* (`GCA_000934325`). Conversely, NCBI `taxid 817` groups *Bacteroides fragilis* subdivisions I and II, which are distinct genomic species below the `~95%` ANI threshold (English et al., 2023), yielding a median panel ANI of `87.34%` for `GCA_000724665`.

| Property | Isolate benchmarks (`exp-01` and `exp-02`) | Metagenomic MAG benchmarks (`exp-04`) |
| :--- | :--- | :--- |
| Target input | Authentic isolate version upgrades with curated BioProject/BioSample provenance | Uncultured metagenome-assembled genomes (often lacking curated isolate IDs) |
| Anti-leakage mechanism | Four-key metadata exclusion (accession, paired mirror, draft and GT BioProjects/BioSamples) | Sequence-identity (ANI) deduplication or hold-out where metadata cannot separate duplicate bins |
| Role of `skani` ANI | Post-hoc descriptive audit and stratification only | Operational novelty stratification and redundancy control |

---

## 3. Containerized execution and scaffolder configuration

All scaffolding and evaluation jobs run inside the frozen containerized Snakemake pipeline `ghcr.io/refscaff-bench/core-framework:1.0.1` (`13` bacterial Classes × `5` nested tiers × `3` scaffolders = `195/195` `SUCCESS`, `exit_code = 0`, `0` timeouts; cumulative wall time `27.44 h`: Ragout `24.05 h` [`87.7%`], MeDuSa `2.15 h` [`7.8%`], Multi-CSAR `1.24 h` [`4.5%`]). Resource allocations are fixed at `4` threads per job with a `21,600 s` per-job timeout.

Input FASTAs undergo IUPAC alphabet sanitization (`ATCGN`, replacing ambiguous characters with `N`) and header deduplication before scaffolding. Each scaffolder uses constant baseline parameters across all five reference tiers (`config/03_scaffolding/config.yaml`).

| Scaffolder | Citation | Fixed parameters |
| :--- | :--- | :--- |
| MeDuSa | Bosi et al., 2015 | `random_rounds: 5`, `weighting_w2: false`, `distance_estimation: false` |
| Multi-CSAR | Chen et al., 2018 | `aligner: nuc` (NUCmer), `weighting: false` |
| Ragout v2.3 | Kolmogorov et al., 2018 | `tree_mode: auto_synteny`, synteny blocks `[[5000, 500, 100], [500, 100, 50]]`, `refine: false`, `solid_scaffolds: false`, `repeats: false`, `include_unplaced: true` |

Setting `include_unplaced: true` in Ragout retains all unplaced draft contigs in the output assembly. All three scaffolders are therefore scored on the full input sequence set, avoiding artificial inflation of alignment-based contiguity metrics from dropped contigs (Hunt et al., 2014). Gap standardization uses `gap_padding_mode: native` (`fixed_gap_bp: 100` fallback).

---

## 4. QUAST evaluation and non-parametric statistical analysis

Scaffolded and baseline draft assemblies are evaluated against each isolate's finished ground-truth genome using QUAST (Gurevich et al., 2013), recording `NGA50`, `auNGA`, structural misassemblies, local misassemblies, genome fraction (`%`), contig count, and `N's / 100 kbp`. Because the 13 finished ground-truth genomes contain `1–5` replicons spanning `0.99–5.32 Mbp`, primary contiguity scaling uses the continuous area-under-`NGAx` metric (Li, 2020) self-normalized against each target's own finished ground-truth reference:

$$\mathrm{auNGA}_{\mathrm{norm}} = \frac{\mathrm{auNGA}_{\mathrm{assembly}}}{\mathrm{auNGA}_{\mathrm{reference}}} \in [0, 1]$$

Self-normalization anchors every target genome's theoretical maximum at `1.0000` regardless of chromosome size or plasmid count. This normalization places every target on a common `[0, 1]` scale for cross-Class rank comparisons.

Because distributions across `n = 13` bacterial Classes are non-normal and skewed by taxon-specific genome architecture, Chapter 3 (`scripts/04_statistical_analysis/analyze_exp01_results.py`) uses paired non-parametric inference (Demšar, 2006). Omnibus panel-scaling tests apply the Friedman repeated-measures rank test (Friedman, 1937) across $m = 5$ tiers (`REF_01`, `REF_05`, `REF_10`, `REF_15`, `REF_20`) per scaffolder, with Kendall's coefficient of concordance $W = \chi^2_F / [n(m - 1)]$ (Kendall & Babington Smith, 1939). Pairwise comparisons use two-sided paired Wilcoxon signed-rank tests (Wilcoxon, 1945) across adjacent and endpoint tier transitions and head-to-head tool pairs at fixed tier, adjusted for multiplicity via the Holm step-down procedure (Holm, 1979), with matched-pairs rank-biserial correlation $r = (W_+ - W_-) / [n_{\mathrm{nz}}(n_{\mathrm{nz}} + 1)/2]$ (Kerby, 2014).

Baseline genomic and panel covariates (`panel_med_ani`, `draft_scaffolds`, `gt_bp`, `gc_pct`, `gt_contigs`) are correlated against scaffolding outcomes using Spearman rank correlation ($\rho$). All omnibus and pairwise tests are evaluated across three pre-specified cohorts: `full_13` ($n = 13$, complete Class-stratified cohort), `no_bfragilis_12` ($n = 12$, excluding *B. fragilis* `GCA_000724665` with `87.34%` median panel ANI across Divisions I/II), and `no_monomorphs_10` ($n = 10$, excluding the three monomorphic pathogens `GCA_002844715`, `GCA_050359825`, and `GCA_052976585`).

### Empirical scaling results (`full_13`)

Under `full_13`, Friedman scaling tests (Holm-adjusted across 3 tools) show distinct multi-reference behavior across scaffolders. Multi-CSAR is the only scaffolder with statistically significant positive `auNGA_norm` scaling ($\chi^2 = 18.31$, $p_{\mathrm{adj}} = 0.00214$, $W = 0.352$; median `0.3145` at `REF_01`, peaking at `0.4176` at `REF_10`, `0.3500` at `REF_20`) and the fastest median runtime (`111.0 s` at `REF_20`, `17.4×` faster than Ragout). MeDuSa plateaus after a single guide ($\chi^2 = 3.85$, $p_{\mathrm{adj}} = 0.427$, $W = 0.074$; median `0.2013–0.2047`) with the highest misassembly burden (`13–15` median misassemblies). Ragout v2.3 leads at `REF_01` (median `0.3757`) but declines monotonically with panel size ($\chi^2 = 38.19$, $p_{\mathrm{adj}} = 3.06 \times 10^{-7}$, $W = 0.735$; `REF_20` median `0.1341`, `7,265.6 N's/100 kbp`) while retaining `98.22%–98.24%` genome fraction, consistent with progressive synteny-block fragmentation.

In sensitivity checks, removing *B. fragilis* (`no_bfragilis_12`) leaves all primary significance conclusions unchanged (`Multi-CSAR` $W = 0.316$, $p_{\mathrm{adj}} = 0.00872$; `Ragout` $W = 0.720$, $p_{\mathrm{adj}} = 1.71 \times 10^{-6}$). Removing the three monomorphic pathogens (`no_monomorphs_10`) strengthens Multi-CSAR's scaling signal ($W = 0.601$, $p_{\mathrm{adj}} = 1.57 \times 10^{-4}$; `REF_01 -> REF_20` $p_{\mathrm{adj}} = 0.0117$, $r = +1.000$). Complete summary and test tables are stored in `results/04_statistical_analysis/`.

---

## 5. References

1. Achtman, M. (2008). Evolution, population structure, and phylogeography of genetically monomorphic bacterial pathogens. *Annual Review of Microbiology*, 62:53–70. https://doi.org/10.1146/annurev.micro.62.081307.162832
2. Bosi, E., Donati, B., Galardini, M., Brunetti, S., Sagot, M.-F., Lió, P., Crescenzi, P., Fani, R., & Fondi, M. (2015). MeDuSa: a multi-draft based scaffolder. *Bioinformatics*, 31(15):2443–2451. https://doi.org/10.1093/bioinformatics/btv171
3. Chen, K.-T., Shen, H.-T., & Lu, C. L. (2018). Multi-CSAR: a multiple reference-based contig scaffolder using algebraic rearrangements. *BMC Systems Biology*, 12(Suppl 9):139. https://doi.org/10.1186/s12918-018-0654-y
4. Demšar, J. (2006). Statistical comparisons of classifiers over multiple data sets. *Journal of Machine Learning Research*, 7:1–30.
5. English, J., Newberry, F., Hoyles, L., Patrick, S., & Stewart, L. (2023). Genomic analyses of *Bacteroides fragilis*: subdivisions I and II represent distinct species. *Journal of Medical Microbiology*, 72(11):001768. https://doi.org/10.1099/jmm.0.001768
6. Federhen, S., Rossello-Mora, R., Klenk, H.-P., Tindall, B. J., Konstantinidis, K. T., Whitman, W. B., et al. (2014). Toward richer metadata for microbial sequences: replacing strain-level NCBI taxonomy taxids with BioProject, BioSample and Assembly records. *Standards in Genomic Sciences*, 9:1275–1277. https://doi.org/10.4056/sigs.4851102
7. Friedman, M. (1937). The use of ranks to avoid the assumption of normality implicit in the analysis of variance. *Journal of the American Statistical Association*, 32(200):675–701. https://doi.org/10.1080/01621459.1937.10503522
8. Gurevich, A., Saveliev, V., Vyahhi, N., & Tesler, G. (2013). QUAST: quality assessment tool for genome assemblies. *Bioinformatics*, 29(8):1072–1075. https://doi.org/10.1093/bioinformatics/btt086
9. Holm, S. (1979). A simple sequentially rejective multiple test procedure. *Scandinavian Journal of Statistics*, 6(2):65–70.
10. Hunt, M., Newbold, C., Berriman, M., & Otto, T. D. (2014). A comprehensive evaluation of assembly scaffolding tools. *Genome Biology*, 15(3):R42. https://doi.org/10.1186/gb-2014-15-3-r42
11. Jain, C., Rodriguez-R, L. M., Phillippy, A. M., Konstantinidis, K. T., & Aluru, S. (2018). High throughput ANI analysis of 90K prokaryotic genomes reveals clear species boundaries. *Nature Communications*, 9(1):5114. https://doi.org/10.1038/s41467-018-07641-9
12. Kendall, M. G., & Babington Smith, B. (1939). The problem of *m* rankings. *The Annals of Mathematical Statistics*, 10(3):275–287. https://doi.org/10.1214/aoms/1177732186
13. Kerby, D. S. (2014). The simple difference formula: an approach to teaching nonparametric correlation. *Comprehensive Psychology*, 3:11.IT.3.1. https://doi.org/10.2466/11.IT.3.1
14. Kitts, P. A., Church, D. M., Thibaud-Nissen, F., Choi, J., Hem, V., Sapojnikov, V., Smith, R. G., Tatusova, T., Xiang, C., Zherikov, A., DiCuccio, M., Murphy, T. D., Pruitt, K. D., & Kimchi, A. (2016). Assembly: a resource for assembled genomes at NCBI. *Nucleic Acids Research*, 44(D1):D73–D80. https://doi.org/10.1093/nar/gkv1226
15. Kolmogorov, M., Armstrong, J., Raney, B. J., Streeter, I., Dunn, M., Yang, F., Odom, D., Flicek, P., Keane, T. M., Thybert, D., Paten, B., & Pham, S. (2018). Chromosome assembly of large and complex genomes using multiple references. *Genome Research*, 28(11):1720–1732. https://doi.org/10.1101/gr.236273.118
16. Li, H. (2020). *auN: a new metric to measure assembly contiguity*. https://lh3.github.io/2020/04/08/a-new-metric-on-assembly-contiguity
17. Mangul, S., Martin, L. S., Eskin, E., & Blekhman, R. (2019). Systematic benchmarking of omics computational tools. *Nature Communications*, 10(1):1393. https://doi.org/10.1038/s41467-019-09406-4
18. Schoch, C. L., Ciufo, S., Domrachev, M., Hotton, C. L., Kannan, S., Khovanskaya, R., Leipe, D., Mcveigh, R., O'Neill, K., Robbertse, B., Sharma, S., Soussov, V., Sullivan, J. P., Sun, L., Turner, S., & Karsch-Mizrachi, I. (2020). NCBI Taxonomy: a comprehensive update on curation, resources and tools. *Database*, 2020:baaa062. https://doi.org/10.1093/database/baaa062
19. Shaw, J., & Yu, Y. W. (2023). Fast and robust metagenomic sequence comparison through sparse chaining with skani. *Nature Methods*, 20(11):1661–1665. https://doi.org/10.1038/s41592-023-02018-3
20. Weber, L. M., Saelens, W., Cannoodt, R., Soneson, C., Hapfelmeier, A., Gardner, P. P., Boulesteix, A.-L., Saeys, Y., & Robinson, M. D. (2019). Essential guidelines for computational method benchmarking. *Genome Biology*, 20(1):125. https://doi.org/10.1186/s13059-019-1738-8
21. Wilcoxon, F. (1945). Individual comparisons by ranking methods. *Biometrics Bulletin*, 1(6):80–83. https://doi.org/10.2307/3001968
