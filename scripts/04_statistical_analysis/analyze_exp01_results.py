#!/usr/bin/env python3
"""Deterministic Chapter 3 statistical analysis for RefScaff-Bench exp-01.

Consumes completed core-framework v1.0.1 outputs, Chapter 1 verified target metadata,
and Chapter 2 reference panel audit manifests to emit publication-grade summary tables,
non-parametric hypothesis tests (Friedman + Kendall's W; paired Wilcoxon + Holm-Bonferroni
+ rank-biserial r), sensitivity analyses, Spearman covariate correlations, per-class
summaries, and SHA-256 provenance.
"""

from __future__ import annotations

import hashlib
import json
import platform
import subprocess
import sys
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
import scipy
from scipy import stats

REPO_ROOT = Path(__file__).resolve().parents[2]

QUAST_METRICS_PATH = REPO_ROOT / "results/03_scaffolding/summary_tables/quast_metrics.tsv"
FAILURE_AUDIT_PATH = REPO_ROOT / "results/03_scaffolding/summary_tables/failure_audit.tsv"
RUN_PROVENANCE_PATH = REPO_ROOT / "results/03_scaffolding/provenance/run_provenance.json"
WORK_DIR = REPO_ROOT / "results/03_scaffolding/work"
VERIFIED_TARGETS_PATH = REPO_ROOT / "results/01_pair_discovery/verified_13_targets.tsv"
PANEL_AUDIT_PATH = REPO_ROOT / "results/02_reference_selection/panel_audit_summary.tsv"
PANEL_MANIFEST_PATH = REPO_ROOT / "results/02_reference_selection/reference_panel_manifest.tsv"
OUT_DIR = REPO_ROOT / "results/04_statistical_analysis"

CONDITIONS = ["REF_01", "REF_05", "REF_10", "REF_15", "REF_20"]
COND_TO_K = {"REF_01": 1, "REF_05": 5, "REF_10": 10, "REF_15": 15, "REF_20": 20}
SCAFFOLDERS = ["Medusa", "Multi-CSAR", "Ragout"]
ASSEMBLY_ORDER = ["Reference", "Target", "Medusa", "Multi-CSAR", "Ragout"]
SCAFFOLDER_MAP = {"medusa": "Medusa", "multicsar": "Multi-CSAR", "ragout": "Ragout"}

SUPP_COL_MAP = {
    "# local misassemblies": "local_misassemblies",
    "# scaffold gap ext. mis.": "scaffold_gap_ext_mis",
    "Largest alignment": "largest_alignment",
    "NA50": "NA50",
    "Total aligned length": "total_aligned_length",
}

SUMMARY_METRICS = [
    "auNGA_norm",
    "delta_auNGA_norm",
    "NGA50",
    "auNGA",
    "misassemblies",
    "local_misassemblies",
    "genome_fraction_pct",
    "ns_per_100kbp",
    "contigs",
    "contig_reduction_pct",
    "wall_seconds",
]

FRIEDMAN_METRICS = [
    "auNGA_norm",
    "NGA50",
    "misassemblies",
    "genome_fraction_pct",
    "ns_per_100kbp",
    "wall_seconds",
]

HIGHER_IS_BETTER = {"auNGA_norm": True, "misassemblies": False, "wall_seconds": False}

SCALING_STEPS = [
    ("REF_01", "REF_05"),
    ("REF_05", "REF_10"),
    ("REF_10", "REF_15"),
    ("REF_15", "REF_20"),
    ("REF_01", "REF_20"),
    ("REF_05", "REF_20"),
]

TOOL_PAIRS = [
    ("Medusa", "Multi-CSAR"),
    ("Medusa", "Ragout"),
    ("Multi-CSAR", "Ragout"),
]

COVARIATES = ["panel_med_ani", "draft_scaffolds", "gt_bp", "gc_pct", "gt_contigs"]
COV_OUTCOMES = ["auNGA_norm", "delta_auNGA_norm", "misassemblies", "wall_seconds"]
COV_CONDITIONS = ["REF_01", "REF_05", "REF_20"]

BFRAGILIS_ID = "GCA_000724665"


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def file_record(path: Path) -> dict[str, Any]:
    return {
        "path": str(path.relative_to(REPO_ROOT)),
        "bytes": path.stat().st_size,
        "mtime_utc": datetime.fromtimestamp(path.stat().st_mtime, tz=timezone.utc).isoformat(),
        "sha256": sha256_file(path),
    }


def get_git_commit() -> str:
    try:
        out = subprocess.check_output(
            ["git", "-C", str(REPO_ROOT), "rev-parse", "HEAD"],
            stderr=subprocess.DEVNULL,
            text=True,
        ).strip()
        return out
    except Exception:
        return "unknown"


def holm_adjust(pvalues: list[float] | np.ndarray) -> np.ndarray:
    p = np.asarray(pvalues, dtype=float)
    m = len(p)
    if m == 0:
        return p
    order = np.argsort(p)
    adj_sorted = np.empty(m, dtype=float)
    for rank_idx, orig_idx in enumerate(order):
        adj_sorted[rank_idx] = (m - rank_idx) * p[orig_idx]
    adj_sorted = np.maximum.accumulate(adj_sorted)
    adj_sorted = np.clip(adj_sorted, 0.0, 1.0)
    out = np.empty(m, dtype=float)
    out[order] = adj_sorted
    return out


def safe_friedman(mat: np.ndarray) -> tuple[float, float, float]:
    n, m = mat.shape
    row_ranges = np.ptp(mat, axis=1)
    if np.all(row_ranges <= 1e-12):
        return 0.0, 1.0, 0.0
    res = stats.friedmanchisquare(*[mat[:, j] for j in range(m)])
    chi2 = float(res.statistic)
    pval = float(res.pvalue)
    kendall_w = chi2 / (n * (m - 1))
    return chi2, pval, float(kendall_w)


def paired_wilcoxon_stats(
    x_a: np.ndarray, x_b: np.ndarray, metric: str
) -> dict[str, Any]:
    diff = np.asarray(x_b, dtype=float) - np.asarray(x_a, dtype=float)
    diff[np.abs(diff) <= 1e-12] = 0.0

    n_pos = int(np.sum(diff > 0))
    n_tie = int(np.sum(diff == 0))
    n_neg = int(np.sum(diff < 0))
    n_eff = n_pos + n_neg

    higher_better = HIGHER_IS_BETTER.get(metric, True)
    if higher_better:
        wins, losses = n_pos, n_neg
    else:
        wins, losses = n_neg, n_pos

    if n_eff == 0:
        stat = 0.0
        pval = 1.0
        r_rb = 0.0
    else:
        res = stats.wilcoxon(diff, zero_method="wilcox", alternative="two-sided", method="auto")
        stat = float(res.statistic)
        pval = float(res.pvalue)
        d_nz = diff[diff != 0]
        ranks = stats.rankdata(np.abs(d_nz), method="average")
        w_plus = float(np.sum(ranks[d_nz > 0]))
        w_minus = float(np.sum(ranks[d_nz < 0]))
        r_rb = (w_plus - w_minus) / (w_plus + w_minus)

    med_a = float(np.median(x_a))
    med_b = float(np.median(x_b))
    med_diff = float(np.median(diff))
    q25_diff = float(np.quantile(diff, 0.25))
    q75_diff = float(np.quantile(diff, 0.75))

    return {
        "n_pairs": int(len(diff)),
        "n_effective": n_eff,
        "median_a": med_a,
        "median_b": med_b,
        "median_diff_b_minus_a": med_diff,
        "q25_diff": q25_diff,
        "q75_diff": q75_diff,
        "iqr_diff": q75_diff - q25_diff,
        "wins_b_over_a": wins,
        "ties": n_tie,
        "losses_b_over_a": losses,
        "n_pos_b_gt_a": n_pos,
        "n_neg_b_lt_a": n_neg,
        "wilcoxon_stat": stat,
        "p_value": pval,
        "rank_biserial_r": float(r_rb),
    }


def harvest_supplementary_quast(
    expected_keys: pd.DataFrame,
) -> tuple[pd.DataFrame, dict[str, Any]]:
    report_paths = sorted(WORK_DIR.glob("*/*/evaluation/quast/transposed_report.tsv"))
    if report_paths:
        rows = []
        digest_h = hashlib.sha256()
        for p in report_paths:
            parts = p.relative_to(WORK_DIR).parts
            cond_id, sample_id = parts[0], parts[1]
            fhash = sha256_file(p)
            digest_h.update(f"{p.relative_to(REPO_ROOT)}:{fhash}\n".encode())
            df_r = pd.read_csv(p, sep="\t")
            df_r = df_r.rename(columns={"Assembly": "assembly", **SUPP_COL_MAP})
            keep = ["assembly"] + list(SUPP_COL_MAP.values())
            missing = [c for c in keep if c not in df_r.columns]
            if missing:
                raise ValueError(f"Missing columns {missing} in {p.relative_to(REPO_ROOT)}")
            sub = df_r[keep].copy()
            sub["condition_id"] = cond_id
            sub["sample_id"] = sample_id
            for c in SUPP_COL_MAP.values():
                sub[c] = pd.to_numeric(sub[c], errors="raise")
            rows.append(sub)
        supp = pd.concat(rows, ignore_index=True)
        meta = {
            "source": "results/03_scaffolding/work/*/*/evaluation/quast/transposed_report.tsv",
            "file_count": len(report_paths),
            "combined_sha256": digest_h.hexdigest(),
        }
    else:
        fallback = OUT_DIR / "master_benchmark_table.tsv"
        if not fallback.exists():
            raise FileNotFoundError(
                "Neither results/03_scaffolding/work/*/*/evaluation/quast/transposed_report.tsv "
                "nor existing results/04_statistical_analysis/master_benchmark_table.tsv found."
            )
        fb_df = pd.read_csv(fallback, sep="\t")
        keep = ["condition_id", "sample_id", "assembly"] + list(SUPP_COL_MAP.values())
        supp = fb_df[keep].copy()
        meta = {
            "source": "fallback:results/04_statistical_analysis/master_benchmark_table.tsv",
            "file_count": 1,
            "combined_sha256": sha256_file(fallback),
        }

    # Verify exact 1:1 coverage
    if len(supp) != len(expected_keys):
        raise ValueError(f"Supplementary QUAST row mismatch: {len(supp)} vs {len(expected_keys)}")
    if supp.duplicated(subset=["condition_id", "sample_id", "assembly"]).any():
        raise ValueError("Duplicate keys detected in supplementary QUAST table.")
    if supp[list(SUPP_COL_MAP.values())].isna().any().any():
        raise ValueError("Null values detected in supplementary QUAST columns.")
    return supp, meta


def compute_panel_tier_ani(
    panel_manifest: pd.DataFrame, panel_audit: pd.DataFrame
) -> pd.DataFrame:
    rows = []
    for base_acc, grp in panel_manifest.groupby("base_accession", sort=True):
        grp = grp.sort_values("panel_rank")
        for cid in CONDITIONS:
            k = COND_TO_K[cid]
            sub = grp[grp["panel_rank"] <= k]["skani_ani"].astype(float)
            if len(sub) != k:
                raise ValueError(f"Expected {k} guides for {base_acc} at {cid}, found {len(sub)}")
            q25 = float(sub.quantile(0.25))
            q75 = float(sub.quantile(0.75))
            rows.append(
                {
                    "sample_id": base_acc,
                    "condition_id": cid,
                    "panel_k": k,
                    "panel_med_ani": float(sub.median()),
                    "panel_q25_ani": q25,
                    "panel_q75_ani": q75,
                    "panel_iqr_ani": q75 - q25,
                    "panel_min_ani": float(sub.min()),
                    "panel_max_ani": float(sub.max()),
                }
            )
    ani_df = pd.DataFrame(rows)

    # Cross-check against panel_audit_summary.tsv nested medians
    audit_check = panel_audit.set_index("base_accession")
    col_map = {
        "REF_05": "nested_r05_med_ani",
        "REF_10": "nested_r10_med_ani",
        "REF_15": "nested_r15_med_ani",
        "REF_20": "nested_r20_med_ani",
    }
    for _, row in ani_df.iterrows():
        cid = row["condition_id"]
        if cid in col_map:
            expected = float(audit_check.loc[row["sample_id"], col_map[cid]])
            if abs(row["panel_med_ani"] - expected) > 1e-4:
                raise ValueError(
                    f"ANI mismatch for {row['sample_id']} {cid}: "
                    f"{row['panel_med_ani']} vs audit {expected}"
                )
    return ani_df


def build_master_table() -> tuple[pd.DataFrame, pd.DataFrame, dict[str, Any], list[str]]:
    qm = pd.read_csv(QUAST_METRICS_PATH, sep="\t")
    fa = pd.read_csv(FAILURE_AUDIT_PATH, sep="\t")
    vt = pd.read_csv(VERIFIED_TARGETS_PATH, sep="\t")
    pa = pd.read_csv(PANEL_AUDIT_PATH, sep="\t")
    pm = pd.read_csv(PANEL_MANIFEST_PATH, sep="\t")

    if len(qm) != 325:
        raise ValueError(f"Expected 325 rows in quast_metrics.tsv, got {len(qm)}")
    if len(fa) != 195:
        raise ValueError(f"Expected 195 rows in failure_audit.tsv, got {len(fa)}")
    if not ((fa["status"] == "SUCCESS").all() and (fa["exit_code"] == 0).all()):
        raise ValueError("Non-SUCCESS or non-zero exit_code detected in failure_audit.tsv")

    supp, supp_meta = harvest_supplementary_quast(qm[["condition_id", "sample_id", "assembly"]])
    ani_df = compute_panel_tier_ani(pm, pa)

    fa_clean = fa.copy()
    fa_clean["assembly"] = fa_clean["scaffolder"].map(SCAFFOLDER_MAP)
    if fa_clean["assembly"].isna().any():
        raise ValueError("Unexpected scaffolder label in failure_audit.tsv")
    fa_clean = fa_clean[
        ["condition_id", "sample_id", "assembly", "status", "exit_code", "wall_seconds", "output_bytes"]
    ]

    vt_clean = vt.rename(
        columns={
            "base_accession": "sample_id",
            "family": "family_name",
            "genus": "genus_name",
            "gt_gc_percent": "gc_pct",
        }
    )[
        [
            "sample_id",
            "phylum",
            "class_name",
            "family_name",
            "genus_name",
            "species_name",
            "draft_accession",
            "gt_accession",
            "draft_scaffolds",
            "draft_contigs",
            "gt_contigs",
            "gt_bp",
            "gc_pct",
        ]
    ]

    master = qm.merge(supp, on=["condition_id", "sample_id", "assembly"], how="inner")
    if len(master) != 325:
        raise ValueError(f"Merge with supplementary QUAST produced {len(master)} rows (expected 325)")

    master = master.merge(fa_clean, on=["condition_id", "sample_id", "assembly"], how="left")
    master = master.merge(vt_clean, on="sample_id", how="inner")
    master = master.merge(ani_df, on=["sample_id", "condition_id"], how="inner")
    if len(master) != 325:
        raise ValueError(f"Final master table produced {len(master)} rows (expected 325)")

    # Verify non-null wall_seconds on all 195 scaffolder rows
    scaff_mask = master["assembly"].isin(SCAFFOLDERS)
    if scaff_mask.sum() != 195 or master.loc[scaff_mask, "wall_seconds"].isna().any():
        raise ValueError("Missing wall_seconds on scaffolder rows")

    # Verify Target baseline consistency across all 5 tiers before delta calc
    tgt = master[master["assembly"] == "Target"].copy()
    check_cols = ["auNGA_norm", "NGA50", "misassemblies", "contigs", "genome_fraction_pct"]
    if (tgt.groupby("sample_id")[check_cols].nunique().max() > 1).any():
        raise ValueError("Target baseline metrics vary across tiers for at least one sample_id")
    tgt_base = (
        tgt.drop_duplicates(subset=["sample_id"])[
            ["sample_id"] + check_cols
        ]
        .rename(columns={c: f"target_{c}" for c in check_cols})
    )
    master = master.merge(tgt_base, on="sample_id", how="left")

    master["delta_auNGA_norm"] = master["auNGA_norm"] - master["target_auNGA_norm"]
    master["delta_NGA50"] = master["NGA50"] - master["target_NGA50"]
    master["delta_misassemblies"] = master["misassemblies"] - master["target_misassemblies"]
    master["contig_reduction_pct"] = (
        100.0 * (master["target_contigs"] - master["contigs"]) / master["target_contigs"]
    )
    master["delta_genome_fraction_pct"] = (
        master["genome_fraction_pct"] - master["target_genome_fraction_pct"]
    )
    master = master.drop(columns=[f"target_{c}" for c in check_cols])

    # Sort deterministically
    cond_cat = pd.Categorical(master["condition_id"], categories=CONDITIONS, ordered=True)
    asm_cat = pd.Categorical(master["assembly"], categories=ASSEMBLY_ORDER, ordered=True)
    master = (
        master.assign(_c=cond_cat, _a=asm_cat)
        .sort_values(["_c", "phylum", "class_name", "_a"])
        .drop(columns=["_c", "_a"])
        .reset_index(drop=True)
    )

    col_order = [
        "condition_id",
        "panel_k",
        "sample_id",
        "phylum",
        "class_name",
        "family_name",
        "genus_name",
        "species_name",
        "draft_accession",
        "gt_accession",
        "draft_scaffolds",
        "draft_contigs",
        "gt_contigs",
        "gt_bp",
        "gc_pct",
        "panel_med_ani",
        "panel_q25_ani",
        "panel_q75_ani",
        "panel_iqr_ani",
        "panel_min_ani",
        "panel_max_ani",
        "group",
        "assembly",
        "status",
        "exit_code",
        "wall_seconds",
        "output_bytes",
        "contigs",
        "total_length",
        "N50",
        "NA50",
        "NGA50",
        "auNGA",
        "auNGA_norm",
        "largest_alignment",
        "total_aligned_length",
        "genome_fraction_pct",
        "ns_per_100kbp",
        "misassemblies",
        "local_misassemblies",
        "scaffold_gap_ext_mis",
        "delta_auNGA_norm",
        "delta_NGA50",
        "delta_misassemblies",
        "contig_reduction_pct",
        "delta_genome_fraction_pct",
    ]
    master = master[col_order]

    monomorph_ids = sorted(pa.loc[pa["ani_median"] > 99.9, "base_accession"].tolist())
    return master, pa, supp_meta, monomorph_ids


def build_condition_tool_summary(master: pd.DataFrame) -> pd.DataFrame:
    rows = []

    def emit_group(scaffolder: str, condition_id: str, panel_k: int, sub: pd.DataFrame) -> None:
        for metric in SUMMARY_METRICS:
            vals = sub[metric].dropna().astype(float)
            if len(vals) == 0:
                continue
            q25 = float(vals.quantile(0.25))
            q75 = float(vals.quantile(0.75))
            rows.append(
                {
                    "scaffolder": scaffolder,
                    "condition_id": condition_id,
                    "panel_k": panel_k,
                    "n_classes": int(len(vals)),
                    "metric": metric,
                    "median": float(vals.median()),
                    "q25": q25,
                    "q75": q75,
                    "iqr": q75 - q25,
                    "mean": float(vals.mean()),
                    "sd": float(vals.std(ddof=1)) if len(vals) > 1 else 0.0,
                    "min": float(vals.min()),
                    "max": float(vals.max()),
                }
            )

    tgt_sub = master[(master["assembly"] == "Target") & (master["condition_id"] == "REF_01")]
    emit_group("Target", "TARGET", 0, tgt_sub)

    for scaff in SCAFFOLDERS:
        for cid in CONDITIONS:
            sub = master[(master["assembly"] == scaff) & (master["condition_id"] == cid)]
            emit_group(scaff, cid, COND_TO_K[cid], sub)

    return pd.DataFrame(rows)


def compute_friedman_table(
    master: pd.DataFrame, sample_ids: list[str], metrics: list[str]
) -> pd.DataFrame:
    sub = master[master["sample_id"].isin(sample_ids)].copy()
    rows = []

    # Block 1: within-tool scaling across REF_01..REF_20
    for metric in metrics:
        fam_rows = []
        for scaff in SCAFFOLDERS:
            piv = (
                sub[sub["assembly"] == scaff]
                .pivot(index="sample_id", columns="condition_id", values=metric)
                .loc[sample_ids, CONDITIONS]
            )
            mat = piv.to_numpy(dtype=float)
            chi2, pval, w = safe_friedman(mat)
            med_str = "; ".join(f"{c}={np.median(mat[:, j]):.4g}" for j, c in enumerate(CONDITIONS))
            fam_rows.append(
                {
                    "test_type": "within_tool_scaling",
                    "scope": scaff,
                    "metric": metric,
                    "n_blocks": int(len(sample_ids)),
                    "m_treatments": int(len(CONDITIONS)),
                    "chi2": chi2,
                    "p_value": pval,
                    "holm_family": f"within_tool_{metric}",
                    "holm_m": int(len(SCAFFOLDERS)),
                    "kendall_w": w,
                    "tier_or_tool_medians": med_str,
                }
            )
        p_adj = holm_adjust([r["p_value"] for r in fam_rows])
        for r, pa_val in zip(fam_rows, p_adj):
            r["p_adj"] = float(pa_val)
            rows.append(r)

    # Block 2: across-tools comparison at each tier
    for metric in metrics:
        fam_rows = []
        for cid in CONDITIONS:
            piv = (
                sub[(sub["condition_id"] == cid) & (sub["assembly"].isin(SCAFFOLDERS))]
                .pivot(index="sample_id", columns="assembly", values=metric)
                .loc[sample_ids, SCAFFOLDERS]
            )
            mat = piv.to_numpy(dtype=float)
            chi2, pval, w = safe_friedman(mat)
            med_str = "; ".join(f"{t}={np.median(mat[:, j]):.4g}" for j, t in enumerate(SCAFFOLDERS))
            fam_rows.append(
                {
                    "test_type": "across_tools_at_tier",
                    "scope": cid,
                    "metric": metric,
                    "n_blocks": int(len(sample_ids)),
                    "m_treatments": int(len(SCAFFOLDERS)),
                    "chi2": chi2,
                    "p_value": pval,
                    "holm_family": f"across_tools_{metric}",
                    "holm_m": int(len(CONDITIONS)),
                    "kendall_w": w,
                    "tier_or_tool_medians": med_str,
                }
            )
        p_adj = holm_adjust([r["p_value"] for r in fam_rows])
        for r, pa_val in zip(fam_rows, p_adj):
            r["p_adj"] = float(pa_val)
            rows.append(r)

    df = pd.DataFrame(rows)
    col_order = [
        "test_type",
        "scope",
        "metric",
        "n_blocks",
        "m_treatments",
        "chi2",
        "p_value",
        "p_adj",
        "holm_family",
        "holm_m",
        "kendall_w",
        "tier_or_tool_medians",
    ]
    return df[col_order]


def compute_wilcoxon_table(master: pd.DataFrame, sample_ids: list[str]) -> pd.DataFrame:
    sub = master[master["sample_id"].isin(sample_ids)].copy()
    tgt_base = (
        sub[(sub["assembly"] == "Target") & (sub["condition_id"] == "REF_01")]
        .set_index("sample_id")
        .loc[sample_ids]
    )

    all_rows: list[dict[str, Any]] = []

    # Family A: Baseline lift (Target vs REF_01..REF_20) per tool on auNGA_norm, misassemblies
    for metric in ["auNGA_norm", "misassemblies"]:
        metric_rows: list[dict[str, Any]] = []
        for scaff in SCAFFOLDERS:
            fam_rows: list[dict[str, Any]] = []
            piv = (
                sub[sub["assembly"] == scaff]
                .pivot(index="sample_id", columns="condition_id", values=metric)
                .loc[sample_ids, CONDITIONS]
            )
            x_a = tgt_base[metric].to_numpy(dtype=float)
            for cid in CONDITIONS:
                x_b = piv[cid].to_numpy(dtype=float)
                st = paired_wilcoxon_stats(x_a, x_b, metric)
                fam_rows.append(
                    {
                        "family": "A_baseline_lift",
                        "scope": scaff,
                        "group_a": "Target",
                        "group_b": cid,
                        "comparison": f"Target -> {cid}",
                        "metric": metric,
                        "holm_family": f"A_baseline_lift|{scaff}|{metric}",
                        "holm_m": len(CONDITIONS),
                        **st,
                    }
                )
            p_adj = holm_adjust([r["p_value"] for r in fam_rows])
            for r, pa_val in zip(fam_rows, p_adj):
                r["p_adj"] = float(pa_val)
            metric_rows.extend(fam_rows)
        p_adj_wide = holm_adjust([r["p_value"] for r in metric_rows])
        for r, pw in zip(metric_rows, p_adj_wide):
            r["p_adj_metric_wide"] = float(pw)
        all_rows.extend(metric_rows)

    # Family B: Scaling steps per tool on auNGA_norm, misassemblies, wall_seconds
    for metric in ["auNGA_norm", "misassemblies", "wall_seconds"]:
        metric_rows = []
        for scaff in SCAFFOLDERS:
            fam_rows = []
            piv = (
                sub[sub["assembly"] == scaff]
                .pivot(index="sample_id", columns="condition_id", values=metric)
                .loc[sample_ids, CONDITIONS]
            )
            for ga, gb in SCALING_STEPS:
                x_a = piv[ga].to_numpy(dtype=float)
                x_b = piv[gb].to_numpy(dtype=float)
                st = paired_wilcoxon_stats(x_a, x_b, metric)
                fam_rows.append(
                    {
                        "family": "B_scaling_steps",
                        "scope": scaff,
                        "group_a": ga,
                        "group_b": gb,
                        "comparison": f"{ga} -> {gb}",
                        "metric": metric,
                        "holm_family": f"B_scaling_steps|{scaff}|{metric}",
                        "holm_m": len(SCALING_STEPS),
                        **st,
                    }
                )
            p_adj = holm_adjust([r["p_value"] for r in fam_rows])
            for r, pa_val in zip(fam_rows, p_adj):
                r["p_adj"] = float(pa_val)
            metric_rows.extend(fam_rows)
        p_adj_wide = holm_adjust([r["p_value"] for r in metric_rows])
        for r, pw in zip(metric_rows, p_adj_wide):
            r["p_adj_metric_wide"] = float(pw)
        all_rows.extend(metric_rows)

    # Family C: Head-to-head tool comparisons at each tier
    for metric in ["auNGA_norm", "misassemblies", "wall_seconds"]:
        metric_rows = []
        for cid in CONDITIONS:
            fam_rows = []
            piv = (
                sub[(sub["condition_id"] == cid) & (sub["assembly"].isin(SCAFFOLDERS))]
                .pivot(index="sample_id", columns="assembly", values=metric)
                .loc[sample_ids, SCAFFOLDERS]
            )
            for ga, gb in TOOL_PAIRS:
                x_a = piv[ga].to_numpy(dtype=float)
                x_b = piv[gb].to_numpy(dtype=float)
                st = paired_wilcoxon_stats(x_a, x_b, metric)
                fam_rows.append(
                    {
                        "family": "C_tool_head_to_head",
                        "scope": cid,
                        "group_a": ga,
                        "group_b": gb,
                        "comparison": f"{ga} vs {gb}",
                        "metric": metric,
                        "holm_family": f"C_tool_head_to_head|{cid}|{metric}",
                        "holm_m": len(TOOL_PAIRS),
                        **st,
                    }
                )
            p_adj = holm_adjust([r["p_value"] for r in fam_rows])
            for r, pa_val in zip(fam_rows, p_adj):
                r["p_adj"] = float(pa_val)
            metric_rows.extend(fam_rows)
        p_adj_wide = holm_adjust([r["p_value"] for r in metric_rows])
        for r, pw in zip(metric_rows, p_adj_wide):
            r["p_adj_metric_wide"] = float(pw)
        all_rows.extend(metric_rows)

    df = pd.DataFrame(all_rows)
    col_order = [
        "family",
        "scope",
        "group_a",
        "group_b",
        "comparison",
        "metric",
        "n_pairs",
        "n_effective",
        "median_a",
        "median_b",
        "median_diff_b_minus_a",
        "q25_diff",
        "q75_diff",
        "iqr_diff",
        "wins_b_over_a",
        "ties",
        "losses_b_over_a",
        "n_pos_b_gt_a",
        "n_neg_b_lt_a",
        "wilcoxon_stat",
        "p_value",
        "p_adj",
        "p_adj_metric_wide",
        "holm_family",
        "holm_m",
        "rank_biserial_r",
    ]
    return df[col_order]


def build_sensitivity_table(
    master: pd.DataFrame, all_ids: list[str], monomorph_ids: list[str]
) -> pd.DataFrame:
    cohorts = {
        "full_13": all_ids,
        "no_bfragilis_12": [s for s in all_ids if s != BFRAGILIS_ID],
        "no_monomorphs_10": [s for s in all_ids if s not in monomorph_ids],
    }
    sens_metrics = ["auNGA_norm", "misassemblies", "wall_seconds"]
    key_steps = {"REF_01 -> REF_05", "REF_01 -> REF_20", "REF_05 -> REF_20"}

    def friedman_direction_tag(
        sub: pd.DataFrame, ids: list[str], test_type: str, scope: str, metric: str
    ) -> tuple[str, float]:
        ss = sub[sub["sample_id"].isin(ids)]
        if test_type == "within_tool_scaling":
            m1 = float(ss[(ss["assembly"] == scope) & (ss["condition_id"] == "REF_01")][metric].median())
            m20 = float(ss[(ss["assembly"] == scope) & (ss["condition_id"] == "REF_20")][metric].median())
            delta = m20 - m1
            tag = "up" if delta > 1e-12 else ("down" if delta < -1e-12 else "flat")
            return tag, delta
        # across_tools_at_tier == REF_20
        meds = {
            t: float(ss[(ss["assembly"] == t) & (ss["condition_id"] == scope)][metric].median())
            for t in SCAFFOLDERS
        }
        higher = HIGHER_IS_BETTER.get(metric, True)
        winner = max(meds, key=meds.get) if higher else min(meds, key=meds.get)
        return f"best={winner}", meds[winner]

    records = []
    for cohort_name, ids in cohorts.items():
        fr = compute_friedman_table(master, ids, sens_metrics)
        wx = compute_wilcoxon_table(master, ids)

        # 1. Primary within-tool Friedman + REF_20 across-tool Friedman
        fr_keep = fr[
            (fr["test_type"] == "within_tool_scaling")
            | ((fr["test_type"] == "across_tools_at_tier") & (fr["scope"] == "REF_20"))
        ]
        for _, r in fr_keep.iterrows():
            dtag, dval = friedman_direction_tag(master, ids, r["test_type"], r["scope"], r["metric"])
            records.append(
                {
                    "cohort": cohort_name,
                    "n_classes": len(ids),
                    "test_class": f"friedman_{r['test_type']}",
                    "scope": r["scope"],
                    "comparison": "REF_01..REF_20" if r["test_type"] == "within_tool_scaling" else "Medusa vs Multi-CSAR vs Ragout",
                    "metric": r["metric"],
                    "statistic": float(r["chi2"]),
                    "effect_size_name": "kendall_w",
                    "effect_size": float(r["kendall_w"]),
                    "median_diff_or_delta": dval,
                    "direction_tag": dtag,
                    "p_value": float(r["p_value"]),
                    "p_adj": float(r["p_adj"]),
                    "holm_m": int(r["holm_m"]),
                    "sig_005": bool(r["p_adj"] < 0.05),
                }
            )

        # 2. Key scaling Wilcoxon (using full 6-test Family B Holm adjustment)
        wx_b = wx[(wx["family"] == "B_scaling_steps") & (wx["comparison"].isin(key_steps))]
        for _, r in wx_b.iterrows():
            d = float(r["median_diff_b_minus_a"])
            dtag = "up" if d > 1e-12 else ("down" if d < -1e-12 else "flat")
            records.append(
                {
                    "cohort": cohort_name,
                    "n_classes": len(ids),
                    "test_class": "wilcoxon_scaling_step",
                    "scope": r["scope"],
                    "comparison": r["comparison"],
                    "metric": r["metric"],
                    "statistic": float(r["wilcoxon_stat"]),
                    "effect_size_name": "rank_biserial_r",
                    "effect_size": float(r["rank_biserial_r"]),
                    "median_diff_or_delta": d,
                    "direction_tag": dtag,
                    "p_value": float(r["p_value"]),
                    "p_adj": float(r["p_adj"]),
                    "holm_m": int(r["holm_m"]),
                    "sig_005": bool(r["p_adj"] < 0.05),
                }
            )

        # 3. REF_20 head-to-head Wilcoxon (using Family C REF_20 Holm adjustment, m=3)
        wx_c = wx[(wx["family"] == "C_tool_head_to_head") & (wx["scope"] == "REF_20")]
        for _, r in wx_c.iterrows():
            d = float(r["median_diff_b_minus_a"])
            dtag = "b>a" if d > 1e-12 else ("b<a" if d < -1e-12 else "tie")
            records.append(
                {
                    "cohort": cohort_name,
                    "n_classes": len(ids),
                    "test_class": "wilcoxon_tool_ref20",
                    "scope": r["scope"],
                    "comparison": r["comparison"],
                    "metric": r["metric"],
                    "statistic": float(r["wilcoxon_stat"]),
                    "effect_size_name": "rank_biserial_r",
                    "effect_size": float(r["rank_biserial_r"]),
                    "median_diff_or_delta": d,
                    "direction_tag": dtag,
                    "p_value": float(r["p_value"]),
                    "p_adj": float(r["p_adj"]),
                    "holm_m": int(r["holm_m"]),
                    "sig_005": bool(r["p_adj"] < 0.05),
                }
            )

    df = pd.DataFrame(records)
    key_cols = ["test_class", "scope", "comparison", "metric"]
    ref_map = (
        df[df["cohort"] == "full_13"]
        .set_index(key_cols)[["direction_tag", "effect_size", "sig_005", "p_adj"]]
        .rename(
            columns={
                "direction_tag": "ref_direction_tag",
                "effect_size": "ref_effect_size",
                "sig_005": "ref_sig_005",
                "p_adj": "ref_p_adj",
            }
        )
    )
    df = df.merge(ref_map.reset_index(), on=key_cols, how="left")

    def dir_ok(row: pd.Series) -> bool:
        if row["cohort"] == "full_13":
            return True
        if row["test_class"].startswith("friedman_"):
            return bool(row["direction_tag"] == row["ref_direction_tag"])
        # For Wilcoxon: match sign of rank_biserial_r (or exact tag when median diff == 0)
        if row["direction_tag"] == row["ref_direction_tag"]:
            return True
        if abs(row["effect_size"]) <= 1e-12 and abs(row["ref_effect_size"]) <= 1e-12:
            return True
        return bool(np.sign(row["effect_size"]) == np.sign(row["ref_effect_size"]))

    df["direction_consistent"] = df.apply(dir_ok, axis=1)
    df["significance_consistent"] = df["sig_005"] == df["ref_sig_005"]
    return df


def build_covariate_correlations(master: pd.DataFrame) -> pd.DataFrame:
    rows = []
    for cid in COV_CONDITIONS:
        for scaff in SCAFFOLDERS:
            sub = master[(master["condition_id"] == cid) & (master["assembly"] == scaff)].sort_values("sample_id")
            for outcome in COV_OUTCOMES:
                fam_rows = []
                y = sub[outcome].to_numpy(dtype=float)
                for cov in COVARIATES:
                    x = sub[cov].to_numpy(dtype=float)
                    if np.ptp(x) <= 1e-12 or np.ptp(y) <= 1e-12:
                        rho, pval = 0.0, 1.0
                    else:
                        res = stats.spearmanr(x, y)
                        rho = float(res.statistic)
                        pval = float(res.pvalue)
                    fam_rows.append(
                        {
                            "condition_id": cid,
                            "scaffolder": scaff,
                            "outcome": outcome,
                            "covariate": cov,
                            "n_classes": int(len(sub)),
                            "spearman_rho": rho,
                            "p_value": pval,
                            "holm_family": f"{cid}|{scaff}|{outcome}",
                            "holm_m": len(COVARIATES),
                        }
                    )
                p_adj = holm_adjust([r["p_value"] for r in fam_rows])
                for r, pa_val in zip(fam_rows, p_adj):
                    r["p_adj"] = float(pa_val)
                    rows.append(r)
    return pd.DataFrame(rows)


def build_per_class_summary(master: pd.DataFrame) -> pd.DataFrame:
    scaff_df = master[master["assembly"].isin(SCAFFOLDERS)].copy()
    tgt_df = (
        master[(master["assembly"] == "Target") & (master["condition_id"] == "REF_01")]
        .sort_values(["phylum", "class_name"])
    )
    rows = []
    for _, tr in tgt_df.iterrows():
        sid = tr["sample_id"]
        sub = scaff_df[scaff_df["sample_id"] == sid]
        best_idx = sub["auNGA_norm"].idxmax()
        best = sub.loc[best_idx]
        r01_ani = float(
            master[(master["sample_id"] == sid) & (master["condition_id"] == "REF_01")]["panel_med_ani"].iloc[0]
        )
        r20_ani = float(
            master[(master["sample_id"] == sid) & (master["condition_id"] == "REF_20")]["panel_med_ani"].iloc[0]
        )

        rec: dict[str, Any] = {
            "phylum": tr["phylum"],
            "class_name": tr["class_name"],
            "genus_name": tr["genus_name"],
            "species_name": tr["species_name"],
            "sample_id": sid,
            "draft_scaffolds": int(tr["draft_scaffolds"]),
            "draft_contigs": int(tr["draft_contigs"]),
            "gt_contigs": int(tr["gt_contigs"]),
            "gt_bp": int(tr["gt_bp"]),
            "gc_pct": float(tr["gc_pct"]),
            "panel_r01_ani": r01_ani,
            "panel_r20_med_ani": r20_ani,
            "target_auNGA_norm": float(tr["auNGA_norm"]),
            "target_misassemblies": float(tr["misassemblies"]),
            "best_scaffolder": best["assembly"],
            "best_condition_id": best["condition_id"],
            "best_auNGA_norm": float(best["auNGA_norm"]),
            "best_gain_over_target": float(best["auNGA_norm"] - tr["auNGA_norm"]),
        }
        for scaff in SCAFFOLDERS:
            key = scaff.lower().replace("-", "")
            tsub = sub[sub["assembly"] == scaff].set_index("condition_id")
            v01 = float(tsub.loc["REF_01", "auNGA_norm"])
            v05 = float(tsub.loc["REF_05", "auNGA_norm"])
            v20 = float(tsub.loc["REF_20", "auNGA_norm"])
            rec[f"{key}_r01_auNGA_norm"] = v01
            rec[f"{key}_r05_auNGA_norm"] = v05
            rec[f"{key}_r20_auNGA_norm"] = v20
            rec[f"{key}_delta_r01_to_r20_auNGA_norm"] = v20 - v01
            rec[f"{key}_r20_misassemblies"] = float(tsub.loc["REF_20", "misassemblies"])
            rec[f"{key}_r20_wall_seconds"] = float(tsub.loc["REF_20", "wall_seconds"])
        rows.append(rec)
    return pd.DataFrame(rows)


def main() -> None:
    OUT_DIR.mkdir(parents=True, exist_ok=True)

    master, pa, supp_meta, monomorph_ids = build_master_table()
    all_ids = sorted(master["sample_id"].unique().tolist())
    if len(all_ids) != 13:
        raise ValueError(f"Expected 13 unique targets, found {len(all_ids)}")

    cond_summary = build_condition_tool_summary(master)
    friedman_df = compute_friedman_table(master, all_ids, FRIEDMAN_METRICS)
    wilcoxon_df = compute_wilcoxon_table(master, all_ids)
    sensitivity_df = build_sensitivity_table(master, all_ids, monomorph_ids)
    covariates_df = build_covariate_correlations(master)
    per_class_df = build_per_class_summary(master)

    out_files = {
        "master_benchmark_table": (OUT_DIR / "master_benchmark_table.tsv", master),
        "condition_tool_summary": (OUT_DIR / "condition_tool_summary.tsv", cond_summary),
        "friedman_scaling_tests": (OUT_DIR / "friedman_scaling_tests.tsv", friedman_df),
        "wilcoxon_pairwise_tests": (OUT_DIR / "wilcoxon_pairwise_tests.tsv", wilcoxon_df),
        "sensitivity_analysis": (OUT_DIR / "sensitivity_analysis.tsv", sensitivity_df),
        "covariate_correlations": (OUT_DIR / "covariate_correlations.tsv", covariates_df),
        "per_class_summary": (OUT_DIR / "per_class_summary.tsv", per_class_df),
    }

    for _, (path, df) in out_files.items():
        df.to_csv(path, sep="\t", index=False)

    # Sanity verification of sensitivity full_13 vs primary tables
    sens_f13_wx = sensitivity_df[
        (sensitivity_df["cohort"] == "full_13")
        & (sensitivity_df["test_class"].isin(["wilcoxon_scaling_step", "wilcoxon_tool_ref20"]))
    ]
    wx_lookup = wilcoxon_df.set_index(["scope", "comparison", "metric"])["p_adj"]
    for _, row in sens_f13_wx.iterrows():
        ref_p = float(wx_lookup.loc[(row["scope"], row["comparison"], row["metric"])])
        if abs(float(row["p_adj"]) - ref_p) > 1e-12:
            raise AssertionError(
                f"Sensitivity full_13 p_adj mismatch for {row['scope']} {row['comparison']} {row['metric']}"
            )

    provenance = {
        "generated_utc": datetime.now(timezone.utc).isoformat(),
        "git_commit": get_git_commit(),
        "python_version": platform.python_version(),
        "packages": {
            "scipy": scipy.__version__,
            "pandas": pd.__version__,
            "numpy": np.__version__,
        },
        "design": {
            "n_classes": len(all_ids),
            "conditions": CONDITIONS,
            "scaffolders": SCAFFOLDERS,
            "total_scaffolding_jobs": 195,
            "success_jobs": 195,
            "sensitivity_cohorts": {
                "full_13": all_ids,
                "no_bfragilis_12_excluded": [BFRAGILIS_ID],
                "no_monomorphs_10_excluded": monomorph_ids,
            },
        },
        "script": file_record(Path(__file__).resolve()),
        "inputs": {
            "quast_metrics": file_record(QUAST_METRICS_PATH),
            "failure_audit": file_record(FAILURE_AUDIT_PATH),
            "run_provenance": file_record(RUN_PROVENANCE_PATH),
            "verified_13_targets": file_record(VERIFIED_TARGETS_PATH),
            "panel_audit_summary": file_record(PANEL_AUDIT_PATH),
            "reference_panel_manifest": file_record(PANEL_MANIFEST_PATH),
            "supplementary_quast_reports": supp_meta,
        },
        "outputs": {name: file_record(path) for name, (path, _) in out_files.items()},
    }

    def _has_absolute_host_path(obj: Any) -> bool:
        if isinstance(obj, dict):
            return any(
                (k == "path" and isinstance(v, str) and Path(v).is_absolute())
                or _has_absolute_host_path(v)
                for k, v in obj.items()
            )
        if isinstance(obj, list):
            return any(_has_absolute_host_path(x) for x in obj)
        return False

    prov_text = json.dumps(provenance, indent=2) + "\n"
    if _has_absolute_host_path(provenance):
        raise RuntimeError("Refusing to write provenance.json containing an absolute host path!")
    (OUT_DIR / "provenance.json").write_text(prov_text, encoding="utf-8")

    print(f"[analyze_exp01] Wrote {len(out_files)} TSVs + provenance.json to {OUT_DIR.relative_to(REPO_ROOT)}")
    print(f"  master_benchmark_table   : {len(master)} rows")
    print(f"  condition_tool_summary   : {len(cond_summary)} rows")
    print(f"  friedman_scaling_tests   : {len(friedman_df)} rows")
    print(f"  wilcoxon_pairwise_tests  : {len(wilcoxon_df)} rows")
    print(f"  sensitivity_analysis     : {len(sensitivity_df)} rows (monomorphs excluded: {monomorph_ids})")
    print(f"  covariate_correlations   : {len(covariates_df)} rows")
    print(f"  per_class_summary        : {len(per_class_df)} rows")


if __name__ == "__main__":
    main()
