#!/usr/bin/env python3
"""Generate portable core-framework v1.0.1 config.yaml and samples.tsv for exp-01."""

from __future__ import annotations

import argparse
import csv
from pathlib import Path
import sys
from typing import Any

import yaml

REPO_ROOT = Path(__file__).resolve().parents[2]
DEFAULT_VERIFIED_TSV = REPO_ROOT / "results" / "01_pair_discovery" / "verified_13_targets.tsv"
DEFAULT_DATA_DIR = REPO_ROOT / "data"
DEFAULT_PROD_OUT = REPO_ROOT / "config" / "03_scaffolding"
DEFAULT_SMOKE_OUT = REPO_ROOT / "logs" / "03_scaffolding" / "smoke_config"

SMOKE_BASE_ACCESSION = "GCA_009156025"
EXPECTED_TARGET_COUNT = 13
EXPECTED_PANEL_SIZE = 20

MANIFEST_COLUMNS = (
    "sample_id",
    "group",
    "target_fasta",
    "guides_dir",
    "reference_fasta",
)


def _verify_target_inputs(row: dict[str, str], data_dir: Path) -> dict[str, str]:
    """Verify draft FASTA, GT FASTA, and 20 zero-padded panel FASTAs on disk."""
    base_acc = row["base_accession"].strip()
    class_name = row["class_name"].strip()
    draft_acc = row["draft_accession"].strip()
    gt_acc = row["gt_accession"].strip()

    rel_target = f"targets/draft/{draft_acc}.fna"
    rel_guides = f"references/panels/{base_acc}"
    rel_ref = f"targets/ground_truth/{gt_acc}.fna"

    target_path = data_dir / rel_target
    ref_path = data_dir / rel_ref
    guides_path = data_dir / rel_guides

    if not target_path.is_file() or target_path.stat().st_size == 0:
        raise FileNotFoundError(f"[{base_acc}] Missing or empty draft FASTA: {target_path}")
    if not ref_path.is_file() or ref_path.stat().st_size == 0:
        raise FileNotFoundError(f"[{base_acc}] Missing or empty ground-truth FASTA: {ref_path}")
    if not guides_path.is_dir():
        raise FileNotFoundError(f"[{base_acc}] Missing reference panel directory: {guides_path}")

    guide_files = sorted(
        f for f in guides_path.iterdir()
        if f.is_file() and f.suffix.lower() == ".fna" and f.stat().st_size > 0
    )
    if len(guide_files) != EXPECTED_PANEL_SIZE:
        raise ValueError(
            f"[{base_acc}] Expected {EXPECTED_PANEL_SIZE} non-empty .fna guides in {guides_path}, "
            f"found {len(guide_files)}"
        )

    expected_prefixes = [f"ref_{idx:02d}_" for idx in range(1, EXPECTED_PANEL_SIZE + 1)]
    observed_prefixes = [f.name[:7] for f in guide_files]
    if observed_prefixes != expected_prefixes:
        raise ValueError(
            f"[{base_acc}] Panel prefix ordering mismatch in {guides_path}: "
            f"{observed_prefixes} != {expected_prefixes}"
        )

    return {
        "sample_id": base_acc,
        "group": class_name,
        "target_fasta": rel_target,
        "guides_dir": rel_guides,
        "reference_fasta": rel_ref,
    }


def _build_condition_block(condition_id: str, panel_top_k: int) -> dict[str, Any]:
    """Build one audit-hardened condition block with constant baseline tool flags."""
    return {
        "condition_id": condition_id,
        "panel_top_k": panel_top_k,
        "medusa_params": {
            "distance_estimation": False,
            "weighting_w2": False,
            "random_rounds": 5,
        },
        "multicsar_params": {
            "aligner": "nuc",
            "weighting": False,
        },
        "ragout_params": {
            "tree_mode": "auto_synteny",
            "synteny_blocks_schedule": [
                [5000, 500, 100],
                [500, 100, 50],
            ],
            "refine": False,
            "solid_scaffolds": False,
            "repeats": False,
            "include_unplaced": True,
        },
        "standardization": {
            "gap_padding_mode": "native",
            "fixed_gap_bp": 100,
        },
    }


def _build_config_dict(smoke: bool) -> dict[str, Any]:
    """Construct container-portable config.yaml dictionary conforming to core-framework schema.json."""
    tiers = [(1, "REF_01"), (5, "REF_05")] if smoke else [
        (1, "REF_01"),
        (5, "REF_05"),
        (10, "REF_10"),
        (15, "REF_15"),
        (20, "REF_20"),
    ]
    title = (
        "Reference Panel Count Scaling Smoke Test (REF_01 & REF_05)"
        if smoke
        else "Reference Panel Count Scaling (REF_01 to REF_20)"
    )
    desc = (
        "1-genus smoke validation (Mycoplasmopsis bovis GCA_009156025) across REF_01 and REF_05."
        if smoke
        else (
            "Evaluate contiguity, misassemblies, and auNGA_norm across 13 bacterial Classes "
            "as nested same-species reference panel size scales from 1 to 20 guides."
        )
    )

    return {
        "experiment": {
            "id": "exp-01",
            "title": title,
            "description": desc,
        },
        "paths": {
            "samples_tsv": "/config/samples.tsv",
            "data_root": "/data",
            "results_dir": "/results",
            "work_dir": "/results/work",
            "databases_dir": None,
        },
        "sanitization": {
            "allowed_alphabet": "ATCGN",
            "replace_char": "N",
            "enforce_unique_headers_for_ragout": True,
        },
        "scaffolders": {
            "enabled": ["medusa", "multicsar", "ragout"],
        },
        "conditions": [_build_condition_block(cid, k) for k, cid in tiers],
        "ani": {
            "enabled": False,
            "method": "skani",
            "anti_leakage_max_ani": 99.0,
        },
        "mining": {
            "enabled": False,
        },
        "execution": {
            "threads_per_job": 4,
            "scaffolder_timeout_sec": 21600,
            "keep_workdirs": False,
        },
    }


def generate_configs(
    *,
    verified_tsv: Path,
    data_dir: Path,
    out_dir: Path,
    smoke: bool = False,
    smoke_sample: str = SMOKE_BASE_ACCESSION,
) -> tuple[Path, Path]:
    """Verify staged inputs and emit portable samples.tsv + config.yaml."""
    if not verified_tsv.is_file():
        raise FileNotFoundError(f"Verified targets table not found: {verified_tsv}")

    with verified_tsv.open("r", encoding="utf-8", newline="") as fh:
        raw_rows = list(csv.DictReader(fh, delimiter="\t"))

    if len(raw_rows) != EXPECTED_TARGET_COUNT:
        raise ValueError(f"Expected {EXPECTED_TARGET_COUNT} targets in {verified_tsv}, found {len(raw_rows)}")

    manifest_rows = [_verify_target_inputs(row, data_dir) for row in raw_rows]

    if smoke:
        manifest_rows = [r for r in manifest_rows if r["sample_id"] == smoke_sample]
        if len(manifest_rows) != 1:
            raise ValueError(f"Smoke sample '{smoke_sample}' not found in {verified_tsv}")

    out_dir.mkdir(parents=True, exist_ok=True)
    samples_path = out_dir / "samples.tsv"
    config_path = out_dir / "config.yaml"

    with samples_path.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=MANIFEST_COLUMNS, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(manifest_rows)

    cfg = _build_config_dict(smoke=smoke)
    header = (
        "# RefScaff-Bench Exp 01: Reference Panel Count Scaling\n"
        "# Auto-generated by scripts/03_scaffolding/generate_scaffolding_config.py\n"
        "# Container-portable configuration (mounts: /config, /data, /results).\n\n"
    )
    yaml_body = yaml.safe_dump(cfg, sort_keys=False, default_flow_style=False)
    full_text = header + yaml_body

    allowed_container_prefixes = ("/config", "/data", "/results")
    for key, val in cfg["paths"].items():
        if isinstance(val, str) and not val.startswith(allowed_container_prefixes):
            raise RuntimeError(f"Non-container path '{val}' detected in config paths.{key}!")
    for row in manifest_rows:
        for col in ("target_fasta", "guides_dir", "reference_fasta"):
            if Path(row[col]).is_absolute():
                raise RuntimeError(f"Absolute host path '{row[col]}' detected in samples.tsv column {col}!")

    config_path.write_text(full_text, encoding="utf-8")
    return config_path, samples_path


def build_arg_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument(
        "--verified-tsv",
        type=Path,
        default=DEFAULT_VERIFIED_TSV,
        help="Path to results/01_pair_discovery/verified_13_targets.tsv",
    )
    p.add_argument(
        "--data-dir",
        type=Path,
        default=DEFAULT_DATA_DIR,
        help="Path to local data/ root containing targets/ and references/panels/",
    )
    p.add_argument(
        "--out-dir",
        type=Path,
        default=None,
        help="Output directory for config.yaml and samples.tsv",
    )
    p.add_argument(
        "--smoke",
        action="store_true",
        help="Generate 1-sample (GCA_009156025) REF_01 + REF_05 smoke config under logs/03_scaffolding/smoke_config/",
    )
    p.add_argument(
        "--smoke-sample",
        default=SMOKE_BASE_ACCESSION,
        help=f"Base accession for --smoke mode (default: {SMOKE_BASE_ACCESSION})",
    )
    return p


def main(argv: list[str] | None = None) -> int:
    args = build_arg_parser().parse_args(argv)
    out_dir = args.out_dir if args.out_dir is not None else (DEFAULT_SMOKE_OUT if args.smoke else DEFAULT_PROD_OUT)
    cfg_path, smp_path = generate_configs(
        verified_tsv=args.verified_tsv,
        data_dir=args.data_dir,
        out_dir=out_dir,
        smoke=args.smoke,
        smoke_sample=args.smoke_sample,
    )
    mode_lbl = "SMOKE" if args.smoke else "PRODUCTION"
    print(f"[{mode_lbl}] Verified 13/13 staged targets & 260/260 panel FASTAs.")
    print(f"[{mode_lbl}] Wrote config : {cfg_path.relative_to(REPO_ROOT) if cfg_path.is_relative_to(REPO_ROOT) else cfg_path}")
    print(f"[{mode_lbl}] Wrote samples: {smp_path.relative_to(REPO_ROOT) if smp_path.is_relative_to(REPO_ROOT) else smp_path}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
