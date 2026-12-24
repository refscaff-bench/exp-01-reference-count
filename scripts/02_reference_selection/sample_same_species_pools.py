#!/usr/bin/env python3
"""Offline metadata-first same-species pool screening and deterministic queue export."""

from __future__ import annotations

import argparse
import csv
import logging
import random
import sys
import zlib
from pathlib import Path
from typing import Any

import yaml


def setup_logger(log_path: Path | None) -> logging.Logger:
    logger = logging.getLogger("sample_same_species_pools")
    logger.setLevel(logging.INFO)
    logger.handlers.clear()
    fmt = logging.Formatter("%(asctime)s [%(levelname)-7s] %(message)s", "%Y-%m-%d %H:%M:%S")
    sh = logging.StreamHandler(sys.stdout)
    sh.setFormatter(fmt)
    logger.addHandler(sh)
    if log_path is not None:
        log_path.parent.mkdir(parents=True, exist_ok=True)
        fh = logging.FileHandler(log_path, mode="w")
        fh.setFormatter(fmt)
        logger.addHandler(fh)
    return logger


def norm_meta(val: str | None) -> str:
    v = (val or "").strip()
    return "" if v.lower() == "na" else v


def base_prefix(acc: str) -> str:
    return acc.strip().split(".")[0]


def load_targets(verified_path: Path, pairs_path: Path) -> list[dict[str, Any]]:
    with verified_path.open(newline="") as fh:
        verified_rows = list(csv.DictReader(fh, delimiter="\t"))
    if len(verified_rows) != 13:
        raise ValueError(f"Expected 13 verified targets, found {len(verified_rows)}")

    want_bases = {r["base_accession"] for r in verified_rows}
    pairs_by_base: dict[str, dict[str, str]] = {}
    with pairs_path.open(newline="") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            b = row["base_accession"]
            if b in want_bases:
                pairs_by_base[b] = row

    missing = want_bases - set(pairs_by_base)
    if missing:
        raise ValueError(f"Targets missing from contrasting pairs table: {sorted(missing)}")

    targets: list[dict[str, Any]] = []
    for vr in verified_rows:
        b = vr["base_accession"]
        pr = pairs_by_base[b]
        gt_bp_raw = norm_meta(vr.get("fasta_gt_bp")) or norm_meta(vr.get("gt_bp"))
        if not gt_bp_raw:
            raise ValueError(f"Missing gt_bp for target {b}")

        gt_bp_val = norm_meta(pr.get("bioproject"))
        draft_bp_val = norm_meta(pr.get("draft_bioproject"))
        gt_bs_val = norm_meta(pr.get("biosample"))
        draft_bs_val = norm_meta(pr.get("draft_biosample"))
        gt_paired_val = norm_meta(pr.get("gbrs_paired_asm"))

        target_paired_bases = set()
        if gt_paired_val:
            target_paired_bases.add(base_prefix(gt_paired_val))
        if b.startswith("GCA_"):
            target_paired_bases.add("GCF_" + b[4:])

        targets.append({
            "phylum": vr["phylum"],
            "class_name": vr["class_name"],
            "genus_name": vr["genus"],
            "species_name": vr["species_name"],
            "species_taxid": pr["species_taxid"].strip(),
            "base_accession": b,
            "draft_accession": vr["draft_accession"],
            "gt_accession": vr["gt_accession"],
            "gt_bp": int(gt_bp_raw),
            "draft_bioproject": draft_bp_val,
            "gt_bioproject": gt_bp_val,
            "target_bioprojects": {x for x in (gt_bp_val, draft_bp_val) if x},
            "draft_biosample": draft_bs_val,
            "gt_biosample": gt_bs_val,
            "target_biosamples": {x for x in (gt_bs_val, draft_bs_val) if x},
            "gt_paired_asm": gt_paired_val,
            "target_paired_bases": target_paired_bases,
        })
    return targets


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--config", required=True, help="Path to config/02_refs.yaml")
    ap.add_argument("--log", default=None, help="Optional log file path")
    args = ap.parse_args()

    cfg = yaml.safe_load(Path(args.config).read_text())
    logger = setup_logger(Path(args.log) if args.log else None)

    verified_path = Path(cfg["inputs"]["verified_targets"])
    pairs_path = Path(cfg["inputs"]["contrasting_pairs"])
    summary_path = Path(cfg["inputs"]["assembly_summary"])
    results_dir = Path(cfg["outputs"]["results_dir"])
    per_target_dir = results_dir / "per_target"
    per_target_dir.mkdir(parents=True, exist_ok=True)

    good_levels = set(cfg["filtering"]["good_assembly_levels"])
    req_version_status = str(cfg["filtering"]["reference_version_status"])
    min_contigs = int(cfg["filtering"]["min_ref_contigs"])
    max_contigs = int(cfg["filtering"]["max_ref_contigs"])
    ratio_min = float(cfg["filtering"]["ref_len_ratio_min"])
    ratio_max = float(cfg["filtering"]["ref_len_ratio_max"])
    excl_keywords = [k.lower() for k in cfg["filtering"]["exclude_refseq_keywords"]]

    panel_size = int(cfg["sampling"]["panel_size"])
    random_seed = int(cfg["sampling"]["random_seed"])
    queue_size = int(cfg["sampling"]["queue_size"])

    targets = load_targets(verified_path, pairs_path)
    targets_by_base = {t["base_accession"]: t for t in targets}
    gt_acc_to_base = {t["gt_accession"]: t["base_accession"] for t in targets}
    sp_taxid_to_bases: dict[str, list[str]] = {}
    for t in targets:
        sp_taxid_to_bases.setdefault(t["species_taxid"], []).append(t["base_accession"])

    counters: dict[str, dict[str, int]] = {
        t["base_accession"]: {
            "total_same_species_records": 0,
            "excl_not_latest": 0,
            "excl_assembly_level": 0,
            "excl_contig_count": 0,
            "hq_same_species_records": 0,
            "excl_self_prefix": 0,
            "excl_paired_asm": 0,
            "excl_gt_bioproject": 0,
            "excl_draft_only_bioproject": 0,
            "excl_bioproject_total": 0,
            "excl_gt_biosample": 0,
            "excl_draft_only_biosample": 0,
            "excl_biosample_total": 0,
            "excl_metagenome_contaminated": 0,
            "excl_length_ratio": 0,
            "clean_pool_size": 0,
        }
        for t in targets
    }
    clean_pools: dict[str, list[dict[str, Any]]] = {t["base_accession"]: [] for t in targets}
    gt_verified: set[str] = set()

    logger.info(f"Streaming NCBI assembly summary: {summary_path}")
    n_rows = 0
    header: list[str] | None = None
    col_idx: dict[str, int] = {}

    with summary_path.open("r", encoding="utf-8", errors="replace") as fh:
        for line in fh:
            if header is None:
                if line.startswith("##"):
                    continue
                if line.startswith("#"):
                    header = line.lstrip("#").rstrip("\r\n").split("\t")
                    col_idx = {name: i for i, name in enumerate(header)}
                    required_cols = [
                        "assembly_accession", "bioproject", "biosample", "taxid",
                        "species_taxid", "organism_name", "infraspecific_name",
                        "isolate", "version_status", "assembly_level", "seq_rel_date",
                        "gbrs_paired_asm", "excluded_from_refseq", "genome_size",
                        "scaffold_count", "contig_count",
                    ]
                    missing_cols = [c for c in required_cols if c not in col_idx]
                    if missing_cols:
                        raise ValueError(f"Missing columns in assembly summary: {missing_cols}")
                    continue
            if not line.strip():
                continue

            n_rows += 1
            parts = line.rstrip("\r\n").split("\t")
            acc = parts[col_idx["assembly_accession"]].strip()
            sp_taxid = parts[col_idx["species_taxid"]].strip()

            # Cross-verify target GT row against joined metadata
            if acc in gt_acc_to_base:
                tb = gt_acc_to_base[acc]
                t = targets_by_base[tb]
                gt_verified.add(tb)
                obs_sp = sp_taxid
                obs_bp = norm_meta(parts[col_idx["bioproject"]])
                obs_bs = norm_meta(parts[col_idx["biosample"]])
                obs_pair = norm_meta(parts[col_idx["gbrs_paired_asm"]])
                if obs_sp != t["species_taxid"]:
                    raise ValueError(f"{tb} species_taxid mismatch: {obs_sp} vs {t['species_taxid']}")
                if obs_bp != t["gt_bioproject"]:
                    raise ValueError(f"{tb} gt_bioproject mismatch: {obs_bp} vs {t['gt_bioproject']}")
                if obs_bs != t["gt_biosample"]:
                    raise ValueError(f"{tb} gt_biosample mismatch: {obs_bs} vs {t['gt_biosample']}")
                if obs_pair != t["gt_paired_asm"]:
                    raise ValueError(f"{tb} gt_paired_asm mismatch: {obs_pair} vs {t['gt_paired_asm']}")

            if sp_taxid not in sp_taxid_to_bases:
                continue

            version_status = parts[col_idx["version_status"]].strip()
            asm_level = parts[col_idx["assembly_level"]].strip()
            contig_raw = parts[col_idx["contig_count"]].strip()
            scaff_raw = parts[col_idx["scaffold_count"]].strip()
            genome_size_raw = parts[col_idx["genome_size"]].strip()
            cand_bp = norm_meta(parts[col_idx["bioproject"]])
            cand_bs = norm_meta(parts[col_idx["biosample"]])
            cand_paired = norm_meta(parts[col_idx["gbrs_paired_asm"]])
            cand_paired_base = base_prefix(cand_paired) if cand_paired else ""
            cand_base = base_prefix(acc)
            excl_refseq = norm_meta(parts[col_idx["excluded_from_refseq"]])
            excl_refseq_lc = excl_refseq.lower()

            try:
                contig_cnt = int(contig_raw)
            except ValueError:
                contig_cnt = -1

            try:
                ref_bp = int(genome_size_raw)
            except ValueError:
                ref_bp = -1

            for tb in sp_taxid_to_bases[sp_taxid]:
                t = targets_by_base[tb]
                c = counters[tb]
                c["total_same_species_records"] += 1

                if version_status != req_version_status:
                    c["excl_not_latest"] += 1
                    continue
                if asm_level not in good_levels:
                    c["excl_assembly_level"] += 1
                    continue
                if not (min_contigs <= contig_cnt <= max_contigs):
                    c["excl_contig_count"] += 1
                    continue

                c["hq_same_species_records"] += 1

                # Anti-leakage checks
                if cand_base == t["base_accession"]:
                    c["excl_self_prefix"] += 1
                    continue
                if cand_base in t["target_paired_bases"] or (
                    cand_paired_base and cand_paired_base in t["target_paired_bases"]
                ):
                    c["excl_paired_asm"] += 1
                    continue
                if cand_bp and cand_bp in t["target_bioprojects"]:
                    c["excl_bioproject_total"] += 1
                    if cand_bp == t["gt_bioproject"]:
                        c["excl_gt_bioproject"] += 1
                    else:
                        c["excl_draft_only_bioproject"] += 1
                    continue
                if cand_bs and cand_bs in t["target_biosamples"]:
                    c["excl_biosample_total"] += 1
                    if cand_bs == t["gt_biosample"]:
                        c["excl_gt_biosample"] += 1
                    else:
                        c["excl_draft_only_biosample"] += 1
                    continue

                # Gentle metadata QC
                if any(kw in excl_refseq_lc for kw in excl_keywords):
                    c["excl_metagenome_contaminated"] += 1
                    continue
                if ref_bp <= 0:
                    c["excl_length_ratio"] += 1
                    continue
                meta_len_ratio = ref_bp / t["gt_bp"]
                if not (ratio_min <= meta_len_ratio <= ratio_max):
                    c["excl_length_ratio"] += 1
                    continue

                c["clean_pool_size"] += 1
                clean_pools[tb].append({
                    "ref_accession": acc,
                    "ref_base_accession": cand_base,
                    "ref_paired_asm": cand_paired,
                    "ref_bioproject": cand_bp,
                    "ref_biosample": cand_bs,
                    "ref_taxid": parts[col_idx["taxid"]].strip(),
                    "ref_organism_name": parts[col_idx["organism_name"]].strip(),
                    "ref_infraspecific_name": norm_meta(parts[col_idx["infraspecific_name"]]),
                    "ref_isolate": norm_meta(parts[col_idx["isolate"]]),
                    "ref_assembly_level": asm_level,
                    "ref_scaffolds": scaff_raw,
                    "ref_contigs": contig_cnt,
                    "ref_bp": ref_bp,
                    "gt_bp": t["gt_bp"],
                    "meta_len_ratio": f"{meta_len_ratio:.6f}",
                    "seq_rel_date": norm_meta(parts[col_idx["seq_rel_date"]]),
                    "excluded_from_refseq": excl_refseq,
                })

    if len(gt_verified) != len(targets):
        missing_gt = set(targets_by_base) - gt_verified
        raise RuntimeError(f"GT accessions not found in assembly summary: {sorted(missing_gt)}")

    logger.info(f"Streamed {n_rows:,} assembly rows; cross-verified all {len(gt_verified)} GT target records.")

    queue_cols = [
        "queue_rank", "base_accession", "genus_name", "class_name", "species_name",
        "species_taxid", "target_seed", "ref_accession", "ref_base_accession",
        "ref_paired_asm", "ref_bioproject", "ref_biosample", "ref_taxid",
        "ref_organism_name", "ref_infraspecific_name", "ref_isolate",
        "ref_assembly_level", "ref_scaffolds", "ref_contigs", "ref_bp", "gt_bp",
        "meta_len_ratio", "seq_rel_date", "excluded_from_refseq",
    ]
    summary_cols = [
        "phylum", "class_name", "genus_name", "species_name", "species_taxid",
        "base_accession", "draft_accession", "gt_accession", "gt_bp",
        "draft_bioproject", "gt_bioproject", "draft_biosample", "gt_biosample",
        "gt_paired_asm", "total_same_species_records", "excl_not_latest",
        "excl_assembly_level", "excl_contig_count", "hq_same_species_records",
        "excl_self_prefix", "excl_paired_asm", "excl_gt_bioproject",
        "excl_draft_only_bioproject", "excl_bioproject_total",
        "excl_gt_biosample", "excl_draft_only_biosample", "excl_biosample_total",
        "excl_metagenome_contaminated", "excl_length_ratio", "clean_pool_size",
        "queued_candidates", "random_seed", "target_seed",
    ]

    summary_rows: list[dict[str, Any]] = []
    for t in targets:
        tb = t["base_accession"]
        pool = clean_pools[tb]
        c = counters[tb]

        # Deterministic base ordering before seeded shuffle (NO ANI sorting!)
        pool.sort(key=lambda r: r["ref_accession"])
        seen_bases: set[str] = set()
        for r in pool:
            rb = r["ref_base_accession"]
            if rb in seen_bases:
                raise RuntimeError(f"Duplicate base accession {rb} inside clean pool of {tb}")
            seen_bases.add(rb)

        if len(pool) < panel_size:
            raise RuntimeError(f"Target {tb} ({t['species_name']}) has only {len(pool)} clean refs (< {panel_size})")

        # Sanity partition assertion
        total_check = (
            c["excl_not_latest"]
            + c["excl_assembly_level"]
            + c["excl_contig_count"]
            + c["hq_same_species_records"]
        )
        assert total_check == c["total_same_species_records"], f"Partition mismatch for {tb}"
        hq_check = (
            c["excl_self_prefix"]
            + c["excl_paired_asm"]
            + c["excl_bioproject_total"]
            + c["excl_biosample_total"]
            + c["excl_metagenome_contaminated"]
            + c["excl_length_ratio"]
            + c["clean_pool_size"]
        )
        assert hq_check == c["hq_same_species_records"], f"HQ partition mismatch for {tb}"

        target_seed = random_seed + (zlib.crc32(tb.encode("utf-8")) & 0xFFFFFFFF)
        rng = random.Random(target_seed)
        rng.shuffle(pool)
        queued = pool[:queue_size]

        q_path = per_target_dir / f"{tb}_candidate_queue.tsv"
        with q_path.open("w", newline="") as fh:
            writer = csv.DictWriter(fh, fieldnames=queue_cols, delimiter="\t")
            writer.writeheader()
            for rank, item in enumerate(queued, start=1):
                out_row = {
                    "queue_rank": rank,
                    "base_accession": tb,
                    "genus_name": t["genus_name"],
                    "class_name": t["class_name"],
                    "species_name": t["species_name"],
                    "species_taxid": t["species_taxid"],
                    "target_seed": target_seed,
                    **item,
                }
                writer.writerow(out_row)

        summary_row = {
            "phylum": t["phylum"],
            "class_name": t["class_name"],
            "genus_name": t["genus_name"],
            "species_name": t["species_name"],
            "species_taxid": t["species_taxid"],
            "base_accession": tb,
            "draft_accession": t["draft_accession"],
            "gt_accession": t["gt_accession"],
            "gt_bp": t["gt_bp"],
            "draft_bioproject": t["draft_bioproject"],
            "gt_bioproject": t["gt_bioproject"],
            "draft_biosample": t["draft_biosample"],
            "gt_biosample": t["gt_biosample"],
            "gt_paired_asm": t["gt_paired_asm"],
            **c,
            "queued_candidates": len(queued),
            "random_seed": random_seed,
            "target_seed": target_seed,
        }
        summary_rows.append(summary_row)

        logger.info(
            f"{tb} | {t['class_name']:<21} | {t['species_name']:<25} | "
            f"HQ={c['hq_same_species_records']:4d} | self={c['excl_self_prefix']} "
            f"pair={c['excl_paired_asm']} bp={c['excl_bioproject_total']} "
            f"(draft_only={c['excl_draft_only_bioproject']}) bs={c['excl_biosample_total']} "
            f"mag={c['excl_metagenome_contaminated']} len={c['excl_length_ratio']} -> "
            f"clean={c['clean_pool_size']:4d} (queued={len(queued)})"
        )

    summary_out = results_dir / "metadata_screening_summary.tsv"
    with summary_out.open("w", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=summary_cols, delimiter="\t")
        writer.writeheader()
        writer.writerows(summary_rows)

    logger.info(f"Wrote metadata screening summary: {summary_out} ({len(summary_rows)} rows)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
