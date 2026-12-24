#!/usr/bin/env python3
"""Fetch first 20 metadata-clean same-species references, run post-hoc skani audit, and stage nested panels."""

from __future__ import annotations

import argparse
import csv
import datetime
import hashlib
import json
import logging
import random
import re
import shutil
import subprocess
import sys
import time
from pathlib import Path
from typing import Any

import numpy as np
import yaml

VALID_IUPAC = frozenset("ACGTRYKMSWBDHVN")
ACC_RE = re.compile(r"^(GC[AF]_\d+\.\d+)(?:\.fna|_)")
STAGED_RE = re.compile(r"^ref_\d+_(GC[AF]_\d+\.\d+)\.fna$")


def setup_logger(log_path: Path | None) -> logging.Logger:
    logger = logging.getLogger("fetch_and_audit_panels")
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


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


def file_meta(path: Path, rel_label: str) -> dict[str, Any]:
    st = path.stat()
    mtime_utc = datetime.datetime.fromtimestamp(st.st_mtime, tz=datetime.timezone.utc).isoformat()
    return {
        "path": rel_label,
        "bytes": st.st_size,
        "mtime_utc": mtime_utc,
        "sha256": sha256_file(path),
    }


def cmd_version(cmd: list[str]) -> str:
    res = subprocess.run(cmd, capture_output=True, text=True)
    out = (res.stdout or res.stderr or "").strip()
    return out.splitlines()[0] if out else "unknown"


def git_commit_hash() -> str:
    res = subprocess.run(["git", "rev-parse", "HEAD"], capture_output=True, text=True)
    return res.stdout.strip() if res.returncode == 0 else "unknown"


def inspect_fasta(path: Path) -> tuple[int, int, int, str]:
    """Return (num_seqs, total_bp, invalid_chars, sha256)."""
    seqs = 0
    total_bp = 0
    invalid_chars = 0
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for raw_line in fh:
            h.update(raw_line)
            line = raw_line.strip()
            if not line:
                continue
            if line.startswith(b">"):
                seqs += 1
            else:
                text = line.decode("ascii", errors="replace").upper()
                total_bp += len(text)
                if not set(text).issubset(VALID_IUPAC):
                    invalid_chars += sum(1 for ch in text if ch not in VALID_IUPAC)
    return seqs, total_bp, invalid_chars, h.hexdigest()


def build_cache_index(cache_dir: Path | None, logger: logging.Logger) -> dict[str, Path]:
    if cache_dir is None or not cache_dir.exists():
        logger.info("No local cache directory active; all candidates will be fetched via NCBI datasets.")
        return {}
    index: dict[str, Path] = {}
    for p in cache_dir.rglob("*.fna"):
        m = ACC_RE.match(p.name)
        if not m:
            continue
        acc = m.group(1)
        if acc not in index and p.stat().st_size > 0:
            index[acc] = p
    logger.info(f"Indexed {len(index):,} cached .fna assemblies (read-only cache).")
    return index


def harvest_previous_panels(panels_root: Path, temp_cache: Path, logger: logging.Logger) -> dict[str, Path]:
    """Copy already-staged panel FASTAs into a temporary reuse cache before restaging."""
    index: dict[str, Path] = {}
    if not panels_root.exists():
        return index
    shutil.rmtree(temp_cache, ignore_errors=True)
    temp_cache.mkdir(parents=True, exist_ok=True)
    for p in panels_root.rglob("*.fna"):
        m = STAGED_RE.match(p.name)
        if not m or p.stat().st_size <= 0:
            continue
        acc = m.group(1)
        if acc in index:
            continue
        dst = temp_cache / f"{acc}.fna"
        shutil.copy2(p, dst)
        index[acc] = dst
    logger.info(f"Harvested {len(index):,} previously staged FASTAs for download reuse.")
    return index


def run_with_retry(
    cmd: list[str],
    logger: logging.Logger,
    max_retries: int = 3,
    backoff_s: int = 8,
    timeout_s: int = 600,
) -> tuple[bool, str]:
    last_err = ""
    for attempt in range(1, max_retries + 1):
        try:
            res = subprocess.run(cmd, capture_output=True, text=True, timeout=timeout_s)
            if res.returncode == 0:
                return True, ""
            last_err = (res.stderr or res.stdout or "").strip()[:300]
        except subprocess.TimeoutExpired:
            last_err = f"timeout after {timeout_s}s"
        logger.warning(f"Attempt {attempt}/{max_retries} failed ({cmd[0]} {cmd[1]}): {last_err}")
        if attempt < max_retries:
            wait = backoff_s * (2 ** (attempt - 1)) + random.uniform(0.5, 2.5)
            time.sleep(wait)
    return False, last_err


def extract_fna_from_bag(bag_dir: Path, acc: str, dest: Path) -> bool:
    acc_dir = bag_dir / "ncbi_dataset" / "data" / acc
    if not acc_dir.exists():
        return False
    fnas = sorted(p for p in acc_dir.glob("*.fna") if p.stat().st_size > 0)
    if not fnas:
        return False
    chosen = next((p for p in fnas if "genomic" in p.name), fnas[0])
    dest.parent.mkdir(parents=True, exist_ok=True)
    shutil.copy2(chosen, dest)
    return dest.exists() and dest.stat().st_size > 0


def download_batch_dehydrated(
    accessions: list[str],
    out_dir: Path,
    work_dir: Path,
    logger: logging.Logger,
    max_retries: int,
    backoff_s: int,
    max_workers: int,
) -> tuple[dict[str, str], dict[str, str]]:
    """Return (fetched_paths_str, errors_by_acc). Uses dehydrated batch + per-accession fallback."""
    fetched: dict[str, str] = {}
    errors: dict[str, str] = {}
    if not accessions:
        return fetched, errors

    out_dir.mkdir(parents=True, exist_ok=True)
    work_dir.mkdir(parents=True, exist_ok=True)

    batch_list = work_dir / "batch_accessions.txt"
    batch_zip = work_dir / "batch_pkg.zip"
    batch_bag = work_dir / "batch_bag"
    batch_list.write_text("\n".join(accessions) + "\n")

    ok_dl, err_dl = run_with_retry(
        [
            "datasets", "download", "genome", "accession",
            "--inputfile", str(batch_list),
            "--include", "genome",
            "--dehydrated",
            "--no-progressbar",
            "--filename", str(batch_zip),
        ],
        logger, max_retries=max_retries, backoff_s=backoff_s,
    )
    if ok_dl and batch_zip.exists():
        shutil.rmtree(batch_bag, ignore_errors=True)
        batch_bag.mkdir(parents=True, exist_ok=True)
        uz = subprocess.run(["unzip", "-q", "-o", str(batch_zip), "-d", str(batch_bag)], capture_output=True, text=True)
        if uz.returncode == 0:
            ok_rh, err_rh = run_with_retry(
                [
                    "datasets", "rehydrate",
                    "--directory", str(batch_bag),
                    "--no-progressbar",
                    "--max-workers", str(max_workers),
                ],
                logger, max_retries=max_retries, backoff_s=backoff_s,
            )
            if not ok_rh:
                logger.warning(f"Batch rehydrate returned failure ({err_rh}); inspecting partial files.")
            for acc in accessions:
                dest = out_dir / f"{acc}.fna"
                if extract_fna_from_bag(batch_bag, acc, dest):
                    fetched[acc] = str(dest)
        else:
            logger.warning(f"Batch unzip failed: {(uz.stderr or uz.stdout).strip()[:200]}")
    else:
        logger.warning(f"Batch dehydrated download failed: {err_dl}")

    batch_zip.unlink(missing_ok=True)
    shutil.rmtree(batch_bag, ignore_errors=True)
    batch_list.unlink(missing_ok=True)

    missing = [acc for acc in accessions if acc not in fetched]
    if missing:
        logger.info(f"Running per-accession dehydrated fallback for {len(missing)} accession(s): {missing}")
    for acc in missing:
        s_zip = work_dir / f"{acc}.zip"
        s_bag = work_dir / f"{acc}_bag"
        dest = out_dir / f"{acc}.fna"
        try:
            ok_s, err_s = run_with_retry(
                [
                    "datasets", "download", "genome", "accession", acc,
                    "--include", "genome",
                    "--dehydrated",
                    "--no-progressbar",
                    "--filename", str(s_zip),
                ],
                logger, max_retries=max_retries, backoff_s=backoff_s,
            )
            if not ok_s or not s_zip.exists():
                errors[acc] = f"download failed: {err_s}"
                continue
            s_bag.mkdir(parents=True, exist_ok=True)
            uz = subprocess.run(["unzip", "-q", "-o", str(s_zip), "-d", str(s_bag)], capture_output=True, text=True)
            if uz.returncode != 0:
                errors[acc] = f"unzip failed: {(uz.stderr or uz.stdout).strip()[:200]}"
                continue
            ok_rh, err_rh = run_with_retry(
                [
                    "datasets", "rehydrate",
                    "--directory", str(s_bag),
                    "--no-progressbar",
                    "--max-workers", "4",
                ],
                logger, max_retries=max_retries, backoff_s=backoff_s,
            )
            if not extract_fna_from_bag(s_bag, acc, dest):
                errors[acc] = f"no .fna after rehydrate ({err_rh or 'empty package'})"
            else:
                fetched[acc] = str(dest)
        finally:
            s_zip.unlink(missing_ok=True)
            shutil.rmtree(s_bag, ignore_errors=True)

    return fetched, errors


def run_skani_batch(
    gt_fasta: Path,
    ref_paths: dict[str, Path],
    out_tsv: Path,
    threads: int,
    logger: logging.Logger,
) -> dict[str, tuple[float, float, float]]:
    """Run skani dist -q gt -r ref1 ref2 ... purely post-hoc and return {acc: (ani, af_ref, af_gt)}."""
    results: dict[str, tuple[float, float, float]] = {acc: (0.0, 0.0, 0.0) for acc in ref_paths}
    if not ref_paths:
        return results
    out_tsv.parent.mkdir(parents=True, exist_ok=True)
    path_to_acc = {str(p): acc for acc, p in ref_paths.items()}
    path_name_to_acc = {p.name: acc for acc, p in ref_paths.items()}
    cmd = [
        "skani", "dist",
        "-q", str(gt_fasta),
        "-r", *[str(p) for p in ref_paths.values()],
        "--min-af", "0",
        "-t", str(threads),
        "-o", str(out_tsv),
    ]
    res = subprocess.run(cmd, capture_output=True, text=True)
    if res.returncode != 0:
        raise RuntimeError(f"skani dist failed: {(res.stderr or res.stdout).strip()[:400]}")

    with out_tsv.open(newline="") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        for row in reader:
            ref_file = row.get("Ref_file", "").strip()
            acc = path_to_acc.get(ref_file) or path_name_to_acc.get(Path(ref_file).name)
            if not acc:
                continue
            ani = float(row["ANI"])
            af_ref = float(row["Align_fraction_ref"])
            af_gt = float(row["Align_fraction_query"])
            results[acc] = (ani, af_ref, af_gt)
    logger.debug(f"Post-hoc skani scored {len(ref_paths)} staged references -> {out_tsv.name}")
    return results


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--config", required=True, help="Path to config/02_refs.yaml")
    ap.add_argument("--cache-dir", default=None, help="Optional read-only local FASTA cache directory")
    ap.add_argument("--threads", type=int, default=None, help="Override skani threads")
    ap.add_argument("--log", default=None, help="Optional log file path")
    args = ap.parse_args()

    cfg = yaml.safe_load(Path(args.config).read_text())
    logger = setup_logger(Path(args.log) if args.log else None)

    results_dir = Path(cfg["outputs"]["results_dir"])
    per_target_dir = results_dir / "per_target"
    staging_root = Path(cfg["outputs"]["staging_dir"])
    panels_root = Path(cfg["outputs"]["panels_dir"])
    gt_dir = Path(cfg["inputs"]["gt_dir"])

    sampling_cfg = cfg["sampling"]
    selection_policy = str(sampling_cfg.get("selection_policy", "pure_metadata_random"))
    panel_size = int(sampling_cfg["panel_size"])
    nested_tiers = [int(x) for x in sampling_cfg["nested_tiers"]]
    random_seed = int(sampling_cfg["random_seed"])
    queue_size = int(sampling_cfg["queue_size"])
    report_ani_threshold = float(sampling_cfg["report_ani_threshold"])
    skani_mode = str(sampling_cfg.get("skani_mode", "post_hoc_report_only"))

    min_ref_contigs = int(cfg["filtering"]["min_ref_contigs"])
    max_ref_contigs = int(cfg["filtering"]["max_ref_contigs"])
    ratio_min = float(cfg["filtering"]["ref_len_ratio_min"])
    ratio_max = float(cfg["filtering"]["ref_len_ratio_max"])

    skani_threads = int(args.threads or cfg["runtime"]["skani_threads"])
    max_retries = int(cfg["runtime"]["datasets_max_retries"])
    backoff_s = int(cfg["runtime"]["datasets_retry_backoff_s"])
    max_workers = int(cfg["runtime"]["rehydrate_max_workers"])

    cache_cfg = args.cache_dir if args.cache_dir is not None else cfg["inputs"].get("local_fasta_cache", "")
    cache_path = Path(cache_cfg) if cache_cfg else None
    cache_index = build_cache_index(cache_path, logger)

    meta_summary_path = results_dir / "metadata_screening_summary.tsv"
    with meta_summary_path.open(newline="") as fh:
        meta_rows = list(csv.DictReader(fh, delimiter="\t"))
    meta_by_base = {r["base_accession"]: r for r in meta_rows}

    with Path(cfg["inputs"]["verified_targets"]).open(newline="") as fh:
        targets = list(csv.DictReader(fh, delimiter="\t"))
    active_bases = {t["base_accession"] for t in targets}

    # Remove stale per_target files from previous target sets (e.g. swapped Chlamydia accession)
    if per_target_dir.exists():
        for old_tsv in per_target_dir.glob("*_evaluated_candidates.tsv"):
            tb_old = old_tsv.name.replace("_evaluated_candidates.tsv", "")
            if tb_old not in active_bases:
                logger.info(f"Removing stale evaluated log: {old_tsv}")
                old_tsv.unlink()
        for old_q in per_target_dir.glob("*_candidate_queue.tsv"):
            tb_old = old_q.name.replace("_candidate_queue.tsv", "")
            if tb_old not in active_bases:
                logger.info(f"Removing stale candidate queue: {old_q}")
                old_q.unlink()

    eval_cols = [
        "queue_rank", "batch_num", "base_accession", "genus_name", "class_name",
        "ref_accession", "ref_base_accession", "ref_bioproject", "ref_biosample",
        "ref_assembly_level", "meta_contigs", "fasta_seqs", "meta_bp", "fasta_bp",
        "ref_len_ratio", "skani_ani", "skani_align_frac_ref", "skani_align_frac_gt",
        "source", "sha256", "qc_status", "final_selection_status",
        "panel_rank", "notes",
    ]
    manifest_cols = [
        "base_accession", "genus_name", "class_name", "panel_rank", "staged_filename",
        "ref_accession", "ref_bioproject", "ref_biosample", "ref_assembly_level",
        "ref_contigs", "ref_bp", "ref_len_ratio", "skani_ani", "skani_align_frac_ref",
        "selection_type", "sha256", "source",
    ]
    audit_cols = [
        "phylum", "class_name", "genus_name", "species_name", "species_taxid",
        "base_accession", "draft_accession", "gt_accession", "gt_bp",
        "clean_pool_size", "candidates_evaluated", "download_failures",
        "fasta_qc_failures", "n_gt_99_0", "n_ge_99_9",
        "panel_status", "ani_min", "ani_q25", "ani_median", "ani_q75", "ani_max",
        "nested_r05_med_ani", "nested_r10_med_ani", "nested_r15_med_ani",
        "nested_r20_med_ani",
    ]

    manifest_rows: list[dict[str, Any]] = []
    audit_rows: list[dict[str, Any]] = []
    total_cache_hits = 0
    total_reused = 0
    total_downloaded = 0

    prev_cache_dir = staging_root / "_prev_panels_cache"
    prev_cache_index: dict[str, Path] = {}

    try:
        prev_cache_index = harvest_previous_panels(panels_root, prev_cache_dir, logger)

        # Clean out stale target directories under panels_root
        if panels_root.exists():
            for child in list(panels_root.iterdir()):
                if child.is_dir() and child.name not in active_bases:
                    logger.info(f"Removing stale panel directory: {child}")
                    shutil.rmtree(child, ignore_errors=True)

        for t in targets:
            tb = t["base_accession"]
            m_row = meta_by_base[tb]
            gt_acc = t["gt_accession"]
            gt_fasta = gt_dir / f"{gt_acc}.fna"
            if not gt_fasta.exists():
                raise FileNotFoundError(f"Missing target GT FASTA: {gt_fasta}")
            _, gt_fasta_bp, gt_invalid, gt_sha = inspect_fasta(gt_fasta)
            if gt_fasta_bp <= 0 or gt_invalid > 0:
                raise ValueError(f"Invalid GT FASTA for {tb}: bp={gt_fasta_bp}, invalid={gt_invalid}")
            if gt_sha != t["gt_sha256"]:
                raise ValueError(f"GT SHA-256 mismatch for {tb}: {gt_sha} != {t['gt_sha256']}")

            queue_path = per_target_dir / f"{tb}_candidate_queue.tsv"
            with queue_path.open(newline="") as fh:
                queue = list(csv.DictReader(fh, delimiter="\t"))

            t_stage = staging_root / tb
            t_fastas = t_stage / "fastas"
            t_work = t_stage / "tmp_work"
            t_panel = panels_root / tb
            shutil.rmtree(t_stage, ignore_errors=True)
            t_fastas.mkdir(parents=True, exist_ok=True)
            t_work.mkdir(parents=True, exist_ok=True)

            selected: list[dict[str, Any]] = []
            evaluated: list[dict[str, Any]] = []
            eval_by_acc: dict[str, dict[str, Any]] = {}
            download_failures = 0
            fasta_qc_failures = 0
            cursor = 0
            batch_num = 0

            logger.info(
                f"=== Target {tb} ({t['class_name']} | {t['species_name']}) | "
                f"queue={len(queue)} | policy={selection_policy} ==="
            )

            try:
                while len(selected) < panel_size and cursor < len(queue):
                    needed = panel_size - len(selected)
                    batch = queue[cursor : min(cursor + needed, len(queue))]
                    cursor += len(batch)
                    batch_num += 1

                    local_paths: dict[str, Path] = {}
                    sources: dict[str, str] = {}
                    to_download: list[str] = []
                    b_cache = 0
                    b_reuse = 0
                    b_dl = 0

                    for cand in batch:
                        acc = cand["ref_accession"]
                        dest = t_fastas / f"{acc}.fna"
                        if acc in cache_index:
                            shutil.copy2(cache_index[acc], dest)
                            local_paths[acc] = dest
                            sources[acc] = "Cache"
                            total_cache_hits += 1
                            b_cache += 1
                        elif acc in prev_cache_index:
                            shutil.copy2(prev_cache_index[acc], dest)
                            local_paths[acc] = dest
                            sources[acc] = "Downloaded"
                            total_reused += 1
                            b_reuse += 1
                        else:
                            to_download.append(acc)

                    dl_errors: dict[str, str] = {}
                    if to_download:
                        fetched_map, dl_errors = download_batch_dehydrated(
                            to_download, t_fastas, t_work, logger,
                            max_retries=max_retries, backoff_s=backoff_s, max_workers=max_workers,
                        )
                        for acc, p_str in fetched_map.items():
                            local_paths[acc] = Path(p_str)
                            sources[acc] = "Downloaded"
                            total_downloaded += 1
                            b_dl += 1

                    # FASTA QC validation in queue_rank order (NO ANI filtering!)
                    n_sel_b = 0
                    for cand in batch:
                        acc = cand["ref_accession"]
                        base_rec: dict[str, Any] = {
                            "queue_rank": int(cand["queue_rank"]),
                            "batch_num": batch_num,
                            "base_accession": tb,
                            "genus_name": cand["genus_name"],
                            "class_name": cand["class_name"],
                            "ref_accession": acc,
                            "ref_base_accession": cand["ref_base_accession"],
                            "ref_bioproject": cand["ref_bioproject"],
                            "ref_biosample": cand["ref_biosample"],
                            "ref_assembly_level": cand["ref_assembly_level"],
                            "meta_contigs": int(cand["ref_contigs"]),
                            "fasta_seqs": "",
                            "meta_bp": int(cand["ref_bp"]),
                            "fasta_bp": "",
                            "ref_len_ratio": "",
                            "skani_ani": "",
                            "skani_align_frac_ref": "",
                            "skani_align_frac_gt": "",
                            "source": sources.get(acc, "Failed"),
                            "sha256": "",
                            "qc_status": "",
                            "final_selection_status": "EXCLUDED",
                            "panel_rank": "",
                            "notes": "",
                        }
                        if acc not in local_paths:
                            download_failures += 1
                            base_rec["qc_status"] = "DOWNLOAD_FAIL"
                            base_rec["notes"] = dl_errors.get(acc, "unavailable")
                        else:
                            fp = local_paths[acc]
                            seqs, fbp, bad_chars, fsha = inspect_fasta(fp)
                            meta_ctg = int(cand["ref_contigs"])
                            ratio = fbp / gt_fasta_bp if gt_fasta_bp > 0 else 0.0
                            errs = []
                            if fbp <= 0:
                                errs.append("empty")
                            if bad_chars > 0:
                                errs.append(f"invalid_chars={bad_chars}")
                            if not (min_ref_contigs <= seqs <= max_ref_contigs):
                                errs.append(f"fasta_seqs={seqs}")
                            if seqs > meta_ctg:
                                errs.append(f"seqs({seqs})>meta_contigs({meta_ctg})")
                            if not (ratio_min <= ratio <= ratio_max):
                                errs.append(f"len_ratio={ratio:.4f}")
                            if errs:
                                fasta_qc_failures += 1
                                base_rec["qc_status"] = "FASTA_QC_FAIL"
                                base_rec["notes"] = ";".join(errs)
                                base_rec["fasta_seqs"] = seqs
                                base_rec["fasta_bp"] = fbp
                                base_rec["ref_len_ratio"] = ratio
                            else:
                                base_rec.update({
                                    "fasta_seqs": seqs,
                                    "fasta_bp": fbp,
                                    "ref_len_ratio": ratio,
                                    "sha256": fsha,
                                    "qc_status": "PASS",
                                    "final_selection_status": "RANDOM_METADATA_CLEAN",
                                    "_staged_src": str(fp),
                                })
                                selected.append(base_rec)
                                n_sel_b += 1

                        evaluated.append(base_rec)
                        eval_by_acc[acc] = base_rec

                    logger.info(
                        f"  batch {batch_num}: drew={len(batch)} (cache={b_cache}, reused={b_reuse}, dl={b_dl}) | "
                        f"selected+={n_sel_b} ({len(selected)}/{panel_size})"
                    )

                if len(selected) < panel_size:
                    raise RuntimeError(
                        f"Target {tb} ({t['species_name']}) exhausted queue with only "
                        f"{len(selected)} valid FASTAs (< {panel_size})."
                    )

                selected = sorted(selected[:panel_size], key=lambda r: r["queue_rank"])

                # Stage ref_01..ref_20_<acc>.fna cleanly in exact deterministic random order
                if t_panel.exists():
                    for old_fna in t_panel.glob("*.fna"):
                        old_fna.unlink()
                t_panel.mkdir(parents=True, exist_ok=True)

                staged_map: dict[str, Path] = {}
                for rank, rec in enumerate(selected, start=1):
                    acc = rec["ref_accession"]
                    staged_name = f"ref_{rank:02d}_{acc}.fna"
                    dst = t_panel / staged_name
                    shutil.copy2(Path(rec["_staged_src"]), dst)
                    chk_sha = sha256_file(dst)
                    if chk_sha != rec["sha256"]:
                        raise RuntimeError(f"Checksum mismatch after staging {dst}")
                    rec["panel_rank"] = rank
                    rec["staged_filename"] = staged_name
                    eval_by_acc[acc]["panel_rank"] = rank
                    staged_map[acc] = dst

                # Run skani dist PURELY POST-HOC on the 20 staged guides vs GT
                skani_out = t_work / "skani_posthoc.tsv"
                skani_scores = run_skani_batch(gt_fasta, staged_map, skani_out, skani_threads, logger)

                selected_anis: list[float] = []
                for rec in selected:
                    acc = rec["ref_accession"]
                    ani, af_ref, af_gt = skani_scores[acc]
                    rec["skani_ani"] = ani
                    rec["skani_align_frac_ref"] = af_ref
                    rec["skani_align_frac_gt"] = af_gt
                    eval_by_acc[acc]["skani_ani"] = ani
                    eval_by_acc[acc]["skani_align_frac_ref"] = af_ref
                    eval_by_acc[acc]["skani_align_frac_gt"] = af_gt
                    selected_anis.append(float(ani))

                    manifest_rows.append({
                        "base_accession": tb,
                        "genus_name": rec["genus_name"],
                        "class_name": rec["class_name"],
                        "panel_rank": rec["panel_rank"],
                        "staged_filename": rec["staged_filename"],
                        "ref_accession": acc,
                        "ref_bioproject": rec["ref_bioproject"],
                        "ref_biosample": rec["ref_biosample"],
                        "ref_assembly_level": rec["ref_assembly_level"],
                        "ref_contigs": rec["meta_contigs"],
                        "ref_bp": rec["fasta_bp"],
                        "ref_len_ratio": f"{rec['ref_len_ratio']:.6f}",
                        "skani_ani": f"{ani:.4f}",
                        "skani_align_frac_ref": f"{af_ref:.4f}",
                        "selection_type": "RANDOM_METADATA_CLEAN",
                        "sha256": rec["sha256"],
                        "source": rec["source"],
                    })

                eval_out = per_target_dir / f"{tb}_evaluated_candidates.tsv"
                with eval_out.open("w", newline="") as fh:
                    writer = csv.DictWriter(fh, fieldnames=eval_cols, delimiter="\t")
                    writer.writeheader()
                    for rec in evaluated:
                        clean_rec = {k: rec.get(k, "") for k in eval_cols}
                        if isinstance(clean_rec["ref_len_ratio"], float):
                            clean_rec["ref_len_ratio"] = f"{clean_rec['ref_len_ratio']:.6f}"
                        for k in ("skani_ani", "skani_align_frac_ref", "skani_align_frac_gt"):
                            if isinstance(clean_rec[k], float):
                                clean_rec[k] = f"{clean_rec[k]:.4f}"
                        writer.writerow(clean_rec)

                arr = np.array(selected_anis, dtype=float)
                n_gt_99_0 = sum(1 for a in selected_anis if a > report_ani_threshold)
                n_ge_99_9 = sum(1 for a in selected_anis if a >= 99.9)
                nested_med = {tier: float(np.median(arr[:tier])) for tier in nested_tiers}

                audit_rows.append({
                    "phylum": t["phylum"],
                    "class_name": t["class_name"],
                    "genus_name": t["genus"],
                    "species_name": t["species_name"],
                    "species_taxid": m_row["species_taxid"],
                    "base_accession": tb,
                    "draft_accession": t["draft_accession"],
                    "gt_accession": gt_acc,
                    "gt_bp": gt_fasta_bp,
                    "clean_pool_size": int(m_row["clean_pool_size"]),
                    "candidates_evaluated": len(evaluated),
                    "download_failures": download_failures,
                    "fasta_qc_failures": fasta_qc_failures,
                    "n_gt_99_0": n_gt_99_0,
                    "n_ge_99_9": n_ge_99_9,
                    "panel_status": "METADATA_CLEAN_20",
                    "ani_min": f"{float(np.min(arr)):.4f}",
                    "ani_q25": f"{float(np.percentile(arr, 25)):.4f}",
                    "ani_median": f"{float(np.median(arr)):.4f}",
                    "ani_q75": f"{float(np.percentile(arr, 75)):.4f}",
                    "ani_max": f"{float(np.max(arr)):.4f}",
                    "nested_r05_med_ani": f"{nested_med[5]:.4f}",
                    "nested_r10_med_ani": f"{nested_med[10]:.4f}",
                    "nested_r15_med_ani": f"{nested_med[15]:.4f}",
                    "nested_r20_med_ani": f"{nested_med[20]:.4f}",
                })
                logger.info(
                    f"  DONE {tb}: status=METADATA_CLEAN_20 | eval={len(evaluated)} dl_fail={download_failures} "
                    f"qc_fail={fasta_qc_failures} >99.0={n_gt_99_0} >=99.9={n_ge_99_9} | "
                    f"ANI med={np.median(arr):.2f}% [{np.min(arr):.2f}-{np.max(arr):.2f}]"
                )
            finally:
                shutil.rmtree(t_stage, ignore_errors=True)
    finally:
        shutil.rmtree(prev_cache_dir, ignore_errors=True)
        if staging_root.exists() and not any(staging_root.iterdir()):
            staging_root.rmdir()

    manifest_out = results_dir / "reference_panel_manifest.tsv"
    with manifest_out.open("w", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=manifest_cols, delimiter="\t")
        writer.writeheader()
        writer.writerows(manifest_rows)

    audit_out = results_dir / "panel_audit_summary.tsv"
    with audit_out.open("w", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=audit_cols, delimiter="\t")
        writer.writeheader()
        writer.writerows(audit_rows)

    prov_path = results_dir / "provenance.json"
    workflow_file = Path("workflow/02_download_refs.smk")
    prov: dict[str, Any] = {
        "generated_utc": datetime.datetime.now(datetime.timezone.utc).isoformat(),
        "git_commit": git_commit_hash(),
        "python_version": sys.version.split()[0],
        "skani_version": cmd_version(["skani", "--version"]),
        "datasets_version": cmd_version(["datasets", "--version"]),
        "policy": {
            "selection_policy": selection_policy,
            "skani_mode": skani_mode,
            "panel_size": panel_size,
            "nested_tiers": nested_tiers,
            "random_seed": random_seed,
            "queue_size": queue_size,
            "report_ani_threshold": report_ani_threshold,
            "ref_len_ratio_bounds": [ratio_min, ratio_max],
            "ref_contig_bounds": [min_ref_contigs, max_ref_contigs],
            "cache_used": bool(cache_index),
            "cache_hits": total_cache_hits,
            "reused_previous_staged": total_reused,
            "downloaded_count": total_downloaded,
        },
        "config": file_meta(Path(args.config), str(args.config)),
        "scripts": {
            "sample_same_species_pools.py": file_meta(
                Path("scripts/02_reference_selection/sample_same_species_pools.py"),
                "scripts/02_reference_selection/sample_same_species_pools.py",
            ),
            "fetch_and_audit_panels.py": file_meta(
                Path("scripts/02_reference_selection/fetch_and_audit_panels.py"),
                "scripts/02_reference_selection/fetch_and_audit_panels.py",
            ),
        },
        "inputs": {
            "verified_13_targets": file_meta(
                Path(cfg["inputs"]["verified_targets"]),
                str(cfg["inputs"]["verified_targets"]),
            ),
            "assembly_summary": {
                "path": str(cfg["inputs"]["assembly_summary"]),
                "bytes": Path(cfg["inputs"]["assembly_summary"]).stat().st_size,
                "mtime_utc": datetime.datetime.fromtimestamp(
                    Path(cfg["inputs"]["assembly_summary"]).stat().st_mtime,
                    tz=datetime.timezone.utc,
                ).isoformat(),
            },
        },
        "outputs": {
            "metadata_screening_summary": file_meta(meta_summary_path, str(meta_summary_path)),
            "reference_panel_manifest": file_meta(manifest_out, str(manifest_out)),
            "panel_audit_summary": file_meta(audit_out, str(audit_out)),
        },
        "staged_panels_summary": {
            "num_targets": len(audit_rows),
            "total_staged_fastas": len(manifest_rows),
            "metadata_clean_20_targets": sum(1 for r in audit_rows if r["panel_status"] == "METADATA_CLEAN_20"),
            "manifest_sha256": sha256_file(manifest_out),
            "panels_dir": str(panels_root),
        },
    }
    if workflow_file.exists():
        prov["workflow"] = file_meta(workflow_file, str(workflow_file))

    def _has_absolute_host_path(obj: Any) -> bool:
        if isinstance(obj, dict):
            return any(
                (k in ("path", "panels_dir") and isinstance(v, str) and Path(v).is_absolute())
                or _has_absolute_host_path(v)
                for k, v in obj.items()
            )
        if isinstance(obj, list):
            return any(_has_absolute_host_path(x) for x in obj)
        return False

    prov_text = json.dumps(prov, indent=2) + "\n"
    if _has_absolute_host_path(prov):
        raise RuntimeError("Refusing to write provenance.json containing an absolute host path!")
    prov_path.write_text(prov_text)

    logger.info(
        f"Completed Chapter 2 pure-metadata random staging: {len(manifest_rows)} FASTAs across {len(audit_rows)} targets "
        f"(cache={total_cache_hits}, reused={total_reused}, downloaded={total_downloaded})."
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
