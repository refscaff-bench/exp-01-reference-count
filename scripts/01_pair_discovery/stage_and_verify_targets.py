#!/usr/bin/env python3
"""Stage and verify the 13-Class Draft+GT target FASTAs with fallback queue and skani ANI."""

from __future__ import annotations

import argparse
import csv
import datetime as dt
import hashlib
import json
import logging
import os
import shutil
import subprocess
import sys
import tempfile
import time
import zipfile
from collections import defaultdict
from pathlib import Path
from typing import Any

import yaml


def setup_logger(log_path: Path) -> logging.Logger:
    log_path.parent.mkdir(parents=True, exist_ok=True)
    logger = logging.getLogger("stage_and_verify_targets")
    logger.setLevel(logging.DEBUG)
    logger.handlers.clear()

    fh = logging.FileHandler(log_path, mode="w")
    fh.setLevel(logging.DEBUG)
    fh.setFormatter(logging.Formatter("%(asctime)s [%(levelname)-7s] %(message)s", "%Y-%m-%d %H:%M:%S"))
    logger.addHandler(fh)

    ch = logging.StreamHandler()
    ch.setLevel(logging.INFO)
    ch.setFormatter(logging.Formatter("[%(levelname)s] %(message)s"))
    logger.addHandler(ch)
    return logger


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def file_stat_info(path: Path) -> dict[str, Any]:
    st = path.stat()
    mtime = dt.datetime.fromtimestamp(st.st_mtime, tz=dt.timezone.utc).isoformat()
    return {"bytes": st.st_size, "mtime_utc": mtime}


def fasta_stats(path: Path) -> tuple[int, int]:
    contigs = 0
    total_bp = 0
    with path.open("r", encoding="utf-8") as fh:
        for line in fh:
            if line.startswith(">"):
                contigs += 1
            else:
                total_bp += len(line.strip())
    return contigs, total_bp


def find_exe(name: str) -> str:
    cand = Path(sys.executable).resolve().parent / name
    if cand.is_file() and os.access(cand, os.X_OK):
        return str(cand)
    found = shutil.which(name)
    if found:
        return found
    raise FileNotFoundError(f"Could not locate '{name}' executable")


def run_skani_pair(skani_bin: str, draft_fa: Path, gt_fa: Path, threads: int = 4) -> tuple[float, float, float]:
    res = subprocess.run(
        [skani_bin, "dist", "-q", str(draft_fa), "-r", str(gt_fa), "-t", str(threads)],
        capture_output=True,
        text=True,
        check=True,
    )
    lines = [ln for ln in res.stdout.splitlines() if ln.strip()]
    if len(lines) < 2:
        raise RuntimeError(f"skani returned no alignment row for {draft_fa.name} vs {gt_fa.name}: {res.stdout!r}")
    hdr = lines[0].split("\t")
    vals = lines[1].split("\t")
    row = dict(zip(hdr, vals))
    return float(row["ANI"]), float(row["Align_fraction_query"]), float(row["Align_fraction_ref"])


def extract_fna_from_zip(zip_path: Path, acc: str, dest_fna: Path) -> bool:
    try:
        with zipfile.ZipFile(zip_path, "r") as zf:
            members = [
                n for n in zf.namelist()
                if n.startswith(f"ncbi_dataset/data/{acc}/") and n.endswith(".fna")
            ]
            if not members:
                members = [n for n in zf.namelist() if n.endswith(".fna")]
            if not members:
                return False
            members.sort()
            if len(members) == 1:
                with zf.open(members[0], "r") as src, dest_fna.open("wb") as dst:
                    shutil.copyfileobj(src, dst)
            else:
                with dest_fna.open("wb") as dst:
                    for m in members:
                        with zf.open(m, "r") as src:
                            shutil.copyfileobj(src, dst)
            return dest_fna.stat().st_size > 0
    except zipfile.BadZipFile:
        return False


def download_paired_gcf(
    datasets_bin: str,
    gca_acc: str,
    paired_gcf: str,
    dest_fna: Path,
    work_root: Path,
    max_retries: int,
    backoff_s: int,
    timeout_s: int,
    use_dehydrated: bool,
    logger: logging.Logger,
) -> tuple[bool, str, int, str]:
    """Fallback strictly to paired GCF (RefSeq mirror of the identical GCA assembly)."""
    if not paired_gcf or not paired_gcf.startswith("GCF_"):
        return False, "paired_gcf", 0, "no paired GCF accession"
    ok, _method, att, msg = download_accession(
        datasets_bin, paired_gcf, dest_fna, work_root,
        max_retries=max_retries, backoff_s=backoff_s,
        timeout_s=timeout_s, use_dehydrated=False, logger=logger,
    )
    if ok:
        return True, "paired_gcf", att, f"identical paired RefSeq mirror {paired_gcf} for {gca_acc}"
    return False, "paired_gcf", att, f"paired GCF {paired_gcf} failed: {msg}"


def download_accession(
    datasets_bin: str,
    acc: str,
    dest_fna: Path,
    work_root: Path,
    max_retries: int,
    backoff_s: int,
    timeout_s: int,
    use_dehydrated: bool,
    logger: logging.Logger,
) -> tuple[bool, str, int, str]:
    """Return (ok, method, attempt, message)."""
    last_msg = ""
    work_root.mkdir(parents=True, exist_ok=True)
    for attempt in range(1, max_retries + 1):
        tmp_dir = Path(tempfile.mkdtemp(prefix=f"{acc}_a{attempt}_", dir=str(work_root)))
        zip_path = tmp_dir / f"{acc}.zip"
        try:
            cmd = [
                datasets_bin, "download", "genome", "accession", acc,
                "--include", "genome", "--no-progressbar", "--filename", str(zip_path),
            ]
            res = subprocess.run(cmd, capture_output=True, text=True, timeout=timeout_s)
            if res.returncode == 0 and zip_path.is_file():
                if extract_fna_from_zip(zip_path, acc, dest_fna):
                    os.chmod(dest_fna, 0o644)
                    return True, "datasets", attempt, "ok"
                last_msg = "zip returned rc=0 but contained no .fna (likely suppressed/unavailable)"
                logger.warning("Download %s attempt %d: %s", acc, attempt, last_msg)
                break  # Missing FASTA in valid zip won't change on plain retry; try dehydrated next
            else:
                err_tail = (res.stderr or res.stdout or "").strip().splitlines()
                err_msg = err_tail[-1] if err_tail else f"rc={res.returncode}"
                last_msg = f"datasets rc={res.returncode}: {err_msg}"
                logger.warning("Download %s attempt %d failed: %s", acc, attempt, last_msg)
        except subprocess.TimeoutExpired:
            last_msg = f"timeout after {timeout_s}s"
            logger.warning("Download %s attempt %d timed out", acc, attempt)
        finally:
            shutil.rmtree(tmp_dir, ignore_errors=True)
        if attempt < max_retries:
            time.sleep(backoff_s * attempt)

    if use_dehydrated:
        tmp_dir = Path(tempfile.mkdtemp(prefix=f"{acc}_dehyd_", dir=str(work_root)))
        zip_path = tmp_dir / f"{acc}.zip"
        extract_dir = tmp_dir / "pkg"
        try:
            cmd_d = [
                datasets_bin, "download", "genome", "accession", acc,
                "--include", "genome", "--dehydrated", "--no-progressbar", "--filename", str(zip_path),
            ]
            res_d = subprocess.run(cmd_d, capture_output=True, text=True, timeout=timeout_s)
            if res_d.returncode == 0 and zip_path.is_file():
                extract_dir.mkdir(parents=True, exist_ok=True)
                with zipfile.ZipFile(zip_path, "r") as zf:
                    zf.extractall(extract_dir)
                cmd_r = [datasets_bin, "rehydrate", "--directory", str(extract_dir), "--no-progressbar"]
                res_r = subprocess.run(cmd_r, capture_output=True, text=True, timeout=timeout_s)
                if res_r.returncode == 0:
                    fnas = sorted(extract_dir.rglob("*.fna"))
                    if fnas:
                        with dest_fna.open("wb") as dst:
                            for f in fnas:
                                with f.open("rb") as src:
                                    shutil.copyfileobj(src, dst)
                        if dest_fna.stat().st_size > 0:
                            os.chmod(dest_fna, 0o644)
                            return True, "dehydrated", 1, "ok"
                last_msg = "dehydrated rehydrate produced no .fna"
            else:
                last_msg = f"dehydrated download failed (rc={res_d.returncode})"
        except Exception as exc:  # noqa: BLE001
            last_msg = f"dehydrated error: {exc}"
        finally:
            shutil.rmtree(tmp_dir, ignore_errors=True)

    return False, "datasets", max_retries, last_msg


def verify_fasta_against_meta(
    fa_seqs: int,
    fa_bp: int,
    level: str,
    meta_contigs: int,
    meta_scaffolds: int | None,
    meta_bp: int,
) -> tuple[bool, bool, str, int]:
    """Return (ok, is_warn, message, expected_seqs)."""
    if fa_seqs < 1 or fa_bp < 1:
        return False, False, "empty FASTA", 0
    if fa_bp != meta_bp:
        return False, False, f"bp mismatch: FASTA={fa_bp} vs meta={meta_bp} ({fa_bp - meta_bp:+d})", meta_contigs

    is_scaffold_lvl = (level == "Scaffold")
    if is_scaffold_lvl and meta_scaffolds is not None and meta_scaffolds >= 1:
        expected = meta_scaffolds
        other = meta_contigs
    else:
        expected = meta_contigs
        other = meta_scaffolds if (meta_scaffolds is not None and meta_scaffolds >= 1) else meta_contigs

    if fa_seqs == expected:
        if is_scaffold_lvl and meta_scaffolds is not None and meta_scaffolds != meta_contigs:
            return (
                True,
                True,
                f"Scaffold-level: FASTA={fa_seqs} matches number_of_scaffolds={meta_scaffolds} "
                f"(number_of_contigs={meta_contigs}; {meta_contigs - meta_scaffolds:+d} gap-joined)",
                expected,
            )
        return True, False, "ok", expected
    if fa_seqs == other and other >= 1:
        return (
            True,
            True,
            f"{level}-level: FASTA={fa_seqs} matches alternate count={other} (expected={expected}; "
            f"delta={other - expected:+d})",
            expected,
        )
    return (
        False,
        False,
        f"seq count mismatch: FASTA={fa_seqs} vs expected={expected} (contigs={meta_contigs}, scaffolds={meta_scaffolds})",
        expected,
    )


def update_csv_field_rows(path: Path, key_col: str, update_fn) -> None:
    if not path.is_file():
        return
    with path.open("r", newline="") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        fields = list(reader.fieldnames or [])
        rows = list(reader)
    for r in rows:
        update_fn(r)
    with path.open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=fields, delimiter="\t")
        w.writeheader()
        w.writerows(rows)


def main() -> None:
    parser = argparse.ArgumentParser(description="Stage and verify the 13-Class target Draft+GT FASTAs")
    parser.add_argument("--config", default="config/01_pairs.yaml")
    args = parser.parse_args()

    cfg = yaml.safe_load(Path(args.config).read_text())
    cache_cfg = (cfg["inputs"].get("local_fasta_cache") or "").strip()
    cache_dir = Path(cache_cfg) if cache_cfg else None
    jsonl_path = Path(cfg["inputs"]["version_history_jsonl"])
    out_dir = Path(cfg["outputs"]["results_dir"])
    targets_dir = Path(cfg["outputs"]["targets_dir"])
    log_dir = Path(cfg["outputs"]["logs_dir"])

    ratio_min = float(cfg["filtering"]["length_ratio_min"])
    ratio_max = float(cfg["filtering"]["length_ratio_max"])
    min_ani = float(cfg["filtering"]["min_draft_gt_ani"])
    min_bad_scaffolds = int(cfg["filtering"].get("min_bad_scaffolds", 11))

    ds_cfg = cfg.get("datasets") or {}
    max_retries = int(ds_cfg.get("max_retries", 3))
    backoff_s = int(ds_cfg.get("retry_backoff_s", 10))
    timeout_s = int(ds_cfg.get("timeout_s", 600))
    use_dehydrated = bool(ds_cfg.get("use_dehydrated_fallback", True))

    draft_dir = targets_dir / "draft"
    gt_dir = targets_dir / "ground_truth"
    draft_dir.mkdir(parents=True, exist_ok=True)
    gt_dir.mkdir(parents=True, exist_ok=True)

    logger = setup_logger(log_dir / "stage_and_verify_targets.log")
    skani_bin = find_exe("skani")
    skani_ver = subprocess.run([skani_bin, "--version"], capture_output=True, text=True, check=True).stdout.strip()
    datasets_bin = find_exe("datasets")
    ds_ver = subprocess.run([datasets_bin, "--version"], capture_output=True, text=True, check=True).stdout.strip()
    logger.info("Using %s (%s) and %s (%s)", skani_bin, skani_ver, datasets_bin, ds_ver)

    fb_path = out_dir / "class_fallback_candidates.tsv"
    with fb_path.open("r", newline="") as fh:
        all_candidates = list(csv.DictReader(fh, delimiter="\t"))

    cands_by_class: dict[str, list[dict[str, str]]] = defaultdict(list)
    all_accs: set[str] = set()
    for c in all_candidates:
        cands_by_class[c["class_name"]].append(c)
        all_accs.add(c["draft_accession"])
        all_accs.add(c["gt_accession"])
    for cls in cands_by_class:
        cands_by_class[cls].sort(key=lambda r: int(r["fallback_rank"]))

    # Load JSONL metadata for all candidate draft & GT accessions once
    jsonl_meta: dict[str, dict[str, Any]] = {}
    if jsonl_path.is_file():
        with jsonl_path.open("r", encoding="utf-8") as fh:
            for line in fh:
                rec_j = json.loads(line)
                acc_j = rec_j.get("accession")
                if acc_j in all_accs:
                    ai = rec_j.get("assembly_info") or {}
                    ast = rec_j.get("assembly_stats") or {}
                    paired_obj = ai.get("paired_assembly") or {}
                    paired_acc = str(rec_j.get("paired_accession") or paired_obj.get("accession") or "")
                    jsonl_meta[acc_j] = {
                        "status": str(ai.get("assembly_status") or ""),
                        "level": str(ai.get("assembly_level") or ""),
                        "contigs": int(ast["number_of_contigs"]) if ast.get("number_of_contigs") is not None else None,
                        "scaffolds": int(ast["number_of_scaffolds"]) if ast.get("number_of_scaffolds") is not None else None,
                        "bp": int(ast["total_sequence_length"]) if ast.get("total_sequence_length") is not None else None,
                        "paired_accession": paired_acc,
                    }
    logger.info("Loaded JSONL metadata for %d/%d candidate accessions", len(jsonl_meta), len(all_accs))

    tmp_work_root = Path(os.environ.get("TMPDIR", tempfile.gettempdir())) / "ch1_dl"
    audit_rows: list[dict[str, Any]] = []
    verified_rows: list[dict[str, Any]] = []
    staged_prov: dict[str, Any] = {}
    selected_overrides: dict[str, dict[str, Any]] = {}
    final_draft_names: set[str] = set()
    final_gt_names: set[str] = set()

    for cls_name in sorted(cands_by_class):
        queue = cands_by_class[cls_name]
        primary = queue[0]
        primary_base = primary["base_accession"]
        cls_ok = False
        last_fail_reason = ""

        for cand in queue:
            fb_rank = int(cand["fallback_rank"])
            genus = cand["genus"]
            draft_acc = cand["draft_accession"]
            gt_acc = cand["gt_accession"]
            dst_draft = draft_dir / f"{draft_acc}.fna"
            dst_gt = gt_dir / f"{gt_acc}.fna"

            logger.info("Class %-20s [rank %d]: trying %s (%s -> %s)", cls_name, fb_rank, genus, draft_acc, gt_acc)

            # Acquire draft & GT
            sources: dict[str, str] = {}
            acquire_ok = True
            for role, acc, dst in (("draft", draft_acc, dst_draft), ("gt", gt_acc, dst_gt)):
                cache_src = (cache_dir / genus / f"{acc}.fna") if cache_dir is not None else None
                if cache_src is not None and cache_src.is_file() and cache_src.stat().st_size > 0:
                    shutil.copyfile(cache_src, dst)
                    os.chmod(dst, 0o644)
                    sources[role] = "Cache"
                    audit_rows.append(
                        {
                            "class_name": cls_name, "fallback_rank": fb_rank, "role": role,
                            "accession": acc, "method": "cache", "attempt": 1, "status": "OK",
                            "message": "copied from local cache",
                            "fasta_seqs": "", "fasta_bp": "", "meta_seqs": "", "meta_bp": "", "ani": "",
                        }
                    )
                elif dst.is_file() and dst.stat().st_size > 0:
                    os.chmod(dst, 0o644)
                    sources[role] = "Downloaded"
                    audit_rows.append(
                        {
                            "class_name": cls_name, "fallback_rank": fb_rank, "role": role,
                            "accession": acc, "method": "reused_staged", "attempt": 1, "status": "OK",
                            "message": "reused already-staged FASTA",
                            "fasta_seqs": "", "fasta_bp": "", "meta_seqs": "", "meta_bp": "", "ani": "",
                        }
                    )
                else:
                    ok, method, attempt, msg = download_accession(
                        datasets_bin, acc, dst, tmp_work_root,
                        max_retries=max_retries, backoff_s=backoff_s,
                        timeout_s=timeout_s, use_dehydrated=use_dehydrated, logger=logger,
                    )
                    if not ok:
                        paired_gcf = (jsonl_meta.get(acc) or {}).get("paired_accession", "")
                        if paired_gcf.startswith("GCF_"):
                            audit_rows.append(
                                {
                                    "class_name": cls_name, "fallback_rank": fb_rank, "role": role,
                                    "accession": acc, "method": method, "attempt": attempt, "status": "FAIL",
                                    "message": msg,
                                    "fasta_seqs": "", "fasta_bp": "", "meta_seqs": "", "meta_bp": "", "ani": "",
                                }
                            )
                            logger.info("Trying paired RefSeq mirror %s for %s", paired_gcf, acc)
                            ok, method, attempt, msg = download_paired_gcf(
                                datasets_bin, acc, paired_gcf, dst, tmp_work_root,
                                max_retries=max_retries, backoff_s=backoff_s,
                                timeout_s=timeout_s, use_dehydrated=use_dehydrated, logger=logger,
                            )
                    if ok:
                        sources[role] = "Downloaded" if method != "paired_gcf" else "Downloaded (paired GCF)"
                        audit_rows.append(
                            {
                                "class_name": cls_name, "fallback_rank": fb_rank, "role": role,
                                "accession": acc, "method": method, "attempt": attempt, "status": "OK",
                                "message": msg,
                                "fasta_seqs": "", "fasta_bp": "", "meta_seqs": "", "meta_bp": "", "ani": "",
                            }
                        )
                    else:
                        acquire_ok = False
                        last_fail_reason = f"{role} {acc}: {msg}"
                        audit_rows.append(
                            {
                                "class_name": cls_name, "fallback_rank": fb_rank, "role": role,
                                "accession": acc, "method": method, "attempt": attempt, "status": "FAIL",
                                "message": msg,
                                "fasta_seqs": "", "fasta_bp": "", "meta_seqs": "", "meta_bp": "", "ani": "",
                            }
                        )
                        logger.warning("Class %s rank %d failed acquiring %s %s: %s", cls_name, fb_rank, role, acc, msg)
                        if dst_draft.exists() and dst_draft.name not in final_draft_names:
                            dst_draft.unlink()
                        if dst_gt.exists() and dst_gt.name not in final_gt_names:
                            dst_gt.unlink()
                        break

            if not acquire_ok:
                continue

            # Verify FASTAs
            fa_d_seqs, fa_d_bp = fasta_stats(dst_draft)
            fa_g_seqs, fa_g_bp = fasta_stats(dst_gt)

            jm_d = jsonl_meta.get(draft_acc) or {}
            jm_g = jsonl_meta.get(gt_acc) or {}
            d_lvl = cand["draft_assembly_level"] or jm_d.get("level", "")
            g_lvl = cand["gt_assembly_level"] or jm_g.get("level", "")
            d_ctg = int(cand["draft_contigs"])
            g_ctg = int(cand["gt_contigs"])
            d_scf = int(cand["draft_scaffolds"]) if cand.get("draft_scaffolds") else jm_d.get("scaffolds")
            g_scf = jm_g.get("scaffolds")
            d_bp_meta = jm_d.get("bp") or int(cand["draft_bp"])
            g_bp_meta = int(cand["gt_bp"]) or (jm_g.get("bp") or 0)

            d_ok, d_warn, d_msg, d_exp = verify_fasta_against_meta(fa_d_seqs, fa_d_bp, d_lvl, d_ctg, d_scf, d_bp_meta)
            g_ok, g_warn, g_msg, g_exp = verify_fasta_against_meta(fa_g_seqs, fa_g_bp, g_lvl, g_ctg, g_scf, g_bp_meta)

            # Re-download once if a reused staged file fails verification
            for role, acc, dst, ok_v, lvl_v, ctg_v, scf_v, bp_v in (
                ("draft", draft_acc, dst_draft, d_ok, d_lvl, d_ctg, d_scf, d_bp_meta),
                ("gt", gt_acc, dst_gt, g_ok, g_lvl, g_ctg, g_scf, g_bp_meta),
            ):
                if (not ok_v) and any(
                    a["accession"] == acc and a["method"] == "reused_staged" and a["class_name"] == cls_name and a["fallback_rank"] == fb_rank
                    for a in audit_rows
                ):
                    logger.warning("Reused staged %s %s failed verification; re-downloading", role, acc)
                    dst.unlink(missing_ok=True)
                    ok_dl, method_dl, attempt_dl, msg_dl = download_accession(
                        datasets_bin, acc, dst, tmp_work_root,
                        max_retries=max_retries, backoff_s=backoff_s,
                        timeout_s=timeout_s, use_dehydrated=use_dehydrated, logger=logger,
                    )
                    if ok_dl:
                        if role == "draft":
                            fa_d_seqs, fa_d_bp = fasta_stats(dst)
                            d_ok, d_warn, d_msg, d_exp = verify_fasta_against_meta(fa_d_seqs, fa_d_bp, lvl_v, ctg_v, scf_v, bp_v)
                        else:
                            fa_g_seqs, fa_g_bp = fasta_stats(dst)
                            g_ok, g_warn, g_msg, g_exp = verify_fasta_against_meta(fa_g_seqs, fa_g_bp, lvl_v, ctg_v, scf_v, bp_v)
                    else:
                        if role == "draft":
                            d_ok, d_msg = False, f"re-download failed: {msg_dl}"
                        else:
                            g_ok, g_msg = False, f"re-download failed: {msg_dl}"

            if d_ok and fa_d_seqs < min_bad_scaffolds:
                d_ok = False
                d_msg = f"draft FASTA seqs={fa_d_seqs} < min_bad_scaffolds={min_bad_scaffolds}"

            for role, acc, ok_v, warn_v, msg_v, fs, fb, ms, mb in (
                ("draft", draft_acc, d_ok, d_warn, d_msg, fa_d_seqs, fa_d_bp, d_exp, d_bp_meta),
                ("gt", gt_acc, g_ok, g_warn, g_msg, fa_g_seqs, fa_g_bp, g_exp, g_bp_meta),
            ):
                if not ok_v:
                    st_lbl = "FAIL"
                elif warn_v:
                    st_lbl = "WARN"
                    logger.warning("%s %s %s: %s", cls_name, role, acc, msg_v)
                else:
                    st_lbl = "OK"
                if st_lbl != "OK" or role in ("draft", "gt"):
                    audit_rows.append(
                        {
                            "class_name": cls_name, "fallback_rank": fb_rank, "role": f"{role}_verify",
                            "accession": acc, "method": sources[role].lower(), "attempt": 1, "status": st_lbl,
                            "message": msg_v,
                            "fasta_seqs": fs, "fasta_bp": fb, "meta_seqs": ms, "meta_bp": mb, "ani": "",
                        }
                    )

            if not (d_ok and g_ok):
                last_fail_reason = f"verify failed: draft={d_msg}; gt={g_msg}"
                logger.warning("Class %s rank %d %s", cls_name, fb_rank, last_fail_reason)
                if dst_draft.exists() and dst_draft.name not in final_draft_names:
                    dst_draft.unlink()
                if dst_gt.exists() and dst_gt.name not in final_gt_names:
                    dst_gt.unlink()
                continue

            fa_ratio = fa_d_bp / fa_g_bp
            if not (ratio_min <= fa_ratio <= ratio_max):
                last_fail_reason = f"FASTA ratio {fa_ratio:.4f} outside [{ratio_min}, {ratio_max}]"
                audit_rows.append(
                    {
                        "class_name": cls_name, "fallback_rank": fb_rank, "role": "ratio_verify",
                        "accession": cand["base_accession"], "method": "check", "attempt": 1, "status": "FAIL",
                        "message": last_fail_reason,
                        "fasta_seqs": fa_d_seqs, "fasta_bp": fa_d_bp, "meta_seqs": fa_g_seqs, "meta_bp": fa_g_bp, "ani": "",
                    }
                )
                continue

            ani, af_draft, af_gt = run_skani_pair(skani_bin, dst_draft, dst_gt, threads=4)
            if ani < min_ani:
                last_fail_reason = f"skani ANI {ani:.2f}% < {min_ani:.2f}%"
                audit_rows.append(
                    {
                        "class_name": cls_name, "fallback_rank": fb_rank, "role": "skani",
                        "accession": cand["base_accession"], "method": "skani", "attempt": 1, "status": "FAIL",
                        "message": last_fail_reason,
                        "fasta_seqs": fa_d_seqs, "fasta_bp": fa_d_bp, "meta_seqs": fa_g_seqs, "meta_bp": fa_g_bp,
                        "ani": f"{ani:.4f}",
                    }
                )
                logger.warning("Class %s rank %d %s", cls_name, fb_rank, last_fail_reason)
                if dst_draft.exists() and dst_draft.name not in final_draft_names:
                    dst_draft.unlink()
                if dst_gt.exists() and dst_gt.name not in final_gt_names:
                    dst_gt.unlink()
                continue

            audit_rows.append(
                {
                    "class_name": cls_name, "fallback_rank": fb_rank, "role": "skani",
                    "accession": cand["base_accession"], "method": "skani", "attempt": 1, "status": "OK",
                    "message": f"AF_draft={af_draft:.2f}%, AF_gt={af_gt:.2f}%",
                    "fasta_seqs": fa_d_seqs, "fasta_bp": fa_d_bp, "meta_seqs": fa_g_seqs, "meta_bp": fa_g_bp,
                    "ani": f"{ani:.4f}",
                }
            )

            assert fa_d_seqs >= min_bad_scaffolds, (
                f"Draft FASTA {draft_acc} has {fa_d_seqs} seqs < min_bad_scaffolds={min_bad_scaffolds}"
            )
            assert fa_d_bp == d_bp_meta and fa_g_bp == g_bp_meta, (
                f"bp parity failure for {cand['base_accession']}: draft {fa_d_bp}!={d_bp_meta} or gt {fa_g_bp}!={g_bp_meta}"
            )
            assert ani >= min_ani, f"ANI {ani:.4f} < {min_ani} for {cand['base_accession']}"

            d_sha = sha256_file(dst_draft)
            g_sha = sha256_file(dst_gt)
            final_draft_names.add(dst_draft.name)
            final_gt_names.add(dst_gt.name)
            source_pair = sources["draft"] if sources["draft"] == sources["gt"] else f"{sources['draft']}/{sources['gt']}"

            verified_rows.append(
                {
                    "phylum": cand["phylum"],
                    "class_name": cls_name,
                    "family": cand["family"],
                    "genus": genus,
                    "species_name": cand["species_name"],
                    "rank": cand["rank"],
                    "base_accession": cand["base_accession"],
                    "draft_accession": draft_acc,
                    "gt_accession": gt_acc,
                    "draft_assembly_level": d_lvl,
                    "gt_assembly_level": g_lvl,
                    "draft_contigs": d_ctg,
                    "draft_scaffolds": d_scf if d_scf is not None else "",
                    "gt_contigs": g_ctg,
                    "fasta_draft_seqs": fa_d_seqs,
                    "fasta_gt_seqs": fa_g_seqs,
                    "draft_bp": d_bp_meta,
                    "gt_bp": g_bp_meta,
                    "fasta_draft_bp": fa_d_bp,
                    "fasta_gt_bp": fa_g_bp,
                    "fasta_length_ratio": f"{fa_ratio:.6f}",
                    "gt_gc_percent": cand["gt_gc_percent"],
                    "skani_ani": f"{ani:.4f}",
                    "skani_af_draft": f"{af_draft:.4f}",
                    "skani_af_gt": f"{af_gt:.4f}",
                    "clean_same_species_hq_pool": cand["clean_same_species_hq_pool"],
                    "clean_same_genus_diff_named_species_hq_pool": cand["clean_same_genus_diff_named_species_hq_pool"],
                    "diff_named_species_count": cand["diff_named_species_count"],
                    "source_draft": sources["draft"],
                    "source_gt": sources["gt"],
                    "source": source_pair,
                    "fallback_rank": fb_rank,
                    "primary_base_accession": primary_base,
                    "fallback_reason": "" if fb_rank == 1 else last_fail_reason,
                    "species_n_candidates": cand["species_n_candidates"],
                    "species_median_draft_contigs": cand["species_median_draft_contigs"],
                    "species_iqr_range": cand["species_iqr_range"],
                    "species_iqr_draft_contigs": cand["species_iqr_draft_contigs"],
                    "is_legacy_10": cand["is_legacy_10"],
                    "draft_fasta": str(dst_draft),
                    "gt_fasta": str(dst_gt),
                    "draft_sha256": d_sha,
                    "gt_sha256": g_sha,
                }
            )
            staged_prov[draft_acc] = {"path": str(dst_draft), **file_stat_info(dst_draft), "sha256": d_sha}
            staged_prov[gt_acc] = {"path": str(dst_gt), **file_stat_info(dst_gt), "sha256": g_sha}

            if fb_rank > 1:
                ov = dict(cand)
                ov["primary_base_accession"] = primary_base
                ov["fallback_reason"] = last_fail_reason
                selected_overrides[cls_name] = ov

            logger.info(
                "VERIFIED %-18s | %-18s %s (%d seq, %d bp) -> %s (%d seq, %d bp) | ANI=%.2f%% | exp01=%s exp02=%s | src=%s (rank %d)",
                cls_name, genus, draft_acc, fa_d_seqs, fa_d_bp, gt_acc, fa_g_seqs, fa_g_bp,
                ani, cand["clean_same_species_hq_pool"], cand["clean_same_genus_diff_named_species_hq_pool"],
                source_pair, fb_rank,
            )
            cls_ok = True
            break

        if not cls_ok:
            raise RuntimeError(f"Class {cls_name} exhausted all {len(queue)} fallback candidates. Last error: {last_fail_reason}")

    # Clean up stale FASTAs in data/targets/{draft,ground_truth}
    for folder, keep in ((draft_dir, final_draft_names), (gt_dir, final_gt_names)):
        for fna in folder.glob("*.fna"):
            if fna.name not in keep:
                logger.info("Removing stale staged FASTA %s", fna)
                fna.unlink()

    n_classes = len(cands_by_class)
    actual_drafts = sorted(p.name for p in draft_dir.glob("*.fna"))
    actual_gts = sorted(p.name for p in gt_dir.glob("*.fna"))
    assert len(actual_drafts) == n_classes and len(actual_gts) == n_classes and n_classes == 13, (
        f"Expected {n_classes} (13) draft + GT FASTAs, found {len(actual_drafts)} + {len(actual_gts)}"
    )

    verified_rows.sort(key=lambda r: (r["phylum"], r["class_name"], r["genus"]))

    # Remove stale verified_14_targets.tsv if present
    stale_v14 = out_dir / "verified_14_targets.tsv"
    if stale_v14.exists():
        stale_v14.unlink()

    # Write verified_13_targets.tsv
    verified_path = out_dir / "verified_13_targets.tsv"
    v_fields = list(verified_rows[0].keys())
    with verified_path.open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=v_fields, delimiter="\t")
        w.writeheader()
        w.writerows(verified_rows)

    # Write download_audit.tsv
    audit_path = out_dir / "download_audit.tsv"
    a_fields = [
        "class_name", "fallback_rank", "role", "accession", "method", "attempt",
        "status", "message", "fasta_seqs", "fasta_bp", "meta_seqs", "meta_bp", "ani",
    ]
    with audit_path.open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=a_fields, delimiter="\t")
        w.writeheader()
        w.writerows(audit_rows)

    # Sync selected_13_targets.tsv, bacterial_contrasting_pairs.tsv, and dual_eligible_genera.tsv if fallbacks occurred
    final_bases = {r["base_accession"] for r in verified_rows}
    final_genera_by_class = {r["class_name"]: r["genus"] for r in verified_rows}
    sel_path = out_dir / "selected_13_targets.tsv"
    if selected_overrides:
        logger.info("Updating selected_13_targets.tsv for %d fallback class(es): %s", len(selected_overrides), sorted(selected_overrides))
        with sel_path.open("r", newline="") as fh:
            reader = csv.DictReader(fh, delimiter="\t")
            s_fields = list(reader.fieldnames or [])
            s_rows = list(reader)
        for col_extra in ("primary_base_accession", "fallback_reason"):
            if col_extra not in s_fields:
                s_fields.append(col_extra)
        new_s_rows = []
        for row in s_rows:
            cls = row["class_name"]
            if cls in selected_overrides:
                new_r = {k: selected_overrides[cls].get(k, "") for k in s_fields}
                new_s_rows.append(new_r)
            else:
                row.setdefault("primary_base_accession", row["base_accession"])
                row.setdefault("fallback_reason", "")
                new_s_rows.append(row)
        with sel_path.open("w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=s_fields, delimiter="\t")
            w.writeheader()
            w.writerows(new_s_rows)

        update_csv_field_rows(
            out_dir / "bacterial_contrasting_pairs.tsv",
            "base_accession",
            lambda r: r.__setitem__("in_selected_13", "true" if r["base_accession"] in final_bases else "false"),
        )
        update_csv_field_rows(
            out_dir / "dual_eligible_genera.tsv",
            "genus",
            lambda r: r.__setitem__(
                "selected_for_cohort",
                "true" if final_genera_by_class.get(r["class_name"]) == r["genus"] else "false",
            ),
        )

    # Update provenance.json (config-relative paths only)
    prov_path = out_dir / "provenance.json"
    prov = json.loads(prov_path.read_text()) if prov_path.is_file() else {}
    prov["skani_version"] = skani_ver
    prov["datasets_version"] = ds_ver
    prov["staging_completed_utc"] = dt.datetime.now(dt.timezone.utc).isoformat()
    for p in (verified_path, audit_path, sel_path, out_dir / "bacterial_contrasting_pairs.tsv", out_dir / "dual_eligible_genera.tsv"):
        if p.is_file():
            prov.setdefault("outputs", {})[p.name] = {
                "path": str(p), **file_stat_info(p), "sha256": sha256_file(p),
            }
    prov["staged_target_fastas"] = staged_prov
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

    prov_text = json.dumps(prov, indent=2) + "\n"
    if _has_absolute_host_path(prov):
        raise RuntimeError("Refusing to write provenance.json containing an absolute host path!")
    prov_path.write_text(prov_text)

    shutil.rmtree(tmp_work_root, ignore_errors=True)
    logger.info("Done: staged & verified %d target pairs (%d draft + %d GT FASTAs).", len(verified_rows), n_classes, n_classes)


if __name__ == "__main__":
    main()
