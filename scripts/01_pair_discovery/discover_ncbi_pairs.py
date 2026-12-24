#!/usr/bin/env python3
"""Offline metadata-first NCBI GenBank EDA and contrasting version-pair discovery (Chapter 1)."""

from __future__ import annotations

import argparse
import csv
import datetime as dt
import hashlib
import json
import logging
import re
import subprocess
import sys
from collections import Counter, defaultdict
from pathlib import Path
from typing import Any

import numpy as np
import yaml

NULL_TOKENS = {"", "na", "none", "null"}
CONTIG_BINS = [
    ("1", 1, 1),
    ("2-5", 2, 5),
    ("6-10", 6, 10),
    ("11-50", 11, 50),
    ("51-100", 51, 100),
    ("101-500", 101, 500),
    ("501-1000", 501, 1000),
    ("1001-5000", 1001, 5000),
    (">5000", 5001, None),
]
QUANTILES = [
    ("min", 0.0),
    ("p10", 0.10),
    ("p25", 0.25),
    ("p50", 0.50),
    ("p75", 0.75),
    ("p90", 0.90),
    ("p95", 0.95),
    ("p99", 0.99),
    ("max", 1.0),
]


def setup_logger(log_path: Path) -> logging.Logger:
    log_path.parent.mkdir(parents=True, exist_ok=True)
    logger = logging.getLogger("discover_ncbi_pairs")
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


def clean_id(val: str | None) -> str:
    if val is None:
        return ""
    s = val.strip()
    return "" if s.lower() in NULL_TOKENS else s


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


def get_git_commit() -> str:
    try:
        res = subprocess.run(
            ["git", "rev-parse", "HEAD"],
            capture_output=True,
            text=True,
            check=False,
        )
        return res.stdout.strip() if res.returncode == 0 else "unknown"
    except Exception:
        return "unknown"


def split_accession(acc: str) -> tuple[str, int]:
    base, ver = acc.rsplit(".", 1)
    return base, int(ver) if ver.isdigit() else -1


def parse_positive_int(raw: Any) -> int:
    if raw is None:
        return -1
    if isinstance(raw, int):
        return raw if raw > 0 else -1
    s = str(raw).strip()
    if s.isdigit():
        v = int(s)
        return v if v > 0 else -1
    return -1


def summarize_contig_counter(counter: Counter[int]) -> dict[str, Any]:
    if not counter:
        return {"count": 0, "quantiles": {}, "bins": {label: 0 for label, _, _ in CONTIG_BINS}}
    items = sorted(counter.items())
    total = sum(c for _, c in items)
    quantiles: dict[str, int] = {}
    for q_name, q in QUANTILES:
        target = max(1, min(total, int(round(q * (total - 1))) + 1)) if total > 1 else 1
        if q == 0.0:
            quantiles[q_name] = items[0][0]
        elif q == 1.0:
            quantiles[q_name] = items[-1][0]
        else:
            cum = 0
            val = items[-1][0]
            for k, c in items:
                cum += c
                if cum >= target:
                    val = k
                    break
            quantiles[q_name] = val

    bins: dict[str, int] = {}
    for label, lo, hi in CONTIG_BINS:
        if hi is None:
            bins[label] = sum(c for k, c in items if k >= lo)
        else:
            bins[label] = sum(c for k, c in items if lo <= k <= hi)
    return {"count": total, "quantiles": quantiles, "bins": bins}


NAMED_SPECIES_EXCLUDE_RE = re.compile(
    r"(^|\s)sp\.|\bspp\.|^uncultured|unclassified|metagenome|\bbacterium\b|\bcf\.|\baff\.",
    re.IGNORECASE,
)


def is_named_species(name: str) -> bool:
    if not name:
        return False
    return NAMED_SPECIES_EXCLUDE_RE.search(name) is None


def extract_year(date_str: str) -> int | None:
    if not date_str or date_str.strip().lower() == "na":
        return None
    m = re.match(r"^(\d{4})", date_str.strip())
    return int(m.group(1)) if m else None


def load_taxonomy(tax_dir: Path, logger: logging.Logger):
    merged: dict[int, int] = {}
    parent: dict[int, int] = {}
    rank: dict[int, str] = {}
    sci_name: dict[int, str] = {}
    ranked_lineage: dict[int, tuple[str, str, str, str, str, str]] = {}

    merged_path = tax_dir / "merged.dmp"
    with merged_path.open() as fh:
        for line in fh:
            parts = [p.strip() for p in line.split("|")]
            if len(parts) >= 2 and parts[0].isdigit() and parts[1].isdigit():
                merged[int(parts[0])] = int(parts[1])

    with (tax_dir / "nodes.dmp").open() as fh:
        for line in fh:
            parts = [p.strip() for p in line.split("|")]
            if len(parts) >= 3 and parts[0].isdigit() and parts[1].isdigit():
                tid, pid, r = int(parts[0]), int(parts[1]), parts[2].lower()
                parent[tid] = pid
                rank[tid] = r

    with (tax_dir / "names.dmp").open() as fh:
        for line in fh:
            if "scientific name" not in line:
                continue
            parts = [p.strip() for p in line.split("|")]
            if len(parts) >= 4 and parts[3] == "scientific name" and parts[0].isdigit():
                sci_name[int(parts[0])] = parts[1]

    ranked_path = tax_dir / "rankedlineage.dmp"
    if ranked_path.is_file():
        with ranked_path.open() as fh:
            for line in fh:
                parts = [p.strip() for p in line.split("|")]
                if len(parts) >= 10 and parts[0].isdigit():
                    # tax_id|tax_name|species|genus|family|order|class|phylum|kingdom|superkingdom
                    ranked_lineage[int(parts[0])] = (
                        parts[3],  # genus
                        parts[4],  # family
                        parts[5],  # order
                        parts[6],  # class
                        parts[7],  # phylum
                        parts[9],  # superkingdom
                    )

    logger.info(
        "Loaded taxdump: %s nodes, %s merged TaxIDs, %s scientific names, %s rankedlineage rows",
        f"{len(parent):,}",
        f"{len(merged):,}",
        f"{len(sci_name):,}",
        f"{len(ranked_lineage):,}",
    )

    cache: dict[tuple[int, int | None], tuple[int, str, str, int | None, int | None, int | None]] = {}

    def resolve_lineage(raw_tid: int, fallback_species_tid: int | None = None):
        key = (raw_tid, fallback_species_tid)
        cached = cache.get(key)
        if cached is not None:
            return cached

        tid = merged.get(raw_tid, raw_tid)
        tid_rank = rank.get(tid, "unknown")
        sp_tid: int | None = None
        gen_tid: int | None = None
        dom_tid: int | None = None

        cur = tid
        seen: set[int] = set()
        while cur and cur != 1 and cur not in seen:
            seen.add(cur)
            r = rank.get(cur, "")
            if r in ("domain", "superkingdom") and dom_tid is None:
                dom_tid = cur
            elif r == "genus" and gen_tid is None:
                gen_tid = cur
            elif r == "species" and sp_tid is None:
                sp_tid = cur
            nxt = parent.get(cur, 0)
            if nxt == cur:
                break
            cur = nxt

        if sp_tid is None and fallback_species_tid is not None and fallback_species_tid > 0:
            fb = merged.get(fallback_species_tid, fallback_species_tid)
            if rank.get(fb) == "species":
                sp_tid = fb
                cur = fb
                seen_fb: set[int] = set()
                while cur and cur != 1 and cur not in seen_fb:
                    seen_fb.add(cur)
                    r = rank.get(cur, "")
                    if r in ("domain", "superkingdom") and dom_tid is None:
                        dom_tid = cur
                    elif r == "genus" and gen_tid is None:
                        gen_tid = cur
                    nxt = parent.get(cur, 0)
                    if nxt == cur:
                        break
                    cur = nxt

        if sp_tid is not None and tid == sp_tid:
            rank_category = "species"
        elif sp_tid is not None and tid != sp_tid:
            rank_category = "infraspecies"
        else:
            rank_category = "above_species"

        res = (tid, tid_rank, rank_category, sp_tid, gen_tid, dom_tid)
        cache[key] = res
        return res

    return merged, parent, rank, sci_name, ranked_lineage, resolve_lineage


def main() -> None:
    parser = argparse.ArgumentParser(description="Chapter 1: GenBank EDA and contrasting version-pair discovery")
    parser.add_argument("--config", default="config/01_pairs.yaml")
    args = parser.parse_args()

    cfg_path = Path(args.config)
    cfg = yaml.safe_load(cfg_path.read_text())

    summary_path = Path(cfg["inputs"]["assembly_summary"])
    jsonl_path = Path(cfg["inputs"]["version_history_jsonl"])
    tax_dir = Path(cfg["inputs"]["taxonomy_dir"])

    flt = cfg["filtering"]
    good_levels = set(flt["good_assembly_levels"])
    bad_levels = set(flt["bad_assembly_levels"])
    req_status = str(flt["reference_version_status"])
    max_good_contigs = int(flt["max_good_contigs"])
    min_bad_contigs = int(flt["min_bad_contigs"])
    min_bad_scaffolds = int(flt.get("min_bad_scaffolds", min_bad_contigs))
    ratio_min = float(flt["length_ratio_min"])
    ratio_max = float(flt["length_ratio_max"])
    target_domain = str(flt["target_domain"])
    min_pool = int(flt["min_clean_same_species_refs"])
    min_exp02_pool = int(flt.get("min_clean_diff_named_species_refs", 20))
    exclude_sp_unclassified = bool(flt.get("exclude_sp_unclassified", True))

    sel_cfg = cfg.get("selection") or {}
    class_overrides: dict[str, str] = dict(sel_cfg.get("class_overrides") or {"Mycoplasmatota": "Mollicutes"})
    fallback_top_n = int(sel_cfg.get("fallback_top_n", 10))

    legacy_cohort: dict[str, str] = dict(cfg.get("legacy_10_cohort") or cfg.get("target_cohort") or {})
    legacy_bases = set(legacy_cohort.values())

    out_dir = Path(cfg["outputs"]["results_dir"])
    log_dir = Path(cfg["outputs"]["logs_dir"])
    out_dir.mkdir(parents=True, exist_ok=True)
    log_dir.mkdir(parents=True, exist_ok=True)

    logger = setup_logger(log_dir / "discover_ncbi_pairs.log")
    logger.info("Starting Chapter 1 discovery (13-Class unified cohort) with config %s", cfg_path)

    merged, parent, rank_map, sci_name, ranked_lineage, resolve_lineage = load_taxonomy(tax_dir, logger)

    named_sp_cache: dict[int, bool] = {}

    def sp_is_named(sp_id: int) -> bool:
        val = named_sp_cache.get(sp_id)
        if val is None:
            val = is_named_species(sci_name.get(sp_id, ""))
            named_sp_cache[sp_id] = val
        return val

    unresolved_classes_warned: set[tuple[int | None, str]] = set()

    def resolve_higher_lineage(gen_tid: int | None) -> tuple[str, str, str, str]:
        """Return (phylum, class_name, order_name, family_name) for a genus TaxID."""
        if gen_tid is None:
            return ("", "", "", "")
        rl = ranked_lineage.get(gen_tid)
        fam = rl[1] if rl else ""
        ord_n = rl[2] if rl else ""
        cls = rl[3] if rl else ""
        phy = rl[4] if rl else ""

        if not cls and phy in class_overrides:
            cls = class_overrides[phy]

        if not cls or not phy or not fam:
            cur = gen_tid
            seen: set[int] = set()
            while cur and cur != 1 and cur not in seen:
                seen.add(cur)
                r = rank_map.get(cur, "")
                nm = sci_name.get(cur, "")
                if r == "family" and not fam:
                    fam = nm
                elif r == "order" and not ord_n:
                    ord_n = nm
                elif r == "class" and not cls:
                    cls = nm
                elif r == "phylum" and not phy:
                    phy = nm
                nxt = parent.get(cur, 0)
                if nxt == cur:
                    break
                cur = nxt

        if not cls and phy in class_overrides:
            cls = class_overrides[phy]

        if not cls and phy:
            key = (gen_tid, phy)
            if key not in unresolved_classes_warned:
                unresolved_classes_warned.add(key)
                logger.warning("Unresolved class for genus_taxid=%s (%s), phylum=%s", gen_tid, sci_name.get(gen_tid, ""), phy)
            cls = f"{phy} (unresolved class)"

        return (phy, cls, ord_n, fam)

    def is_good(lvl: str, ctg: int) -> bool:
        return (lvl in good_levels) and (1 <= ctg <= max_good_contigs)

    def is_bad_latex(lvl: str, ctg: int) -> bool:
        return bool(lvl) and (ctg >= 1) and ((lvl in bad_levels) or (ctg >= min_bad_contigs))

    def is_bad_legacy_strict(lvl: str, ctg: int, scaf: int) -> bool:
        return (lvl in bad_levels) and (ctg >= min_bad_contigs) and (scaf >= min_bad_scaffolds)

    # EDA accumulators
    total_records = 0
    ver_status_counts: Counter[str] = Counter()
    ver_num_counts: Counter[int] = Counter()
    asm_level_counts: Counter[str] = Counter()
    quality_2x2_all: Counter[str] = Counter()

    grp_records: Counter[str] = Counter()
    grp_hq: Counter[str] = Counter()
    grp_multi_ver: Counter[str] = Counter()
    grp_taxids: dict[str, set[int]] = defaultdict(set)
    grp_species: dict[str, set[int]] = defaultdict(set)

    ctg_all: Counter[int] = Counter()
    ctg_bacteria: Counter[int] = Counter()
    ctg_by_level: dict[str, Counter[int]] = defaultdict(Counter)

    # Discovery indices
    latest_multi_ver: dict[str, tuple] = {}
    hq_total_count = 0
    hq_species_set: set[int] = set()
    hq_genus_set: set[int] = set()
    all_species_set: set[int] = set()
    all_genus_set: set[int] = set()

    hq_id = 0
    hq_total_by_sp: Counter[int] = Counter()
    hq_by_base: dict[int, dict[str, set[int]]] = defaultdict(lambda: defaultdict(set))
    hq_by_bp: dict[int, dict[str, set[int]]] = defaultdict(lambda: defaultdict(set))
    hq_by_bs: dict[int, dict[str, set[int]]] = defaultdict(lambda: defaultdict(set))
    hq_by_paired: dict[int, dict[str, set[int]]] = defaultdict(lambda: defaultdict(set))

    # Genus-level HQ index for subtraction-based exp-02 pool computation
    gen_hq_total: Counter[int] = Counter()
    gen_named_total: Counter[int] = Counter()
    gen_sp_count: dict[int, Counter[int]] = defaultdict(Counter)
    gen_by_base: dict[int, dict[str, list[tuple[int, int, bool]]]] = defaultdict(lambda: defaultdict(list))
    gen_by_bp: dict[int, dict[str, list[tuple[int, int, bool]]]] = defaultdict(lambda: defaultdict(list))
    gen_by_bs: dict[int, dict[str, list[tuple[int, int, bool]]]] = defaultdict(lambda: defaultdict(list))
    gen_by_paired: dict[int, dict[str, list[tuple[int, int, bool]]]] = defaultdict(lambda: defaultdict(list))

    logger.info("Streaming %s (header-indexed TSV, skipping leading '#' lines only)", summary_path)
    with summary_path.open("r", encoding="utf-8", errors="replace") as fh:
        header: list[str] | None = None
        for line in fh:
            if line.startswith("##"):
                continue
            if line.startswith("#"):
                header = line.lstrip("#").rstrip("\n").split("\t")
                break
        if not header:
            raise RuntimeError(f"Header line not found in {summary_path}")

        col = {name: i for i, name in enumerate(header)}
        i_acc = col["assembly_accession"]
        i_bp = col["bioproject"]
        i_bs = col["biosample"]
        i_tid = col["taxid"]
        i_stid = col["species_taxid"]
        i_org = col["organism_name"]
        i_infra = col["infraspecific_name"]
        i_iso = col["isolate"]
        i_ver = col["version_status"]
        i_lvl = col["assembly_level"]
        i_date = col["seq_rel_date"]
        i_paired = col["gbrs_paired_asm"]
        i_excl = col["excluded_from_refseq"]
        i_grp = col["group"]
        i_gsz = col["genome_size"]
        i_gc = col["gc_percent"]
        i_ctg = col["contig_count"]
        min_len = max(col.values()) - 1

        for line in fh:
            total_records += 1
            parts = line.rstrip("\n").split("\t")
            if len(parts) < min_len:
                continue

            acc = parts[i_acc]
            base_acc, ver_int = split_accession(acc)
            ver_status = parts[i_ver]
            lvl = parts[i_lvl]
            grp = parts[i_grp]
            ctg = parse_positive_int(parts[i_ctg])
            gsz = parse_positive_int(parts[i_gsz])
            raw_tid = parse_positive_int(parts[i_tid])
            raw_stid = parse_positive_int(parts[i_stid])
            bp = clean_id(parts[i_bp])
            bs = clean_id(parts[i_bs])
            paired = clean_id(parts[i_paired])

            ver_status_counts[ver_status] += 1
            ver_num_counts[ver_int] += 1
            asm_level_counts[lvl] += 1
            grp_records[grp] += 1

            # Contig stats & 2x2 quality matrix
            if lvl in good_levels:
                lvl_bucket = "Complete_or_Chromosome"
            elif lvl in bad_levels:
                lvl_bucket = "Contig_or_Scaffold"
            else:
                lvl_bucket = "Other"

            if ctg >= 1:
                ctg_all[ctg] += 1
                ctg_by_level[lvl][ctg] += 1
                if grp == "bacteria":
                    ctg_bacteria[ctg] += 1
                ctg_bucket = f"le_{max_good_contigs}" if ctg <= max_good_contigs else f"gt_{max_good_contigs}"
            else:
                ctg_bucket = "missing_or_zero"
            quality_2x2_all[f"{lvl_bucket}__{ctg_bucket}"] += 1

            remapped_tid = merged.get(raw_tid, raw_tid) if raw_tid > 0 else -1
            remapped_stid = merged.get(raw_stid, raw_stid) if raw_stid > 0 else -1
            if remapped_tid > 0:
                grp_taxids[grp].add(remapped_tid)
            if remapped_stid > 0:
                grp_species[grp].add(remapped_stid)
                all_species_set.add(remapped_stid)

            if ver_int >= 2:
                grp_multi_ver[grp] += 1
                latest_multi_ver[base_acc] = (
                    acc,
                    ver_int,
                    lvl,
                    ctg,
                    gsz,
                    raw_tid,
                    raw_stid,
                    parts[i_org],
                    parts[i_infra],
                    parts[i_iso],
                    parts[i_excl],
                    parts[i_gc],
                    bp,
                    bs,
                    paired,
                    parts[i_date],
                    grp,
                )

            if ver_status == req_status and is_good(lvl, ctg):
                hq_total_count += 1
                grp_hq[grp] += 1
                tid_res, _, _, sp_lin, gen_lin, _ = resolve_lineage(
                    raw_tid, raw_stid if raw_stid > 0 else None
                )
                sp_use = sp_lin if sp_lin is not None else (remapped_stid if remapped_stid > 0 else None)
                hq_id += 1
                if sp_use is not None:
                    hq_species_set.add(sp_use)
                    hq_total_by_sp[sp_use] += 1
                    hq_by_base[sp_use][base_acc].add(hq_id)
                    if bp:
                        hq_by_bp[sp_use][bp].add(hq_id)
                    if bs:
                        hq_by_bs[sp_use][bs].add(hq_id)
                    if paired:
                        hq_by_paired[sp_use][paired].add(hq_id)
                    hq_by_paired[sp_use][acc].add(hq_id)
                if gen_lin is not None:
                    hq_genus_set.add(gen_lin)
                    sp_key = sp_use if sp_use is not None else -1
                    named_flag = sp_is_named(sp_use) if (sp_use is not None and exclude_sp_unclassified) else (sp_use is not None)
                    entry = (hq_id, sp_key, named_flag)
                    gen_hq_total[gen_lin] += 1
                    if named_flag:
                        gen_named_total[gen_lin] += 1
                    gen_sp_count[gen_lin][sp_key] += 1
                    gen_by_base[gen_lin][base_acc].append(entry)
                    if bp:
                        gen_by_bp[gen_lin][bp].append(entry)
                    if bs:
                        gen_by_bs[gen_lin][bs].append(entry)
                    if paired:
                        gen_by_paired[gen_lin][paired].append(entry)
                    gen_by_paired[gen_lin][acc].append(entry)

    logger.info(
        "Streamed %s GenBank records | HQ latest=%s | multi-version prefixes=%s",
        f"{total_records:,}",
        f"{hq_total_count:,}",
        f"{len(latest_multi_ver):,}",
    )

    # Stream output_summary.jsonl
    logger.info("Streaming %s", jsonl_path)
    jsonl_total = 0
    jsonl_status_counts: Counter[str] = Counter()
    jsonl_ver_counts: Counter[int] = Counter()
    # Tuple: (ver_int, acc, status, lvl, ctg, bp, raw_tid, release_date, bioproject, biosample, scaffolds, gc_pct)
    history_by_base: dict[str, list[tuple[int, str, str, str, int, int, int, str, str, str, int, str]]] = defaultdict(list)

    with jsonl_path.open("r", encoding="utf-8") as fh:
        for line in fh:
            jsonl_total += 1
            rec = json.loads(line)
            acc = rec["accession"]
            base_acc, ver_int = split_accession(acc)
            ai = rec.get("assembly_info") or {}
            ast = rec.get("assembly_stats") or {}
            org = rec.get("organism") or {}
            bs_obj = ai.get("biosample") or {}

            status = str(ai.get("assembly_status") or "unknown")
            lvl = str(ai.get("assembly_level") or "")
            ctg = parse_positive_int(ast.get("number_of_contigs"))
            raw_scaf = parse_positive_int(ast.get("number_of_scaffolds"))
            scaf = raw_scaf if (raw_scaf >= 1 and lvl != "Contig") else ctg
            bp = parse_positive_int(ast.get("total_sequence_length"))
            gc_val = ast.get("gc_percent")
            gc_str = "" if gc_val is None else str(gc_val)
            raw_tid = parse_positive_int(org.get("tax_id"))
            rel_date = str(ai.get("release_date") or "")
            d_bp = clean_id(ai.get("bioproject_accession"))
            d_bs = clean_id(bs_obj.get("accession") if isinstance(bs_obj, dict) else "")

            jsonl_status_counts[status] += 1
            jsonl_ver_counts[ver_int] += 1
            history_by_base[base_acc].append(
                (ver_int, acc, status, lvl, ctg, bp, raw_tid, rel_date, d_bp, d_bs, scaf, gc_str)
            )

    logger.info(
        "Streamed %s JSONL version records covering %s unique accession prefixes",
        f"{jsonl_total:,}",
        f"{len(history_by_base):,}",
    )

    # Build contrasting pairs and compute exact funnel stats
    multi_sp: set[int] = set()
    multi_gen: set[int] = set()
    mv_good_count = 0
    mv_good_sp: set[int] = set()
    mv_good_gen: set[int] = set()

    strict_count = 0
    strict_sp: set[int] = set()
    strict_gen: set[int] = set()
    strict_earliest_count = 0

    latex_count = 0
    latex_sp: set[int] = set()
    latex_gen: set[int] = set()
    latex_vs_strict_delta_reasons: Counter[str] = Counter()

    bacterial_rows: list[dict[str, Any]] = []

    for base_acc in sorted(latest_multi_ver):
        (
            gt_acc,
            gt_ver,
            gt_lvl,
            gt_ctg,
            gt_bp,
            gt_raw_tid,
            gt_raw_stid,
            org_name,
            infra_name,
            isolate_val,
            excl_refseq,
            gt_gc_pct,
            gt_bp_proj,
            gt_bs,
            paired_asm,
            gt_seq_rel_date,
            _grp,
        ) = latest_multi_ver[base_acc]

        tid_remapped, tid_rank, rank_cat, sp_tid, gen_tid, dom_tid = resolve_lineage(
            gt_raw_tid, gt_raw_stid if gt_raw_stid > 0 else None
        )
        if sp_tid is not None:
            multi_sp.add(sp_tid)
        if gen_tid is not None:
            multi_gen.add(gen_tid)

        if not is_good(gt_lvl, gt_ctg):
            continue

        mv_good_count += 1
        if sp_tid is not None:
            mv_good_sp.add(sp_tid)
        if gen_tid is not None:
            mv_good_gen.add(gen_tid)

        prevs = sorted(
            (x for x in history_by_base.get(base_acc, ()) if x[0] < gt_ver and x[4] >= 1 and x[5] >= 1),
            key=lambda x: x[0],
        )
        if not prevs:
            continue

        bad_l = [x for x in prevs if is_bad_latex(x[3], x[4])]
        bad_s = [x for x in prevs if is_bad_legacy_strict(x[3], x[4], x[10])]

        if bad_l:
            latex_count += 1
            if sp_tid is not None:
                latex_sp.add(sp_tid)
            if gen_tid is not None:
                latex_gen.add(gen_tid)
            dl = bad_l[0]
            if is_bad_legacy_strict(dl[3], dl[4], dl[10]):
                strict_earliest_count += 1
            else:
                if dl[3] in good_levels and dl[4] >= min_bad_contigs:
                    latex_vs_strict_delta_reasons["good_level_gt10_contigs"] += 1
                elif dl[3] in bad_levels and dl[4] <= max_good_contigs:
                    latex_vs_strict_delta_reasons["bad_level_le10_contigs"] += 1
                elif dl[3] in bad_levels and dl[4] >= min_bad_contigs and dl[10] < min_bad_scaffolds:
                    latex_vs_strict_delta_reasons["bad_level_gt10_contigs_le10_scaffolds"] += 1
                else:
                    latex_vs_strict_delta_reasons["other"] += 1

        if not bad_s:
            continue

        (
            draft_ver,
            draft_acc,
            draft_status,
            draft_lvl,
            draft_ctg,
            draft_bp,
            _d_tid,
            draft_rel_date,
            draft_bioproject,
            draft_biosample,
            draft_scaffolds,
            _draft_gc,
        ) = bad_s[0]

        strict_count += 1
        if sp_tid is not None:
            strict_sp.add(sp_tid)
        if gen_tid is not None:
            strict_gen.add(gen_tid)

        dom_name = sci_name.get(dom_tid, "") if dom_tid is not None else ""
        if dom_name != target_domain:
            continue

        length_ratio = (draft_bp / gt_bp) if gt_bp > 0 else 0.0
        passes_parity = ratio_min <= length_ratio <= ratio_max

        infra_clean = clean_id(infra_name)
        iso_clean = clean_id(isolate_val)
        has_concrete_isolate = bool(infra_clean) or bool(iso_clean)
        is_metagenome_derived = "metagenome" in (excl_refseq or "").lower()
        passes_concrete = has_concrete_isolate and (not is_metagenome_derived)

        # Combine GT & draft exclusion keys (dropping empty / "na")
        bp_keys = {k for k in (gt_bp_proj, draft_bioproject) if k}
        bs_keys = {k for k in (gt_bs, draft_biosample) if k}

        # Metadata-clean same-species HQ pool (exp-01)
        clean_pool = 0
        if sp_tid is not None and sp_tid in hq_total_by_sp:
            excl_sp: set[int] = set()
            excl_sp |= hq_by_base[sp_tid].get(base_acc, set())
            if paired_asm:
                excl_sp |= hq_by_paired[sp_tid].get(paired_asm, set())
            for bpk in bp_keys:
                excl_sp |= hq_by_bp[sp_tid].get(bpk, set())
            for bsk in bs_keys:
                excl_sp |= hq_by_bs[sp_tid].get(bsk, set())
            clean_pool = hq_total_by_sp[sp_tid] - len(excl_sp)

        # Metadata-clean same-genus different-species HQ pools (exp-02) via subtraction
        exp02_named_pool = 0
        exp02_all_pool = 0
        diff_named_sp_count = 0
        if gen_tid is not None and gen_tid in gen_hq_total:
            target_sp_key = sp_tid if sp_tid is not None else -1
            target_sp_count_in_gen = gen_sp_count[gen_tid].get(target_sp_key, 0)
            target_is_named = (
                sp_is_named(sp_tid) if (sp_tid is not None and exclude_sp_unclassified) else (sp_tid is not None)
            )
            target_named_count = target_sp_count_in_gen if target_is_named else 0

            excl_gen_entries: dict[int, tuple[int, bool]] = {}
            for e_id, e_sp, e_named in gen_by_base[gen_tid].get(base_acc, ()):
                excl_gen_entries[e_id] = (e_sp, e_named)
            if paired_asm:
                for e_id, e_sp, e_named in gen_by_paired[gen_tid].get(paired_asm, ()):
                    excl_gen_entries[e_id] = (e_sp, e_named)
            for bpk in bp_keys:
                for e_id, e_sp, e_named in gen_by_bp[gen_tid].get(bpk, ()):
                    excl_gen_entries[e_id] = (e_sp, e_named)
            for bsk in bs_keys:
                for e_id, e_sp, e_named in gen_by_bs[gen_tid].get(bsk, ()):
                    excl_gen_entries[e_id] = (e_sp, e_named)

            excl_diff_all = 0
            excl_diff_named = 0
            excl_by_diff_sp: Counter[int] = Counter()
            for _e_id, (e_sp, e_named) in excl_gen_entries.items():
                if e_sp != target_sp_key:
                    excl_diff_all += 1
                    if e_named:
                        excl_diff_named += 1
                        excl_by_diff_sp[e_sp] += 1

            exp02_all_pool = gen_hq_total[gen_tid] - target_sp_count_in_gen - excl_diff_all
            exp02_named_pool = gen_named_total[gen_tid] - target_named_count - excl_diff_named

            for other_sp, cnt in gen_sp_count[gen_tid].items():
                if other_sp == target_sp_key or other_sp < 0:
                    continue
                is_nm = sp_is_named(other_sp) if exclude_sp_unclassified else True
                if is_nm and (cnt - excl_by_diff_sp.get(other_sp, 0)) > 0:
                    diff_named_sp_count += 1

        phylum, class_name, _order_name, family_name = resolve_higher_lineage(gen_tid)
        passes_exp01 = clean_pool >= min_pool
        passes_exp02 = exp02_named_pool >= min_exp02_pool
        in_dual = passes_parity and passes_concrete and passes_exp01 and passes_exp02 and bool(gen_tid) and bool(class_name)

        bacterial_rows.append(
            {
                "base_accession": base_acc,
                "draft_accession": draft_acc,
                "gt_accession": gt_acc,
                "draft_version": draft_ver,
                "gt_version": gt_ver,
                "draft_assembly_status": draft_status,
                "draft_assembly_level": draft_lvl,
                "gt_assembly_level": gt_lvl,
                "draft_contigs": draft_ctg,
                "draft_scaffolds": draft_scaffolds if draft_scaffolds >= 1 else "",
                "gt_contigs": gt_ctg,
                "draft_bp": draft_bp,
                "gt_bp": gt_bp,
                "gt_gc_percent": gt_gc_pct if gt_gc_pct != "na" else "",
                "length_ratio": f"{length_ratio:.6f}",
                "passes_length_parity": "true" if passes_parity else "false",
                "passes_concrete_isolate": "true" if passes_concrete else "false",
                "has_strain_or_isolate": "true" if has_concrete_isolate else "false",
                "is_metagenome_derived": "true" if is_metagenome_derived else "false",
                "passes_exp01_pool": "true" if passes_exp01 else "false",
                "passes_exp02_named_pool": "true" if passes_exp02 else "false",
                "in_dual_eligible_66": "true" if in_dual else "false",
                "in_selected_13": "false",
                "is_legacy_10": "true" if base_acc in legacy_bases else "false",
                "taxid": tid_remapped,
                "raw_gt_taxid": gt_raw_tid,
                "organism_name": org_name,
                "infraspecific_name": infra_name if infra_clean else "",
                "isolate": isolate_val if iso_clean else "",
                "phylum": phylum,
                "class_name": class_name,
                "family": family_name,
                "species_taxid": sp_tid if sp_tid is not None else "",
                "species_name": sci_name.get(sp_tid, "") if sp_tid is not None else "",
                "genus_taxid": gen_tid if gen_tid is not None else "",
                "genus_name": sci_name.get(gen_tid, "") if gen_tid is not None else "",
                "rank": tid_rank,
                "rank_category": rank_cat,
                "draft_release_date": draft_rel_date,
                "gt_seq_rel_date": gt_seq_rel_date,
                "bioproject": gt_bp_proj,
                "draft_bioproject": draft_bioproject,
                "biosample": gt_bs,
                "draft_biosample": draft_biosample,
                "gbrs_paired_asm": paired_asm,
                "clean_same_species_hq_pool": clean_pool,
                "clean_same_genus_diff_named_species_hq_pool": exp02_named_pool,
                "clean_same_genus_diff_all_species_hq_pool": exp02_all_pool,
                "diff_named_species_count": diff_named_sp_count,
            }
        )

    bacterial_rows.sort(key=lambda r: (r["phylum"], r["class_name"], r["genus_name"], r["species_name"], r["base_accession"]))

    # Subset stats for funnel
    def subset_stats(rows_sub: list[dict[str, Any]]) -> tuple[int, int, int, int, int]:
        sp = {r["species_taxid"] for r in rows_sub if r["species_taxid"] != ""}
        gen = {r["genus_taxid"] for r in rows_sub if r["genus_taxid"] != ""}
        cls = {r["class_name"] for r in rows_sub if r["class_name"]}
        phy = {r["phylum"] for r in rows_sub if r["phylum"]}
        return len(rows_sub), len(sp), len(gen), len(cls), len(phy)

    bact_all = bacterial_rows
    bact_parity = [r for r in bacterial_rows if r["passes_length_parity"] == "true"]
    bact_parity_excl = [r for r in bacterial_rows if r["passes_length_parity"] == "false"]
    bact_concrete = [r for r in bact_parity if r["passes_concrete_isolate"] == "true"]
    bact_cmp_not_sp = [r for r in bact_parity if r["rank"] != "species"]
    bact_cmp_infra = [r for r in bact_parity if r["rank_category"] == "infraspecies"]
    bact_exp01 = [r for r in bact_concrete if r["passes_exp01_pool"] == "true"]
    bact_dual = [r for r in bacterial_rows if r["in_dual_eligible_66"] == "true"]

    # Build deterministic 1-genus-per-class selection & fallback queue
    def pair_sort_key(r: dict[str, Any], median_ctg: float) -> tuple[float, float, str]:
        return (abs(int(r["draft_contigs"]) - median_ctg), abs(float(r["length_ratio"]) - 1.0), r["base_accession"])

    def species_stats_and_sorted(sp_rows: list[dict[str, Any]]) -> tuple[list[dict[str, Any]], float, float, float, float]:
        ctgs = [int(r["draft_contigs"]) for r in sp_rows]
        med = float(np.median(ctgs))
        q1 = float(np.percentile(ctgs, 25))
        q3 = float(np.percentile(ctgs, 75))
        iqr = q3 - q1
        ordered = sorted(sp_rows, key=lambda r: pair_sort_key(r, med))
        return ordered, med, q1, q3, iqr

    by_class_genus_sp: dict[str, dict[str, dict[str, list[dict[str, Any]]]]] = defaultdict(
        lambda: defaultdict(lambda: defaultdict(list))
    )
    for r in bact_dual:
        by_class_genus_sp[r["class_name"]][r["genus_name"]][r["species_name"]].append(r)

    dual_genera_rows: list[dict[str, Any]] = []
    selected_13_rows: list[dict[str, Any]] = []
    fallback_rows: list[dict[str, Any]] = []
    selected_bases: set[str] = set()

    for cls_name in sorted(by_class_genus_sp):
        genera_map = by_class_genus_sp[cls_name]
        # Rank genera within class by (-min(max_exp01, max_exp02_named), -max_exp01, genus_name)
        genus_info: list[tuple[tuple[int, int, str], str, dict[str, Any], list[tuple[tuple[int, int, str], str, list[dict[str, Any]]]]]] = []
        for g_name, sp_map in genera_map.items():
            all_g_rows = [r for s_rows in sp_map.values() for r in s_rows]
            max_01 = max(int(r["clean_same_species_hq_pool"]) for r in all_g_rows)
            max_02 = max(int(r["clean_same_genus_diff_named_species_hq_pool"]) for r in all_g_rows)
            max_02_all = max(int(r["clean_same_genus_diff_all_species_hq_pool"]) for r in all_g_rows)
            max_diff_sp = max(int(r["diff_named_species_count"]) for r in all_g_rows)
            g_key = (-min(max_01, max_02), -max_01, g_name)

            sp_ranked = []
            for s_name, s_rows in sp_map.items():
                s_01 = max(int(r["clean_same_species_hq_pool"]) for r in s_rows)
                s_02 = max(int(r["clean_same_genus_diff_named_species_hq_pool"]) for r in s_rows)
                s_key = (-min(s_01, s_02), -s_01, s_name)
                sp_ranked.append((s_key, s_name, s_rows))
            sp_ranked.sort(key=lambda t: t[0])

            rep_s_rows = sp_ranked[0][2]
            rep_ordered, rep_med, rep_q1, rep_q3, rep_iqr = species_stats_and_sorted(rep_s_rows)
            rep_pair = rep_ordered[0]

            g_meta = {
                "phylum": rep_pair["phylum"],
                "class_name": cls_name,
                "family": rep_pair["family"],
                "genus": g_name,
                "genus_taxid": rep_pair["genus_taxid"],
                "n_dual_pairs": len(all_g_rows),
                "n_dual_species": len(sp_map),
                "diff_named_species_count": max_diff_sp,
                "max_exp01_pool": max_01,
                "max_exp02_named_pool": max_02,
                "max_exp02_all_pool": max_02_all,
                "bottleneck_pool": min(max_01, max_02),
                "rep_species": rep_pair["species_name"],
                "rep_base_accession": rep_pair["base_accession"],
                "rep_draft_accession": rep_pair["draft_accession"],
                "rep_gt_accession": rep_pair["gt_accession"],
                "rep_draft_contigs": rep_pair["draft_contigs"],
                "rep_gt_bp": rep_pair["gt_bp"],
                "rep_gt_gc_percent": rep_pair["gt_gc_percent"],
                "rep_species_n_candidates": len(rep_s_rows),
                "rep_species_median_draft_contigs": f"{rep_med:.1f}",
                "rep_species_iqr_range": f"{rep_q1:.1f}-{rep_q3:.1f}",
                "rep_species_iqr": f"{rep_iqr:.1f}",
                "rep_pair": rep_pair,
            }
            genus_info.append((g_key, g_name, g_meta, sp_ranked))

        genus_info.sort(key=lambda t: t[0])

        for g_rank, (_gk, g_name, g_meta, _sp_ranked) in enumerate(genus_info, start=1):
            row_g = {k: v for k, v in g_meta.items() if k != "rep_pair"}
            row_g["class_rank"] = g_rank
            row_g["selected_for_cohort"] = "true" if g_rank == 1 else "false"
            dual_genera_rows.append(row_g)

        # Build fallback queue (top N): selected species -> other species in selected genus -> next genera
        queue: list[tuple[dict[str, Any], int, float, float, float, float]] = []
        for _gk, _gn, _gm, sp_ranked in genus_info:
            for _sk, _sn, s_rows in sp_ranked:
                ordered, med, q1, q3, iqr = species_stats_and_sorted(s_rows)
                for p_row in ordered:
                    queue.append((p_row, len(s_rows), med, q1, q3, iqr))
                    if len(queue) >= fallback_top_n:
                        break
                if len(queue) >= fallback_top_n:
                    break
            if len(queue) >= fallback_top_n:
                break

        for fb_rank, (p_row, sp_n, med, q1, q3, iqr) in enumerate(queue, start=1):
            fb_rec = {
                "class_name": cls_name,
                "phylum": p_row["phylum"],
                "family": p_row["family"],
                "fallback_rank": fb_rank,
                "genus": p_row["genus_name"],
                "species_name": p_row["species_name"],
                "base_accession": p_row["base_accession"],
                "draft_accession": p_row["draft_accession"],
                "gt_accession": p_row["gt_accession"],
                "draft_assembly_status": p_row["draft_assembly_status"],
                "draft_assembly_level": p_row["draft_assembly_level"],
                "gt_assembly_level": p_row["gt_assembly_level"],
                "draft_contigs": p_row["draft_contigs"],
                "draft_scaffolds": p_row["draft_scaffolds"],
                "gt_contigs": p_row["gt_contigs"],
                "draft_bp": p_row["draft_bp"],
                "gt_bp": p_row["gt_bp"],
                "gt_gc_percent": p_row["gt_gc_percent"],
                "length_ratio": p_row["length_ratio"],
                "rank": p_row["rank"],
                "clean_same_species_hq_pool": p_row["clean_same_species_hq_pool"],
                "clean_same_genus_diff_named_species_hq_pool": p_row["clean_same_genus_diff_named_species_hq_pool"],
                "diff_named_species_count": p_row["diff_named_species_count"],
                "species_n_candidates": sp_n,
                "species_median_draft_contigs": f"{med:.1f}",
                "species_iqr_range": f"{q1:.1f}-{q3:.1f}",
                "species_iqr_draft_contigs": f"{iqr:.1f}",
                "is_legacy_10": p_row["is_legacy_10"],
            }
            fallback_rows.append(fb_rec)
            if fb_rank == 1:
                selected_bases.add(p_row["base_accession"])
                selected_13_rows.append(dict(fb_rec))

    # Update in_selected_13 flag
    for r in bacterial_rows:
        r["in_selected_13"] = "true" if r["base_accession"] in selected_bases else "false"

    dual_genera_rows.sort(key=lambda r: (r["phylum"], r["class_name"], int(r["class_rank"]), r["genus"]))
    selected_13_rows.sort(key=lambda r: (r["phylum"], r["class_name"], r["genus"]))

    # TaxID rank & submission-year policy audit on step-07 (bacterial + strict + length parity)
    audit_ranks = ["species", "strain", "subspecies", "no rank"]
    audit_rows: list[dict[str, Any]] = []
    for label in audit_ranks + ["all"]:
        sub = bact_parity if label == "all" else [r for r in bact_parity if r["rank"] == label]
        n_sub = len(sub)
        n_iso = sum(1 for r in sub if r["has_strain_or_isolate"] == "true")
        draft_years = [y for r in sub if (y := extract_year(r["draft_release_date"])) is not None]
        gt_years = [y for r in sub if (y := extract_year(r["gt_seq_rel_date"])) is not None]
        n_le2014 = sum(1 for y in draft_years if y <= 2014)
        n_dual_sub = sum(1 for r in sub if r["in_dual_eligible_66"] == "true")
        audit_rows.append(
            {
                "taxid_rank": label,
                "n_pairs": n_sub,
                "pct_with_strain_or_isolate": f"{(100.0 * n_iso / n_sub):.2f}" if n_sub else "0.00",
                "median_draft_release_year": f"{float(np.median(draft_years)):.0f}" if draft_years else "",
                "pct_drafts_le_2014": f"{(100.0 * n_le2014 / len(draft_years)):.2f}" if draft_years else "0.00",
                "median_gt_seq_rel_year": f"{float(np.median(gt_years)):.0f}" if gt_years else "",
                "n_dual_eligible": n_dual_sub,
            }
        )

    # Check plasmid-swap artifact note
    plasmid_note = ""
    for r in bact_parity_excl:
        if r["base_accession"] == "GCA_964259535":
            plasmid_note = (
                f"GCA_964259535 ({r['draft_bp']:,} bp -> {r['gt_bp']:,} bp, "
                f"ratio={float(r['length_ratio']):.2f})"
            )
            break

    n_bact, sp_bact, gen_bact, cls_bact, phy_bact = subset_stats(bact_all)
    n_par, sp_par, gen_par, cls_par, phy_par = subset_stats(bact_parity)
    n_con, sp_con, gen_con, cls_con, phy_con = subset_stats(bact_concrete)
    n_cns, sp_cns, gen_cns, cls_cns, phy_cns = subset_stats(bact_cmp_not_sp)
    n_cif, sp_cif, gen_cif, cls_cif, phy_cif = subset_stats(bact_cmp_infra)
    n_e01, sp_e01, gen_e01, cls_e01, phy_e01 = subset_stats(bact_exp01)
    n_dual, sp_dual, gen_dual, cls_dual, phy_dual = subset_stats(bact_dual)
    sel_pair_rows = [r for r in bacterial_rows if r["in_selected_13"] == "true"]
    n_s13, sp_s13, gen_s13, cls_s13, phy_s13 = subset_stats(sel_pair_rows)

    def pct(num: int, den: int) -> str:
        return f"{(100.0 * num / den):.2f}" if den > 0 else "0.00"

    delta_latex_strict = latex_count - strict_count
    delta_detail = ", ".join(f"{k}={v:,}" for k, v in sorted(latex_vs_strict_delta_reasons.items()))

    funnel_rows = [
        {
            "step_id": "01_all_genbank_latest",
            "step_label": "All GenBank latest assemblies",
            "record_count": total_records,
            "unique_species": len(all_species_set),
            "unique_genera": "",
            "unique_classes": "",
            "unique_phyla": "",
            "pct_of_previous": "100.00",
            "notes": "assembly_summary_genbank.txt snapshot; version_status==latest for all records",
        },
        {
            "step_id": "02_hq_latest_universe",
            "step_label": "HQ latest reference universe (Quality=good)",
            "record_count": hq_total_count,
            "unique_species": len(hq_species_set),
            "unique_genera": len(hq_genus_set),
            "unique_classes": "",
            "unique_phyla": "",
            "pct_of_previous": pct(hq_total_count, total_records),
            "notes": f"Complete Genome|Chromosome AND 1<=contigs<={max_good_contigs} (reference pool universe)",
        },
        {
            "step_id": "03_multi_version_lineages",
            "step_label": "Multi-version assembly prefixes (v>=2)",
            "record_count": len(latest_multi_ver),
            "unique_species": len(multi_sp),
            "unique_genera": len(multi_gen),
            "unique_classes": "",
            "unique_phyla": "",
            "pct_of_previous": pct(len(latest_multi_ver), total_records),
            "notes": f"{jsonl_total:,} version records in output_summary.jsonl; 100% prefix overlap",
        },
        {
            "step_id": "04_multi_version_latest_good",
            "step_label": "Multi-version lineages with good latest (GT)",
            "record_count": mv_good_count,
            "unique_species": len(mv_good_sp),
            "unique_genera": len(mv_good_gen),
            "unique_classes": "",
            "unique_phyla": "",
            "pct_of_previous": pct(mv_good_count, len(latest_multi_ver)),
            "notes": f"Latest version satisfies Complete Genome|Chromosome AND 1<=contigs<={max_good_contigs}",
        },
        {
            "step_id": "05_contrasting_pairs_strict",
            "step_label": "Strict fragmented-draft pairs (primary Rule 1)",
            "record_count": strict_count,
            "unique_species": len(strict_sp),
            "unique_genera": len(strict_gen),
            "unique_classes": "",
            "unique_phyla": "",
            "pct_of_previous": pct(strict_count, mv_good_count),
            "notes": f"Earliest earlier version with Contig|Scaffold AND contigs>={min_bad_contigs} AND scaffolds>={min_bad_scaffolds} -> good latest",
        },
        {
            "step_id": "05c_contrasting_pairs_latex",
            "step_label": "Comparison: formal LaTeX Quality rule",
            "record_count": latex_count,
            "unique_species": len(latex_sp),
            "unique_genera": len(latex_gen),
            "unique_classes": "",
            "unique_phyla": "",
            "pct_of_previous": pct(latex_count, mv_good_count),
            "notes": f"Contig|Scaffold OR contigs>={min_bad_contigs}; delta vs strict={delta_latex_strict:,} ({delta_detail})",
        },
        {
            "step_id": "06_domain_bacteria",
            "step_label": "Domain == Bacteria (GT TaxID anchored)",
            "record_count": n_bact,
            "unique_species": sp_bact,
            "unique_genera": gen_bact,
            "unique_classes": cls_bact,
            "unique_phyla": phy_bact,
            "pct_of_previous": pct(n_bact, strict_count),
            "notes": "Retired TaxIDs remapped via merged.dmp; taxonomy resolved on latest (GT) TaxID",
        },
        {
            "step_id": "07_length_parity_qc",
            "step_label": f"Length-parity QC ({ratio_min:.2f} <= draft/gt <= {ratio_max:.2f})",
            "record_count": n_par,
            "unique_species": sp_par,
            "unique_genera": gen_par,
            "unique_classes": cls_par,
            "unique_phyla": phy_par,
            "pct_of_previous": pct(n_par, n_bact),
            "notes": f"Excluded {len(bact_parity_excl):,} artifact/mismatch pairs"
            + (f"; incl. plasmid-swap {plasmid_note}" if plasmid_note else ""),
        },
        {
            "step_id": "08_concrete_isolate_non_mag",
            "step_label": "Concrete isolate metadata & non-metagenome (all ranks)",
            "record_count": n_con,
            "unique_species": sp_con,
            "unique_genera": gen_con,
            "unique_classes": cls_con,
            "unique_phyla": phy_con,
            "pct_of_previous": pct(n_con, n_par),
            "notes": "infraspecific_name!='na' OR isolate!='na'; excluded_from_refseq without 'metagenome'",
        },
        {
            "step_id": "08c1_cmp_rank_not_species",
            "step_label": "Comparison: legacy rank != species filter",
            "record_count": n_cns,
            "unique_species": sp_cns,
            "unique_genera": gen_cns,
            "unique_classes": cls_cns,
            "unique_phyla": phy_cns,
            "pct_of_previous": pct(n_cns, n_par),
            "notes": "Diagnostic only (drops post-2014 species-rank isolate submissions)",
        },
        {
            "step_id": "08c2_cmp_rank_infraspecies",
            "step_label": "Comparison: legacy rank <= strain (infraspecies)",
            "record_count": n_cif,
            "unique_species": sp_cif,
            "unique_genera": gen_cif,
            "unique_classes": cls_cif,
            "unique_phyla": phy_cif,
            "pct_of_previous": pct(n_cif, n_par),
            "notes": "Diagnostic only (strain, subspecies, no rank below species, etc.)",
        },
        {
            "step_id": "09_exp01_same_species_pool_ge20",
            "step_label": f"exp-01 clean same-species HQ pool >= {min_pool}",
            "record_count": n_e01,
            "unique_species": sp_e01,
            "unique_genera": gen_e01,
            "unique_classes": cls_e01,
            "unique_phyla": phy_e01,
            "pct_of_previous": pct(n_e01, n_con),
            "notes": "Excludes target prefix, gbrs_paired_asm, draft+GT bioprojects and biosamples",
        },
        {
            "step_id": "10_exp02_dual_eligible",
            "step_label": f"Dual-eligible: exp-02 diff named-species pool >= {min_exp02_pool}",
            "record_count": n_dual,
            "unique_species": sp_dual,
            "unique_genera": gen_dual,
            "unique_classes": cls_dual,
            "unique_phyla": phy_dual,
            "pct_of_previous": pct(n_dual, n_e01),
            "notes": (
                "Same genus, different named species (excl. sp./spp./uncultured/unclassified/metagenome); "
                f"protocol yields {gen_dual} genera / {cls_dual} Classes / {phy_dual} Phyla"
            ),
        },
        {
            "step_id": "11_eligible_bacterial_classes",
            "step_label": "Eligible bacterial Classes (1 genus per Class)",
            "record_count": cls_dual,
            "unique_species": sp_dual,
            "unique_genera": gen_dual,
            "unique_classes": cls_dual,
            "unique_phyla": phy_dual,
            "pct_of_previous": pct(cls_dual, gen_dual),
            "notes": (
                "Mycoplasmatota blank class mapped explicitly to Mollicutes; "
                f"protocol yields {gen_dual} genera / {cls_dual} Classes / {phy_dual} Phyla"
            ),
        },
        {
            "step_id": "12_selected_13_cohort",
            "step_label": "Selected 13-Class unified benchmark cohort",
            "record_count": n_s13,
            "unique_species": sp_s13,
            "unique_genera": gen_s13,
            "unique_classes": cls_s13,
            "unique_phyla": phy_s13,
            "pct_of_previous": pct(n_s13, cls_dual),
            "notes": "Top genus by min(max_exp01, max_exp02_named); median draft_contigs pair per species",
        },
    ]

    # Write filtering_funnel.tsv
    funnel_path = out_dir / "filtering_funnel.tsv"
    funnel_fields = [
        "step_id",
        "step_label",
        "record_count",
        "unique_species",
        "unique_genera",
        "unique_classes",
        "unique_phyla",
        "pct_of_previous",
        "notes",
    ]
    with funnel_path.open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=funnel_fields, delimiter="\t")
        w.writeheader()
        w.writerows(funnel_rows)

    # Write bacterial_contrasting_pairs.tsv
    bact_path = out_dir / "bacterial_contrasting_pairs.tsv"
    bact_fields = list(bacterial_rows[0].keys()) if bacterial_rows else []
    with bact_path.open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=bact_fields, delimiter="\t")
        w.writeheader()
        w.writerows(bacterial_rows)

    # Write dual_eligible_genera.tsv
    dual_gen_path = out_dir / "dual_eligible_genera.tsv"
    dual_gen_fields = list(dual_genera_rows[0].keys()) if dual_genera_rows else []
    with dual_gen_path.open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=dual_gen_fields, delimiter="\t")
        w.writeheader()
        w.writerows(dual_genera_rows)

    # Write selected_13_targets.tsv
    sel_path = out_dir / "selected_13_targets.tsv"
    sel_fields = list(selected_13_rows[0].keys()) if selected_13_rows else []
    with sel_path.open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=sel_fields, delimiter="\t")
        w.writeheader()
        w.writerows(selected_13_rows)

    # Write class_fallback_candidates.tsv
    fb_path = out_dir / "class_fallback_candidates.tsv"
    fb_fields = list(fallback_rows[0].keys()) if fallback_rows else []
    with fb_path.open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=fb_fields, delimiter="\t")
        w.writeheader()
        w.writerows(fallback_rows)

    # Write taxid_rank_policy_audit.tsv
    audit_path = out_dir / "taxid_rank_policy_audit.tsv"
    audit_fields = list(audit_rows[0].keys())
    with audit_path.open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=audit_fields, delimiter="\t")
        w.writeheader()
        w.writerows(audit_rows)

    # Remove stale legacy/intermediate target TSVs if present
    for stale in ("selected_10_targets.tsv", "verified_10_targets.tsv", "selected_14_targets.tsv", "verified_14_targets.tsv"):
        sp_stale = out_dir / stale
        if sp_stale.exists():
            sp_stale.unlink()
            logger.info("Removed stale file %s", sp_stale)

    # Write genbank_eda_summary.json
    groups_summary = {}
    for grp, cnt in grp_records.most_common():
        groups_summary[grp] = {
            "records": cnt,
            "unique_taxids": len(grp_taxids[grp]),
            "unique_species_taxids": len(grp_species[grp]),
            "hq_records": grp_hq[grp],
            "multi_version_records": grp_multi_ver[grp],
        }

    rank_counts_parity = Counter(r["rank"] for r in bact_parity)
    eda_payload = {
        "snapshot_totals": {
            "total_records": total_records,
            "unique_species_taxids": len(all_species_set),
            "hq_latest_records": hq_total_count,
            "hq_unique_species": len(hq_species_set),
            "hq_unique_genera": len(hq_genus_set),
            "multi_version_prefixes": len(latest_multi_ver),
            "jsonl_total_records": jsonl_total,
        },
        "version_status_counts": dict(ver_status_counts.most_common()),
        "version_number_counts": {str(k): v for k, v in sorted(ver_num_counts.items())},
        "assembly_level_counts": dict(asm_level_counts.most_common()),
        "quality_2x2_all": dict(sorted(quality_2x2_all.items())),
        "jsonl_status_counts": dict(jsonl_status_counts.most_common()),
        "jsonl_version_number_counts": {str(k): v for k, v in sorted(jsonl_ver_counts.items())},
        "groups": groups_summary,
        "contig_distributions": {
            "all": summarize_contig_counter(ctg_all),
            "bacteria": summarize_contig_counter(ctg_bacteria),
            "by_assembly_level": {
                lvl: summarize_contig_counter(cnt) for lvl, cnt in sorted(ctg_by_level.items())
            },
        },
        "pair_discovery_highlights": {
            "strict_contrasting_pairs": strict_count,
            "latex_contrasting_pairs": latex_count,
            "legacy_strict_contrasting_pairs": strict_count,
            "latex_vs_strict_delta": delta_latex_strict,
            "latex_vs_strict_delta_reasons": dict(latex_vs_strict_delta_reasons),
            "bacterial_contrasting_pairs": n_bact,
            "bacterial_length_parity_passed": n_par,
            "bacterial_length_parity_excluded": len(bact_parity_excl),
            "bacterial_concrete_isolate_passed": n_con,
            "exp01_pool_ge20_pairs": n_e01,
            "dual_eligible_pairs": n_dual,
            "dual_eligible_genera": gen_dual,
            "dual_eligible_classes": cls_dual,
            "dual_eligible_phyla": phy_dual,
            "selected_cohort_classes": cls_s13,
            "selected_cohort_phyla": phy_s13,
            "parity_rank_counts": dict(rank_counts_parity.most_common()),
        },
    }
    eda_path = out_dir / "genbank_eda_summary.json"
    eda_path.write_text(json.dumps(eda_payload, indent=2) + "\n")

    # Write provenance.json (config-relative paths for portability)
    tax_files = ["nodes.dmp", "names.dmp", "rankedlineage.dmp", "division.dmp", "merged.dmp"]
    inputs_prov: dict[str, Any] = {
        "assembly_summary": {"path": str(summary_path), **file_stat_info(summary_path)},
        "version_history_jsonl": {"path": str(jsonl_path), **file_stat_info(jsonl_path)},
        "taxonomy": {
            tf: {"path": str(tax_dir / tf), **file_stat_info(tax_dir / tf)}
            for tf in tax_files
            if (tax_dir / tf).is_file()
        },
    }
    outputs_prov: dict[str, Any] = {}
    for p in (eda_path, funnel_path, bact_path, dual_gen_path, sel_path, fb_path, audit_path):
        outputs_prov[p.name] = {"path": str(p), **file_stat_info(p), "sha256": sha256_file(p)}

    provenance = {
        "generated_utc": dt.datetime.now(dt.timezone.utc).isoformat(),
        "git_commit": get_git_commit(),
        "python_version": sys.version.split()[0],
        "config": {"path": str(cfg_path), **file_stat_info(cfg_path), "sha256": sha256_file(cfg_path)},
        "inputs": inputs_prov,
        "outputs": outputs_prov,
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

    prov_path = out_dir / "provenance.json"
    prov_text = json.dumps(provenance, indent=2) + "\n"
    if _has_absolute_host_path(provenance):
        raise RuntimeError("Refusing to write provenance.json containing an absolute host path!")
    prov_path.write_text(prov_text)

    logger.info(
        "Wrote outputs | strict=%d | bact=%d | parity=%d | concrete=%d | exp01=%d | dual=%d pairs (%d genera, %d classes, %d phyla) | selected=%d",
        strict_count,
        n_bact,
        n_par,
        n_con,
        n_e01,
        n_dual,
        gen_dual,
        cls_dual,
        phy_dual,
        n_s13,
    )
    logger.info("Done.")


if __name__ == "__main__":
    main()
