import csv
from pathlib import Path

configfile: "config/02_refs.yaml"

RESULTS_DIR = Path(config["outputs"]["results_dir"])
LOGS_DIR = Path(config["outputs"]["logs_dir"])
VERIFIED_TARGETS = Path(config["inputs"]["verified_targets"])
GT_DIR = Path(config["inputs"]["gt_dir"])

with VERIFIED_TARGETS.open(newline="") as fh:
    _target_rows = list(csv.DictReader(fh, delimiter="\t"))

TARGETS = [r["base_accession"] for r in _target_rows]
GT_FASTAS = [str(GT_DIR / f"{r['gt_accession']}.fna") for r in _target_rows]

META_SUMMARY = str(RESULTS_DIR / "metadata_screening_summary.tsv")
CANDIDATE_QUEUES = expand(str(RESULTS_DIR / "per_target/{target}_candidate_queue.tsv"), target=TARGETS)
EVAL_LOGS = expand(str(RESULTS_DIR / "per_target/{target}_evaluated_candidates.tsv"), target=TARGETS)
MANIFEST_TSV = str(RESULTS_DIR / "reference_panel_manifest.tsv")
AUDIT_TSV = str(RESULTS_DIR / "panel_audit_summary.tsv")
PROVENANCE_JSON = str(RESULTS_DIR / "provenance.json")

CACHE_FLAG = f'--cache-dir "{config["cache_dir"]}"' if config.get("cache_dir") else ""


rule all:
    input:
        META_SUMMARY,
        CANDIDATE_QUEUES,
        EVAL_LOGS,
        MANIFEST_TSV,
        AUDIT_TSV,
        PROVENANCE_JSON,


rule sample_same_species_pools:
    input:
        verified=str(VERIFIED_TARGETS),
        pairs=config["inputs"]["contrasting_pairs"],
        assembly_summary=config["inputs"]["assembly_summary"],
        cfg="config/02_refs.yaml",
    output:
        summary=META_SUMMARY,
        queues=CANDIDATE_QUEUES,
    log:
        str(LOGS_DIR / "sample_same_species_pools.log"),
    shell:
        """
        python3 scripts/02_reference_selection/sample_same_species_pools.py \
            --config {input.cfg} \
            --log {log}
        """


rule fetch_and_audit_panels:
    input:
        summary=META_SUMMARY,
        queues=CANDIDATE_QUEUES,
        verified=str(VERIFIED_TARGETS),
        gt_fastas=GT_FASTAS,
        cfg="config/02_refs.yaml",
    output:
        evals=EVAL_LOGS,
        manifest=MANIFEST_TSV,
        audit=AUDIT_TSV,
        provenance=PROVENANCE_JSON,
    log:
        str(LOGS_DIR / "fetch_and_audit_panels.log"),
    params:
        cache_flag=CACHE_FLAG,
    threads: int(config["runtime"]["skani_threads"])
    resources:
        ncbi_dl=1,
    shell:
        """
        python3 scripts/02_reference_selection/fetch_and_audit_panels.py \
            --config {input.cfg} \
            --threads {threads} \
            {params.cache_flag} \
            --log {log}
        """
