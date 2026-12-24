#!/usr/bin/env bash
set -euo pipefail

# Portable udocker launcher for RefScaff-Bench Exp 01 (core-framework v1.0.1)
# Supports: --smoke | --dry-run | --production | --unlock
# Zero hardcoded host paths; resolves workspace paths dynamically from REPO_DIR.

REPO_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"

MODE=""
CORES=8
DO_UNLOCK=0
USE_SYSTEMD=1

CORE_IMAGE="${CORE_IMAGE:-ghcr.io/refscaff-bench/core-framework:1.0.1}"
CORE_CONTAINER="${CORE_CONTAINER:-refscaff-core-v1-0-1}"

usage() {
    cat <<EOF
Usage: $(basename "$0") [MODE] [OPTIONS]

Modes (choose one, or pass --unlock standalone):
  --smoke          Run 1-genus (GCA_009156025, REF_01 + REF_05 = 6 jobs) smoke test
  --dry-run        Validate full 195-job production config & Snakemake DAG in udocker
  --production     Execute full 13-genus x 5-tier (195-job) production benchmark

Options:
  --cores <N>      Total CPU cores passed to Snakemake (default: 8)
  --unlock         Unlock Snakemake workdir before running (or standalone to unlock & exit)
  --no-systemd     Disable systemd-run --user --scope memory/nice wrapper
  -h, --help       Show this help message

Environment Overrides:
  UDOCKER_DIR      udocker storage directory (default: <repo>/logs/03_scaffolding/.udocker)
  TMPDIR           Temporary work directory (default: <repo>/logs/03_scaffolding/tmp)
  CORE_IMAGE       Container image tag (default: ghcr.io/refscaff-bench/core-framework:1.0.1)
  CORE_CONTAINER   Local udocker container name (default: refscaff-core-v1-0-1)
EOF
}

while [[ $# -gt 0 ]]; do
    case "$1" in
        --smoke)
            [[ -n "$MODE" ]] && { echo "ERROR: Multiple modes specified." >&2; exit 2; }
            MODE="smoke"
            shift
            ;;
        --dry-run)
            [[ -n "$MODE" ]] && { echo "ERROR: Multiple modes specified." >&2; exit 2; }
            MODE="dry-run"
            shift
            ;;
        --production)
            [[ -n "$MODE" ]] && { echo "ERROR: Multiple modes specified." >&2; exit 2; }
            MODE="production"
            shift
            ;;
        --cores)
            [[ $# -lt 2 ]] && { echo "ERROR: --cores requires an integer." >&2; exit 2; }
            CORES="$2"
            shift 2
            ;;
        --unlock)
            DO_UNLOCK=1
            shift
            ;;
        --no-systemd)
            USE_SYSTEMD=0
            shift
            ;;
        -h|--help)
            usage
            exit 0
            ;;
        *)
            echo "ERROR: Unknown argument: $1" >&2
            usage >&2
            exit 2
            ;;
    esac
done

if [[ -z "$MODE" && "$DO_UNLOCK" -eq 0 ]]; then
    echo "ERROR: Must specify one of --smoke, --dry-run, --production, or --unlock." >&2
    usage >&2
    exit 2
fi

if ! [[ "$CORES" =~ ^[0-9]+$ ]] || [[ "$CORES" -lt 1 ]]; then
    echo "ERROR: --cores must be a positive integer (got '$CORES')." >&2
    exit 2
fi

# Resolve repo-local defaults for UDOCKER_DIR and TMPDIR when unset
if [[ -z "${UDOCKER_DIR:-}" ]]; then
    UDOCKER_DIR="$REPO_DIR/logs/03_scaffolding/.udocker"
fi
export UDOCKER_DIR

if [[ -z "${TMPDIR:-}" || "${TMPDIR}" == "/tmp" ]]; then
    TMPDIR="$REPO_DIR/logs/03_scaffolding/tmp"
fi
export TMPDIR

# Discover udocker and python3 on PATH
if command -v udocker >/dev/null 2>&1; then
    UDOCKER_BIN="$(command -v udocker)"
else
    echo "ERROR: 'udocker' executable not found on PATH." >&2
    exit 127
fi

if command -v python3 >/dev/null 2>&1; then
    PYTHON_BIN="$(command -v python3)"
else
    echo "ERROR: 'python3' executable not found on PATH." >&2
    exit 127
fi

mkdir -p "$UDOCKER_DIR" "$TMPDIR" "$REPO_DIR/logs/03_scaffolding" "$REPO_DIR/results/03_scaffolding"
CONTAINER_TMP="$TMPDIR/refscaff_exp01_${MODE:-unlock}_$$"
mkdir -p "$CONTAINER_TMP"
cleanup_tmp() {
    rm -rf "$CONTAINER_TMP"
    if [[ "$MODE" == "dry-run" && -n "${DRYRUN_RESULTS_DIR:-}" && -d "${DRYRUN_RESULTS_DIR}" ]]; then
        rm -rf "${DRYRUN_RESULTS_DIR}"
    fi
}
trap cleanup_tmp EXIT

# Ensure container exists in UDOCKER_DIR
if ! "$UDOCKER_BIN" inspect "$CORE_CONTAINER" >/dev/null 2>&1; then
    echo "[exp-01] Container '$CORE_CONTAINER' not found in $UDOCKER_DIR; pulling/creating from $CORE_IMAGE..."
    if ! "$UDOCKER_BIN" images | awk '{print $1":"$2}' | grep -Fxq "$CORE_IMAGE"; then
        "$UDOCKER_BIN" pull "$CORE_IMAGE"
    fi
    "$UDOCKER_BIN" create --name="$CORE_CONTAINER" "$CORE_IMAGE"
fi

DATA_DIR="$REPO_DIR/data"
if [[ ! -d "$DATA_DIR" ]]; then
    echo "ERROR: Staged data directory missing: $DATA_DIR" >&2
    exit 1
fi

# Select mode-specific config and results directories
if [[ "$MODE" == "smoke" ]]; then
    "$PYTHON_BIN" "$REPO_DIR/scripts/03_scaffolding/generate_scaffolding_config.py" --smoke
    CONFIG_DIR="$REPO_DIR/logs/03_scaffolding/smoke_config"
    RESULTS_DIR="$REPO_DIR/logs/03_scaffolding/smoke_results"
    rm -rf "$RESULTS_DIR"
    mkdir -p "$RESULTS_DIR"
elif [[ "$MODE" == "dry-run" ]]; then
    if [[ ! -f "$REPO_DIR/config/03_scaffolding/config.yaml" || ! -f "$REPO_DIR/config/03_scaffolding/samples.tsv" ]]; then
        "$PYTHON_BIN" "$REPO_DIR/scripts/03_scaffolding/generate_scaffolding_config.py"
    fi
    CONFIG_DIR="$REPO_DIR/config/03_scaffolding"
    DRYRUN_RESULTS_DIR="$REPO_DIR/logs/03_scaffolding/dryrun_results_$$"
    RESULTS_DIR="$DRYRUN_RESULTS_DIR"
    mkdir -p "$RESULTS_DIR"
else
    if [[ ! -f "$REPO_DIR/config/03_scaffolding/config.yaml" || ! -f "$REPO_DIR/config/03_scaffolding/samples.tsv" ]]; then
        "$PYTHON_BIN" "$REPO_DIR/scripts/03_scaffolding/generate_scaffolding_config.py"
    fi
    CONFIG_DIR="$REPO_DIR/config/03_scaffolding"
    RESULTS_DIR="$REPO_DIR/results/03_scaffolding"
    mkdir -p "$RESULTS_DIR"
fi

echo "[exp-01] Mode           : ${MODE:-unlock-only}"
echo "[exp-01] Cores          : $CORES"
echo "[exp-01] UDOCKER_DIR    : $UDOCKER_DIR"
echo "[exp-01] TMPDIR         : $TMPDIR"
echo "[exp-01] Container      : $CORE_CONTAINER ($CORE_IMAGE)"
echo "[exp-01] Mount /config  : $CONFIG_DIR"
echo "[exp-01] Mount /data    : $DATA_DIR"
echo "[exp-01] Mount /results : $RESULTS_DIR"

COMMON_UDOCKER_ARGS=(
    -v "$CONFIG_DIR:/config"
    -v "$DATA_DIR:/data"
    -v "$RESULTS_DIR:/results"
    -v "$CONTAINER_TMP:/tmp"
    -e "JAVA_TOOL_OPTIONS=-Xmx8G"
    -e "TINI_SUBREAPER=true"
    -e "TMPDIR=/tmp"
    -e "REFSCFF_CONDA_PREFIX=/opt/snakemake_conda"
    -e "REFSCFF_TOOLS_DIR=/opt/refscaff-bench/tools"
)

if [[ "$DO_UNLOCK" -eq 1 ]]; then
    UNLOCK_CFG="/config/config.yaml"
    if [[ -f "$RESULTS_DIR/provenance/resolved_config.yaml" ]]; then
        UNLOCK_CFG="/results/provenance/resolved_config.yaml"
    fi
    mkdir -p "$RESULTS_DIR/work"
    echo "[exp-01] Unlocking Snakemake directory /results/work (config: $UNLOCK_CFG)..."
    "$UDOCKER_BIN" run \
        "${COMMON_UDOCKER_ARGS[@]}" \
        --entrypoint=/opt/conda/envs/orchestrator/bin/snakemake \
        "$CORE_CONTAINER" \
        -s /opt/refscaff-bench/workflow/Snakefile \
        --configfile "$UNLOCK_CFG" \
        --directory /results/work \
        --unlock
    echo "[exp-01] Unlock completed."
    if [[ -z "$MODE" ]]; then
        exit 0
    fi
fi

# Build systemd-run wrapper if enabled and available
WRAPPER_CMD=()
if [[ "$MODE" != "dry-run" && "$USE_SYSTEMD" -eq 1 ]]; then
    if command -v systemd-run >/dev/null 2>&1 && systemd-run --user --scope true >/dev/null 2>&1; then
        WRAPPER_CMD=(systemd-run --user --scope -p MemoryHigh=20G -p MemoryMax=23G nice -n 19)
        echo "[exp-01] Resource guard : systemd-run --user --scope (MemoryHigh=20G, MemoryMax=23G, nice=19)"
    else
        WRAPPER_CMD=(nice -n 19)
        echo "[exp-01] NOTICE: systemd-run --user unavailable; falling back to 'nice -n 19'."
    fi
fi

if [[ "$MODE" == "dry-run" ]]; then
    echo "[exp-01] Running core-framework validate + Snakemake dry-run..."
    "$UDOCKER_BIN" run \
        "${COMMON_UDOCKER_ARGS[@]}" \
        "$CORE_CONTAINER" \
        validate --config /config/config.yaml --no-dag
    "$UDOCKER_BIN" run \
        "${COMMON_UDOCKER_ARGS[@]}" \
        "$CORE_CONTAINER" \
        run --config /config/config.yaml --conda-prefix /opt/snakemake_conda --cores "$CORES" --dry-run --keep-going
else
    "${WRAPPER_CMD[@]}" "$UDOCKER_BIN" run \
        "${COMMON_UDOCKER_ARGS[@]}" \
        "$CORE_CONTAINER" \
        run --config /config/config.yaml --conda-prefix /opt/snakemake_conda --cores "$CORES" --keep-going
fi
