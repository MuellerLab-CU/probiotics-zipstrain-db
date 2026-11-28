#!/bin/bash
#SBATCH --job-name=test_depth_sweep
#SBATCH --partition=acpu             # sinfo -s  to confirm
#SBATCH --qos=cpu-normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=16G
#SBATCH --time=03:00:00
#SBATCH --output=logs/test_depth_compare_%j.out
#SBATCH --error=logs/test_depth_compare_%j.err
#SBATCH --mail-type=END,FAIL
#SBATCH --mail-user=CHANGE_ME
#SBATCH --chdir=CHANGE_ME

# Second half of the standalone depth test: compare the profiles that
# test_depth_sweep.sbatch produced, then read the stability curves off them.
#
#   1. build a profile-db CSV from every *_profile.parquet found
#   2. zipstrain compare, all-vs-all
#   3. 04_profile_stability.py -> saturation + reproducibility curves
#
# Usage
#   sbatch slurms/test_depth_compare.sbatch --workdir test_depth_sweep/GCF_000155415.1
#
#   # or point at the pieces directly
#   sbatch slurms/test_depth_compare.sbatch \
#       --zipstrain-dir /scratch/.../test_depth_profile/zipstrain \
#       --compare-dir   /scratch/.../test_depth_profile/compare
#
# Sizing: all-vs-all is quadratic in profiles. 27 profiles is 351 pairs and
# takes minutes. The full 26-genome sweep would be ~700 profiles and ~245,000
# pairs -- for that, raise --time substantially and switch to
# --method matrix, which keeps a reusable store instead of recomputing.
#
# zipstrain runs in --execution-mode local because this IS the compute job.

set -euo pipefail

INVOKED_FROM="$PWD"

if [[ -n "${SLURM_SUBMIT_DIR:-}" && -f "$SLURM_SUBMIT_DIR/scripts/04_profile_stability.py" ]]; then
    ROOT="$SLURM_SUBMIT_DIR"
else
    ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
fi
cd "$ROOT"

abspath() {
    case "$1" in
        "")  printf '' ;;
        /*)  printf '%s' "$1" ;;
        ~*)  eval printf '%s' "$1" ;;
        *)   printf '%s/%s' "$INVOKED_FROM" "$1" ;;
    esac
}

usage() {
cat <<'EOF'
Usage: test_depth_compare.sbatch [options]

  -w, --workdir DIR        the analysis space test_depth_sweep.sbatch used;
                           zipstrain/ and compare/ are derived from it
      --zipstrain-dir DIR  override: where the profiles are
      --compare-dir DIR    override: where to write the comparison
      --out-prefix PATH    stability outputs   (default: <workdir>/stability)
      --expected-reps TSV  ground truth from 02b. Optional -- without it the
                           on-target reference is whichever one actually
                           received the most coverage.
      --ani-method M       popani | conani | cosani_<t>      (default: popani)
      --min-cov N          minimum coverage per position     (default: 5)
      --method M           standard | matrix                 (default: standard)
      --backend B          matrix only: numpy | torch | torch-cpu |
                           torch-cuda | torch-mps            (default: numpy)
      --memory-gb N        matrix only                       (default: 16)
      --stb FILE           required for --method matrix
      --skip-compare       reuse an existing comparison, just re-read it
  -h, --help
EOF
}

WORKDIR=""; ZS_DIR=""; CMP_DIR=""; OUT_PREFIX=""; EXPECTED=""
ANI_METHOD="popani"; MIN_COV=5; METHOD="standard"
BACKEND=""; MEMORY_GB=""; STB=""; SKIP_COMPARE=0

while [[ $# -gt 0 ]]; do
  case "$1" in
    -w|--workdir)       WORKDIR="$2"; shift 2 ;;
    --zipstrain-dir)    ZS_DIR="$2"; shift 2 ;;
    --compare-dir)      CMP_DIR="$2"; shift 2 ;;
    --out-prefix)       OUT_PREFIX="$2"; shift 2 ;;
    --expected-reps)    EXPECTED="$2"; shift 2 ;;
    --ani-method)       ANI_METHOD="$2"; shift 2 ;;
    --min-cov)          MIN_COV="$2"; shift 2 ;;
    --method)           METHOD="$2"; shift 2 ;;
    --backend)          BACKEND="$2"; shift 2 ;;
    --memory-gb)        MEMORY_GB="$2"; shift 2 ;;
    --stb)              STB="$2"; shift 2 ;;
    --skip-compare)     SKIP_COMPARE=1; shift ;;
    -h|--help)          usage; exit 0 ;;
    *) echo "ERROR: unknown option $1" >&2; echo >&2; usage >&2; exit 2 ;;
  esac
done

mkdir -p logs
for v in WORKDIR ZS_DIR CMP_DIR OUT_PREFIX EXPECTED STB; do
    printf -v "$v" '%s' "$(abspath "${!v}")"
done

if [[ -z "$ZS_DIR" ]]; then
    [[ -n "$WORKDIR" ]] || { echo "ERROR: give --workdir or --zipstrain-dir" >&2; usage >&2; exit 2; }
    ZS_DIR="$WORKDIR/zipstrain"
fi
[[ -d "$ZS_DIR" ]] || { echo "ERROR: not a directory: $ZS_DIR" >&2; exit 1; }
ZS_DIR="$(cd "$ZS_DIR" && pwd)"
: "${WORKDIR:=$(dirname "$ZS_DIR")}"
: "${CMP_DIR:=$WORKDIR/compare}"
: "${OUT_PREFIX:=$WORKDIR/stability}"
mkdir -p "$CMP_DIR" "$(dirname "$OUT_PREFIX")"
CMP_DIR="$(cd "$CMP_DIR" && pwd)"

case "$METHOD" in
  standard|matrix) ;;
  *) echo "ERROR: --method must be standard or matrix (got '$METHOD')" >&2; exit 2 ;;
esac
if [[ "$METHOD" == "matrix" ]]; then
    [[ -n "$STB" && -f "$STB" ]] || { echo "ERROR: --method matrix requires --stb FILE" >&2; exit 2; }
    case "${BACKEND:-numpy}" in
      numpy|torch|torch-cpu|torch-cuda|torch-mps) ;;
      *) echo "ERROR: bad --backend '$BACKEND'" >&2; exit 2 ;;
    esac
fi

# ---- environment ---------------------------------------------------------
if ! command -v conda >/dev/null 2>&1; then
    module load anaconda 2>/dev/null || module load miniforge 2>/dev/null || true
fi
# shellcheck source=/dev/null
source "$(conda info --base)/etc/profile.d/conda.sh"
conda activate zipstrain_bifido
command -v zipstrain >/dev/null || { echo "MISSING: zipstrain" >&2; exit 1; }

if [[ "$METHOD" == "matrix" ]]; then
    python3 -c "import torch, h5py" >/dev/null 2>&1 || {
        echo "ERROR: --method matrix needs torch and h5py, which are not importable." >&2
        echo "       Use --method standard, or install them." >&2; exit 1; }
fi

# ---- instrumentation -----------------------------------------------------
TIME_BIN=""
for c in /usr/bin/time /bin/time; do
    if "$c" -v true >/dev/null 2>&1; then TIME_BIN="$c"; break; fi
done
TIMING="$WORKDIR/logs/compare_timing_${SLURM_JOB_ID:-local}.tsv"
mkdir -p "$WORKDIR/logs"
printf 'step\twall_s\tpeak_rss_mb\tdisk_after_mb\n' > "$TIMING"
dir_mb() { du -sm "$1" 2>/dev/null | cut -f1 || echo 0; }

run_step() {
    local name="$1" watch_dir="$2"; shift 2
    echo; echo "=============================================================="
    echo ">>> $name   ($(date '+%F %T'))"
    echo "=============================================================="
    local t0=$SECONDS rss="" rc=0
    if [[ -n "$TIME_BIN" ]]; then
        local tf; tf=$(mktemp)
        "$TIME_BIN" -v -o "$tf" "$@" || rc=$?
        rss=$(awk -F': ' '/Maximum resident set size/ {printf "%.0f", $2/1024}' "$tf")
        rm -f "$tf"
    else
        "$@" || rc=$?
    fi
    local dt=$((SECONDS - t0)) mb; mb=$(dir_mb "$watch_dir")
    printf '%s\t%d\t%s\t%s\n' "$name" "$dt" "${rss:-}" "$mb" >> "$TIMING"
    echo; printf '<<< %s  %dm%02ds   peak RSS %s MB   %s now %s MB\n' \
        "$name" $((dt / 60)) $((dt % 60)) "${rss:-n/a}" "$watch_dir" "$mb"
    [[ $rc -eq 0 ]] || { echo "ERROR: $name exited $rc" >&2; exit $rc; }
}

echo "job        : ${SLURM_JOB_ID:-interactive} on $(hostname)"
echo "started    : $(date)"
echo "profiles   : $ZS_DIR"
echo "compare    : $CMP_DIR"
echo "stability  : ${OUT_PREFIX}_*.tsv"
echo "ani        : $ANI_METHOD   min-cov $MIN_COV   method $METHOD"
[[ "$METHOD" == "matrix" ]] && echo "             backend ${BACKEND:-numpy}   mem ${MEMORY_GB:-16}G"
[[ -n "$EXPECTED" ]] && echo "ground truth: $EXPECTED" || echo "ground truth: none (highest-coverage reference used)"

# ---- 1. profile database -------------------------------------------------
PROFILE_DB="$CMP_DIR/profiles.csv"
{
  echo "profile_name,profile_location"
  find "$ZS_DIR" -name '*_profile.parquet' -not -path '*profiling_assets*' \
    | sort \
    | while read -r p; do
        printf '%s,%s\n' "$(basename "$p" _profile.parquet)" "$(readlink -f "$p")"
      done
} > "$PROFILE_DB"

N=$(( $(wc -l < "$PROFILE_DB") - 1 ))
(( N > 1 )) || { echo "ERROR: found $N profile parquet(s) under $ZS_DIR -- need at least 2" >&2; exit 1; }
echo
echo "profile database: $N profiles  ($(( N * (N - 1) / 2 )) pairs)  -> $PROFILE_DB"

# ---- 2. compare ----------------------------------------------------------
if [[ "$SKIP_COMPARE" == "1" ]]; then
    echo "skipping compare (--skip-compare)"
else
    CMP_ARGS=(--profile-db "$PROFILE_DB" --run-dir "$CMP_DIR"
              --method "$METHOD" --ani-method "$ANI_METHOD"
              --min-cov "$MIN_COV" --execution-mode local)
    if [[ "$METHOD" == "matrix" ]]; then
        CMP_ARGS+=(--stb-file "$STB")
        [[ -n "$BACKEND"   ]] && CMP_ARGS+=(--backend "$BACKEND")
        [[ -n "$MEMORY_GB" ]] && CMP_ARGS+=(--memory-limit-gb "$MEMORY_GB")
    fi
    run_step "compare" "$CMP_DIR" zipstrain compare "${CMP_ARGS[@]}"
fi

[[ -f "$CMP_DIR/all_comparisons.parquet" ]] || {
    echo "ERROR: $CMP_DIR/all_comparisons.parquet was not produced" >&2; exit 1; }

# ---- 3. stability curves -------------------------------------------------
STAB_ARGS=(--pilot /dev/null --compare-dir "$CMP_DIR"
           --profile-dir "$ZS_DIR" --out-prefix "$OUT_PREFIX")
[[ -n "$EXPECTED" ]] && STAB_ARGS+=(--expected-reps "$EXPECTED")

run_step "stability" "$(dirname "$OUT_PREFIX")" \
    python3 -I scripts/04_profile_stability.py "${STAB_ARGS[@]}"

# ---- summary -------------------------------------------------------------
echo
echo "=============================================================="
echo "finished   : $(date)"
echo "=============================================================="
echo
echo "per-step cost ($TIMING):"
if command -v column >/dev/null 2>&1; then
    column -t -s$'\t' "$TIMING"
else
    awk -F'\t' '{printf "  %-16s %10s %14s %16s\n", $1, $2, $3, $4}' "$TIMING"
fi
echo
echo "outputs:"
for f in "$CMP_DIR/all_comparisons.parquet" "$CMP_DIR/all_comparisons.csv" \
         "${OUT_PREFIX}_pairs.tsv" "${OUT_PREFIX}_coverage_vector.tsv"; do
    [[ -f "$f" ]] && printf '  %-62s %8s\n' "$f" "$(du -h "$f" | cut -f1)"
done

if [[ -n "${SLURM_JOB_ID:-}" ]]; then
    echo
    sacct -j "$SLURM_JOB_ID" --units=M \
          --format=JobID%20,JobName%20,Elapsed,TotalCPU,AllocCPUS,ReqMem,MaxRSS,State
fi
