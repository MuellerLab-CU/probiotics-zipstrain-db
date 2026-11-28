#!/bin/bash
#SBATCH --job-name=test_depth_sweep
#SBATCH --partition=acpu             # sinfo -s  to confirm
#SBATCH --qos=cpu-normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=8G
#SBATCH --time=03:00:00
#SBATCH --output=logs/test_depth_sweep_%j.out
#SBATCH --error=logs/test_depth_sweep_%j.err
#SBATCH --mail-type=END,FAIL
#SBATCH --mail-user=CHANGE_ME
#SBATCH --chdir=CHANGE_ME

# Standalone depth-sweep test for ONE probiotic genome.
#
# Self-contained: it needs a GTDB reference, a folder of probiotic FASTAs and
# the name of one of them. It does not read pilot_genomes.tsv or expected_reps
# and it writes nothing into the numbered stage directories -- everything goes
# under its own --workdir, so you can run it repeatedly, on different genomes,
# without disturbing the main pipeline.
#
# It runs simulate -> map -> profile and stops. Comparison is deliberately not
# part of it; look at the profiles first.
#
# Usage
#   sbatch slurms/test_depth_sweep.sbatch \
#       --gtdb-fasta 01_GTDB_bifido_db/ref/bifidobacterium_gtdb_r232.fna \
#       --gtdb-stb   01_GTDB_bifido_db/ref/bifidobacterium_gtdb_r232.stb \
#       --probiotics-dir /path/to/probiotic_genomes \
#       --fasta GCF_000196555.1_ASM19655v1_genomic.fna
#
#   # list what is available in the folder and exit
#   sbatch slurms/test_depth_sweep.sbatch --probiotics-dir DIR --list
#
# Resource requests are a first-run over-estimate. The bowtie2 index build on
# the ~336 Mb reference and the cost of profiling against 151 genomes are both
# unmeasured -- finding out is half the point. Cut --time and --mem once the
# timing table comes back.

set -euo pipefail

# Where the caller was standing. Paths they pass are resolved against this,
# not against ROOT, so a relative --probiotics-dir means what it looks like
# even when the script then cds elsewhere.
INVOKED_FROM="$PWD"

if [[ -n "${SLURM_SUBMIT_DIR:-}" && -f "$SLURM_SUBMIT_DIR/scripts/02c_simulate_sweep.py" ]]; then
    ROOT="$SLURM_SUBMIT_DIR"
else
    ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
fi
cd "$ROOT"

# Absolute path, resolved against the invocation directory when relative.
# Does not require the path to exist (used for output dirs too).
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
Usage: test_depth_sweep.sbatch [options]

  -g, --gtdb-fasta FASTA     GTDB mapping reference                 [required]
  -s, --gtdb-stb FILE        matching scaffold-to-bin file          [required]
  -p, --probiotics-dir DIR   folder of probiotic genomes (*.fna)    [required]
  -f, --fasta NAME           which one to test: a bare filename inside
                             --probiotics-dir, an accession prefix, or a
                             full path                              [required]
  -w, --workdir DIR          analysis space for this test
                             (default: <root>/test_depth_sweep/<accession>)
      --fastq-dir DIR        override just the reads   (default: <workdir>/fastq)
      --zipstrain-dir DIR    override just the BAMs + profiles
                                                       (default: <workdir>/zipstrain)
      --log-dir DIR          override just the timing table
                                                       (default: <workdir>/logs)
      --name NAME            name the analysis space instead of using the
                             accession, when --workdir is left at its default
      --depths LIST          depth ladder   (default: the simulator's)
      --seeds LIST           replicate seeds(default: the simulator's)
      --error-free           near-error-free reads
  -t, --threads N            (default: $SLURM_CPUS_PER_TASK, else 16)
      --list                 list the FASTAs in --probiotics-dir and exit
  -h, --help

Everything lands under --workdir:

  <workdir>/fastq/          simulated reads + reads.csv
  <workdir>/zipstrain/      BAMs, profiles, profiling_assets
  <workdir>/logs/           timing table

The three can be split. Reads are large and regenerable, profiles are what
you keep, so on a cluster with separate scratch and project filesystems:

  --fastq-dir     /scratch/alpine/$USER/sweep/GCF_000196555.1/fastq
  --zipstrain-dir /projects/myproj/bifido/sweeps/GCF_000196555.1
EOF
}

GTDB_FASTA=""; GTDB_STB=""; PROB_DIR=""; FASTA=""; WORKDIR=""
FASTQ_DIR=""; ZS_DIR=""; LOG_DIR=""; NAME=""
DEPTHS=""; SEEDS=""; ERROR_FREE=0; LIST_ONLY=0
THREADS="${SLURM_CPUS_PER_TASK:-16}"

while [[ $# -gt 0 ]]; do
  case "$1" in
    -g|--gtdb-fasta)     GTDB_FASTA="$2"; shift 2 ;;
    -s|--gtdb-stb)       GTDB_STB="$2"; shift 2 ;;
    -p|--probiotics-dir) PROB_DIR="$2"; shift 2 ;;
    -f|--fasta)          FASTA="$2"; shift 2 ;;
    -w|--workdir)        WORKDIR="$2"; shift 2 ;;
    --fastq-dir)         FASTQ_DIR="$2"; shift 2 ;;
    --zipstrain-dir)     ZS_DIR="$2"; shift 2 ;;
    --log-dir)           LOG_DIR="$2"; shift 2 ;;
    --name)              NAME="$2"; shift 2 ;;
    --depths)            DEPTHS="$2"; shift 2 ;;
    --seeds)             SEEDS="$2"; shift 2 ;;
    --error-free)        ERROR_FREE=1; shift ;;
    -t|--threads)        THREADS="$2"; shift 2 ;;
    --list)              LIST_ONLY=1; shift ;;
    -h|--help)           usage; exit 0 ;;
    *) echo "ERROR: unknown option $1" >&2; echo >&2; usage >&2; exit 2 ;;
  esac
done

mkdir -p logs

for v in GTDB_FASTA GTDB_STB PROB_DIR WORKDIR FASTQ_DIR ZS_DIR LOG_DIR; do
    printf -v "$v" '%s' "$(abspath "${!v}")"
done
# --fasta may be a bare filename or an accession prefix, so only absolutise
# it when it actually looks like a path.
case "$FASTA" in */*|~*) FASTA="$(abspath "$FASTA")" ;; esac

# ---- resolve the probiotic FASTA ----------------------------------------
[[ -n "$PROB_DIR" ]] || { echo "ERROR: --probiotics-dir is required" >&2; usage >&2; exit 2; }
[[ -d "$PROB_DIR" ]] || { echo "ERROR: not a directory: $PROB_DIR" >&2; exit 1; }

shopt -s nullglob
ALL_FNA=("$PROB_DIR"/*.fna "$PROB_DIR"/*.fna.gz)
shopt -u nullglob
(( ${#ALL_FNA[@]} )) || { echo "ERROR: no *.fna in $PROB_DIR" >&2; exit 1; }

if [[ "$LIST_ONLY" == "1" ]]; then
    echo "${#ALL_FNA[@]} genome(s) in $PROB_DIR:"
    printf '  %s\n' "${ALL_FNA[@]##*/}" | head -50
    (( ${#ALL_FNA[@]} > 50 )) && echo "  ... and $(( ${#ALL_FNA[@]} - 50 )) more"
    exit 0
fi

[[ -n "$FASTA" ]] || { echo "ERROR: --fasta is required (or use --list)" >&2; usage >&2; exit 2; }

GENOME=""
if [[ -f "$FASTA" ]]; then
    GENOME="$FASTA"                                   # full path given
elif [[ -f "$PROB_DIR/$FASTA" ]]; then
    GENOME="$PROB_DIR/$FASTA"                         # bare filename
else
    # accession prefix, e.g. -f GCF_000196555.1
    shopt -s nullglob
    HITS=("$PROB_DIR/$FASTA"*.fna "$PROB_DIR/$FASTA"*.fna.gz)
    shopt -u nullglob
    if (( ${#HITS[@]} == 1 )); then
        GENOME="${HITS[0]}"
    elif (( ${#HITS[@]} > 1 )); then
        echo "ERROR: '$FASTA' matches ${#HITS[@]} files, be more specific:" >&2
        printf '  %s\n' "${HITS[@]##*/}" >&2
        exit 1
    else
        echo "ERROR: no genome matching '$FASTA' in $PROB_DIR" >&2
        echo "       run with --list to see what is there" >&2
        exit 1
    fi
fi

BASENAME="$(basename "$GENOME")"
# the accession, for naming the analysis space
TAG="$(printf '%s' "$BASENAME" | grep -oE 'GC[AF]_[0-9]+\.[0-9]+' || true)"
[[ -n "$TAG" ]] || TAG="${BASENAME%%.*}"
: "${WORKDIR:=$ROOT/test_depth_sweep/${NAME:-$TAG}}"

for f in "$GTDB_FASTA" "$GTDB_STB"; do
    [[ -n "$f" ]] || { echo "ERROR: --gtdb-fasta and --gtdb-stb are required" >&2; exit 2; }
    [[ -f "$f" ]] || { echo "ERROR: not found: $f" >&2; exit 1; }
done
for f in scripts/02c_simulate_sweep.py scripts/03_zipstrain_sweep.sh; do
    [[ -e "$f" ]] || { echo "ERROR: not found: $f (ROOT=$ROOT)" >&2; exit 1; }
done

# Each may be overridden independently; anything left unset hangs off
# --workdir. Resolved to absolute paths so the log says somewhere findable
# and so zipstrain's own relative-path handling cannot surprise us.
: "${FASTQ_DIR:=$WORKDIR/fastq}"
: "${ZS_DIR:=$WORKDIR/zipstrain}"
: "${LOG_DIR:=$WORKDIR/logs}"
mkdir -p "$FASTQ_DIR" "$ZS_DIR" "$LOG_DIR"
FASTQ_DIR="$(cd "$FASTQ_DIR" && pwd)"
ZS_DIR="$(cd "$ZS_DIR" && pwd)"
LOG_DIR="$(cd "$LOG_DIR" && pwd)"

# ---- environment ---------------------------------------------------------
if ! command -v conda >/dev/null 2>&1; then
    module load anaconda 2>/dev/null || module load miniforge 2>/dev/null || true
fi
# shellcheck source=/dev/null
source "$(conda info --base)/etc/profile.d/conda.sh"
conda activate zipstrain_bifido

for exe in art_illumina zipstrain bowtie2 samtools python3; do
    command -v "$exe" >/dev/null || { echo "MISSING: $exe" >&2; exit 1; }
done
command -v pigz >/dev/null || echo "NOTE: pigz not found, gzip fallback (slower)"

# ---- instrumentation -----------------------------------------------------
TIME_BIN=""
for c in /usr/bin/time /bin/time; do
    if "$c" -v true >/dev/null 2>&1; then TIME_BIN="$c"; break; fi
done
[[ -n "$TIME_BIN" ]] || echo "NOTE: GNU time not available; per-step peak RSS will be blank"

TIMING="$LOG_DIR/timing_${SLURM_JOB_ID:-local}.tsv"
printf 'step\twall_s\tpeak_rss_mb\tdisk_after_mb\n' > "$TIMING"

dir_mb() { du -sm "$1" 2>/dev/null | cut -f1 || echo 0; }

run_step() {
    local name="$1" watch_dir="$2"; shift 2
    echo
    echo "=============================================================="
    echo ">>> $name"
    echo "    started $(date '+%F %T')"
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
    local dt=$((SECONDS - t0))
    local mb; mb=$(dir_mb "$watch_dir")
    printf '%s\t%d\t%s\t%s\n' "$name" "$dt" "${rss:-}" "$mb" >> "$TIMING"
    echo
    printf '<<< %s  %dm%02ds   peak RSS %s MB   %s now %s MB\n' \
        "$name" $((dt / 60)) $((dt % 60)) "${rss:-n/a}" "$watch_dir" "$mb"
    [[ $rc -eq 0 ]] || { echo "ERROR: $name exited $rc" >&2; exit $rc; }
}

echo "job       : ${SLURM_JOB_ID:-interactive} on $(hostname)"
echo "started   : $(date)"
echo "genome    : $GENOME"
echo "tag       : $TAG"
echo "workdir   : $WORKDIR"
echo "  fastq   : $FASTQ_DIR"
echo "  zipstr. : $ZS_DIR"
echo "  logs    : $LOG_DIR"
echo "reference : $GTDB_FASTA ($(du -sh "$GTDB_FASTA" | cut -f1), $(grep -c '^>' "$GTDB_STB" 2>/dev/null || wc -l < "$GTDB_STB") stb lines)"
echo "threads   : $THREADS"
echo "conda     : ${CONDA_DEFAULT_ENV:-none}"
echo "zipstrain : $(zipstrain --version 2>&1 | head -1)"
echo "bowtie2   : $(bowtie2 --version 2>&1 | head -1)"

# ---- 1. simulate ---------------------------------------------------------
SIM_ARGS=(--genome "$GENOME" --outdir "$FASTQ_DIR"
          --reads-csv "$FASTQ_DIR/reads.csv")
[[ -n "$DEPTHS" ]] && SIM_ARGS+=(--depths "$DEPTHS")
[[ -n "$SEEDS"  ]] && SIM_ARGS+=(--seeds "$SEEDS")
[[ "$ERROR_FREE" == "1" ]] && SIM_ARGS+=(--error-free)

run_step "simulate" "$FASTQ_DIR" \
    python3 -I scripts/02c_simulate_sweep.py "${SIM_ARGS[@]}"

# ---- 2+3. map and profile ------------------------------------------------
# --pilot is only consulted by the compare step, which --stop-after skips;
# pass the reads table through and let 03 do map + profile.
run_step "map+profile" "$ZS_DIR" \
    scripts/03_zipstrain_sweep.sh \
        -R "$GTDB_FASTA" -S "$GTDB_STB" \
        --reads "$FASTQ_DIR/reads.csv" \
        --pilot "$FASTQ_DIR/reads.csv" \
        --fastq-dir "$FASTQ_DIR" \
        --profile-dir "$ZS_DIR" \
        --map-dir "$ZS_DIR/mapped" \
        --threads "$THREADS" \
        --execution-mode local \
        --stop-after profile

# ---- summary -------------------------------------------------------------
echo
echo "=============================================================="
echo "finished  : $(date)"
echo "=============================================================="
echo
echo "per-step cost ($TIMING):"
if command -v column >/dev/null 2>&1; then
    column -t -s$'\t' "$TIMING"
else
    awk -F'\t' '{printf "  %-16s %10s %14s %16s\n", $1, $2, $3, $4}' "$TIMING"
fi
echo
echo "disk:"
for d in "$FASTQ_DIR" "$ZS_DIR/mapped" "$ZS_DIR"; do
    [[ -d "$d" ]] && printf '  %-56s %8s\n' "$d" "$(du -sh "$d" | cut -f1)"
done
echo
echo "counts:"
printf '  %-56s %8s\n' "simulated samples" "$(( $(wc -l < "$FASTQ_DIR/reads.csv") - 1 ))"
printf '  %-56s %8s\n' "BAMs" "$(find "$ZS_DIR/mapped" -name '*.bam' 2>/dev/null | wc -l)"
printf '  %-56s %8s\n' "profile parquets" \
    "$(find "$ZS_DIR" -name '*_profile.parquet' -not -path '*profiling_assets*' 2>/dev/null | wc -l)"

if [[ -n "${SLURM_JOB_ID:-}" ]]; then
    echo
    echo "slurm accounting (sacct lags a little; re-run it later if blank):"
    sacct -j "$SLURM_JOB_ID" --units=M \
          --format=JobID%20,JobName%18,Elapsed,TotalCPU,AllocCPUS,ReqMem,MaxRSS,MaxDiskRead,MaxDiskWrite,State
    echo
    echo "Use MaxRSS and Elapsed to right-size the full run."
fi

cat <<EOF

Look at what came out:

  python3 -I scripts/inspect_profiles.py --profile-dir $ZS_DIR
  python3 -I scripts/inspect_profiles.py --profile-dir $ZS_DIR \\
      --depth-series $TAG
EOF


