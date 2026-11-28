#!/bin/bash
#SBATCH --job-name=01_gtdb_ref
#SBATCH --partition=acpu             # sinfo -s  to confirm
#SBATCH --qos=cpu-normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
#SBATCH --time=02:00:00
#SBATCH --output=logs/01_gtdb_ref_%j.out
#SBATCH --error=logs/01_gtdb_ref_%j.err
#SBATCH --mail-type=END,FAIL
#SBATCH --mail-user=CHANGE_ME
#SBATCH --chdir=CHANGE_ME

#
# Thin wrapper: resources + environment, then hand off to the real script.
# scripts/build_gtdb_ref.sh stays runnable on its own for debugging.
#
# Any arguments after the script name are forwarded to
# scripts/build_gtdb_ref.sh unchanged:
#
#   sbatch slurms/01_build_gtdb_ref.sbatch
#   sbatch slurms/01_build_gtdb_ref.sbatch -o /scratch/alpine/$USER/01_GTDB_bifido_db
#   sbatch slurms/01_build_gtdb_ref.sbatch -t g__Lacticaseibacillus -o 01_GTDB_lacto_db
#
# (Environment variables still work too, via --export=ALL; flags win.)
#
# Expected layout -- the script locates everything relative to itself, so
# nothing below is hardcoded:
#
#   <root>/scripts/build_gtdb_ref.sh      the work
#   <root>/slurms/01_build_gtdb_ref.sbatch   this file
#   <root>/logs/                          --output lands here
#   <root>/01_GTDB_bifido_db/             default --outdir for this stage
#
# Submit from the project root unless --chdir is set above, and make sure
# logs/ exists first (mkdir -p logs).
#
# Resources are deliberately small -- this stage is network- and I/O-bound,
# not compute-bound. One core streams the 2.5 GB metadata table and
# `datasets` manages its own concurrency; more cores would sit idle.

set -euo pipefail
# Deliberately NOT `set -x`: it would echo the API key into the .out file,
# which on a shared filesystem is readable for as long as it exists.

# Slurm copies the submitted script to a spool directory, so
# BASH_SOURCE may not point back into the project. Prefer the submission
# directory Slurm records; fall back to this file's location for
# interactive runs.
if [[ -n "${SLURM_SUBMIT_DIR:-}" && -x "$SLURM_SUBMIT_DIR/scripts/build_gtdb_ref.sh" ]]; then
    ROOT="$SLURM_SUBMIT_DIR"
else
    ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
fi
cd "$ROOT"

if [[ ! -x scripts/build_gtdb_ref.sh ]]; then
    echo "ERROR: scripts/build_gtdb_ref.sh not found or not executable, "
    echo "       looked under: $ROOT"
    echo "       Submit from the project root, or set --chdir in this file."
    exit 1
fi

echo "job      : ${SLURM_JOB_ID:-interactive} on $(hostname)"
echo "started  : $(date)"
echo "root     : $ROOT"
echo "args     : ${*:-<none>}"

# ---- API key -------------------------------------------------------------
# Kept in a 0600 file in $HOME. Never in this script, never in the repo, and
# never via `sbatch --export=NCBI_API_KEY=...` -- that puts it in the job
# record, which other users on the cluster can read.
#
#   printf 'export NCBI_API_KEY=%s\n' 'your_key_here' > ~/.ncbi_api_key
#   chmod 600 ~/.ncbi_api_key
#
# Do not rely on ~/.bashrc: most distributions' .bashrc returns early for
# non-interactive shells, so a batch job never reaches the export.
if [[ -f "$HOME/.ncbi_api_key" ]]; then
    # shellcheck source=/dev/null
    source "$HOME/.ncbi_api_key"
fi
if [[ -z "${NCBI_API_KEY:-}" ]]; then
    echo "WARNING: NCBI_API_KEY not set -- NCBI throttles to ~3 req/s instead"
    echo "         of ~10, and large accession batches may start failing."
else
    echo "api key  : set (${#NCBI_API_KEY} chars)"   # length only, never the value
fi

# ---- environment ---------------------------------------------------------
# `conda activate` is a shell function that does not exist in a
# non-interactive shell, so the profile script must be sourced first. This
# is the most common reason a conda batch job dies instantly.
if ! command -v conda >/dev/null 2>&1; then
    module load anaconda 2>/dev/null || module load miniforge 2>/dev/null || true
fi
# shellcheck source=/dev/null
source "$(conda info --base)/etc/profile.d/conda.sh"
conda activate zipstrain_bifido
echo "conda    : $CONDA_DEFAULT_ENV  ($(python3 -V 2>&1))"

for exe in datasets curl unzip python3 md5sum; do
    command -v "$exe" >/dev/null 2>&1 || { echo "MISSING: $exe"; exit 1; }
done

# ---- run -----------------------------------------------------------------
echo
scripts/build_gtdb_ref.sh "$@"

echo
echo "finished : $(date)"
[[ -n "${SLURM_JOB_ID:-}" ]] && \
    sacct -j "$SLURM_JOB_ID" \
          --format=JobID,Elapsed,MaxRSS,MaxDiskRead,MaxDiskWrite 2>/dev/null || true
