#!/bin/bash
#SBATCH --job-name=test_depth_sweep
#SBATCH --partition=acpu             # sinfo -s  to confirm
#SBATCH --qos=cpu-normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=8G
#SBATCH --time=24:00:00
#SBATCH --output=logs/snakemake_%j.out
#SBATCH --error=logs/snakemake_%j.err
#SBATCH --mail-type=END,FAIL
#SBATCH --mail-user=CHANGE_ME
#SBATCH --chdir=CHANGE_ME

# Run the workflow. This job is the ORCHESTRATOR -- it submits the real work
# as separate Slurm jobs and waits. So it needs almost nothing itself (2
# cores, 4 GB) but a long --time: it must outlive every job it spawns.
#
#   sbatch slurms/run_snakemake.sbatch --configfile config/run_test.yaml
#
#   # same config, different output folder -- no config edit
#   sbatch -J seeds6 slurms/run_snakemake.sbatch \
#       --configfile config/run_test.yaml --name uniqueness_6seeds \
#       --config seeds=1,2,3,4,5,6
#
# Any `--config key=value` is forwarded, so depths, seeds, compare_method and
# the rest are all overridable per run without touching the config file. Use
# sbatch's own -J to name the Slurm job, since #SBATCH --job-name is fixed
# before this script runs.
#
#   # check the plan without submitting anything (runs in seconds, do this first)
#   bash slurms/run_snakemake.sbatch --configfile config/run_test.yaml --dry-run
#
# TWO ENVIRONMENTS, on purpose:
#   * this job runs in a snakemake env (--snakemake-env, default "snakemake")
#   * each rule activates zipstrain_bifido itself, from the Snakefile
# They are separate and should stay that way -- the orchestrator needs
# snakemake and nothing else, the work needs zipstrain and not snakemake.
#
# Anything after the recognised options is passed straight to snakemake, so
# --rerun-incomplete, --until <rule>, -F and friends all work.

set -euo pipefail
INVOKED_FROM="$PWD"

if [[ -n "${SLURM_SUBMIT_DIR:-}" && -f "$SLURM_SUBMIT_DIR/workflow/Snakefile" ]]; then
    ROOT="$SLURM_SUBMIT_DIR"
else
    ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
fi
cd "$ROOT"

abspath() {
    case "$1" in
        "") printf '' ;; /*) printf '%s' "$1" ;; ~*) eval printf '%s' "$1" ;;
        *) printf '%s/%s' "$INVOKED_FROM" "$1" ;;
    esac
}

usage() {
cat <<'EOF'
Usage: run_snakemake.sbatch --configfile FILE [options] [-- extra snakemake args]

  --configfile FILE      workflow config (config/run_test.yaml, run_build.yaml)
                                                                    [required]
  --name NAME            override the output name for THIS run, without
                         editing the config. Sets run_name in test mode and
                         panel_name in build mode, so the right key is used
                         either way, and everything lands in <runs_dir>/NAME.
                         It does NOT set the Slurm job name -- #SBATCH
                         --job-name is fixed before this script runs. Use
                         sbatch's own -J for that:
                           sbatch -J uniq3 slurms/run_snakemake.sbatch \
                               --configfile config/run_test.yaml \
                               --name uniqueness_3depth
  --snakefile FILE       (default: workflow/Snakefile)
  --profile DIR          Slurm profile   (default: workflow/slurm)
  --snakemake-env NAME   conda env holding snakemake  (default: snakemake)
  --dry-run              print the plan and exit; submits nothing
  --unlock               release a stale lock left by a killed run, then exit
  --jobs N               max concurrent Slurm jobs    (default: profile's)
  -h, --help

Everything else is forwarded to snakemake unchanged.
EOF
}

CONFIGFILE=""; SNAKEFILE="workflow/Snakefile"; PROFILE="workflow/slurm"
SM_ENV="${SNAKEMAKE_ENV:-snakemake}"; DRY=0; UNLOCK=0; JOBS=""; NAME=""
EXTRA=()

while [[ $# -gt 0 ]]; do
  case "$1" in
    --configfile)     CONFIGFILE="$2"; shift 2 ;;
    --snakefile)      SNAKEFILE="$2"; shift 2 ;;
    --profile)        PROFILE="$2"; shift 2 ;;
    --snakemake-env)  SM_ENV="$2"; shift 2 ;;
    --dry-run|-n)     DRY=1; shift ;;
    --unlock)         UNLOCK=1; shift ;;
    --jobs)           JOBS="$2"; shift 2 ;;
    --name)           NAME="$2"; shift 2 ;;
    -h|--help)        usage; exit 0 ;;
    --)               shift; EXTRA+=("$@"); break ;;
    *)                EXTRA+=("$1"); shift ;;
  esac
done

mkdir -p logs
CONFIGFILE="$(abspath "$CONFIGFILE")"
[[ -n "$CONFIGFILE" ]] || { echo "ERROR: --configfile is required" >&2; echo >&2; usage >&2; exit 2; }
[[ -f "$CONFIGFILE" ]] || { echo "ERROR: not found: $CONFIGFILE" >&2; exit 1; }
[[ -f "$SNAKEFILE" ]]  || { echo "ERROR: not found: $SNAKEFILE (ROOT=$ROOT)" >&2; exit 1; }
[[ -f "$PROFILE/config.yaml" ]] || { echo "ERROR: no profile at $PROFILE/config.yaml" >&2; exit 1; }

# ---- environment ---------------------------------------------------------
if ! command -v conda >/dev/null 2>&1; then
    module load anaconda 2>/dev/null || module load miniforge 2>/dev/null || true
fi
# shellcheck source=/dev/null
source "$(conda info --base)/etc/profile.d/conda.sh"
if ! conda activate "$SM_ENV" 2>/dev/null; then
    echo "ERROR: could not activate conda env '$SM_ENV'." >&2
    echo "       Pass --snakemake-env NAME, or create one:" >&2
    echo "         conda create -n snakemake -c conda-forge -c bioconda \\" >&2
    echo "             snakemake snakemake-executor-plugin-slurm" >&2
    exit 1
fi

# ---- preflight -----------------------------------------------------------
# All of these fail in ways that are confusing an hour later, so check now.
command -v snakemake >/dev/null || {
    echo "ERROR: snakemake not on PATH in env '$SM_ENV'" >&2; exit 1; }

SM_VER=$(snakemake --version 2>/dev/null | head -1)
SM_MAJOR=${SM_VER%%.*}
if ! [[ "$SM_MAJOR" =~ ^[0-9]+$ ]] || (( SM_MAJOR < 8 )); then
    echo "ERROR: snakemake $SM_VER found; this workflow needs 8 or newer." >&2
    echo "       The profile uses 'executor: slurm' and the set-resources" >&2
    echo "       list, neither of which exists in 7.x -- that version drove" >&2
    echo "       Slurm through --cluster and a different config format." >&2
    echo "       conda create -n snakemake -c conda-forge -c bioconda \\" >&2
    echo "           snakemake snakemake-executor-plugin-slurm" >&2
    exit 1
fi

# Only needed for a real run. A dry run never touches the executor, and an
# unlock just removes a lock file -- both should work on a login node in an
# env that has nothing but snakemake.
if [[ "$DRY" != "1" && "$UNLOCK" != "1" ]]; then
    python3 -c "import snakemake_executor_plugin_slurm" 2>/dev/null || {
        echo "ERROR: the Slurm executor plugin is missing from env '$SM_ENV'." >&2
        echo "       Snakemake 8+ moved executors into separate packages." >&2
        echo "       conda install -n $SM_ENV -c conda-forge -c bioconda \\" >&2
        echo "           snakemake-executor-plugin-slurm" >&2
        exit 1; }

    if grep -q 'CHANGE_ME' "$PROFILE/config.yaml"; then
        echo "ERROR: $PROFILE/config.yaml still contains CHANGE_ME." >&2
        echo "       Set slurm_account first:  sacctmgr show assoc user=\$USER format=account" >&2
        exit 1
    fi
fi

MODE=$(python3 -c "import yaml,sys; print(yaml.safe_load(open(sys.argv[1])).get('mode','?'))" "$CONFIGFILE")

# --name overrides whichever key this mode uses, so one config serves many
# runs. Snakemake's --config takes precedence over the configfile.
CONFIG_OVERRIDE=()
if [[ -n "$NAME" ]]; then
    case "$MODE" in
        test)  CONFIG_OVERRIDE=(--config "run_name=$NAME") ;;
        build) CONFIG_OVERRIDE=(--config "panel_name=$NAME") ;;
        *) echo "ERROR: --name given but mode is '$MODE' (expected test or build)" >&2
           exit 2 ;;
    esac
fi
EFFECTIVE_NAME="${NAME:-$(python3 -c "
import yaml,sys
c = yaml.safe_load(open(sys.argv[1]))
print(c.get('run_name') or c.get('panel_name') or '<unset>')" "$CONFIGFILE")}"

echo "job        : ${SLURM_JOB_ID:-interactive} on $(hostname)"
echo "started    : $(date)"
echo "root       : $ROOT"
echo "snakefile  : $SNAKEFILE"
echo "config     : $CONFIGFILE   (mode: $MODE)"
echo "name       : $EFFECTIVE_NAME$( [[ -n "$NAME" ]] && echo '   (from --name)' || echo '   (from config)' )"
echo "profile    : $PROFILE"
echo "snakemake  : $SM_VER  (env: ${CONDA_DEFAULT_ENV:-?})"
echo "extra args : ${EXTRA[*]:-<none>}"

# ---- put this job's log where the run's other logs are ------------------
# #SBATCH --output is parsed by sbatch BEFORE this script runs, so it cannot
# know run_name from the config -- the orchestrator log necessarily lands in
# <repo>/logs/ while every per-rule log goes to <run>/logs/. Symlink it into
# the run so everything about a run is in one place. A symlink, not a copy:
# it works across filesystems (repo and /scratch are different mounts) and
# it is live, so tailing it shows output as it is written rather than only
# after the job ends.
if [[ -n "${SLURM_JOB_ID:-}" ]]; then
    RUN_BASE=$(python3 - "$CONFIGFILE" <<'PYEOF'
import sys, yaml, pathlib
c = yaml.safe_load(open(sys.argv[1]))
mode = c.get("mode", "test")
if mode == "build":
    base = pathlib.Path(c.get("panel_db_dir", "panel_db")) / c.get("panel_name", "")
else:
    base = pathlib.Path(c.get("runs_dir", "runs")) / c.get("run_name", "")
print(base)
PYEOF
)
    # --name overrides the config's name, so redirect to the same folder
    # snakemake will actually write to.
    [[ -n "$NAME" ]] && RUN_BASE="$(dirname "$RUN_BASE")/$NAME"
    if mkdir -p "$RUN_BASE/logs" 2>/dev/null; then
        for ext in out err; do
            ln -sfn "$ROOT/logs/snakemake_${SLURM_JOB_ID}.${ext}" \
                    "$RUN_BASE/logs/orchestrator_${SLURM_JOB_ID}.${ext}"
        done
        echo "run logs   : $RUN_BASE/logs/   (orchestrator_${SLURM_JOB_ID}.out linked here)"
    else
        echo "run logs   : could not create $RUN_BASE/logs -- orchestrator log stays in $ROOT/logs/"
    fi
fi
echo

SM=(snakemake -s "$SNAKEFILE" --configfile "$CONFIGFILE")
[[ -n "$JOBS" ]] && SM+=(--jobs "$JOBS")
# --config last so it wins over the configfile
(( ${#CONFIG_OVERRIDE[@]} )) && SM+=("${CONFIG_OVERRIDE[@]}")

# ---- unlock --------------------------------------------------------------
# A killed orchestrator leaves .snakemake/locks behind and the next run
# refuses to start. This is the documented fix, kept behind a flag because
# unlocking a workflow that is genuinely still running corrupts it.
if [[ "$UNLOCK" == "1" ]]; then
    echo "--- unlocking ---"
    "${SM[@]}" --sdm conda --unlock
    echo "Unlocked. Re-submit without --unlock."
    exit 0
fi

# ---- dry run -------------------------------------------------------------
# No executor here on purpose: a dry run should not need Slurm and should
# work on a login node. --sdm conda as in the profile: without it every job
# that ran in a conda env looks changed and is planned for a rerun.
if [[ "$DRY" == "1" ]]; then
    echo "--- dry run (nothing will be submitted) ---"
    # --sdm takes several values, so it must be followed by another option:
    # placed last it would swallow the targets as deployment methods.
    "${SM[@]}" --sdm conda --cores 1 -n -p "${EXTRA[@]+"${EXTRA[@]}"}"
    exit 0
fi

# ---- the real thing ------------------------------------------------------
echo "--- running ---"
t0=$SECONDS
set +e
"${SM[@]}" --profile "$PROFILE" "${EXTRA[@]+"${EXTRA[@]}"}"
RC=$?
set -e
DT=$((SECONDS - t0))

echo
echo "=============================================================="
echo "snakemake exited $RC after $((DT / 3600))h$(( (DT % 3600) / 60 ))m"
echo "finished   : $(date)"
echo "=============================================================="

if (( RC != 0 )); then
    cat >&2 <<EOF

The workflow did not complete. Useful next steps:

  * per-rule logs are under the run's logs/ directory, not in this file
  * .snakemake/log/ holds snakemake's own record of which job failed
  * re-submitting resumes: finished rules are skipped
  * if it was killed rather than failed, release the lock first:
        bash slurms/run_snakemake.sbatch --configfile $CONFIGFILE --unlock
EOF
fi

if [[ -n "${SLURM_JOB_ID:-}" ]]; then
    echo
    echo "This job was only the orchestrator; the work ran as separate jobs."
    echo "To see them all:"
    echo "    sacct -j ${SLURM_JOB_ID} --units=M --format=JobID%20,JobName%18,Elapsed,TotalCPU,MaxRSS,State"
    echo "    sacct -S \$(date -d '1 day ago' +%F) -u \$USER --units=M \\"
    echo "          --format=JobID%20,JobName%18,Elapsed,TotalCPU,MaxRSS,State | grep -v '\\.'"
fi

exit $RC

