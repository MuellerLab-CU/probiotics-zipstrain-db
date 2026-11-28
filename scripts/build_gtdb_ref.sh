#!/usr/bin/env bash
# Stage 01 -- build a GTDB species-representative reference for ZipStrain.
#
#   1. fetch + checksum the pinned GTDB metadata table
#   2. filter to the requested taxon's species representatives
#   3. download those genomes from NCBI
#   4. concatenate into one FASTA + scaffold-to-bin (STB) file
#
# Everything is written under --outdir. Re-running is safe: completed steps
# are skipped via markers in <outdir>/.done/ -- delete one to force a redo.
set -euo pipefail
 
SCRIPTS="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
ROOT="$(cd "$SCRIPTS/.." && pwd)"
 
usage() {
cat <<'EOF'
Usage: build_gtdb_ref.sh [options]
 
  -o, --outdir DIR        where to put everything
                          (default: <project root>/01_GTDB_bifido_db)
  -t, --taxon LABEL       GTDB label, e.g. g__Bifidobacterium.
                          Repeatable. Default: g__Bifidobacterium
      --tag NAME          short slug for output filenames
                          (default: derived from the first --taxon)
  -r, --release N         GTDB release number (default: 232)
      --release-dir D     release subdirectory (default: 232.0)
      --gtdb-base URL     mirror root. Default is UQ's ACE host; the
                          alternate is https://data.gtdb.ecogenomic.org/releases
      --include-split-taxa  also match GTDB's _A/_B split taxa.
                          Excluded by default -- labels match exactly.
      --with-ani-radius   also fetch sp_clusters (+49 MB) for the ANI
                          circumscription radius
      --allow-missing     continue when an accession fails to download
                          instead of stopping
  -h, --help              this
 
Every option also has an environment-variable form, so the sbatch wrapper
can set them with --export=ALL: OUTDIR, TAXA (space-separated), TAG,
RELEASE, RELEASE_DIR, GTDB_BASE, INCLUDE_SPLIT=1, WITH_ANI_RADIUS=1,
ALLOW_MISSING=1. Command-line options win.
 
Examples
  scripts/build_gtdb_ref.sh
  scripts/build_gtdb_ref.sh -o /scratch/alpine/$USER/01_GTDB_bifido_db
  scripts/build_gtdb_ref.sh -t g__Lacticaseibacillus -o 01_GTDB_lacto_db
  scripts/build_gtdb_ref.sh -t g__Bifidobacterium -t g__Lacticaseibacillus \
      --tag combined -o 01_GTDB_combined_db
EOF
}
 
# ---- defaults (env first, then overridden by flags) ----------------------
OUTDIR="${OUTDIR:-}"
TAG="${TAG:-}"
RELEASE="${RELEASE:-232}"
RELEASE_DIR="${RELEASE_DIR:-232.0}"
GTDB_BASE="${GTDB_BASE:-https://data.ace.uq.edu.au/public/gtdb/data/releases}"
INCLUDE_SPLIT="${INCLUDE_SPLIT:-0}"
WITH_ANI_RADIUS="${WITH_ANI_RADIUS:-0}"
ALLOW_MISSING="${ALLOW_MISSING:-0}"
TAXA_LIST=()
[[ -n "${TAXA:-}" ]] && read -r -a TAXA_LIST <<< "$TAXA"
# The first --taxon flag discards anything inherited from $TAXA, so flags
# override the environment rather than unioning with it. Subsequent --taxon
# flags then accumulate, which is what "repeatable" should mean.
TAXON_FLAG_SEEN=0
 
while [[ $# -gt 0 ]]; do
  case "$1" in
    -o|--outdir)            OUTDIR="$2"; shift 2 ;;
    -t|--taxon)
        if [[ "$TAXON_FLAG_SEEN" == "0" ]]; then TAXA_LIST=(); TAXON_FLAG_SEEN=1; fi
        TAXA_LIST+=("$2"); shift 2 ;;
    --tag)                  TAG="$2"; shift 2 ;;
    -r|--release)           RELEASE="$2"; shift 2 ;;
    --release-dir)          RELEASE_DIR="$2"; shift 2 ;;
    --gtdb-base)            GTDB_BASE="$2"; shift 2 ;;
    --include-split-taxa)   INCLUDE_SPLIT=1; shift ;;
    --with-ani-radius)      WITH_ANI_RADIUS=1; shift ;;
    --allow-missing)        ALLOW_MISSING=1; shift ;;
    -h|--help)              usage; exit 0 ;;
    *) echo "ERROR: unknown option $1" >&2; echo >&2; usage >&2; exit 2 ;;
  esac
done
 
[[ ${#TAXA_LIST[@]} -eq 0 ]] && TAXA_LIST=(g__Bifidobacterium)
[[ -z "$OUTDIR" ]] && OUTDIR="$ROOT/01_GTDB_bifido_db"
 
# resolve to an absolute path so the log says somewhere findable
mkdir -p "$OUTDIR"
STAGE="$(cd "$OUTDIR" && pwd)"
 
if [[ -z "$TAG" ]]; then
  TAG=$(printf '%s' "${TAXA_LIST[0]}" | sed 's/^[dpcofgs]__//; s/[^A-Za-z0-9]\+/_/g' \
        | tr "[:upper:]" "[:lower:]")
fi
 
GTDB="${GTDB_BASE}/release${RELEASE}/${RELEASE_DIR}"
TAXON_ARGS=(); for t in "${TAXA_LIST[@]}"; do TAXON_ARGS+=(--taxon "$t"); done
[[ "$INCLUDE_SPLIT" == "1" ]] && TAXON_ARGS+=(--include-split-taxa)
 
TABLES="$STAGE/gtdb_tables"
RAW="$STAGE/genomes"
REF="$STAGE/ref"
DONE="$STAGE/.done"
mkdir -p "$TABLES" "$RAW" "$REF" "$DONE"
 
echo "outdir   : $STAGE"
echo "taxa     : ${TAXA_LIST[*]}"
echo "tag      : $TAG"
echo "release  : r$RELEASE   ($GTDB_BASE)"
echo "split    : $([[ "$INCLUDE_SPLIT" == 1 ]] && echo included || echo excluded)"
 
step() { [[ -f "$DONE/$1" ]]; }
mark() { touch "$DONE/$1"; }
 
# ---- 1. GTDB metadata table ---------------------------------------------
if step "tables_r${RELEASE}"; then
  echo "[1/4] GTDB tables already present -- skipping"
else
  echo "[1/4] fetching GTDB r${RELEASE} metadata"
  ( cd "$TABLES"
    curl -fSL --retry 3 -O "${GTDB}/bac120_metadata_r${RELEASE}.tsv.gz"
    WANT="bac120_metadata_r${RELEASE}\\.tsv\\.gz"
    # sp_clusters is only needed for the ANI circumscription radius, which
    # the metadata table does not carry. 49 MB, so it is opt-in.
    if [[ "$WITH_ANI_RADIUS" == "1" ]]; then
      curl -fSL --retry 3 -O "${GTDB}/auxillary_files/sp_clusters_r${RELEASE}.tsv"
      WANT="${WANT}|sp_clusters_r${RELEASE}\\.tsv"
    fi
    curl -fSL --retry 3 -O "${GTDB}/MD5SUM.txt"
    echo "      verifying checksums"
    # MD5SUM.txt lists paths relative to the release root; match on basename.
    grep -E "$WANT" MD5SUM.txt | sed 's#\./##; s#.*/##' > MD5SUM.local
    md5sum -c MD5SUM.local
  )
  mark "tables_r${RELEASE}"
fi
 
# ---- 2. filter to species representatives --------------------------------
REPS="$STAGE/${TAG}_reps_r${RELEASE}.tsv"
ACCS="$STAGE/${TAG}_rep_accessions_r${RELEASE}.txt"
if step "filter_${TAG}_r${RELEASE}"; then
  echo "[2/4] rep list already built -- skipping"
else
  echo "[2/4] filtering species reps"
  RADIUS_ARG=()
  [[ "$WITH_ANI_RADIUS" == "1" ]] && \
    RADIUS_ARG=(--sp-clusters "$TABLES/sp_clusters_r${RELEASE}.tsv")
  python3 -I "$SCRIPTS/gtdb_taxon_reps.py" "${TAXON_ARGS[@]}" "${RADIUS_ARG[@]}" \
      --metadata "$TABLES/bac120_metadata_r${RELEASE}.tsv.gz" \
      --out "$REPS" --accessions-out "$ACCS"
  mark "filter_${TAG}_r${RELEASE}"
fi
N=$(wc -l < "$ACCS")
echo "      ${N} representative genomes"
 
# ---- 3. genomes from NCBI ------------------------------------------------
# GTDB's own reps tarball is every representative in the database
# (~190k genomes); pulling ${N} by accession from NCBI is the cheap route.
if step "download_${TAG}_r${RELEASE}"; then
  echo "[3/4] genomes already downloaded -- skipping"
else
  echo "[3/4] downloading ${N} genomes from NCBI"
  datasets download genome accession \
      --inputfile "$ACCS" --include genome \
      --filename "$RAW/${TAG}_reps.zip"
  echo "      unpacking"
  rm -rf "$RAW/${TAG}/ncbi_dataset"
  mkdir -p "$RAW/${TAG}"
  unzip -q -o "$RAW/${TAG}_reps.zip" -d "$RAW/${TAG}"
  mark "download_${TAG}_r${RELEASE}"
fi
 
# ---- 4. concatenated reference + STB -------------------------------------
echo "[4/4] building reference + STB"
MISSING_ARG=()
[[ "$ALLOW_MISSING" == "1" ]] && MISSING_ARG=(--allow-missing)
python3 -I "$SCRIPTS/make_reference.py" "${MISSING_ARG[@]}" \
    --ncbi-dir "$RAW/${TAG}/ncbi_dataset/data" \
    --expected "$ACCS" \
    --out      "$REF/${TAG}_gtdb_r${RELEASE}" \
    --release  "r${RELEASE} ${TAXA_LIST[*]}"
 
cat <<EOF
 
Done.
 
  $REF/${TAG}_gtdb_r${RELEASE}.fna        reference FASTA
  $REF/${TAG}_gtdb_r${RELEASE}.stb        scaffold -> genome
  $REF/${TAG}_gtdb_r${RELEASE}.manifest   per-genome stats
  $REPS
EOF
