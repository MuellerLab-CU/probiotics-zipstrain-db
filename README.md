# probiotics-zipstrain-db

Builds a zipstrain (bioconda `zipstrain`) reference database
from probiotic genomes, for strain-level typing with
[bifido-typer](https://github.com/MuellerLab-CU/bifido-typer). One Snakemake
workflow, launched by one sbatch script on a Slurm cluster.

Built and tested for *Bifidobacterium* (database v1.0.2, zipstrain 2.0.0).
Taxon rules are config-driven but unproven for other taxa.

You provide the genomes; the pipeline does not fetch them. Reference data
(GTDB representatives, the CheckM2 database) is downloaded once and cached.

## What it does

| stage | rules | output |
|---|---|---|
| reference data | `gtdb_metadata`, `gtdb_reps`, `ncbi_genomes`, `reference`, `bowtie2_index`, `checkm2_db` | GTDB species representatives for the taxon (with GTDB's split genera), one FASTA + STB + bowtie2 index; cached in `<panel_db_dir>/ref_db/` |
| 1. quality control | `check_inputs`, `checkm2`, `qc_preprocess` | tiered genomes (Tier1/Tier2/Rejected, with reasons); `qc/included_genome_meta.tsv` |
| 2. reads → profiles | `simulate`, `bowtie2_map`, `profile_assets`, `profile_one`, `profile_db` | near-error-free simulated reads per genome (ART, one depth, one seed), competitive mapping to the whole reference, one zipstrain profile per genome |
| 3. presence and groups | `genome_stats_long`, `presence_exclusions`, `species_groups` | each genome's present references; excluded genomes with reasons; one group per GTDB reference |
| 4. stores | `species_store` | a zipstrain matrix store per group with ≥ 2 members (every member, not one per cluster) |
| database | `database`, `dbcheck`, `archive` | `database/<name>-v<version>/`, checked, then `<name>-v<version>.tar.zst` + `SHA256SUMS` |

**Exclusions.** Rule A: a genome with no present reference cannot be
detected by the panel. Rule B: a genome with several present references is
excluded if every one of them is also the only reference of some other genome,
because a mixture of those genomes looks the same. Each excluded genome and
its reason is in `tables/presence_exclusions.tsv`.

**`dbcheck` is the last check before archiving, and the build stops if it fails.**
It checks the file set, the manifest (one writer, tabs, no duplicate keys,
required keys and types), that no path is absolute and no build path or
account name appears anywhere, all checksums, the reference and profiling
hashes, and that every store holds exactly its group's members with every
pair computed. A published Zenodo version cannot be deleted, so nothing is
archived until this passes.

## Setup

```bash
conda env create -f snakemake.yaml          # the launcher's environment, once
cp config/run_build_cpu.yaml config/run_build_cpu.local.yaml   # gitignored
# fill in every CHANGE_ME
```

Each rule's environment is built by Snakemake from `workflow/envs/`:
zipstrain 2.0.0, bowtie2 2.5.5, samtools 1.24 (`zipstrain.yaml`), ART
(`simulate.yaml`), CheckM2 1.1.0 (`checkm2.yaml`), ncbi-datasets
(`refdata.yaml`), zstd (`archive.yaml`).

**Inputs** (`probiotics_dir`, `candidate_metadata`): one uncompressed FASTA
per genome named `<assembly_accession>.fna`, and a TSV with one row per
genome: `assembly_accession`, `assembly_level`, `n_contigs`, `contig_n50`,
`total_length`, `species` (and `organism_name` if subspecies rules are used).
Strain names come from `user_strain_name`, then `strain`, then the accession;
`strain_name_source` records which.

## Configuration

Two files. The **run config** holds paths, simulation, mapping, profiling,
store and database settings; it is commented key by key. The **taxon config**
(`config/taxa/bifidobacterium.yaml`, named by `taxon_config`) holds what is
specific to the taxon: GTDB taxa, whether to include split genera, the QC
tier thresholds, subspecies rules. A new taxon needs a new taxon file and a
new `reference_tag`; the workflow itself is unchanged. Both files are checked
against `workflow/schemas/` before anything runs.

Settings frozen into every store (`min_cov`, `ani_method`,
`species_calculate`, `species_matrix_kernel`) must be matched by every query
run, or zipstrain refuses the store. Changing them rebuilds every store.

## Run

```bash
# the plan, in seconds; submits nothing
bash slurms/run_snakemake.sbatch --configfile config/run_build_cpu.local.yaml --dry-run

# the build: this job submits every rule as its own Slurm job and waits
sbatch --chdir="$PWD" slurms/run_snakemake.sbatch --configfile config/run_build_cpu.local.yaml
```

Options: `--name NAME` builds into `<panel_db_dir>/NAME` without editing the
config; `--unlock` clears a stale lock; anything after `--` goes to Snakemake
(a target, `--rerun-incomplete`, …). Per-rule threads, memory and time are in
`workflow/slurm/config.yaml`; `set-threads` there overrides each rule's
`threads:`. Edit the `#SBATCH` lines of the launcher for your cluster.

The build directory is `<panel_db_dir>/<panel_name>/`: `qc/`, `fastq/`,
`mapped/`, `profiles/`, `analysis/`, `species_groups/`, `database/`, `logs/`,
`benchmarks/`, `results/` (a per-rule resource report).

Run it from a clean checkout of a commit. The manifest records the commit
(`pipeline_commit`), and `dbcheck` refuses `-dirty`. A new commit reassembles
the database and reruns `dbcheck` and `archive`; nothing upstream reruns.

## The database

```
<name>-v<version>/
├── manifest.tsv          every setting, version and count of the build (74 keys)
├── CHECKSUMS             sha256 of every other file (sha256sum -c format)
├── profiles.csv          profile_name,profile_location (relative)
├── reference/            FASTA, .fai, .stb, bowtie2 index
├── assets/               genomes_bed_file.bed, genome_lengths.parquet,
│                         null_model.parquet, gene_info.parquet,
│                         profiling_contract.json
├── tables/               species_groups.tsv, typing_genome_meta.tsv,
│                         included_genome_meta.tsv, presence_exclusions.tsv,
│                         double_mapping_report.tsv
├── stores/<group_id>/    matrix_db.h5, matrix_compare.duckdb,
│                         reference_cleaned.stb, within_group.parquet
└── profiles/             per ship_profiles (default: members of storeless groups)
```

Queries must be profiled with the same zipstrain version against the shipped
reference and `assets/`; `profiling_contract.json` holds the hashes every
profile must carry. zipstrain 2.0 does not read 1.x profiles or databases.

## Publishing

The pipeline stops at the checked archive; uploading is a separate, manual
step. To put the database on Zenodo, follow [utils/zenodo.md](utils/zenodo.md).

## Acknowledgements

Developed with Claude Code (Anthropic), which wrote much of the workflow, its
checks and the Zenodo script. The author directed the design, reviewed every
change before it was committed, and ran and checked each pipeline step on the
full *Bifidobacterium* build (819 genomes) on CURC Alpine.
