# Compare zipstrain's Python and Rust profiling backends on real BAMs from a
# build, as Slurm jobs through the normal launcher and profile:
#
#   sbatch --chdir="$PWD" slurms/run_snakemake.sbatch \
#          --snakefile dev/backend_check.smk \
#          --configfile config/run_build_cpu.local.yaml -- --config backend_check_n=10
#   cat <panel_db_dir>/<panel_name>/dev/backend_check/backend_check.tsv
#
# Needs mapping to be done (it reads mapped/samples.txt). Picks
# backend_check_n samples spread over the BAM-size range, builds the profiling
# assets once, profiles each sample with both backends (--no-snvs, as the build
# will, and the same threads), and reports per sample whether the outputs agree
# and how long each took. One extra Python run without assets checks that
# zipstrain's own asset generation matches the assets built here.

import csv
import os
from pathlib import Path

import yaml

N = int(config.get("backend_check_n", 10))
THREADS = int(config.get("backend_check_threads", 4))
BACKENDS = ["python", "rust_profiler"]

_taxon = yaml.safe_load(open(config["taxon_config"]))
_tag, _rel = _taxon["reference_tag"], str(config["gtdb_release"])
REF_DIR = Path(config["panel_db_dir"]) / "ref_db" / f"gtdb_r{_rel}" / _tag
REFERENCE = REF_DIR / f"{_tag}_gtdb_r{_rel}.fna"
STB = REF_DIR / f"{_tag}_gtdb_r{_rel}.stb"
BASE = Path(config["panel_db_dir"]) / config["panel_name"]
OUT = BASE / "dev" / "backend_check"
ASSETS = OUT / "assets"


def _select():
    """backend_check_n samples at evenly spaced ranks of BAM size."""
    with open(BASE / "mapped" / "samples.txt", newline="") as fh:
        rows = [(r["sample_name"], r["bamfile"]) for r in csv.DictReader(fh)]
    rows.sort(key=lambda r: os.path.getsize(r[1]))
    if len(rows) <= N:
        return dict(rows)
    idx = sorted({round(i * (len(rows) - 1) / (N - 1)) for i in range(N)}) if N > 1 else [len(rows) // 2]
    return dict(rows[i] for i in idx)


SAMPLES = _select()
ENVS = {"python": "../workflow/envs/zipstrain.yaml",
        "rust_profiler": "../workflow/envs/zipstrain_rust.yaml"}
ASSET_FILES = ["genomes_bed_file.bed", "genome_lengths.parquet",
               "null_model.parquet", "profiling_contract.json"]

localrules: all, report

wildcard_constraints:
    sample = "|".join(map(str, SAMPLES)) or "none",
    backend = "|".join(BACKENDS),


rule all:
    input:
        OUT / "backend_check.tsv",
        OUT / "backend_check_summary.txt",


rule assets:
    """The four assets the build passes to every profile job."""
    input:
        reference = REFERENCE,
        stb = STB,
    output:
        [ASSETS / f for f in ASSET_FILES],
    params:
        out = ASSETS,
    conda:
        ENVS["python"]
    resources:
        mem_mb=8000, runtime=60
    shell:
        r"""
        python -I -c "
from zipstrain.profile import prepare_profiling_assets
prepare_profiling_assets(reference_fasta='{input.reference}', stb_file='{input.stb}',
                         output_dir='{params.out}')"
        """


rule profile:
    input:
        bam = lambda w: SAMPLES[w.sample],
        reference = REFERENCE,
        stb = STB,
        assets = [ASSETS / f for f in ASSET_FILES],
    # Declared one level above where zipstrain writes (<run-dir>/<sample>/): if
    # Snakemake pre-creates that folder, zipstrain leaves its results in
    # intermediate_files/ instead. Moved here once found, as profile_one does.
    output:
        profile = OUT / "{backend}" / "{sample}" / "{sample}_profile.parquet",
        stats = OUT / "{backend}" / "{sample}" / "{sample}_genome_stats.parquet",
    params:
        rundir = lambda w: OUT / w.backend / w.sample,
        assets = ASSETS,
    threads: THREADS
    resources:
        mem_mb=8000, runtime=60
    benchmark:
        OUT / "benchmarks" / "{backend}" / "{sample}.tsv",
    log:
        OUT / "logs" / "{backend}" / "{sample}.log",
    conda:
        lambda w: ENVS[w.backend]
    shell:
        r"""
        mkdir -p {params.rundir}
        printf 'sample_name,bamfile\n%s,%s\n' {wildcards.sample} {input.bam} > {params.rundir}/sample.csv
        zipstrain profile \
            --input-table        {params.rundir}/sample.csv \
            --reference-fasta    {input.reference} \
            --stb-file           {input.stb} \
            --bed-file           {params.assets}/genomes_bed_file.bed \
            --genome-length-file {params.assets}/genome_lengths.parquet \
            --null-model         {params.assets}/null_model.parquet \
            --profiling-contract {params.assets}/profiling_contract.json \
            --backend {wildcards.backend} --threads {threads} --no-snvs \
            --run-dir {params.rundir} > {log} 2>&1
        for kind in profile genome_stats; do
            f=$(find {params.rundir} -name "{wildcards.sample}_${{kind}}.parquet" \
                    -not -path "*profiling_assets*" -print -quit)
            [ -n "$f" ] || {{ echo "ERROR: no ${{kind}} parquet for {wildcards.sample}" >&2; exit 1; }}
            dest={params.rundir}/{wildcards.sample}_${{kind}}.parquet
            [ "$f" = "$dest" ] || mv "$f" "$dest"
        done
        """


rule auto_assets:
    """One Python profile with no assets passed, so zipstrain builds its own."""
    input:
        bam = lambda w: SAMPLES[next(iter(SAMPLES))],
        reference = REFERENCE,
        stb = STB,
    output:
        [OUT / "auto" / "profiling_assets" / f for f in ASSET_FILES],
    params:
        rundir = OUT / "auto",
        sample = next(iter(SAMPLES)),
    threads: THREADS
    resources:
        mem_mb=8000, runtime=60
    log:
        OUT / "logs" / "auto_assets.log",
    conda:
        ENVS["python"]
    shell:
        r"""
        mkdir -p {params.rundir}
        printf 'sample_name,bamfile\n%s,%s\n' {params.sample} {input.bam} > {params.rundir}/sample.csv
        zipstrain profile --input-table {params.rundir}/sample.csv \
            --reference-fasta {input.reference} --stb-file {input.stb} \
            --threads {threads} --no-snvs --run-dir {params.rundir} > {log} 2>&1
        """


rule report:
    input:
        profiles = expand(str(OUT / "{backend}" / "{sample}" / "{sample}_profile.parquet"),
                          backend=BACKENDS, sample=SAMPLES),
        auto = [OUT / "auto" / "profiling_assets" / f for f in ASSET_FILES],
        assets = [ASSETS / f for f in ASSET_FILES],
    output:
        table = OUT / "backend_check.tsv",
        summary = OUT / "backend_check_summary.txt",
    params:
        script = str(Path(workflow.basedir) / "backend_check_report.py"),
        out = OUT,
        samples = ",".join(SAMPLES),
        bams = ",".join(SAMPLES.values()),
        files = ",".join(ASSET_FILES),
    conda:
        ENVS["python"]
    shell:
        r"""
        python -I {params.script} \
            --out-dir {params.out} --samples {params.samples} --bams {params.bams} \
            --asset-files {params.files} --table {output.table} --summary {output.summary}
        """
