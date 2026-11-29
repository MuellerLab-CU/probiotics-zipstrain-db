# Reference data shared by every build under panel_db_dir (REF_DB, set in the
# Snakefile): GTDB species representatives for the configured taxa, fetched from
# NCBI and concatenated into one FASTA + STB, and the CheckM2 DIAMOND database.
# Builds read these and never write them, hence protected().
#
# All local: downloads and one concatenation, run inside the launcher's job.
# One batch `datasets` request rather than one per genome keeps NCBI load low.
#
# Changing gtdb_taxa or gtdb_include_split_taxa without a new reference_tag makes
# Snakemake want to rebuild protected files, and it stops instead.

import os
import shlex

# Relative to this file (workflow/rules/), not to the Snakefile.
ENV_REFDATA_SMK = "../envs/refdata.yaml"
ENV_CHECKM2_SMK = "../envs/checkm2.yaml"
ENV_ZIPSTRAIN_SMK = "../envs/zipstrain.yaml"

GTDB_RELEASE_DIR = str(config.get("gtdb_release_dir", f"{GTDB_RELEASE}.0"))
GTDB_BASE_URL = config.get("gtdb_base_url",
                           "https://data.ace.uq.edu.au/public/gtdb/data/releases")
GTDB_URL = f"{GTDB_BASE_URL}/release{GTDB_RELEASE}/{GTDB_RELEASE_DIR}"
GTDB_TAXA = config["gtdb_taxa"]
if isinstance(GTDB_TAXA, str):
    GTDB_TAXA = [GTDB_TAXA]
GTDB_SPLIT = bool(config.get("gtdb_include_split_taxa", False))
# Read inside the ncbi_genomes command, not passed as a param: the key file is
# a personal setting that does not affect the data, so changing it must never
# make Snakemake re-download.
config.setdefault("ncbi_api_key_file", "~/.ncbi_api_key")
ALLOW_MISSING_REF = bool(config.get("allow_missing_reference_genomes", False))

GTDB_TABLES = GTDB_DIR / "tables"
GTDB_META = GTDB_TABLES / f"bac120_metadata_r{GTDB_RELEASE}.tsv.gz"
GTDB_MD5 = GTDB_TABLES / "MD5SUM.txt"
REF_ACCS = REF_DIR / f"{REF_TAG}_rep_accessions_r{GTDB_RELEASE}.txt"
NCBI_DIR = REF_DIR / "genomes"
NCBI_DATA = NCBI_DIR / "ncbi_dataset" / "data"
NCBI_INFO = NCBI_DIR / "download_info.tsv"
REF_MANIFEST = REF_DIR / f"{REF_TAG}_gtdb_r{GTDB_RELEASE}.manifest"
CHECKM2_INFO = REF_DB / "checkm2" / "checkm2_db_info.tsv"
REF_LOGS = REF_DB / "logs"
REF_BENCH = REF_DB / "benchmarks"

localrules: gtdb_metadata, gtdb_reps, ncbi_genomes, reference, reference_fai, checkm2_db, \
            refdata_provenance


rule gtdb_metadata:
    output:
        meta = protected(GTDB_META),
        md5 = protected(GTDB_MD5),
    params:
        url = GTDB_URL,
    conda:
        ENV_REFDATA_SMK
    retries: 3
    benchmark:
        str(REF_BENCH / f"gtdb_metadata_r{GTDB_RELEASE}.tsv"),
    log:
        str(REF_LOGS / f"gtdb_metadata_r{GTDB_RELEASE}.log"),
    shell:
        r"""
        mkdir -p $(dirname {log})
        {{
          curl -fSL --retry 3 -o {output.md5}.tmp {params.url}/MD5SUM.txt
          curl -fSL --retry 3 -o {output.meta}.tmp {params.url}/$(basename {output.meta})
          # MD5SUM.txt lists release-relative paths; match on the basename.
          name=$(basename {output.meta})
          want=$(awk -v f="$name" '{{n = $2; sub(".*/", "", n); if (n == f) print $1}}' {output.md5}.tmp)
          [ -n "$want" ] || {{ echo "ERROR: $name is not listed in MD5SUM.txt" >&2; exit 1; }}
          got=$(md5sum {output.meta}.tmp | cut -d' ' -f1)
          [ "$got" = "$want" ] || {{ echo "ERROR: md5 of $name is $got, GTDB lists $want" >&2; exit 1; }}
          echo "md5 verified: $name $got"
          mv {output.md5}.tmp {output.md5}
          mv {output.meta}.tmp {output.meta}
        }} > {log} 2>&1
        """


rule gtdb_reps:
    input:
        meta = GTDB_META,
    output:
        reps = protected(GTDB_TAXONOMY),
        accs = protected(REF_ACCS),
    params:
        taxa = " ".join(f"--taxon {shlex.quote(t)}" for t in GTDB_TAXA),
        split = "--include-split-taxa" if GTDB_SPLIT else "",
        scripts = SCRIPTS,
    conda:
        ENV_REFDATA_SMK
    benchmark:
        str(REF_BENCH / f"gtdb_reps_{REF_TAG}_r{GTDB_RELEASE}.tsv"),
    log:
        str(REF_LOGS / f"gtdb_reps_{REF_TAG}_r{GTDB_RELEASE}.log"),
    shell:
        r"""
        mkdir -p $(dirname {log})
        python3 -I {params.scripts}/gtdb_taxon_reps.py {params.taxa} {params.split} \
            --metadata {input.meta} \
            --out {output.reps}.tmp --accessions-out {output.accs}.tmp > {log} 2>&1
        mv {output.reps}.tmp {output.reps}
        mv {output.accs}.tmp {output.accs}
        """


rule ncbi_genomes:
    input:
        accs = REF_ACCS,
    output:
        data = protected(directory(NCBI_DATA)),
        info = protected(NCBI_INFO),
    params:
        root = NCBI_DIR,
    conda:
        ENV_REFDATA_SMK
    retries: 3
    benchmark:
        str(REF_BENCH / f"ncbi_genomes_{REF_TAG}_r{GTDB_RELEASE}.tsv"),
    log:
        str(REF_LOGS / f"ncbi_genomes_{REF_TAG}_r{GTDB_RELEASE}.log"),
    shell:
        # The key is read inside the shell, never passed as a param or argument:
        # the profile prints shell commands, and `datasets` prints the key in its
        # usage text, so its output is masked before reaching the log.
        r"""
        mkdir -p $(dirname {log}) {params.root}
        : > {log}
        keyfile={config[ncbi_api_key_file]:q}
        keyfile="${{keyfile/#\~/$HOME}}"
        if [ -f "$keyfile" ]; then source "$keyfile"; fi
        if [ -n "${{NCBI_API_KEY:-}}" ]; then
            export NCBI_API_KEY
            echo "NCBI API key: set (${{#NCBI_API_KEY}} chars)" >> {log}
        else
            echo "WARNING: no NCBI API key ($keyfile); NCBI throttles to ~3 req/s" >> {log}
        fi
        mask=${{NCBI_API_KEY:-no-key-set}}
        rm -rf {params.root}/ncbi_dataset {params.root}/reps.zip
        datasets download genome accession \
            --inputfile {input.accs} --include genome \
            --filename {params.root}/reps.zip 2>&1 | sed "s/$mask/<NCBI_API_KEY>/g" >> {log}
        unzip -q -o {params.root}/reps.zip -d {params.root} >> {log} 2>&1
        rm -f {params.root}/reps.zip
        printf 'ncbi_download_utc\t%s\nncbi_accessions_requested\t%s\n' \
            "$(date -u +%Y-%m-%dT%H:%M:%SZ)" "$(grep -c . {input.accs})" > {output.info}
        """


rule reference:
    input:
        data = NCBI_DATA,
        accs = REF_ACCS,
    output:
        fna = protected(REFERENCE),
        stb = protected(STB),
        manifest = protected(REF_MANIFEST),
    params:
        prefix = str(REFERENCE.with_suffix("")),
        release = shlex.quote(f"r{GTDB_RELEASE} " + " ".join(GTDB_TAXA)),
        missing = "--allow-missing" if ALLOW_MISSING_REF else "",
        scripts = SCRIPTS,
    conda:
        ENV_REFDATA_SMK
    benchmark:
        str(REF_BENCH / f"reference_{REF_TAG}_r{GTDB_RELEASE}.tsv"),
    log:
        str(REF_LOGS / f"reference_{REF_TAG}_r{GTDB_RELEASE}.log"),
    shell:
        r"""
        mkdir -p $(dirname {log})
        python3 -I {params.scripts}/make_reference.py {params.missing} \
            --ncbi-dir {input.data} \
            --expected {input.accs} \
            --out      {params.prefix} \
            --release  {params.release} > {log} 2>&1
        """


rule checkm2_db:
    output:
        db = protected(CHECKM2_DB),
        info = protected(CHECKM2_INFO),
    params:
        path = REF_DB / "checkm2",
        scripts = SCRIPTS,
    conda:
        ENV_CHECKM2_SMK
    retries: 2
    benchmark:
        str(REF_BENCH / "checkm2_db.tsv"),
    log:
        str(REF_LOGS / "checkm2_db.log"),
    shell:
        # --no_write_json_db: otherwise CheckM2 records the path inside its own
        # installed package, i.e. inside the conda env. The checkm2 rule passes
        # --database_path explicitly instead.
        r"""
        mkdir -p $(dirname {log}) {params.path}
        checkm2 database --download --path {params.path} --no_write_json_db > {log} 2>&1
        python3 -I {params.scripts}/checkm2_db_verify.py \
            --db {output.db} --out {output.info} >> {log} 2>&1
        """


rule refdata_provenance:
    input:
        meta = GTDB_META,
        md5 = GTDB_MD5,
        accs = REF_ACCS,
        fna = REFERENCE,
        stb = STB,
        manifest = REF_MANIFEST,
        download = NCBI_INFO,
        checkm2 = CHECKM2_INFO,
    output:
        protected(REF_PROVENANCE),
    params:
        ref_db = REF_DB,
        release = GTDB_RELEASE,
        tag = REF_TAG,
        url = GTDB_URL,
        taxa = " ".join(shlex.quote(t) for t in GTDB_TAXA),
        split = str(GTDB_SPLIT).lower(),
        scripts = SCRIPTS,
    conda:
        ENV_REFDATA_SMK
    benchmark:
        str(REF_BENCH / f"provenance_{REF_TAG}_r{GTDB_RELEASE}.tsv"),
    log:
        str(REF_LOGS / f"provenance_{REF_TAG}_r{GTDB_RELEASE}.log"),
    shell:
        r"""
        mkdir -p $(dirname {log})
        python3 -I {params.scripts}/refdata_provenance.py \
            --ref-db {params.ref_db} \
            --gtdb-release {params.release} --gtdb-url {params.url} \
            --gtdb-taxa {params.taxa} --gtdb-include-split-taxa {params.split} \
            --reference-tag {params.tag} \
            --metadata {input.meta} --md5sum {input.md5} --accessions {input.accs} \
            --fasta {input.fna} --stb {input.stb} --ref-manifest {input.manifest} \
            --download-info {input.download} --checkm2-info {input.checkm2} \
            --out {output} > {log} 2>&1
        """


rule bowtie2_index:
    """Build the bowtie2 index of the reference, once, for every build using it.

    bowtie2-build switches to the large-index format (.bt2l) above ~4 Gbp of
    reference; that would show up here as missing outputs. A genus-level
    reference is far below it.
    """
    input:
        reference = REFERENCE,
    output:
        idx = protected(multiext(str(BT2_PREFIX), *BT2_EXT)),
    params:
        prefix = BT2_PREFIX,
    threads: int(config.get("bowtie2_build_threads", 16))
    benchmark:
        str(REF_BENCH / f"bowtie2_index_{REF_TAG}_r{GTDB_RELEASE}.tsv"),
    log:
        str(REF_LOGS / f"bowtie2_index_{REF_TAG}_r{GTDB_RELEASE}.log"),
    conda:
        ENV_ZIPSTRAIN_SMK
    shell:
        r"""
        mkdir -p $(dirname {log}) $(dirname {params.prefix})
        bowtie2-build --threads {threads} \
            {input.reference} {params.prefix} > {log} 2>&1
        """


rule reference_fai:
    """samtools index of the reference, beside it in ref_db. zipstrain and
    samtools look for <reference>.fai there; building it once here, before any
    profiling job, avoids hundreds of jobs racing to create it."""
    input:
        reference = REFERENCE,
    output:
        fai = protected(str(REFERENCE) + ".fai"),
    conda:
        ENV_ZIPSTRAIN_SMK
    benchmark:
        str(REF_BENCH / f"reference_fai_{REF_TAG}_r{GTDB_RELEASE}.tsv"),
    log:
        str(REF_LOGS / f"reference_fai_{REF_TAG}_r{GTDB_RELEASE}.log"),
    shell:
        r"""
        mkdir -p $(dirname {log})
        samtools faidx {input.reference} > {log} 2>&1
        """
