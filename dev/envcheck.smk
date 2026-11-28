# Preflight: one Slurm job per environment, through the real launcher and
# profile. Each job activates its env with `conda:` and records what it finds.
#
#   mkdir -p logs
#   sbatch --chdir="$PWD" slurms/run_snakemake.sbatch \
#          --snakefile dev/envcheck.smk \
#          --configfile config/run_build_cpu.local.yaml --name envcheck -- --sdm conda
#   cat envcheck/*.txt
#
# Passing means: the profile submits, compute nodes find conda, activation works
# under Snakemake's `set -euo pipefail`, and each env's tools run on a compute node.
#
# Version lines use `sed -n 1p`, never `| head -1`: head exits early, the writer
# gets SIGPIPE, and pipefail fails the rule.

OUT = "envcheck"
ENVS = ["zipstrain", "simulate", "refdata", "checkm2"]

localrules: all


rule all:
    input:
        expand(f"{OUT}/{{env}}.txt", env=ENVS),


# Common header: proves the job ran under Slurm, on which node, in which env.
HEADER = r"""
echo "slurm_job   ${{SLURM_JOB_ID:-none}}"
echo "host        $(hostname)"
echo "env prefix  ${{CONDA_PREFIX:-unset}}"
echo "python      $(command -v python || echo none)"
"""


rule env_zipstrain:
    output: f"{OUT}/zipstrain.txt"
    conda: "../workflow/envs/zipstrain.yaml"
    resources: mem_mb=4000, runtime=15
    shell:
        "{{ " + HEADER + r"""
        zipstrain --version
        bowtie2 --version | sed -n 1p
        samtools --version | sed -n 1p
        python -c "import duckdb, pandas, pyarrow, polars, numpy, h5py; \
print('duckdb', duckdb.__version__, '| pandas', pandas.__version__, \
'| pyarrow', pyarrow.__version__, '| polars', polars.__version__, \
'| numpy', numpy.__version__, '| h5py', h5py.__version__)"
        }} > {output}.tmp
        mv {output}.tmp {output}
        """


rule env_simulate:
    output: f"{OUT}/simulate.txt"
    conda: "../workflow/envs/simulate.yaml"
    resources: mem_mb=2000, runtime=15
    shell:
        "{{ " + HEADER + r"""
        command -v art_illumina
        # art_illumina with no arguments prints usage and exits non-zero.
        {{ art_illumina || true; }} 2>&1 | sed -n '/Version/p'
        pigz --version 2>&1 | sed -n 1p
        }} > {output}.tmp
        mv {output}.tmp {output}
        """


rule env_refdata:
    output: f"{OUT}/refdata.txt"
    conda: "../workflow/envs/refdata.yaml"
    resources: mem_mb=2000, runtime=15
    shell:
        "{{ " + HEADER + r"""
        datasets --version
        curl --version | sed -n 1p
        unzip -v | sed -n 1p
        }} > {output}.tmp
        mv {output}.tmp {output}
        """


rule env_checkm2:
    output: f"{OUT}/checkm2.txt"
    conda: "../workflow/envs/checkm2.yaml"
    resources: mem_mb=4000, runtime=15
    shell:
        "{{ " + HEADER + r"""
        checkm2 --version
        diamond version
        # Importing tensorflow on a compute node catches CPU-instruction mismatches
        # before the 12 h CheckM2 job does.
        python -c "import tensorflow, lightgbm, sklearn, numpy; \
print('tensorflow', tensorflow.__version__, '| lightgbm', lightgbm.__version__, \
'| sklearn', sklearn.__version__, '| numpy', numpy.__version__)"
        }} > {output}.tmp
        mv {output}.tmp {output}
        """
