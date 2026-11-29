#!/usr/bin/env python3
"""How do mapping and profiling resources scale with their input?

Reads the Snakemake benchmarks of a finished build and pairs each job with the
size of its input:
  bowtie2_map   both FASTQs   <build>/fastq/<sample>_1.fq.gz + _2.fq.gz
  profile_one   the BAM       <build>/mapped/<sample>.bam
For wall time and peak memory it fits  value = intercept + slope * input_GB
by least squares and prints the fit, its R^2, the largest job, and comment
lines for workflow/slurm/config.yaml. Standard library only.

  python3 dev/resource_fit.py <panel_db_dir>/<panel_name>

The numbers hold for the threads the build used (set-threads in the profile).
"""
import csv
import pathlib
import statistics
import sys

RULES = {
    "bowtie2_map": lambda base, s: [base / "fastq" / f"{s}_1.fq.gz", base / "fastq" / f"{s}_2.fq.gz"],
    "profile_one": lambda base, s: [base / "mapped" / f"{s}.bam"],
}
INPUT_LABEL = {"bowtie2_map": "FASTQ (both mates, gzipped)", "profile_one": "BAM"}


def fit(x, y):
    """Least-squares line y = a + b*x, and R^2."""
    mx, my = statistics.fmean(x), statistics.fmean(y)
    sxx = sum((xi - mx) ** 2 for xi in x)
    if sxx == 0:
        return my, 0.0, float("nan")
    b = sum((xi - mx) * (yi - my) for xi, yi in zip(x, y)) / sxx
    a = my - b * mx
    ss_res = sum((yi - (a + b * xi)) ** 2 for xi, yi in zip(x, y))
    ss_tot = sum((yi - my) ** 2 for yi in y)
    return a, b, (1 - ss_res / ss_tot) if ss_tot else float("nan")


def load(base: pathlib.Path, rule: str):
    pts = []
    for f in sorted((base / "benchmarks" / rule).glob("*.tsv")):
        sample = f.stem
        with open(f, newline="") as fh:
            row = next(csv.DictReader(fh, delimiter="\t"), None)
        inputs = RULES[rule](base, sample)
        if row is None or not all(p.is_file() for p in inputs):
            continue
        try:
            s, rss = float(row["s"]), float(row["max_rss"])
        except ValueError:          # "-" when Snakemake could not measure
            continue
        gb = sum(p.stat().st_size for p in inputs) / 2**30
        pts.append((sample, gb, s, rss))
    return pts


def main() -> None:
    if len(sys.argv) != 2:
        sys.exit(__doc__)
    base = pathlib.Path(sys.argv[1])
    for rule in RULES:
        pts = load(base, rule)
        print(f"\n=== {rule}  ({len(pts)} jobs; input = {INPUT_LABEL[rule]})")
        if len(pts) < 3:
            print("  too few jobs with both a benchmark and an input file to fit")
            continue
        gb = [p[1] for p in pts]
        print(f"  input size: median {statistics.median(gb):.2f} GB, max {max(gb):.2f} GB")
        lines = []
        for col, idx, unit in (("wall time", 2, "s"), ("peak memory", 3, "MB")):
            v = [p[idx] for p in pts]
            a, b, r2 = fit(gb, v)
            big = max(pts, key=lambda p: p[idx])
            print(f"  {col}: {a:.0f} {unit} + {b:.0f} {unit} per GB of input  (R^2 {r2:.2f}); "
                  f"median {statistics.median(v):.0f} {unit}, max {big[idx]:.0f} {unit} "
                  f"({big[0]}, {big[1]:.2f} GB)")
            lines.append((col, a, b, r2, unit))
        print("  comment lines for workflow/slurm/config.yaml:")
        print(f"  # {rule}: measured over {len(pts)} jobs; input = {INPUT_LABEL[rule]}")
        for col, a, b, r2, unit in lines:
            print(f"  #   {col} ~ {a:.0f} {unit} + {b:.0f} {unit}/GB  (R^2 {r2:.2f})")
        print(f"  #   inputs here: median {statistics.median(gb):.2f} GB, max {max(gb):.2f} GB; "
              f"extrapolate beyond that with care")


if __name__ == "__main__":
    main()
