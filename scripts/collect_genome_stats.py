#!/usr/bin/env python3
"""Collect every per-sample genome_stats table into one long table, annotated
with the reference's GTDB species and the genome's metadata.

It only assembles the table: no thresholds, no ranking, no best reference.

INPUT.  profiles.csv. Each profile's genome_stats is the file beside it,
<sample>_genome_stats.parquet, which profile_one declares as an output. Only
those files are read, so a stray copy under profiles/ cannot enter the table.
A missing, unreadable or empty file is an error, and so is an accession with
more than one sample or a sample with a reference twice: a duplicate row would
make one reference look like a double mapping.

SAMPLE NAMES.  Samples are named <accession>__s<seed>__d<depth>, with the
accession's version dot flattened to an underscore:

    GCF_024341745_1__s1__d100   ->   GCF_024341745.1  seed 1  depth 100

The metadata table keys on the real accession, so a join on the raw sample
name would match nothing and give an all-null column without an error. The
name is split into accession/seed/depth and the join uses the accession.

COLUMNS (zipstrain's genome_stats, plus sample/accession/seed/depth and the
ref_* and probiotic_* annotations):
  genome              GTDB reference accession
  coverage            mean depth over the reference, not a fraction
  coverage_median     median per-site depth
  coverage_std        sd of per-site depth
  breadth             fraction of the reference with any coverage
  genome_length       reference length (bp)
  <N>x_cov_sites      sites at >= min_cov, e.g. 5x_cov_sites
  heterogeneity       fraction of covered sites carrying a minor allele
  ber                 breadth / (1 - exp(-0.883 * coverage)): observed over
                      expected breadth
  fug                 gap-uniformity statistic used in the presence call
  gap_mean, gap_std   inter-read gap statistics underlying fug
  reads_mapped        reads assigned to this reference
  presence            zipstrain's present/absent call

Files are read on a thread pool: the cost is per-file open latency on GPFS,
and polars releases the GIL while reading.
"""

from __future__ import annotations

import argparse
import os
import pathlib
import re
import sys
from concurrent.futures import ThreadPoolExecutor, as_completed

import polars as pl


# <accession>__s<seed>__d<depth>; accession captured lazily so the first "__s"
# terminates it rather than a later one.
DEFAULT_SAMPLE_RE = r"^(?P<accession>.+?)__s(?P<seed>\d+)__d(?P<depth>\d+)$"


def restore_version_dot(accession: str) -> str:
    """GCF_024341745_1 -> GCF_024341745.1

    Only the FINAL underscore is a flattened version dot; the one after GCF/GCA
    is part of the accession proper. Left alone if the tail is not numeric, so a
    name that was never flattened passes through unharmed.
    """
    head, sep, tail = accession.rpartition("_")
    if sep and tail.isdigit() and head:
        return f"{head}.{tail}"
    return accession


def parse_sample(sample: str, pattern: re.Pattern, fix_dot: bool) -> dict[str, object]:
    m = pattern.match(sample)
    if not m:
        return {"sample": sample, "accession": None, "seed": None, "depth": None}
    groups = m.groupdict()
    accession = groups.get("accession")
    if accession is not None and fix_dot:
        accession = restore_version_dot(accession)
    out: dict[str, object] = {"sample": sample, "accession": accession}
    for key in ("seed", "depth"):
        raw = groups.get(key)
        out[key] = int(raw) if raw is not None and raw.isdigit() else None
    return out


def stats_from_profile_db(profile_db: pathlib.Path, suffix: str) -> dict[str, pathlib.Path]:
    """Map sample name -> its stats file, the one beside its profile."""
    import csv
    found: dict[str, pathlib.Path] = {}
    with open(profile_db, newline="") as fh:
        for row in csv.DictReader(fh):
            sample, loc = row["profile_name"], pathlib.Path(row["profile_location"])
            if sample in found:
                sys.exit(f"ERROR: {sample} is listed twice in {profile_db}")
            path = loc.with_name(f"{sample}{suffix}")
            if not path.is_file():
                sys.exit(f"ERROR: no {path.name} beside {loc}")
            found[sample] = path
    return found


# ---------------------------------------------------------------- readers

def _read_one(sample: str, path: pathlib.Path) -> tuple[str, pl.DataFrame | None, str | None]:
    try:
        frame = pl.read_parquet(path)
    except Exception as exc:                                   # noqa: BLE001
        return sample, None, f"unreadable ({exc})"
    if frame.height == 0:
        return sample, None, "empty"
    return sample, frame, None


def read_parallel(
    stats_files: dict[str, pathlib.Path],
    jobs: int,
    sample_re: re.Pattern,
    fix_dot: bool,
) -> pl.DataFrame:
    frames: list[pl.DataFrame] = []
    problems: list[str] = []
    with ThreadPoolExecutor(max_workers=jobs) as pool:
        futures = [pool.submit(_read_one, smp, path)
                   for smp, path in sorted(stats_files.items())]
        for fut in as_completed(futures):
            sample, frame, problem = fut.result()
            if frame is None:
                problems.append(f"{sample}: {problem}")
                continue
            meta = parse_sample(sample, sample_re, fix_dot)
            frames.append(frame.with_columns(
                pl.lit(meta["sample"]).alias("sample"),
                pl.lit(meta["accession"], dtype=pl.Utf8).alias("accession"),
                pl.lit(meta["seed"], dtype=pl.Int64).alias("seed"),
                pl.lit(meta["depth"], dtype=pl.Int64).alias("depth"),
            ))
    if problems:
        sys.exit("ERROR: unusable genome_stats file(s):\n  " + "\n  ".join(sorted(problems)))
    if not frames:
        sys.exit("ERROR: no genome_stats files to read.")

    long = pl.concat(frames, how="diagonal_relaxed")
    lead = ["sample", "accession", "seed", "depth", "genome"]
    lead = [c for c in lead if c in long.columns]
    return long.select(lead + [c for c in long.columns if c not in lead]).sort(
        lead[:2] or ["sample"], maintain_order=True)


# ---------------------------------------------------------------- annotation

def read_table(path: pathlib.Path) -> pl.DataFrame:
    suffix = path.suffix.lower()
    if suffix == ".parquet":
        return pl.read_parquet(path)
    sep = "\t" if suffix in (".tsv", ".tab", ".txt") else ","
    # Everything as string: taxonomy tables are full of mixed-type columns that
    # polars otherwise guesses wrong on, and joins are on string keys anyway.
    return pl.read_csv(path, separator=sep, infer_schema_length=0)


def annotate(
    long: pl.DataFrame,
    table_path: pathlib.Path | None,
    left_key: str,
    right_key: str,
    keep: list[str] | None,
    prefix: str,
) -> pl.DataFrame:
    if table_path is None:
        return long
    if left_key not in long.columns:
        sys.exit(f"ERROR: join column {left_key!r} is not in the collected table; "
                 f"have: {', '.join(long.columns)}")
    meta = read_table(table_path)
    if right_key not in meta.columns:
        sys.exit(f"ERROR: join key {right_key!r} not in {table_path}.\n"
                 f"       columns present: {', '.join(meta.columns)}")

    # Drop the key from the carried columns; passing it explicitly would collide
    # with the rename below.
    cols = [c for c in (keep or meta.columns) if c != right_key]
    missing = [c for c in cols if c not in meta.columns]
    if missing:
        sys.exit(f"ERROR: requested columns absent from {table_path}: {missing}")
    if not cols:
        sys.exit(f"ERROR: nothing to carry over from {table_path} besides {right_key!r}.")

    dupes = meta.height - meta.select(right_key).n_unique()
    if dupes:
        print(f"  WARN  {table_path.name}: {dupes} duplicate {right_key} row(s); "
              f"keeping the first of each", file=sys.stderr)
    meta = meta.select([right_key] + cols).unique(subset=[right_key], keep="first")
    meta = meta.rename({c: f"{prefix}{c}" for c in cols})
    if right_key != left_key:
        meta = meta.rename({right_key: left_key})

    before = long.height
    out = long.join(meta, on=left_key, how="left")
    if out.height != before:
        sys.exit(f"ERROR: join on {left_key!r} changed row count {before} -> {out.height}")

    probe = f"{prefix}{cols[0]}"
    matched = out.filter(pl.col(probe).is_not_null()).select(left_key).n_unique()
    total = out.select(left_key).n_unique()
    print(f"  joined {table_path.name} on {left_key}: {matched}/{total} distinct matched")
    if matched == 0:
        print(f"    ERROR-LEVEL: nothing matched. Check that {left_key} and {right_key} "
              f"use the same accession format (dots vs underscores).", file=sys.stderr)
    elif matched < total:
        unmatched = (out.filter(pl.col(probe).is_null())
                        .select(left_key).unique().head(5).to_series().to_list())
        print(f"    unmatched examples: {unmatched}", file=sys.stderr)
    return out


# ---------------------------------------------------------------- main

def main() -> None:
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--profile-db", type=pathlib.Path, required=True,
                   help="profiles.csv; each profile's stats file sits beside it.")
    p.add_argument("--out", type=pathlib.Path, required=True,
                   help="Output path; .parquet and .tsv are both written from its stem.")
    p.add_argument("--suffix", default="_genome_stats.parquet",
                   help="Stats filename suffix (default: %(default)s).")

    p.add_argument("--jobs", "-j", type=int, default=min(8, (os.cpu_count() or 2)),
                   help="Parallel readers (default: %(default)s).")

    p.add_argument("--sample-regex", default=DEFAULT_SAMPLE_RE,
                   help="Named-group regex over the sample name. Recognises "
                        "'accession', 'seed', 'depth'. Default: %(default)s")
    p.add_argument("--no-version-dot", action="store_true",
                   help="Do not restore the accession's version dot "
                        "(GCF_024341745_1 -> GCF_024341745.1).")

    p.add_argument("--gtdb-taxonomy", type=pathlib.Path,
                   help="Table mapping GTDB reference accession -> taxonomy.")
    p.add_argument("--gtdb-key", default="ncbi_accession",
                   help="Accession column in the GTDB table (default: %(default)s).")
    p.add_argument("--gtdb-cols", nargs="*", default=["species"],
                   help="Columns to carry over (default: %(default)s). "
                        "Pass with no values to take every non-key column.")

    p.add_argument("--sample-metadata", type=pathlib.Path,
                   help="Table mapping probiotic accession -> species/subspecies.")
    p.add_argument("--sample-key", default="assembly_accession",
                   help="Accession column in the metadata table (default: %(default)s).")
    p.add_argument("--sample-cols", nargs="*", default=["species_subsp"],
                   help="Columns to carry over (default: %(default)s). "
                        "Pass with no values to take every non-key column.")
    p.add_argument("--sample-join-col", default="accession",
                   choices=("accession", "sample"),
                   help="Which collected column to join the metadata on "
                        "(default: %(default)s -- the parsed accession, since "
                        "'sample' carries the __s__d suffix and would match nothing).")
    args = p.parse_args()

    if not args.profile_db.is_file():
        sys.exit(f"ERROR: not a file: {args.profile_db}")
    if args.jobs < 1:
        sys.exit("ERROR: --jobs must be >= 1")
    try:
        sample_re = re.compile(args.sample_regex)
    except re.error as exc:
        sys.exit(f"ERROR: bad --sample-regex: {exc}")
    fix_dot = not args.no_version_dot

    stats_files = stats_from_profile_db(args.profile_db, args.suffix)
    if not stats_files:
        sys.exit(f"ERROR: {args.profile_db} lists no profiles")
    print(f"  {len(stats_files)} sample(s); reading with {args.jobs} thread(s)")

    parquet_out = args.out.with_suffix(".parquet")
    tsv_out = args.out.with_suffix(".tsv")

    long = read_parallel(stats_files, args.jobs, sample_re, fix_dot)
    print(f"  long table: {long.height} rows x {long.width} cols")
    print(f"  samples: {long.select('sample').n_unique()}   "
          f"references: {long.select('genome').n_unique()}")

    unparsed = long.filter(pl.col("accession").is_null()).select("sample").unique()
    if unparsed.height:
        names = unparsed.head(5).to_series().to_list()
        sys.exit(f"ERROR: {unparsed.height} sample name(s) did not match "
                 f"--sample-regex, so their accession is unknown: {names}")
    multi = (long.group_by("accession").agg(pl.col("sample").n_unique().alias("n"))
                 .filter(pl.col("n") > 1))
    if multi.height:
        sys.exit(f"ERROR: {multi.height} accession(s) have more than one sample, e.g. "
                 f"{multi.head(5)['accession'].to_list()}. Presence is decided per "
                 f"accession, so each must have exactly one sample.")
    dup = long.group_by(["sample", "genome"]).len().filter(pl.col("len") > 1)
    if dup.height:
        sys.exit(f"ERROR: {dup.height} sample x reference pair(s) appear more than "
                 f"once, e.g. {dup.head(5).rows()}")

    if "seed" in long.columns:
        seeds = sorted(x for x in long.select("seed").unique().to_series().to_list()
                       if x is not None)
        depths = sorted(x for x in long.select("depth").unique().to_series().to_list()
                        if x is not None)
        print(f"  seeds: {seeds}   depths: {depths}")

    # genome_stats holds only references with some coverage, so row counts per
    # sample differ legitimately.
    counts = long.group_by("sample").len().select("len").to_series()
    print(f"  references per sample: min {counts.min()}  median "
          f"{counts.median():.0f}  max {counts.max()}")
    if counts.min() == counts.max():
        print("    (identical across samples -- so every reference is represented "
              "for every sample)")

    long = annotate(long, args.gtdb_taxonomy, "genome", args.gtdb_key,
                    args.gtdb_cols or None, prefix="ref_")
    long = annotate(long, args.sample_metadata, args.sample_join_col, args.sample_key,
                    args.sample_cols or None, prefix="probiotic_")

    parquet_out.parent.mkdir(parents=True, exist_ok=True)
    long.write_parquet(parquet_out, compression="zstd")
    long.write_csv(tsv_out, separator="\t")
    print(f"\nwrote {parquet_out}  ({parquet_out.stat().st_size / 2**20:.1f} MiB)")
    print(f"wrote {tsv_out}  ({tsv_out.stat().st_size / 2**20:.1f} MiB)")
    print("\ncolumns:")
    for name, dtype in zip(long.columns, long.dtypes):
        nulls = long.select(pl.col(name).is_null().sum()).item()
        print(f"  {name:30s} {str(dtype):10s}{f'   ({nulls} null)' if nulls else ''}")


if __name__ == "__main__":
    main()
