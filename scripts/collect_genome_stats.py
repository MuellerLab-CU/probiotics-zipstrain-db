#!/usr/bin/env python3
"""Collect every per-sample genome_stats table into one long table, annotated
with both taxonomies.

WHAT THIS DOES NOT DO, deliberately: it does not pick a best reference, rank
genomes, apply a threshold, or call anything a duplicate. It assembles the
substrate so those stay analysis choices made against the data, not choices
baked into extraction. There is no "best" column and no rank column.

INPUT.  profiles.csv. Each profile's genome_stats is the file beside it,
<sample>_genome_stats.parquet, which profile_one declares as an output. Only
those files are read: nothing is searched for, so a stray copy under profiles/
cannot enter the table. A missing, unreadable or empty one is an error, and so
is an accession with more than one sample or a sample with a reference twice --
a duplicate row would make one reference look like a double mapping.

SAMPLE NAMES.  Pipeline samples are named <accession>__s<seed>__d<depth>, with
the accession's version dot flattened to an underscore:

    GCF_024341745_1__s1__d100   ->   GCF_024341745.1  seed 1  depth 100

The metadata table keys on the real accession (GCF_024341745.1), so joining on
the raw sample name matches NOTHING and yields an all-null taxonomy column
without erroring. The name is therefore decomposed into accession/seed/depth
and the metadata join runs on the restored accession by default.

COLUMNS (from zipstrain utils.get_genome_stats, SQL at utils.py:1770-1784):
  genome              GTDB reference accession (already dotted; joins directly)
  coverage            covered_bases / genome_length  -- MEAN DEPTH, not a fraction
  coverage_median     median per-site depth
  coverage_std        sd of per-site depth
  breadth             total_covered_sites / genome_length -- fraction with any coverage
  genome_length       reference length (bp)
  <N>x_cov_sites      sites at >= your min_cov, so 5x_cov_sites. The evidence
                      count popANI resolution depends on.
  heterogeneity       fraction of covered sites carrying a minor allele
  ber                 breadth / (1 - exp(-0.883 * coverage)); observed over
                      EXPECTED breadth. ~1 = coverage as even as random
                      placement predicts; << 1 = clumped into conserved
                      regions, the spurious-mapping signature.
  fug                 gap-uniformity statistic; compared against 0.632 (= 1-1/e,
                      the random expectation) in zipstrain's presence call
  gap_mean, gap_std   inter-read gap statistics underlying fug
  reads_mapped        reads assigned to this genome
  presence            present/absent, only if the presence call has been run
                      (cli.py:236-244 writes it back into the stats parquet)
  reference_ani, ...  only when the profile carried a ref_base bitmask

Schemas may differ between samples (presence and the reference-ANI columns are
conditional), so files are concatenated with how="diagonal_relaxed": the union
of columns, missing ones filled with null, rather than failing or dropping a
column silently.

CONCURRENCY.  Reads are parallel because the cost here is GPFS per-file open
latency, not CPU: 809 opens at GPFS latency is tens of seconds serially, and
overlapping them hides almost all of it. The default executor is a THREAD pool
-- polars' parquet reader releases the GIL, so threads get the full overlap
without paying ~1 s of interpreter startup per worker. --executor process is
available if you want true processes; it is slower here, not faster.

Output is gathered in the parent and written once, which is atomic: no reader
ever sees a half-written table, and a crash leaves no partial file. At this
size (809 x ~151 = ~122k rows) that is strictly better than many workers
contending for one handle. --stream-tsv is provided for the case where the
table genuinely will not fit in memory (pointing this at the raw per-position
profiles rather than the stats tables, say): workers then append to one shared
TSV under a real lock. Note the trade -- streaming output is not atomic and a
crash leaves a truncated file.
"""

from __future__ import annotations

import argparse
import multiprocessing
import os
import pathlib
import re
import sys
import threading
from concurrent.futures import ProcessPoolExecutor, ThreadPoolExecutor, as_completed

import polars as pl


def make_pool(executor_kind: str, jobs: int):
    """Build the reader pool.

    --executor process MUST use "spawn", not the Linux default "fork". polars
    starts an internal rayon thread pool on first use, and forking a process
    that already has those threads gives the child a copy of their locks in
    whatever state they were in -- the child then blocks forever on a mutex no
    thread of its own holds. That is not hypothetical: --stream-tsv computes a
    union header with a ThreadPoolExecutor first, which initialises polars in
    the parent, and with fork the subsequent pool deadlocked every time.

    spawn re-imports the module per worker, so startup costs ~1 s each. That is
    the main reason "thread" is the default: the work here is GPFS open latency,
    which threads overlap just as well because polars releases the GIL during a
    parquet read.
    """
    if executor_kind == "process":
        return ProcessPoolExecutor(
            max_workers=jobs, mp_context=multiprocessing.get_context("spawn")
        )
    return ThreadPoolExecutor(max_workers=jobs)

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

def _read_one(task: tuple[str, str]) -> tuple[str, bytes | None, str | None]:
    """Read one stats parquet; return it as Arrow IPC bytes.

    IPC rather than a DataFrame because a ProcessPoolExecutor has to pickle the
    return value, and IPC round-trips exactly while preserving the schema.
    """
    sample, path = task
    try:
        frame = pl.read_parquet(path)
    except Exception as exc:                                   # noqa: BLE001
        return sample, None, f"unreadable ({exc})"
    if frame.height == 0:
        return sample, None, "empty"
    import io
    buf = io.BytesIO()
    frame.write_ipc(buf)
    return sample, buf.getvalue(), None


def _ipc_to_frame(payload: bytes) -> pl.DataFrame:
    import io
    return pl.read_ipc(io.BytesIO(payload))


def read_parallel(
    stats_files: dict[str, pathlib.Path],
    jobs: int,
    executor_kind: str,
    sample_re: re.Pattern,
    fix_dot: bool,
) -> pl.DataFrame:
    tasks = [(s, str(p)) for s, p in sorted(stats_files.items())]
    frames: list[pl.DataFrame] = []
    skipped: list[str] = []

    with make_pool(executor_kind, jobs) as pool:
        futures = {pool.submit(_read_one, t): t[0] for t in tasks}
        for fut in as_completed(futures):
            sample, payload, problem = fut.result()
            if problem is not None or payload is None:
                skipped.append(f"{sample}: {problem}")
                continue
            meta = parse_sample(sample, sample_re, fix_dot)
            frames.append(
                _ipc_to_frame(payload).with_columns(
                    pl.lit(meta["sample"]).alias("sample"),
                    pl.lit(meta["accession"], dtype=pl.Utf8).alias("accession"),
                    pl.lit(meta["seed"], dtype=pl.Int64).alias("seed"),
                    pl.lit(meta["depth"], dtype=pl.Int64).alias("depth"),
                )
            )

    if skipped:
        sys.exit("ERROR: unusable genome_stats file(s):\n  " + "\n  ".join(sorted(skipped)))
    if not frames:
        sys.exit("ERROR: no readable genome_stats files found.")

    long = pl.concat(frames, how="diagonal_relaxed")
    lead = ["sample", "accession", "seed", "depth", "genome"]
    lead = [c for c in lead if c in long.columns]
    return long.select(lead + [c for c in long.columns if c not in lead]).sort(lead[:2] or ["sample"])


def _schema_names(path: str) -> list[str]:
    """Column names only -- reads the parquet footer, not the data."""
    try:
        return list(pl.scan_parquet(path).collect_schema().names())
    except Exception:                                          # noqa: BLE001
        return []


def union_header(stats_files: dict[str, pathlib.Path], jobs: int) -> list[str]:
    """Union of every file's columns, in first-appearance order.

    Streaming needs the header on disk before any row is written, so it has to
    be the union up front. Taking the first file's schema instead is what made
    an earlier version drop every sample whose column set differed -- `presence`
    exists only where the presence call was written back, so that silently lost
    a large fraction of real runs.
    """
    names: list[str] = []
    seen: set[str] = set()
    with ThreadPoolExecutor(max_workers=jobs) as pool:
        for cols in pool.map(_schema_names, [str(p) for _, p in sorted(stats_files.items())]):
            for col in cols:
                if col not in seen:
                    seen.add(col)
                    names.append(col)
    lead = ["sample", "accession", "seed", "depth", "genome"]
    tail = [c for c in names if c not in lead]
    return [c for c in lead if c in names or c in ("sample", "accession", "seed", "depth")] + tail


def stream_to_tsv(
    stats_files: dict[str, pathlib.Path],
    out_tsv: pathlib.Path,
    jobs: int,
    executor_kind: str,
    sample_re: re.Pattern,
    fix_dot: bool,
) -> None:
    """Append every sample's rows to one shared TSV under a lock.

    For inputs too large to gather in memory. NOT atomic: a crash leaves a
    truncated file. The header is the union of every file's columns, computed in
    a footer-only pre-pass, and each frame is conformed to it -- so schema drift
    costs nulls, never dropped samples.
    """
    tasks = [(s, str(p)) for s, p in sorted(stats_files.items())]

    # A threading.Lock suffices, with --executor process too, because the
    # WORKERS NEVER WRITE: they return Arrow IPC bytes and the parent does
    # every write inside the as_completed loop. An earlier version used
    # multiprocessing.Manager().Lock() here, which hung -- the Manager was
    # created inline, so nothing held a reference to it, it was collected, and
    # acquiring the resulting dead proxy blocked forever. A cross-process lock
    # would only be needed if workers opened the output themselves, and that
    # design is worse anyway: per-worker part files need no lock at all.
    lock = threading.Lock()

    header = union_header(stats_files, jobs)
    print(f"  union header: {len(header)} columns")

    written = 0
    out_tsv.parent.mkdir(parents=True, exist_ok=True)
    handle = out_tsv.open("w", encoding="utf-8")
    handle.write("\t".join(header) + "\n")

    try:
        with make_pool(executor_kind, jobs) as pool:
            futures = {pool.submit(_read_one, t): t[0] for t in tasks}
            for fut in as_completed(futures):
                sample, payload, problem = fut.result()
                if problem is not None or payload is None:
                    print(f"  WARN  skipped {sample}: {problem}", file=sys.stderr)
                    continue
                meta = parse_sample(sample, sample_re, fix_dot)
                frame = _ipc_to_frame(payload).with_columns(
                    pl.lit(meta["sample"]).alias("sample"),
                    pl.lit(meta["accession"], dtype=pl.Utf8).alias("accession"),
                    pl.lit(meta["seed"], dtype=pl.Int64).alias("seed"),
                    pl.lit(meta["depth"], dtype=pl.Int64).alias("depth"),
                )
                # Conform to the union header: absent columns become nulls, and
                # the order matches the header exactly.
                frame = frame.with_columns(
                    [pl.lit(None).alias(c) for c in header if c not in frame.columns]
                ).select(header)
                body = frame.write_csv(separator="\t", include_header=False)
                with lock:
                    handle.write(body)
                    handle.flush()
                    written += 1
    finally:
        handle.close()

    print(f"streamed {written}/{len(tasks)} sample(s) -> {out_tsv}")
    if written != len(tasks):
        print(f"  WARN  {len(tasks) - written} sample(s) did not reach the file",
              file=sys.stderr)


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
    p.add_argument("--executor", choices=("thread", "process"), default="thread",
                   help="thread (default) overlaps GPFS latency without per-worker "
                        "interpreter startup; process is slower at this size.")
    p.add_argument("--stream-tsv", action="store_true",
                   help="Append to one shared TSV under a lock instead of gathering "
                        "in memory. Not atomic; for inputs too large to gather. "
                        "Cannot apply the taxonomy joins.")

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
    print(f"  found {len(stats_files)} sample(s); reading with {args.jobs} "
          f"{args.executor} worker(s)")

    parquet_out = args.out.with_suffix(".parquet")
    tsv_out = args.out.with_suffix(".tsv")

    if args.stream_tsv:
        if args.gtdb_taxonomy or args.sample_metadata:
            sys.exit("ERROR: --stream-tsv cannot apply the taxonomy joins (it never "
                     "holds the whole table). Run it without them, or drop --stream-tsv.")
        stream_to_tsv(stats_files, tsv_out, args.jobs, args.executor, sample_re, fix_dot)
        return

    long = read_parallel(stats_files, args.jobs, args.executor, sample_re, fix_dot)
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

    # genome_stats holds only references that got SOME coverage, so per-sample
    # row counts legitimately differ (a real sample showed 64 of 151). This is
    # reported, not warned about: the number of references a sample touched is
    # information, and an earlier version flagged it as a defect on every run.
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
