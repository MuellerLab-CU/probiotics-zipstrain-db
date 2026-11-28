#!/usr/bin/env python3
"""Convert a parquet file to TSV or CSV.
 
Streams by row group rather than loading the table, because the files this is
aimed at are not small: one zipstrain profile parquet is ~3.7 M rows, and the
809-sample compare output was ~4 M. Reading those whole to write them out is
avoidable.
 
Usable as a function or from the shell:
 
    from parquet_to_text import parquet_to_text
    parquet_to_text("genome_stats.parquet")                    # -> .tsv beside it
    parquet_to_text("x.parquet", "x.csv")                       # comma, from the suffix
    parquet_to_text("profile.parquet", limit=1000)              # just a peek
    parquet_to_text("big.parquet", "big.tsv.gz")                # gzip, from the suffix
 
    python3 parquet_to_text.py genome_stats.parquet
    python3 parquet_to_text.py profile.parquet --limit 1000 --columns genome pos A C G T
    python3 parquet_to_text.py --info compare.parquet           # schema and row count only
"""
 
from __future__ import annotations
 
import gzip
import pathlib
import sys
 
SEP_BY_SUFFIX = {".tsv": "\t", ".tab": "\t", ".txt": "\t", ".csv": ","}
 
 
def parquet_to_text(
    src: str | pathlib.Path,
    dst: str | pathlib.Path | None = None,
    sep: str | None = None,
    limit: int | None = None,
    columns: list[str] | None = None,
    batch_size: int = 200_000,
    na_rep: str = "",
    float_format: str | None = None,
) -> pathlib.Path:
    """Write `src` as delimited text and return the path written.
 
    dst    default: `src` with its suffix replaced by .tsv. A .gz suffix is
           honoured, so "out.tsv.gz" writes gzip.
    sep    default: inferred from dst's suffix (.csv -> ",", else tab).
    limit  stop after this many rows -- the point of streaming is that a peek
           at a 3.7 M-row file costs one row group, not the whole file.
    columns  subset to read; pushed down to the reader, so unselected columns
           are never decoded.
    """
    import pandas as pd
    import pyarrow.parquet as pq
 
    src = pathlib.Path(src)
    if not src.is_file():
        raise FileNotFoundError(src)
 
    if dst is None:
        # .with_suffix(".tsv") on "a.b.parquet" would give "a.tsv", losing a
        # middle component; strip only the final suffix.
        dst = src.parent / (src.name[: -len(src.suffix)] + ".tsv") if src.suffix \
            else src.parent / (src.name + ".tsv")
    dst = pathlib.Path(dst)
 
    if sep is None:
        suffixes = [s.lower() for s in dst.suffixes]
        data_suffix = next((s for s in reversed(suffixes) if s != ".gz"), "")
        sep = SEP_BY_SUFFIX.get(data_suffix, "\t")
 
    pf = pq.ParquetFile(src)
    available = pf.schema_arrow.names
    if columns:
        missing = [c for c in columns if c not in available]
        if missing:
            raise KeyError(f"{src.name} has no column(s) {missing}; "
                           f"available: {available}")
 
    opener = gzip.open if dst.suffix.lower() == ".gz" else open
    written, first = 0, True
    dst.parent.mkdir(parents=True, exist_ok=True)
    with opener(dst, "wt", newline="") as fh:
        for batch in pf.iter_batches(batch_size=batch_size, columns=columns):
            frame = batch.to_pandas()
            if limit is not None and written + len(frame) > limit:
                frame = frame.iloc[: limit - written]
            # CSV has no representation for a list or struct cell; without this
            # pandas emits a Python repr with embedded commas and the file no
            # longer parses as the delimiter it claims to be.
            for col in frame.columns:
                if frame[col].map(lambda v: isinstance(v, (list, dict, tuple))).any():
                    frame[col] = frame[col].map(
                        lambda v: ";".join(map(str, v))
                        if isinstance(v, (list, tuple)) else str(v))
            frame.to_csv(fh, sep=sep, index=False, header=first,
                         na_rep=na_rep, float_format=float_format,
                         lineterminator="\n")
            written += len(frame)
            first = False
            if limit is not None and written >= limit:
                break
 
    if first:                      # no batches at all -> header only
        with opener(dst, "wt", newline="") as fh:
            fh.write(sep.join(columns or available) + "\n")
    return dst
 
 
def describe(src: str | pathlib.Path) -> None:
    """Schema and row count without reading any data."""
    import pyarrow.parquet as pq
    src = pathlib.Path(src)
    pf = pq.ParquetFile(src)
    md = pf.metadata
    print(f"{src}")
    print(f"  {md.num_rows:,} rows x {md.num_columns} cols, "
          f"{md.num_row_groups} row group(s), "
          f"{src.stat().st_size / 2**20:.1f} MiB on disk")
    for name, typ in zip(pf.schema_arrow.names, pf.schema_arrow.types):
        print(f"    {name:28s} {typ}")
 
 
def main() -> None:
    import argparse
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("src", type=pathlib.Path)
    p.add_argument("dst", type=pathlib.Path, nargs="?")
    p.add_argument("--sep", default=None,
                   help=r"Delimiter. Default: from dst's suffix (.csv -> ',', "
                        r"else tab). Use '\t' for an explicit tab.")
    p.add_argument("--limit", type=int, default=None, help="Stop after N rows.")
    p.add_argument("--columns", nargs="*", default=None, help="Subset of columns.")
    p.add_argument("--batch-size", type=int, default=200_000)
    p.add_argument("--na-rep", default="", help="How to write nulls (default: empty).")
    p.add_argument("--float-format", default=None,
                   help="e.g. %%.6f. popANI needs at least 6 decimals -- the "
                        "default repr keeps full precision, so only set this "
                        "if you want it shortened.")
    p.add_argument("--info", action="store_true",
                   help="Print schema and row count; convert nothing.")
    args = p.parse_args()
 
    if args.info:
        describe(args.src)
        return
    sep = args.sep.replace("\\t", "\t") if args.sep else None
    out = parquet_to_text(args.src, args.dst, sep=sep, limit=args.limit,
                          columns=args.columns, batch_size=args.batch_size,
                          na_rep=args.na_rep, float_format=args.float_format)
    size = out.stat().st_size
    print(f"wrote {out}  ({size / 2**20:.1f} MiB)", file=sys.stderr)
 
 
if __name__ == "__main__":
    try:
        main()
    except BrokenPipeError:
        # `--info | head` closes stdout early. Without this Python reports the
        # broken pipe as a traceback AND prints a second complaint at
        # interpreter shutdown, which looks like the tool failed when it did
        # exactly what was asked. Redirect the dead fd and exit quietly.
        import os
        os.dup2(os.open(os.devnull, os.O_WRONLY), sys.stdout.fileno())
        sys.exit(0)
    except KeyboardInterrupt:
        sys.exit(130)
