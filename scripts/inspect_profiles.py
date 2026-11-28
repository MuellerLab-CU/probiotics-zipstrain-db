#!/usr/bin/env python3
"""Look at what `zipstrain profile` actually produced.
 
Run this before deciding how to compare anything. It reports the schema and
shape of the profile and genome_stats parquets, and for one sample shows where
the reads landed across the reference -- which is the first thing worth
knowing and does not require any comparison at all.
 
Nothing here judges anything; it describes the files.
 
Usage
  inspect_profiles.py --profile-dir 03_zipstrain_profile
  inspect_profiles.py --profile-dir 03_zipstrain_profile --sample GCF_000196555_1__s1__d10
  inspect_profiles.py --profile-dir 03_zipstrain_profile --depth-series GCF_000196555.1
"""
from __future__ import annotations
 
import argparse
import re
import sys
from pathlib import Path
 
try:
    import polars as pl
except ImportError:
    sys.exit("ERROR: polars is required (ships with zipstrain)")
 
SAMPLE_RE = re.compile(r"^(?P<acc>.+?)__s(?P<seed>\d+)__d(?P<depth>[0-9p]+)$")
pl.Config.set_tbl_rows(40)
pl.Config.set_tbl_cols(20)
 
 
def parse_sample(name):
    m = SAMPLE_RE.match(name)
    if not m:
        return None
    return (m.group("acc"), int(m.group("seed")),
            float(m.group("depth").replace("p", ".")))
 
 
def find(profile_dir: Path, suffix: str) -> dict[str, Path]:
    out = {}
    for p in sorted(profile_dir.rglob(f"*{suffix}")):
        if "profiling_assets" in p.parts:
            continue
        out[p.name[: -len(suffix)]] = p
    return out
 
 
# A present/absent column may come back as Boolean, as a number, or as a
# string -- real genome_stats parquets use a String. Coerce rather than
# assume, and surface the actual values so a mismatch is visible instead of
# silently counting zero.
TRUTHY = {"true", "t", "yes", "y", "1", "present", "pass"}
FALSY = {"false", "f", "no", "n", "0", "absent", "fail", "none", ""}
 
 
def bool_expr(df, col):
    """A Boolean polars expression for `col`, whatever dtype it arrived as."""
    dt = df.schema[col]
    if dt == pl.Boolean:
        return pl.col(col)
    if dt.is_numeric():
        return pl.col(col).fill_null(0) != 0
    return (pl.col(col).cast(pl.Utf8).str.to_lowercase().str.strip_chars()
            .is_in(list(TRUTHY)))
 
 
def describe_bool_col(df, col) -> str:
    """One line naming the column's dtype and the values it actually holds."""
    vals = [("" if v is None else str(v))
            for v in df[col].unique().to_list()][:6]
    dt = df.schema[col]
    note = ""
    if dt != pl.Boolean and not dt.is_numeric():
        low = {v.lower().strip() for v in vals}
        if not (low & TRUTHY) and not (low & FALSY):
            note = "  <-- UNRECOGNISED, counts below will be wrong"
    return f"{col} ({dt}) values={sorted(vals)}{note}"
 
 
def resolve(cols, *cands):
    low = {c.lower(): c for c in cols}
    for c in cands:
        if c.lower() in low:
            return low[c.lower()]
    return None
 
 
def human(n: int) -> str:
    for unit in ("B", "KB", "MB", "GB"):
        if n < 1024 or unit == "GB":
            return f"{n:.0f}{unit}" if unit == "B" else f"{n/1:.1f}{unit}" \
                if False else f"{n:.1f}{unit}"
        n /= 1024.0
    return str(n)
 
 
def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--profile-dir", required=True, type=Path)
    ap.add_argument("--sample", help="inspect this sample in detail "
                                     "(default: the deepest one found)")
    ap.add_argument("--depth-series", metavar="ACCESSION",
                    help="show the depth series for one panel genome")
    ap.add_argument("--top", type=int, default=15,
                    help="how many reference genomes to list (default: 15)")
    args = ap.parse_args()
 
    profs = find(args.profile_dir, "_profile.parquet")
    stats = find(args.profile_dir, "_genome_stats.parquet")
    snvs = find(args.profile_dir, "_SNVs.parquet")
 
    print(f"profile parquets      : {len(profs)}")
    print(f"genome_stats parquets : {len(stats)}")
    print(f"SNV parquets          : {len(snvs)}")
    if not profs and not stats:
        sys.exit(f"\nERROR: nothing under {args.profile_dir}. Has "
                 f"`zipstrain profile` run?")
 
    parsed = {s: parse_sample(s) for s in sorted(set(profs) | set(stats))}
    good = {s: p for s, p in parsed.items() if p}
    if bad := [s for s, p in parsed.items() if not p]:
        print(f"\nNOTE: {len(bad)} sample name(s) do not match "
              f"<acc>__s<seed>__d<depth>: {bad[:3]}")
    if good:
        accs = sorted({p[0] for p in good.values()})
        seeds = sorted({p[1] for p in good.values()})
        depths = sorted({p[2] for p in good.values()})
        print(f"\ngenomes : {len(accs)}  {accs[:4]}{' ...' if len(accs) > 4 else ''}")
        print(f"seeds   : {seeds}")
        print(f"depths  : {', '.join(f'{d:g}' for d in depths)}")
        expected = len(accs) * len(seeds) * len(depths)
        if len(good) != expected:
            print(f"\nNOTE: {len(good)} samples present, "
                  f"{expected} expected for a full grid -- "
                  f"{expected - len(good)} missing.")
 
    # ---- schemas ---------------------------------------------------------
    pick = args.sample
    if pick is None and good:
        pick = max(good, key=lambda s: (good[s][2], good[s][1]))
    if pick and pick not in profs and pick not in stats:
        sys.exit(f"\nERROR: no such sample '{pick}'")
 
    if pick in profs:
        df = pl.read_parquet(profs[pick])
        sz = profs[pick].stat().st_size
        print(f"\n=== {pick}_profile.parquet  "
              f"({df.height:,} rows, {sz/1e6:.1f} MB) ===")
        for name, dt in zip(df.columns, df.dtypes):
            print(f"  {name:28s} {dt}")
        print("\nfirst rows:")
        print(df.head(5))
 
    if pick in stats:
        gs = pl.read_parquet(stats[pick])
        print(f"\n=== {pick}_genome_stats.parquet  ({gs.height:,} rows) ===")
        for name, dt in zip(gs.columns, gs.dtypes):
            print(f"  {name:28s} {dt}")
 
        pcol0 = resolve(gs.columns, "present", "presence", "is_present")
        if pcol0:
            print(f"\npresence column: {describe_bool_col(gs, pcol0)}")
 
        gcol = resolve(gs.columns, "genome")
        ccol = resolve(gs.columns, "coverage", "mean_coverage", "coverage_mean")
        if gcol and ccol:
            top = gs.sort(ccol, descending=True).head(args.top)
            show = [c for c in (gcol, ccol,
                                resolve(gs.columns, "breadth", "breadth_coverage"),
                                resolve(gs.columns, "present", "presence"),
                                resolve(gs.columns, "ber"),
                                resolve(gs.columns, "fug")) if c]
            print(f"\nwhere the reads landed -- top {args.top} of {gs.height} "
                  f"reference genomes by coverage:")
            print(top.select(show))
            tot = gs[ccol].sum()
            if tot and tot > 0:
                lead = gs.sort(ccol, descending=True).head(1)
                frac = lead[ccol][0] / tot
                print(f"\n  top genome holds {frac:.1%} of total coverage "
                      f"across all {gs.height} reference genomes")
                nz = gs.filter(pl.col(ccol) > 0).height
                print(f"  {nz} of {gs.height} reference genomes have any coverage")
 
    # ---- depth series ----------------------------------------------------
    if args.depth_series:
        acc_s = args.depth_series.replace(".", "_")
        rows = []
        for s, (a, seed, dep) in good.items():
            if a != acc_s or s not in stats:
                continue
            gs = pl.read_parquet(stats[s])
            gcol = resolve(gs.columns, "genome")
            ccol = resolve(gs.columns, "coverage", "mean_coverage")
            bcol = resolve(gs.columns, "breadth", "breadth_coverage")
            pcol = resolve(gs.columns, "present", "presence")
            if not (gcol and ccol):
                continue
            lead = gs.sort(ccol, descending=True).head(1)
            tot = gs[ccol].sum() or 0
            rows.append({
                "seed": seed, "depth": dep,
                "top_genome": lead[gcol][0],
                "top_coverage": round(float(lead[ccol][0]), 3),
                "top_breadth": (round(float(lead[bcol][0]), 4) if bcol else None),
                "frac_of_total_cov": (round(float(lead[ccol][0]) / tot, 4)
                                      if tot else None),
                "n_genomes_cov_gt0": gs.filter(pl.col(ccol) > 0).height,
                "n_called_present": (gs.filter(bool_expr(gs, pcol)).height
                                     if pcol else None),
            })
        if not rows:
            print(f"\nNo genome_stats found for {args.depth_series}")
        else:
            print(f"\n=== depth series for {args.depth_series} ===")
            print(pl.DataFrame(rows).sort(["seed", "depth"]))
 
    print("\nNothing above is a verdict -- it is what the files contain.")
 
 
if __name__ == "__main__":
    main()
