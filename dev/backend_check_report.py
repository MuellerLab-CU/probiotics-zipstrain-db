#!/usr/bin/env python3
"""Report for dev/backend_check.smk: do the Python and Rust backends agree, and
how long did each take?

Per sample: whether the profiles are identical (rows and values, after sorting
by chrom/pos), whether zipstrain's contract metadata in them is identical, the
largest difference in any genome_stats number, whether presence calls agree,
and wall time / peak memory / CPU time per backend from the benchmarks. Plus a
check that the assets built for the run match the ones zipstrain generates on
its own.
"""
import argparse
import csv
import hashlib
import pathlib

import polars as pl
from zipstrain import utils

BACKENDS = ("python", "rust_profiler")


def sha256(p: pathlib.Path) -> str:
    return hashlib.sha256(p.read_bytes()).hexdigest()


def bench(path: pathlib.Path) -> dict:
    with open(path, newline="") as fh:
        row = next(csv.DictReader(fh, delimiter="\t"))
    return {"s": float(row["s"]), "max_rss": float(row["max_rss"]), "cpu": float(row["cpu_time"])}


def main() -> None:
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out-dir", type=pathlib.Path, required=True)
    p.add_argument("--samples", required=True)
    p.add_argument("--bams", required=True)
    p.add_argument("--asset-files", required=True)
    p.add_argument("--table", type=pathlib.Path, required=True)
    p.add_argument("--summary", type=pathlib.Path, required=True)
    a = p.parse_args()
    out = a.out_dir
    samples, bams = a.samples.split(","), a.bams.split(",")

    rows = []
    for s, bam in zip(samples, bams):
        f = {b: out / b / s / f"{s}_profile.parquet" for b in BACKENDS}
        g = {b: out / b / s / f"{s}_genome_stats.parquet" for b in BACKENDS}
        pp, pr = (pl.read_parquet(f[b]).sort("chrom", "pos") for b in BACKENDS)
        gp, gr = (pl.read_parquet(g[b]).sort("genome") for b in BACKENDS)
        same_cols = gp.columns == gr.columns and gp.height == gr.height
        max_diff, other_differs = 0.0, []
        if same_cols:
            for c in gp.columns:
                if gp[c].dtype.is_float():
                    d = (gp[c] - gr[c]).abs().max()
                    max_diff = max(max_diff, float(d or 0.0))
                elif gp[c].to_list() != gr[c].to_list():
                    other_differs.append(c)
        tp, tr = (bench(out / "benchmarks" / b / f"{s}.tsv") for b in BACKENDS)
        rows.append({
            "sample": s,
            "bam_mb": round(pathlib.Path(bam).stat().st_size / 2**20, 1),
            "profile_rows": pp.height,
            "profile_identical": pp.schema == pr.schema and pp.equals(pr),
            "metadata_identical": utils._read_custom_parquet_metadata(f["python"])
                                  == utils._read_custom_parquet_metadata(f["rust_profiler"]),
            "genome_stats_same_shape": same_cols,
            "genome_stats_max_abs_diff": f"{max_diff:.3g}",
            "genome_stats_other_columns_differ": ",".join(other_differs) or "none",
            "presence_identical": same_cols and gp["presence"].to_list() == gr["presence"].to_list(),
            "python_s": round(tp["s"], 1), "rust_s": round(tr["s"], 1),
            "speedup": round(tp["s"] / tr["s"], 2) if tr["s"] else "",
            "python_max_rss_mb": round(tp["max_rss"]), "rust_max_rss_mb": round(tr["max_rss"]),
            "python_cpu_s": round(tp["cpu"]), "rust_cpu_s": round(tr["cpu"]),
        })

    with open(a.table, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]), delimiter="\t")
        w.writeheader()
        w.writerows(rows)

    assets = {f: sha256(out / "assets" / f) == sha256(out / "auto" / "profiling_assets" / f)
              for f in a.asset_files.split(",")}
    tot_p = sum(r["python_s"] for r in rows)
    tot_r = sum(r["rust_s"] for r in rows)
    lines = [
        f"samples compared:            {len(rows)}",
        f"profiles identical:          {sum(r['profile_identical'] for r in rows)} / {len(rows)}",
        f"contract metadata identical: {sum(r['metadata_identical'] for r in rows)} / {len(rows)}",
        f"presence calls identical:    {sum(bool(r['presence_identical']) for r in rows)} / {len(rows)}",
        f"genome_stats largest diff:   {max(float(r['genome_stats_max_abs_diff']) for r in rows):.3g}",
        f"wall time, all samples:      python {tot_p:.0f} s, rust {tot_r:.0f} s"
        + (f"  (rust {tot_p / tot_r:.2f}x faster)" if tot_r else ""),
        "assets built here == zipstrain's own: "
        + ", ".join(f"{k} {'yes' if v else 'NO'}" for k, v in assets.items()),
    ]
    a.summary.write_text("\n".join(lines) + "\n")
    print("\n".join(lines))


if __name__ == "__main__":
    main()
