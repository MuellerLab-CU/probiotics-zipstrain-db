#!/usr/bin/env python3
"""What each workflow step actually cost, against what it was given.
 
Snakemake writes one benchmark TSV per job when a rule has a `benchmark:`
directive. This gathers them, summarises per rule, and -- the part that
makes it worth running -- lines each rule up against the mem_mb and runtime
the Slurm profile requested, so over- and under-provisioning are visible
instead of inferred.
 
    python scripts/resource_report.py --run-dir <run> [--profile workflow/slurm]
 
WHY NOT sacct
-------------
sacct is the other way to get this and it has two problems here. It returns
a blank MaxRSS for a job that is still running, so it cannot be used to
watch a run in progress. And with mapping scattered to one job per sample
there are ~150 rows to reconcile against rule names by hand. The benchmark
files are written as each job finishes, are already keyed by rule, and
survive after the Slurm accounting window rolls over.
 
sacct is still the authority on what Slurm *charged* you -- benchmark
measures the process tree Snakemake launched, which excludes scheduler
overhead and anything the job spawned outside it. Use both: this to size
rules, sacct to reconcile an allocation.
 
WHAT THE COLUMNS MEAN
---------------------
Snakemake's benchmark TSV carries:
    s          wall seconds
    max_rss    peak resident set size, MB -- the number to size mem_mb on
    max_vms    peak virtual size, MB -- usually much larger and not useful
               for sizing; address space reserved is not memory used
    io_in/out  MB read/written
    cpu_time   CPU seconds; cpu_time / s ~ cores actually busy, which is
               how you tell whether a thread count is doing anything
"""
from __future__ import annotations
 
import argparse
import csv
import pathlib
import re
import statistics as st
import sys
 
 
def read_benchmarks(bench_dir: pathlib.Path) -> dict[str, list[dict]]:
    """Group every benchmark TSV under bench_dir by rule name.
 
    Scattered rules write <bench>/<rule>/<wildcard>.tsv, unscattered ones
    write <bench>/<rule>.tsv, so the rule is the parent directory in the
    first case and the stem in the second.
    """
    by_rule: dict[str, list[dict]] = {}
    for tsv in sorted(bench_dir.rglob("*.tsv")):
        rule = tsv.parent.name if tsv.parent != bench_dir else tsv.stem
        try:
            with tsv.open(newline="") as fh:
                rows = list(csv.DictReader(fh, delimiter="\t"))
        except OSError:
            continue
        for r in rows:
            r["_file"] = tsv.name
            by_rule.setdefault(rule, []).append(r)
    return by_rule
 
 
def parse_profile(profile_dir: pathlib.Path) -> dict[str, dict[str, float]]:
    """Pull mem_mb / runtime / threads out of the Slurm profile.
 
    Parsed with a regex rather than YAML because the profile writes these
    as a list of "rule:key=value" strings, which YAML hands back as plain
    strings anyway.
    """
    # Accept either the profile DIRECTORY or the config.yaml inside it.
    # Passing the file is the natural mistake, and it used to look for
    # config.yaml/config.yaml, find nothing, and silently report every
    # rule's request as "-" -- a missing column rather than an error.
    cfg = (profile_dir if profile_dir.is_file()
           else profile_dir / "config.yaml")
    want: dict[str, dict[str, float]] = {}
    if not cfg.is_file():
        print(f"  (no profile config at {cfg}; 'requested' columns will be "
              f"empty)", file=sys.stderr)
        return want
    for line in cfg.read_text().splitlines():
        line = line.split("#", 1)[0].strip().lstrip("-").strip()
        m = re.match(r"^(\w+):(mem_mb|runtime)=(\d+)$", line)
        if m:
            want.setdefault(m.group(1), {})[m.group(2)] = float(m.group(3))
            continue
        m = re.match(r"^(\w+)=(\d+)$", line)
        if m:
            want.setdefault(m.group(1), {})["threads"] = float(m.group(2))
    return want
 
 
def fnum(row: dict, key: str) -> float | None:
    v = row.get(key)
    if v in (None, "", "-"):
        return None
    try:
        f = float(v)
    except ValueError:
        return None
    return None if f != f else f          # drop NaN
 
 
def summarise(by_rule, want, order=None):
    rules = order or sorted(by_rule)
    out = []
    for rule in rules:
        rows = by_rule.get(rule)
        if not rows:
            continue
        secs = [v for r in rows if (v := fnum(r, "s")) is not None]
        rss = [v for r in rows if (v := fnum(r, "max_rss")) is not None]
        cpu = [v for r in rows if (v := fnum(r, "cpu_time")) is not None]
        w = want.get(rule, {})
        out.append({
            "rule": rule,
            "n": len(rows),
            "wall_med": st.median(secs) if secs else None,
            "wall_max": max(secs) if secs else None,
            "wall_tot": sum(secs) if secs else None,
            "rss_max": max(rss) if rss else None,
            "mem_req": w.get("mem_mb"),
            "time_req": w.get("runtime"),
            "threads_req": w.get("threads"),
            # cores actually busy: cpu_time / wall. Well below the thread
            # count means the threads are not earning their allocation.
            "cores_used": (st.median([c / s for c, s in zip(cpu, secs) if s > 0])
                           if cpu and secs else None),
        })
    return out
 
 
def fmt_time(sec):
    if sec is None:
        return "-"
    if sec < 90:
        return f"{sec:.0f}s"
    if sec < 5400:
        return f"{sec / 60:.1f}m"
    return f"{sec / 3600:.1f}h"
 
 
def report(rows) -> int:
    if not rows:
        print("No benchmark files found. They appear as each job finishes, "
              "so an in-flight run shows only what has completed.")
        return 0
    print(f"{'rule':<16}{'jobs':>5}{'wall med':>10}{'wall max':>10}"
          f"{'total':>9}{'peak RSS':>11}{'requested':>11}{'cores':>7}")
    print("-" * 79)
    for r in rows:
        mem = f"{r['rss_max']:,.0f} MB" if r["rss_max"] is not None else "-"
        req = f"{r['mem_req']:,.0f} MB" if r["mem_req"] else "-"
        cores = f"{r['cores_used']:.1f}" if r["cores_used"] is not None else "-"
        print(f"{r['rule']:<16}{r['n']:>5}{fmt_time(r['wall_med']):>10}"
              f"{fmt_time(r['wall_max']):>10}{fmt_time(r['wall_tot']):>9}"
              f"{mem:>11}{req:>11}{cores:>7}")
 
    notes = []
    for r in rows:
        # Memory. 10x headroom is waste worth naming; over budget is a
        # job that will be killed on a less lucky run.
        if r["rss_max"] and r["mem_req"]:
            ratio = r["mem_req"] / max(r["rss_max"], 1)
            if ratio > 4:
                notes.append(f"  {r['rule']}: asked {r['mem_req']:,.0f} MB, "
                             f"peaked at {r['rss_max']:,.0f} MB "
                             f"({ratio:.0f}x headroom) — safe to cut")
            elif ratio < 1.25:
                notes.append(f"  {r['rule']}: peaked at {r['rss_max']:,.0f} MB "
                             f"against {r['mem_req']:,.0f} MB requested — "
                             f"RAISE, this is close to being killed")
        # Runtime, compared per job since scattered rules are per sample.
        if r["wall_max"] and r["time_req"]:
            used = r["wall_max"] / 60
            # fmt_time, not "{:.0f} min" -- a 23 s job rounds to "0 min",
            # which reads as a measurement failure rather than a fast job.
            took = fmt_time(r["wall_max"])
            if used > 0.8 * r["time_req"]:
                notes.append(f"  {r['rule']}: slowest job took {took} "
                             f"of a {r['time_req']:.0f} min limit — RAISE")
            elif used < 0.1 * r["time_req"] and r["time_req"] > 20:
                notes.append(f"  {r['rule']}: slowest job took {took} "
                             f"of {r['time_req']:.0f} min — safe to cut, and "
                             f"shorter jobs schedule sooner")
        # Threads that are not working.
        if r["cores_used"] and r["threads_req"] and r["threads_req"] >= 2:
            if r["cores_used"] < 0.5 * r["threads_req"]:
                notes.append(f"  {r['rule']}: {r['threads_req']:.0f} threads "
                             f"requested but only {r['cores_used']:.1f} cores "
                             f"busy on average — the extra threads are idle")
    if notes:
        print("\nsizing:")
        for n in notes:
            print(n)
    print("\nThese measure the process tree Snakemake launched. For what "
          "Slurm actually charged:\n  sacct -S $(date -d '2 days ago' +%F) "
          "-u $USER --units=M \\\n       --format=JobID%20,JobName%18,"
          "Elapsed,TotalCPU,MaxRSS,State | grep -v '\\.'")
    return 0
 
 
def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--run-dir", required=True, type=pathlib.Path,
                    help="the run's output directory (holds benchmarks/)")
    ap.add_argument("--profile", type=pathlib.Path, default=None,
                    help="Slurm profile dir, to show requested vs used "
                         "(default: workflow/slurm beside this script)")
    ap.add_argument("--csv", type=pathlib.Path, default=None,
                    help="also write the summary as CSV")
    a = ap.parse_args()
 
    bench = a.run_dir / "benchmarks"
    if not bench.is_dir():
        sys.exit(f"ERROR: no benchmarks directory at {bench}\n"
                 f"       Rules need a `benchmark:` directive, and the run "
                 f"must have produced at least one job.")
    prof = a.profile or (pathlib.Path(__file__).resolve().parent.parent
                         / "workflow" / "slurm")
    by_rule = read_benchmarks(bench)
    # Workflow order, not alphabetical: the table reads as the run does.
    # `compare` and `stability` are gone: the global all-vs-all went with
    # dereplication, and the stability curves were computed from its output.
    # species_store is last of the heavy rules and the one whose cost changed
    # most -- it now holds every included genome in a group rather than one
    # representative per cluster, and pair count is quadratic.
    order = ["checkm2", "qc_preprocess",
             "simulate", "merge_reads", "bowtie2_index", "bowtie2_map",
             "samples_table", "profile_assets", "profile_one", "profile_db",
             "manifest", "genome_stats_long", "presence_exclusions",
             "species_groups", "species_store", "database"]
    order += [r for r in sorted(by_rule) if r not in order]
    rows = summarise(by_rule, parse_profile(prof), order)
    rc = report(rows)
    if a.csv:
        with a.csv.open("w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=list(rows[0]))
            w.writeheader()
            w.writerows(rows)
        print(f"\nsummary -> {a.csv}")
    return rc
 
 
if __name__ == "__main__":
    raise SystemExit(main())
