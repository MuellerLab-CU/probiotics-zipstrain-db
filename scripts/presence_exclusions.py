#!/usr/bin/env python3
"""Derive each genome's set of present references, report double mapping, and
exclude the genomes the panel cannot identify.

Both rules use zipstrain's presence calls as they are.

RULE A: no present reference. The genome was never detected by the panel, so
no query can be assigned to it.

RULE B: unresolvable double mapping. A genome p with two or more present
references is excluded if EVERY one of them is also the only present reference
of some other genome. A sample holding those other genomes together then shows
the same presence pattern as a sample holding p alone, and nothing downstream
can tell them apart. If even one of p's references is never anyone's only
reference, that reference can only come from p's group: it is a positive
marker, and p is kept.

One pass is enough. The "only reference of another genome" set comes from
genomes with exactly one present reference, and Rule B only excludes genomes
with two or more, so no exclusion can change another genome's verdict.

Not excluded: a genome that shares no reference with any other. A query
hitting its reference can only be that genome. It is flagged alone_in_group.
"""

from __future__ import annotations

import argparse
import pathlib
import sys
from collections import Counter

import pandas as pd


def read_any(path: pathlib.Path) -> pd.DataFrame:
    if path.suffix.lower() == ".parquet":
        return pd.read_parquet(path)
    sep = "\t" if path.suffix.lower() in (".tsv", ".tab", ".txt") else ","
    return pd.read_csv(path, sep=sep, low_memory=False)


def write_both(df: pd.DataFrame, stem: pathlib.Path, label: str) -> None:
    stem.parent.mkdir(parents=True, exist_ok=True)
    df.to_csv(stem.with_suffix(".tsv"), sep="\t", index=False)
    df.to_parquet(stem.with_suffix(".parquet"), index=False)
    print(f"  wrote {stem.with_suffix('.tsv')}  [{label}: {len(df)} rows]")


def main() -> None:
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--stats-long", type=pathlib.Path, required=True,
                   help="genome_stats_long.parquet from collect_genome_stats.py")
    p.add_argument("--sample-metadata", type=pathlib.Path, required=True,
                   help="included_genome_meta.tsv: every genome considered.")
    p.add_argument("--out-dir", type=pathlib.Path, required=True)
    p.add_argument("--prefix", default="")
    p.add_argument("--sample-key", default="assembly_accession")
    p.add_argument("--presence-col", default="presence")
    p.add_argument("--present-value", default="present")
    # breadth, not ber: at high coverage ber = breadth / (1 - exp(-0.883 *
    # coverage)) is just breadth, so ranking by it adds nothing.
    p.add_argument("--rank-by", default="breadth",
                   help="Column ranked within a genome to give present_rank "
                        "(default: %(default)s).")
    p.add_argument("--no-rule-b", action="store_true",
                   help="Skip the double-mapping exclusion; report it only.")
    args = p.parse_args()

    for path in (args.stats_long, args.sample_metadata):
        if not path.is_file():
            sys.exit(f"ERROR: not a file: {path}")

    key = args.sample_key
    meta = read_any(args.sample_metadata).drop_duplicates(subset=[key])
    if key not in meta.columns:
        sys.exit(f"ERROR: {key!r} not in {args.sample_metadata}")
    universe = meta[key].astype(str).tolist()
    print(f"genome universe: {len(universe)} from {args.sample_metadata.name}")

    stats = read_any(args.stats_long)
    for col in ("accession", "genome", args.presence_col, args.rank_by):
        if col not in stats.columns:
            sys.exit(f"ERROR: {args.stats_long} has no column {col!r}.\n"
                     f"       columns: {', '.join(stats.columns)}")

    # A pair seen twice would make one reference look like two present ones,
    # and Rule B would then exclude the genome as a double mapping.
    dup = stats.duplicated(subset=["accession", "genome"], keep=False)
    if dup.any():
        ex = stats.loc[dup, ["accession", "genome"]].drop_duplicates().head(5)
        sys.exit(f"ERROR: {int(dup.sum())} row(s) repeat an accession x reference "
                 f"pair in {args.stats_long}, e.g. {ex.values.tolist()}")

    seen = stats[args.presence_col].dropna().unique().tolist()
    if args.present_value not in seen:
        sys.exit(f"ERROR: {args.presence_col!r} never equals {args.present_value!r}. "
                 f"Values seen: {seen}\n"
                 f"       The presence call may not have been written back into "
                 f"the genome_stats parquets.")

    # ------------------------------------------------------- present subset
    present = stats[stats[args.presence_col] == args.present_value].copy()

    present["present_rank"] = (present.groupby("accession")[args.rank_by]
                               .rank("dense", ascending=False).astype(int))
    present["n_present"] = present.groupby("accession")["genome"].transform("size")
    present = present.sort_values(["accession", "present_rank"], kind="mergesort")

    pset = (present.sort_values(["accession", "genome"], kind="mergesort")
                   .groupby("accession")["genome"].apply(tuple))
    pset = pset.reindex(universe).map(lambda v: v if isinstance(v, tuple) else ())

    dist = Counter(len(v) for v in pset)
    print(f"\npresent references per probiotic (over all {len(universe)}):")
    for n in sorted(dist):
        print(f"  {n} reference(s): {dist[n]} genome(s)")

    # ------------------------------------------- rule A: zero present refs
    rule_a = sorted(acc for acc, refs in pset.items() if len(refs) == 0)

    # ------------------------------------------- rule B: unresolvable doubles
    # A reference is "sole" if some genome has it as its only present reference.
    sole = {refs[0] for refs in pset if len(refs) == 1}

    combos = Counter(refs for refs in pset if len(refs) >= 2)
    rows, rule_b = [], []
    for refs, n in sorted(combos.items(), key=lambda kv: -kv[1]):
        flags = ["sole" if r in sole else "exclusive" for r in refs]
        unresolvable = all(f == "sole" for f in flags)
        members = sorted(acc for acc, s in pset.items() if s == refs)
        if unresolvable and not args.no_rule_b:
            rule_b.extend(members)
        rows.append({
            "references": ";".join(refs),
            "n_references": len(refs),
            "n_probiotics": n,
            "reference_status": ";".join(flags),
            "verdict": "exclude" if unresolvable else "keep",
            "reason": ("every reference is also the sole reference of another "
                       "probiotic, so this combination is indistinguishable from "
                       "a mixture of those products"
                       if unresolvable else
                       "at least one reference is never seen alone, so it is a "
                       "positive marker for this group"),
            "probiotics": ";".join(members),
        })
    double_report = pd.DataFrame(rows, columns=[
        "references", "n_references", "n_probiotics", "reference_status",
        "verdict", "reason", "probiotics"])

    print(f"\ndouble mapping: {len(combos)} distinct multi-reference combination(s), "
          f"{sum(combos.values())} probiotic(s)")
    for row in rows:
        mark = "EXCLUDE" if row["verdict"] == "exclude" else "keep   "
        print(f"  {mark}  n={row['n_probiotics']:3d}  {row['references']}  "
              f"[{row['reference_status']}]")

    # --------------------------------------------------------- assemble
    rule_b = sorted(set(rule_b))
    excluded = {}
    for acc in rule_a:
        excluded[acc] = "no present reference -- undetectable by this panel"
    for acc in rule_b:
        excluded[acc] = ("unresolvable double mapping -- every present reference "
                         "is also the sole reference of another probiotic")

    kept = [a for a in universe if a not in excluded]
    print(f"\nexclusions:")
    print(f"  rule A (maps to nothing)        : {len(rule_a)}")
    print(f"  rule B (unresolvable doubles)   : {len(rule_b)}"
          f"{'  [reporting only, --no-rule-b]' if args.no_rule_b else ''}")
    print(f"  universe {len(universe)} -> {len(kept)} kept")

    exc_df = pd.DataFrame({key: list(excluded), "exclusion_reason": list(excluded.values())})
    exc_df["present_references"] = exc_df[key].map(lambda a: ";".join(pset.get(a, ())))
    for col in ("species_subsp", "organism_name", "tier_checkm2"):
        if col in meta.columns:
            exc_df = exc_df.merge(meta[[key, col]], on=key, how="left")

    typing = meta[meta[key].astype(str).isin(kept)].copy()
    typing["present_references"] = typing[key].astype(str).map(
        lambda a: ";".join(pset.get(a, ())))
    typing["n_present"] = typing[key].astype(str).map(lambda a: len(pset.get(a, ())))

    # Kept, but alone in every group it belongs to: typeable all the same.
    kept_set = set(kept)
    shared = Counter(r for a in kept for r in pset.get(a, ()))
    alone = sorted(a for a in kept
                   if pset.get(a, ()) and all(shared[r] < 2 for r in pset[a]))
    typing["alone_in_group"] = typing[key].astype(str).isin(alone)
    if alone:
        print(f"  NOTE  {len(alone)} kept genome(s) share no reference with any "
              f"other genome; flagged alone_in_group, not excluded.")

    present_kept = present[present["accession"].astype(str).isin(kept_set)]

    out, pre = args.out_dir, args.prefix
    write_both(present_kept.reset_index(drop=True),
               out / f"{pre}genome_stats_present", "present calls (kept genomes)")
    write_both(double_report, out / f"{pre}double_mapping_report", "combinations")
    write_both(exc_df, out / f"{pre}presence_exclusions", "excluded genomes")
    write_both(typing.reset_index(drop=True),
               out / f"{pre}typing_genome_meta", "typed genomes")


if __name__ == "__main__":
    main()
