#!/usr/bin/env python3
"""Derive the present-reference set per probiotic, count double mapping, and
exclude the genomes that cannot be resolved.

TWO EXCLUSION RULES, both applied to the RAW presence calls.

RULE A -- maps to nothing.  A probiotic with no present reference was never
detected by the panel, so no query read can ever be assigned to it. It is
excluded outright.

RULE B -- unresolvable double mapping.  For a probiotic p with present set S(p)
of two or more references, ask of each reference r in S(p): does some OTHER
probiotic have r as its ONLY present reference? If that holds for EVERY r in
S(p), exclude p.

The reasoning is about what a mixed sample looks like. If every reference in
p's signature can be produced on its own by some other product, then a sample
containing that set of other products presents an identical presence pattern to
a sample containing p alone, and nothing downstream can tell them apart. In
this dataset that is the B. longum + B. infantis case: both references are the
sole reference of many single-mapping products, so a sample holding one of each
is indistinguishable from the two subsp. suis / unspecified genomes.

If instead one reference in S(p) is never seen alone, that reference is a
positive marker: its presence can only arise from p's group, and the group
stays resolvable. That is why B. animalis_B, sp959028125, sp959020145 and
pseudolongum_C do NOT trigger an exclusion -- no single probiotic maps to them,
so they carry information rather than ambiguity. It is also why the earlier
plan to delete those references from GTDB was dropped: they are the thing that
makes their groups identifiable.

ONE PASS IS A FIXED POINT.  The "sole-present elsewhere" set is built from
probiotics with exactly one present reference, and Rule B only ever excludes
probiotics with two or more. So no exclusion can remove a genome that another
genome's verdict depended on, and iterating would change nothing.

WHAT IS DELIBERATELY NOT EXCLUDED.  A probiotic that is the only member of its
GTDB reference group is kept. It shares no comparison with anything, so
dereplication cannot evaluate it -- but it is perfectly typeable: a query
hitting that reference can only be that product. Those genomes are flagged in
the report, not removed.

NO BREADTH FLOOR BY DEFAULT.  --min-breadth exists but defaults to 0, and it
should stay there. A floor around 0.55 was considered and rejected on the data:
the marginally-covered secondary references carry 0.9-1.3 M co-coverable sites
against the primaries' 1.3-1.6 M, so low breadth there means "covers half of a
reference", not "little evidence". Worse, a floor drops both B. infantis hits
(breadth 0.506 and 0.518), which makes both references single-present and stops
Rule B firing at all -- the one real exclusion disappears.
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
                   help="included_genome_meta.tsv -- the full genome universe.")
    p.add_argument("--out-dir", type=pathlib.Path, required=True)
    p.add_argument("--prefix", default="")
    p.add_argument("--sample-key", default="assembly_accession")
    p.add_argument("--presence-col", default="presence")
    p.add_argument("--present-value", default="present")
    p.add_argument("--rank-by", default="breadth",
                   help="Column ranked within a sample to give present_rank "
                        "(default: %(default)s). breadth, not ber: ber degenerates "
                        "to breadth once coverage is high, since "
                        "ber = breadth / (1 - exp(-0.883*coverage)) and the "
                        "denominator is 1 at these depths.")
    p.add_argument("--min-breadth", type=float, default=0.0,
                   help="Optional breadth floor on a presence call. Default 0 "
                        "(disabled) -- see the module docstring for why a floor "
                        "removes the only real exclusion.")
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
    if args.min_breadth > 0:
        before = len(present)
        present = present[present[args.rank_by] >= args.min_breadth]
        print(f"  --min-breadth {args.min_breadth}: {before} -> {len(present)} "
              f"presence call(s)  [NOT RECOMMENDED -- see docstring]")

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
    # A reference is "sole" if some probiotic has it as its ONLY present
    # reference. Those probiotics all have |S| == 1 and so can never be excluded
    # by rule B, which is why this set does not need recomputing after exclusion.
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

    # Kept, but alone in every reference group it belongs to: nothing to compare
    # against, so dereplication cannot evaluate it. Typeable all the same.
    kept_set = set(kept)
    shared = Counter(r for a in kept for r in pset.get(a, ()))
    alone = sorted(a for a in kept
                   if pset.get(a, ()) and all(shared[r] < 2 for r in pset[a]))
    typing["alone_in_group"] = typing[key].astype(str).isin(alone)
    if alone:
        print(f"  NOTE  {len(alone)} kept genome(s) share no reference with any "
              f"other probiotic: dereplication cannot evaluate them, but a query "
              f"hitting their reference can only be that product. Flagged as "
              f"alone_in_group, not excluded.")

    present_kept = present[present["accession"].astype(str).isin(kept_set)]

    out, pre = args.out_dir, args.prefix
    write_both(present_kept.reset_index(drop=True),
               out / f"{pre}genome_stats_present", "present calls (kept genomes)")
    write_both(double_report, out / f"{pre}double_mapping_report", "combinations")
    write_both(exc_df, out / f"{pre}presence_exclusions", "excluded genomes")
    write_both(typing.reset_index(drop=True),
               out / f"{pre}typing_genome_meta", "dereplication universe")


if __name__ == "__main__":
    main()
