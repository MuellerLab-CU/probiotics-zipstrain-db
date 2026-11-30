#!/usr/bin/env python3
"""Assign every included genome to its GTDB reference groups and write one
profile manifest per group.

WHAT A GROUP IS.  One GTDB reference genome, plus EVERY included genome that
reference is PRESENT in. A genome with two present references belongs to both
groups -- that is the point, not a defect: a query that double-maps the same
way gets compared against both groups and the union of the answers is the
candidate set.

THERE IS NO DEREPLICATION.  Groups used to hold one representative per cluster.
They now hold every genome, because a representative is not a safe proxy for
its cluster: popANI is a distance and distances add, so with a 99.999
clustering threshold a query essentially identical to a member could sit up to
two cluster radii from that member's representative --

    d(query, rep) <= d(query, member) + d(member, rep)

-- which on the first build put 18 of 18 EVC001 samples just BELOW the
same-strain cutoff against their representative, while samples of the
representative's own strain cleared it. Comparing against members directly
removes that failure mode, at the cost of a larger within-group pair count.

WHY PER-GROUP STORES AT ALL.  A query is typed by comparing it against the
genomes it could plausibly be, and `zipstrain compare` is all-vs-all over
whatever profiles it is handed. Handing it a pre-built matrix store for the
group means only the query-vs-member column is computed: run_matrix_compare
(matrix_workflow.py:255-300) diffs the requested profiles against the store's
sample list, appends only what is new, and matrix_compare skips every pair that
already carries a completion key.

THE SCOPE IS WHAT MAKES THIS SHIPPABLE.  Each store is built with
`compare --scope <reference>`, which reaches build_matrix_hdf5(genome=scope) and
restricts the store to that one genome's matrix. The store holds roughly one
byte per reference position per sample, so an unscoped 151-reference store over
809 samples measured ~250 GB, while a single ~2.5 Mb reference over a few
hundred members is well under a gigabyte. Scoping is the difference between a
200 GB database and a ~2 GB one.

AND IT FIXES THE KERNEL CHOICE PERMANENTLY.  _validate_existing_matrix_run
(matrix_workflow.py:99-145) compares a query run's min_cov, ani_method/storage
mode and `calculate` against the store's metadata and raises on mismatch. A
store built with calculate=genome_ani under the block kernel can never answer a
query asking for max_identical_stretch. So the stores are built with the anchor
kernel and calculate=all; at group scale the extra cost is affordable, and it is
not recoverable later without a rebuild.

SINGLETON GROUPS get no store (has_store = false). A group with one member has
no within-group pair for the build-time compare to produce, and rather than rely
on how zipstrain handles a zero-pair store, typing against such a group is a
single direct `--method standard` comparison. It is recorded here so the typing
tool can see which branch to take rather than inferring it.
"""

from __future__ import annotations

import argparse
import csv
import pathlib
import sys

import pandas as pd


def read_any(path: pathlib.Path) -> pd.DataFrame:
    if path.suffix.lower() == ".parquet":
        return pd.read_parquet(path)
    sep = "\t" if path.suffix.lower() in (".tsv", ".tab", ".txt") else ","
    return pd.read_csv(path, sep=sep, low_memory=False)


def sanitize(accession: str) -> str:
    """GCF_000196555.1 -> GCF_000196555_1

    The group id becomes a directory name and a Snakemake wildcard, so the
    version dot is flattened exactly as sample names flatten it. Keeping the
    two conventions identical is why a group id can be read back as an
    accession without a lookup table.
    """
    return str(accession).replace(".", "_")


def main() -> None:
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--universe", type=pathlib.Path, required=True,
                   help="typing_genome_meta.tsv from presence_exclusions.py -- "
                        "the included genomes minus the presence exclusions. "
                        "Replaces the old --representatives.")
    p.add_argument("--stats-present", type=pathlib.Path, required=True,
                   help="genome_stats_present.parquet from presence_exclusions.py")
    p.add_argument("--profile-db", type=pathlib.Path, required=True,
                   help="profiles.csv -- profile_name,profile_location for every "
                        "sample in the build.")
    p.add_argument("--out-dir", type=pathlib.Path, required=True)
    p.add_argument("--sample-key", default="assembly_accession")
    p.add_argument("--min-members", type=int, default=2,
                   help="Groups with fewer members than this get no matrix store "
                        "(default: %(default)s). See the module docstring.")
    args = p.parse_args()

    for path in (args.universe, args.stats_present, args.profile_db):
        if not path.is_file():
            sys.exit(f"ERROR: not a file: {path}")

    key = args.sample_key
    universe = read_any(args.universe)
    if key not in universe.columns:
        sys.exit(f"ERROR: {key!r} not in {args.universe}.\n"
                 f"       columns: {', '.join(universe.columns)}")
    universe_accs = sorted(set(universe[key].astype(str)))
    print(f"universe       : {len(universe_accs)} included genome(s) from "
          f"{args.universe.name}")

    present = read_any(args.stats_present)
    for col in ("accession", "genome", "sample"):
        if col not in present.columns:
            sys.exit(f"ERROR: {args.stats_present} has no column {col!r}.\n"
                     f"       columns: {', '.join(present.columns)}")

    # profiles.csv is what compare consumes; the location column is what the
    # group manifests must carry verbatim.
    pdb = pd.read_csv(args.profile_db)
    for col in ("profile_name", "profile_location"):
        if col not in pdb.columns:
            sys.exit(f"ERROR: {args.profile_db} needs columns profile_name, "
                     f"profile_location (has: {', '.join(pdb.columns)})")
    loc = dict(zip(pdb["profile_name"].astype(str), pdb["profile_location"].astype(str)))
    print(f"profile db     : {len(loc)} profiles from {args.profile_db.name}")

    # EVERY included genome, not one representative per cluster.
    sub = present[present["accession"].astype(str).isin(universe_accs)].copy()
    if sub.empty:
        sys.exit("ERROR: no included genome appears in the present table. Check "
                 "that both came from the same run.")

    missing_loc = sorted(set(sub["sample"].astype(str)) - set(loc))
    if missing_loc:
        head = ", ".join(missing_loc[:5]) + (" ..." if len(missing_loc) > 5 else "")
        sys.exit(f"ERROR: {len(missing_loc)} sample(s) have no row in "
                 f"{args.profile_db.name}: {head}\n"
                 f"       A group manifest cannot be written without the profile "
                 f"path, and a silently short manifest would build a store that "
                 f"is missing members.")

    no_group = sorted(set(universe_accs) - set(sub["accession"].astype(str)))
    if no_group:
        # The universe already had the no-presence genomes removed, so these
        # mean the universe and the present table came from different runs.
        sys.exit(f"ERROR: {len(no_group)} included genome(s) have no present "
                 f"reference and so belong to no group: {no_group[:5]}")

    species_col = "ref_species" if "ref_species" in sub.columns else None
    groups_dir = args.out_dir / "groups"
    groups_dir.mkdir(parents=True, exist_ok=True)

    rows = []
    for reference, chunk in sub.groupby("genome", sort=True):
        gid = sanitize(reference)
        members = (chunk[["accession", "sample"]]
                   .drop_duplicates(subset=["accession"])
                   .sort_values("accession", kind="mergesort"))
        has_store = len(members) >= args.min_members

        gdir = groups_dir / gid
        gdir.mkdir(parents=True, exist_ok=True)
        manifest = gdir / "profiles.csv"
        with open(manifest, "w", newline="") as fh:
            w = csv.writer(fh)
            w.writerow(["profile_name", "profile_location"])
            for _, row in members.iterrows():
                w.writerow([row["sample"], loc[str(row["sample"])]])

        rows.append({
            "group_id": gid,
            "reference": reference,
            "ref_species": (chunk[species_col].dropna().iloc[0]
                            if species_col and chunk[species_col].notna().any() else ""),
            "n_members": len(members),
            "has_store": has_store,
            "within_group_pairs": len(members) * (len(members) - 1) // 2,
            # Relative to this table, so it names no build path.
            "profiles_csv": str(manifest.relative_to(args.out_dir)),
            "members": ";".join(members["accession"].astype(str)),
            "member_samples": ";".join(members["sample"].astype(str)),
        })

    index = pd.DataFrame(rows).sort_values("n_members", ascending=False)
    args.out_dir.mkdir(parents=True, exist_ok=True)
    index_path = args.out_dir / "species_groups.tsv"
    index.to_csv(index_path, sep="\t", index=False)

    with_store = index[index.has_store]
    print(f"\ngroups: {len(index)}  ({len(with_store)} with a matrix store, "
          f"{len(index) - len(with_store)} singleton)")
    print(f"  within-group pairs to compute at build: "
          f"{int(with_store.within_group_pairs.sum())}")
    print(f"  largest group: {int(index.n_members.max())} members "
          f"({int(index.within_group_pairs.max())} pairs)")
    print()
    for _, row in index.head(12).iterrows():
        mark = "store " if row.has_store else "single"
        print(f"  {mark}  {row.n_members:4d} members  {row.within_group_pairs:7d} pairs  "
              f"{row.reference}  {row.ref_species}")
    if len(index) > 12:
        print(f"  ... and {len(index) - 12} more")
    print(f"\nwrote {index_path}")
    print(f"wrote {len(index)} manifest(s) under {groups_dir}/<group_id>/profiles.csv")


if __name__ == "__main__":
    main()
