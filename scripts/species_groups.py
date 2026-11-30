#!/usr/bin/env python3
"""Assign every kept genome to its GTDB reference groups and write one profile
manifest per group.

A group is one GTDB reference plus every kept genome that reference is present
in. A genome with two present references belongs to both groups: a query that
maps the same way is compared against both, and the answers are combined.

Every member is in the group, not one representative per cluster. popANI is a
distance, so a query identical to one member can sit up to two cluster radii
from that member's representative and miss the same-strain cutoff.

Groups with at least --min-members members get a matrix store in the next
step. A smaller group (by default a single genome) has no within-group pair to
compare, so it gets no store, and a query is compared with its member
directly. has_store records which, so the typer does not have to infer it.

species_groups.tsv gives each group's manifest path relative to itself, so the
table names no build path.
"""

from __future__ import annotations

import argparse
import csv
import pathlib
import shutil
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
                   help="typing_genome_meta.tsv from presence_exclusions.py: "
                        "the included genomes minus the presence exclusions.")
    p.add_argument("--stats-present", type=pathlib.Path, required=True,
                   help="genome_stats_present.parquet from presence_exclusions.py")
    p.add_argument("--profile-db", type=pathlib.Path, required=True,
                   help="profiles.csv -- profile_name,profile_location for every "
                        "sample in the build.")
    p.add_argument("--out-dir", type=pathlib.Path, required=True)
    p.add_argument("--stores-dir", type=pathlib.Path,
                   help="Store folders here whose group no longer has a store "
                        "are deleted, so a stale store cannot ship.")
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

    pdb = pd.read_csv(args.profile_db)
    for col in ("profile_name", "profile_location"):
        if col not in pdb.columns:
            sys.exit(f"ERROR: {args.profile_db} needs columns profile_name, "
                     f"profile_location (has: {', '.join(pdb.columns)})")
    loc = dict(zip(pdb["profile_name"].astype(str), pdb["profile_location"].astype(str)))
    print(f"profile db     : {len(loc)} profiles from {args.profile_db.name}")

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
    if args.stores_dir is not None and args.stores_dir.is_dir():
        keep = set(with_store.group_id)
        for d in sorted(args.stores_dir.iterdir()):
            if d.is_dir() and d.name not in keep:
                shutil.rmtree(d)
                print(f"  removed store of a group that no longer has one: {d}")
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
