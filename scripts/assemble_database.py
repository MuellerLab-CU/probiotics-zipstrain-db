#!/usr/bin/env python3
"""Assemble the shippable typing database from a finished build.

WHAT SHIPS, and why each piece is needed to type a new sample:

  reference/   the FASTA, its .fai, the STB and the bowtie2 index. A query MUST
               be mapped against the same reference or its profile is not
               comparable to anything in here.
  assets/      bed, genome lengths, null model, profiling contract -- so a query
               is profiled under the same contract, and without re-paying the
               fixed asset-generation cost.
  profiles/    per --ship-profiles: all | singletons_only | none.
               A group with one member has no store, so typing against it is a
               direct `--method standard` comparison that must read that
               member's profile -- those are shipped regardless of the flag.
               Whether a STORED group's member profiles are read when a query
               is appended is not yet confirmed; until it is, singletons_only
               is the smallest safe setting and `all` is the safe one.
  stores/      one scoped matrix store per group -- the fast query path.
  tables/      species_groups, the typing universe, the exclusion record and
               the double-mapping report. No representatives.tsv and no
               cluster_synonyms.tsv: there is no dereplication, so every
               included genome sits in its group directly and nothing stands
               in for anything else.

matrix_profiles/ IS DELETED from each shipped store. _stage_profiles
(matrix_workflow.py:176) wipes and repopulates that directory on every append,
so it is transient -- and what it holds at build time are symlinks into the
build machine's scratch, which on a user's machine are dangling links that look
like a corrupt store.

WHY PYTHON AND NOT SHELL.  The profile selection has to join the genome
universe to profiles.csv on a derived key (a sample is
<accession, dots flattened>__s<seed>__d<depth>, so the join is on a prefix).
Done in awk, a missing header column leaves the field index unset and `$c`
silently becomes the whole line, which ships a database with the wrong profiles
and no error. Every lookup here fails loudly instead.
"""

from __future__ import annotations

import argparse
import csv
import datetime
import pathlib
import shutil
import sys


def human(nbytes: float) -> str:
    for unit in ("B", "KiB", "MiB", "GiB", "TiB"):
        if nbytes < 1024 or unit == "TiB":
            return f"{nbytes:.1f} {unit}"
        nbytes /= 1024
    return f"{nbytes:.1f} TiB"


def tree_size(path: pathlib.Path) -> int:
    if not path.exists():
        return 0
    if path.is_file():
        return path.stat().st_size
    return sum(p.stat().st_size for p in path.rglob("*") if p.is_file())


def read_tsv(path: pathlib.Path) -> list[dict]:
    with open(path, newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def copy_into(src: pathlib.Path, dest_dir: pathlib.Path, label: str,
              required: bool = True) -> bool:
    dest_dir.mkdir(parents=True, exist_ok=True)
    if not src.exists():
        if required:
            sys.exit(f"ERROR: {label} not found: {src}")
        print(f"  (skipped {label}: {src.name} not present)")
        return False
    shutil.copy2(src, dest_dir / src.name)
    return True


def main() -> None:
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--out-dir", type=pathlib.Path, required=True)
    p.add_argument("--reference", type=pathlib.Path, required=True)
    p.add_argument("--stb", type=pathlib.Path, required=True)
    p.add_argument("--bowtie2-prefix", type=pathlib.Path, required=True,
                   help="Index prefix; <prefix>*.bt2 / *.bt2l are copied.")
    p.add_argument("--assets", type=pathlib.Path, nargs="+", required=True,
                   help="bed, genome lengths, null model, profiling contract.")
    p.add_argument("--tables", type=pathlib.Path, nargs="+", required=True,
                   help="TSVs copied verbatim into tables/.")
    p.add_argument("--universe", type=pathlib.Path, required=True,
                   help="typing_genome_meta.tsv -- the included genomes minus "
                        "the presence exclusions. Replaces --representatives; "
                        "there is no dereplication.")
    p.add_argument("--group-index", type=pathlib.Path, required=True,
                   help="species_groups.tsv, used to work out which genomes "
                        "belong to a group with no store.")
    p.add_argument("--ship-profiles", default="singletons_only",
                   choices=["all", "singletons_only", "none"],
                   help="Which profiles land in profiles/ (default: "
                        "%(default)s). See the module docstring.")
    p.add_argument("--profile-db", type=pathlib.Path, required=True,
                   help="profiles.csv for the whole build.")
    p.add_argument("--stores-dir", type=pathlib.Path, required=True,
                   help="species_groups/stores -- one subdirectory per group.")
    p.add_argument("--panel-manifest", type=pathlib.Path, required=True)
    p.add_argument("--sample-key", default="assembly_accession")
    p.add_argument("--extra", nargs="*", default=[],
                   help="Additional key=value rows for the database manifest.")
    args = p.parse_args()

    db = args.out_dir
    for sub in ("reference", "assets", "profiles", "stores", "tables"):
        (db / sub).mkdir(parents=True, exist_ok=True)

    # ------------------------------------------------------------ reference
    copy_into(args.reference, db / "reference", "reference FASTA")
    copy_into(args.stb, db / "reference", "STB")
    # The .fai is written beside the reference by samtools. Carrying it means a
    # query run does not have to regenerate it, which would need the user's
    # reference directory to be writable.
    copy_into(pathlib.Path(str(args.reference) + ".fai"), db / "reference",
              "reference .fai", required=False)

    idx = sorted(args.bowtie2_prefix.parent.glob(args.bowtie2_prefix.name + "*.bt2")) \
        + sorted(args.bowtie2_prefix.parent.glob(args.bowtie2_prefix.name + "*.bt2l"))
    if not idx:
        sys.exit(f"ERROR: no bowtie2 index files matching "
                 f"{args.bowtie2_prefix}*.bt2[l]\n"
                 f"       Without the index a user cannot map a query, and the "
                 f"database would be unusable.")
    for f in idx:
        shutil.copy2(f, db / "reference" / f.name)
    print(f"reference: FASTA + STB + {len(idx)} index file(s)")

    # --------------------------------------------------------------- assets
    for f in args.assets:
        copy_into(f, db / "assets", f"asset {f.name}")
    print(f"assets   : {len(args.assets)} file(s)")

    for f in args.tables:
        copy_into(f, db / "tables", f"table {f.name}")
    print(f"tables   : {len(args.tables)} file(s)")

    # ---------------------------------------------------------- the profiles
    universe = read_tsv(args.universe)
    if not universe:
        sys.exit(f"ERROR: {args.universe} has no rows.")
    if args.sample_key not in universe[0]:
        sys.exit(f"ERROR: {args.universe} has no {args.sample_key!r} "
                 f"column (has: {', '.join(universe[0])})")
    # Flattened, because a sample name is the accession with its version dot
    # replaced by an underscore.
    all_sane = {r[args.sample_key].replace(".", "_") for r in universe
                if r.get(args.sample_key)}
    print(f"\nincluded genomes: {len(all_sane)}")

    # Genomes in a group with NO store. Those groups are typed with
    # `--method standard`, which has no store to read and must have the
    # profile file -- so these can never be omitted, whatever ship_profiles
    # says.
    groups = read_tsv(args.group_index)
    needed: set[str] = set()
    for g in groups:
        if str(g.get("has_store", "")).strip().lower() == "true":
            continue
        for acc in str(g.get("members", "")).split(";"):
            if acc.strip():
                needed.add(acc.strip().replace(".", "_"))

    if args.ship_profiles == "all":
        wanted = set(all_sane)
    elif args.ship_profiles == "singletons_only":
        wanted = set(needed)
    else:                                       # "none"
        wanted = set()
    if args.ship_profiles != "all" and needed - wanted:
        # Defensive: "none" cannot drop a storeless group's profile without
        # making that group untypeable, so force those back in and say so.
        forced = sorted(needed - wanted)
        print(f"  NOTE  ship_profiles={args.ship_profiles} but {len(forced)} "
              f"genome(s) are in a group with no store and are shipped anyway: "
              f"{forced[:3]}", file=sys.stderr)
        wanted |= needed

    print(f"ship_profiles   : {args.ship_profiles} -> {len(wanted)} profile(s) "
          f"({len(needed)} required by storeless groups)")

    with open(args.profile_db, newline="") as fh:
        rows = list(csv.DictReader(fh))
    if not rows or "profile_name" not in rows[0] or "profile_location" not in rows[0]:
        sys.exit(f"ERROR: {args.profile_db} needs profile_name,profile_location")

    # One row per profile_name. profile_db emits that already, but a duplicate
    # would be copied twice and written to the shipped profiles.csv twice, and
    # nothing downstream would say so -- a repeated name in a profile-db is
    # exactly what `append-matrix-db` rejects as "sample names must be new".
    # A repeat pointing at a DIFFERENT file is worse: it is ambiguous, so it
    # fails rather than picking one.
    seen_loc: dict[str, str] = {}
    deduped = []
    for row in rows:
        nm, lc = row["profile_name"], row["profile_location"]
        if nm in seen_loc:
            if seen_loc[nm] != lc:
                sys.exit(f"ERROR: {args.profile_db} lists {nm!r} twice with "
                         f"different locations:\n"
                         f"         {seen_loc[nm]}\n"
                         f"         {lc}\n"
                         f"       Which profile belongs to that sample is "
                         f"ambiguous; fix the profile db.")
            continue
        seen_loc[nm] = lc
        deduped.append(row)
    if len(deduped) != len(rows):
        print(f"  NOTE  {len(rows) - len(deduped)} duplicate row(s) in "
              f"{args.profile_db.name} collapsed", file=sys.stderr)
    rows = deduped

    manifest_rows = []
    matched = set()
    for row in rows:
        name = row["profile_name"]
        acc = name.split("__s", 1)[0]
        if acc not in wanted:
            continue
        src = pathlib.Path(row["profile_location"])
        if not src.is_file():
            sys.exit(f"ERROR: profile for {acc} is missing: {src}")
        dest_rel = f"profiles/{name}_profile.parquet"
        shutil.copy2(src, db / dest_rel)
        manifest_rows.append((name, dest_rel))
        matched.add(acc)

    if wanted and not manifest_rows:
        sys.exit(f"ERROR: no included genome matched a row in "
                 f"{args.profile_db}.\n"
                 f"       genomes      e.g. {sorted(wanted)[:3]}\n"
                 f"       profile names e.g. {[r['profile_name'] for r in rows[:3]]}\n"
                 f"       These must share the <accession>__s<seed>__d<depth> "
                 f"convention; the database would otherwise ship with no "
                 f"profiles at all.")
    missing = sorted(wanted - matched)
    if missing:
        head = ", ".join(missing[:5]) + (" ..." if len(missing) > 5 else "")
        sys.exit(f"ERROR: {len(missing)} genome(s) have no profile in "
                 f"{args.profile_db.name}: {head}\n"
                 f"       Shipping a group member without its profile makes "
                 f"that group untypeable.")

    # profiles.csv with RELATIVE locations: an absolute path into the build
    # machine's scratch is meaningless on a user's machine.
    with open(db / "profiles.csv", "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["profile_name", "profile_location"])
        w.writerows(sorted(manifest_rows))
    print(f"profiles : {len(manifest_rows)} copied, paths relative to the "
          f"database root")

    # ---------------------------------------------------------- the stores
    n_stores = 0
    for gdir in sorted(args.stores_dir.glob("*/")):
        inter = gdir / "intermediate_files"
        store = inter / "matrix_db.h5"
        if not store.is_file():
            continue
        gid = gdir.name.rstrip("/")
        dest = db / "stores" / gid
        dest.mkdir(parents=True, exist_ok=True)
        shutil.copy2(store, dest / "matrix_db.h5")
        for extra in ("matrix_compare.duckdb", "reference_cleaned.stb"):
            if (inter / extra).is_file():
                shutil.copy2(inter / extra, dest / extra)
        # The within-group matrix: the background distribution of popANI among
        # DIFFERENT products in this group, which is what a confidence
        # threshold for "same strain" has to be read against.
        wg = gdir / "all_comparisons.parquet"
        if wg.is_file():
            shutil.copy2(wg, dest / "within_group.parquet")
        # Explicitly NOT copied: matrix_profiles/ -- see the module docstring.
        n_stores += 1
    if n_stores == 0:
        print("  WARN  no per-group matrix store was found; the database will "
              "work but every query falls back to a full compare",
              file=sys.stderr)
    print(f"stores   : {n_stores}")

    # -------------------------------------------------------- the manifest
    panel = read_tsv(args.panel_manifest) if args.panel_manifest.is_file() else []
    fields = [(r["key"], r["value"]) for r in panel if r.get("key") != "key"]
    fields += [
        ("database_built_utc", datetime.datetime.now(
            datetime.timezone.utc).isoformat(timespec="seconds")),
        # NOT "n_representatives": nothing represents anything here. The
        # universe is every included genome; the shipped profile count is a
        # separate number because ship_profiles may be narrower than it.
        ("n_genomes", len(all_sane)),
        ("n_profiles_shipped", len(manifest_rows)),
        ("ship_profiles", args.ship_profiles),
        ("dereplicated", "false"),
        ("n_group_stores", n_stores),
    ]
    for item in args.extra:
        if "=" not in item:
            sys.exit(f"ERROR: --extra expects key=value, got {item!r}")
        k, v = item.split("=", 1)
        fields.append((k, v))
    fields.append((
        "store_contract_note",
        "a query run MUST pass the same min_cov, ani_method and calculate as "
        "store_min_cov / store_ani_method / store_calculate, or zipstrain "
        "rejects the store (matrix_workflow._validate_existing_matrix_run)"))

    with open(db / "manifest.tsv", "w") as fh:
        fh.write("key\tvalue\n")
        for k, v in fields:
            fh.write(f"{k}\t{v}\n")

    print(f"\nwrote {db / 'manifest.tsv'}")
    for sub in ("reference", "assets", "profiles", "stores", "tables"):
        print(f"  {sub:11s} {human(tree_size(db / sub))}")
    print(f"  {'TOTAL':11s} {human(tree_size(db))}")


if __name__ == "__main__":
    main()
