#!/usr/bin/env python3
"""Turn the candidate table + a CheckM2 report into the included-genome metadata
the rest of the pipeline keys on.

Replaces the two-script sequence checkm2_out_format_drep.py -> preprocess_drep.py.
Three things changed in the merge, each for a reason:

1. IT NO LONGER MOVES FASTA FILES.  preprocess_drep.py relocated every rejected
   genome out of the input directory with shutil.move. Inside a workflow that is
   fatal in two ways: re-running raises FileNotFoundError because the file is
   already gone, and it destroys the ability to re-run at a different quality
   cut, because the inputs no longer exist where they were. Nothing here writes
   to the genome directory. Exclusion is expressed as a row in
   excluded_genome_meta.tsv, and the simulate rule selects genomes by accession,
   so an excluded genome is simply never simulated.

2. CHECKM2's OWN NUMBERS ARE CARRIED THROUGH.  preprocess_drep.py merged back
   only `tier_checkm2`, so included_genome_meta.tsv kept NCBI-reported
   checkm_completeness -- null for 12 of 809 -- and the CheckM2 values that
   decided the tiering were discarded. Representative selection then ranked on
   a column that is both a different method and partly missing. Both CheckM2
   columns are now emitted as checkm2_completeness / checkm2_contamination, and
   the NCBI columns are left untouched beside them.

3. SUBSPECIES RULES ARE DATA, NOT CODE.  The original hardcoded fifteen
   Bifidobacterium subspecies cases. They now come from a TSV so this script --
   and the workflow around it -- stays taxon-agnostic. Without the file,
   species_subsp is a copy of species and the run says so.

TIERING is unchanged in substance (the thresholds are Barry's), but every bound
is a parameter rather than a literal, so a different taxon needs no edit here:

  Tier1  assembly_level in {Complete Genome, Chromosome}
         AND n_contigs <= 3 AND contig_n50 >= 1.7 Mb
         AND 1.7 Mb <= total_length <= 3.3 Mb
  Tier2  n_contigs <= 250 AND contig_n50 >= 20 kb
         AND 1.7 Mb <= total_length <= 3.3 Mb
         AND completeness >= 95 AND contamination <= 5
  else   Rejected

Note that Tier1 does not test completeness or contamination. That is deliberate
and matches the original: a closed genome at 1-3 contigs with a plausible length
is being judged on assembly structure, not on a marker-gene estimate.
"""

from __future__ import annotations

import argparse
import pathlib
import sys

import numpy as np
import pandas as pd

TIER1, TIER2, REJECTED = "Tier1", "Tier2", "Rejected"

# Columns the candidate table must carry for tiering to be possible at all.
REQUIRED = ["assembly_accession", "assembly_level", "n_contigs",
            "contig_n50", "total_length"]


def read_table(path: pathlib.Path, comment: str | None = None) -> pd.DataFrame:
    """Read a TSV/CSV. `comment` is passed only for the rules file: pandas
    treats the character as a comment start ANYWHERE on a line, which would
    truncate a strain name containing it, so the data tables never use it."""
    sep = "\t" if path.suffix.lower() in (".tsv", ".tab", ".txt") else ","
    return pd.read_csv(path, sep=sep, low_memory=False, comment=comment)


def num(frame: pd.DataFrame, col: str) -> pd.Series:
    """Numeric view of a column; absent or unparseable becomes NaN."""
    if col not in frame.columns:
        return pd.Series(np.nan, index=frame.index)
    return pd.to_numeric(frame[col], errors="coerce")


def apply_subspecies(meta: pd.DataFrame, rules_path: pathlib.Path | None) -> pd.DataFrame:
    """Add species_subsp from a rules TSV: species, marker, label.

    A row means "where `species` matches and `marker` occurs in organism_name,
    call it `label`". An empty marker is the species' catch-all and is applied
    only after every marked rule for that species has failed, so rule order
    inside a species does not matter. Anything unmatched keeps `species`.

    str.contains(na=False) rather than the original's `in x`, which raised
    TypeError on a missing organism_name instead of simply not matching.
    """
    if "species" not in meta.columns:
        sys.exit("ERROR: candidate table has no 'species' column.")
    meta["species_subsp"] = meta["species"].astype("string")

    if rules_path is None:
        print("  no --subspecies-rules given: species_subsp = species")
        return meta
    if not rules_path.is_file():
        sys.exit(f"ERROR: --subspecies-rules not a file: {rules_path}")

    rules = read_table(rules_path, comment="#")
    for col in ("species", "marker", "label"):
        if col not in rules.columns:
            sys.exit(f"ERROR: {rules_path} needs columns species, marker, label "
                     f"(has: {', '.join(rules.columns)})")
    if "organism_name" not in meta.columns:
        sys.exit("ERROR: --subspecies-rules given but the candidate table has no "
                 "'organism_name' column to match markers against.")

    organism = meta["organism_name"].astype("string")
    marked = rules[rules["marker"].notna() & (rules["marker"].astype(str).str.strip() != "")]
    fallback = rules[~rules.index.isin(marked.index)]

    # Marked rules first. `claimed` keeps a later rule from overwriting an
    # earlier match, which is what makes the fallback pass safe.
    claimed = pd.Series(False, index=meta.index)
    applied = 0
    for _, rule in marked.iterrows():
        hit = (~claimed
               & meta["species"].eq(rule["species"])
               & organism.str.contains(str(rule["marker"]), case=False,
                                       regex=False, na=False))
        if hit.any():
            meta.loc[hit, "species_subsp"] = rule["label"]
            claimed |= hit
            applied += 1

    for _, rule in fallback.iterrows():
        hit = ~claimed & meta["species"].eq(rule["species"])
        if hit.any():
            meta.loc[hit, "species_subsp"] = rule["label"]
            claimed |= hit

    print(f"  subspecies rules: {len(rules)} read, {applied} matched something; "
          f"{int(claimed.sum())} genome(s) relabelled")
    unused = len(marked) - applied
    if unused:
        print(f"  NOTE  {unused} marked rule(s) matched nothing -- check the "
              f"marker spelling against organism_name", file=sys.stderr)
    return meta


# NCBI strain fields often hold a placeholder instead of being empty.
NAME_PLACEHOLDERS = {"", "na", "n/a", "nan", "missing", "not applicable",
                     "not provided", "unknown", "none"}
NAME_SOURCES = ["user_strain_name", "strain"]


def add_strain_name(meta: pd.DataFrame, key: str) -> pd.DataFrame:
    """strain_name = user_strain_name, else strain, else the accession.

    The accession stays the identifier; strain_name is for display, and
    strain_name_source says which column it came from so a report can say
    "strain unnamed" instead of presenting an accession as a strain name.
    """
    name = pd.Series(pd.NA, index=meta.index, dtype="object")
    source = pd.Series(pd.NA, index=meta.index, dtype="object")
    placeholders = 0
    for col in NAME_SOURCES:
        if col not in meta.columns:
            continue
        raw = meta[col].astype("string").str.strip()
        usable = raw.notna() & ~raw.str.lower().isin(NAME_PLACEHOLDERS)
        placeholders += int((raw.notna() & (raw != "") & ~usable).sum())
        take = name.isna() & usable
        name[take] = raw[take]
        source[take] = col
    fallback = name.isna()
    name[fallback] = meta.loc[fallback, key].astype(str)
    source[fallback] = "accession"
    meta["strain_name"] = name
    meta["strain_name_source"] = source
    counts = meta["strain_name_source"].value_counts()
    print("  strain_name_source: " + ", ".join(
        f"{s} {int(counts.get(s, 0))}" for s in NAME_SOURCES + ["accession"]))
    if placeholders:
        print(f"  NOTE  {placeholders} placeholder value(s) such as 'missing' were "
              f"treated as no name")
    return meta


def assign_tier(meta: pd.DataFrame, args: argparse.Namespace) -> pd.Series:
    level = meta["assembly_level"].astype("string")
    contigs = num(meta, "n_contigs")
    n50 = num(meta, "contig_n50")
    length = num(meta, "total_length")
    compl = num(meta, "checkm2_completeness")
    contam = num(meta, "checkm2_contamination")

    plausible_length = length.between(args.min_length, args.max_length)

    # NaN in any comparison yields False, so a genome missing a field cannot be
    # promoted by accident -- it falls through to Rejected and appears in the
    # exclusion report, which is the visible outcome we want.
    is_t1 = (level.isin(args.complete_levels)
             & (contigs <= args.tier1_max_contigs)
             & (n50 >= args.tier1_min_n50)
             & plausible_length)
    is_t2 = ((contigs <= args.tier2_max_contigs)
             & (n50 >= args.tier2_min_n50)
             & plausible_length
             & (compl >= args.min_completeness)
             & (contam <= args.max_contamination))

    return pd.Series(np.where(is_t1, TIER1, np.where(is_t2, TIER2, REJECTED)),
                     index=meta.index, dtype="string")


def main() -> None:
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--candidates", type=pathlib.Path, required=True,
                   help="reviewed_candidates.tsv -- one row per candidate genome.")
    p.add_argument("--checkm2", type=pathlib.Path, required=True,
                   help="CheckM2 quality_report.tsv.")
    p.add_argument("--out-dir", type=pathlib.Path, required=True)
    p.add_argument("--prefix", default="")
    p.add_argument("--subspecies-rules", type=pathlib.Path,
                   help="TSV with columns species, marker, label. Omit to leave "
                        "species_subsp equal to species.")
    p.add_argument("--accession-key", default="assembly_accession")

    # Genome-size dependent, so no default: a new taxon must not inherit these.
    p.add_argument("--min-length", type=int, required=True)
    p.add_argument("--max-length", type=int, required=True)
    p.add_argument("--tier1-min-n50", type=int, required=True)
    p.add_argument("--tier1-max-contigs", type=int, default=3)
    p.add_argument("--tier2-max-contigs", type=int, default=250)
    p.add_argument("--tier2-min-n50", type=int, default=20_000)
    p.add_argument("--min-completeness", type=float, default=95.0)
    p.add_argument("--max-contamination", type=float, default=5.0)
    p.add_argument("--complete-levels", nargs="*",
                   default=["Complete Genome", "Chromosome"])
    p.add_argument("--allow-missing-checkm2", action="store_true",
                   help="Treat candidates with no CheckM2 row as Rejected instead "
                        "of failing. Off by default: a missing row usually means "
                        "CheckM2 skipped the file, which is worth knowing about.")
    args = p.parse_args()

    for path in (args.candidates, args.checkm2):
        if not path.is_file():
            sys.exit(f"ERROR: not a file: {path}")

    meta = read_table(args.candidates)
    key = args.accession_key
    if key not in meta.columns:
        sys.exit(f"ERROR: {args.candidates} has no {key!r} column.\n"
                 f"       columns: {', '.join(meta.columns)}")
    missing = [c for c in REQUIRED if c not in meta.columns and c != key]
    if missing:
        sys.exit(f"ERROR: {args.candidates} is missing {missing}, which tiering "
                 f"needs.\n       columns: {', '.join(meta.columns)}")

    # Which of two rows for one accession is right cannot be decided here.
    dupes = sorted(meta.loc[meta[key].duplicated(keep=False), key].astype(str).unique())
    if dupes:
        sys.exit(f"ERROR: {len(dupes)} {key} value(s) appear more than once in "
                 f"{args.candidates.name}: {', '.join(dupes[:10])}")
    print(f"candidates: {len(meta)} genomes from {args.candidates.name}")

    # ----------------------------------------------------------- CheckM2
    qc = read_table(args.checkm2)
    for col in ("Name", "Completeness", "Contamination"):
        if col not in qc.columns:
            sys.exit(f"ERROR: {args.checkm2} has no {col!r} column -- is this a "
                     f"CheckM2 quality_report.tsv?\n"
                     f"       columns: {', '.join(qc.columns)}")
    # removesuffix, not re.sub('.fna',...): in a regex the dot is a wildcard and
    # the pattern is unanchored, so the original would also strip a mid-name
    # match. CheckM2 -x .fna already reports the bare stem, so this is belt and
    # braces for a report produced some other way.
    qc = qc.assign(**{key: qc["Name"].astype(str).map(
        lambda s: s.removesuffix(".fna").removesuffix(".fa").removesuffix(".fasta"))})
    qc = qc.drop_duplicates(subset=[key])
    qc = qc[[key, "Completeness", "Contamination"]].rename(columns={
        "Completeness": "checkm2_completeness",
        "Contamination": "checkm2_contamination"})
    print(f"checkm2   : {len(qc)} rows from {args.checkm2.name}")

    # Collisions would silently shadow the fresh values on a re-run over an
    # already-annotated table.
    meta = meta.drop(columns=[c for c in ("checkm2_completeness",
                                          "checkm2_contamination",
                                          "tier_checkm2", "species_subsp",
                                          "strain_name", "strain_name_source")
                              if c in meta.columns])
    meta = meta.merge(qc, on=key, how="left")

    no_qc = meta[meta["checkm2_completeness"].isna()][key].tolist()
    if no_qc:
        head = ", ".join(no_qc[:5]) + (" ..." if len(no_qc) > 5 else "")
        if args.allow_missing_checkm2:
            print(f"  WARN  {len(no_qc)} candidate(s) have no CheckM2 row and will "
                  f"be Rejected: {head}", file=sys.stderr)
        else:
            sys.exit(f"ERROR: {len(no_qc)} candidate(s) have no CheckM2 row: {head}\n"
                     f"       Either CheckM2 did not see these FASTAs (check the "
                     f"genome directory and -x extension) or the accessions do not "
                     f"line up. Pass --allow-missing-checkm2 to treat them as "
                     f"Rejected instead.")

    extra = set(qc[key]) - set(meta[key])
    if extra:
        print(f"  NOTE  {len(extra)} CheckM2 row(s) have no candidate entry and are "
              f"ignored, e.g. {sorted(extra)[:3]}", file=sys.stderr)

    # ------------------------------------------------------- annotate + tier
    meta = apply_subspecies(meta, args.subspecies_rules)
    meta = add_strain_name(meta, key)
    meta["tier_checkm2"] = assign_tier(meta, args)

    counts = meta["tier_checkm2"].value_counts()
    print("\ntier_checkm2:")
    for tier in (TIER1, TIER2, REJECTED):
        print(f"  {tier:10s} {int(counts.get(tier, 0))}")
    if "tier" in meta.columns:
        print("\noriginal tier x tier_checkm2:")
        print(pd.crosstab(meta["tier"], meta["tier_checkm2"]).to_string())

    included = meta[meta["tier_checkm2"] != REJECTED].copy()
    excluded = meta[meta["tier_checkm2"] == REJECTED].copy()
    if included.empty:
        sys.exit("ERROR: every candidate was Rejected. Check the length bounds "
                 "(--min-length/--max-length) against this taxon's genome size.")

    # Why each rejection happened, so the exclusion list is reviewable rather
    # than a bare list of accessions.
    if not excluded.empty:
        length = num(excluded, "total_length")
        reasons = pd.Series("", index=excluded.index, dtype=object)
        def add(mask: pd.Series, text: str) -> None:
            reasons.loc[mask.fillna(True)] += (reasons.loc[mask.fillna(True)]
                                               .where(lambda s: s == "", "; ") + text)
        add(~length.between(args.min_length, args.max_length),
            f"length outside {args.min_length}-{args.max_length}")
        add(~(num(excluded, "n_contigs") <= args.tier2_max_contigs),
            f"contigs > {args.tier2_max_contigs}")
        add(~(num(excluded, "contig_n50") >= args.tier2_min_n50),
            f"N50 < {args.tier2_min_n50}")
        add(~(num(excluded, "checkm2_completeness") >= args.min_completeness),
            f"completeness < {args.min_completeness}")
        add(~(num(excluded, "checkm2_contamination") <= args.max_contamination),
            f"contamination > {args.max_contamination}")
        excluded["exclusion_reason"] = reasons.replace("", "failed tiering")

    args.out_dir.mkdir(parents=True, exist_ok=True)
    inc_path = args.out_dir / f"{args.prefix}included_genome_meta.tsv"
    exc_path = args.out_dir / f"{args.prefix}excluded_genome_meta.tsv"
    sum_path = args.out_dir / f"{args.prefix}qc_summary.tsv"
    included.to_csv(inc_path, sep="\t", index=False)
    excluded.to_csv(exc_path, sep="\t", index=False)

    pd.DataFrame([
        ("candidates", len(meta)),
        ("included", len(included)),
        ("excluded", len(excluded)),
        ("tier1", int(counts.get(TIER1, 0))),
        ("tier2", int(counts.get(TIER2, 0))),
        ("checkm2_missing", len(no_qc)),
        ("min_length", args.min_length),
        ("max_length", args.max_length),
        ("min_completeness", args.min_completeness),
        ("max_contamination", args.max_contamination),
    ], columns=["key", "value"]).to_csv(sum_path, sep="\t", index=False)

    print(f"\nwrote {inc_path}  [{len(included)} included]")
    print(f"wrote {exc_path}  [{len(excluded)} excluded]")
    print(f"wrote {sum_path}")
    print("\nNo FASTA was moved or deleted; exclusion is expressed in the tables "
          "above and honoured by the genome list the workflow derives from them.")


if __name__ == "__main__":
    main()
