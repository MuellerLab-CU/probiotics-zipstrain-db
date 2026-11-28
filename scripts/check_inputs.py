#!/usr/bin/env python3
"""Check the user's genome folder and metadata table before anything runs.

CheckM2 takes ~12 h, and before this check a mis-named file or a missing column
only surfaced after it. Every problem is collected and reported at once; the
script exits 1 if there is any.

Errors:
  * a required column is missing
  * an accession is empty, repeated, or not usable as a file and sample name
  * a candidate has no <accession><ext>, has an empty one, or also has a .gz copy
  * a FASTA in the folder has no row in the table

Warnings (reported, not fatal):
  * empty species, or empty/non-numeric tiering fields: those genomes will be
    Rejected by qc_preprocess, with the reason recorded

Writes a key<TAB>value summary to --out on success.
"""
from __future__ import annotations

import argparse
import csv
import pathlib
import re
import sys

TIERING_NUMERIC = ["n_contigs", "contig_n50", "total_length"]
REQUIRED = ["assembly_accession", "assembly_level", *TIERING_NUMERIC, "species"]
# Sample names flatten an accession's dots to underscores, and the Snakefile's
# restore_version_dot() turns only a trailing _<digits> back into .<digits>.
# An accession that does not survive that round trip would be looked up under
# the wrong name in every per-genome rule.
SAFE = re.compile(r"[A-Za-z0-9._-]+")


def restore_version_dot(sane: str) -> str:
    """Same rule as restore_version_dot() in workflow/Snakefile."""
    head, sep, tail = sane.rpartition("_")
    return f"{head}.{tail}" if sep and tail.isdigit() and head else sane


def read_rows(path: pathlib.Path) -> tuple[list[str], list[dict]]:
    delim = "\t" if path.suffix.lower() in (".tsv", ".tab", ".txt") else ","
    with open(path, newline="") as fh:
        reader = csv.DictReader(fh, delimiter=delim)
        return list(reader.fieldnames or []), list(reader)


def is_number(v: str) -> bool:
    try:
        float(v)
        return True
    except ValueError:
        return False


def main() -> None:
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--candidates", type=pathlib.Path, required=True)
    p.add_argument("--genome-dir", type=pathlib.Path, required=True)
    p.add_argument("--ext", default=".fna", help="FASTA extension (default .fna)")
    p.add_argument("--needs-organism-name", action="store_true",
                   help="a subspecies rules file is in use, so organism_name is required")
    p.add_argument("--out", type=pathlib.Path, required=True)
    args = p.parse_args()

    errors: list[str] = []
    warnings: list[str] = []

    def listing(items, n=10):
        items = sorted(items)
        return ", ".join(items[:n]) + (f" ... (+{len(items) - n} more)" if len(items) > n else "")

    if not args.candidates.is_file():
        sys.exit(f"ERROR: candidate table not found: {args.candidates}")
    if not args.genome_dir.is_dir():
        sys.exit(f"ERROR: genome folder not found: {args.genome_dir}")

    columns, rows = read_rows(args.candidates)
    required = REQUIRED + (["organism_name"] if args.needs_organism_name else [])
    missing_cols = [c for c in required if c not in columns]
    if missing_cols:
        errors.append(f"{args.candidates.name} is missing column(s): {', '.join(missing_cols)}")

    accs = [(r.get("assembly_accession") or "").strip() for r in rows]
    empty = [i + 2 for i, a in enumerate(accs) if not a]     # +2: header is line 1
    if empty:
        errors.append(f"{len(empty)} row(s) have an empty assembly_accession "
                      f"(table lines {', '.join(map(str, empty[:10]))})")
    seen, dupes = set(), set()
    for a in accs:
        if a in seen:
            dupes.add(a)
        seen.add(a)
    if dupes:
        errors.append(f"{len(dupes)} accession(s) appear more than once: {listing(dupes)}")
    named = sorted(seen - {""})
    unsafe = [a for a in named if not SAFE.fullmatch(a)]
    if unsafe:
        errors.append(f"{len(unsafe)} accession(s) contain characters other than "
                      f"letters, digits, '.', '_' or '-': {listing(unsafe)}")
    no_roundtrip = [a for a in named if SAFE.fullmatch(a)
                    and restore_version_dot(a.replace(".", "_")) != a]
    if no_roundtrip:
        errors.append(f"{len(no_roundtrip)} accession(s) do not survive the sample-name "
                      f"round trip (dots -> '_', then a trailing _<digits> -> .<digits>), "
                      f"e.g. 'isolate_3' would come back as 'isolate.3': {listing(no_roundtrip)}")

    # ---- the genome folder must match the table exactly ----------------------
    ext = args.ext
    in_dir = {f.name for f in args.genome_dir.iterdir() if f.is_file()}
    fasta = {n[: -len(ext)] for n in in_dir if n.endswith(ext)}
    gz = {n[: -len(ext + ".gz")] for n in in_dir if n.endswith(ext + ".gz")}
    no_file = [a for a in named if a not in fasta]
    if no_file:
        errors.append(f"{len(no_file)} candidate(s) have no {args.genome_dir}/<accession>{ext}: "
                      f"{listing(no_file)}")
    empty_file = [a for a in named if a in fasta
                  and (args.genome_dir / f"{a}{ext}").stat().st_size == 0]
    if empty_file:
        errors.append(f"{len(empty_file)} FASTA file(s) are empty: {listing(empty_file)}")
    both = sorted(fasta & gz)
    if both:
        errors.append(f"{len(both)} genome(s) have both {ext} and {ext}.gz, which is "
                      f"ambiguous: {listing(both)}")
    only_gz = sorted((gz - fasta) & set(named))
    if only_gz:
        errors.append(f"{len(only_gz)} genome(s) are only gzipped; CheckM2 needs "
                      f"uncompressed {ext}: {listing(only_gz)}")
    extra = sorted((fasta | gz) - set(named))
    if extra:
        errors.append(f"{len(extra)} FASTA file(s) in {args.genome_dir} have no row in "
                      f"{args.candidates.name}: {listing(extra)}")

    # ---- fields that will make a genome Rejected rather than fail the run ----
    if "species" in columns:
        no_species = [a for a, r in zip(accs, rows) if a and not (r.get("species") or "").strip()]
        if no_species:
            warnings.append(f"{len(no_species)} candidate(s) have an empty species: "
                            f"{listing(no_species)}")
    for col in TIERING_NUMERIC:
        if col not in columns:
            continue
        blank = [a for a, r in zip(accs, rows) if a and not (r.get(col) or "").strip()]
        bad = [a for a, r in zip(accs, rows)
               if a and (r.get(col) or "").strip() and not is_number(r[col].strip())]
        if bad:
            errors.append(f"{len(bad)} candidate(s) have a non-numeric {col}: {listing(bad)}")
        if blank:
            warnings.append(f"{len(blank)} candidate(s) have an empty {col} and will be "
                            f"Rejected: {listing(blank)}")

    for w in warnings:
        print(f"WARNING: {w}", file=sys.stderr)
    if errors:
        print(f"\n{len(errors)} problem(s) with the inputs; nothing has run yet.\n",
              file=sys.stderr)
        for e in errors:
            print(f"ERROR: {e}", file=sys.stderr)
        sys.exit(1)

    summary = [("candidates", len(named)), ("fasta_files", len(fasta)),
               ("warnings", len(warnings))]
    tmp = args.out.with_name(args.out.name + ".tmp")
    tmp.write_text("key\tvalue\n" + "".join(f"{k}\t{v}\n" for k, v in summary))
    tmp.replace(args.out)
    print(f"inputs OK: {len(named)} candidates, {len(fasta)} FASTA files, "
          f"{len(warnings)} warning(s) -> {args.out}")


if __name__ == "__main__":
    main()
