#!/usr/bin/env python3
"""Record what a ref_db reference was built from, for the database manifest.

One key<TAB>value row per fact. Paths are given relative to ref_db so the file
names no build account. Keys are unique: the manifest reader is a dict, and a
repeated key's first value would be silently lost.
"""
import argparse
import datetime
import hashlib
import pathlib
import subprocess
import sys


def sha256(path: pathlib.Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for block in iter(lambda: fh.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def read_kv(path: pathlib.Path) -> list[tuple[str, str]]:
    rows = []
    for line in path.read_text().splitlines():
        if line.strip():
            k, sep, v = line.partition("\t")
            if not sep:
                sys.exit(f"ERROR: {path}: row without a tab: {line!r}")
            rows.append((k, v))
    return rows


def md5_listed(md5sum_txt: pathlib.Path, name: str) -> str:
    """The md5 GTDB publishes for `name` (MD5SUM.txt paths are release-relative)."""
    for line in md5sum_txt.read_text().splitlines():
        parts = line.split()
        if len(parts) == 2 and parts[1].rsplit("/", 1)[-1] == name:
            return parts[0]
    sys.exit(f"ERROR: {name} is not listed in {md5sum_txt}")


def main() -> None:
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--ref-db", type=pathlib.Path, required=True)
    p.add_argument("--gtdb-release", required=True)
    p.add_argument("--gtdb-url", required=True)
    p.add_argument("--gtdb-taxa", nargs="+", required=True)
    p.add_argument("--gtdb-include-split-taxa", required=True, choices=["true", "false"])
    p.add_argument("--reference-tag", required=True)
    p.add_argument("--metadata", type=pathlib.Path, required=True)
    p.add_argument("--md5sum", type=pathlib.Path, required=True)
    p.add_argument("--accessions", type=pathlib.Path, required=True)
    p.add_argument("--fasta", type=pathlib.Path, required=True)
    p.add_argument("--stb", type=pathlib.Path, required=True)
    p.add_argument("--ref-manifest", type=pathlib.Path, required=True)
    p.add_argument("--download-info", type=pathlib.Path, required=True)
    p.add_argument("--checkm2-info", type=pathlib.Path, required=True)
    p.add_argument("--out", type=pathlib.Path, required=True)
    args = p.parse_args()

    rel = lambda f: str(f.resolve().relative_to(args.ref_db.resolve()))
    n_requested = sum(1 for l in args.accessions.read_text().splitlines() if l.strip())
    n_in_reference = sum(1 for l in args.ref_manifest.read_text().splitlines()
                         if l.strip() and not l.startswith("#") and not l.startswith("accession\t"))
    datasets_version = subprocess.run(["datasets", "--version"], capture_output=True,
                                      text=True, check=True).stdout.strip().split()[-1]

    rows = [
        ("gtdb_release", args.gtdb_release),
        ("gtdb_url", args.gtdb_url),
        ("gtdb_metadata", rel(args.metadata)),
        ("gtdb_metadata_md5", md5_listed(args.md5sum, args.metadata.name)),
        ("gtdb_taxa", ",".join(args.gtdb_taxa)),
        ("gtdb_include_split_taxa", args.gtdb_include_split_taxa),
        ("reference_tag", args.reference_tag),
        ("reference_fasta", rel(args.fasta)),
        ("reference_fasta_sha256", sha256(args.fasta)),
        ("reference_stb", rel(args.stb)),
        ("reference_stb_sha256", sha256(args.stb)),
        ("reference_genomes_requested", str(n_requested)),
        ("reference_genomes_included", str(n_in_reference)),
        ("ncbi_datasets_version", datasets_version),
        *read_kv(args.download_info),
        *read_kv(args.checkm2_info),
        ("provenance_written_utc",
         datetime.datetime.now(datetime.timezone.utc).isoformat(timespec="seconds")),
    ]
    keys = [k for k, _ in rows]
    dupes = sorted({k for k in keys if keys.count(k) > 1})
    if dupes:
        sys.exit(f"ERROR: duplicate provenance keys: {dupes}")
    bad = [(k, v) for k, v in rows if "\t" in v or "\n" in v]
    if bad:
        sys.exit(f"ERROR: values containing a tab or newline: {bad}")

    tmp = args.out.with_name(args.out.name + ".tmp")
    tmp.write_text("".join(f"{k}\t{v}\n" for k, v in rows))
    tmp.replace(args.out)
    print(f"-> {args.out} ({len(rows)} rows)")


if __name__ == "__main__":
    main()
