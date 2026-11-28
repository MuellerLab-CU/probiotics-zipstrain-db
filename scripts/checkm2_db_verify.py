#!/usr/bin/env python3
"""Verify a downloaded CheckM2 DIAMOND database and record what it is.

`checkm2 database --download` can log a failed verification and still exit 0
(fileManager.download_database), so the database is checked here against
CheckM2's own version table: the sha256 must be the one listed for the highest
DB version this CheckM2 accepts. Run inside the checkm2 environment.

Writes key<TAB>value rows: checkm2_version, checkm2_db_version, checkm2_db_doi,
checkm2_db_sha256.
"""
import argparse
import hashlib
import json
import os
import sys

from checkm2 import version
from checkm2.defaultValues import DefaultValues
from packaging.version import parse


def sha256(path: str) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for block in iter(lambda: fh.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def main() -> None:
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--db", required=True, help="uniref100.KO.1.dmnd")
    p.add_argument("--out", required=True, help="key<TAB>value TSV")
    args = p.parse_args()

    table = os.path.join(DefaultValues.VERSION_PATH,
                         f"version_hashes_{version.__version__}.json")
    with open(table) as fh:
        rows = [r for r in json.load(fh) if r.get("type") == "DIAMONDDB"]
    usable = [r for r in rows
              if parse(version.__version__) >= parse(str(r["incompatible_below_checkm2ver"]))]
    if not usable:
        sys.exit(f"ERROR: no DIAMOND DB version in {table} is usable by "
                 f"CheckM2 {version.__version__}")
    want = max(usable, key=lambda r: int(r["version"]))

    got = sha256(args.db)
    if got != want["sha256"]:
        sys.exit(f"ERROR: {args.db} has sha256 {got}\n"
                 f"       CheckM2 {version.__version__} expects DB version "
                 f"{want['version']} ({want['DOI']}) with sha256 {want['sha256']}")

    with open(args.out, "w") as fh:
        for k, v in (("checkm2_version", version.__version__),
                     ("checkm2_db_version", want["version"]),
                     ("checkm2_db_doi", want["DOI"]),
                     ("checkm2_db_sha256", got)):
            fh.write(f"{k}\t{v}\n")
    print(f"CheckM2 DB version {want['version']} ({want['DOI']}) verified: {got}")


if __name__ == "__main__":
    main()
