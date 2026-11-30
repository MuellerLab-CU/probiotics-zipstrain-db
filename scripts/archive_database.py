#!/usr/bin/env python3
"""Pack a checked database into <name>.tar.gz and write SHA256SUMS beside it.

The archive's top level is the database folder itself, so it extracts to
<database_name>-v<version>/ with manifest.tsv directly inside. Owner and group
are 0 with no names, so the build account does not travel in the tar headers.
Members are sorted and their times kept, so the archive lists the same way
every time. SHA256SUMS covers the archive; the database's own CHECKSUMS
covers the files inside it.

    python archive_database.py <database_dir> <archive.tar.gz> <SHA256SUMS>
"""
import gzip
import hashlib
import sys
import tarfile
from pathlib import Path


def clean(info: tarfile.TarInfo) -> tarfile.TarInfo:
    info.uid = info.gid = 0
    info.uname = info.gname = ""
    return info


def main() -> None:
    if len(sys.argv) != 4:
        sys.exit(__doc__)
    db, archive, sums = Path(sys.argv[1]), Path(sys.argv[2]), Path(sys.argv[3])
    if not (db / "manifest.tsv").is_file():
        sys.exit(f"ERROR: no manifest.tsv in {db}")
    links = [p for p in db.rglob("*") if p.is_symlink()]
    if links:
        sys.exit(f"ERROR: symlinks in the database: {links[:3]}")
    tmp = archive.with_name(archive.name + ".tmp")
    # No name and mtime 0 in the gzip header, so only the contents decide its bytes.
    with open(tmp, "wb") as raw, gzip.GzipFile(filename="", fileobj=raw, mode="wb",
                                               mtime=0) as gz, \
            tarfile.open(fileobj=gz, mode="w") as tar:
        tar.add(db, arcname=db.name, recursive=False, filter=clean)
        for p in sorted(db.rglob("*")):
            tar.add(p, arcname=f"{db.name}/{p.relative_to(db)}", recursive=False, filter=clean)
    tmp.replace(archive)
    with open(archive, "rb") as fh:
        digest = hashlib.file_digest(fh, "sha256").hexdigest()
    sums.write_text(f"{digest}  {archive.name}\n")
    print(f"{archive} ({archive.stat().st_size / 2**30:.2f} GiB)\n{digest}  {archive.name}")


if __name__ == "__main__":
    main()
