#!/usr/bin/env python3
"""Pack a checked database into <name>.tar.zst and write SHA256SUMS beside it.

zstd, not gzip: bifido-typer's `db get` accepts only NAME.tar.zst and unpacks
it with zstandard, and v1.0.1 was published that way.

The archive's top level is the database folder itself, so it extracts to
<database_name>-v<version>/ with manifest.tsv directly inside. Owner and group
are 0 with no names, so the build account does not travel in the tar headers.
Members are sorted and their times kept, so the archive lists the same way
every time. SHA256SUMS covers the archive; the database's own CHECKSUMS
covers the files inside it.

    python archive_database.py <database_dir> <archive.tar.zst> <SHA256SUMS> <threads>
"""
import hashlib
import subprocess
import sys
import tarfile
from pathlib import Path

LEVEL = 19


def clean(info: tarfile.TarInfo) -> tarfile.TarInfo:
    info.uid = info.gid = 0
    info.uname = info.gname = ""
    return info


def main() -> None:
    if len(sys.argv) != 5:
        sys.exit(__doc__)
    db, archive, sums = Path(sys.argv[1]), Path(sys.argv[2]), Path(sys.argv[3])
    threads = int(sys.argv[4])
    if archive.name != f"{db.name}.tar.zst":
        sys.exit(f"ERROR: {archive.name} must be {db.name}.tar.zst")
    if not (db / "manifest.tsv").is_file():
        sys.exit(f"ERROR: no manifest.tsv in {db}")
    links = [p for p in db.rglob("*") if p.is_symlink()]
    if links:
        sys.exit(f"ERROR: symlinks in the database: {links[:3]}")
    tmp = archive.with_name(archive.name + ".tmp")
    # zstd stores no name or time, and its multi-threaded output does not depend
    # on the thread count (tested: -T1, -T2, -T4, -T0 gave the same bytes), so
    # only the contents decide the archive's sha256.
    with open(tmp, "wb") as out:
        zstd = subprocess.Popen(["zstd", "-q", f"-{LEVEL}", f"-T{threads}", "-c"],
                                stdin=subprocess.PIPE, stdout=out)
        with tarfile.open(fileobj=zstd.stdin, mode="w|") as tar:
            tar.add(db, arcname=db.name, recursive=False, filter=clean)
            for p in sorted(db.rglob("*")):
                tar.add(p, arcname=f"{db.name}/{p.relative_to(db)}", recursive=False,
                        filter=clean)
        zstd.stdin.close()
        if zstd.wait() != 0:
            tmp.unlink()
            sys.exit(f"ERROR: zstd exited {zstd.returncode}")
    tmp.replace(archive)
    with open(archive, "rb") as fh:
        digest = hashlib.file_digest(fh, "sha256").hexdigest()
    sums.write_text(f"{digest}  {archive.name}\n")
    print(f"{archive} ({archive.stat().st_size / 2**30:.2f} GiB)\n{digest}  {archive.name}")


if __name__ == "__main__":
    main()
