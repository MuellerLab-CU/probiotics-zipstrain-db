#!/usr/bin/env python3
"""Record how the profiles were made, for the database manifest.

zipstrain writes its profile filters and the profiling-contract hashes into each
profile's parquet metadata. Those are read from every profile listed in
profiles.csv and must be identical across all of them: a set made with mixed
settings (e.g. a partial re-run) stops here. zipstrain does not record its
presence thresholds, so those are taken from the arguments the profiles were
made with. Writes key<TAB>value rows.
"""
import argparse
import csv
import pathlib
import sys
from importlib.metadata import version

import polars as pl

KEYS = ["zipstrain_profile_schema", "zipstrain_profile_filters",
        "zipstrain_reference_hash", "zipstrain_stb_hash",
        "zipstrain_null_model_hash", "zipstrain_gene_hash"]
PRESENCE = ["presence_ber", "presence_fug", "presence_min_cov_use_fug",
            "presence_min_coverage"]


def meta(path: str) -> dict:
    # The file-level key/value metadata, read the way zipstrain reads it
    # (utils._read_custom_parquet_metadata); pyarrow's schema metadata omits it.
    return {k: v for k, v in pl.read_parquet_metadata(path).items() if k in KEYS}


def main() -> None:
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--profile-db", type=pathlib.Path, required=True, help="profiles.csv")
    p.add_argument("--backend", required=True)
    p.add_argument("--snvs", required=True, choices=["true", "false"])
    for k in PRESENCE:
        p.add_argument(f"--{k.replace('_', '-')}", type=float, required=True)
    p.add_argument("--out", type=pathlib.Path, required=True)
    a = p.parse_args()

    with open(a.profile_db, newline="") as fh:
        paths = [r["profile_location"] for r in csv.DictReader(fh)]
    if not paths:
        sys.exit(f"ERROR: {a.profile_db} lists no profiles")
    first = meta(paths[0])
    missing = [k for k in KEYS if k not in first]
    if missing:
        sys.exit(f"ERROR: {paths[0]} has no {', '.join(missing)} in its metadata")
    differ = [x for x in paths[1:] if meta(x) != first]
    if differ:
        sys.exit(f"ERROR: {len(differ)} profile(s) were made with different settings or "
                 f"assets than {paths[0]}, e.g. {differ[:3]}")

    rows = [("zipstrain_version", version("zipstrain")),
            ("profiler_backend", a.backend),
            ("profile_snvs", a.snvs),
            ("n_profiles", str(len(paths))),
            *((k, str(getattr(a, k))) for k in PRESENCE),
            *((k.removeprefix("zipstrain_"), first[k]) for k in KEYS)]
    bad = [k for k, v in rows if "\t" in v or "\n" in v]
    if bad:
        sys.exit(f"ERROR: values with a tab or newline: {bad}")
    tmp = a.out.with_name(a.out.name + ".tmp")
    tmp.write_text("".join(f"{k}\t{v}\n" for k, v in rows))
    tmp.replace(a.out)
    print(f"{len(paths)} profiles, identical settings -> {a.out}")


if __name__ == "__main__":
    main()
