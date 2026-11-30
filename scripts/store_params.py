#!/usr/bin/env python3
"""Record the settings the matrix stores were built with, for the database
manifest, and check every store against its group.

The values are read back from the stores, not taken from the config: a query
must use the same calculate, ani_method and min_cov, or zipstrain refuses to
append to a store. All stores must agree. Per store, the scope must be the
group's reference, the samples must be the group's members, and every
within-group pair must be done; a store failing any of these is stale or
incomplete. Writes key<TAB>value rows.
"""
import argparse
import csv
import pathlib
import sys
from importlib.metadata import version

import duckdb
import h5py

# zipstrain's internal names in the store metadata -> the CLI names.
CALC_NAMES = {"ani": "genome_ani", "ibs": "max_identical_stretch",
              "gene": "gene_ani", "gene_selection": "gene_selection"}
DB_KEYS = ["calculate", "ani_method", "min_cov", "matrix_db_layout",
           "matrix_value_semantics", "matrix_count_dtype", "matrix_input_format"]
H5_KEYS = ["storage_mode", "layout", "matrix_dtype", "count_dtype"]


def read_store(store: pathlib.Path) -> tuple[dict, dict, list]:
    files = store / "intermediate_files"
    con = duckdb.connect(str(files / "matrix_compare.duckdb"), read_only=True)
    try:
        meta = dict(con.execute("select key, value from matrix_compare_metadata").fetchall())
        samples = [r[0] for r in con.execute(
            "select sample_name from matrix_compare_samples order by sample_idx").fetchall()]
        n_done = con.execute("select count(*) from matrix_compare_results").fetchone()[0]
    finally:
        con.close()
    with h5py.File(files / "matrix_db.h5", "r") as f:
        h5 = {k: (v.decode() if isinstance(v, bytes) else str(v))
              for k, v in f["metadata"].attrs.items()}
    meta["n_results"] = n_done
    return meta, h5, samples


def main() -> None:
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--index", type=pathlib.Path, required=True, help="species_groups.tsv")
    p.add_argument("--groups-dir", type=pathlib.Path, required=True)
    p.add_argument("--stores-dir", type=pathlib.Path, required=True)
    p.add_argument("--calculate", required=True, help="as configured")
    p.add_argument("--kernel", required=True)
    p.add_argument("--backend", required=True)
    p.add_argument("--min-members", required=True)
    p.add_argument("--out", type=pathlib.Path, required=True)
    a = p.parse_args()

    with open(a.index, newline="") as fh:
        groups = [r for r in csv.DictReader(fh, delimiter="\t")
                  if r["has_store"].lower() == "true"]
    if not groups:
        sys.exit(f"ERROR: no group in {a.index} has a store")

    problems, first, first_gid = [], None, None
    for g in groups:
        gid = g["group_id"]
        meta, h5, samples = read_store(a.stores_dir / gid)
        with open(a.groups_dir / gid / "profiles.csv", newline="") as fh:
            members = [r["profile_name"] for r in csv.DictReader(fh)]
        if meta.get("genome_scope") != g["reference"] or h5.get("genome_scope") != g["reference"]:
            problems.append(f"{gid}: scope {meta.get('genome_scope')!r}, group reference {g['reference']!r}")
        if sorted(samples) != sorted(members):
            problems.append(f"{gid}: store samples differ from the group's members "
                            f"({len(samples)} vs {len(members)})")
        pairs = len(members) * (len(members) - 1) // 2
        if meta["n_results"] != pairs:
            problems.append(f"{gid}: {meta['n_results']} comparisons, expected {pairs}")
        shared = {**{k: meta.get(k) for k in DB_KEYS}, **{f"h5_{k}": h5.get(k) for k in H5_KEYS}}
        if first is None:
            first, first_gid = shared, gid
        elif shared != first:
            diff = {k: (first[k], shared[k]) for k in first if first[k] != shared[k]}
            problems.append(f"{gid}: settings differ from {first_gid}: {diff}")
    if problems:
        sys.exit("ERROR: store check failed:\n  " + "\n  ".join(problems))

    stored_calc = "+".join(CALC_NAMES.get(t, t) for t in first["calculate"].split("+"))
    if set(stored_calc.split("+")) != set(a.calculate.split("+")):
        sys.exit(f"ERROR: the stores hold calculate={stored_calc!r} "
                 f"(stored as {first['calculate']!r}); the config asks for {a.calculate!r}")

    rows = [("zipstrain_version", version("zipstrain")),
            ("n_stores", str(len(groups))),
            ("min_members", a.min_members),
            ("calculate", stored_calc),
            ("ani_method", first["ani_method"]),
            ("min_cov", first["min_cov"]),
            ("storage_mode", first["h5_storage_mode"]),
            ("matrix_layout", first["h5_layout"]),
            ("matrix_dtype", first["h5_matrix_dtype"]),
            ("matrix_value_semantics", first["matrix_value_semantics"]),
            ("compare_kernel_requested", a.kernel),
            ("backend_requested", a.backend)]
    bad = [k for k, v in rows if v is None or "\t" in v or "\n" in v]
    if bad:
        sys.exit(f"ERROR: missing or malformed values: {bad}")
    tmp = a.out.with_name(a.out.name + ".tmp")
    tmp.write_text("".join(f"{k}\t{v}\n" for k, v in rows))
    tmp.replace(a.out)
    print(f"{len(groups)} stores checked, identical settings -> {a.out}")
    for k, v in rows:
        print(f"  {k:26s} {v}")


if __name__ == "__main__":
    main()
