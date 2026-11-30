#!/usr/bin/env python3
"""Assemble the shippable database from a finished build.

What ships, and why a query needs each piece:

  reference/   FASTA, .fai, STB, bowtie2 index: a query is mapped to the same
               reference, or its profile is not comparable.
  assets/      the files zipstrain's prepare_profiling_assets wrote, so a query
               is profiled with the same contract.
  tables/      groups, the typed genomes, the panel, the exclusions and the
               double-mapping report.
  stores/      per group with a store: matrix_db.h5, matrix_compare.duckdb,
               reference_cleaned.stb, and within_group.parquet (the group's
               member-vs-member results).
  profiles/    per --ship-profiles. A group with one member has no store and is
               typed by direct comparison (--method table), which reads that
               member's profile, so those always ship. Appending a query to a
               store reads only the store.

The manifest is written here, from scratch: every key once, no paths outside
the database. Values come from the build's params files (see SOURCES) and from
what is assembled. The database is built in a temporary folder and renamed into
place, and CHECKSUMS is written last. scripts/dbcheck.py checks the result.
"""
import argparse
import csv
import datetime
import hashlib
import shutil
import subprocess
import sys
from pathlib import Path

import h5py

ASSETS = ("genomes_bed_file.bed", "genome_lengths.parquet", "null_model.parquet",
          "gene_info.parquet", "profiling_contract.json")
STORE_FILES = ("matrix_db.h5", "matrix_compare.duckdb", "reference_cleaned.stb")
# zipstrain records the paths it was given; a shipped store keeps the name only.
H5_PATH_ATTRS = ("bed_file", "stb_file", "profiles_dir")

# Params file -> {source key: manifest key}; None drops the key. Keys not
# listed pass through under their own name.
SOURCES = {
    "refdata": {"reference_fasta": None, "reference_stb": None,   # build paths
                "gtdb_metadata": None, "provenance_written_utc": "refdata_written_utc"},
    "mapping": {},
    "simulation": {},
    "profile": {"n_profiles": "n_profiles_built", "reference_hash": "profile_reference_hash",
                "stb_hash": "profile_stb_hash", "null_model_hash": "profile_null_model_hash",
                "gene_hash": "profile_gene_hash"},
    "store": {"n_stores": None, "min_members": "store_min_members",
              "calculate": "store_calculate", "ani_method": "store_ani_method",
              "min_cov": "store_min_cov", "storage_mode": "store_storage_mode",
              "matrix_layout": "store_matrix_layout", "matrix_dtype": "store_matrix_dtype",
              "matrix_value_semantics": "store_matrix_value_semantics",
              "compare_kernel_requested": "store_compare_kernel",
              "backend_requested": "compare_backend"},
}


def die(msg: str) -> None:
    sys.exit(f"ERROR: {msg}")


def read_tsv(path: Path) -> tuple[list[str], list[dict]]:
    with open(path, newline="", encoding="utf-8") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        rows = list(reader)
    return list(reader.fieldnames or []), rows


def read_kv(path: Path) -> list[tuple[str, str]]:
    rows = []
    for n, line in enumerate(path.read_text(encoding="utf-8").splitlines(), start=1):
        if not line.strip():
            continue
        parts = line.split("\t")
        if len(parts) != 2:
            die(f"{path} line {n} is not key<TAB>value: {line!r}")
        rows.append((parts[0], parts[1]))
    return rows


def copy(src: Path, dest: Path) -> None:
    if not src.is_file() or src.stat().st_size == 0:
        die(f"missing or empty: {src}")
    dest.parent.mkdir(parents=True, exist_ok=True)
    shutil.copy2(src, dest)


class Manifest:
    """Rows in order, each key once. A key from two sources must agree."""

    def __init__(self):
        self.rows: dict[str, tuple[str, str]] = {}

    def add(self, key: str, value, source: str) -> None:
        value = str(value)
        if not value or value != value.strip() or "\t" in value or "\n" in value:
            die(f"manifest {key} from {source} is empty or has a tab, newline or "
                f"surrounding space: {value!r}")
        if key in self.rows:
            old, where = self.rows[key]
            if old != value:
                die(f"manifest {key} is {old!r} from {where} but {value!r} from {source}")
            return
        self.rows[key] = (value, source)

    def write(self, path: Path) -> None:
        path.write_text("key\tvalue\n" + "".join(f"{k}\t{v}\n" for k, (v, _) in self.rows.items()))


def main() -> None:
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--out-dir", type=Path, required=True,
                   help="<database_name>-v<version>; replaced if it exists")
    p.add_argument("--database-name", required=True)
    p.add_argument("--version", required=True)
    p.add_argument("--pipeline-commit", required=True)
    p.add_argument("--checkm2-applied", required=True, choices=["true", "false"])
    p.add_argument("--reference", type=Path, required=True)
    p.add_argument("--stb", type=Path, required=True)
    p.add_argument("--bowtie2-prefix", type=Path, required=True)
    p.add_argument("--assets-dir", type=Path, required=True)
    p.add_argument("--group-index", type=Path, required=True)
    p.add_argument("--typing-meta", type=Path, required=True)
    p.add_argument("--panel-meta", type=Path, required=True)
    p.add_argument("--exclusions", type=Path, required=True)
    p.add_argument("--double-mapping", type=Path, required=True)
    p.add_argument("--profile-db", type=Path, required=True)
    p.add_argument("--stores-dir", type=Path, required=True)
    p.add_argument("--ship-profiles", required=True, choices=["all", "singletons_only", "none"])
    for name in SOURCES:
        p.add_argument(f"--{name}-params", type=Path, required=True)
    a = p.parse_args()

    if a.out_dir.name != f"{a.database_name}-v{a.version}":
        die(f"--out-dir must be named {a.database_name}-v{a.version}, got {a.out_dir.name}")
    # Built aside and renamed, so an interrupted run leaves no half database
    # under the final name, and a rerun keeps nothing from the last one.
    tmp = a.out_dir.with_name(f".{a.out_dir.name}.tmp")
    shutil.rmtree(tmp, ignore_errors=True)
    tmp.mkdir(parents=True)
    m = Manifest()
    m.add("database_name", a.database_name, "config")
    m.add("version", a.version, "config")
    m.add("database_built_utc", datetime.datetime.now(datetime.timezone.utc)
          .isoformat(timespec="seconds"), "assembly")
    m.add("pipeline_commit", a.pipeline_commit, "git")

    # ------------------------------------------------------------ reference
    ref = tmp / "reference"
    copy(a.reference, ref / a.reference.name)
    copy(a.stb, ref / a.stb.name)
    fai = Path(f"{a.reference}.fai")
    if fai.is_file():
        copy(fai, ref / fai.name)
    else:
        subprocess.run(["samtools", "faidx", str(ref / a.reference.name)], check=True)
    index = sorted(a.bowtie2_prefix.parent.glob(a.bowtie2_prefix.name + ".*.bt2")) \
        + sorted(a.bowtie2_prefix.parent.glob(a.bowtie2_prefix.name + ".*.bt2l"))
    if not index:
        die(f"no bowtie2 index at {a.bowtie2_prefix}.*.bt2[l]")
    for f in index:
        copy(f, ref / f.name)
    with open(a.reference, "rb") as fh:
        n_scaffolds = sum(1 for line in fh if line.startswith(b">"))
    m.add("reference_fasta", f"reference/{a.reference.name}", "assembly")
    m.add("reference_stb", f"reference/{a.stb.name}", "assembly")
    m.add("reference_scaffolds", n_scaffolds, "assembly")
    print(f"reference: FASTA, .fai, STB, {len(index)} index files")

    for name in ASSETS:
        copy(a.assets_dir / name, tmp / "assets" / name)
    print(f"assets   : {len(ASSETS)} files")

    # --------------------------------------------------------------- tables
    tables = tmp / "tables"
    for src, name in ((a.typing_meta, "typing_genome_meta.tsv"),
                      (a.panel_meta, "included_genome_meta.tsv"),
                      (a.exclusions, "presence_exclusions.tsv"),
                      (a.double_mapping, "double_mapping_report.tsv")):
        copy(src, tables / name)
    cols, groups = read_tsv(a.group_index)
    if not groups:
        die(f"{a.group_index} has no groups")
    # profiles_csv names the build's per-group manifests, which do not ship.
    keep = [c for c in cols if c != "profiles_csv"]
    with open(tables / "species_groups.tsv", "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=keep, delimiter="\t", extrasaction="ignore",
                           lineterminator="\n")
        w.writeheader()
        w.writerows(groups)
    _, typed = read_tsv(a.typing_meta)
    _, panel = read_tsv(a.panel_meta)
    stored = [g for g in groups if g["has_store"] == "True"]
    m.add("n_genomes", len(typed), "typing_genome_meta.tsv")
    m.add("n_genomes_panel", len(panel), "included_genome_meta.tsv")
    m.add("n_groups", len(groups), "species_groups.tsv")
    m.add("n_group_stores", len(stored), "species_groups.tsv")
    m.add("n_groups_storeless", len(groups) - len(stored), "species_groups.tsv")
    m.add("genome_list", "tables/included_genome_meta.tsv", "assembly")
    m.add("checkm2_applied", a.checkm2_applied, "config")
    m.add("dereplicated", "false", "assembly")
    print(f"tables   : {len(groups)} groups ({len(stored)} with a store), "
          f"{len(typed)} typed of {len(panel)} genomes")

    # --------------------------------------------------------------- stores
    gene_ranges = set()
    for g in stored:
        gid = g["group_id"]
        run = a.stores_dir / gid
        dest = tmp / "stores" / gid
        for name in STORE_FILES:
            copy(run / "intermediate_files" / name, dest / name)
        copy(run / "all_comparisons.parquet", dest / "within_group.parquet")
        with h5py.File(dest / "matrix_db.h5", "r+") as h5:
            attrs = h5["metadata"].attrs
            for key in H5_PATH_ATTRS:
                if key in attrs:
                    value = attrs[key]
                    value = value.decode() if isinstance(value, bytes) else str(value)
                    attrs[key] = Path(value).name
            flag = attrs.get("has_gene_ranges", "?")
            gene_ranges.add(flag.decode() if isinstance(flag, bytes) else str(flag))
    if len(gene_ranges) > 1:
        die(f"stores disagree on has_gene_ranges: {sorted(gene_ranges)}")
    m.add("store_has_gene_ranges", {"1": "true", "0": "false"}.get(
        gene_ranges.pop() if gene_ranges else "0", "?"), "matrix_db.h5")
    print(f"stores   : {len(stored)}")

    # ------------------------------------------------------------- profiles
    with open(a.profile_db, newline="", encoding="utf-8") as fh:
        where = {r["profile_name"]: r["profile_location"] for r in csv.DictReader(fh)}
    split = lambda s: [x for x in s.split(";") if x]
    storeless = {s for g in groups if g["has_store"] == "False" for s in split(g["member_samples"])}
    every = {s for g in groups for s in split(g["member_samples"])}
    ship = every if a.ship_profiles == "all" else storeless
    missing = sorted(ship - set(where))
    if missing:
        die(f"{len(missing)} sample(s) to ship have no profile in {a.profile_db}: {missing[:5]}")
    rows = []
    for name in sorted(ship):
        rel = f"profiles/{name}_profile.parquet"
        copy(Path(where[name]), tmp / rel)
        rows.append((name, rel))
    (tmp / "profiles").mkdir(exist_ok=True)
    with open(tmp / "profiles.csv", "w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh, lineterminator="\n")
        w.writerow(["profile_name", "profile_location"])
        w.writerows(rows)
    m.add("ship_profiles", a.ship_profiles, "config")
    m.add("n_profiles_shipped", len(rows), "profiles.csv")
    print(f"profiles : {len(rows)} ({a.ship_profiles})")

    # ----------------------------------------------- the build's own records
    for name, rename in SOURCES.items():
        path = getattr(a, f"{name}_params")
        for key, value in read_kv(path):
            if name == "store" and key == "n_stores" and value != str(len(stored)):
                die(f"{path.name} counted {value} stores, species_groups.tsv {len(stored)}")
            new = rename.get(key, key)
            if new is not None:
                m.add(new, value, path.name)
    m.write(tmp / "manifest.tsv")

    # Last: every file, in sha256sum's format, not listing itself.
    lines = []
    for f in sorted(tmp.rglob("*")):
        if f.is_file():
            with open(f, "rb") as fh:
                digest = hashlib.file_digest(fh, "sha256").hexdigest()
            lines.append(f"{digest}  {f.relative_to(tmp)}\n")
    (tmp / "CHECKSUMS").write_text("".join(lines))

    shutil.rmtree(a.out_dir, ignore_errors=True)
    tmp.rename(a.out_dir)
    size = sum(f.stat().st_size for f in a.out_dir.rglob("*") if f.is_file())
    print(f"\n{a.out_dir}: {len(lines) + 1} files, {size / 2**30:.2f} GiB, "
          f"{len(m.rows)} manifest keys")


if __name__ == "__main__":
    main()
