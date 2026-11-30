#!/usr/bin/env python3
"""Is an assembled database complete, consistent and free of build paths?

The last rule of the build; it must exit 0 before a database is published.
Read-only. Every check below exists because the database it describes would
still open and still give answers, only wrong or unverifiable ones.

    python dbcheck.py <db_root> --expect-zipstrain 2.0.0 [--forbid TEXT ...]

--forbid names text that must appear nowhere in the database: the build
directory and the build account. Prints one line per check and exits 1 if
any check fails.
"""
import argparse
import csv
import hashlib
import json
import re
import sys
from pathlib import Path

import duckdb
import h5py
import polars as pl

# What may sit at the database root; anything else is a stray from the build.
TOP_LEVEL = {"manifest.tsv", "CHECKSUMS", "profiles.csv",
             "reference", "assets", "tables", "stores", "profiles"}
TABLES = ("species_groups.tsv", "typing_genome_meta.tsv",
          "double_mapping_report.tsv", "included_genome_meta.tsv",
          "presence_exclusions.tsv")
# What zipstrain's prepare_profiling_assets writes; a query is profiled with them.
ASSETS = ("genomes_bed_file.bed", "genome_lengths.parquet", "null_model.parquet",
          "gene_info.parquet", "profiling_contract.json")
STORE_FILES = ("matrix_db.h5", "matrix_compare.duckdb", "reference_cleaned.stb",
               "within_group.parquet")
BT2_PARTS = ("1", "2", "3", "4", "rev.1", "rev.2")

INT_KEYS = ("store_min_cov", "n_genomes", "n_genomes_panel", "n_groups",
            "n_group_stores", "n_groups_storeless", "n_profiles_shipped",
            "reference_scaffolds")
FLOAT_KEYS = ("presence_ber", "presence_fug", "presence_min_cov_use_fug",
              "presence_min_coverage")
BOOL_KEYS = ("store_has_gene_ranges", "dereplicated")
PATH_KEYS = ("genome_list", "reference_fasta", "reference_stb")
TEXT_KEYS = ("database_name", "version", "zipstrain_version", "profiler_backend",
             "compare_backend", "bowtie2_version", "samtools_version",
             "gtdb_release", "checkm2_db_version", "store_ani_method",
             "store_calculate", "store_compare_kernel", "ship_profiles",
             "pipeline_commit")
REQUIRED = TEXT_KEYS + INT_KEYS + FLOAT_KEYS + BOOL_KEYS + PATH_KEYS

METRICS = ("genome_ani", "max_identical_stretch", "gene_ani", "gene_selection")
# zipstrain 2.0 stores `calculate` under its internal names.
STORED_METRIC = {"ani": "genome_ani", "ibs": "max_identical_stretch",
                 "gene": "gene_ani", "gene_selection": "gene_selection"}
CONTRACT = {"reference_hash": "reference_fasta", "stb_hash": "reference_stb",
            "null_model_hash": "assets/null_model.parquet"}
GROUP_COLUMNS = ("group_id", "reference", "ref_species", "n_members", "has_store",
                 "within_group_pairs", "members", "member_samples")
GENOME_COLUMNS = ("assembly_accession", "species_subsp", "strain_name",
                  "strain_name_source", "present_references", "n_present")
# A cell that looks like a relative file path must resolve inside the database.
# Known extensions only: a DOI such as 10.5281/zenodo.123 is not a path.
PATHLIKE = re.compile(r"^[A-Za-z0-9._-]+(/[A-Za-z0-9._-]+)+\.(tsv|csv|parquet|h5|duckdb|"
                      r"fna|fa|fasta|fai|stb|bed|json|txt|gz|bt2|bt2l)$")


class Unavailable(Exception):
    """An input this check needs is broken; the check that owns it reports it."""


def some(items) -> str:
    items = sorted(map(str, items))
    return ", ".join(items[:3]) + (f" and {len(items) - 3} more" if len(items) > 3 else "")


def repeated(items) -> set:
    seen, rep = set(), set()
    for x in items:
        (rep if x in seen else seen).add(x)
    return rep


def split(text: str) -> list[str]:
    return [p for p in (s.strip() for s in str(text).split(";")) if p]


def sha256(path: Path) -> str:
    with open(path, "rb") as fh:
        return hashlib.file_digest(fh, "sha256").hexdigest()


def text(value) -> str:
    return value.decode() if isinstance(value, bytes) else str(value)


def read_tsv(path: Path, columns=()) -> list[dict]:
    if not path.is_file():
        raise Unavailable(path.name)
    with open(path, newline="", encoding="utf-8") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        rows = list(reader)
        header = reader.fieldnames or []
    missing = [c for c in columns if c not in header]
    if missing:
        raise Unavailable(f"{path.name} (no column {', '.join(missing)})")
    return rows


def is_parquet(path: Path) -> bool:
    """A parquet cut short has no closing marker."""
    if path.stat().st_size < 12:
        return False
    with open(path, "rb") as fh:
        head = fh.read(4)
        fh.seek(-4, 2)
        return head == fh.read(4) == b"PAR1"


class Db:
    """Reads each part once, for every check that needs it."""

    def __init__(self, root: Path, expect_zipstrain: str, forbid: list[str]):
        self.root = root
        self.expect_zipstrain = expect_zipstrain
        self.forbid = [f for f in forbid if f]
        self._cache = {}

    def once(self, key, read):
        if key not in self._cache:
            try:
                self._cache[key] = read()
            except Unavailable as exc:
                self._cache[key] = exc
        value = self._cache[key]
        if isinstance(value, Unavailable):
            raise value
        return value

    # -------------------------------------------------------------- parts
    @property
    def manifest(self) -> dict:
        return self.once("manifest", self._read_manifest)

    def _read_manifest(self) -> dict:
        problems, values = parse_manifest(self.root / "manifest.tsv")
        if problems:
            raise Unavailable("manifest.tsv")
        return values

    @property
    def groups(self) -> list[dict]:
        def read():
            rows = read_tsv(self.root / "tables" / "species_groups.tsv", GROUP_COLUMNS)
            if not rows:
                raise Unavailable("species_groups.tsv (no rows)")
            return rows
        return self.once("groups", read)

    def stored(self) -> list[dict]:
        return [g for g in self.groups if g["has_store"] == "True"]

    @property
    def genomes(self) -> list[dict]:
        return self.once("genomes", lambda: read_tsv(
            self.root / "tables" / "typing_genome_meta.tsv", GENOME_COLUMNS))

    def named(self, key: str) -> Path:
        value = self.manifest.get(key, "")
        path = self.root / value
        if not value or not path.is_file():
            raise Unavailable(key)
        return path

    def store(self, gid: str) -> dict:
        return self.once(("store", gid), lambda: read_store(self.root / "stores" / gid))


def parse_manifest(path: Path) -> tuple[list[str], dict]:
    """Two tab-separated columns, a key,value header, every key once."""
    problems, values = [], {}
    if not path.is_file():
        return ["manifest.tsv is missing"], {}
    lines = path.read_text(encoding="utf-8").split("\n")
    if lines and lines[-1] == "":
        lines.pop()
    if not lines or lines[0] != "key\tvalue":
        return ["manifest.tsv: the first line must be 'key<TAB>value'"], {}
    for n, line in enumerate(lines[1:], start=2):
        parts = line.split("\t")
        # A row separated by spaces reads as a key with no value (v1.0).
        if len(parts) != 2:
            problems.append(f"manifest.tsv line {n}: {len(parts)} tab-separated "
                            f"field(s), not 2: {line[:60]!r}")
            continue
        key, value = parts
        if not re.fullmatch(r"[A-Za-z0-9_]+", key):
            problems.append(f"manifest.tsv line {n}: {key!r} is not a valid key")
        elif key in values:
            # A dict reader keeps the last value and hides the first (v1.0:
            # n_genomes 819, then 808).
            problems.append(f"manifest.tsv: key {key} appears twice")
        elif value != value.strip() or not value:
            problems.append(f"manifest.tsv: {key} is empty or has surrounding spaces")
        values.setdefault(key, value)
    return problems, values


def read_store(folder: Path) -> dict:
    try:
        with h5py.File(folder / "matrix_db.h5", "r") as h5:
            attrs = {k: text(v) for k, v in h5["metadata"].attrs.items()}
            h5_samples = [text(s) for s in h5["samples"]["sample_name"][:]]
        con = duckdb.connect(str(folder / "matrix_compare.duckdb"), read_only=True)
        try:
            meta = dict(con.execute(
                "select key, value from matrix_compare_metadata").fetchall())
            db_samples = [r[0] for r in con.execute(
                "select sample_name from matrix_compare_samples order by sample_idx").fetchall()]
            done = con.execute(
                "select count(*) from (select distinct sample_idx_1, sample_idx_2 "
                "from matrix_compare_completed_pair_genomes)").fetchone()[0]
            results = con.execute("select count(*) from matrix_compare_results").fetchone()[0]
        finally:
            con.close()
        within = pl.read_parquet(folder / "within_group.parquet")
    except Exception as exc:          # any unreadable part makes the store unusable
        raise Unavailable(f"store {folder.name} ({type(exc).__name__}: {exc})")
    return {"h5": attrs, "h5_samples": h5_samples, "db": meta,
            "db_samples": db_samples, "done": done, "results": results,
            "within": within}


# ------------------------------------------------------------------ checks

def check_layout(db: Db):
    """Strays from the build, and the files a typer run opens."""
    for p in sorted(db.root.iterdir()):
        if p.name not in TOP_LEVEL:
            yield f"unexpected {'folder' if p.is_dir() else 'file'} at the root: {p.name}"
    for rel in [f"tables/{t}" for t in TABLES] + [f"assets/{a}" for a in ASSETS] \
            + ["manifest.tsv", "profiles.csv", "CHECKSUMS"]:
        p = db.root / rel
        if not p.is_file():
            yield f"{rel} is missing"
        elif p.stat().st_size == 0:
            yield f"{rel} is empty"
    for p in sorted(db.root.rglob("*")):
        if p.is_symlink():
            # Dangling or not: in an archive it points into the build machine.
            yield f"symlink: {p.relative_to(db.root)}"
        elif p.is_file() and p.suffix == ".parquet" and not is_parquet(p):
            yield f"{p.relative_to(db.root)} is cut short"


def check_manifest(db: Db):
    """Settings lost to a malformed row, missing, or not of their type."""
    problems, m = parse_manifest(db.root / "manifest.tsv")
    yield from problems
    if not m:
        return
    for key in REQUIRED:
        if key not in m:
            yield f"manifest.tsv lacks {key}"
    for key in INT_KEYS:
        if key in m and not re.fullmatch(r"[0-9]+", m[key]):
            yield f"{key} is {m[key]!r}, not a whole number"
    for key in FLOAT_KEYS:
        if key in m:
            try:
                float(m[key])
            except ValueError:
                yield f"{key} is {m[key]!r}, not a number"
    for key in BOOL_KEYS:
        if key in m and m[key] not in ("true", "false"):
            yield f"{key} is {m[key]!r}, not true/false"
    if "version" in m and "database_name" in m:
        name = f"{m['database_name']}-v{m['version']}"
        if db.root.name != name:
            yield f"the folder is {db.root.name}, the manifest names it {name}"
    if m.get("zipstrain_version") and m["zipstrain_version"] != db.expect_zipstrain:
        yield (f"zipstrain_version is {m['zipstrain_version']}, the build ran "
               f"{db.expect_zipstrain}")
    calc = m.get("store_calculate", "")
    # Resolved names only: "all" means whatever the inputs support.
    bad = [t for t in calc.split("+") if t not in METRICS]
    if calc and bad:
        yield f"store_calculate has {some(bad)}; expected metrics from {METRICS}"
    if m.get("store_compare_kernel") not in (None, "anchor", "block"):
        yield f"store_compare_kernel is {m['store_compare_kernel']!r}"
    if m.get("store_compare_kernel") == "block" and calc != "genome_ani":
        yield "store_compare_kernel block can only have built genome_ani"
    if m.get("ship_profiles") not in (None, "all", "singletons_only", "none"):
        yield f"ship_profiles is {m['ship_profiles']!r}"
    # A published database must be rebuildable from a commit.
    commit = m.get("pipeline_commit", "")
    if commit.endswith("-dirty"):
        yield f"pipeline_commit {commit} had uncommitted changes"
    elif commit and not re.fullmatch(r"[0-9a-f]{40}", commit):
        yield f"pipeline_commit {commit!r} is not a git commit"
    for key in PATH_KEYS:
        value = m.get(key, "")
        if value and not (db.root / value).resolve().is_relative_to(db.root):
            yield f"{key} points outside the database: {value}"
        elif value and not (db.root / value).is_file():
            yield f"{key} names a file that does not exist: {value}"
    if m.get("genome_list") and m["genome_list"] != "tables/included_genome_meta.tsv":
        yield f"genome_list is {m['genome_list']}, not tables/included_genome_meta.tsv"


def check_paths(db: Db):
    """Build paths and the build account, in any file a user receives.

    Text files are scanned whole; the stores' and profiles' own metadata are
    read, since zipstrain writes its input paths there.
    """
    def scan(where, value):
        value = str(value)
        if re.search(r"(^|[\s\t=,;:\"'])(/|~/)[A-Za-z]", value):
            yield f"{where}: absolute path {value[:80]!r}"
        for f in db.forbid:
            if f in value:
                yield f"{where}: contains {f!r}"

    for p in sorted(db.root.rglob("*")):
        if p.is_file() and p.suffix in (".tsv", ".csv", ".json", ".stb", ".bed") \
                or p.name in ("CHECKSUMS",):
            rel = p.relative_to(db.root)
            for n, line in enumerate(p.read_text(encoding="utf-8", errors="replace")
                                     .splitlines(), start=1):
                for cell in re.split(r"[\t,]", line):
                    yield from scan(f"{rel} line {n}", cell)
                    if p.suffix in (".tsv", ".csv") and PATHLIKE.match(cell) \
                            and not (db.root / cell).is_file():
                        yield f"{rel} line {n}: {cell} does not exist in the database"
    for folder in sorted((db.root / "stores").glob("*/")):
        try:
            facts = db.store(folder.name)
        except Unavailable:
            continue                  # check_stores reports it
        for k, v in facts["h5"].items():
            yield from scan(f"stores/{folder.name}/matrix_db.h5 {k}", v)
        for k, v in facts["db"].items():
            yield from scan(f"stores/{folder.name}/matrix_compare.duckdb {k}", v)
    for p in sorted((db.root / "profiles").glob("*.parquet")):
        for k, v in pl.read_parquet_metadata(p).items():
            if k != "ARROW:schema":
                yield from scan(f"profiles/{p.name} {k}", v)


def check_checksums(db: Db):
    """An extracted copy cannot be verified, and an edited store goes unseen."""
    path = db.root / "CHECKSUMS"
    if not path.is_file():
        yield "CHECKSUMS is missing"
        return
    listed = {}
    for n, line in enumerate(path.read_text(encoding="utf-8").splitlines(), start=1):
        m = re.fullmatch(r"([0-9a-f]{64})  (\S.*)", line)
        if not m:
            yield f"CHECKSUMS line {n} is not '<sha256>  <path>'"
            continue
        listed[m.group(2)] = m.group(1)
    files = {str(p.relative_to(db.root)) for p in db.root.rglob("*")
             if p.is_file() and not p.is_symlink()} - {"CHECKSUMS"}
    if set(listed) - files:
        yield f"CHECKSUMS lists files that do not exist: {some(set(listed) - files)}"
    if files - set(listed):
        yield f"CHECKSUMS does not cover: {some(files - set(listed))}"
    wrong = [rel for rel in sorted(files & set(listed)) if sha256(db.root / rel) != listed[rel]]
    if wrong:
        yield f"checksum differs: {some(wrong)}"


def fasta_names(path: Path) -> list[str]:
    with open(path, "rb") as fh:
        return [(line[1:].split() or [b""])[0].decode() for line in fh if line.startswith(b">")]


def first_column(path: Path) -> list[str]:
    with open(path, encoding="utf-8") as fh:
        return [line.split("\t", 1)[0].strip() for line in fh if line.strip()]


def check_reference(db: Db):
    """Reads mapped to other coordinates than the stores were built on."""
    fasta, stb = db.named("reference_fasta"), db.named("reference_stb")
    if fasta.parent.name != "reference" or stb.parent.name != "reference":
        yield "reference_fasta and reference_stb must be in reference/"
    if len(list((db.root / "reference").glob("*.stb"))) != 1:
        yield "reference/ must hold exactly one .stb"
    small = [fasta.with_name(f"{fasta.name}.{p}.bt2") for p in BT2_PARTS]
    large = [fasta.with_name(f"{fasta.name}.{p}.bt2l") for p in BT2_PARTS]
    index = min(([p.name for p in s if not p.is_file()] for s in (small, large)), key=len)
    if index:
        yield f"bowtie2 index incomplete: {some(index)} missing"
    names = fasta_names(fasta)
    if repeated(names):
        yield f"{fasta.name} repeats {some(repeated(names))}"
    for path, once in ((fasta.with_name(fasta.name + ".fai"), True), (stb, True),
                       (db.root / "assets" / "genomes_bed_file.bed", False)):
        if not path.is_file():
            yield f"{path.relative_to(db.root)} is missing"
            continue
        col = first_column(path)
        if once and repeated(col):
            yield f"{path.name} repeats {some(repeated(col))}"
        if set(col) ^ set(names):
            yield f"{path.name} and the FASTA differ on scaffolds: {some(set(col) ^ set(names))}"
    if db.manifest.get("reference_scaffolds") != str(len(names)):
        yield (f"manifest says {db.manifest.get('reference_scaffolds')} scaffolds, "
               f"the FASTA has {len(names)}")
    with open(stb, encoding="utf-8") as fh:
        genomes = {line.rstrip("\n").split("\t")[1] for line in fh if "\t" in line}
    absent = {g["reference"] for g in db.groups} - genomes
    if absent:
        yield f"group reference(s) not in {stb.name}: {some(absent)}"


def check_contract(db: Db):
    """Shipped reference or profiles that are not the ones the build used.

    zipstrain compares on shared positions, so a different FASTA does not
    fail: it gives profiles that are quietly not comparable.
    """
    path = db.root / "assets" / "profiling_contract.json"
    try:
        contract = json.loads(path.read_text(encoding="utf-8"))
    except (OSError, ValueError) as exc:
        yield f"profiling_contract.json cannot be read: {exc}"
        return
    for key, target in CONTRACT.items():
        file = db.named(target) if target in PATH_KEYS else db.root / target
        if not contract.get(key):
            yield f"profiling_contract.json lacks {key}"
        elif not file.is_file():
            yield f"{target} is missing"
        elif sha256(file) != contract[key]:
            yield f"{file.relative_to(db.root)} is not the file the profiles were made with"
    # The reference download's record, carried into the manifest.
    for key, target in (("reference_fasta_sha256", "reference_fasta"),
                        ("reference_stb_sha256", "reference_stb")):
        stated = db.manifest.get(key)
        if stated and sha256(db.named(target)) != stated:
            yield f"{target} does not match {key} from the reference download"
    # gene_hash is "NA" when no gene file is given; nothing ships to check it against.
    if contract.get("gene_hash") not in ("NA",):
        yield f"gene_hash is {contract.get('gene_hash')!r}; this check expects NA"
    for p in sorted((db.root / "profiles").glob("*.parquet")):
        meta = pl.read_parquet_metadata(p)
        for key in ("reference_hash", "stb_hash", "null_model_hash", "gene_hash"):
            if meta.get(f"zipstrain_{key}") != contract.get(key):
                yield f"profiles/{p.name} was made with a different {key}"


def check_groups(db: Db):
    """Genomes missing from typing, or a group typed twice."""
    groups = db.groups
    for col in ("group_id", "reference"):
        if repeated(g[col] for g in groups):
            yield f"{col} repeated: {some(repeated(g[col] for g in groups))}"
    for g in groups:
        gid = g["group_id"]
        if not re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9._-]*", gid):
            yield f"{gid!r} is not a valid group id"
        if g["has_store"] not in ("True", "False"):
            yield f"{gid}: has_store is {g['has_store']!r}"
        if not re.fullmatch(r"[0-9]+", g["n_members"] + g["within_group_pairs"]):
            yield f"{gid}: n_members or within_group_pairs is not a whole number"
            continue
        n = int(g["n_members"])
        for col in ("members", "member_samples"):
            names = split(g[col])
            if len(names) != n:
                yield f"{gid}: n_members {n} but {len(names)} {col}"
            if repeated(names):
                yield f"{gid} repeats {col}: {some(repeated(names))}"
        if int(g["within_group_pairs"]) != n * (n - 1) // 2:
            yield f"{gid}: within_group_pairs {g['within_group_pairs']} for {n} members"
    m = db.manifest
    stored = len(db.stored())
    for key, actual in (("n_groups", len(groups)), ("n_group_stores", stored),
                        ("n_groups_storeless", len(groups) - stored)):
        if m.get(key) != str(actual):
            yield f"manifest says {key} {m.get(key)}, species_groups.tsv has {actual}"


def check_stores(db: Db):
    """Stores missing, cut short, built with other settings, or holding others' samples.

    Each would still answer a query: with a wrong popANI, recomputed pairs, or
    someone's samples among the probiotics.
    """
    m = db.manifest
    wanted = {g["group_id"] for g in db.stored()}
    present = {p.name for p in (db.root / "stores").iterdir() if p.is_dir()} \
        if (db.root / "stores").is_dir() else set()
    if present - wanted:
        yield f"store folder(s) for no group with a store: {some(present - wanted)}"
    calc = set(m.get("store_calculate", "").split("+"))
    for g in db.stored():
        gid, ref = g["group_id"], g["reference"]
        folder = db.root / "stores" / gid
        missing = [f for f in STORE_FILES if not (folder / f).is_file()]
        if missing:
            yield f"{gid}: {some(missing)} missing"
            continue
        extra = {p.name for p in folder.iterdir()} - set(STORE_FILES)
        if extra:
            yield f"{gid}: unexpected {some(extra)}"
        try:
            s = db.store(gid)
        except Unavailable as exc:
            yield str(exc)
            continue
        h5, meta = s["h5"], s["db"]
        for where, scope in (("matrix_db.h5", h5.get("genome_scope")),
                             ("matrix_compare.duckdb", meta.get("genome_scope"))):
            if scope != ref:
                yield f"{gid}/{where} is for {scope}, not {ref}"
        for where, value in (("matrix_db.h5", h5.get("coverage_filter_min_cov")),
                             ("matrix_compare.duckdb", meta.get("min_cov"))):
            if value != m.get("store_min_cov"):
                yield f"{gid}/{where} has min_cov {value}, manifest {m.get('store_min_cov')}"
        if meta.get("ani_method") != m.get("store_ani_method"):
            yield f"{gid} has ani_method {meta.get('ani_method')}, manifest {m.get('store_ani_method')}"
        built = {STORED_METRIC.get(t, t) for t in meta.get("calculate", "").split("+")}
        if built != calc:
            yield f"{gid} calculated {'+'.join(sorted(built))}, manifest {m.get('store_calculate')}"
        ranges = {"1": "true", "0": "false"}.get(h5.get("has_gene_ranges"), "?")
        if ranges != m.get("store_has_gene_ranges"):
            yield f"{gid} has_gene_ranges {ranges}, manifest {m.get('store_has_gene_ranges')}"
        members = split(g["member_samples"])
        n = len(members)
        for where, names in (("matrix_db.h5", s["h5_samples"]),
                             ("matrix_compare.duckdb", s["db_samples"])):
            if set(names) - set(members):
                yield f"{gid}/{where} holds non-members: {some(set(names) - set(members))}"
            if set(members) - set(names):
                yield f"{gid}/{where} lacks members: {some(set(members) - set(names))}"
            if repeated(names):
                yield f"{gid}/{where} repeats {some(repeated(names))}"
        pairs = n * (n - 1) // 2
        # A missing pair is recomputed on every query, silently.
        for what, count in (("completed pairs", s["done"]), ("results", s["results"]),
                            ("within_group.parquet rows", s["within"].height)):
            if count != pairs:
                yield f"{gid}: {count} {what} for {n} members, expected {pairs}"
        w = s["within"]
        if {"sample_1", "sample_2"} <= set(w.columns):
            outside = (set(w["sample_1"]) | set(w["sample_2"])) - set(members)
            if outside:
                yield f"{gid}/within_group.parquet names non-members: {some(outside)}"
        else:
            yield f"{gid}/within_group.parquet has no sample_1/sample_2 columns"
        for col in ("genome_ani", "max_identical_stretch"):
            if col in calc and col not in w.columns:
                yield f"{gid}/within_group.parquet has no {col} column"


def check_profiles(db: Db):
    """Storeless groups that cannot be typed, and profiles that lead nowhere."""
    path = db.root / "profiles.csv"
    if not path.is_file():
        yield "profiles.csv is missing"
        return
    with open(path, newline="", encoding="utf-8") as fh:
        rows = list(csv.reader(fh))
    if not rows or rows[0] != ["profile_name", "profile_location"]:
        yield "profiles.csv: the header must be profile_name,profile_location"
        return
    if any(len(r) != 2 for r in rows[1:]):
        yield "profiles.csv: every row must have two fields"
        return
    names = [r[0] for r in rows[1:]]
    if repeated(names):
        yield f"profiles.csv repeats {some(repeated(names))}"
    if db.manifest.get("n_profiles_shipped") != str(len(names)):
        yield (f"manifest says n_profiles_shipped {db.manifest.get('n_profiles_shipped')}, "
               f"profiles.csv lists {len(names)}")
    for name, loc in rows[1:]:
        p = db.root / loc
        if not p.resolve().is_relative_to(db.root):
            yield f"profile {name} is outside the database: {loc}"
        elif not p.is_file():
            yield f"profile {name} does not exist: {loc}"
    shipped = {p.name for p in (db.root / "profiles").glob("*")}
    listed = {Path(loc).name for _, loc in rows[1:]}
    if shipped - listed:
        yield f"profiles/ holds files profiles.csv does not list: {some(shipped - listed)}"
    storeless = {s for g in db.groups if g["has_store"] == "False"
                 for s in split(g["member_samples"])}
    if storeless - set(names):
        yield f"storeless group member(s) with no profile: {some(storeless - set(names))}"
    mode = db.manifest.get("ship_profiles")
    every = {s for g in db.groups for s in split(g["member_samples"])}
    expected = {"all": every, "singletons_only": storeless, "none": storeless}.get(mode)
    if expected is not None and set(names) != expected:
        yield (f"ship_profiles {mode}: expected {len(expected)} profile(s), "
               f"profiles.csv lists {len(names)}")


def check_genomes(db: Db):
    """Hits that carry an accession and no name, or a genome counted wrongly."""
    genomes = db.genomes
    accs = [g["assembly_accession"] for g in genomes]
    if repeated(accs):
        yield f"accession repeated: {some(repeated(accs))}"
    if db.manifest.get("n_genomes") != str(len(accs)):
        yield f"manifest says n_genomes {db.manifest.get('n_genomes')}, typing_genome_meta has {len(accs)}"
    for g in genomes:
        if not g["species_subsp"].strip():
            yield f"{g['assembly_accession']} has no species_subsp"
        if not g["strain_name"].strip():
            yield f"{g['assembly_accession']} has no strain_name"
    # str(nan) once merged eight species into one cluster.
    for col in GENOME_COLUMNS:
        bad = [g["assembly_accession"] for g in genomes if g[col].strip().lower() == "nan"]
        if bad:
            yield f"{col} is the text 'nan' for {some(bad)}"
    members = {a for g in db.groups for a in split(g["members"])}
    if members ^ set(accs):
        yield f"group members and typing genomes differ: {some(members ^ set(accs))}"
    panel = read_tsv(db.root / "tables" / "included_genome_meta.tsv", ["assembly_accession"])
    if db.manifest.get("n_genomes_panel") != str(len(panel)):
        yield (f"manifest says n_genomes_panel {db.manifest.get('n_genomes_panel')}, "
               f"included_genome_meta has {len(panel)}")
    if set(accs) - {r["assembly_accession"] for r in panel}:
        yield f"typing genome(s) not in the panel: {some(set(accs) - {r['assembly_accession'] for r in panel})}"
    excluded = read_tsv(db.root / "tables" / "presence_exclusions.tsv", ["assembly_accession"])
    gone = {r["assembly_accession"] for r in excluded}
    if gone & set(accs):
        yield f"excluded genome(s) still typed: {some(gone & set(accs))}"
    if len(panel) != len(accs) + len(gone):
        yield (f"{len(panel)} panel genomes, {len(accs)} typed + {len(gone)} excluded "
               f"= {len(accs) + len(gone)}")


def check_signatures(db: Db):
    """A presence signature that disagrees with the groups silently switches
    off the typer's double-mapping rule."""
    belongs = {}
    for g in db.groups:
        for a in split(g["members"]):
            belongs.setdefault(a, set()).add(g["reference"])
    for g in db.genomes:
        a, sig = g["assembly_accession"], set(split(g["present_references"]))
        if not sig:
            yield f"{a} has no presence signature"
        elif sig != belongs.get(a, set()):
            yield f"{a} is present on {some(sig)} but in the group(s) of {some(belongs.get(a, ())) or 'none'}"
        if g["n_present"] != str(len(sig)):
            yield f"{a}: n_present {g['n_present']} for {len(sig)} references"
    rows = read_tsv(db.root / "tables" / "double_mapping_report.tsv",
                    ["references", "verdict", "probiotics"])
    for r in rows:
        if r["verdict"] not in ("keep", "exclude"):
            yield f"double_mapping_report.tsv: unknown verdict {r['verdict']!r}"
    kept = {a for r in rows if r["verdict"] == "keep" for a in split(r["probiotics"])}
    double = {g["assembly_accession"] for g in db.genomes
              if len(split(g["present_references"])) > 1}
    if kept - double:
        yield f"kept as double-mapping, but on one reference: {some(kept - double)}"
    if double - kept:
        yield f"on two references, but not in a kept pattern: {some(double - kept)}"


CHECKS = {
    "layout": check_layout,
    "manifest": check_manifest,
    "paths": check_paths,
    "checksums": check_checksums,
    "reference": check_reference,
    "contract": check_contract,
    "groups": check_groups,
    "stores": check_stores,
    "profiles": check_profiles,
    "genomes": check_genomes,
    "signatures": check_signatures,
}


def main() -> int:
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("root", type=Path)
    p.add_argument("--expect-zipstrain", required=True,
                   help="the zipstrain version the build ran")
    p.add_argument("--forbid", action="append", default=[],
                   help="text that must not appear anywhere (repeatable)")
    a = p.parse_args()
    root = a.root.resolve()
    if not (root / "manifest.tsv").is_file():
        print(f"ERROR: no manifest.tsv in {root}", file=sys.stderr)
        return 1
    db = Db(root, a.expect_zipstrain, a.forbid)
    failed = 0
    for name, check in CHECKS.items():
        try:
            found = list(check(db))
        except Unavailable as exc:
            found = [f"not checked: needs {exc}, which another check reports"]
        except (OSError, ValueError, KeyError, csv.Error) as exc:
            found = [f"cannot be checked: {type(exc).__name__}: {exc}"]
        if not found:
            print(f"ok    {name}")
            continue
        failed += 1
        for msg in found[:20]:
            print(f"FAIL  {name}: {msg}")
        if len(found) > 20:
            print(f"FAIL  {name}: ... and {len(found) - 20} more")
    print(f"{len(CHECKS) - failed} of {len(CHECKS)} checks passed: {root}")
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main())
