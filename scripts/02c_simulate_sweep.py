#!/usr/bin/env python3
"""Simulate the depth sweep for the pilot genomes.
 
One ART run per (genome, seed) at the maximum depth, then NESTED subsampling
down the ladder: the 1x set is a strict subset of the 2x set, which is a strict
subset of the 5x set, and so on. Depth is then the only thing varying between
levels, so the depth-vs-recovery curve carries no between-draw noise. Running
ART once per depth instead would cost 88x of simulation per genome rather than
50x AND make every level an independent draw.
 
Nesting is achieved by shuffling the read-pair indices once per (genome, seed)
and giving depth d the first round(N * d/max) of that shuffle. A single
streaming pass then writes every depth at once.
 
Note: ART emits reads contig by contig, so a subsample must be random over the
whole file. Truncating with `head` would hand you only the first contigs of a
draft assembly -- on a 156-contig Tier2 genome that is a severe bias.
 
All seeds derive from (accession, seed, depth), so re-running reproduces the
same reads byte for byte.
 
Usage
  02c_simulate_sweep.py \
      --pilot      pilot_genomes.tsv \
      --genome-dir panel_genomes/ \
      --outdir     02_bifido_probiotics_fastq \
      --reads-csv  02_bifido_probiotics_fastq/reads.csv
 
  # one genome only, for a Slurm array task
  02c_simulate_sweep.py ... --only GCF_000196555.1
"""
from __future__ import annotations
 
import argparse
import csv
import gzip
import hashlib
import re
import shutil
import subprocess
import sys
from array import array
from pathlib import Path
from random import Random
 
DEFAULT_DEPTHS = "1,2,5,7,10,15,20,50,100"
DEFAULT_SEEDS = "1,2,3"
 
 
def derived_seed(*parts: object) -> int:
    """Deterministic 31-bit seed from the parts, stable across runs/platforms."""
    h = hashlib.sha1("|".join(str(p) for p in parts).encode()).digest()
    return int.from_bytes(h[:4], "big") & 0x7FFFFFFF
 
 
def sanitize(acc: str) -> str:
    """GCF_000196555.1 -> GCF_000196555_1 (safe in filenames and sample names)."""
    return acc.replace(".", "_")
 
 
def sample_name(acc: str, seed: int, depth: float) -> str:
    d = f"{int(depth):02d}" if float(depth).is_integer() else str(depth).replace(".", "p")
    return f"{sanitize(acc)}__s{seed}__d{d}"
 
 
ACC_RE = re.compile(r"(GC[AF]_\d+\.\d+)")
 
 
def accession_from_filename(path: Path) -> str:
    """GCF_000196555.1_ASM19655v1_genomic.fna -> GCF_000196555.1
 
    Falls back to the stem (minus a .gz) when the name carries no accession,
    so an arbitrarily named FASTA still gets a usable sample prefix.
    """
    m = ACC_RE.search(path.name)
    if m:
        return m.group(1)
    stem = path.name
    for suf in (".gz", ".fna", ".fa", ".fasta"):
        if stem.endswith(suf):
            stem = stem[: -len(suf)]
    return stem or path.stem
 
 
def count_contigs(path: Path) -> int:
    opener_fn = gzip.open if path.name.endswith(".gz") else open
    n = 0
    with opener_fn(path, "rt") as fh:
        for line in fh:
            if line.startswith(">"):
                n += 1
    return n
 
 
def find_genome(genome_dir: Path, acc: str) -> Path | None:
    """Locate the panel FASTA for an accession, tolerating naming variants."""
    for pat in (f"{acc}*.fna", f"{acc}*.fa", f"{acc}*.fasta",
                f"{acc}*.fna.gz", f"{sanitize(acc)}*.fna"):
        hits = sorted(genome_dir.glob(pat))
        if hits:
            return hits[0]
    # last resort: the accession appearing anywhere in the name
    hits = sorted(p for p in genome_dir.rglob("*")
                  if p.is_file() and acc in p.name
                  and p.suffix in {".fna", ".fa", ".fasta", ".gz"})
    return hits[0] if hits else None
 
 
def compressor() -> list[str]:
    if shutil.which("pigz"):
        return ["pigz", "-c", "-p", "1"]
    return ["gzip", "-c"]
 
 
def count_pairs(fq: Path) -> int:
    n = 0
    with open(fq, "rb") as fh:
        for _ in fh:
            n += 1
    if n % 4:
        sys.exit(f"ERROR: {fq} has {n} lines, not a multiple of 4 -- "
                 f"truncated ART output? Delete it and re-run.")
    return n // 4
 
 
def run_art(art: str, genome: Path, out_prefix: Path, depth: float, seed: int,
            read_len: int, frag_mean: int, frag_sd: int, seqsys: str,
            error_free: bool) -> None:
    cmd = [art, "-ss", seqsys, "-i", str(genome), "-p",
           "-l", str(read_len), "-f", str(depth),
           "-m", str(frag_mean), "-s", str(frag_sd),
           "-na", "-q", "-rs", str(seed), "-o", str(out_prefix)]
    if error_free:
        # ART has no error-free FASTQ switch (-ef writes a zero-error SAM).
        # Zeroing the indel rates and shifting quality up by 60 dB drops the
        # substitution rate to 1e-6 of the profile, which is error-free for
        # practical purposes.
        cmd += ["-ir", "0", "-ir2", "0", "-dr", "0", "-dr2", "0",
                "-qs", "60", "-qs2", "60"]
    proc = subprocess.run(cmd, capture_output=True, text=True)
    if proc.returncode != 0:
        sys.exit(f"ERROR: ART failed for {genome.name}\n"
                 f"  cmd: {' '.join(cmd)}\n{proc.stdout}\n{proc.stderr}")
 
 
def write_ladder(r1: Path, r2: Path, depths: list[float], max_depth: float,
                 outdir: Path, acc: str, seed: int) -> list[tuple[str, Path, Path]]:
    """Stream the max-depth pair once, writing every depth's nested subset."""
    n_pairs = count_pairs(r1)
    if n_pairs != count_pairs(r2):
        sys.exit(f"ERROR: {r1.name} and {r2.name} have different read counts")
 
    # One shuffle per (accession, seed) -> rank[i] is pair i's position in it.
    order = list(range(n_pairs))
    Random(derived_seed(acc, seed, "shuffle")).shuffle(order)
    rank = array("i", bytes(4 * n_pairs))
    for pos, idx in enumerate(order):
        rank[idx] = pos
    del order
 
    cutoffs = []
    for d in depths:
        k = n_pairs if d >= max_depth else round(n_pairs * (d / max_depth))
        cutoffs.append((d, max(k, 0)))
 
    comp = compressor()
    writers, handles, made = {}, [], []
    for d, _ in cutoffs:
        sn = sample_name(acc, seed, d)
        o1 = outdir / f"{sn}_1.fq.gz"
        o2 = outdir / f"{sn}_2.fq.gz"
        f1, f2 = open(o1, "wb"), open(o2, "wb")
        p1 = subprocess.Popen(comp, stdin=subprocess.PIPE, stdout=f1)
        p2 = subprocess.Popen(comp, stdin=subprocess.PIPE, stdout=f2)
        writers[d] = (p1, p2)
        handles += [f1, f2]
        made.append((sn, o1, o2))
 
    with open(r1, "rb") as h1, open(r2, "rb") as h2:
        for i in range(n_pairs):
            rec1 = b"".join(next(h1) for _ in range(4))
            rec2 = b"".join(next(h2) for _ in range(4))
            r = rank[i]
            for d, k in cutoffs:
                if r < k:
                    p1, p2 = writers[d]
                    p1.stdin.write(rec1)
                    p2.stdin.write(rec2)
 
    for d, _ in cutoffs:
        for p in writers[d]:
            p.stdin.close()
    for d, _ in cutoffs:
        for p in writers[d]:
            if p.wait() != 0:
                sys.exit(f"ERROR: compression failed for depth {d}")
    for f in handles:
        f.close()
 
    print(f"    {n_pairs:,} pairs at {max_depth:g}x -> "
          + ", ".join(f"{d:g}x:{k:,}" for d, k in cutoffs))
    return made
 
 
def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--genome", type=Path,
                    help="a single genome FASTA to simulate from. Use this "
                         "instead of --pilot/--genome-dir for a standalone "
                         "test; the accession is taken from the filename.")
    ap.add_argument("--pilot", type=Path,
                    help="pilot table (with --genome-dir) for a batch run")
    ap.add_argument("--genome-dir", type=Path,
                    help="directory holding the panel genome FASTAs")
    ap.add_argument("--outdir", required=True, type=Path)
    ap.add_argument("--reads-csv", type=Path,
                    help="reads table for `zipstrain map` "
                         "(default: <outdir>/reads.csv)")
    ap.add_argument("--depths", default=DEFAULT_DEPTHS,
                    help=f"comma-separated ladder (default: {DEFAULT_DEPTHS})")
    ap.add_argument("--seeds", default=DEFAULT_SEEDS,
                    help=f"comma-separated replicate seeds (default: {DEFAULT_SEEDS})")
    ap.add_argument("--only", action="append", default=None,
                    help="restrict to this accession (repeatable; for job arrays)")
    ap.add_argument("--art", default="art_illumina")
    ap.add_argument("--seqsys", default="HS25")
    ap.add_argument("--read-len", type=int, default=150)
    ap.add_argument("--frag-mean", type=int, default=350)
    ap.add_argument("--frag-sd", type=int, default=50)
    ap.add_argument("--error-free", action="store_true",
                    help="near-zero error reads (for building panel reference "
                         "profiles, not for the sweep)")
    ap.add_argument("--keep-maxdepth-fastq", action="store_true",
                    help="keep the uncompressed ART output (debugging)")
    ap.add_argument("--force", action="store_true",
                    help="redo genomes that already have a .done marker")
    args = ap.parse_args()
 
    if not shutil.which(args.art):
        sys.exit(f"ERROR: {args.art} not on PATH "
                 f"(conda install -c bioconda art)")
 
    depths = sorted({float(x) for x in args.depths.split(",") if x.strip()})
    seeds = [int(x) for x in args.seeds.split(",") if x.strip()]
    if not depths or not seeds:
        sys.exit("ERROR: --depths and --seeds must each name at least one value")
    max_depth = max(depths)
 
    # Either one explicit FASTA, or a pilot table plus the directory its
    # accessions live in. Not both.
    if args.genome and (args.pilot or args.genome_dir):
        sys.exit("ERROR: --genome is for a single FASTA; do not combine it "
                 "with --pilot/--genome-dir")
    if not args.genome and not (args.pilot and args.genome_dir):
        sys.exit("ERROR: give either --genome FASTA, or --pilot TSV with "
                 "--genome-dir DIR")
 
    # work list of (accession, fasta path, label fields for the log)
    work: list[tuple[str, Path, dict]] = []
    skipped_missing: list[str] = []
    if args.genome:
        if not args.genome.is_file():
            sys.exit(f"ERROR: no such file: {args.genome}")
        acc = accession_from_filename(args.genome)
        work = [(acc, args.genome, {"species_subsp": "", "tier": "",
                                    "n_contigs": count_contigs(args.genome)})]
        print(f"genome  : {args.genome}")
        print(f"accession derived from filename: {acc}")
    else:
        with open(args.pilot, newline="") as fh:
            pilot = list(csv.DictReader(fh, delimiter="\t"))
        if args.only:
            keep = set(args.only)
            pilot = [r for r in pilot if r["assembly_accession"] in keep]
            if not pilot:
                sys.exit(f"ERROR: none of {sorted(keep)} are in {args.pilot}")
        for prow in pilot:
            a = prow["assembly_accession"]
            g = find_genome(args.genome_dir, a)
            if g is None:
                print(f"  WARNING: no FASTA for {a} under {args.genome_dir} "
                      f"-- skipped")
                skipped_missing.append(a)
                continue
            work.append((a, g, prow))
 
    args.outdir.mkdir(parents=True, exist_ok=True)
    done_dir = args.outdir / ".done"
    done_dir.mkdir(exist_ok=True)
    tmp_dir = args.outdir / ".art_tmp"
    tmp_dir.mkdir(exist_ok=True)
 
    print(f"genomes : {len(work)}")
    print(f"depths  : {', '.join(f'{d:g}' for d in depths)}  (parent run at {max_depth:g}x)")
    print(f"seeds   : {seeds}")
    print(f"reads   : {'near-error-free' if args.error_free else args.seqsys}"
          f" {args.read_len}bp paired, frag {args.frag_mean}+/-{args.frag_sd}")
    print()
 
    rows: list[dict] = []
 
    # Everything that changes the reads goes into the marker name, so adding
    # seeds later is incremental (finished ones are skipped) while changing a
    # read-generation parameter correctly forces a redo.
    cfg = derived_seed(args.depths, args.seqsys, args.read_len, args.frag_mean,
                       args.frag_sd, int(args.error_free))
    cfg_tag = f"{cfg:08x}"
 
    for acc, genome, prow in work:
        print(f"  {acc}  {prow.get('species_subsp','')}  "
              f"({prow.get('tier','')}, {prow.get('n_contigs','?')} contigs)")
        for seed in seeds:
            marker = done_dir / f"{sanitize(acc)}_s{seed}_{cfg_tag}.done"
            if marker.exists() and not args.force:
                print(f"    seed {seed} already done -- skipping "
                      f"(delete {marker.name} to redo)")
                for d in depths:
                    sn = sample_name(acc, seed, d)
                    rows.append({"sample_name": sn,
                                 "reads1": str((args.outdir / f"{sn}_1.fq.gz").resolve()),
                                 "reads2": str((args.outdir / f"{sn}_2.fq.gz").resolve())})
                continue
 
            prefix = tmp_dir / f"{sanitize(acc)}_s{seed}_"
            r1, r2 = Path(f"{prefix}1.fq"), Path(f"{prefix}2.fq")
            run_art(args.art, genome, prefix, max_depth,
                    derived_seed(acc, seed, "art"), args.read_len,
                    args.frag_mean, args.frag_sd, args.seqsys, args.error_free)
            if not (r1.exists() and r2.exists()):
                sys.exit(f"ERROR: ART produced no paired output for {acc} seed {seed}")
            for sn, o1, o2 in write_ladder(r1, r2, depths, max_depth,
                                           args.outdir, acc, seed):
                rows.append({"sample_name": sn,
                             "reads1": str(o1.resolve()),
                             "reads2": str(o2.resolve())})
            if not args.keep_maxdepth_fastq:
                r1.unlink(missing_ok=True)
                r2.unlink(missing_ok=True)
            marker.touch()
 
    reads_csv = args.reads_csv or (args.outdir / "reads.csv")
    reads_csv.parent.mkdir(parents=True, exist_ok=True)
    with open(reads_csv, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=["sample_name", "reads1", "reads2"])
        w.writeheader()
        w.writerows(sorted(rows, key=lambda r: r["sample_name"]))
 
    print(f"\n{len(rows)} samples -> {reads_csv}")
    if skipped_missing:
        print(f"\nWARNING: {len(skipped_missing)} pilot genome(s) had no FASTA "
              f"and are absent from the reads table:")
        for a in skipped_missing:
            print(f"  {a}")
        sys.exit(3)
 
 
if __name__ == "__main__":
    main()
