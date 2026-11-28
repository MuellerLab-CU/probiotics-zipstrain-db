#!/usr/bin/env python3
"""
Build a ZipStrain reference from downloaded NCBI genomes.
 
Produces three things from an `ncbi_dataset/` directory:
 
  <out>.fna       one concatenated FASTA of every genome
  <out>.stb       scaffold-to-bin: contig_name <TAB> genome_accession
  <out>.manifest  per-genome contig count and total length, plus the
                  release/provenance header
 
Contig names are kept exactly as NCBI wrote them -- they are
accession.version strings, unique across assemblies, and keeping them means
a contig in a BAM can still be traced to its source record. Uniqueness is
ASSERTED, not assumed: a duplicate contig name would silently corrupt the
STB (two genomes claiming the same scaffold), and every downstream coverage
and popANI number with it. If it happens, this exits.
 
Usage
-----
    python3 make_reference.py \
        --ncbi-dir genomes_raw/ncbi_dataset/data \
        --expected bifido_rep_accessions_r232.txt \
        --out ref/bifido_gtdb_r232 \
        --release r232
"""
import argparse
import gzip
import re
import sys
from pathlib import Path
 
 
def open_maybe_gz(path):
    if str(path).endswith(".gz"):
        return gzip.open(path, "rt")
    return open(path, "rt")
 
 
def find_genome_files(ncbi_dir: Path):
    """Map accession -> fasta path.
 
    `datasets` lays out ncbi_dataset/data/<ACCESSION>/<ACCESSION>_*_genomic.fna
    but the suffix varies, and a failed accession leaves the directory absent
    rather than empty -- so discover by directory name, then glob inside."""
    found = {}
    for sub in sorted(p for p in ncbi_dir.iterdir() if p.is_dir()):
        acc = sub.name
        if not re.match(r"^GC[AF]_\d+\.\d+$", acc):
            continue
        fas = sorted(
            list(sub.glob("*_genomic.fna")) + list(sub.glob("*_genomic.fna.gz"))
            or list(sub.glob("*.fna")) + list(sub.glob("*.fna.gz"))
        )
        # NCBI ships extra FASTAs for some assemblies (cds, rna); the genomic
        # one is what we want and the others don't match *_genomic.fna.
        fas = [f for f in fas if "_cds_" not in f.name and "_rna_" not in f.name]
        if fas:
            found[acc] = fas[0]
    return found
 
 
def main():
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--ncbi-dir", required=True,
                   help="ncbi_dataset/data directory from `datasets download`")
    p.add_argument("--expected", required=True,
                   help="accession list that was requested, one per line")
    p.add_argument("--out", required=True, help="output prefix")
    p.add_argument("--release", default="", help="GTDB release tag, for the manifest")
    p.add_argument("--allow-missing", action="store_true",
                   help="proceed even if some requested accessions are absent "
                        "(default: stop, because a silently incomplete "
                        "reference changes every result downstream)")
    p.add_argument("--min-len", type=int, default=None,
                   help="flag genomes shorter than this (bp). Default: "
                        "0.5x the set's median, which adapts to the taxon "
                        "instead of assuming a genome size")
    p.add_argument("--max-len", type=int, default=None,
                   help="flag genomes longer than this (bp). Default: "
                        "2x the set's median")
    args = p.parse_args()
 
    ncbi_dir = Path(args.ncbi_dir)
    if not ncbi_dir.is_dir():
        sys.exit(f"ERROR: {ncbi_dir} is not a directory")
 
    expected = [l.strip() for l in open(args.expected) if l.strip()]
    found = find_genome_files(ncbi_dir)
 
    missing = [a for a in expected if a not in found]
    extra = [a for a in found if a not in expected]
 
    print(f"requested : {len(expected)}")
    print(f"downloaded: {len(found)}")
    if extra:
        print(f"  NOTE: {len(extra)} downloaded accession(s) were not requested "
              f"(ignored): {extra[:5]}{' ...' if len(extra) > 5 else ''}")
    if missing:
        print(f"  MISSING ({len(missing)}):")
        for a in missing:
            print(f"    {a}")
        print("  An assembly can be suppressed or version-bumped at NCBI after "
              "the GTDB release froze. Re-check each one before continuing.")
        if not args.allow_missing:
            sys.exit("STOPPING: rerun with --allow-missing once you've decided "
                     "what to do about these.")
 
    out = Path(args.out)
    out.parent.mkdir(parents=True, exist_ok=True)
 
    seen = {}            # contig name -> accession that first claimed it
    per_genome = []
    n_contigs = 0
 
    with open(f"{out}.fna", "w") as fa, open(f"{out}.stb", "w") as stb:
        for acc in expected:
            if acc not in found:
                continue
            g_contigs, g_len = 0, 0
            with open_maybe_gz(found[acc]) as fh:
                for line in fh:
                    if line.startswith(">"):
                        name = line[1:].split()[0]
                        if name in seen:
                            sys.exit(
                                f"ERROR: duplicate contig name {name!r}\n"
                                f"  first seen in {seen[name]}\n"
                                f"  again in      {acc}\n"
                                "Two genomes cannot share a scaffold in the STB. "
                                "This would corrupt coverage and popANI silently, "
                                "so it is fatal rather than a warning."
                            )
                        seen[name] = acc
                        stb.write(f"{name}\t{acc}\n")
                        g_contigs += 1
                        n_contigs += 1
                        fa.write(f">{name}\n")
                    else:
                        s = line.strip()
                        g_len += len(s)
                        fa.write(s + "\n")
            per_genome.append((acc, g_contigs, g_len))
 
    total_len = sum(l for _, _, l in per_genome)
    with open(f"{out}.manifest", "w") as mf:
        mf.write(f"# GTDB release: {args.release or 'unspecified'}\n")
        mf.write(f"# genomes: {len(per_genome)}\tcontigs: {n_contigs}\t"
                 f"total_bp: {total_len}\n")
        mf.write("accession\tcontigs\tlength_bp\n")
        for acc, c, l in per_genome:
            mf.write(f"{acc}\t{c}\t{l}\n")
 
    print()
    print(f"-> {out}.fna       {len(per_genome)} genomes, {n_contigs} contigs, "
          f"{total_len:,} bp")
    print(f"-> {out}.stb       {n_contigs} scaffold->genome rows")
    print(f"-> {out}.manifest")
    if per_genome:
        lens = sorted(l for _, _, l in per_genome)
        ctgs = sorted(c for _, c, _ in per_genome)
        print()
        print(f"   genome length  min {lens[0]:,}  median {lens[len(lens)//2]:,}  "
              f"max {lens[-1]:,}")
        print(f"   contigs/genome min {ctgs[0]}  median {ctgs[len(ctgs)//2]}  "
              f"max {ctgs[-1]}")
        # Outlier bounds default to a fraction of the set's own median, so
        # this adapts to whatever taxon is being built rather than assuming
        # a genome size. A truncated assembly or a wrong organism shows up
        # as an outlier regardless of what the genus's normal size is.
        med = lens[len(lens) // 2]
        lo = args.min_len if args.min_len is not None else int(0.5 * med)
        hi = args.max_len if args.max_len is not None else int(2.0 * med)
        odd = [(a, l) for a, _, l in per_genome if l < lo or l > hi]
        if odd:
            print(f"   WARNING: {len(odd)} genome(s) outside "
                  f"{lo:,}-{hi:,} bp (median {med:,}) -- check these are what "
                  f"you think they are:")
            for a, l in odd[:10]:
                print(f"     {a}  {l:,} bp")
            if len(odd) > 10:
                print(f"     ... and {len(odd) - 10} more")
 
 
if __name__ == "__main__":
    main()
