#!/usr/bin/env python3
"""
Filter GTDB species representatives for any taxon, at any rank.
 
Reads bac120_metadata directly and keeps rows where gtdb_representative == 't'
and the taxonomy matches the requested taxon. That one file is authoritative
for both "is this a species representative" and the genome's quality stats,
so no join and no second download is needed.
 
Cluster size is derived in the same pass by counting how many genomes name
each representative in gtdb_genome_representative.
 
The ANI circumscription radius is the one useful field metadata does NOT
carry; pass --sp-clusters to add it.
 
GTDB splits polyphyletic taxa with alphabetic suffixes (Bifidobacterium_A,
Limosilactobacillus_B, ...). By default the label you pass is matched
EXACTLY, so --taxon g__Bifidobacterium does NOT pull in g__Bifidobacterium_A.
Pass --include-split-taxa to also match the suffixed forms -- worth
considering when the question is "what would a product labelled
Bifidobacterium contain", since NCBI still calls those Bifidobacterium.
A suffix can land on any word, so with that flag `s__Bifidobacterium longum`
also matches `s__Bifidobacterium_A longum` and `s__Bifidobacterium longum_A`.
 
Columns are located BY HEADER NAME, never by position: GTDB's column order
and names change across releases, and a positional parser would silently
read the wrong field. Verified against r232's 113-column layout.
 
Usage
-----
Pin the release; /releases/latest/ moves. Current release is r232
(15 April 2026).
 
    GTDB=https://data.ace.uq.edu.au/public/gtdb/data/releases/release232/232.0
    curl -O $GTDB/bac120_metadata_r232.tsv.gz                # 276 MB
 
    python3 gtdb_taxon_reps.py --taxon g__Bifidobacterium \
        --metadata bac120_metadata_r232.tsv.gz \
        --out bifido_reps.tsv --accessions-out bifido_accs.txt
 
    # also pull GTDB's split genera (Bifidobacterium_A, _B, ...)
    python3 gtdb_taxon_reps.py --taxon g__Bifidobacterium --include-split-taxa \
        --metadata bac120_metadata_r232.tsv.gz --out ...
 
    # several taxa; any rank
    python3 gtdb_taxon_reps.py --taxon g__Lacticaseibacillus \
        --taxon g__Lactiplantibacillus --metadata ... --out ...
 
    # scope a taxon before committing to it (writes nothing)
    python3 gtdb_taxon_reps.py --taxon f__Bifidobacteriaceae \
        --metadata bac120_metadata_r232.tsv.gz --survey
 
    # add the ANI circumscription radius (extra 49 MB download)
    curl -O $GTDB/auxillary_files/sp_clusters_r232.tsv
    python3 gtdb_taxon_reps.py --taxon g__Bifidobacterium \
        --metadata bac120_metadata_r232.tsv.gz \
        --sp-clusters sp_clusters_r232.tsv --out ...
"""
import argparse
import csv
import gzip
import re
import sys
from collections import Counter
 
RANKS = {"d": "domain", "p": "phylum", "c": "class", "o": "order",
         "f": "family", "g": "genus", "s": "species"}
SUFFIX = r"(?:_[A-Z]+)?"
csv.field_size_limit(min(sys.maxsize, 2**31 - 1))   # sp_clusters' last column is huge
 
 
def build_pattern(label: str, include_split: bool) -> re.Pattern:
    m = re.match(r"^([dpcofgs])__(.+)$", label.strip())
    if not m:
        sys.exit(
            f"ERROR: --taxon {label!r} is not a GTDB label.\n"
            "  Expected <rank>__<name>, e.g. g__Bifidobacterium, "
            "f__Bifidobacteriaceae, s__Bifidobacterium longum.\n"
            f"  Valid rank prefixes: {', '.join(sorted(RANKS))}")
    rank, name = m.group(1), m.group(2).strip()
    body = r"\ ".join(re.escape(w) + SUFFIX for w in name.split()) \
        if include_split else re.escape(name)
    return re.compile(rf"(?:^|;){rank}__{body}(?:;|$)")
 
 
def _open(path):
    path = str(path)
    return gzip.open(path, "rt", newline="") if path.endswith(".gz") \
        else open(path, "rt", newline="")
 
 
def _col(fieldnames, candidates, required=True, what=""):
    lower = {f.lower().strip(): f for f in fieldnames if f}
    for cand in candidates:
        if cand.lower() in lower:
            return lower[cand.lower()]
    if required:
        sys.exit(
            f"ERROR: could not find the {what or candidates[0]!r} column.\n"
            f"  tried: {candidates}\n"
            f"  file has {len(list(fieldnames))} columns, first 25: "
            f"{list(fieldnames)[:25]}\n"
            "GTDB renames columns between releases -- add the new name to the "
            "candidate list in this script rather than renaming the file.")
    return None
 
 
def strip_prefix(acc: str) -> str:
    """GTDB prefixes accessions RS_ (RefSeq) / GB_ (GenBank); NCBI rejects those."""
    return re.sub(r"^(RS_|GB_)", "", (acc or "").strip())
 
 
def field(tax: str, rank: str) -> str:
    m = re.search(rf"(?:^|;){rank}__([^;]*)", tax or "")
    return m.group(1) if m else ""
 
 
# metadata column -> output column. Values are candidate names, first hit wins.
META_FIELDS = {
    "ncbi_organism_name":   ["ncbi_organism_name"],
    "ncbi_strain":          ["ncbi_strain_identifiers", "ncbi_strain"],
    "ncbi_biosample":       ["ncbi_biosample"],
    "ncbi_genbank_accession": ["ncbi_genbank_assembly_accession"],
    "assembly_level":       ["ncbi_assembly_level"],
    "genome_category":      ["ncbi_genome_category"],
    "type_material":        ["ncbi_type_material_designation"],
    "refseq_category":      ["ncbi_refseq_category"],
    "ncbi_date":            ["ncbi_date", "ncbi_seq_rel_date"],
    "genome_size":          ["genome_size"],
    "contig_count":         ["contig_count"],
    "n50_contigs":          ["n50_contigs", "n50_scaffolds"],
    "gc_percentage":        ["gc_percentage"],
    "coding_density":       ["coding_density"],
    "checkm2_completeness": ["checkm2_completeness"],
    "checkm2_contamination": ["checkm2_contamination"],
    "checkm_completeness":  ["checkm_completeness"],
    "checkm_contamination": ["checkm_contamination"],
    "mimag_high_quality":   ["mimag_high_quality"],
}
 
COLUMNS = (["ncbi_accession", "gtdb_accession", "phylum", "family", "genus",
            "species", "n_clustered_genomes", "ani_radius"]
           + list(META_FIELDS) + ["gtdb_taxonomy"])
 
 
def load_from_metadata(path, patterns):
    """One pass: collect matching representatives, and count cluster members.
 
    Members of a species cluster carry the same gtdb_taxonomy as their
    representative, so counting matching rows by gtdb_genome_representative
    gives exact cluster sizes without holding the whole table."""
    reps, members = [], Counter()
    n_total = n_matched = 0
    with _open(path) as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        if not reader.fieldnames:
            sys.exit(f"ERROR: {path} appears to be empty.")
        fn = reader.fieldnames
        c_acc = _col(fn, ["accession"], what="accession")
        c_tax = _col(fn, ["gtdb_taxonomy"], what="gtdb_taxonomy")
        c_isrep = _col(fn, ["gtdb_representative"], what="gtdb_representative")
        c_repof = _col(fn, ["gtdb_genome_representative"], required=False)
        resolved = {out: _col(fn, cands, required=False)
                    for out, cands in META_FIELDS.items()}
        for miss in [k for k, v in resolved.items() if v is None]:
            print(f"  note: no column for {miss!r} in this release (left blank)")
 
        for r in reader:
            n_total += 1
            tax = r.get(c_tax) or ""
            if not any(p.search(tax) for p in patterns):
                continue
            n_matched += 1
            if c_repof:
                members[(r.get(c_repof) or "").strip()] += 1
            if (r.get(c_isrep) or "").strip().lower() not in ("t", "true", "1"):
                continue
            acc = (r.get(c_acc) or "").strip()
            row = {
                "gtdb_accession": acc,
                "ncbi_accession": strip_prefix(acc),
                "phylum": field(tax, "p"), "family": field(tax, "f"),
                "genus": field(tax, "g"), "species": field(tax, "s"),
                "ani_radius": "", "n_clustered_genomes": "",
                "gtdb_taxonomy": tax,
            }
            row.update({out: ((r.get(c) or "") if c else "")
                        for out, c in resolved.items()})
            reps.append(row)
 
    for row in reps:
        if members:
            row["n_clustered_genomes"] = str(members.get(row["gtdb_accession"], ""))
    return reps, n_total, n_matched
 
 
def add_ani_radius(rows, sp_clusters_path):
    """sp_clusters is the only place the ANI circumscription radius lives."""
    want = {r["gtdb_accession"] for r in rows}
    radii = {}
    with _open(sp_clusters_path) as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        c_rep = _col(reader.fieldnames,
                     ["Representative genome", "representative_genome",
                      "rep_genome", "accession"], what="representative genome")
        c_rad = _col(reader.fieldnames,
                     ["ANI circumscription radius", "ani_radius", "ANI radius"],
                     required=False)
        if c_rad is None:
            print("  note: sp_clusters has no ANI-radius column in this "
                  "release -- left blank")
            return 0
        for r in reader:
            acc = (r.get(c_rep) or "").strip()
            if acc in want:
                radii[acc] = r.get(c_rad) or ""
    for row in rows:
        row["ani_radius"] = radii.get(row["gtdb_accession"], "")
    return len(radii)
 
 
def main():
    p = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--taxon", action="append", required=True, metavar="LABEL",
                   help="GTDB label, e.g. g__Bifidobacterium. Repeatable.")
    p.add_argument("--metadata", required=True,
                   help="bac120_metadata_rNNN.tsv(.gz)")
    p.add_argument("--sp-clusters", default=None,
                   help="optional; adds the ANI circumscription radius")
    p.add_argument("--out", help="output TSV (not needed with --survey)")
    p.add_argument("--accessions-out", default=None,
                   help="plain accession list for "
                        "`datasets download genome accession --inputfile`")
    p.add_argument("--include-split-taxa", action="store_true",
                   help="also match GTDB's suffixed split taxa "
                        "(Bifidobacterium_A, _B, ...). Excluded by default: "
                        "the label you pass is matched exactly.")
    p.add_argument("--survey", action="store_true",
                   help="report the breakdown and exit without writing")
    args = p.parse_args()
 
    if not args.survey and not args.out:
        sys.exit("ERROR: --out is required unless you pass --survey")
 
    patterns = [build_pattern(t, args.include_split_taxa) for t in args.taxon]
    rows, n_total, n_matched = load_from_metadata(args.metadata, patterns)
    rows.sort(key=lambda r: (r["genus"], r["species"]))
 
    print(f"{n_total:,} genomes in {args.metadata}")
    print(f"{n_matched:,} match {args.taxon} "
          f"({'including _A/_B split taxa' if args.include_split_taxa else 'exact label match'})")
    print(f"{len(rows):,} of those are species representatives")
    if not rows:
        sys.exit("No representatives matched. Check the label spelling and "
                 "rank prefix, or --survey the parent rank.")
 
    by_genus = Counter(r["genus"] or "(none)" for r in rows)
    for g, n in sorted(by_genus.items(), key=lambda kv: (-kv[1], kv[0])):
        print(f"    g__{g:<28} {n:>5} species")
    if args.include_split_taxa:
        suffixed = sum(n for g, n in by_genus.items() if re.search(r"_[A-Z]+$", g))
        if suffixed:
            print(f"  {suffixed} species are in GTDB split genera "
                  f"(--include-split-taxa is on; omit it to exclude them).")
 
    mags = [r for r in rows if "derived from metagenome" in
            (r.get("genome_category") or "").lower()]
    if mags:
        print(f"  NOTE: {len(mags)} representative(s) are metagenome-derived "
              f"(MAGs). A MAG makes a weaker mapping reference than an "
              f"isolate -- check these before using the set:")
        for r in mags[:10]:
            print(f"    {r['ncbi_accession']}  {r['species']}")
 
    if args.survey:
        print("\n(--survey: nothing written)")
        return
 
    if args.sp_clusters:
        n = add_ani_radius(rows, args.sp_clusters)
        print(f"  ANI radius added for {n}/{len(rows)} reps")
 
    with open(args.out, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=COLUMNS, delimiter="\t",
                           extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)
    print(f"\n-> {args.out}")
 
    if args.accessions_out:
        with open(args.accessions_out, "w") as fh:
            for r in rows:
                fh.write(r["ncbi_accession"] + "\n")
        print(f"-> {args.accessions_out} ({len(rows)} accessions, "
              f"RS_/GB_ prefixes stripped for NCBI)")
 
 
if __name__ == "__main__":
    main()
