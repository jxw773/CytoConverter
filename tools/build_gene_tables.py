#!/usr/bin/env python3
"""Build the gene coordinate tables CytoConverter uses to decode FISH (ish) probes.

Sources (download into one folder, then pass it as the first argument):
  hgnc_complete_set.txt  https://storage.googleapis.com/public-download-files/hgnc/tsv/tsv/hgnc_complete_set.txt
  refGene.hg38.txt.gz    https://s3.amazonaws.com/igv.org.genomes/hg38/refGene.txt.gz  (UCSC refGene mirror)
  refGene.hg19.txt.gz    https://s3.amazonaws.com/igv.org.genomes/hg19/refGene.txt.gz
  refGene.hg18.txt.gz    https://s3.amazonaws.com/igv.org.genomes/hg18/refGene.txt.gz
  refGene.hg17.txt.gz    optional, https://hgdownload.soe.ucsc.edu/goldenPath/hg17/database/refGene.txt.gz

Writes into Builds/genes/:
  genes_<build>.txt.gz   symbol, chr, start, end, strand, band (HGNC), n_transcripts
  gene_aliases.txt.gz    alias, symbol, kind (approved|previous|alias), band
Coordinates are 0-based starts like UCSC and the cytoBand tables in Builds/.

Usage: python3 tools/build_gene_tables.py <download_dir> [<repo_root>]
"""
import csv, gzip, os, sys
from collections import defaultdict

BUILD_FILES = {"GRCh38": "refGene.hg38.txt.gz", "hg19": "refGene.hg19.txt.gz",
               "hg18": "refGene.hg18.txt.gz", "hg17": "refGene.hg17.txt.gz"}
PRIMARY = {"chr%s" % c for c in list(range(1, 23)) + ["X", "Y"]}
CLUSTER_GAP = 2_000_000


def load_hgnc(path):
    approved, prev, alias, band = {}, defaultdict(set), defaultdict(set), {}
    with open(path, newline="", encoding="utf-8") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            if row["status"] != "Approved":
                continue
            sym = row["symbol"]
            approved[sym.upper()] = sym
            band[sym] = row["location"]
            for p in filter(None, row["prev_symbol"].split("|")):
                prev[p.upper()].add(sym)
            for a in filter(None, row["alias_symbol"].split("|")):
                alias[a.upper()].add(sym)
    return approved, prev, alias, band


def to_approved(name, approved, prev, alias):
    u = name.upper()
    if u in approved:
        return approved[u]
    if len(prev.get(u, ())) == 1:
        return next(iter(prev[u]))
    if len(alias.get(u, ())) == 1:
        return next(iter(alias[u]))
    return name


def build_genes(path, approved, prev, alias, band):
    tx = defaultdict(list)  # (symbol, chr) -> [(start, end, strand)]
    with gzip.open(path, "rt") as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) < 13:
                continue
            chrom, strand, s, e, name = f[2], f[3], int(f[4]), int(f[5]), f[12]
            if chrom not in PRIMARY:
                continue
            tx[(to_approved(name, approved, prev, alias), chrom)].append((s, e, strand))
    rows = []
    for (sym, chrom), spans in tx.items():
        spans.sort()
        clusters, cur = [], [spans[0]]
        for sp in spans[1:]:
            if sp[0] - max(x[1] for x in cur) > CLUSTER_GAP:
                clusters.append(cur); cur = [sp]
            else:
                cur.append(sp)
        clusters.append(cur)
        best = max(clusters, key=len)  # keep the locus with the most transcripts
        strands = {x[2] for x in best}
        rows.append((sym, chrom, min(x[0] for x in best), max(x[1] for x in best),
                     strands.pop() if len(strands) == 1 else ".", band.get(sym, ""), len(best)))
    order = {c: i for i, c in enumerate(["chr%s" % c for c in list(range(1, 23)) + ["X", "Y"]])}
    rows.sort(key=lambda r: (order[r[1]], r[2], r[0]))
    return rows


def main():
    src = sys.argv[1]
    root = sys.argv[2] if len(sys.argv) > 2 else os.path.join(os.path.dirname(__file__), "..")
    out = os.path.join(root, "Builds", "genes")
    os.makedirs(out, exist_ok=True)
    approved, prev, alias, band = load_hgnc(os.path.join(src, "hgnc_complete_set.txt"))
    for build, fname in BUILD_FILES.items():
        p = os.path.join(src, fname)
        if not os.path.exists(p):
            print("skip %s (no %s)" % (build, fname)); continue
        rows = build_genes(p, approved, prev, alias, band)
        with gzip.open(os.path.join(out, "genes_%s.txt.gz" % build), "wt", newline="") as fh:
            fh.write("symbol\tchr\tstart\tend\tstrand\tband\tn_transcripts\n")
            for r in rows:
                fh.write("\t".join(map(str, r)) + "\n")
        print(build, len(rows), "genes")
    with gzip.open(os.path.join(out, "gene_aliases.txt.gz"), "wt", newline="") as fh:
        fh.write("alias\tsymbol\tkind\tband\n")
        for u, sym in sorted(approved.items()):
            fh.write("%s\t%s\tapproved\t%s\n" % (sym, sym, band[sym]))
        for kind, d in (("previous", prev), ("alias", alias)):
            for a, syms in sorted(d.items()):
                for sym in sorted(syms):
                    fh.write("%s\t%s\t%s\t%s\n" % (a, sym, kind, band[sym]))
    print("aliases written")


if __name__ == "__main__":
    main()
