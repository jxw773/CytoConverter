#!/usr/bin/env python3
"""Build the gene coordinate tables CytoConverter uses to decode FISH (ish) probes.

Sources (download into one folder, then pass it as the first argument):
  hgnc_complete_set.txt  https://storage.googleapis.com/public-download-files/hgnc/tsv/tsv/hgnc_complete_set.txt
  refGene.hg38.txt.gz    https://s3.amazonaws.com/igv.org.genomes/hg38/refGene.txt.gz  (UCSC refGene mirror)
  refGene.hg19.txt.gz    https://s3.amazonaws.com/igv.org.genomes/hg19/refGene.txt.gz
  refGene.hg18.txt.gz    https://s3.amazonaws.com/igv.org.genomes/hg18/refGene.txt.gz
  refGene.hg17.txt.gz    optional, https://hgdownload.soe.ucsc.edu/goldenPath/hg17/database/refGene.txt.gz
Other annotations a user can choose (main.R --annotation); each is skipped when its file is missing:
  refseq.hg38.txt.gz     https://s3.amazonaws.com/igv.org.genomes/hg38/ncbiRefSeq.txt.gz  (NCBI RefSeq, October 2023)
  refseq.hg19.txt.gz     https://s3.amazonaws.com/igv.org.genomes/hg19/ncbiRefSeq.txt.gz
  gencode.hg38.gff3.gz   https://s3.amazonaws.com/igv.org.genomes/hg38/gencode.v40.annotation.gff3.gz  (Ensembl 106)
  gencode.hg19.gtf       https://ngi-igenomes.s3.eu-west-1.amazonaws.com/igenomes/Homo_sapiens/Ensembl/GRCh37/Annotation/Genes/genes.gtf
                         (Ensembl 75, the gene set of GENCODE v19)
  knownGene.hg19.txt, kgXref.hg19.txt   UCSC Genes, .../igenomes/Homo_sapiens/UCSC/hg19/Annotation/Genes/ on the same server
  knownGene.hg18.txt, kgXref.hg18.txt   .../igenomes/Homo_sapiens/UCSC/hg18/Annotation/Genes/

Writes into Builds/genes/:
  genes_<build>.txt.gz   refGene: symbol, chr, start, end, strand, band (HGNC), n_transcripts,
                         type (protein_coding or other)
  genes_<build>_<annotation>.txt.gz     the same columns for refseq, gencode and ucsc. gencode and
                         ucsc keep protein-coding genes and genes with an HGNC symbol, which
                         leaves out clone names
  gene_aliases.txt.gz    alias, symbol, kind (approved|previous|alias), band
Coordinates are 0-based starts like UCSC and the cytoBand tables in Builds/.

Usage: python3 tools/build_gene_tables.py <download_dir> [<repo_root>]
"""
import csv, gzip, os, re, sys
from collections import defaultdict

BUILD_FILES = {"GRCh38": "refGene.hg38.txt.gz", "hg19": "refGene.hg19.txt.gz",
               "hg18": "refGene.hg18.txt.gz", "hg17": "refGene.hg17.txt.gz"}
PRIMARY = {"chr%s" % c for c in list(range(1, 23)) + ["X", "Y"]}
CLUSTER_GAP = 2_000_000
LOCI = {"IGH", "IGK", "IGL", "TRA", "TRB", "TRD", "TRG"}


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


def opener(path):
    return gzip.open(path, "rt") if path.endswith(".gz") else open(path)


def read_refgene(path):
    """UCSC genePred with bin (refGene, ncbiRefSeq): name, chrom, start, end, strand, coding"""
    with opener(path) as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) >= 13:
                yield f[12], f[2], int(f[4]), int(f[5]), f[3], int(f[6]) < int(f[7])


def read_gencode(path):
    """transcript lines of a GENCODE GFF3 or an Ensembl GTF"""
    name = re.compile(r'gene_name[ =]"?([^";]+)')
    biotype = re.compile(r'gene_(?:bio)?type[ =]"?([^";]+)')
    with opener(path) as fh:
        for line in fh:
            f = line.split("\t", 8)
            if len(f) == 9 and f[2] == "transcript" and name.search(f[8]):
                chrom = f[0] if f[0].startswith("chr") else "chr" + f[0]
                yield (name.search(f[8]).group(1), chrom, int(f[3]) - 1, int(f[4]), f[6],
                       biotype.search(f[8]).group(1) == "protein_coding")


def read_ucsc(path):
    """UCSC knownGene, with the symbols of the kgXref file beside it"""
    with open(path.replace("knownGene", "kgXref"), encoding="utf-8", errors="replace") as fh:
        symbol = {f[0]: f[4] for f in (line.split("\t") for line in fh) if len(f) > 4 and f[4]}
    with opener(path) as fh:
        for line in fh:
            f = line.split("\t")
            if f[0] in symbol:
                yield symbol[f[0]], f[1], int(f[3]), int(f[4]), f[2], int(f[5]) < int(f[6])


# annotation -> (reader, keep only coding genes and HGNC symbols, {build: file})
ANNOTATIONS = {
    "refseq": (read_refgene, False, {"GRCh38": "refseq.hg38.txt.gz", "hg19": "refseq.hg19.txt.gz"}),
    "gencode": (read_gencode, True, {"GRCh38": "gencode.hg38.gff3.gz", "hg19": "gencode.hg19.gtf"}),
    "ucsc": (read_ucsc, True, {"hg19": "knownGene.hg19.txt", "hg18": "knownGene.hg18.txt"}),
}


def home_chromosomes(location):
    """chromosomes of an HGNC location, e.g. {chrX, chrY} for 'Xp22.33 and Yp11.32'"""
    return {"chr" + c for c in re.findall(r"(?:^|and )(\d{1,2}|X|Y)(?=[pqc ]|$)", location)}


def build_genes(transcripts, approved, prev, alias, band, named_only=False):
    tx = defaultdict(list)  # (symbol, chr) -> [(start, end, strand)]
    coding = set()
    for name, chrom, s, e, strand, codes in transcripts:
        if chrom not in PRIMARY:
            continue
        sym = to_approved(name, approved, prev, alias)
        tx[(sym, chrom)].append((s, e, strand))
        if codes:
            coding.add(sym)
    if named_only:
        tx = {k: v for k, v in tx.items() if k[0] in band or k[0] in coding}
        # Transcripts aligned to a related sequence put a gene on a second
        # chromosome; keep the one HGNC gives. IG and TR loci come from
        # fish_loci_coordinates.txt.
        home = {k[0] for k in tx if k[1] in home_chromosomes(band.get(k[0], ""))}
        tx = {k: v for k, v in tx.items() if k[0] not in LOCI and
              (k[0] not in home or k[1] in home_chromosomes(band[k[0]]))}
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
                     strands.pop() if len(strands) == 1 else ".", band.get(sym, ""), len(best),
                     "protein_coding" if sym in coding else "other"))
    order = {c: i for i, c in enumerate(["chr%s" % c for c in list(range(1, 23)) + ["X", "Y"]])}
    rows.sort(key=lambda r: (order[r[1]], r[2], r[0]))
    return rows


def write_genes(path, rows):
    # no time stamp, so an unchanged table gives an unchanged file
    with open(path, "wb") as raw, gzip.GzipFile(filename="", mode="wb", fileobj=raw, mtime=0) as fh:
        fh.write(b"symbol\tchr\tstart\tend\tstrand\tband\tn_transcripts\ttype\n")
        for r in rows:
            fh.write(("\t".join(map(str, r)) + "\n").encode())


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
        rows = build_genes(read_refgene(p), approved, prev, alias, band)
        write_genes(os.path.join(out, "genes_%s.txt.gz" % build), rows)
        print(build, len(rows), "genes")
    for annotation, (reader, named_only, files) in ANNOTATIONS.items():
        for build, fname in files.items():
            p = os.path.join(src, fname)
            if not os.path.exists(p):
                print("skip %s %s (no %s)" % (build, annotation, fname)); continue
            rows = build_genes(reader(p), approved, prev, alias, band, named_only)
            write_genes(os.path.join(out, "genes_%s_%s.txt.gz" % (build, annotation)), rows)
            print(build, annotation, len(rows), "genes")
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
