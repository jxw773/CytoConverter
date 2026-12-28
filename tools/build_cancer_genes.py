#!/usr/bin/env python3
"""Build the cancer gene list that modules/genefusions.R uses, from public sources.

Download into one folder, then pass it as the first argument:
  uniprot.nt.gz   reviewed animal proteins, UniProt release 2026_04 (CC BY 4.0, https://www.uniprot.org):
      https://aws-open-data-uniprot-rdf.s3.eu-west-3.amazonaws.com/2026-04/uniprot/uniprotkb_reviewed_eukaryota_opisthokonta_metazoa_33208_0.nt.gz
  oncogenic_sig_patwhays.tsv   extdata/ of the Bioconductor package maftools 2.26.0 (MIT)
  cancer-driver-genes.csv      data/ of the Python package oncoref 1.67.38 (Apache 2.0, bioconda)
  civic_FeatureSummaries.tsv, civic_ClinicalEvidenceSummaries.tsv   CIViC, 1 October 2026 (CC0, https://civicdb.org):
      https://civic-aws-opendata.s3.us-west-2.amazonaws.com/ClinicalEvidenceSummaries/date=01-Oct-2026/ClinicalEvidenceSummaries.tsv
      (FeatureSummaries likewise)

Sources and what each gives:
  uniprot   role: keywords Proto-oncogene (KW-0656) and Tumor suppressor (KW-0043) of human proteins
  tcga      role: oncogenes and tumour suppressors of the TCGA oncogenic signalling pathways
            (Sanchez-Vega F et al., Cell 2018;173:321-337)
  drivers   role: TCGA driver genes (Bailey MH et al., Cell 2018;173:371-385); a "possible" role counts when no
            cancer type has a definite one
  civic     membership: genes with accepted diagnostic, predisposing, oncogenic or functional evidence, or
            with any accepted evidence for a somatic mutation, amplification or loss of the gene
  mitelman  membership: UniProt "Chromosomal rearrangement" proteins (KW-0160) in a fusion of
            Builds/genes/fusion_breakpoints.txt with 5 or more publications

Writes Builds/genes/cancer_genes.txt: symbol, role, sources. The role is oncogene, tsg, or both when the sources
name both; fusion when only the mitelman rule gives the gene; otherwise empty (no source gives a role).

Usage: python3 tools/build_cancer_genes.py <download_dir> [<repo_root>]
"""
import csv
import gzip
import os
import re
import sys
from collections import Counter, defaultdict

KEYWORDS = {"656": "oncogene", "43": "tsg", "160": "rearranged"}
EVIDENCE = {"Diagnostic", "Predisposing", "Oncogenic", "Functional"}
# "BRAF V600E", "ERBB2 Amplification" ... in a CIViC molecular profile
ALTERED = re.compile(r"(?:^|AND |OR |\()\s*([A-Za-z0-9-]+) (?:Mutation|Amplification|Loss|Deletion|[A-Z]\d+[A-Z*]?)\b")
MIN_REPORTS = 5


def uniprot(path):
    """human gene symbol -> keywords"""
    keywords, gene, symbol, human = defaultdict(set), {}, {}, set()
    subject = "<http://purl.uniprot.org/uniprot/"
    with gzip.open(path, "rt", encoding="utf-8") as fh:
        for line in fh:
            if not line.startswith(subject) or line.startswith("#", len(subject)):
                continue
            s, p, o = line.rstrip(" .\n").split(" ", 2)
            s = s[len(subject):-1]
            if p.endswith("core/organism>"):
                if o.endswith("/taxonomy/9606>"):
                    human.add(s)
            elif p.endswith("core/classifiedWith>"):
                k = re.search(r"/keywords/(\d+)>$", o)
                if k and k.group(1) in KEYWORDS:
                    keywords[s].add(KEYWORDS[k.group(1)])
            elif p.endswith("core/encodedBy>"):
                gene.setdefault(s, o[len(subject):-1])
            elif p.endswith("core#prefLabel>") and "#gene" in s:
                symbol[s] = o.strip('"')
    return {symbol[gene[a]]: k for a, k in keywords.items() if a in human and gene.get(a) in symbol}


def read(path, delimiter="\t"):
    with (gzip.open(path, "rt") if path.endswith(".gz") else open(path, encoding="utf-8")) as fh:
        yield from csv.DictReader(fh, delimiter=delimiter)


def main():
    src = sys.argv[1]
    root = sys.argv[2] if len(sys.argv) > 2 else "."
    genes = os.path.join(root, "Builds", "genes")
    # current HGNC symbols, from the alias table
    current = {}
    for kind in ("alias", "previous", "approved"):   # approved symbols win
        for r in read(os.path.join(genes, "gene_aliases.txt.gz")):
            if r["kind"] == kind:
                current[r["alias"].upper()] = r["symbol"]
    known = {r["symbol"] for r in read(os.path.join(genes, "genes_GRCh38.txt.gz"))}

    roles, sources = defaultdict(set), defaultdict(set)

    def add(name, source, role=None):
        sym = current.get(name.upper(), name)
        if sym in known:
            sources[sym].add(source)
            if role:
                roles[sym].add(role)

    fused = {current.get(g.upper(), g) for r in read(os.path.join(genes, "fusion_breakpoints.txt"))
             if int(r["reports"]) >= MIN_REPORTS for g in r["fusion"].split("::")}
    for name, keys in uniprot(os.path.join(src, "uniprot.nt.gz")).items():
        for role in keys & {"oncogene", "tsg"}:
            add(name, "uniprot", role)
        if "rearranged" in keys and current.get(name.upper(), name) in fused:
            add(name, "mitelman")
    for r in read(os.path.join(src, "oncogenic_sig_patwhays.tsv")):
        for part in (r["OG_TSG"] or "").split("_"):
            if part in ("OG", "TSG"):
                add(r["Gene"], "tcga", {"OG": "oncogene", "TSG": "tsg"}[part])
    called = defaultdict(set)
    for r in read(os.path.join(src, "cancer-driver-genes.csv"), ","):
        called[r["Symbol"]].add(r["Function"])
    for name, calls in called.items():
        definite = calls & {"oncogene", "tsg"}
        for call in definite or {c.replace("possible ", "") for c in calls}:
            add(name, "drivers", call or None)
    civic = {r["name"] for r in read(os.path.join(src, "civic_FeatureSummaries.tsv")) if r["feature_type"] == "Gene"}
    for r in read(os.path.join(src, "civic_ClinicalEvidenceSummaries.tsv")):
        if r["evidence_status"] != "accepted":
            continue
        if r["variant_origin"] == "Somatic":
            for token in ALTERED.findall(r["molecular_profile"]):
                if token in civic:
                    add(token, "civic")
        if r["evidence_type"] in EVIDENCE:
            for token in re.findall(r"[A-Za-z0-9-]+", r["molecular_profile"]):
                if token in civic:
                    add(token, "civic")

    def role(sym):
        if roles[sym]:
            return "both" if len(roles[sym]) == 2 else next(iter(roles[sym]))
        return "fusion" if sources[sym] == {"mitelman"} else ""

    out = os.path.join(genes, "cancer_genes.txt")
    with open(out, "w", newline="") as fh:
        fh.write("symbol\trole\tsources\n")
        for sym in sorted(sources):
            fh.write("%s\t%s\t%s\n" % (sym, role(sym), ",".join(sorted(sources[sym]))))
    print(len(sources), "genes ->", out, dict(Counter(role(s) or "no role" for s in sources)),
          dict(Counter(x for s in sources.values() for x in s)))


if __name__ == "__main__":
    main()
