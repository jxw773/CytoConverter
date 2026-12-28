#!/usr/bin/env python3
"""Build the lookup of gene fusions by breakpoint that modules/genefusions.R uses.

Source: the public export of the Mitelman Database of Chromosome Aberrations and
Gene Fusions in Cancer (Mitelman F, Johansson B, Mertens F, eds.,
https://mitelmandatabase.isb-cgc.org), unzipped into one folder:
  https://storage.googleapis.com/mitelman-data-files/prod/mitelman_db.zip
Files read: MBCA.TXT.DATA (gene fusions with their karyotype change) and
KODER.TXT.DATA (diagnosis names).

Only records with one gene fusion and one chromosome change are used, so the
fusion belongs to that change. Reciprocal fusions (BCR::ABL1 and ABL1::BCR)
count together, under the order published more often. A row is kept when at
least MIN_REPORTS publications have it.

Writes Builds/genes/fusion_breakpoints.txt (tab-separated):
  fusion     5' gene::3' gene
  event      t, inv, del, dup, ins ...
  band_a     first breakpoint, band without sub-band (9q34)
  band_b     second breakpoint
  reports    number of publications
  diagnoses  up to three diagnoses, most published first
  source     mitelman, or historic for the older spellings in HISTORIC

Usage: python3 tools/build_fusion_table.py <mitelman_dir> [<repo_root>]
"""
import csv
import os
import re
import sys
from collections import Counter, defaultdict

MIN_REPORTS = 3

# Mitelman files a gene fusion under the bands of its genes. Older karyotypes
# often name a neighbouring band. Each entry gives such a spelling the reports
# of the same fusion under its current bands.
HISTORIC = [
    ("PML::RARA", "t", "15q22", "17q11"),
    ("PML::RARA", "t", "15q22", "17q12"),
    ("PML::RARA", "t", "15q22", "17q21"),
    ("PML::RARA", "t", "15q24", "17q12"),
    ("KMT2A::MLLT3", "t", "9p22", "11q23"),
    ("DEK::NUP214", "t", "6p23", "9q34"),
    ("IGK::MYC", "t", "2p12", "8q24"),
    ("BIRC3::MALT1", "t", "11q21", "18q21"),
    ("PICALM::MLLT10", "t", "10p13", "11q14"),
    ("PICALM::MLLT10", "t", "10p13", "11q21"),
    ("ETV6::PDGFRB", "t", "5q33", "12p13"),
    ("CTNNB1::PLAG1", "t", "3p21", "8q12"),
    ("GATA2::MECOM", "inv", "3q21", "3q26"),
    ("GATA2::MECOM", "t", "3q21", "3q26"),
]


def read(path):
    with open(path, newline="", encoding="utf-8", errors="replace") as fh:
        yield from csv.DictReader(fh, delimiter="\t", quoting=csv.QUOTE_NONE)


def value(row, short, long):
    return (row[short] or "").strip() or (row[long] or "").strip()


def breakpoints(change):
    """event and the two bands of a change with exactly two breakpoints, else None"""
    m = re.fullmatch(r"\+?(t|inv|del|dup|ins|dic|r)\(([0-9XY]+)(?:;([0-9XY]+))?\)\(([^()]*)\)", change)
    if not m:
        return None
    event, a, b, bands = m.groups()
    found = re.findall(r"[pq]\d{2}", bands)
    if len(found) != 2 or re.sub(r"[pq]\d+(\.\d+)?|;", "", bands):
        return None
    if b and ";" not in bands:
        return None
    pair = sorted([a + found[0], (b or a) + found[1]], key=band_key)
    return event, pair[0], pair[1]


def band_key(band):
    chrom, arm, number = re.fullmatch(r"([0-9XY]+)([pq])(\d+)", band).groups()
    return ({"X": 23, "Y": 24}.get(chrom) or int(chrom), arm, int(number))


def main():
    src = sys.argv[1]
    root = sys.argv[2] if len(sys.argv) > 2 else "."
    diagnosis = {r["Kod"].strip(): r["Benamning"].strip()
                 for r in read(os.path.join(src, "KODER.TXT.DATA")) if r["KodTyp"] == "MORPH"}
    refs = defaultdict(set)        # (gene pair, event, bands) -> publications
    order = defaultdict(set)       # (gene pair, 5' gene) -> publications
    seen_in = defaultdict(lambda: defaultdict(set))
    for r in read(os.path.join(src, "MBCA.TXT.DATA")):
        if r["MolClin"] != "M":
            continue
        genes = [g for g in value(r, "GeneShort", "GeneLong").split(",") if "::" in g]
        pairs = {tuple(sorted(g.split("::"))) for g in genes}
        where = breakpoints(value(r, "KaryShort", "KaryLong"))
        if len(pairs) != 1 or where is None:
            continue
        pair = pairs.pop()
        if len(pair) != 2:
            continue
        for g in genes:
            order[pair, g.split("::")[0]].add(r["RefNo"])
        refs[pair, where].add(r["RefNo"])
        name = diagnosis.get(r["Morph"].strip())
        if name:
            seen_in[pair, where][name].add(r["RefNo"])

    def fusion_name(pair):
        first, second = sorted(pair, key=lambda g: (-len(order[pair, g]), g))
        return first + "::" + second

    def diagnoses(key):
        d = sorted(seen_in[key].items(), key=lambda x: (-len(x[1]), x[0]))
        return "; ".join(n for n, _ in d[:3])

    rows = [(fusion_name(p), w[0], w[1], w[2], len(v), diagnoses((p, w)), "mitelman")
            for (p, w), v in refs.items() if len(v) >= MIN_REPORTS]
    for fusion, event, a, b in HISTORIC:
        pair = tuple(sorted(fusion.split("::")))
        known = [(len(v), k) for k, v in refs.items() if k[0] == pair]
        if not known:
            sys.exit("no published record of " + fusion)
        n = len(set().union(*(refs[k] for _, k in known)))
        rows = [r for r in rows if r[1:4] != (event, a, b) or set(r[0].split("::")) != set(pair)]
        rows.append((fusion, event, a, b, n, diagnoses(max(known)[1]), "historic"))
    rows.sort(key=lambda r: (band_key(r[2]), band_key(r[3]), -r[4], r[0], r[1]))
    out = os.path.join(root, "Builds", "genes", "fusion_breakpoints.txt")
    with open(out, "w", encoding="utf-8", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n", quoting=csv.QUOTE_NONE, quotechar=None)
        w.writerow(["fusion", "event", "band_a", "band_b", "reports", "diagnoses", "source"])
        w.writerows(rows)
    print(len(rows), "rows,", len({r[0] for r in rows}), "fusions ->", out, Counter(r[1] for r in rows))


if __name__ == "__main__":
    main()
