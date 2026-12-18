# Fusion validation with Mitelman examples

This folder checks CytoConverter's fusion output (`count_fusions = TRUE`) on
real karyotypes from the Mitelman Database of Chromosome Aberrations and Gene
Fusions in Cancer (Mitelman F, Johansson B, Mertens F, eds.,
https://mitelmandatabase.isb-cgc.org), export of October 2026
(`storage.googleapis.com/mitelman-data-files/prod/mitelman_db.zip`).

Run it from the repository root:

```
Rscript tests/fusion_validation/validate_fusions.R             # all corpora, GRCh38
CC_BUILD=hg19 Rscript tests/fusion_validation/validate_fusions.R
```

Reports go to `results/` (one TSV per corpus and `SUMMARY.md`).

## Corpora

| file | karyotypes | what it covers |
|---|---|---|
| `mitelman_signatures.tsv` | 508 | one or two examples of every structural notation pattern in Mitelman (e.g. `der-t-t/1chr/4bp`, `ider-t`, `dic`, `tas`, `trc`, 3- to 7-way `t`), shortest karyotype first, with RefNo/CaseNo/InvNo |
| `mitelman_gene_fusions.tsv` | 50 | karyotypes Mitelman links to a gene fusion (BCR::ABL1, FIP1L1::PDGFRA, EML4::ALK, KMT2A::MLLT10, CBFB::MYH11, KIAA1549::BRAF ...) across t, inv, del, dup, ins, dic, r and complex der |
| `mitelman_complex.tsv` | 60 | complex cases: der with 3+ rearrangements, multi-way t, x2/+der copies, clones with idem and shorthand t(9;22) references, several i/dic/idic together, der with ins |
| `fish_examples.tsv` | 20 | hand-written ISCN FISH examples. Mitelman does not store FISH (.ish / nuc ish) results or long-form (::) karyotypes, so these are not from the database |

## What is checked

- **rebuild**: every abnormal chromosome in `Derivative_table` has segments
  1..n inside the chromosome, a long form, and one `#tag|chrom_N` label that the
  `Fusion_table` rows point back to.
- **duplicate**: a reference segment appears twice on one chromosome only when
  the abnormality really duplicates it (dup, trp, qdp, i, ider, idic, rec, or two
  homologs of the same chromosome such as t(1;1), tas(21;21)). A repeat of only
  one breakpoint band is reported as a band-convention artefact, not a failure.
- **copy number**: the copy number implied by the rebuilt chromosomes plus whole
  chromosome gains/losses is compared with the gain/loss table, on autosomes, for
  single-clone karyotypes below 58 chromosomes with no unknown material.
- **gene fusion** (gene corpus): a junction joins the chromosomes of the
  abnormality, so the qualitative fusion is extracted.

## Results (GRCh38)

- All 652 clones rebuild. 1,865 abnormal chromosomes and 1,943 junctions are
  extracted; hg19 gives the same results.
- 7 complex karyotypes list a segment twice where the karyotype does not say
  it is duplicated. In all 7 the same partner segment is brought in by more than one
  rearrangement inside one der (e.g. `der(8)t(1;8)(q32;p11)t(1;8)(q32;q22-23)t(1;8)(q32;p11)`
  brings 1q32->qter three times), so the written karyotype itself implies the repeat.
- Gene fusions: 37 of the 41 karyotypes that could be rebuilt have a junction
  between the fusion's chromosomes. The other 4 are fusions inside one band
  (`t(4;4)(p16;p16)` FGFR3::TACC3, `dup(7)(q34q34)` KIAA1549::BRAF ...), which no
  band-level junction can show. 5 were not rebuilt (r(17;22), unbanded ins).
- Abnormalities that are not rebuilt are listed with a reason in
  `Fusion_notes`. They are mostly shorthand without breakpoints (`t(6;8)`,
  `der(1;17)`), uncertain bands (`q13-q21`), rings of two chromosomes, and
  karyotype strings that Mitelman truncates.

## Where the gain/loss table disagrees

75 clones have a copy-number mismatch. In the cases below the rebuilt
chromosomes follow ISCN and the gain/loss engine looks wrong. These are not fixed
here; they are in the gain/loss engine (`colparser.R` / `gainloss()`).

| karyotype | rebuilt chromosomes say | gain/loss table says |
|---|---|---|
| `46,XY,ider(7)(q10)del(7)(q22)` | 7q10->q22 +1, 7q22->qter -1 | 7q22->qter -2 (deletion counted twice), no gain |
| `47,XX,+der(1;9)(q10;p10)` | 1q +1, 9p +1 (extra chromosome) | also 1p -1 and 9q -1, as if it replaced a 1 and a 9 |
| `46,XX,der(1)del(1)(q21q23)dup(1)(q25q44)` | 1q21->q23 -1, 1q25->q44 +1 | also 1pter->q21 -1 |
| `46,XX,der(6)inv(6)(p24q24)del(6)(q15q24)` | 6q15->q24 -1 | also 6p25 and 6q25->qter -1 |
| `46,XY,ider(21)(q10)dup(21)(q22)` | 21q22 +3 (two arms, two copies each) | 21q22 +1 |
| `46,XX,t(15;17)(q24;q22),der(16)t(15;16)(q24;q22)t(15;17)` | chr15 balanced | whole chr15 +1 |
| `45,XX,der(7;9)(q10;q10)t(9;22)(q34;q11)` | 9p -1, 9q34->qter -1 | no change on chr9 |

Two disagreements are conventions rather than bugs, for you to decide:

- `dup(1)(q12)` with one band: the paths duplicate band q12 only; the gain/loss
  table duplicates q12->qter.
- `dic(1;10)(q10;q24)`: the paths keep the named arm for p10/q10 (1q), as in
  der(1;7)(q10;p10); the gain/loss table keeps 1p.

The full list with coordinates is in the `detail` column of the reports.
