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

## Agreement with the gain/loss table

No checked clone disagrees. For derivatives with more than one step the gains and losses are taken from the
rebuilt chromosomes, so for those clones this check cannot find an error in the rebuild itself; the expected
rows in `tests/regression/gain_loss.tsv` were read from the karyotypes instead.

How the notation is read where it leaves a choice:

- **Breakpoints given once.** `der(17)t(15;17)` without breakpoints is the partner chromosome of the t(15;17)
  written anywhere in the same sample, also as `t(17;15)`. In
  `der(15)t(15;17)(q22;q21),der(17)t(15;17)del(17)(q21)` the deletion takes away chromosome 17 only: the der(17)
  keeps 15q22->qter. A second `der(1)t(1;1)` without breakpoints is the other homolog.
- **`dup(1)(q12)`** gains band 1q12 only. ISCN 2024 writes a duplication within one band as `dup(18)(q23q23)`.
- **`dic(1;10)(q10;q24)`** keeps 1pter->1q10: a dicentric keeps the centromere side of each break (ISCN 2024
  5.5.4). ISCN has no example of a dic with q10 on one side only. With p10/q10 on both chromosomes the named arms
  are kept, as in whole-arm translocations.
- **A break next to an inversion** at the same band is on the side that still runs to the telomere, as in
  `der(7)inv(7)(p13q22)del(7)(q22)` (ISCN 2024 5.7).
- **`del()` after `dup()` or `i()`** removes one copy, as in `der(8;8)(q10;q10)del(8)(q22)` (ISCN 2024 5.5.3).
- **Unclear derivatives** give no gains or losses for the chromosomes they name, and the clone is "partly read":
  bands that do not exist, an insertion into a part already removed, one break joined to two places, an
  isochromosome made after two chromosomes were joined, and a translocation at the band where an idic joins.
