# ISCN 2024 examples

Every example from *ISCN 2024: An International System for Human Cytogenomic
Nomenclature* (Cytogenet Genome Res 2024;164 suppl 1), with how CytoConverter
handles the karyotype-style ones.

- `iscn2024_notations.tsv`: 1,139 examples (927 numbered i, ii, iii... and 212
  written inline in rule text). Columns: chapter, section, rule letter,
  example numeral, technology (karyotype, ish, microarray, ogm, rsa,
  sequencing), the notation as printed and an ASCII form (`x`, `->`, `-`),
  then the CytoConverter result for the 661 that start with a chromosome
  count. The book's explanation text is not included here.
- `ISCN2024_rules_summary.md`: the rules restated for parsing, plus the
  gaps found in CytoConverter.
- `extract_iscn_examples.py`: rebuilds the table from the PDF
  (`pdftotext -layout iscn.pdf iscn.txt; python3 extract_iscn_examples.py iscn.txt out.tsv`).
- `run_cytoconverter.R`: runs a two-column (id, karyotype) file through
  CytoConverter one sample at a time and records status, gain/loss rows and
  rebuilt derivatives.

CytoConverter results: 450 converted, 84 converted with a warning, 112 skipped
by design (`?`, `~`, `or`, markers, ish-only changes), 15 errors (`rec`,
`t(1;1)` between homologues, breakpoint-less repeats, `der(5;7)` with extra
translocations).
