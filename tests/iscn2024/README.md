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

CytoConverter results (mixed methods and segments on "auto", FISH decoder
installed, sex taken from the karyotype's last cell line or from X/Y copy
numbers), counted as examples that give gain/loss rows:

| technology | converted | of |
|---|---|---|
| karyotype | 394 | 553 |
| ish (FISH) | 115 | 180 |
| microarray | 108 | 156 |
| ogm | 63 | 96 |
| rsa | 33 | 83 |
| sequencing | 48 | 71 |

Most of the rest are normal or balanced results, which give no rows. 162 give no
rows with a warning (`?`, `~` and `or` uncertainty, markers, copy-neutral `hmz`,
methylation). 19 fail: `rec(...)` recombinants, `t(1;1)` between homologues,
breakpoint-less repeats such as `der(5)t(2;5)dmat`, and detailed-system `ogm`
or `seq` strings, plus one notation the book abbreviates with "…". The `guess_mode_*` columns rerun everything with guess,
guess_q, guess_by_first_val and allow_Shorthand on. That converts 15 more of the
`?` cases but turns 14 others into errors, so it isn't a better default.

A microarray male result such as `arr (X,Y)x1` gives no rows: the sex is read
from the karyotype's last cell line, or from the result's own X/Y copy numbers
when there is no karyotype. Copy-number ranges (`x2~4`) give one gain or loss
with a note, and `rsa` structural results (`rsa (21)x1,i(21)(q10)x1`) are run
as karyotype segments.
