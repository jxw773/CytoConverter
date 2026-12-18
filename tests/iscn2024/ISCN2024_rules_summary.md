# ISCN 2024: rules summary for CytoConverter

A condensed restatement, in my own words, of the ISCN 2024 rules (Cytogenet Genome Res 2024;164 suppl 1), organized for parsing and rebuilding karyotypes. Section numbers point to the book. The examples themselves are in `iscn2024_examples.tsv`.

## 1. Reading a karyotype string (Ch. 4, 5)

- **Order:** chromosome count, comma, sex chromosomes, comma, abnormalities. There are no spaces around commas. Example: `46,XX,del(5)(q13q33)`.
- **Abnormality order:** sex chromosomes first (X before Y), then autosomes in numerical order. Within one chromosome, numerical changes come before structural ones and gains before losses. Constitutional (`c`) changes come before acquired ones. Several structural changes of homologues go alphabetically by abbreviation. Several changes on the same homologue go pter→qter.
- **Unknown pieces go last**, in this order: `der(?)`, then unidentified rings `r`, then markers `mar`, then double minutes `dmin`. Double minutes are not counted in the chromosome number and take no `+`.
- **Normal sex chromosome first:** when an X is abnormal in a male, Y is written first (`46,Y,del(X)(p21p11.4)`).
- **+/−:** these are used for autosomal aneuploidy, and for acquired sex-chromosome aneuploidy in neoplasia. They are never used for constitutional sex-chromosome changes, which are written as the sex complement (`47,XXY`). Arm notation such as `5q-` or `del(5q)` is not valid ISCN.
- **`c`** marks a constitutional change inside a neoplastic karyotype (`+21c`, `XXYc`). **`inh`/`mat`/`pat`** mean inherited, and **`dmat`/`dpat`/`dinh`** mean a derivative of a parent's balanced rearrangement. **`dn`** means de novo.
- **Uncertainty:** `?` marks an uncertain chromosome, band or abnormality (`+?8`, `del(1)(q?23)`, `der(?)`). `~` marks a range of bands or counts (`q21~24`, `45~48`). ` or ` (with spaces) gives alternatives. 300-band hyphenated bands look like `20q11.2-13.1`.
- **Breakpoints:** the band where the break happened. A break on a band boundary goes to the band farther from the centromere. A region alone (`1p3`) or a band without its sub-band is allowed.
- **Multi-chromosome rearrangements:** chromosomes and breakpoints are separated by `;`, and listed with sex chromosomes or the lowest autosome first. **Exception:** `ins` lists the recipient first.
- **Replaced normals are not written as missing.** This covers `dic`, and `der` from whole-arm translocations, which replace both normal partners. So `45,XX,dic(...)` implies the loss of nothing else.
- **`×n`** means copies of a *rearranged* chromosome only (`+der(22)t(9;22)×2`, `mar1×2`). It is never used for normal chromosomes, except in rsa targeted analysis. `5mar` means 5 different markers and `5r` means 5 different rings.
- **Breakpoints are given once.** After the first mention, the same rearrangement can appear without them (`der(22)t(9;22)`, `der(5)t(2;5)dmat`).

## 2. Short versus detailed system (5.4.2)

- **Short:** `del(5)(q13q33)`, with no arrows.
- **Detailed:** the band composition from pter to qter, written `:` for a break and `::` for break and reunion, `→` for "to", `pter`/`qter`/`cen` for ends and centromere. Example: `46,XX,del(5)(pter→q13::q33→qter)`. A der is written in the orientation of the chromosome that gives the centromere, starting from the end that replaces the short arm.
- The two systems can be mixed within one karyotype, but not within one chromosome.

## 3. Structural abnormality rules (5.5)

| Abbr. | Rule that affects coordinates |
|---|---|
| `add` | Unknown material **replaces** the terminal segment beyond the break. If both arms are affected, or it is combined with other changes, `der` is used instead. Never used for insertions: those are `ins(5;?)`. |
| `del` | One break means terminal and two breaks mean interstitial, listed pter→qter. Both breaks can be in one band (`q13q13`). Several deletions on one chromosome use `der`. |
| `der` | Named after the chromosome with the **centromere**. Its aberrations are listed pter→qter with no commas. `der(1;7)(q10;p10)` is a whole-arm der that replaces both normals. `der(?)` means the centromere is unknown. `ider` is an isochromosome of a derivative arm (p10/q10). |
| `dic` | Replaces **two** normals (count 45). The two breakpoints are listed in chromosome order. If there is no short arm, the description starts from the lowest chromosome. `psu dic` writes the active centromere first. Complex dicentrics are written as `der(1;9)...`, and `der dic` is never used. |
| `idic` | One break, mirror reunion. Replaces one normal. |
| `dup` / `trp` / `qdp` | A tandem gain in place. In the short form, orientation comes from the band order (`dup(1)(q32q21)` is inverted). Gains elsewhere in the genome are written as `der` or `ins`. |
| `ins` | **Recipient first**, then donor. Band order gives the orientation of the inserted piece. Within a chromosome, the insertion site comes first. Complex 3-way insertions follow the 3-break translocation rule. |
| `inv` | A paracentric or pericentric inversion is apparent from the bands. The breakpoint nearer pter is listed first, with no semicolon. |
| `i` | Breakpoints are p10 or q10 (centromere). The named arm is duplicated and the other is lost. It is `der` if the arms are not proven identical. |
| `mar` | Always `+mar`. Placed after `der(?)` and `r` and before `dmin`. Its size is never described. Anything identifiable makes it a `der`. |
| `neo` | Neocentromere. Can be written as `der` or `neo` (`+der(3)(:q28→neo→qter)`). |
| `r` | `r(7)(p22q36)` keeps p22→q36 and loses the ends. A ring with an unknown origin is `+r` at the end. Multi-chromosome monocentric rings are `der(1)r(1;3)(...)`. Dicentric rings are `dic r(...)` and tricentric rings `trc r(...)`. |
| `rec` | **Recombinant**: meiotic crossing-over in a carrier of an inversion or insertion, with a `dup` stated and a deletion implied. Constitutional only. Written `rec(2)dup(2p)inv(2)(p21q31)dmat`. |
| `t` | Lowest chromosome first. In a 3-break translocation, the second chromosome **receives** the first one's distal piece, and the last chromosome gives its piece to the first. More breaks follow the same cycle. Whole-arm translocations use p10/q10, with the lower chromosome at p10. `rob` is allowed for constitutional acrocentrics, but `der` is preferred. A `rob` proven dicentric is `dic` with p11.2/q11.2. |
| `tas`, `fis`, `fra`, `hsr`, `trc` | `tas` is counted as separate chromosomes. `hsr` with a deletion is assigned to the band nearest the telomere. `trc` replaces three normals (count 44). |

## 4. Clones, mosaicism and neoplasia (4.5, Ch. 6)

- Cell lines are separated by `/`, and the counts go in `[ ]` after each line. `cp` means composite (`[cp6]`). `//` separates recipient and donor in a stem cell transplant chimera, with the recipient first.
- **Ordering:** constitutional lines go largest first. The normal line is always last, and a constitutional-only line counts as the "normal" one for that person. Related neoplastic clones go in increasing complexity, and unrelated clones by size. Ties are broken by: lower chromosome, then gain before loss before structural, then alphabetical, then pter→qter.
- **Clonality:** a gain or structural change must be seen in at least 2 metaphases, and a loss in at least 3. A single cell counts if it is confirmed by another method or seen in an earlier study.
- **`idem`** repeats the first clone's sex chromosomes and abnormalities. Each subclone gives its own count and only its extra changes. **`sl`/`sdl`** mean stemline and sideline, numbered `sdl1`, `sdl2`. Never mix idem and sl. `idemx2` or `slx2` means a doubled clone.
- **`inc`** marks an incomplete karyotype and goes last after a comma. The ploidy level goes in `< >` after the count: `58<2n>,XX,...`. In males with an odd ploidy, sex chromosomes are relative to X (n), XXY (3n) or XXXYY (5n).
- A composite karyotype can list a gain and a loss of the same chromosome, and its count can disagree with the sum of its changes.

## 5. Multiple techniques (4.6, 4.7)

- The karyotype comes first, and each further technique is separated by `.`: `46,XX,t(9;22)(q34;q11.2)[20].nuc ish(ABL1,BCR)x3(ABL1 con BCR)x2[180/200]`. A cryptic change seen only by FISH or array is not written into the banded karyotype.
- **Karyotype format** (bands: karyotype, ish, ogm, rsa, seq) versus **microarray format** (nucleotides plus copy number: arr, ogm, rsa, seq). In microarray format a single-band interstitial change gives the band once (`12q22`), while karyotype format gives it twice (`q22q22`).
- Nucleotide positions require a build (`arr[GRCh38]`). Ranges use `_` and uncertain coordinates use `~`. Commas inside numbers are optional, but are not used in the extended system.

## 6. In situ hybridization (Ch. 7)

- **Metaphase:** `ish` followed by the abnormality, then the chromosomes and breakpoints, then the probes with `+`/`-` (`ish del(22)(q11.2q11.2)(HIRA-)`). Probes are ordered by chromosome, then pter→qter. Probes on different derivatives are separated by `;`. Tandem copies are `++`.
- **Interphase:** `nuc ish` followed by `(probes)xN` when every probe has the same count, or `(P1xN,P2xM)` when counts differ. A second set of parentheses gives the arrangement: `con` (connected/fused) or `sep` (separated). Abnormal nuclei are written over the total, as in `[77/100]`. 5′/3′ break-apart probes are written as `3′BCL6`. `amp` means too many signals to count, and `>` gives a minimum.
- Fusion genes are **not** written with `::` in ish ISCN, only in the report text. Probe cocktails use `/`. Probe names are gene symbols, D-numbers or BAC clones.

## 7. Microarray, genome mapping, RSA, sequencing (Ch. 8–11)

- **arr:** `arr[GRCh38] 1p36.33p36.31(632,287_5,983,870)x1`. Normal results are `arr (X,1-22)x2`. `hmz`/`htz` mean homozygous/heterozygous and `umat`/`upat` mean uniparental disomy. A mosaic fraction goes in `[0.3]`. `cx`, `cth` and `chp` mark complex rearrangements. Polar body results use `cht` chromatids, and shallow sequencing uses `sseq`.
- **ogm:** both formats. Translocations give nucleotides on both sides, and fusions use `::` (5′ gene first, or the regulatory element first). VAF goes in `[VAF0.2]`.
- **rsa:** targeted assays such as MLPA and QF-PCR: `rsa 13q14.2(RB1,DLEU2)x1`. `rsa-ms` adds methylation status (`met`, `gom`, `lom`).
- **seq:** karyotype-format ISCN plus HGVS `NC_...:g.` strings for each breakpoint junction.

## 8. Chromosome breakage (Ch. 12)

`chtg`/`chtb` are chromatid gaps and breaks, `chte` is a chromatid exchange, `cht del`/`cht inv` are chromatid deletions and inversions, and `sce` is a sister chromatid exchange. These are not counted as clonal karyotype changes.

## 9. What this means for CytoConverter (from running the 661 karyotype-style examples)

- **450 converted cleanly and 84 converted with a warning.** 112 were skipped by design: `?`/`~` uncertainty, `or` alternatives, markers, or normal results whose only change is in the `.ish` part. **15 errors remain.**
- **Fixed in this pass:** any karyotype with a single gain/loss row (`45,X`, `47,XY,+21`, `45,X[10]/46,XX[20]`) crashed on R ≥ 4.3 because of `as.data.frame(..., row.names = FALSE)` in `rowparser.R`. This removed 79 errors, and the Mitelman validation now has 7 fewer engine errors with no regressions.
- **Still unsupported, with ISCN rules to implement:**
  - `rec(...)dup(...)inv(...)` and `rec(...)del(...)ins(...)` recombinants (7 examples).
  - `der(1)t(1;1)(p31;q32)`, a translocation between homologues (3).
  - `der(5;7)t(5;7)(...)t(3;7)(...)`, a dicentric der with extra translocations (1).
  - Repeated rearrangements written without breakpoints, such as `der(5)t(2;5)dmat` (rule 4.2.1f, 5.1s). This needs carry-over from an earlier mention in the same report.
  - Composite `[cp]` karyotypes with `~` counts are skipped instead of being parsed.
- **Added since:** a mixed-method mode that splits `karyotype.ish.arr` strings and runs each part with its own parser, a microarray-format parser (`arr`, `sseq`, `rsa`, copy-number `ogm`/`seq`), FISH through the FISH decoder, and a segment mode for input with no count. Across all 1,139 examples, 775 now give gain/loss rows (see `README.md`).
- **Found:** the gain/loss engine reports the *retained* segments of a detailed-system (`->`) deletion as losses (`46,XX,del(5)(pter->q13::q33->qter)` gives losses at 0–77.6 Mb and 150.4 Mb–qter). Such input now gets a warning. The fix is to take the copy number from the derivative paths.
- Conventions the new fusion model already follows: the band-boundary rule (5.4.1b), recipient-first `ins`, the 3-break translocation cycle (5.5.18.1.2), `dic`/whole-arm `der` replacing both normals (5.4.1k), p10/q10 for `i` and whole-arm translocations, and `×n` copies of rearranged chromosomes.
