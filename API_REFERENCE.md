# CytoConverter API Reference

This document provides a comprehensive reference for CytoConverter functions and their usage.

## Core Functions

### CytoConverter()

**Main function for cytogenetic analysis**

```r
CytoConverter(in_data, build = "GRCh38", constitutional = TRUE, guess = FALSE, 
              guess_q = FALSE, guess_by_first_val = FALSE, forMtn = TRUE, 
              orOption = TRUE, sexstimate = FALSE, allow_Shorthand = FALSE, 
              count_fusions = FALSE, include_normals_graph = FALSE,
              mixed_methods = "auto", segments = "auto")
```

**Parameters:**
- `in_data` - Input karyotype data (string or matrix/data.frame)
- `build` - Reference genome build ("GRCh38", "hg19", "hg18", "hg17")
- `constitutional` - Boolean for constitutional analysis mode
- `guess` - Boolean to enable guessing of ambiguous regions
- `guess_q` - Boolean for q-arm specific guessing
- `guess_by_first_val` - Boolean to guess based on first values
- `forMtn` - Boolean for Montreal nomenclature compatibility
- `orOption` - Boolean to enable OR logic in parsing
- `sexstimate` - Boolean for sex chromosome estimation
- `allow_Shorthand` - Boolean to allow shorthand notation
- `count_fusions` - Boolean to enable fusion detection and analysis
- `include_normals_graph` - Boolean for including normal samples in fusion graphs
- `mixed_methods` - `"auto"` (default), `TRUE` or `FALSE`. Splits results that hold several
  techniques (ISCN 2024 4.6: `46,XX,...[20].nuc ish (...)...[180/200].arr[GRCh38] ...`) and runs
  each part with its own parser: the banded karyotype with the gain/loss engine, microarray-format
  results (`arr`, `sseq`, `rsa`, copy-number `ogm`/`seq`) with `modules/methods.R`, FISH (`ish`,
  `nuc ish`) with the FISH decoder (`modules/fishparser.R`, or the file in the
  `CYTOCONVERTER_FISH_DECODER` environment variable). Without the decoder, only the banded part of
  metaphase ish results (`ish del(22)(q11.2q11.2)(HIRA-)`) is converted. Karyotype-format `ogm`/`seq`
  results (`ogm[GRCh38] del(17)(q11.2q11.2)(29,069,481_30,273,120)`) run as karyotype segments.
  Each technique's rows are added to `Result` under `<id>_arr`, `<id>_ish`, `<id>_nucish`,
  `<id>_rsa`, `<id>_ogm`, `<id>_seq`, next to the karyotype clones `<id>_1`, `<id>_2`. `"auto"`
  turns this on when any input has a technique part. With `FALSE`, FISH parts are dropped with a
  warning, as before.
- `segments` - `"auto"` (default), `TRUE` or `FALSE`. Input with no chromosome count
  (`del(5)(q13q33)` or `t(9;22)(q34;q11.2),del(7)(q22)`) is run as the abnormalities of a nominal
  46,XX complement, and a note is added to the error log.

ISCN typography pasted from documents (`→`, `×`, en dash, `∼`, `′`) is normalised first. A
detailed-system (`->`) description gets a warning because the gain/loss engine can report the
retained segments of such chromosomes as losses, so check them against `Derivative_table`.

**Returns:**
List with `Result` (data.frame) and `Error_log` (data.frame), plus `Fusion_table`,
`Derivative_table`, `Fusion_junctions` and `Fusion_notes` (count_fusions = TRUE), `Method_table`
(mixed methods: Sample ID, Method, Notation, Rows) and `Fish_table` (when the FISH decoder ran).

**Microarray-format parser** (`modules/methods.R`, `parse_array(s, sample_id, build, sex)`):
abbreviated (`arr (X,1-22)x2`, `arr (18)x3`, `(8,9p)x3`), short
(`arr[GRCh38] 1p36.33p36.31(632,287_5,983,870)x1`), and extended
(`22q11.21(18855621x2,18858640_21290760x1,21294586x2)`) systems, targeted assays that name probes or
genes instead of coordinates (`rsa 13q14.2(RB1,DLEU2)x1`, which uses band coordinates), mosaic fractions
(`[0.3]`, `[0.7~0.9]` go to Cells Present), `amp`, `x0`, clones split by `/`. Copy number is
compared with 2 for autosomes, and for X and Y with the karyotype's sex (XX if it is not given). Each copy away
from normal is one row, the same way the karyotype engine counts them. Copy-neutral results (`hmz`, methylation) give
no row and a note. A build in the string that differs from the run's build gets a note.

**Example:**
```r
# Basic usage
result <- CytoConverter("46,XY,del(7)(q22q32)")

# With fusion analysis
result <- CytoConverter(karyotype_data, count_fusions = TRUE)
```

## Visualization Functions

### plot_cyto_graph()

**Standard plotting for gains and losses**

```r
plot_cyto_graph(cyto_list = NULL, list_from_cyto = NULL, ref_list = "GRCh38", 
                ylabel = NULL, include_normals_graph = FALSE, list_of_samples = NULL)
```

**Parameters:**
- `cyto_list` - CytoConverter results data frame
- `list_from_cyto` - Pre-computed cyto_graph output (optional)
- `ref_list` - Reference genome build
- `ylabel` - Boolean to show sample labels (auto-determined if NULL)
- `include_normals_graph` - Boolean to include normal samples
- `list_of_samples` - Vector of normal sample names

**Example:**
```r
result <- CytoConverter(data)
plot_cyto_graph(result$Result)
```

### cyto_graph_fusion()

**Specialized plotting for fusion data**

```r
cyto_graph_fusion(cyto_list, ref_list = "GRCh38", include_normals_graph = FALSE, 
                  list_of_samples = NULL)
```

**Use for:** Visualizing structural rearrangements and fusion events detected with `count_fusions = TRUE`

### cyto_graph()

**Data preparation for standard plotting**

```r
cyto_graph(cyto_list, ref_list = "GRCh38", include_normals_graph = FALSE, 
           list_of_samples = NULL)
```

**Note:** Typically called internally by `plot_cyto_graph()`

## Data Processing Functions

### rowparse()

**Internal function for parsing karyotype rows**

Converts individual karyotype strings into structured genomic coordinate data.

### colparse()

**Internal function for parsing cytogenetic components**

Handles detailed interpretation of complex cytogenetic aberrations.

### miniverter()

**Internal triage function for simple vs complex aberrations**

Determines whether components require simple or complex parsing logic.

## Utility Functions

### positionSorter()

**Sorts cytogenetic band positions**

```r
positionSorter(positions)
```

### mergeIntOverlap()

**Merges overlapping genomic intervals**

```r
mergeIntOverlap(v1, v2)
```

### detectAdd()

**Detects addition/deletion patterns**

```r
detectAdd(temp_table_processed, ex_table_processed)
```

## Installation Functions

### install_libraries()

**Installs required R packages**

```r
install_libraries()
```

Called automatically by `./init.R` script.

**Required packages:**
- modules
- stringr
- stringi  
- DescTools
- dplyr
- hash
- optparse

## Input/Output Formats

### Input Format

**Single karyotype string:**
```r
CytoConverter("46,XY,del(7)(q22q32)")
```

**Table format (tab-delimited):**
```
Sample1    46,XY,del(7)(q22q32)
Sample2    47,XY,+21
Sample3    46,XX,t(9;22)(q34;q11.2)
```

### Output Format

**Standard output columns:**
- Sample ID
- Clone number  
- Chromosome
- Start coordinate
- End coordinate
- Type (Gain/Loss or fusion tags)
- Percent present

**Example output:**
```
Sample1  1  chr7  116000000  130000000  Loss  1/10
Sample2  1  chr21  15000000  48100000   Gain  1/10
```

**Fusion output includes tags:**
```
Sample3  1  chr9   130854089  130920000  #translocation_balanced|fus_1  1/10
Sample3  1  chr22  23500000   23632600   #translocation_balanced|fus_2  1/10
```

## Fusion Analysis

### Supported Fusion Types

- **Translocations:** `t(9;22)(q34;q11.2)`, `der(10)t(10;21)(p13;q21)`
- **Inversions:** `inv(16)(p13.1q22)`
- **Ring chromosomes:** `r(7)(p22q36)`
- **Dicentric chromosomes:** `dic(X;Y)(p22.3;p11.3)`
- **Robertsonian translocations:** `rob(13;14)(q10;q10)`
- **And many others** - see Fusion_tags_WIP.txt for complete list

### Fusion Tags

Fusion events are marked with descriptive tags:
- `#translocation_balanced` - Balanced translocations
- `#derivative_chrom` - Derivative chromosomes
- `#ring_chrom` - Ring chromosomes
- `#dicentric` - Dicentric chromosomes

### Derivative chromosome tables (count_fusions = TRUE)

With `count_fusions = TRUE` the result also carries, built by `modules/fusionpaths.R`
from the karyotype on the same build as the run:

- `Derivative_table`: one row per segment of every abnormal chromosome, in order
  from pter to qter. Columns: Sample ID, Fusion_ID (fus_N), Abnormality, Copies,
  Added (TRUE for +der, +i ...), Segment, Chr, Start, End, Strand (`+` pter->qter,
  `-` qter->pter), Start_band, End_band, Type (`#tag|chrom_N`), Replaces (the
  normal homologs it stands in for), Rebuilt (ISCN long form of the whole chromosome).
- `Fusion_junctions`: one row per junction between two segments that are not
  continuous on the reference, e.g. `9q34::22q11.2`, with coordinates. Ring
  closures are included.
- `Fusion_notes`: abnormalities that could not be rebuilt, with the reason.
- `Fusion_table`: the 5-column table (Sample ID, Chr, Start, End, Type) now comes
  from `Derivative_table`, so every row is tagged and labelled and a segment only
  repeats when it is present twice on that chromosome (dup, i(), idic, t(1;1) ...).
  The previous per-segment tagging is kept as `Fusion_table_legacy`.

```
der(9)t(9;22)(q34;q11.2)   9pter->9q34::22q11.2->22qter
der(22)t(9;22)(q34;q11.2)  22pter->22q11.2::9q34->9qter
```

Breakpoint conventions match the gain/loss table: a single break in a p band
falls at the band's end and in a q band at its start (the named band goes with
the distal piece); intervals (del, dup, inserted pieces, rings) include both
named bands; p10/q10 are the centromere and keep the named arm.

Ideograms: `plot_ideogram_fusion(result$Derivative_table, result$Fusion_table)`
(file `plot_ideogram_fusion.R`) draws one page per clone with the banded normal
homologs and the derivative chromosomes, outlined in the fusion graph's colours.
Each chromosome (1-22, X, Y) has its own colour (`chromosome_colors()`); its bands are
drawn as light-to-dark shades of that colour, so every piece of a derivative shows
which chromosome it came from. Centromeres are hatched. In the web app, turn on
"Display Ideograms (BETA)".
From the command line: `Rscript main.R -i in.txt -o out.tsv --ideogram --graph`.

Validation against Mitelman examples: `tests/fusion_validation/README.md`.

### Genes, likely fusions and frequencies (modules/genefusions.R)

```r
gene_report(result, build = "GRCh38", samples = NULL, min_reports = 3, fusions = NULL, ...)
genes_by_region(result, build = "GRCh38", genes = NULL, genes_mode = c("append", "replace"),
                annotation = "refgene", gene_list = NULL, gene_list_mode = "append", all_genes = FALSE)
list_annotations(build = NULL)
likely_fusions(result, min_reports = 3, fusions = NULL)
fusion_frequency(result, by = c("fusion", "breakpoint"), samples = NULL, min_samples = 1,
                 unnamed = c("rearrangements", "all", "none"), max_ids = 20, min_reports = 3, fusions = NULL)
```

- `result` - list returned by `CytoConverter(count_fusions = TRUE)`
- `samples` - the input's sample ids, so percentages are of all samples
- `genes`, `genes_mode` - your own cancer genes (`symbol`; optional `role`, `chr`, `start`, `end`), added to the shipped list or used alone
- `annotation` - refgene, refseq, gencode or ucsc, as shipped for the build
- `gene_list`, `gene_list_mode` - your own gene coordinates, added to the annotation or used alone
- `all_genes` - also list every protein-coding gene in each region
- `...` in `gene_report()` - the arguments of `genes_by_region()`
- `min_reports` - fewest publications of a named fusion
- `fusions` - your own fusion table with the columns of `Builds/genes/fusion_breakpoints.txt`

`gene_report()` returns `Genes`, `Likely_fusions` and `Fusion_frequency`. See
[Genes and Likely Fusions](README.md#genes-and-likely-fusions) for the columns.

## Reference Genome Builds

Supported builds with 850-resolution cytobands:
- **GRCh38** (default) - Latest human genome reference
- **hg19** - Previous standard reference
- **hg18** - Older reference build
- **hg17** - Legacy reference build

Build files are located in `Builds/` directory:
- `cytoBand_GRCh38.txt`
- `cytoBand_hg19.txt`  
- `cytoBand_hg18.txt`
- `cytoBand_hg17.txt`

## Error Handling

CytoConverter provides comprehensive error logging:

```r
result <- CytoConverter(data)
errors <- result$Error_log  # Check for parsing issues
results <- result$Result    # Main results table
```

Common error types:
- Malformed karyotype strings
- Unrecognized cytogenetic notation
- Invalid chromosome names
- Conflicting aberration descriptions

## Performance Considerations

- **Large datasets:** Use command-line interface for better memory management
- **Fusion analysis:** Significantly more computationally intensive than standard analysis
- **Threading:** Command-line interface supports parallel processing
- **Memory:** Fusion analysis requires more memory for complex karyotypes

## See Also

- [README.md](README.md) - General usage and examples
- [Fusion_tags_WIP.txt](Fusion_tags_WIP.txt) - Detailed fusion tag documentation
- Module files in `modules/` directory for implementation details