# CytoConverter

[CytoConverter: a web-based tool to convert karyotypes to genomic coordinates](https://bmcbioinformatics.biomedcentral.com/articles/10.1186/s12859-019-3062-4)

Cytogenetic nomenclature is used to describe chromosomal aberrations (or lack thereof) in a collection of cells, referred to as the cells’ karyotype. The nomenclature identifies locations on chromosomes using a system of cytogenetic bands, each with a unique name and region on a chromosome. Each band is microscopically visible after staining, and encompasses a large portion of the chromosome. More modern analyses employ genomic coordinates, which precisely specify a chromosomal location according to its distance from the end of the chromosome. Currently, there is no tool to convert cytogenetic nomenclature into genomic coordinates. Since locations of genes and other genomic features are usually specified by genomic coordinates, a conversion tool will facilitate the identification of the features that are harbored in the regions of chromosomal gain and loss that are implied by a karyotype.

## Table of Contents

- [Requirements](#requirements)
- [Running CytoConverter](#running-cytoconverter)
  - [Quick Start](#quick-start)
  - [Command Line Usage](#command-line-usage)
  - [Example Files](#example-files)
- [Installation Troubleshooting](#installation-troubleshooting)
- [Code Structure](#code-structure)
- [Fusion Capabilities](#fusion-capabilities)
- [Visualization Functions](#visualization-functions)
- [Additional Information](#additional-information)
- [Documentation](#documentation)

## Requirements

CytoConverter requires R 4.0+ with the following R packages:
- modules
- stringr  
- stringi
- DescTools
- dplyr
- hash
- optparse

Before running the main script, install the required R packages by changing to the CytoConverter directory and running:

```bash
./init.R
```

**Note**: If you encounter permission issues, you may need to run with `sudo ./init.R` or ensure you have write access to your R library directory. For troubleshooting installation issues, see the Installation Troubleshooting section below.

## Running CytoConverter

### Quick Start

For basic gain/loss analysis:
```bash
./cytoconverter \
  --input cyto_example.txt \
  --threads 4 \
  --output results.txt \
  --log log.txt
```

For fusion analysis and graphs from the command line (run from the repository folder):
```bash
Rscript main.R -i cyto_fusion_examples.txt -o results.tsv -f -g -d
```
This writes `results.tsv` (gains and losses), the fusion tables next to it
(`results_fusion_table.tsv`, `_derivatives.tsv`, `_junctions.tsv`, `_fusion_notes.tsv`, `_alterations.tsv`), the gain/loss
and fusion graphs (`results_gainloss.png`, `results_fusion.png`) and the ideograms (`results_ideograms.pdf`).

The same in R:
```r
source("modules/cytoconverter.R")
data <- read.table("cyto_fusion_examples.txt", sep="\t", header=FALSE)
result <- CytoConverter(data, count_fusions = TRUE)
write.table(result$Result, "results.tsv", sep="\t", quote=FALSE, row.names=FALSE)
write.table(result$Fusion_table, "results_fusion_table.tsv", sep="\t", quote=FALSE, row.names=FALSE)
```

### Command Line Usage

Run CytoConverter with the wrapper script using the following command:

```bash
./cytoconverter \
  --input input-file.txt \
  --threads 4 \
  --output output-file.txt \
  --log log-file.txt
```

**Parameters:**

- **input**: Input file of sample names and associated karyotypes, one per line, tab-delimited.
- **threads**: Number of parallel threads to run. The input file will be split into pieces accordingly.
- **output**: Output file containing genomic coordinates and indications of gain or loss for all samples.
- **log**: Log file containing any warnings or errors encountered during processing.

The wrapper splits the input and runs `main.R` on each piece for gains and losses only. For every other
option, run `main.R` directly (`Rscript main.R --help` lists them all):

| Option | What it does |
|---|---|
| `-i`, `-o`, `-l` | input (sample id and karyotype, tab-delimited; stdin when left out), output, error log |
| `-b`, `--build` | GRCh38 (default), hg19, hg18, hg17, a build added with `--add-build`, or a cytoBand file (see [Builds and FISH Gene Lists](#builds-and-fish-gene-lists)) |
| `-f`, `--fusions` | rebuild the abnormal chromosomes and write the fusion tables |
| `-k`, `--breakpoints` | also write `<output>_breakpoints.tsv` (every new chromosome breakpoint) |
| `-g`, `--graph` | gain/loss graph `<output>_gainloss.png`, plus `<output>_fusion.png` with `-f` and the breakpoint graph `<output>_breakpoint_graph.png` with `-k` |
| `--genome-profile` | `<output>_genome_profile.png`: the share of samples with a gain or loss along the whole genome, and below it, taller, the share with a fusion (stacked by `--color-by`, default group) |
| `--cohort-lanes`, `--plain-chromosomes` | which shares the cohort ideogram and genome profile show (`loss,gain,fusion`, add `breakpoint` for every new breakpoint), and grey chromosomes instead of each in its own colour |
| `-d`, `--ideogram`, `-v`, `--view` | ideograms of each clone `<output>_ideograms.pdf` (views involved, derivatives, full) |
| `--highlight`, `--highlight-filter` | part (default), part_group or none, and which parts (default: every altered part): colour the fusion graph, ideograms and cohort ideogram by the altered parts of each rebuilt chromosome (see [Highlighting Altered Parts](#highlighting-altered-parts)) |
| `--cohort-ideogram`, `--cohort-fusions`, `--chromosome-pictures` | cohort ideogram and chromosome pictures (see [Fusion Tags](#fusion-tags)) |
| `--gene-report`, `--cancer-genes`, `--all-genes` | cancer genes in each gained or lost region (`<output>_genes.tsv`) and the likely gene fusion of each rearrangement (`<output>_likely_fusions.tsv`), see [Genes and Likely Fusions](#genes-and-likely-fusions) |
| `--annotation`, `--list-annotations` | public gene annotation that gives gene coordinates: refgene (default), refseq, gencode or ucsc, by build (see [Gene annotations](#gene-annotations)) |
| `--fusion-frequency`, `--fusion-frequency-by` | how many samples have each fusion, most frequent first (`<output>_fusion_frequency.tsv`) |
| `-m`, `--mixed` | auto (default), yes or no: run each technique of a mixed result (karyotype, ish, arr, rsa, ogm, seq) with its own parser; writes `<output>_methods.tsv` and, for FISH, `<output>_fish.tsv` |
| `-s`, `--segments` | auto (default), yes or no: run abnormalities written without a chromosome count, e.g. `del(5)(q13q33)`, on a nominal 46,XX/XY |
| `-r`, `--band-range` | first (default) or second: which end of a band range written with a dash, e.g. `q21-32`, to use |
| `-t`, `--tag-rules`, `--color-by`, `--colors` ... | fusion tag rules and graph colours (see [Fusion Tags](#fusion-tags)) |
| `--gene-list`, `--probe-list` | your own FISH gene and probe lists (see [Builds and FISH Gene Lists](#builds-and-fish-gene-lists)) |
| `-q`, `--quiet` | no per-chromosome debugging output (faster for large runs) |

### Example Files

The repository includes several example files to demonstrate different capabilities:

- **cyto_example.txt** - Basic examples with gains, losses, and simple structural aberrations
- **cyto_fusion_examples.txt** - Comprehensive examples of fusion events and complex structural rearrangements
- **cyto_example_empty.txt** - Template for creating your own input files

Example karyotypes in cyto_fusion_examples.txt include:
- Balanced translocations: `t(9;22)(q34;q11.2)`
- Derivative chromosomes: `der(10)t(10;21)(p13;q21)`
- Dicentric chromosomes: `dic(X;Y)(p22.3;p11.3)`
- Ring chromosomes: `r(7)(p22q36)`
- Inversions: `inv(16)(p13.1q22)`
- And many other structural aberrations


## Installation Troubleshooting

If you encounter issues during installation or running CytoConverter:

### R Package Installation Issues

1. **Permission Denied Errors**: If you get permission errors when running `./init.R`:
   ```bash
   sudo ./init.R  # Run with administrator privileges
   ```

2. **Network/CRAN Access Issues**: If packages fail to download:
   ```bash
   # Set a different CRAN mirror in R:
   R> options(repos = c(CRAN = "https://cran.rstudio.com/"))
   ```

3. **Missing System Dependencies**: Some R packages require system libraries:
   ```bash
   # Ubuntu/Debian:
   sudo apt-get install libcurl4-openssl-dev libssl-dev libxml2-dev
   
   # CentOS/RHEL:
   sudo yum install libcurl-devel openssl-devel libxml2-devel
   ```

4. **Alternative Installation Method**: If the automated script fails, install packages manually in R:
   ```r
   install.packages(c("modules", "stringr", "stringi", "DescTools", "dplyr", "hash", "optparse"))
   ```

### Runtime Issues

1. **Missing Build Files**: Ensure the `Builds/` directory contains the cytoBand files for your desired reference genome.

2. **Input Format Issues**: Ensure your input file is tab-delimited with sample names in column 1 and karyotypes in column 2.

3. **Memory Issues**: For large datasets, consider increasing available memory or processing in smaller batches.


## Code Structure

The code is split into "modules" (loaded with `modules::use`) and stand-alone scripts:

**Entry points**
- **main.R**: command line interface (all options, output files, graphs).
- **cytoconverter**: shell wrapper that splits the input and runs main.R in parallel (gains and losses only).
- **server.R**, **ui.R**: the Shiny web app.

**Conversion (modules/)**
- **cytoconverter.R**: `CytoConverter()`, the main function: loads the tag rules and user FISH lists, splits each
  result into its techniques, prepares each karyotype part, runs `CytoConverter_core()` (the original parser) and
  tags the rebuilt chromosomes.
- **methods.R**: technique splitting (`split_methods()`), microarray-format results (`parse_array()`), karyotype
  segments, band normalisation (`normalize_bands()`), detailed-system rewriting and plain error messages.
- **rowparser.R**: control flow for each sample (row) of the input table.
- **colparser.R**: control flow for each clone and abnormality of a karyotype (`miniverter()`, `colparse()`).
- **gainlossfusion.R**: gains, losses and the legacy per-segment fusion table (`gainloss()`, `fusion()`).
- **merge.R**: merging of intervals; **utils.R**: utility functions; **cytobands.R**: cytobands of translocations
  and insertions.
- **fusionpaths.R**: rebuilds every abnormal chromosome as an ordered path of reference segments
  (`build_sample()`), from which come the Fusion_table, Derivative_table, Fusion_junctions and Breakpoint_table, and
  gains and losses for fields the gain/loss engine cannot parse (`gainloss_from_derivatives()`).
- **fusiontags.R**: the faceted fusion tags (rules, validation, `Tags` column, lookup document).
- **genefusions.R**: cancer genes in gained and lost regions, likely gene fusions and their frequencies (stand-alone; reads the result list).
- **fishparser.R**: the FISH (ish, nuc ish) decoder, `DecodeFISH()`, with user gene and probe lists.
- **builds.R**: build lookup by name or file, `add_build()`, `list_builds()`.
- **mergefusions.R**: merge functions for the legacy fusion table; not called by the current pipeline.

**Graphs and cohort analysis**
- **cyto_graph.R** + **plot_cyto_graph.R**: gain/loss graph; **cyto_graph_fusion.R** + **plot_cyto_graph_fusion.R**:
  fusion graph; **modules/fusion_colors.R**: fusion colours and legends; **chromosome_strip.R**: chromosome pictures
  along the graph axis.
- **plot_ideogram_fusion.R**: ideograms of each clone with its rebuilt chromosomes.
- **plot_cohort_ideogram.R**: cohort ideogram of gains, losses and fusions.
- **plot_breakpoints.R**: breakpoint graph (`plot_breakpoint_graph()`).
- **plot_genome_profile.R**: genome-wide profile of gains, losses and fusions across a cohort (`plot_genome_profile()`).
- **cluster_cytoconverter.R**: cohort clustering; **cluster_example.R**: `run_cluster_example()`, the whole cohort
  pipeline in one call.

### Additional Files
- **FUSION_TAGS.md**: lookup document of the fusion tags (every key, value, rule and graph colour); regenerate with `Rscript main.R --tag-doc FUSION_TAGS.md`
- **modules/fusion_tag_rules.tsv**, **modules/fusion_tag_colors.tsv**: the active tag rules and graph colours (the originals are kept in `*_default.tsv`)
- **Builds/**: cytoband files of each build; **Builds/genes/**: gene, alias and probe tables of the FISH decoder
- **Fusion_tags_WIP.txt**: earlier notes on the legacy fusion types (the `#...` part of Type)
- **cytoscript_orig.R**: the original single-file CytoConverter, kept for reference

### Pipeline

```
  main.R (command line)      server.R + ui.R (web app)      cytoconverter (shell, parallel)
            │                          │                                 │
            └──────────────────────────┼─────────────────────────────────┘
                                       ▼
  ┌──────────────────────────────────────────────────────────────────────────────┐
  │ modules/cytoconverter.R   CytoConverter()                                    │
  │   tag rules: fusiontags.R load_tag_rules()   user FISH lists: fishparser.R   │
  │   build lookup: builds.R                     split techniques: methods.R     │
  └───┬──────────────────────────┬───────────────────────────┬───────────────────┘
      │ banded karyotype         │ arr, sseq, rsa, ogm, seq  │ ish, nuc ish
      ▼                          ▼                           ▼
  ┌─────────────────────┐   ┌────────────────────────┐   ┌──────────────────────────┐
  │ methods.R           │   │ methods.R              │   │ fishparser.R             │
  │  prefix_detailed()  │   │  parse_array()         │   │  DecodeFISH()            │
  │  normalize_bands()  │   │  rsa_structural_       │   │    -> Fish_table         │
  │  segment_karyotype()│   │    segment()           │   │ methods.R ish_segments() │
  └─────────┬───────────┘   └────────────────────────┘   └──────────────────────────┘
            ▼                (rows added to Result under <id>_arr, <id>_ish ...)
  ┌──────────────────────────────────────────────────────────────────────────────┐
  │ CytoConverter_core()   (modules/cytoconverter.R)                             │
  └───┬───────────────────────────────────────────────┬──────────────────────────┘
      │ gains and losses                              │ count_fusions = TRUE
      ▼                                               ▼
  ┌──────────────────┐                        ┌───────────────────────────────────┐
  │ rowparser.R      │                        │ fusionpaths.R                     │
  │   rowparse()     │                        │   build_sample()      per clone   │
  └───┬──────────────┘                        │   as_fusion_table()               │
      ▼                                       │   breakpoint_table()              │
  ┌──────────────────┐    ┌───────────────┐   │   gainloss_from_derivatives()     │
  │ colparser.R      ├───►│ cytobands.R   │   │     (fields the gain/loss engine  │
  │   miniverter()   │    │ getCytoBands()│   │      cannot parse)                │
  │   colparse()     │    └───────────────┘   └───────────────┬───────────────────┘
  └───┬──────────────┘                                        ▼
      ▼                                       ┌───────────────────────────────────┐
  ┌──────────────────┐    ┌───────────────┐   │ fusiontags.R                      │
  │ gainlossfusion.R ├───►│ merge.R       │   │   tag_derivative_table()          │
  │   gainloss()     │    │ mergeTable()  │   │   tags_for_fusion_table()         │
  │   fusion()       │    │ mergeDel...() │   │     -> Tags column                │
  └───┬──────────────┘    └───────────────┘   └───────────────────────────────────┘
      ▼
  utils.R  positionSorter()  mergeIntOverlap()  detectAdd()

  Result list: Result, Error_log, Fusion_table, Derivative_table, Fusion_junctions,
               Fusion_notes, Breakpoint_table, Alteration_table, Method_table,
               Fish_table, Tag_rules
      │
      ├──► cyto_graph.R + plot_cyto_graph.R                 gain/loss graph
      ├──► cyto_graph_fusion.R + plot_cyto_graph_fusion.R   fusion graph
      │      (fusion_colors.R colours, chromosome_strip.R chromosome pictures)
      ├──► plot_ideogram_fusion.R                           ideograms of each clone
      ├──► plot_cohort_ideogram.R                           cohort ideogram
      ├──► plot_breakpoints.R                               breakpoint graph
      ├──► plot_genome_profile.R                            gains, losses, fusions across the genome
      └──► cluster_cytoconverter.R, cluster_example.R       cohort clustering
```

## Fusion Capabilities

CytoConverter has comprehensive support for detecting and analyzing chromosomal fusions and structural aberrations. The fusion detection module can identify and classify various types of chromosomal rearrangements, providing detailed information about their genomic coordinates and fusion characteristics.

### Supported Fusion Types

CytoConverter can detect and analyze the following types of chromosomal fusions and structural aberrations:

#### Basic Fusion Types
- **Translocations** - Both balanced and unbalanced translocations
  - `t(chromosome1;chromosome2)(breakpoint1;breakpoint2)` - Balanced translocations
  - `der(chromosome)t(chromosome1;chromosome2)(breakpoint1;breakpoint2)` - Derivative chromosomes from translocations
  
- **Inversions** - Chromosomal inversions
  - `inv(chromosome)(breakpoint1breakpoint2)` - Paracentric or pericentric inversions
  
- **Insertions** - Material inserted from one chromosome to another
  - `ins(chromosome1;chromosome2)(insertion_point;breakpoint1breakpoint2)` - Insertions

#### Complex Fusion Types
- **Derivative Chromosomes** - Chromosomes derived from structural rearrangements
  - `der(chromosome)` - General derivative chromosome notation
  - `rec(chromosome)` - Recombinant chromosomes
  
- **Ring Chromosomes** - Circular chromosomes formed by terminal deletions and fusion
  - `r(chromosome)(breakpoint1breakpoint2)` - Ring chromosomes
  
- **Multicentric Chromosomes** - Chromosomes with multiple centromeres
  - **Dicentric Chromosomes** - `dic(chromosome1;chromosome2)` - Two centromeres
  - **Tricentric Chromosomes** - `trc(chromosome1;chromosome2;chromosome3)` - Three centromeres
  
- **Isochromosomes** - Chromosomes with identical arms
  - `i(chromosomearm)` - Isochromosomes
  - `ider(chromosome)` - Isochromosome for derivative chromosome
  - `idic(chromosome)` - Isodicentric chromosomes
  
- **Robertsonian Translocations** - Fusion of acrocentric chromosomes
  - `rob(chromosome1;chromosome2)` - Robertsonian translocations

#### Additional Structural Aberrations
- **Duplications** - `dup(chromosome)(breakpoint1breakpoint2)` 
- **Triplications** - `trp(chromosome)(breakpoint1breakpoint2)`
- **Quadruplications** - `qdp(chromosome)(breakpoint1breakpoint2)`
- **Fragile Sites** - `fra(chromosome)(breakpoint)`
- **Centromere Fission** - `fis(chromosome)(breakpoint)`

### Fusion Input Format

Fusion karyotypes should follow standard cytogenetic nomenclature. Examples:

```
Sample1    47,XY,+der(10)t(10;21)(p13;q21)
Sample2    46,XX,der(1;19)(q10;p10)
Sample3    46,XY,t(9;22)(q34;q11.2)
Sample4    45,X,dic(X;Y)(p22.3;p11.3)
Sample5    46,XX,inv(16)(p13.1q22)
Sample6    47,XY,+r(7)(p22q36)
Sample7    46,XY,ins(2;5)(p13;q14q33)
```

### Fusion Output Format

With `count_fusions = TRUE` (main.R `-f`) every abnormal chromosome is rebuilt segment by segment, and the result
list gets:

- **Fusion_table**: one row per reference segment of each rebuilt chromosome: Sample ID, Chr, Start, End, Type
  (the legacy fusion type and chromosome, e.g. `#translocation_balanced|chrom_1`) and Tags (the faceted tag, see
  [Fusion Tags](#fusion-tags)).
- **Derivative_table**: the same segments in order along each rebuilt chromosome, with the abnormality,
  copies, strand, start and end bands, the normal homologs it replaces and its ISCN long form (`Rebuilt`, e.g.
  `9pter->9q34::22q11.2->22qter`).
- **Fusion_junctions**: each junction between two segments, listed once (e.g. chr9 q34 :: chr22 q11.2).
- **Fusion_notes**: abnormalities that could not be rebuilt, with the reason.
- **Breakpoint_table**: every new chromosome breakpoint (both ends of each junction, and new ends that are breaks).
- **Alteration_table**: each rebuilt chromosome split into parts, with what each part is compared with the
  normal chromosome (`part` and `part_group` tags, see [Highlighting Altered Parts](#highlighting-altered-parts)).

### Using Fusion Analysis

```r
result <- CytoConverter(input_data, count_fusions = TRUE)

# rebuilt chromosomes and their segments
head(result$Derivative_table)
head(result$Fusion_table)

# fusion graph and ideograms
source("cyto_graph_fusion.R"); source("plot_cyto_graph_fusion.R"); source("plot_ideogram_fusion.R")
plot_cyto_graph_fusion(result$Fusion_table, ref_list = "GRCh38")
plot_ideogram_fusion(result$Derivative_table, result$Fusion_table, ref_list = "GRCh38")
```

### Builds and FISH Gene Lists

The build can be switched from the default (GRCh38) to hg19, hg18, hg17, a build you add, or any cytoBand-format file (UCSC format: chrom, start, end, band, stain):

| Task | Command line | R |
|---|---|---|
| Use another build | `--build hg19` or `--build my_cytoBand.txt` | `CytoConverter(x, build = "my_cytoBand.txt")` |
| Keep a build under a name | `--add-build T2T=chm13_cytoBand.txt`, then `--build T2T` | `add_build("T2T", "chm13_cytoBand.txt")` (modules/builds.R) |
| See the builds | `--list-builds` | `list_builds()` |
| Your own FISH gene coordinates | `--gene-list my_genes.txt` (appended: your rows replace the same symbol) or with `--gene-list-mode replace` | `CytoConverter(x, gene_list = "my_genes.txt", gene_list_mode = "append")` |
| Your own FISH probe names | `--probe-list my_probes.txt` (`--probe-list-mode append` or `replace`) | `probe_list = , probe_list_mode = ` |

Gene lists have the columns `symbol, chr, start, end` and optional `strand, band, aliases` (aliases separated by `|`); probe lists have `probe, kind, target, note` (kind: gene, sts, band or centromere). They need the FISH decoder (modules/fishparser.R, or the file in `CYTOCONVERTER_FISH_DECODER`). With an added build, genes without coordinates for it are placed by their band. The web app takes a build file, a gene list and a probe list under the build choice, for that session only.

### Fusion Tags

Every rebuilt chromosome gets a faceted tag in the `Tags` column of the derivative, breakpoint and fusion tables, `key=value` pairs that can be read in any order:

```
event=t;product=derivative;role=partner;chromosomes=2;centromeres=1;arms=segment;balance=balanced;copy=neutral;shape=linear;material=identified;group=exchange
```

[FUSION_TAGS.md](FUSION_TAGS.md) lists every key, value and rule. Rules and colours can be extended without touching the code:

| Task | Command line | R |
|---|---|---|
| Use your own tag rules for a run | `--tag-rules my_tags.tsv` | `CytoConverter(x, count_fusions = TRUE, tag_rules = "my_tags.tsv")` |
| Keep your tag rules for every run | `--add-tags my_tags.tsv` | `add_tag_rules("my_tags.tsv")` |
| Back to the original rules (saved rules are lost) | `--reset-tags --confirm` | `reset_tag_rules(confirm = TRUE)` |
| Write the lookup document | `--tag-doc tags.md` | `tag_lookup_document(rules, "tags.md")` |
| Colour graphs by a tag key (default `detail`: one colour per legacy fusion type, in the colour family of its group) | `--color-by group` for the five supergroups, `--color-by event` or any key (`--color-by type` for the legacy fusion types) | `retype_by_tag(fusion_table, "event")` |
| Your own colours for a run | `--colors my_colors.tsv` | `set_fusion_colors(c(exchange = "#1b9e77"), key = "group")` |
| Keep your colours for every run | `--save-colors my_colors.tsv` | `set_fusion_colors("my_colors.tsv", save = TRUE)` |
| Back to the original colours (saved colours are lost) | `--reset-colors --confirm` | `reset_fusion_colors(confirm = TRUE)` |

Legends show the full name of each tag value (its vocabulary description). `--chromosome-pictures` adds banded chromosome pictures along the axis of the gain/loss and fusion graphs, and `--cohort-ideogram` draws `<output>_cohort_ideogram.png`: every chromosome as a banded ideogram, each in its own colour (`--plain-chromosomes` for grey bands), with the share of samples with a loss, a gain and a fusion breakpoint drawn to its right (`--cohort-lanes` picks which and in what order) (stacked by tag; `--cohort-fusions segments` counts every section of the rebuilt chromosomes instead of the junction ends; the default `auto` counts the altered parts while highlighting, else the junction ends), as in the Mitelman database cohort summaries (`plot_cohort_ideogram()` in `plot_cohort_ideogram.R`). `--genome-profile` draws the share of samples with a gain (up) and a loss (down) along the whole genome, and below it, taller, the share with a fusion stacked by tag, over coloured chromosome pictures (`plot_genome_profile()` in `plot_genome_profile.R`), and `-g -k` draws the breakpoint graph, one row per clone with a tick at every new breakpoint coloured by `--color-by` (`plot_breakpoint_graph()`; breakpoints are never coloured by the highlighted parts). The web app shows both cohort summaries with "Display Cohort Summaries", the breakpoint graph under the breakpoint table, and the FISH results on the main page.

Without `--confirm` the reset options only print a warning and change nothing. Rule files have the columns `rule, match, key, value, description`; colour files have `key, value, color`. The web app has the same options under "Fusion tags and highlight filter": rules and colours uploaded there apply to that session only. `cluster_cytoconverter()` takes `category_key` (cluster on a tag key) and `color_key` (default `detail` when the fusion table has Tags).

### Highlighting Altered Parts

By default the graphs show what is new in each rebuilt chromosome rather than the whole chromosome. Each
rebuilt chromosome is split into parts (`alteration_parts()` in `modules/fusionpaths.R`; the
`Alteration_table`, `<output>_alterations.tsv` with `-f`). The main chromosome is the chromosome of the segment
with the active centromere, and each part gets a `part` tag:

| part | part_group | meaning |
|---|---|---|
| original | original | material of the main chromosome in its normal orientation and copy number |
| translocated_balanced | translocated | material from another chromosome brought in by a balanced translocation |
| translocated_unbalanced | translocated | material from another chromosome brought in by an unbalanced translocation |
| foreign | inserted | other material from another chromosome (insertion, dicentric partner ...) |
| unknown | inserted | material of unknown origin (`add`, `der(?)`, `?` segments) |
| inverted | rearranged | main-chromosome material in the opposite orientation |
| duplicated, triplicated, quadruplicated, amplified | multiplied | a region present 2, 3, 4 or 5+ times on the chromosome; only that region is marked, on every copy |
| deleted | deleted | a stretch of the main chromosome missing from the rebuilt chromosome (not for balanced rearrangements, whose material moved to the partner) |

A filter chooses which altered parts are highlighted; by default every altered part is (translocated, foreign,
deleted, unknown, inverted and multiplied material). Parts outside the filter are drawn as
original material, in grey. The fusion graph is coloured by `part` (the original parts drawn first so altered
parts sit on top, and deleted parts where the material is missing), the ideograms draw the parts in their
colours beside each rebuilt chromosome and box the altered parts (deleted parts, which are not on the rebuilt
chromosome, are marked on the normal homolog the material is missing from), and the cohort ideogram counts the highlighted parts. The breakpoint lane of the cohort
ideogram (`--cohort-fusions breakpoints`) is never highlighted.

| Task | Command line | R |
|---|---|---|
| Use a ready-made filter (see below), or combine them | `--highlight-filter translocations,deletions` | `highlight_table(at, "part", filter = highlight_filter("translocations,deletions"))` |
| Choose the parts to highlight by tag | `--highlight-filter part=foreign,part=deleted,part_group=multiplied` | `highlight_table(at, "part", filter = c("part=foreign", "part_group=multiplied"))` |
| Highlight whole chromosomes changed in kind (rings, dicentric, tricentric ...) | `--highlight-filter qualitative` or `--highlight-filter shape=ring,centromeres=2` | `filter = c("shape=ring", "product=dicentric")` |
| Highlight only some parts, e.g. translocations and deletions | `--highlight-filter part_group=translocated,part=deleted` | `filter = c("part_group=translocated", "part=deleted")` |
| Change the default for a session | | `options(cytoconverter.highlight_filter = c("part_group=translocated", "part=deleted"))` |
| Filter any table by its tags | | `filter_tags(result$Fusion_table, include = "group=exchange", exclude = "balance=balanced")` |
| Colour by the supergroups | `--highlight part_group` | `highlight_table(at, "part_group")` |
| Colour whole chromosomes instead | `--highlight none` (colours by `--color-by`) | `retype_by_tag(result$Fusion_table, "detail")` |

Ready-made filters (`highlight_presets()`): `all` (every altered part, the default), `translocations`
(balanced and unbalanced), `balanced`, `unbalanced` (material gained or lost: unbalanced translocated, deleted,
multiplied and unknown material), `copy_number` (deleted and multiplied material), `deletions`, `multiplied`
(dup, trp, qdp, isochromosomes, amplification), `foreign` (all material from other chromosomes),
`insertions` and `inversions`; and for whole chromosomes changed in kind, `qualitative` (rings, dicentric,
tricentric, isochromosomes, acentric fragments, neocentromeres), `rings`, `dicentrics` (dicentric and tricentric),
`isochromosomes`, `fragments` and `neocentromeres`. Names and `key=value` tags can be mixed, e.g. `copy_number,part=inverted`.

`part` and `part_group` tags pick parts; any other tag of the rebuilt chromosome (`shape=ring`, `product=dicentric`,
`centromeres=2`, `detail=idic`, `event=r` ...) picks whole chromosomes, so qualitative changes that alter no part can
be highlighted: the parts of a matching chromosome are drawn as the kind of chromosome (part `ring`, `dicentric`,
`tricentric`, `isochromosome`, `fragment`, `neocentromere` ..., part_group `whole_chromosome`; `chromosome_kind()`).

The filter functions are in `modules/fusiontags.R` (`filter_tags()`, `filter_parts()`, `highlight_filter()`,
`highlight_presets()`, `default_highlight_filter()`); `plot_ideogram_fusion()` and `plot_cohort_ideogram()` take `alterations`,
`highlight` and `highlight_filter`. The web app has the same choices under Advanced options > "Fusion tags and highlight filter",
next to the tag rules and colours they depend on: the ready-made filters, or "my own choice" with a tick box for
each part and a list of values for every other tag key in the rules in use (your own rules add their own options).
It shows the filter in use and what it highlights in the current results, and downloads the highlighted parts. The part colours are in
`modules/fusion_tag_colors.tsv` and change like any other tag colour.

To cluster your own cohort in one step (CytoConverter, clustering, tables and figures), use `run_cluster_example()` in `cluster_example.R`, or `Rscript cluster_example.R -i karyotypes.tsv -a annotation.tsv -o out_dir` (see `tests/cluster_example/README.md`).
The `breakpoints` feature (also called `fusion`) adds every new breakpoint to the clustering: from the Breakpoint_table
when it is given (`cluster_cytoconverter(..., breakpoints = result$Breakpoint_table)`, `cluster_example.R --breakpoints`,
and the web app's "breakpoints" tick box), else from the junctions of the fusion table. In the web app a sample-groups
TSV (header; sample id, then group columns such as cancer type) adds colour strips beside the heatmap, the groups
to the cluster assignments, and a clusters-by-group table with the adjusted Rand index (the `annotation` argument).

### Fusion Visualization

- **plot_cyto_graph_fusion()**: one row per sample, each rebuilt chromosome's segments coloured by its tag (default
  `detail`) or legacy fusion type.
- **plot_ideogram_fusion()**: banded ideograms of each clone with its rebuilt chromosomes drawn segment by segment,
  each piece in the colour of the chromosome it came from and junctions marked.
- **plot_cohort_ideogram()**: the share of samples with a gain, a loss and a fusion on every chromosome.

## Genes and Likely Fusions

`modules/genefusions.R` works on the result of `CytoConverter(count_fusions = TRUE)` and does not change it:

```r
genefusions <- modules::use("modules/genefusions.R")
report <- genefusions$gene_report(result, build = "GRCh38", samples = data[, 1])
report$Genes              # genes_by_region(): cancer genes in each gained or lost region
report$Likely_fusions     # likely_fusions(): e.g. BCR::ABL1 for t(9;22)(q34;q11.2)
report$Fusion_frequency   # fusion_frequency(): samples with each fusion, most frequent first
```

On the command line: `Rscript main.R -i in.txt -o out.tsv --gene-report --fusion-frequency`.

- **Genes**: `Matching_genes` have a role that fits the change (oncogene in a gain, tumour suppressor in a loss);
  `Other_genes` are the other cancer genes in the region, including those that no source gives a role. With
  `--all-genes` (`all_genes = TRUE`) every protein-coding gene in the region is listed too.
- **Likely fusions**: the bands joined in each rebuilt chromosome are looked up in
  `Builds/genes/fusion_breakpoints.txt`, the fusions with at least 3 publications in the Mitelman Database for the
  same bands. **A karyotype does not show genes, so a name is a likely fusion to confirm with a molecular test.**
  Karyotypes also cannot show cryptic fusions, such as most ETV6::RUNX1. `Evidence` is

  | Evidence | Meaning |
  |---|---|
  | strong | 5 or more publications, or a classic fusion under an older band spelling, e.g. t(15;17)(q22;q12) |
  | several | as strong, but another fusion of the same bands is published at least half as often (see `Other_fusions`) |
  | limited | 3 or 4 publications |
  | variant | a translocation of three or more chromosomes with the two breaks of a well-known fusion that its simple exchange does not join, e.g. t(7;9;13;22)(q36;q34;q14;q11) |

- **Fusion frequency**: counts samples, not clones, and counts reciprocal derivatives once. By default every
  breakpoint spelling of a fusion is one row, and rearrangements without a published fusion are listed by their bands.
  `by = "breakpoint"` (`--fusion-frequency-by breakpoint`) gives one row per pair of bands. `samples` sets the
  denominator to all input samples, also those without a fusion.

#### Gene annotations

`--annotation` (`annotation =`) chooses the public annotation that gives gene coordinates, here and in the FISH decoder:

| Annotation | GRCh38 | hg19 | hg18 |
|---|---|---|---|
| `refgene` (default): UCSC refGene | yes | yes | yes |
| `refseq`: NCBI RefSeq, October 2023 | yes | yes | |
| `gencode`: GENCODE / Ensembl | v40 (Ensembl 106) | Ensembl 75 (gene set of GENCODE v19) | |
| `ucsc`: UCSC Genes (knownGene) | | yes | yes |

`Rscript main.R --list-annotations` lists them. No annotation is shipped for hg17 or for builds you add, so genes are
placed at their HGNC band there. Your own genes work with any build:

| Your list | Option | Columns |
|---|---|---|
| Gene coordinates | `--gene-list my_genes.txt`, `--gene-list-mode append` or `replace` | `symbol`, `chr`, `start`, `end` |
| Cancer genes | `--cancer-genes my_cancer_genes.txt`, `--cancer-genes-mode append` or `replace` | `symbol`; optional `role` (oncogene, tsg, both or fusion), `chr`, `start`, `end` |

#### Sources of the cancer genes

`Builds/genes/cancer_genes.txt` (889 genes) is built by `tools/build_cancer_genes.py` and names the sources of each gene:

| Source | Gives | Licence |
|---|---|---|
| `uniprot`: UniProt 2026_04 keywords Proto-oncogene and Tumor suppressor | role | CC BY 4.0 |
| `tcga`: oncogenic signalling pathways, Sanchez-Vega et al., Cell 2018 | role | table from maftools (MIT) |
| `drivers`: TCGA driver genes, Bailey et al., Cell 2018 | role | table from oncoref (Apache 2.0) |
| `civic`: CIViC, 1 October 2026 | clinical evidence | CC0 |
| `mitelman`: genes of well-published fusions | fusion | see below |

A role is what the sources say, not a judgement for one tumour type: NOTCH1 is a tumour suppressor here, though it is
an oncogene in T-ALL. Use `--cancer-genes` to change a role or to add a gene.

#### Rebuilding the tables

Rebuild the fusion table from a newer Mitelman export with `python3 tools/build_fusion_table.py <mitelman_dir>`.
`tools/build_gene_tables.py` rebuilds the annotations and lists their download addresses.
Tests: `Rscript tests/gene_report/test_gene_report.R`.

## FISH (ish) Decoding

`modules/fishparser.R` decodes the FISH part of a karyotype (everything from `ish` or `nuc ish` onward)
into a table with one row per probe signal. The mixed-methods wrapper in `CytoConverter()` calls it for
ish / nuc ish sections and returns the table as `result$Fish_table`. It can also be used on its own:

```r
fish <- modules::use("modules/fishparser.R")
fish$DecodeFISH("46,XY,t(9;22)(q34;q11.2)[20].nuc ish(ABL1,BCR)x3(ABL1 con BCRx2)[150/200]",
                sample = "CML1", build = "GRCh38")$Fish_table
```

Sex chromosome expectations come from a leading sex complement ("46,XY."); without it X and Y probes get
Expected NA. `fish$set_fish_data_dir()` points the decoder at another copy of `Builds/`.

Columns: Sample ID, Population, Mode (`nuc ish` or `ish`), Aberration, Probe (as written), Gene, Chr, Start, End,
Resolved By, Signal, Copies, Expected, Call (Gain, Loss, Normal, Fusion, Split (rearranged), Amplification,
Present, Translocated ...), Partner, Cells, Percent, Note.

Probe names are resolved for the build selected in options:

| Source | File | Example |
|---|---|---|
| Curated FISH probe names | `Builds/genes/fish_probes_curated.txt` | TEL -> ETV6, D7S486 -> 7q31.2, DYZ1 -> Yq12 |
| Centromere, paint and subtelomere patterns | built in | D7Z1, CEP17, CEPX, wcp7, pcp7q, 7qter |
| HGNC approved, previous and alias symbols | `Builds/genes/gene_aliases.txt.gz` | MLL -> KMT2A, EVI1 -> MECOM |
| Gene coordinates per build (UCSC refGene) | `Builds/genes/genes_<build>.txt.gz` | GRCh38, hg19, hg18 |
| IG and TR loci (not in refGene) | `Builds/genes/fish_loci_coordinates.txt` | IGH, IGK, IGL, TRA, TRB, TRG, TRD |
| Cytoband fallback | `Builds/cytoBand_<build>.txt` | gene's HGNC band, or the band written before the probe |

User lists and builds (call before decoding; they last for the R session):

```r
fish$set_gene_list("my_genes.txt", mode = "append", build = "GRCh38")  # or mode = "replace"
fish$set_probe_list("my_probes.txt", mode = "append")
fish$set_cytoband("T2T-CHM13", "cytoBand_chm13.txt")   # then DecodeFISH(..., build = "T2T-CHM13")
fish$reset_user_lists()
```

A gene list is tab-delimited with columns symbol, chr, start, end and optional strand, band and
aliases (separated by `|`). In append mode a listed symbol replaces the default gene of that name;
in replace mode only the user list has coordinates, and other genes fall back to their HGNC band.
`build = "*"` (the default) applies the list to every build, so give the build when the coordinates
belong to one. A probe list has columns probe, kind (gene, sts, band or centromere), target and note.

hg17 has no gene coordinate table yet, so genes are placed at their HGNC cytoband on the hg17 band table.
Rebuild the gene tables with `python3 tools/build_gene_tables.py <download_dir>` (sources are listed in the script).
Probes that cannot be resolved are reported in the error log.

## Additional Information

Builds are at 850 resolution and provided for human genome builds GRCh38, hg19, hg18, and hg17.
If desired, the user can supply their own list of cytobands to process as CytoConverter uses the 
bands at 850 resolution for build GRCh38 as default.

The function CytoConverter returns a list: `Result` (gains and losses), `Error_log` (errors and warnings), and,
depending on the options, the fusion tables above, `Method_table` and `Fish_table` (mixed-method results) and
`Tag_rules`. The main parameters are below; the roxygen block of `CytoConverter()` in `modules/cytoconverter.R`
documents them all.

- **in_data** - input karyotype or karyotype table (sample id, karyotype)
- **build** - GRCh38 (default), hg19, hg18, hg17, a build added with `add_build()`, or a cytoBand-format file
- **count_fusions** - rebuild the abnormal chromosomes and return the fusion tables (default: FALSE)
- **constitutional** - constitutional analysis (default: TRUE; main.R uses FALSE for cancer karyotypes)
- **guess** - guess ambiguous regions (default: FALSE; main.R uses TRUE)
- **mixed_methods**, **segments** - "auto" (default), TRUE or FALSE; see the main.R `--mixed` and `--segments` options
- **band_range** - "first" (default) or "second"
- **tag_rules**, **gene_list**, **probe_list** - your own fusion tag rules and FISH lists

```r
result <- CytoConverter(in_data)
result$Result      # gains and losses
result$Error_log   # errors and warnings
```

The Result table has the sample id with its clone number (`Sample1_1`, `Sample1_2` ...), the chromosome, the start
and end coordinate of a gain or loss, Gain or Loss, and the cells of the clone out of the cells of the sample
("unknown" when the karyotype gives no cell counts). The first two rows below are from
`47,XY,+8[12]/46,XY,del(7)(q22)[5]/46,XY[3]`.

### Example Output Format

**Gains and losses (Result, main.R output):**
```
Sample1_1	chr8	0	145138636	Gain	12 of 20
Sample1_2	chr7	98400000	159345973	Loss	5 of 20
DEF_1	chr10	17300000	133797422	Gain	unknown
```

**Fusion table (Fusion_table, `<output>_fusion_table.tsv` with `-f`):**
```
Sample ID	Chr	Start	End	Type	Tags
Sample1_1	chr9	0	127500000	#translocation_balanced|chrom_1	event=t;product=derivative;role=partner;...;group=exchange
Sample1_1	chr22	17400000	50818468	#translocation_balanced|chrom_1	event=t;product=derivative;role=partner;...;group=exchange
```

### Visualization Functions

Built-in functions are provided to create graphs displaying samples with gains, losses, and fusions:

#### Standard Plotting
- **plot_cyto_graph()** - Standard plotting for gains and losses
- **cyto_graph()** - Data preparation for standard plotting

#### Fusion-Specific Plotting  
- **plot_cyto_graph_fusion()** - Specialized plotting for fusion data with enhanced visualization
- **cyto_graph_fusion()** - Data preparation for fusion plotting with additional fusion metadata

#### Parameters for Plotting Functions
- **cyto_list** - table output from CytoConverter
- **list_from_cyto** - output from cyto_graph (unnecessary if cyto_list is used)
- **ref_list** - sets reference to use for plotting coordinates, default is GRCh38
- **ylabel** - option to enable or disable printing sample names on the graph
- **include_normals_graph** - option to include normal samples in fusion graphs (fusion plotting only)
- **chromosome_pictures** - draw banded chromosome pictures along the x axis

## Documentation

For comprehensive documentation, please refer to these additional resources:

### 📚 **[API Reference](API_REFERENCE.md)**
Complete function reference with detailed parameters, examples, and usage patterns for all CytoConverter functions.

### ⚙️ **[Configuration Guide](CONFIGURATION.md)**  
Detailed guide for configuring CytoConverter for different analysis scenarios including constitutional vs somatic analysis, fusion detection, and parameter optimization.

### 🏷️ **[Fusion Tags Lookup](FUSION_TAGS.md)**
Comprehensive reference for fusion tag classification system used to identify and categorize chromosomal fusions and structural aberrations.

### 📁 **Module Documentation**
Individual R module files contain detailed roxygen documentation:
- `modules/cytoconverter.R` - Main function documentation
- `modules/methods.R` - Mixed-method results, segments and band normalisation
- `modules/rowparser.R` - Row parsing logic
- `modules/colparser.R` - Column parsing functions
- `modules/utils.R` - Utility functions
- `modules/merge.R` - Interval merging functions
- `modules/gainlossfusion.R` - Gain/loss and legacy fusion functions
- `modules/fusionpaths.R` - Rebuilt chromosomes, junctions and breakpoints
- `modules/fusiontags.R`, `modules/fusion_colors.R` - Fusion tags and graph colours
- `modules/fishparser.R` - FISH decoder
- `modules/genefusions.R` - Cancer genes, likely gene fusions and fusion frequencies
- `modules/builds.R` - Builds
- `cluster_cytoconverter.R`, `cluster_example.R`, `plot_*.R` - Clustering and graphs

### 🔧 **Installation & Troubleshooting**
See the [Installation Troubleshooting](#installation-troubleshooting) section above for common installation issues and solutions.

