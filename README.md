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

For fusion analysis (requires R environment):
```r
source("modules/cytoconverter.R")
data <- read.table("cyto_fusion_examples.txt", sep="\t", header=FALSE)
result <- CytoConverter(data, count_fusions = TRUE)
write.table(result$Results, "fusion_results.txt", sep="\t", quote=FALSE)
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

The code has been split into multiple "modules" and structured as follows.

- **cytoconverter.R**: includes the main entrypoint for CytoConverter. 
- **rowparser.R**: includes control flow for parsing rows of a karyotype table.
- **colparser.R**: includes control flow for parsing each cell line or component of a karyotype. 
- **merge.R**: includes helper functions for handling and merging intervals.
- **mergefusions.R**: includes specialized merge functions for fusion data and structural rearrangements.
- **gainlossfusion.R**: includes functions for detecting and classifying gains, losses, and fusion events.
- **utils.R**: includes utility functions.  
- **cytobands.R**: includes a function for getting cytobands for translocations and insertions.  

### Additional Files
- **cyto_graph_fusion.R**: specialized plotting functions for fusion visualization
- **plot_cyto_graph.R**: standard plotting functions for gains and losses
- **FUSION_TAGS.md**: lookup document of the fusion tags (every key, value, rule and graph colour); regenerate with `Rscript main.R --tag-doc FUSION_TAGS.md`
- **modules/fusion_tag_rules.tsv**, **modules/fusion_tag_colors.tsv**: the active tag rules and graph colours (the originals are kept in `*_default.tsv`)
- **Fusion_tags_WIP.txt**: earlier notes on the legacy fusion types (the `#...` part of Type)  


```
   ┌────────────────────┐      ┌───────────────────────────┐
   │ cytoconverter.R    │      │ merge.R                   │
   │                    │      │                           │
   │    CytoConverter() │      │    insertSection()        │
   └───┬────────────────┘      │    deleteIntersections()  │
       │                       │    getContiguousSection() │
       │                       │    mergeAdjacentSections()│
       │                       │    mergeTable()           │
       │                       │    mergeDel()             │
   ┌───▼───────────┐           │    mergeDelmat()          │
   │ rowparser.R   ├───────────►    bigDelMerge()          │
   │               │           │    mergeDeletions()       │
   │    rowparse() │           └───────────────────────────┘
   └───┬────────┬──┘
       │        │              ┌──────────────────────┐
       │        └──────────────► utils.R              │
       │                       │                      │
       │                       │    positionSorter()  │
   ┌───▼────────────┐          │    mergeIntOverlap() │
   │ colparser.R    ├──────────►    detectAdd()       │
   │                │          └──────────────────────┘
   │     colparse() │
   └────────────┬───┘          ┌───────────────────┐
                │              │ cytobands.R       │
                └──────────────►                   │
                               │    getCytoBands() │
                               └───────────────────┘

   ┌─────────────────────────────────────────────────────────┐
   │ Fusion Detection & Analysis Modules                     │
   ├─────────────────────────────────────────────────────────┤
   │ gainlossfusion.R        │ mergefusions.R                │
   │                         │                               │
   │   gainloss()            │   insertSection_Fus()         │
   │   fusion()              │   deleteIntersections_Fus()   │
   │                         │   mergeAdjacentSections_Fus() │
   │                         │   mergeTable_Fus()            │
   └─────────────────────────────────────────────────────────┘

   ┌─────────────────────────────────────────────────────────┐
   │ Visualization Modules                                   │
   ├─────────────────────────────────────────────────────────┤
   │ cyto_graph_fusion.R     │ plot_cyto_graph.R             │
   │                         │                               │
   │   cyto_graph_fusion()   │   plot_cyto_graph()           │
   │                         │                               │
   └─────────────────────────────────────────────────────────┘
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

When fusion analysis is enabled, CytoConverter outputs additional information about detected fusions:

- **Fusion Type Classification** - Each fusion is tagged with its specific type (e.g., `#translocation_balanced`, `#derivative_chrom`, `#ring_chrom`)
- **Chromosomal Breakpoints** - Precise genomic coordinates of fusion breakpoints
- **Fusion Partners** - Identification of chromosomes involved in each fusion
- **Fusion Orientation** - Direction and orientation of fused segments

### Using Fusion Analysis

To enable fusion detection and analysis:

```r
# Enable fusion counting and analysis
result <- CytoConverter(input_data, count_fusions = TRUE)

# Access fusion-specific results
fusion_table <- result$Results[grepl("#", result$Results$Type), ]

# Plot fusion data using fusion-specific plotting
plot_result <- cyto_graph_fusion(fusion_table, ref_list = "GRCh38")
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

Gene lists have the columns `symbol, chr, start, end` and optional `band, aliases` (aliases separated by `|`); probe lists have `probe, kind, target, note` (kind: gene, sts, band or centromere). They need the FISH decoder (modules/fishparser.R, or the file in `CYTOCONVERTER_FISH_DECODER`). With an added build, genes without coordinates for it are placed by their band. The web app takes a build file, a gene list and a probe list under the build choice, for that session only.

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

Legends show the full name of each tag value (its vocabulary description). `--chromosome-pictures` adds banded chromosome pictures along the axis of the gain/loss and fusion graphs, and `--cohort-ideogram` draws `<output>_cohort_ideogram.png`: every chromosome as a banded ideogram with the share of samples with a loss (left), a gain (right) and a fusion breakpoint (stacked by tag; `--cohort-fusions segments` counts every section of the rebuilt chromosomes instead of the junction ends), as in the Mitelman database cohort summaries (`plot_cohort_ideogram()` in `plot_cohort_ideogram.R`; also a download in the web app).

Without `--confirm` the reset options only print a warning and change nothing. Rule files have the columns `rule, match, key, value, description`; colour files have `key, value, color`. The web app has the same options under "Fusion tags": rules and colours uploaded there apply to that session only. `cluster_cytoconverter()` takes `category_key` (cluster on a tag key) and `color_key` (default `detail` when the fusion table has Tags).

To cluster your own cohort in one step (CytoConverter, clustering, tables and figures), use `run_cluster_example()` in `cluster_example.R`, or `Rscript cluster_example.R -i karyotypes.tsv -a annotation.tsv -o out_dir` (see `tests/cluster_example/README.md`).

### Fusion Visualization

CytoConverter provides specialized visualization capabilities for fusion data:

- **cyto_graph_fusion()** - Creates fusion-specific plots highlighting structural rearrangements
- **Fusion-specific color coding** - Different colors for different types of fusions
- **Breakpoint visualization** - Precise marking of fusion breakpoints on chromosome plots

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

The function CytoConverter will output a list with the first element being the results table and 
the second element being the error and warning table. 

CytoConverter has multiple parameters:

- **in_data** - input karyotype or karyotype table
- **build** - a string of the build used for reference containing chromosome, chromosome position,
corresponding cytoband, and staining pattern (GRCh38, hg19, hg18, hg17). This parameter is set to
GRCh38 by default.
- **count_fusions** - boolean flag to enable fusion detection and analysis (default: FALSE)
- **constitutional** - boolean flag for constitutional analysis (default: TRUE)
- **guess** - boolean flag to enable guessing of ambiguous regions (default: FALSE)

To access each of the elements, place the result into an R variable like so:

```
Variable_name <- CytoConverter(in_data);
```

To get the results table use ```Variable_name$Results```
To get the error log use ```Variable_name$Error_log```

The results table consists of the sample name followed by the clone line number, the start genomic
coordinate of a gain or loss, the end coordinate of a gain or loss, an indicator if the sample is a
gain, loss, or fusion type, and the number of cells in a clone out of the total cells in a sample.

### Example Output Format

**Standard Gains/Losses Output:**
```
Sample1	1	156040896	156598415	Gain	1/10
Sample1	2	chr7	38245000	95496748	Loss	1/10  
Sample2	1	chr12	57900000	133275309	Gain	3/15
```

**Fusion Analysis Output (when count_fusions=TRUE):**
```
Sample1	1	chr9	130854089	130920000	#translocation_balanced|fus_1	1/10
Sample1	1	chr22	23500000	23632600	#translocation_balanced|fus_2	1/10
Sample2	1	chr10	42300000	42400000	#derivative_chrom|fus_1	2/15
```

For fusion analysis, additional columns may include fusion type classifications (marked with # symbols)
and breakpoint information for structural rearrangements.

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
- `modules/rowparser.R` - Row parsing logic
- `modules/colparser.R` - Column parsing functions  
- `modules/utils.R` - Utility functions
- `modules/merge.R` - Interval merging functions
- `modules/gainlossfusion.R` - Fusion detection functions

### 🔧 **Installation & Troubleshooting**
See the [Installation Troubleshooting](#installation-troubleshooting) section above for common installation issues and solutions.

