# Cohort clustering example

`cluster_cytoconverter.R` (repository root) is a stand-alone helper, not part
of `CytoConverter()`. It reads the gain/loss output and the fusion table of a
CytoConverter run, builds one profile per sample over 5 Mb genome bins (net
copy change; every fusion-table segment by rearrangement type; fusion
breakpoints), clusters the samples and optionally the
regions and draws a heatmap with side colour keys for independent variables such as
cancer type. The variables must be in its input (`annotation`).

For this example only, `run_cluster_example.R` takes the cancer types from
`mitelman_cohort_annotation.tsv`, or, when that file is missing, looks them up
in the public Mitelman export by RefNo and CaseNo (the ids are
`MIT<RefNo>_<CaseNo>`) with `mitelman_annotation.R` and writes the file.

Example cohort: 210 single-clone karyotypes from the Mitelman Database of
Chromosome Aberrations and Gene Fusions in Cancer (Mitelman F, Johansson B,
Mertens F, eds., https://mitelmandatabase.isb-cgc.org, export of October 2026),
30 drawn at random (seed 7) from each of seven cancer types: CML t(9;22),
AML M3 (APL), multiple myeloma, meningioma, Ewing sarcoma, follicular lymphoma
and CLL. Cases with markers, `?` or a normal karyotype were left out.

```
Rscript main.R -i tests/cluster_example/mitelman_cohort_input.tsv -o <dir>/cohort.tsv -f
Rscript tests/cluster_example/run_cluster_example.R <dir>
```

Cut into seven clusters, the samples match cancer type with an adjusted Rand
index of 0.31 using gains, losses, the whole fusion table and breakpoints,
0.28 with gains, losses and breakpoints, and 0.14 with gains and losses only. Translocation-defined types (CML, APL, Ewing sarcoma, follicular
lymphoma) form their own clusters; myeloma and meningioma partly do; CLL and
the cases with few changes share one large cluster.

## Your own cohort: run_cluster_example()

`cluster_example.R` (repository root) runs the whole example as one function
with your own inputs: karyotypes (or a finished CytoConverter run) and an
annotation in; clusters, tables and figures out.

```r
source("cluster_example.R")
res <- run_cluster_example("my_karyotypes.tsv", annotation = "my_annotation.tsv",
                           out_dir = "my_clusters", k = 6, algorithm = "kmeans")
```

```
Rscript cluster_example.R -i my_karyotypes.tsv -a my_annotation.tsv -o my_clusters -k 6
Rscript cluster_example.R -g run.tsv -f run_fusion_table.tsv -a my_annotation.tsv -o my_clusters
Rscript cluster_example.R --example --compare     # this folder's 210-case cohort
Rscript cluster_example.R --help
```

- `input`: a file (sample id, karyotype; no header), a data frame or a named
  vector of karyotypes. Or skip CytoConverter with `gainloss` and
  `fusion_table` from an earlier run (`main.R -o x.tsv -f`).
- `annotation`: sample id first, then any variables (each a colour strip).
  `label` picks the one the clusters are scored against (default the first
  variable); `k` defaults to its number of values. With more than `top_n`
  values a "Top n" strip is added.
- `features`, `algorithm`, `clones` (merge, stemline or separate), `build`,
  `cytoconverter_args` (e.g. `list(gene_list = ..., tag_rules = ...)`), and any
  `cluster_cytoconverter()` argument (`bin_size`, `method`, `distance`,
  `max_rows`, `color_key`, `category_key`, ...).
- `compare = TRUE` also scores the algorithms, linkages and feature sets.

Writes `<prefix>.tsv` and `_fusion_table.tsv` (the CytoConverter run),
`_clusters.png` and `.tsv`, `_cluster_by_label.tsv`, `_cluster_labels.tsv`
(three most common labels per cluster), `_cluster_frequencies.png`,
`_clusters_all_samples.png` (when `max_rows` samples the heatmap) and
`_methods.tsv`. It returns the same tables, the adjusted Rand index and the
clustering result. On the example it gives the numbers above (Ward 0.31,
k-means 0.40).

## Options

- `features`: any of `gainloss`, `fusion_table`, `fusion` (breakpoints) to
  cluster on; `show` picks the blocks drawn (cluster on some, show all).
- `combine = "separate"`: one clustering and heatmap per feature.
- `algorithm`: `hierarchical` (hclust, `method` = ward.D2, complete, average,
  ...), `kmeans` or `pam`; `distance`: cosine (default) or any `dist()` method.
- Colours follow CytoConverter's graphs: gain red, hemizygous loss blue,
  homozygous loss orange, and each fusion type in the fusion graph's colour.

`cohort_cluster_methods.tsv` compares them on this cohort (adjusted Rand
index with cancer type): k-means 0.40, PAM 0.35, Ward 0.31, complete 0.21,
average 0.00 (one giant cluster); breakpoints alone 0.31, fusion table alone
0.27, gains and losses alone 0.14.

## All Mitelman leukemias and lymphomas

`mitelman_leukemia_lymphoma.R` takes every leukemia and lymphoma case from the
Mitelman export (morphology groups 10, 11, 12, 16, 18, 19, 20; MDS, MPN and
plasma cell neoplasms left out): 53,747 cases, first investigation of each.
`run_leukemia_lymphoma.R` clusters their stemline clones by k-means
(`max_rows` draws 3,000 rows sampled within clusters; k-means needs no
sample distance matrix, so it fits in memory). The steps are listed at the top
of the script. CytoConverter takes about 35 minutes for the whole set on 4
cores, and the clustering about 12 minutes.

With 12 clusters, cytogenetic subtypes come out as their own clusters: APL
t(15;17) (cluster 9, 86% APL), AML with t(8;21), often with loss of a sex
chromosome (cluster 7, 61% FAB M2), AML with inv(16) (cluster 11, 59% FAB M4),
CML and Ph+ ALL with t(9;22) (cluster 2), lymphomas with t(14;18) and other
14q32 translocations (cluster 3), high hyperdiploid ALL with gains across
the genome (cluster 4), trisomy 8 (cluster 8), 6q deletions (cluster 10),
9p loss with loss of Y (cluster 12) and 11q23 rearrangements (cluster 5).
Cases with few or scattered changes share one large cluster (20,409 cases).
Agreement with the broad cancer group is low (adjusted Rand index 0.085; 0.068
with the cancer type), because the same changes, such as t(9;22), +8 or -7,
occur across groups.

`leukemia_lymphoma_clusters_all_samples.png` draws all 53,747 cases: samples
are ordered within each cluster and each pixel row averages about 36 of them.
`leukemia_lymphoma_cluster_frequencies.png` shows, per cluster, the share of
samples with a gain, a loss or a fusion breakpoint along the genome.
