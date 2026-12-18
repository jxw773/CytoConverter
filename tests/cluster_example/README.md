# Cohort clustering example

`cluster_cytoconverter.R` (repository root) is a stand-alone helper, not part
of `CytoConverter()`. It reads the gain/loss output and the fusion table of a
CytoConverter run, builds one profile per sample over 5 Mb genome bins (net
copy change; every fusion-table segment by rearrangement type; fusion
breakpoints), clusters the samples and optionally the
regions (cosine distance, Ward linkage, the two blocks weighted equally) and
draws a heatmap with side colour keys for independent variables such as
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
index of 0.33 using gains, losses, the whole fusion table and breakpoints,
0.28 with gains, losses and breakpoints, and 0.11 with gains and losses only. Translocation-defined types (CML, APL, Ewing sarcoma, follicular
lymphoma) form their own clusters; myeloma and meningioma partly do; CLL and
the cases with few changes share one large cluster.
