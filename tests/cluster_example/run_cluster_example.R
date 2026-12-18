# Example for cluster_cytoconverter(): 210 single-clone Mitelman karyotypes,
# 30 from each of seven cancer types, run through CytoConverter with fusions,
# then clustered on gains, losses and fusion breakpoints.
#
# Rscript main.R -i tests/cluster_example/mitelman_cohort_input.tsv -o <dir>/cohort.tsv -f
# Rscript tests/cluster_example/run_cluster_example.R <dir>
args <- commandArgs(TRUE)
dir <- if (length(args)) args[1] else "tests/cluster_example/results"
source("cluster_cytoconverter.R")
gl  <- read.delim(file.path(dir, "cohort.tsv"), header = FALSE, stringsAsFactors = FALSE)
fus <- read.delim(file.path(dir, "cohort_fusion_table.tsv"), check.names = FALSE, stringsAsFactors = FALSE)
# cancer type: from the annotation file, or, when it is missing, looked up in
# the Mitelman export by RefNo and CaseNo (the sample ids are MIT<RefNo>_<CaseNo>)
ann_file <- "tests/cluster_example/mitelman_cohort_annotation.tsv"
ann <- if (file.exists(ann_file)) {
    read.delim(ann_file, check.names = FALSE, stringsAsFactors = FALSE)
} else {
    source("tests/cluster_example/mitelman_annotation.R")
    ids <- read.delim("tests/cluster_example/mitelman_cohort_input.tsv", header = FALSE, stringsAsFactors = FALSE)[[1]]
    a <- mitelman_annotation(ids)[, c("Sample ID", "Cancer type")]
    write.table(a, ann_file, sep = "\t", quote = FALSE, row.names = FALSE)
    a
}
k <- length(unique(ann[["Cancer type"]]))

runs <- list(
    samples           = list(cluster_regions = FALSE, features = c("gainloss", "fusion_table", "fusion")),
    breakpoints_only  = list(cluster_regions = FALSE, features = c("gainloss", "fusion")),
    samples_regions   = list(cluster_regions = TRUE,  features = c("gainloss", "fusion_table", "fusion")),
    gainloss_only     = list(cluster_regions = FALSE, features = "gainloss")
)
summary <- NULL
for (nm in names(runs)) {
    r <- runs[[nm]]
    cl <- cluster_cytoconverter(gl, fus, ann, features = r$features, cluster_regions = r$cluster_regions,
                                k = k, file = file.path(dir, paste0("cohort_clusters_", nm, ".png")),
                                title = paste0("Mitelman cohort (7 cancer types x 30 cases): ",
                                               paste(r$features, collapse = " + "),
                                               if (r$cluster_regions) ", samples and regions clustered" else ", samples clustered"))
    ari <- adjusted_rand_index(cl$clusters, cl$annotation[["Cancer type"]])
    summary <- rbind(summary, data.frame(run = nm, features = paste(r$features, collapse = "+"),
                                         clusters = k, adjusted_rand_index = round(ari, 3)))
    if (nm == "samples") {
        out <- data.frame("Sample ID" = cl$samples, Cluster = cl$clusters, cl$annotation, check.names = FALSE)
        write.table(out, file.path(dir, "cohort_clusters.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
        tab <- as.data.frame.matrix(table(cl$annotation[["Cancer type"]], cl$clusters))
        write.table(cbind("Cancer type" = rownames(tab), tab), file.path(dir, "cohort_cluster_by_type.tsv"),
                    sep = "\t", quote = FALSE, row.names = FALSE)
        print(tab)
    }
}
print(summary)
write.table(summary, file.path(dir, "cohort_cluster_summary.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

# clustering methods and modalities compared (agreement with cancer type)
cmp <- NULL
# add a row to the comparison: setting label and the result's adjusted Rand index
add <- function(label, cl) cmp <<- rbind(cmp, data.frame(setting = label,
    adjusted_rand_index = round(adjusted_rand_index(cl$clusters, cl$annotation[["Cancer type"]]), 3)))
for (a in c("hierarchical", "kmeans", "pam"))
    add(paste("all three blocks,", a), cluster_cytoconverter(gl, fus, ann, k = k, algorithm = a,
        file = file.path(dir, paste0("cohort_clusters_", a, ".png")),
        title = paste("Mitelman cohort: all blocks,", a)))
for (m in c("complete", "average"))
    add(paste("all three blocks, hierarchical", m), cluster_cytoconverter(gl, fus, ann, k = k, method = m, file = NULL))
sep <- cluster_cytoconverter(gl, fus, ann, k = k, combine = "separate",
                             file = file.path(dir, "cohort_clusters_separate.png"), title = "Mitelman cohort")
for (f in names(sep)) add(paste(f, "alone"), sep[[f]])
add("gainloss + fusion_table (all blocks drawn)",
    cluster_cytoconverter(gl, fus, ann, k = k, features = c("gainloss", "fusion_table"),
                          show = c("gainloss", "fusion_table", "fusion"),
                          file = file.path(dir, "cohort_clusters_gainloss_fusiontable.png"),
                          title = "Mitelman cohort: clustered on gains/losses and fusion table, breakpoints shown"))
print(cmp)
write.table(cmp, file.path(dir, "cohort_cluster_methods.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
