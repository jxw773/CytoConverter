# Example for cluster_cytoconverter() on a whole database: every leukemia and
# lymphoma case in the Mitelman database (about 54,000 karyotypes), run
# through CytoConverter with fusions, then clustered by k-means on gains,
# losses, fusion-table segments and fusion breakpoints.
#
# 1. input and annotation (downloads the Mitelman export):
#    Rscript -e 'source("tests/cluster_example/mitelman_leukemia_lymphoma.R"); x <- mitelman_leukemia_lymphoma();
#                write.table(x$input, "<dir>/input.tsv", sep="\t", quote=FALSE, row.names=FALSE, col.names=FALSE);
#                write.table(x$annotation, "<dir>/annotation.tsv", sep="\t", quote=FALSE, row.names=FALSE)'
# 2. CytoConverter (split the input to run the parts in parallel, then join the outputs):
#    Rscript main.R -i <dir>/input.tsv -o <dir>/leuk.tsv -f -q
# 3. Rscript tests/cluster_example/run_leukemia_lymphoma.R <dir> [k]
#
# Each case is represented by its first (stemline) clone.
args <- commandArgs(TRUE)
dir <- if (length(args)) args[1] else "tests/cluster_example/leukemia_lymphoma"
k <- if (length(args) > 1) as.integer(args[2]) else 12
source("cluster_cytoconverter.R")
# read a tab-delimited file of the run folder
rd <- function(f, ...) utils::read.delim(file.path(dir, f), stringsAsFactors = FALSE, quote = "",
                                         encoding = "UTF-8", check.names = FALSE, ...)
gl  <- rd("leuk.tsv", header = FALSE)
fus <- rd("leuk_fusion_table.tsv")
ann <- rd("annotation.tsv")
gl  <- gl[grepl("_1$", gl[[1]]), ]
fus <- fus[grepl("_1$", fus[[1]]), ]

# second strip: the most common cancer types, the rest as "Other"
top <- names(sort(table(ann[["Cancer type"]]), decreasing = TRUE))[1:10]
ann[["Cancer type (10 most common)"]] <- ifelse(ann[["Cancer type"]] %in% top, ann[["Cancer type"]], "Other")
ann[["Cancer type (10 most common)"]] <- factor(ann[["Cancer type (10 most common)"]], levels = c(top, "Other"))
grp_order <- c("Acute myeloid leukemia", "Acute undifferentiated/biphenotypic leukemia", "Chronic myeloid leukemia",
               "Precursor lymphoblastic leukemia/lymphoma", "Mature B-cell neoplasm", "Mature T/NK-cell neoplasm",
               "Hodgkin lymphoma")
ann[["Cancer group"]] <- factor(ann[["Cancer group"]], levels = grp_order)
a2 <- ann[, c("Sample ID", "Cancer group", "Cancer type (10 most common)")]

no_change <- setdiff(ann[["Sample ID"]], unique(sub("_1$", "", c(gl[[1]], fus[[1]]))))
cat(length(no_change), "cases with no gain, loss or rebuilt chromosome in the stemline (normal or unparsed)\n")

# clusters are saved to leukemia_lymphoma_clusters.tsv; when that file is
# there they are reused (k-means takes about 12 minutes on this cohort)
saved <- file.path(dir, "leukemia_lymphoma_clusters.tsv")
reuse <- file.exists(saved) && !identical(Sys.getenv("RECLUSTER"), "1")
t0 <- Sys.time()
cl <- if (reuse) {
    sc <- rd("leukemia_lymphoma_clusters.tsv")
    list(all_clusters = stats::setNames(sc$Cluster, sc[["Sample ID"]]))
} else cluster_cytoconverter(gl, fus, a2, features = c("gainloss", "fusion_table", "fusion"),
                            algorithm = "kmeans", k = k, nstart = 5, bin_size = 10e6, max_rows = 3000,
                            file = file.path(dir, "leukemia_lymphoma_clusters.png"), width = 2600, height = 2000,
                            title = paste0("Mitelman leukemias and lymphomas (", format(nrow(ann), big.mark = ","),
                                           " cases): k-means, ", k, " clusters"))
cat("clustered in", format(Sys.time() - t0), "\n")
all_cl <- cl$all_clusters
ga <- ann[["Cancer group"]][match(names(all_cl), ann[["Sample ID"]])]
ta <- ann[["Cancer type"]][match(names(all_cl), ann[["Sample ID"]])]
ari_g <- adjusted_rand_index(all_cl, ga); ari_t <- adjusted_rand_index(all_cl, ta)
cat("adjusted Rand index vs cancer group:", round(ari_g, 3), " vs cancer type:", round(ari_t, 3), "\n")

out <- data.frame("Sample ID" = names(all_cl), Cluster = all_cl, "Cancer group" = ga, "Cancer type" = ta,
                  check.names = FALSE)
write.table(out, file.path(dir, "leukemia_lymphoma_clusters.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
tab <- as.data.frame.matrix(table(ga, all_cl))
write.table(cbind("Cancer group" = rownames(tab), tab), file.path(dir, "leukemia_lymphoma_cluster_by_group.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)
print(tab)
# the three most common cancer types in each cluster
tops <- do.call(rbind, lapply(sort(unique(all_cl)), function(c) {
    t <- sort(table(ta[all_cl == c]), decreasing = TRUE)
    data.frame(Cluster = c, Cases = sum(all_cl == c),
               "Most common types" = paste0(names(t)[1:min(3, length(t))], " (",
                                           round(100 * t[1:min(3, length(t))] / sum(t)), "%)", collapse = "; "),
               check.names = FALSE)
}))
write.table(tops, file.path(dir, "leukemia_lymphoma_cluster_types.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
print(tops, right = FALSE)

# every sample: the heatmap with each row averaging the samples it covers,
# and the share of each cluster with each change
t0 <- Sys.time()
allr <- cluster_cytoconverter(gl, fus, a2, features = c("gainloss", "fusion_table", "fusion"),
                              clusters = all_cl, rows = "binned", n_rows = 1500, bin_size = 10e6,
                              file = file.path(dir, "leukemia_lymphoma_clusters_all_samples.png"), width = 2600, height = 2000,
                              title = paste0("Mitelman leukemias and lymphomas: all ", format(length(all_cl), big.mark = ","),
                                             " cases, k-means, ", k, " clusters"))
plot_cluster_frequencies(allr, label_by = "Cancer type (10 most common)",
                         file = file.path(dir, "leukemia_lymphoma_cluster_frequencies.png"),
                         title = paste0("Mitelman leukemias and lymphomas: gains, losses and breakpoints in each of ", k, " clusters"))
cat("all-sample views in", format(Sys.time() - t0), "\n")
