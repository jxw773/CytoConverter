# Cohort clustering in one call: karyotypes (or a finished CytoConverter run)
# and an annotation in, clusters, tables and figures out.
#
#   source("cluster_example.R")
#   res <- run_cluster_example("my_karyotypes.tsv", annotation = "my_annotation.tsv",
#                              out_dir = "my_clusters", k = 6)
#
# or from the shell (run from the repository root):
#
#   Rscript cluster_example.R -i my_karyotypes.tsv -a my_annotation.tsv -o my_clusters -k 6
#   Rscript cluster_example.R --example            # the 210-case Mitelman example
#
# Wraps cluster_cytoconverter() (cluster_cytoconverter.R); every argument it
# takes can be passed through `...`.

source("cluster_cytoconverter.R")

#' Run CytoConverter and cluster the cohort
#'
#' @param input karyotypes: a tab-delimited file (sample id, karyotype; no
#'   header), a two-column data frame or matrix, or a named character vector.
#'   NULL to start from a finished run (gainloss and fusion_table).
#' @param annotation sample variables drawn as colour strips and used to score
#'   the clusters: a tab-delimited file with a header or a data frame. The
#'   first column is the sample id (the karyotype id without the _1, _2 clone
#'   suffix); every other column is a variable. NULL draws no strips.
#' @param out_dir folder for the outputs (created). NULL writes nothing and
#'   draws on the open device.
#' @param k number of clusters; default the number of values of `label`, or 8
#' @param label annotation column that the clusters are compared with
#'   (adjusted Rand index and the cluster-by-label table); default the second
#'   column of the annotation
#' @param features any of "gainloss", "fusion_table", "fusion" (or
#'   "breakpoints": every new breakpoint of the Breakpoint_table)
#' @param algorithm "hierarchical", "kmeans" or "pam"
#' @param clones "merge" sums the clones of a case into one profile, "stemline"
#'   keeps only the first clone (id_1), "separate" keeps each clone as a row
#' @param build genome build: GRCh38, hg19, hg18, hg17, a build added with
#'   main.R --add-build, or a cytoBand-format file
#' @param gainloss,fusion_table a finished CytoConverter run when `input` is
#'   NULL: data frames or files (main.R -o <x>.tsv -f writes <x>.tsv and
#'   <x>_fusion_table.tsv)
#' @param cytoconverter_args further CytoConverter() arguments, e.g.
#'   list(gene_list = "genes.txt", tag_rules = "my_rules.tsv")
#' @param top_n with more than top_n label values, also draw a strip with the
#'   top_n most common and the rest as "Other"
#' @param compare also compare algorithms, linkages and feature sets
#'   (<prefix>_methods.tsv)
#' @param frequencies draw the share of each cluster with each change
#' @param all_samples when max_rows samples the heatmap, also draw every
#'   sample, n_rows pixel rows each averaging its samples
#' @param prefix file name prefix
#' @param title plot title (default from prefix, number of cases and k)
#' @param ... passed to cluster_cytoconverter(): bin_size, method, distance,
#'   cluster_regions, show, combine, max_rows, nstart, n_rows, color_key,
#'   category_key, width, height, seed, ...
#' @return invisibly, a list: clusters (sample, cluster, annotation),
#'   by_label (cluster-by-label counts), top_labels, ari, methods (when
#'   compare), result (cluster_cytoconverter's), gainloss, fusion_table and
#'   files (the files written)
run_cluster_example <- function(input = NULL, annotation = NULL, out_dir = "cluster_results", k = NULL,
                                label = NULL, features = c("gainloss", "fusion_table", "fusion"),
                                algorithm = c("hierarchical", "kmeans", "pam"),
                                clones = c("merge", "stemline", "separate"), build = "GRCh38",
                                gainloss = NULL, fusion_table = NULL, breakpoints = NULL, cytoconverter_args = list(),
                                top_n = 10, compare = FALSE, frequencies = TRUE, all_samples = TRUE,
                                prefix = "cohort", title = NULL, ...) {
    algorithm <- match.arg(algorithm); clones <- match.arg(clones)
    dots <- list(...)
    if (!is.null(out_dir)) dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
    out <- function(suffix) if (is.null(out_dir)) NULL else file.path(out_dir, paste0(prefix, suffix))
    files <- character(0)
    write_tsv <- function(x, suffix, ...) {
        if (is.null(out_dir)) return(invisible())
        f <- out(suffix)
        utils::write.table(x, f, sep = "\t", quote = FALSE, row.names = FALSE, ...)
        files <<- c(files, f)
    }
    read_tab <- function(x, header) {
        if (is.null(x) || is.data.frame(x) || is.matrix(x)) return(x)
        utils::read.delim(x, header = header, stringsAsFactors = FALSE, quote = "", check.names = FALSE,
                          encoding = "UTF-8")
    }

    # ---- 1. CytoConverter (or a finished run)
    if (!is.null(input)) {
        kar <- if (is.character(input) && length(input) == 1 && is.null(names(input)) && file.exists(input))
            read_tab(input, header = FALSE)
        else if (is.character(input)) {
            if (is.null(names(input))) stop("a karyotype vector needs sample ids as names")
            data.frame(names(input), unname(input), stringsAsFactors = FALSE)
        } else input
        kar <- as.matrix(as.data.frame(kar, stringsAsFactors = FALSE)[, 1:2])
        cat("CytoConverter:", nrow(kar), "karyotypes\n")
        cc <- modules::use("modules/cytoconverter.R")
        res <- do.call(cc$CytoConverter, c(list(kar, build = build, constitutional = FALSE, guess = TRUE,
                                                count_fusions = TRUE), cytoconverter_args))
        gainloss <- res[[1]]; fusion_table <- res$Fusion_table; breakpoints <- res$Breakpoint_table
        if (!is.null(out_dir)) {
            utils::write.table(gainloss, out(".tsv"), sep = "\t", quote = FALSE, row.names = FALSE, col.names = FALSE)
            files <- c(files, out(".tsv"))
            write_tsv(if (is.null(fusion_table)) data.frame() else fusion_table, "_fusion_table.tsv")
            if (NROW(breakpoints)) write_tsv(breakpoints, "_breakpoints.tsv")
            write_tsv(res[[2]], "_log.tsv", col.names = FALSE)
        }
    } else {
        if (is.null(gainloss)) stop("give input (karyotypes) or gainloss (a CytoConverter run)")
        gainloss <- read_tab(gainloss, header = FALSE)
        fusion_table <- read_tab(fusion_table, header = TRUE)
        breakpoints <- read_tab(breakpoints, header = TRUE)
    }
    if (!is.null(breakpoints) && nrow(breakpoints) == 0) breakpoints <- NULL
    if (!is.null(fusion_table) && nrow(fusion_table) == 0) fusion_table <- NULL
    gainloss <- as.data.frame(gainloss, stringsAsFactors = FALSE)
    if (clones == "stemline") {
        gainloss <- gainloss[grepl("_1$", gainloss[[1]]), , drop = FALSE]
        if (!is.null(fusion_table)) fusion_table <- fusion_table[grepl("_1$", fusion_table[[1]]), , drop = FALSE]
        if (!is.null(breakpoints)) breakpoints <- breakpoints[grepl("_1$", breakpoints[[1]]), , drop = FALSE]
    }

    # ---- 2. annotation and number of clusters
    ann <- read_tab(annotation, header = TRUE)
    if (!is.null(ann)) {
        ann <- as.data.frame(ann, stringsAsFactors = FALSE, check.names = FALSE)
        if (ncol(ann) < 2) stop("the annotation needs a sample id column and at least one variable")
        ann[[1]] <- as.character(ann[[1]])
        if (is.null(label)) label <- colnames(ann)[2]
        if (!label %in% colnames(ann)) stop("label '", label, "' is not an annotation column")
        vals <- ann[[label]]
        if (!is.numeric(vals) && length(unique(vals)) > top_n) {
            top <- names(sort(table(vals), decreasing = TRUE))[seq_len(top_n)]
            nm <- paste0("Top ", top_n)
            ann[[nm]] <- factor(ifelse(vals %in% top, vals, "Other"), levels = c(top, "Other"))
        }
    }
    if (is.null(k)) k <- if (!is.null(ann) && !is.numeric(ann[[label]])) length(unique(ann[[label]])) else 8
    ids <- if (!is.null(ann)) ann[[1]] else unique(sub("_[0-9]+$", "", gainloss[[1]]))
    if (is.null(title)) title <- paste0(prefix, " (", format(length(ids), big.mark = ","), " cases): ",
                                       paste(features, collapse = " + "), ", ", algorithm, ", ", k, " clusters")

    # ---- 3. cluster
    args <- c(list(gainloss, fusion_table, ann, features = features, algorithm = algorithm, k = k,
                   ref_list = build, merge_clones = clones != "separate", title = title,
                   file = out("_clusters.png"), breakpoints = breakpoints))
    args <- utils::modifyList(args, dots, keep.null = TRUE)
    t0 <- Sys.time()
    cl <- do.call(cluster_cytoconverter, args)
    out_png <- args$file
    cat("clustered in", format(Sys.time() - t0), "\n")
    if (!is.null(out_png)) files <- c(files, out_png)
    if (is.null(cl$all_clusters)) {   # combine = "separate": one result per feature
        return(invisible(list(result = cl, gainloss = gainloss, fusion_table = fusion_table, files = files)))
    }
    all_cl <- cl$all_clusters
    a_all <- if (!is.null(ann)) ann[match(if (clones == "separate") sub("_[0-9]+$", "", names(all_cl))
                                          else names(all_cl), ann[[1]]), -1, drop = FALSE] else NULL
    tab <- data.frame("Sample ID" = names(all_cl), Cluster = unname(all_cl), check.names = FALSE)
    if (!is.null(a_all)) tab <- cbind(tab, a_all, row.names = NULL)
    write_tsv(tab, "_clusters.tsv")

    # ---- 4. compare with the label
    ari <- NA; by_label <- NULL; tops <- NULL
    if (!is.null(a_all)) {
        lab <- a_all[[label]]
        ari <- adjusted_rand_index(all_cl, lab)
        cat("adjusted Rand index vs", label, ":", round(ari, 3), "\n")
        by_label <- as.data.frame.matrix(table(lab, all_cl))
        write_tsv(cbind(stats::setNames(data.frame(rownames(by_label)), label), by_label), "_cluster_by_label.tsv")
        tops <- do.call(rbind, lapply(sort(unique(all_cl)), function(c) {
            t <- sort(table(as.character(lab[all_cl == c])), decreasing = TRUE); n <- min(3, length(t))
            data.frame(Cluster = c, Cases = sum(all_cl == c),
                       "Most common" = paste0(names(t)[seq_len(n)], " (", round(100 * t[seq_len(n)] / sum(t)), "%)",
                                              collapse = "; "), check.names = FALSE)
        }))
        write_tsv(tops, "_cluster_labels.tsv")
    }

    # ---- 5. extra views
    sampled <- length(cl$samples) < length(all_cl)
    if (all_samples && sampled) {
        a2 <- args; a2$clusters <- all_cl; a2$rows <- "binned"
        a2$max_rows <- NULL; a2$file <- out("_clusters_all_samples.png")
        a2$title <- paste0(title, ", all cases")
        cl <- do.call(cluster_cytoconverter, a2)
        if (!is.null(out_dir)) files <- c(files, a2$file)
    }
    if (frequencies && "gainloss" %in% features) {
        lb <- if (!is.null(ann)) { s <- setdiff(colnames(ann)[-1], label); if (length(s)) s[length(s)] else label }
        plot_cluster_frequencies(cl, label_by = lb, file = out("_cluster_frequencies.png"),
                                 title = paste0(prefix, ": gains, losses and breakpoints in each of ", k, " clusters"))
        if (!is.null(out_dir)) files <- c(files, out("_cluster_frequencies.png"))
    }

    # ---- 6. methods and feature sets compared
    methods <- NULL
    if (compare && !is.null(a_all)) {
        score <- function(setting, ...) {
            a <- utils::modifyList(args, list(..., file = NULL))
            r <- do.call(cluster_cytoconverter, a)
            l <- a_all[[label]][match(names(r$all_clusters), names(all_cl))]
            methods <<- rbind(methods, data.frame(setting = setting,
                adjusted_rand_index = round(adjusted_rand_index(r$all_clusters, l), 3)))
        }
        for (a in c("hierarchical", "kmeans", "pam")) score(paste("all features,", a), algorithm = a)
        for (m in c("ward.D2", "complete", "average"))
            score(paste("all features, hierarchical", m), algorithm = "hierarchical", method = m)
        for (f in features) score(paste(f, "alone"), features = f, show = f)
        if (length(features) > 2) for (f in features)
            score(paste("without", f), features = setdiff(features, f), show = setdiff(features, f))
        print(methods, right = FALSE)
        write_tsv(methods, "_methods.tsv")
    }

    if (!is.null(by_label)) print(by_label)
    if (!is.null(tops)) print(tops, right = FALSE)
    if (length(files)) cat("wrote", length(files), "files to", out_dir, "\n")
    invisible(list(clusters = tab, by_label = by_label, top_labels = tops, ari = ari, methods = methods,
                   result = cl, gainloss = gainloss, fusion_table = fusion_table, files = files))
}

# ---- command line: Rscript cluster_example.R [options]
if (sys.nframe() == 0L) {
    opts <- list(
        optparse::make_option(c("-i", "--input"), help = "Karyotypes: tab-delimited sample id and karyotype, no header"),
        optparse::make_option(c("-g", "--gainloss"), help = "Instead of --input: a CytoConverter output (main.R -o)"),
        optparse::make_option(c("-f", "--fusion-table"), dest = "fusion_table",
                              help = "With --gainloss: its fusion table (main.R -f writes <output>_fusion_table.tsv)"),
        optparse::make_option("--breakpoints", dest = "breakpoints",
                              help = "With --gainloss: its breakpoint table (main.R -k writes <output>_breakpoints.tsv); the breakpoints feature then counts every new breakpoint"),
        optparse::make_option(c("-a", "--annotation"), help = "Sample variables: tab-delimited with a header, sample id first"),
        optparse::make_option(c("-o", "--out-dir"), dest = "out_dir", default = "cluster_results", help = "Output folder [%default]"),
        optparse::make_option(c("-k", "--clusters"), dest = "k", type = "integer",
                              help = "Number of clusters (default: number of values of --label, or 8)"),
        optparse::make_option(c("-l", "--label"), help = "Annotation column to compare clusters with (default the second)"),
        optparse::make_option("--features", default = "gainloss,fusion_table,fusion",
                              help = "Comma-separated: gainloss, fusion_table, fusion (or breakpoints) [%default]"),
        optparse::make_option("--algorithm", default = "hierarchical", help = "hierarchical, kmeans or pam [%default]"),
        optparse::make_option("--method", default = "ward.D2", help = "hclust linkage [%default]"),
        optparse::make_option("--distance", default = "cosine", help = "cosine or a dist() method [%default]"),
        optparse::make_option("--clones", default = "merge", help = "merge, stemline or separate [%default]"),
        optparse::make_option(c("-b", "--build"), default = "GRCh38", help = "Genome build [%default]"),
        optparse::make_option("--bin-size", dest = "bin_size", type = "double", default = 5e6, help = "Bin size in bp [%default]"),
        optparse::make_option("--max-rows", dest = "max_rows", type = "integer",
                              help = "Draw at most this many samples (sampled within clusters); for large cohorts"),
        optparse::make_option("--nstart", type = "integer", default = 25, help = "k-means random starts [%default]"),
        optparse::make_option("--cluster-regions", dest = "cluster_regions", action = "store_true", default = FALSE,
                              help = "Also cluster the genome bins"),
        optparse::make_option("--color-by", dest = "color_key", default = "auto",
                              help = "Fusion tag key colouring the fusion table block (detail, group, ...; type = legacy) [%default]"),
        optparse::make_option("--category-key", dest = "category_key",
                              help = "Fusion tag key whose values make the fusion table features"),
        optparse::make_option("--gene-list", dest = "gene_list", help = "FISH gene list for CytoConverter"),
        optparse::make_option("--tag-rules", dest = "tag_rules", help = "Fusion tag rules for CytoConverter"),
        optparse::make_option("--top-n", dest = "top_n", type = "integer", default = 10,
                              help = "Extra strip with the n most common label values [%default]"),
        optparse::make_option("--compare", action = "store_true", default = FALSE,
                              help = "Also compare algorithms, linkages and feature sets"),
        optparse::make_option("--prefix", default = "cohort", help = "Output file prefix [%default]"),
        optparse::make_option("--title", help = "Plot title"),
        optparse::make_option("--width", type = "integer", default = 2400, help = "Heatmap width in px [%default]"),
        optparse::make_option("--height", type = "integer", default = 1500, help = "Heatmap height in px [%default]"),
        optparse::make_option("--example", action = "store_true", default = FALSE,
                              help = "Run the 210-case Mitelman example (tests/cluster_example)")
    )
    o <- optparse::parse_args(optparse::OptionParser(
        usage = "Rscript cluster_example.R -i karyotypes.tsv -a annotation.tsv -o out_dir [options]",
        option_list = opts))
    g <- function(x) o[[x, exact = TRUE]]
    if (isTRUE(g("example"))) {
        o$input <- "tests/cluster_example/mitelman_cohort_input.tsv"
        if (is.null(g("annotation"))) o$annotation <- "tests/cluster_example/mitelman_cohort_annotation.tsv"
    }
    if (is.null(g("input")) && is.null(g("gainloss"))) stop("give --input, --gainloss or --example (see --help)")
    cc_args <- Filter(Negate(is.null), list(gene_list = g("gene_list"), tag_rules = g("tag_rules")))
    run_cluster_example(input = g("input"), annotation = g("annotation"), out_dir = g("out_dir"), k = g("k"),
                        label = g("label"), features = strsplit(g("features"), ",")[[1]],
                        algorithm = g("algorithm"), clones = g("clones"), build = g("build"),
                        gainloss = g("gainloss"), fusion_table = g("fusion_table"), breakpoints = g("breakpoints"),
                        cytoconverter_args = cc_args,
                        top_n = g("top_n"), compare = g("compare"), prefix = g("prefix"), title = g("title"),
                        method = g("method"), distance = g("distance"), bin_size = g("bin_size"),
                        max_rows = g("max_rows"), nstart = g("nstart"), cluster_regions = g("cluster_regions"),
                        color_key = g("color_key"), category_key = g("category_key"),
                        width = g("width"), height = g("height"))
}
