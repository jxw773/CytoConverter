#' Cluster CytoConverter results across a cohort
#'
#' @description
#' Stand-alone helper, not called by CytoConverter() itself. It takes the
#' gain/loss table and the fusion table that CytoConverter writes, turns every
#' sample into a profile over fixed-size genome bins, clusters the samples
#' and/or the bins (hierarchical clustering), and draws a heatmap with a side
#' colour key for one or more independent variables (for example cancer type).
#'
#' Profile of a sample, one value per bin:
#'   - gain/loss block: net copies gained (+) or lost (-) over the bin, weighted
#'     by how much of the bin each row covers, capped at +/- `cap`
#'   - fusion (breakpoint) block: 1 when the sample has a new breakpoint in
#'     the bin, else 0, multiplied by `fusion_weight`: every breakpoint of the
#'     Breakpoint_table when `breakpoints` is given, else the inner segment
#'     ends of the fusion table (junctions)
#'
#' Usage:
#'   source("cluster_cytoconverter.R")
#'   gl  <- read.delim("out.tsv", header = FALSE)              # main output
#'   fus <- read.delim("out_fusion_table.tsv", check.names = FALSE)
#'   ann <- read.delim("annotation.tsv", check.names = FALSE)  # Sample ID + variables
#'   cl  <- cluster_cytoconverter(gl, fus, ann, k = 7, file = "cohort_clusters.png")
#'
#' @param gainloss CytoConverter result (data.frame or matrix: Sample ID, Chr,
#'   Start, End, Type, Cells Present), with or without a header row
#' @param fusion_table CytoConverter Fusion_table (Sample ID, Chr, Start, End,
#'   Type); NULL to cluster on gains and losses only
#' @param annotation data.frame whose first column is the sample id and whose
#'   other columns are the variables to show as side colour keys (character
#'   columns are drawn as categories, numeric columns as a ramp). Its samples
#'   are the cohort: samples with no gain/loss or fusion rows (normal or
#'   balanced results) still take part, with a flat profile. NULL uses the
#'   samples present in the tables, with no side colour key.
#' @param features any of "gainloss", "fusion_table" and "fusion" (or
#'   "breakpoints", the same feature):
#'   gainloss is the net copy change; fusion_table is every segment of the
#'   fusion table (the reference pieces that make up each rebuilt chromosome),
#'   by rearrangement type (translocation, deletion, inversion, isochromosome,
#'   insertion, duplication/amplification, dicentric/ring, other), compared by
#'   type in the distance and drawn in the type's colour; fusion is the
#'   breakpoints alone (from \code{breakpoints} when given)
#' @param ref_list reference build of the run (GRCh38, hg19, hg18)
#' @param breakpoints CytoConverter Breakpoint_table (Sample ID, Chr,
#'   Position ...; main.R -k writes <x>_breakpoints.tsv): the breakpoints of
#'   the fusion feature are taken from it (every new breakpoint, also of
#'   deletions and added material). NULL takes them from the fusion table.
#' @param bin_size bin width in bp
#' @param cap absolute cap on the net copy change of a bin
#' @param fusion_weight weight of a fusion breakpoint relative to one copy
#' @param balance_blocks scale the gain/loss and fusion blocks to the same
#'   total variance, so each counts equally in the distance
#' @param cluster_samples,cluster_regions which dimensions to cluster; regions
#'   that are flat across the cohort are dropped before clustering them
#' @param algorithm "hierarchical" (hclust, tree drawn, cut into k clusters),
#'   "kmeans" (stats::kmeans, 25 starts; on unit-length profiles with cosine)
#'   or "pam" (cluster::pam, k-medoids on the chosen distance); kmeans and pam
#'   need k and draw the clusters as blocks instead of a tree
#' @param combine "joint" clusters on all chosen features together; "separate"
#'   runs one clustering per feature, each with its own heatmap
#'   (file_<feature>.png), and returns a list of results
#' @param show blocks to draw (default: the features clustered on), e.g.
#'   cluster on gainloss but show = c("gainloss", "fusion_table")
#' @param seed random seed for kmeans and pam (and the max_rows sample)
#' @param max_rows kmeans and pam: draw at most this many samples in the
#'   heatmap, sampled within each cluster in proportion to its size (all samples
#'   are still clustered; the result's all_clusters lists every one). For
#'   large cohorts, with kmeans, which needs no sample distance matrix.
#' @param nstart kmeans random starts (25; fewer for very large cohorts)
#' @param clusters cluster of each sample, named by sample id (e.g. a saved
#'   all_clusters); the samples are not clustered again, only ordered
#' @param rows "samples" draws one row per sample; "binned" draws every sample
#'   in n_rows rows: samples are ordered within their cluster (hierarchical
#'   order of sub-clusters, so no full distance matrix is needed) and each row
#'   shows the share of its samples with each change (square-root shading)
#' @param n_rows rows of the binned heatmap
#' @param category_key fusion tag key (see the tag lookup document, e.g.
#'   "group", "event", "balance") whose values make the per-type presence
#'   matrices of the fusion_table feature; needs the Tags column of the
#'   fusion table. NULL keeps the built-in categories read from Type
#' @param color_key fusion tag key whose values colour the fusion_table block
#'   (as main.R --color-by, colours from modules/fusion_tag_colors.tsv);
#'   "auto" (default) uses "detail" (the level of the legacy fusion types)
#'   when the fusion table has a Tags column;
#'   NULL or "type" colours by the full fusion type
#' @param method hclust linkage: ward.D2 (default), ward.D, complete, average,
#'   single, mcquitty, median or centroid
#' @param distance dist() method, or "cosine" (default), which compares the
#'   pattern of a profile rather than its size, so a hyperdiploid karyotype
#'   does not sit apart from everything only because it changes more
#' @param k cut the sample tree into k clusters (drawn as a strip and returned)
#' @param merge_clones TRUE sums the clones of a sample (id_1, id_2 ...) into
#'   one profile matched to the annotation; FALSE keeps each clone as a row
#' @param file PNG or PDF to draw into (NULL draws on the open device)
#' @param width,height size of the PNG in pixels (PDF: pixels / 150 inches)
#' @param title plot title
#' @return invisibly, a list: matrix (samples x bins, in drawn order), samples
#'   and regions (drawn order), sample_tree, region_tree, clusters (when k is
#'   given), all_clusters (every sample's cluster, named by sample, also the
#'   ones not drawn with max_rows), blocks and bins (feature block and genome
#'   bin of each column), ft_types, annotation (drawn order). With combine =
#'   "separate", a list of such results named by feature.
#' @seealso run_cluster_example() (cluster_example.R) runs CytoConverter and
#'   this function and writes the tables and figures in one call
cluster_cytoconverter <- function(gainloss, fusion_table = NULL, annotation = NULL,
                                  features = c("gainloss", "fusion_table", "fusion"), ref_list = "GRCh38",
                                  bin_size = 5e6, cap = 2, fusion_weight = 1,
                                  balance_blocks = TRUE, cluster_samples = TRUE, cluster_regions = FALSE,
                                  algorithm = c("hierarchical", "kmeans", "pam"), combine = c("joint", "separate"),
                                  method = "ward.D2", distance = "cosine", k = NULL, show = NULL,
                                  merge_clones = TRUE, file = NULL, width = 2400, height = 1500,
                                  title = "CytoConverter cohort clustering", seed = 1,
                                  max_rows = NULL, nstart = 25, clusters = NULL,
                                  rows = c("samples", "binned"), n_rows = 1500,
                                  category_key = NULL, color_key = "auto", breakpoints = NULL) {
    rows <- match.arg(rows)
    algorithm <- match.arg(algorithm); combine <- match.arg(combine)
    mods <- c("gainloss", "fusion_table", "fusion")
    features[features == "breakpoints"] <- "fusion"   # "breakpoints" names the fusion feature too
    if (!is.null(show)) show[show == "breakpoints"] <- "fusion"
    features <- match.arg(unique(features), mods, several.ok = TRUE)
    if (!is.null(breakpoints) && NROW(breakpoints) == 0) breakpoints <- NULL
    if (is.null(fusion_table)) features <- setdiff(features, c(if (is.null(breakpoints)) "fusion", "fusion_table"))
    if (length(features) == 0) stop("no features to cluster on")
    if (combine == "separate" && length(features) > 1) {
        # one clustering per modality, each with its own heatmap
        # (<file>_<modality>.png) and its own result
        out <- list()
        for (f in features) {
            ff <- if (is.null(file)) NULL else sub("(\\.[A-Za-z]+)$", paste0("_", f, "\\1"), file)
            out[[f]] <- cluster_cytoconverter(gainloss, fusion_table, annotation, features = f, ref_list = ref_list,
                bin_size = bin_size, cap = cap, fusion_weight = fusion_weight, balance_blocks = balance_blocks,
                cluster_samples = cluster_samples, cluster_regions = cluster_regions, algorithm = algorithm,
                combine = "joint", method = method, distance = distance, k = k,
                show = if (is.null(show)) f else show, merge_clones = merge_clones, file = ff, width = width,
                height = height, title = paste0(title, " (", .modality_label[[f]], ")"), seed = seed,
                max_rows = max_rows, nstart = nstart, clusters = clusters, rows = rows, n_rows = n_rows,
                category_key = category_key, color_key = color_key, breakpoints = breakpoints)
            if (is.null(file) && f != features[length(features)]) grDevices::dev.flush()
        }
        return(invisible(out))
    }
    show <- if (is.null(show)) features else match.arg(show, mods, several.ok = TRUE)
    if (is.null(fusion_table)) show <- setdiff(show, c(if (is.null(breakpoints)) "fusion", "fusion_table"))
    if (length(show) == 0) show <- features
    build <- union(features, show)

    # ---- genome bins from the build's band table
    bt <- utils::read.delim(if (file.exists(ref_list)) ref_list else file.path("Builds", paste0("cytoBand_", ref_list, ".txt")), header = FALSE,
                            stringsAsFactors = FALSE)
    chrs <- paste0("chr", c(1:22, "X", "Y"))
    clen <- vapply(chrs, function(c) max(bt[bt[, 1] == c, 3]), numeric(1))
    bins <- do.call(rbind, lapply(chrs, function(c) {
        s <- seq(0, clen[c] - 1, by = bin_size)
        data.frame(chr = c, start = s, end = pmin(s + bin_size, clen[c]), stringsAsFactors = FALSE)
    }))
    bins$id <- paste0(sub("^chr", "", bins$chr), ":", round(bins$start / 1e6))

    # ---- tables
    std <- function(x, n) {
        if (is.null(x)) return(NULL)
        x <- as.data.frame(x, stringsAsFactors = FALSE)
        tc <- match("Tags", colnames(x))
        if (nrow(x) > 0 && identical(as.character(x[1, 2]), "Chr")) {
            if (is.na(tc)) tc <- match("Tags", as.character(unlist(x[1, ])))
            x <- x[-1, , drop = FALSE]
        }
        tags <- if (!is.na(tc)) as.character(x[[tc]]) else NULL
        x <- x[, seq_len(n), drop = FALSE]
        colnames(x) <- c("id", "chr", "start", "end", "type")[seq_len(n)]
        if (!is.null(tags)) x$tags <- tags
        x$start <- as.numeric(x$start); x$end <- as.numeric(x$end)
        x$chr <- ifelse(grepl("^chr", x$chr), x$chr, paste0("chr", x$chr))
        x[x$chr %in% chrs & x$end > x$start, , drop = FALSE]
    }
    gl <- std(gainloss, 5)
    fu <- if (any(c("fusion", "fusion_table") %in% c(features, if (is.null(show)) character(0) else show))) std(fusion_table, 5) else NULL
    if (identical(color_key, "auto")) color_key <- if (!is.null(fu) && !is.null(fu$tags)) "detail" else NULL
    if (identical(color_key, "type")) color_key <- NULL
    if (!is.null(fu) && (!is.null(category_key) || !is.null(color_key)) && is.null(fu$tags))
        stop("category_key and color_key need the Tags column of the fusion table (CytoConverter with fusions)")
    if (!is.null(fu) && !is.null(color_key)) {
        # retype as "#key=value|chrom_N", as main.R --color-by does
        fu$type0 <- fu$type   # categories still come from the fusion type
        v <- .tag_value(fu$tags, color_key); v[is.na(v)] <- "none"
        fu$type <- paste0("#", color_key, "=", v, ifelse(grepl("\\|chrom_", fu$type), sub("^[^|]*", "", fu$type), ""))
    }
    base_id <- function(x) if (merge_clones) sub("_[0-9]+$", "", x) else x
    gl$sid <- base_id(gl$id)
    if (!is.null(fu)) fu$sid <- base_id(fu$id)
    bk <- NULL
    if (!is.null(breakpoints) && "fusion" %in% build) {
        b <- as.data.frame(breakpoints, stringsAsFactors = FALSE, check.names = FALSE)
        pc <- match("Position", colnames(b)); cc <- match("Chr", colnames(b))
        if (is.na(pc) || is.na(cc)) stop("breakpoints needs the Sample ID, Chr and Position columns of the Breakpoint_table")
        bk <- data.frame(sid = base_id(as.character(b[[1]])), chr = as.character(b[[cc]]),
                         pos = suppressWarnings(as.numeric(b[[pc]])), stringsAsFactors = FALSE)
        bk$chr <- ifelse(grepl("^chr", bk$chr), bk$chr, paste0("chr", bk$chr))
        bk <- bk[!is.na(bk$pos) & bk$chr %in% chrs, , drop = FALSE]
    }

    samples <- if (!is.null(annotation)) {
        a <- as.character(annotation[[1]])
        if (!merge_clones) {
            # clone rows: keep every clone of the annotated samples
            seen <- unique(c(gl$sid, fu$sid, bk$sid))
            unique(c(seen[sub("_[0-9]+$", "", seen) %in% a | seen %in% a]))
        } else a
    } else unique(c(gl$sid, fu$sid, bk$sid))
    samples <- unique(samples)
    if (length(samples) < 2) stop("need at least two samples")

    # ---- sample x bin matrices
    overlap_fill <- function(rows, value) {
        m <- matrix(0, nrow = length(samples), ncol = nrow(bins), dimnames = list(samples, bins$id))
        if (is.null(rows) || nrow(rows) == 0) return(m)
        for (c in unique(rows$chr)) {
            on_c <- rows$chr == c
            bi <- which(bins$chr == c); r <- rows[on_c, , drop = FALSE]; val <- value[on_c]
            for (j in seq_len(nrow(r))) {
                si <- match(r$sid[j], samples); if (is.na(si)) next
                ov <- pmin(bins$end[bi], r$end[j]) - pmax(bins$start[bi], r$start[j])
                hit <- ov > 0
                if (any(hit)) m[si, bi[hit]] <- m[si, bi[hit]] + val[j] * ov[hit] / (bins$end[bi[hit]] - bins$start[bi[hit]])
            }
        }
        m
    }
    blocks <- list(); dist_blocks <- list()
    if ("gainloss" %in% build) {
        v <- ifelse(gl$type == "Gain", 1, ifelse(gl$type == "Loss", -1, 0))
        g <- overlap_fill(gl, v)
        g[] <- pmax(-cap, pmin(cap, g)); blocks$gainloss <- g; dist_blocks$gainloss <- g
    }
    if ("fusion_table" %in% build) {
        # every fusion-table segment, by rearrangement type: one presence
        # matrix per type for the distance, and the type covering most of each
        # bin for the drawing
        if (is.null(category_key)) {
            cat_of <- .fusion_category(if (is.null(fu)) character(0) else if (!is.null(fu$type0)) fu$type0 else fu$type)
            fcats <- .fusion_categories
        } else {
            # categories from a tag key: every value seen (missing: "none")
            cat_of <- if (is.null(fu)) character(0) else .tag_value(fu$tags, category_key)
            cat_of[is.na(cat_of)] <- "none"
            fcats <- sort(unique(cat_of))
        }
        cover <- list()
        for (ci in seq_along(fcats)) {
            r <- if (is.null(fu)) NULL else fu[cat_of == fcats[ci], , drop = FALSE]
            x <- overlap_fill(r, rep(1, if (is.null(r)) 0 else nrow(r))); x[] <- pmin(1, x)
            # only the bins some sample has this type in (keeps large cohorts in memory)
            cover[[ci]] <- x[, colSums(x) > 0, drop = FALSE]; rm(x)
        }
        # drawn by the full fusion type, coloured as in CytoConverter's fusion graph
        full <- if (is.null(fu)) character(0) else sub("\\|chrom_.*$", "", sub("^#", "", fu$type))
        fusion_types <- sort(unique(full))
        code <- matrix(0, length(samples), nrow(bins), dimnames = list(samples, bins$id))
        best <- code
        for (ti in seq_along(fusion_types)) {
            r <- fu[full == fusion_types[ti], , drop = FALSE]
            x <- overlap_fill(r, rep(1, nrow(r))); w <- x > best
            code[w] <- ti; best[w] <- x[w]
        }
        attr(code, "fusion_types") <- fusion_types
        blocks$fusion_table <- code
        present <- vapply(cover, function(x) ncol(x) > 0, logical(1))
        dist_blocks$fusion_table <- do.call(cbind, cover[present])
        if (is.null(dist_blocks$fusion_table)) dist_blocks$fusion_table <- code
    }
    if ("fusion" %in% build) {
        f <- matrix(0, nrow = length(samples), ncol = nrow(bins), dimnames = list(samples, bins$id))
        ends <- NULL
        if (!is.null(bk)) {
            # every new breakpoint of the Breakpoint_table
            ends <- bk
        } else if (!is.null(fu) && nrow(fu) > 0) {
            # breakpoints: segment ends of a rebuilt chromosome that are not
            # telomeres (the reference coordinates joined at a junction)
            ends <- rbind(data.frame(sid = fu$sid, chr = fu$chr, pos = fu$start),
                          data.frame(sid = fu$sid, chr = fu$chr, pos = fu$end))
            ends <- ends[ends$pos > 0 & ends$pos < clen[ends$chr], , drop = FALSE]
        }
        if (!is.null(ends) && nrow(ends) > 0) {
            for (j in seq_len(nrow(ends))) {
                si <- match(ends$sid[j], samples); if (is.na(si)) next
                bj <- which(bins$chr == ends$chr[j] & bins$start <= ends$pos[j] & bins$end > ends$pos[j])
                if (length(bj)) f[si, bj[1]] <- 1
            }
        }
        blocks$fusion <- f * fusion_weight; dist_blocks$fusion <- f * fusion_weight
    }
    # each block gets the same total weight, so the many bins of a whole
    # chromosome gain do not drown the two breakpoints of a translocation
    dist_blocks <- dist_blocks[intersect(mods, features)]
    blocks <- blocks[intersect(mods, show)]
    if (balance_blocks && length(dist_blocks) > 1) {
        tv <- vapply(dist_blocks, function(b) sum(apply(b, 2, stats::var)), numeric(1))
        for (b in names(dist_blocks)) if (tv[[b]] > 0) dist_blocks[[b]] <- dist_blocks[[b]] / sqrt(tv[[b]]) * sqrt(mean(tv))
    }
    X <- do.call(cbind, dist_blocks)   # what the distance is computed on
    rm(dist_blocks); if (exists("cover", inherits = FALSE)) rm(cover)
    # bins no sample has anything in add nothing to any distance; leaving them
    # out keeps large cohorts in memory
    used <- colSums(X != 0) > 0
    X <- X[, if (any(used)) used else 1, drop = FALSE]
    gc()
    ft_types <- if (is.null(blocks$fusion_table)) character(0) else attr(blocks$fusion_table, "fusion_types")
    M <- do.call(cbind, blocks)        # what is drawn
    block_of <- rep(names(blocks), vapply(blocks, ncol, numeric(1)))
    region_bin <- rep(seq_len(nrow(bins)), length(blocks))

    # ---- clustering
    s_tree <- NULL; r_tree <- NULL
    s_ord <- seq_len(nrow(M)); r_ord <- seq_len(ncol(M))
    given <- clusters; clusters <- NULL
    drawn <- seq_len(nrow(M))
    row_group <- NULL
    if (!is.null(given)) {
        clusters <- stats::setNames(as.integer(given[rownames(X)]), rownames(X))
        if (anyNA(clusters)) stop("clusters has no value for ", sum(is.na(clusters)), " samples")
        algorithm <- "given"
    }
    if (rows == "binned") {
        if (is.null(clusters)) {
            if (is.null(k)) stop("binned rows need clusters or k")
            set.seed(seed)
            if (distance == "cosine") { nr <- sqrt(rowSums(X^2)); X <- X / ifelse(nr > 0, nr, 1); gc() }
            clusters <- stats::kmeans(X, centers = k, nstart = nstart, iter.max = 100)$cluster
            sz <- table(clusters); clusters <- stats::setNames(match(clusters, as.integer(names(sz)[order(-sz)])), rownames(X))
            algorithm <- "kmeans"
        }
        set.seed(seed)
        s_ord <- unlist(lapply(sort(unique(clusters)), function(cl) {
            w <- which(clusters == cl); w[.order_rows(X[w, , drop = FALSE], distance, method)] }))
        # rows of the drawing: each cluster gets rows in proportion to its size
        # (at least one), and a row never mixes two clusters
        cl_ord <- clusters[s_ord]
        nper <- table(factor(cl_ord, levels = unique(cl_ord)))
        rper <- pmin(as.numeric(nper), pmax(1, round(as.numeric(nper) / length(s_ord) * n_rows)))  # never more rows than samples
        row_group <- unlist(lapply(seq_along(nper), function(i)
            sum(rper[seq_len(i - 1)]) + ceiling(seq_len(nper[i]) * rper[i] / nper[i])))
    } else if (cluster_samples && is.null(given)) {
        # k-means needs no sample distance matrix (it would not fit in memory
        # for tens of thousands of samples); the drawn samples get one below
        D <- if (algorithm == "kmeans") NULL else .cluster_dist(X, distance)
        if (algorithm == "hierarchical") {
            s_tree <- stats::hclust(D, method = method)
            s_ord <- s_tree$order
            if (!is.null(k)) clusters <- stats::cutree(s_tree, k = k)
        } else {
            if (is.null(k)) stop("kmeans and pam need k")
            set.seed(seed)
            clusters <- if (algorithm == "kmeans") {
                # k-means on the profiles (cosine: on unit-length profiles)
                # (cosine distances below are the same on the unit-length rows)
                if (distance == "cosine") { nr <- sqrt(rowSums(X^2)); X <- X / ifelse(nr > 0, nr, 1); gc() }
                stats::kmeans(X, centers = k, nstart = nstart, iter.max = 100)$cluster
            } else cluster::pam(D, k = k, diss = TRUE)$clustering
            # number clusters by size and draw them in that order; within a
            # cluster, samples follow a hierarchical order (no tree drawn)
            sz <- table(clusters); rel <- match(clusters, as.integer(names(sz)[order(-sz)]))
            clusters <- stats::setNames(rel, rownames(X))
            # max_rows: draw at most this many samples, sampled within each
            # cluster in proportion to its size (every cluster keeps a row)
            if (!is.null(max_rows) && nrow(M) > max_rows) {
                set.seed(seed)
                per <- round(table(clusters) / nrow(M) * max_rows); per[] <- pmax(1, per)
                drawn <- sort(unlist(lapply(names(per), function(cl) {
                    w <- which(clusters == as.integer(cl))
                    if (length(w) <= per[[cl]]) w else sample(w, per[[cl]])
                })))
            }
            Dd <- if (!is.null(D) && length(drawn) == nrow(M)) D else .cluster_dist(X[drawn, , drop = FALSE], distance)
            h <- drawn[stats::hclust(Dd, method = method)$order]
            s_ord <- h[order(clusters[h])]
        }
    }
    if (!is.null(given) && rows == "samples") {
        if (!is.null(max_rows) && nrow(M) > max_rows) {
            set.seed(seed)
            per <- round(table(clusters) / nrow(M) * max_rows); per[] <- pmax(1, per)
            drawn <- sort(unlist(lapply(names(per), function(cl) {
                w <- which(clusters == as.integer(cl)); if (length(w) <= per[[cl]]) w else sample(w, per[[cl]]) })))
        }
        h <- drawn[.order_rows(X[drawn, , drop = FALSE], distance, method)]
        s_ord <- h[order(clusters[h])]
    }
    if (cluster_regions) {
        # regions are clustered within each block (gain/loss bins, fusion
        # bins), flat regions left out
        r_tree <- list(); r_ord <- integer(0)
        for (b in names(blocks)) {
            keep <- which(block_of == b & apply(M, 2, function(x) any(x != 0)))
            if (length(keep) < 2) { r_ord <- c(r_ord, keep); next }
            R <- M[, keep, drop = FALSE]
            if (b == "fusion_table") R <- (R > 0) * 1
            r_tree[[b]] <- stats::hclust(.cluster_dist(t(R), distance), method = method)
            r_ord <- c(r_ord, keep[r_tree[[b]]$order])
        }
    }

    ann <- NULL
    if (!is.null(annotation)) {
        ann <- as.data.frame(annotation, stringsAsFactors = FALSE, check.names = FALSE)
        idx <- match(if (merge_clones) samples else sub("_[0-9]+$", "", samples), as.character(ann[[1]]))
        ann <- ann[idx, -1, drop = FALSE]
        # categories keep the order of the annotation input, so a colour follows
        # its category whatever the clustering does
        for (a in seq_along(ann)) if (!is.numeric(ann[[a]]) && !is.factor(ann[[a]]))
            ann[[a]] <- factor(ann[[a]], levels = unique(as.character(annotation[[a + 1]])))
        rownames(ann) <- samples
    }

    # ---- draw
    if (!is.null(file)) {
        if (grepl("\\.pdf$", file, ignore.case = TRUE)) grDevices::pdf(file, width = width / 150, height = height / 150)
        else grDevices::png(file, width = width, height = height, res = 150)
        on.exit(grDevices::dev.off(), add = TRUE)
    }
    draw_cluster_heatmap(M[s_ord, r_ord, drop = FALSE], bins[region_bin[r_ord], ], block_of[r_ord],
                         s_tree, if (cluster_regions) r_tree else NULL, ann[s_ord, , drop = FALSE],
                         if (is.null(clusters)) NULL else clusters[s_ord], cap, fusion_weight, title,
                         cluster_regions, row_group = row_group,
                         info = paste0("; clustered on ", paste(unlist(.modality_label[features]), collapse = " + "),
                                       " by ", if (algorithm == "hierarchical") paste0("hierarchical (", method, ")") else if (algorithm == "given") "given clusters" else algorithm,
                                       ", ", distance, " distance",
                                       if (!is.null(row_group)) paste0("; each row averages about ", round(length(s_ord) / max(row_group)),
                                           " samples (shade: share of samples, square-root scale)")
                                       else if (length(s_ord) < nrow(M)) paste0("; rows sampled within clusters from all ", nrow(M), " samples") else ""), ft_types = ft_types)

    invisible(list(matrix = M[s_ord, r_ord, drop = FALSE], samples = samples[s_ord],
                   regions = colnames(M)[r_ord], blocks = block_of[r_ord],
                   sample_tree = s_tree, region_tree = r_tree,
                   clusters = if (is.null(clusters)) NULL else clusters[s_ord],
                   all_clusters = clusters, bins = bins[region_bin[r_ord], ], ft_types = ft_types,
                   annotation = if (is.null(ann)) NULL else ann[s_ord, , drop = FALSE]))
}

#' Order rows so that similar profiles sit together
#'
#' Hierarchical order up to `limit` rows; above that, k-means sub-clusters in
#' the hierarchical order of their centres, each ordered the same way, so no
#' full distance matrix is needed.
#'
#' @param X numeric matrix, one row per sample
#' @param distance "cosine" or a dist() method
#' @param method hclust linkage
#' @param limit largest number of rows ordered directly by hclust
#' @return integer row order
#' @noRd
.order_rows <- function(X, distance, method, limit = 2500) {
    n <- nrow(X)
    if (n <= 2) return(seq_len(n))
    if (n <= limit) return(stats::hclust(.cluster_dist(X, distance), method = method)$order)
    Y <- X
    if (distance == "cosine") { nr <- sqrt(rowSums(Y^2)); Y <- Y / ifelse(nr > 0, nr, 1) }
    m <- min(ceiling(n / 1000), 50)
    u <- unique(Y)
    m <- min(m, nrow(u))
    if (m < 2) return(seq_len(n))
    km <- stats::kmeans(Y, centers = u[sample(nrow(u), m), , drop = FALSE], iter.max = 30)
    co <- stats::hclust(.cluster_dist(km$centers, distance), method = method)$order
    unlist(lapply(co, function(c) {
        w <- which(km$cluster == c)
        if (length(w) == n) {
            # k-means could not split these rows: order them along their main
            # direction of variation instead
            v <- rep(1, ncol(Y)); Z <- sweep(Y, 2, colMeans(Y))
            for (it in 1:10) { v <- crossprod(Z, Z %*% v)[, 1]; v <- v / max(sqrt(sum(v^2)), 1e-12) }
            return(w[order(Z %*% v)])
        }
        w[.order_rows(X[w, , drop = FALSE], distance, method, limit)] }))
}

#' Colours of CytoConverter's fusion graph for a set of fusion types
#'
#' @param types fusion types (or "#key=value" tag types), sorted
#' @return unnamed colour vector, one per type, from create_fusion_color_mapping()
#' @noRd
.fusion_graph_colors <- function(types) {
    if (length(types) == 0) return(character(0))
    if (!exists("create_fusion_color_mapping", mode = "function")) {
        env <- new.env(); sys.source("modules/fusion_colors.R", envir = env)
        return(unname(env$create_fusion_color_mapping(types)[types]))
    }
    unname(create_fusion_color_mapping(types)[types])
}

#' Legend label of a fusion type
#'
#' @param t one fusion type; a "key=value" tag value is shown by its full name
#'   (tag_full_names()), anything else as it is
#' @return character label
#' @noRd
.ft_label <- function(t) {
    if (!grepl("=", t, fixed = TRUE)) return(t)
    if (!exists("tag_full_names", mode = "function")) {
        env <- new.env(); sys.source("modules/fusion_colors.R", envir = env)
        return(env$tag_full_names(sub("=.*$", "", t), sub("^[^=]*=", "", t)))
    }
    tag_full_names(sub("=.*$", "", t), sub("^[^=]*=", "", t))
}

#' Value of one key in fusion tags
#'
#' @param tags character vector of tags, "key=value;key=value;..."
#' @param key tag key, e.g. "detail"
#' @return the value of key in each element (NA when absent)
#' @noRd
.tag_value <- function(tags, key) {
    vapply(strsplit(as.character(tags), ";", fixed = TRUE), function(p) {
        hit <- startsWith(p, paste0(key, "="))
        if (any(hit)) substring(p[which(hit)[1]], nchar(key) + 2) else NA_character_
    }, character(1))
}

# rearrangement types of the fusion table (main tag before "|chrom_N")
.fusion_categories <- c("Translocation", "Deletion", "Inversion", "Isochromosome", "Insertion",
                        "Duplication / amplification", "Dicentric / ring", "Other")
# darker steps of the palette hues (translocation in violet, away from the
# blue of a loss), so fusion types and annotation categories do not share a colour
.fusion_category_colors <- c("#4b3bb5", "#a84a1a", "#00715b", "#8c6100", "#a3306a", "#005c0f", "#1f1f1f", "#8a8a8a")
#' Built-in rearrangement category of a fusion type
#'
#' @param type fusion types (main tag before "|chrom_N")
#' @return one of .fusion_categories for each type (Translocation, Deletion,
#'   Inversion, Isochromosome, Insertion, Duplication / amplification,
#'   Dicentric / ring, Other)
#' @noRd
.fusion_category <- function(type) {
    t <- sub("\\|.*$", "", type)
    out <- rep("Other", length(t))
    rules <- list(c("dicentric|ring", "Dicentric / ring"), c("duplication|triplication|quadruplication|homogeneously", "Duplication / amplification"),
                  c("insertion", "Insertion"), c("isometric|ider|isochrom", "Isochromosome"), c("inversion", "Inversion"),
                  c("deletion", "Deletion"), c("translocation", "Translocation"))
    for (r in rules) out[grepl(r[1], t)] <- r[2]
    out
}

# categorical colours: the validated default palette in fixed order, then
# its darker steps; values past that fold into grey
.cluster_categorical <- c("#257de0", "#f47230", "#00b894", "#f2a600", "#ee7fac", "#008a17",
                          "#6a4ce2", "#ec4647", "#1757ac", "#a84a1a", "#00715b", "#8c6100")

#' Draw the cohort clustering heatmap
#'
#' Called by cluster_cytoconverter(); draws the dendrograms or cluster strip,
#' the annotation strips, one heatmap block per feature and the legends on the
#' open device.
#'
#' @param M samples x regions matrix in drawn order
#' @param bins genome bin of each column (chr, start, end, id)
#' @param block feature block of each column: "gainloss", "fusion_table" or "fusion"
#' @param s_tree sample hclust tree, or NULL (clusters drawn as blocks)
#' @param r_tree region hclust tree, or NULL
#' @param ann annotation data frame in drawn order (one strip per column), or NULL
#' @param clusters cluster of each drawn sample, or NULL
#' @param cap cap of the net copy change (gain/loss colour scale)
#' @param fusion_weight weight given to fusion breakpoints
#' @param title plot title
#' @param regions_clustered TRUE when the regions were clustered (region tree drawn)
#' @param info text added to the subtitle
#' @param ft_types fusion-table types, in the order of their colour codes
#' @param row_group drawn row of each sample for binned heatmaps (rows average
#'   their samples), or NULL for one row per sample
#' @return called for its side effect (the plot)
#' @keywords internal
draw_cluster_heatmap <- function(M, bins, block, s_tree, r_tree, ann, clusters, cap, fusion_weight,
                                 title, regions_clustered, info = "", ft_types = character(0), row_group = NULL) {
    ink <- "#191919"; ink2 <- "#666666"
    op <- graphics::par(no.readonly = TRUE); on.exit(graphics::par(op))
    graphics::par(mar = c(0, 0, 0, 0), oma = c(0, 0, 0, 0), family = "sans")
    graphics::plot.new(); graphics::plot.window(c(0, 1), c(0, 1), xaxs = "i", yaxs = "i")
    n_samples <- nrow(M); p <- ncol(M)
    n <- if (is.null(row_group)) n_samples else max(row_group)   # rows drawn
    na <- if (is.null(ann)) 0 else ncol(ann)
    # layout (fractions of the page)
    x_tree <- c(0.01, 0.10)
    strip_w <- 0.012
    x_strips <- x_tree[2] + 0.005 + (seq_len(na + !is.null(clusters)) - 1) * (strip_w + 0.003)
    x_heat0 <- (if (length(x_strips)) max(x_strips) + strip_w else x_tree[2]) + 0.01
    x_heat1 <- 0.80
    y_heat <- c(0.10, if (is.null(r_tree)) 0.86 else 0.76)
    y_top <- y_heat[2] + 0.035
    graphics::text(0.01, 0.975, title, adj = c(0, 0.5), cex = 1.25, col = ink)
    graphics::text(0.01, 0.948, paste0(n_samples, " samples, ", sum(block == block[1]), " regions per block", info,
                                       if (regions_clustered) " (regions clustered, flat regions left out)" else ""),
                   adj = c(0, 0.5), cex = 0.8, col = ink2)
    xr <- function(j) x_heat0 + (j - 1) / p * (x_heat1 - x_heat0)
    yr <- function(i) y_heat[2] - i / n * (y_heat[2] - y_heat[1])   # row i occupies yr(i)..yr(i-1)

    # heatmap cells
    # colours of CytoConverter's gain/loss graph: gain red, loss
    # semi-transparent blue (on its gray90 background), homozygous loss orange
    gl_none <- "#E5E5E5"; gl_gain <- "#FF0000"; gl_loss <- "#7272F2"; gl_double <- "#FFA500"
    div <- function(v) ifelse(v >= 0.5, gl_gain, ifelse(v <= -1.5, gl_double, ifelse(v <= -0.5, gl_loss, gl_none)))
    fcol <- function(v) ifelse(v > 0, "#3d3d3d", "#ffffff")
    img <- matrix(NA_character_, n, p)
    ft_pal <- .fusion_graph_colors(ft_types)
    ftcol <- function(v) ifelse(v > 0, ft_pal[pmax(1, v)], "#ffffff")
    if (is.null(row_group)) {
        for (j in seq_len(p)) img[, j] <- switch(block[j], fusion = fcol(M[, j]), fusion_table = ftcol(M[, j]), div(M[, j]))
    } else {
        # binned rows: the share a of a row's samples with a change shades the
        # row from the background to the mean colour of those changes, by sqrt(a)
        all_cols <- unique(c(gl_none, gl_gain, gl_loss, gl_double, "#3d3d3d", "#ffffff", ft_pal))
        rgbm <- t(grDevices::col2rgb(all_cols)) / 255
        cnt <- as.numeric(table(row_group))
        for (j in seq_len(p)) {
            cj <- switch(block[j], fusion = fcol(M[, j]), fusion_table = ftcol(M[, j]), div(M[, j]))
            bg <- if (block[j] == "gainloss") gl_none else "#ffffff"
            on <- cj != bg
            ci <- match(cj, all_cols)
            sums <- rowsum(rgbm[ci, , drop = FALSE] * on, row_group, reorder = TRUE)
            non <- as.numeric(rowsum(as.numeric(on), row_group, reorder = TRUE))
            a <- sqrt(non / cnt)
            mean_on <- sums / pmax(non, 1)
            b <- grDevices::col2rgb(bg)[, 1] / 255
            mix <- mean_on * a + matrix(b, length(a), 3, byrow = TRUE) * (1 - a)
            img[, j] <- grDevices::rgb(mix[, 1], mix[, 2], mix[, 3])
        }
        # strips: the cluster of each row, and the most common category
        clusters <- if (is.null(clusters)) NULL else clusters[!duplicated(row_group)]
        if (!is.null(ann)) {
            first <- which(!duplicated(row_group))
            ann <- as.data.frame(lapply(ann, function(v) {
                if (is.numeric(v)) return(as.numeric(tapply(v, row_group, mean, na.rm = TRUE)))
                lv <- if (is.factor(v)) levels(v) else unique(stats::na.omit(as.character(v)))
                m <- tapply(as.character(v), row_group, function(x) { t <- table(x); if (length(t)) names(t)[which.max(t)] else NA })
                factor(as.character(m), levels = lv)
            }), check.names = FALSE)
        }
    }
    graphics::rasterImage(as.raster(img), x_heat0, y_heat[1], x_heat1, y_heat[2], interpolate = FALSE)
    graphics::rect(x_heat0, y_heat[1], x_heat1, y_heat[2], border = "#c2c2c2", lwd = 0.6)

    # block and chromosome separators / labels
    for (b in unique(block)) {
        j <- range(which(block == b))
        if (j[1] > 1) graphics::segments(xr(j[1]), y_heat[1], xr(j[1]), y_heat[2] + 0.03, col = ink, lwd = 1.6)
        graphics::text((xr(j[1]) + xr(j[2] + 1)) / 2, y_top + 0.022,
                       switch(b, fusion = "Breakpoints", fusion_table = "Fusion table", "Gains and losses"),
                       cex = 0.9, col = ink, font = 2)
        if (!regions_clustered) {
            cc <- bins$chr[j[1]:j[2]]
            starts <- j[1] - 1 + which(c(TRUE, cc[-1] != cc[-length(cc)]))
            for (s in seq_along(starts)) {
                a <- starts[s]; e <- if (s < length(starts)) starts[s + 1] - 1 else j[2]
                if (a > j[1]) graphics::segments(xr(a), y_heat[1], xr(a), y_heat[2], col = "#ffffff", lwd = 0.7)
                lab <- sub("^chr", "", bins$chr[a])
                graphics::text((xr(a) + xr(e + 1)) / 2, y_heat[2] + 0.009, lab, cex = 0.5, col = ink2)
            }
        } else {
            # chromosome of each clustered region as a thin strip
            cc <- sub("^chr", "", bins$chr[j[1]:j[2]])
            shade <- ifelse(match(cc, c(1:22, "X", "Y")) %% 2 == 0, "#9c9c9c", "#d6d6d6")
            graphics::rasterImage(as.raster(matrix(shade, nrow = 1)), xr(j[1]), y_heat[2] + 0.004, xr(j[2] + 1), y_heat[2] + 0.012,
                                  interpolate = FALSE)
        }
    }
    # region dendrograms, one above each block
    if (!is.null(r_tree)) {
        for (b in names(r_tree)) {
            j <- range(which(block == b))
            dd <- stats::as.dendrogram(r_tree[[b]])
            graphics::par(fig = c(xr(j[1]), xr(j[2] + 1), y_top + 0.04, 0.93), new = TRUE, mar = c(0, 0, 0, 0))
            plot(dd, leaflab = "none", axes = FALSE, edgePar = list(col = "#666666", lwd = 0.5), xaxs = "i")
        }
        graphics::par(fig = c(0, 1, 0, 1), new = TRUE, mar = c(0, 0, 0, 0))
        graphics::plot.new(); graphics::plot.window(c(0, 1), c(0, 1), xaxs = "i", yaxs = "i")
    }
    # sample dendrogram
    if (!is.null(s_tree)) {
        dd <- stats::as.dendrogram(s_tree)
        graphics::par(fig = c(x_tree[1], x_tree[2], y_heat[1], y_heat[2]), new = TRUE, mar = c(0, 0, 0, 0))
        plot(dd, horiz = TRUE, leaflab = "none", axes = FALSE, yaxs = "i",
             edgePar = list(col = "#666666", lwd = 0.5))
        graphics::par(fig = c(0, 1, 0, 1), new = TRUE, mar = c(0, 0, 0, 0))
        graphics::plot.new(); graphics::plot.window(c(0, 1), c(0, 1), xaxs = "i", yaxs = "i")
    }
    # side colour keys: clusters, then each annotation column
    legends <- list()
    strip <- function(x0, vals, name) {
        if (is.numeric(vals)) {
            ramp <- grDevices::colorRampPalette(c("#cce3fd", "#257de0", "#0e3d7e"))(100)
            r <- range(vals, na.rm = TRUE)
            cols <- ifelse(is.na(vals), "#ffffff", ramp[1 + round(99 * (vals - r[1]) / max(diff(r), 1e-9))])
            legends[[length(legends) + 1]] <<- list(name = name, numeric = r, ramp = ramp)
        } else {
            lv <- if (is.factor(vals)) levels(vals) else unique(stats::na.omit(as.character(vals)))
            pal <- stats::setNames(c(.cluster_categorical, rep("#9c9c9c", max(0, length(lv) - 12)))[seq_along(lv)], lv)
            cols <- ifelse(is.na(vals), "#ffffff", pal[as.character(vals)])
            legends[[length(legends) + 1]] <<- list(name = name, pal = pal)
        }
        graphics::rasterImage(as.raster(matrix(cols, ncol = 1)), x0, y_heat[1], x0 + strip_w, y_heat[2], interpolate = FALSE)
        graphics::rect(x0, y_heat[1], x0 + strip_w, y_heat[2], border = "#c2c2c2", lwd = 0.5)
        graphics::text(x0 + strip_w / 2, y_heat[1] - 0.008, name, srt = 90, adj = c(1, 0.5), cex = 0.6, col = ink2)
    }
    si <- 0
    if (!is.null(clusters)) {
        # clusters in grey, numbered on the strip, so they never share a colour
        # with an annotation category
        si <- si + 1; x0 <- x_strips[si]
        runs <- rle(as.integer(clusters))
        e <- cumsum(runs$lengths); b <- e - runs$lengths + 1
        for (r in seq_along(runs$values)) {
            graphics::rect(x0, yr(e[r]), x0 + strip_w, yr(b[r] - 1), col = if (r %% 2) "#4d4d4d" else "#a6a6a6", border = "#ffffff", lwd = 0.8)
            if (runs$lengths[r] >= 3) graphics::text(x0 + strip_w / 2, (yr(e[r]) + yr(b[r] - 1)) / 2, runs$values[r],
                                                     col = if (r %% 2) "#ffffff" else "#191919", cex = 0.6, font = 2)
        }
        graphics::text(x0 + strip_w / 2, y_heat[1] - 0.008, "Cluster", srt = 90, adj = c(1, 0.5), cex = 0.6, col = ink2)
    }
    if (na > 0) for (a in seq_len(na)) { si <- si + 1; strip(x_strips[si], ann[[a]], colnames(ann)[a]) }

    # legends (right column)
    lx <- 0.82
    # the legends shrink their spacing to fit when there are many entries
    draw_legends <- function(sc, draw) {
    ly <- y_heat[2]
    if (!draw) { rect <- function(...) NULL; text <- function(...) NULL; rasterImage <- function(...) NULL }
    else { rect <- graphics::rect; text <- graphics::text; rasterImage <- graphics::rasterImage }
    sw <- function(y, col, lab) {
        rect(lx, y - 0.009 * sc, lx + 0.014, y + 0.009 * sc, col = col, border = NA)
        text(lx + 0.02, y, lab, adj = c(0, 0.5), cex = 0.68 * max(0.75, sc), col = ink)
    }
    if (any(block == "gainloss")) {
        text(lx, ly, "Gains and losses", adj = c(0, 0.5), cex = 0.75, font = 2, col = ink); ly <- ly - 0.03 * sc
        for (e in list(c(gl_gain, "Gain"), c(gl_loss, "Hemizygous loss"), c(gl_double, "Homozygous loss"), c(gl_none, "No change"))) {
            sw(ly, e[1], e[2]); ly <- ly - 0.024 * sc }
        ly <- ly - 0.02 * sc
    }
    if (any(block == "fusion_table")) {
        text(lx, ly, "Fusion types", adj = c(0, 0.5), cex = 0.75, font = 2, col = ink); ly <- ly - 0.028 * sc
        used <- sort(unique(as.vector(M[, block == "fusion_table"])))
        for (ci in used[used > 0]) {
            rect(lx, ly - 0.007 * sc, lx + 0.011, ly + 0.007 * sc, col = ft_pal[ci], border = NA)
            text(lx + 0.016, ly, .ft_label(ft_types[ci]), adj = c(0, 0.5), cex = 0.5 * max(0.8, sc), col = ink); ly <- ly - 0.017 * sc
        }
        ly <- ly - 0.02 * sc
    }
    if (any(block == "fusion")) {
        text(lx, ly, "Breakpoint", adj = c(0, 0.5), cex = 0.75, font = 2, col = ink); ly <- ly - 0.03 * sc
        sw(ly, "#3d3d3d", "breakpoint in bin"); ly <- ly - 0.044 * sc
    }
    for (L in legends) {
        text(lx, ly, L$name, adj = c(0, 0.5), cex = 0.75, font = 2, col = ink); ly <- ly - 0.03 * sc
        if (!is.null(L$pal)) {
            for (nm in names(L$pal)) { sw(ly, L$pal[[nm]], nm); ly <- ly - 0.024 * sc }
        } else {
            rasterImage(as.raster(matrix(rev(L$ramp), ncol = 1)), lx, ly - 0.08, lx + 0.014, ly, interpolate = TRUE)
            text(lx + 0.02, ly, format(L$numeric[2]), adj = c(0, 1), cex = 0.65, col = ink)
            text(lx + 0.02, ly - 0.08, format(L$numeric[1]), adj = c(0, 0), cex = 0.65, col = ink)
            ly <- ly - 0.1 * sc
        }
        ly <- ly - 0.02 * sc
    }
    ly
    }
    need <- y_heat[2] - draw_legends(1, FALSE)
    draw_legends(min(1, (y_heat[2] - 0.01) / need), TRUE)
}

#' Distance between sample profiles
#'
#' @param X numeric matrix, one row per sample
#' @param distance a dist() method, or "cosine" (1 - cosine similarity;
#'   profiles with no change sit at distance 1 from everything but 0 from each other)
#' @return a dist object
#' @noRd
.cluster_dist <- function(X, distance) {
    if (distance != "cosine") return(stats::dist(X, method = distance))
    nr <- sqrt(rowSums(X^2)); Z <- X / ifelse(nr > 0, nr, 1)
    S <- Z %*% t(Z)
    zero <- nr == 0
    S[zero, zero] <- 1
    D <- 1 - S; D[D < 0] <- 0
    stats::as.dist(D)
}

.modality_label <- list(gainloss = "gains and losses", fusion_table = "fusion table", fusion = "breakpoints")

#' Adjusted Rand index between two labelings
#'
#' Agreement between a clustering and a known grouping, corrected for chance:
#' 1 is identical, about 0 is no better than random.
#'
#' @param a,b labels of the same samples, in the same order (NA pairs are dropped by table())
#' @return a number, at most 1
#' @examples
#' adjusted_rand_index(c(1, 1, 2, 2), c("x", "x", "y", "y"))   # 1
adjusted_rand_index <- function(a, b) {
    tab <- table(a, b); n <- sum(tab)
    c2 <- function(x) x * (x - 1) / 2
    s <- sum(c2(tab)); sa <- sum(c2(rowSums(tab))); sb <- sum(c2(colSums(tab)))
    e <- sa * sb / c2(n)
    (s - e) / ((sa + sb) / 2 - e)
}

#' Per-cluster frequency plot
#'
#' For each cluster, the share of its samples with a gain (up, red) or a loss
#' (down, blue: hemizygous, orange: homozygous) in each region, and the share
#' with a fusion breakpoint (grey bars below). Uses every sample in the result
#' of cluster_cytoconverter() (rows = "binned" keeps them all; with sampled
#' rows only the drawn samples count).
#'
#' @param res result of cluster_cytoconverter()
#' @param label_by annotation column whose most common values label each
#'   cluster (NULL: none)
#' @param file PNG or PDF to draw into (NULL draws on the open device)
#' @param width PNG width in pixels (PDF: pixels / 150 inches)
#' @param height PNG height in pixels; default grows with the number of clusters
#' @param title plot title
#' @return called for its side effect (the plot); invisibly NULL
plot_cluster_frequencies <- function(res, label_by = NULL, file = NULL, width = 2400, height = NULL,
                                     title = "Gains, losses and breakpoints by cluster") {
    if (is.null(res$clusters)) stop("the result has no clusters")
    M <- res$matrix; blk <- res$blocks; bins <- res$bins; cl <- res$clusters
    if (!any(blk == "gainloss")) stop("the result has no gain/loss block")
    G <- M[, blk == "gainloss", drop = FALSE]; gb <- bins[blk == "gainloss", ]
    Fb <- if (any(blk == "fusion")) M[, blk == "fusion", drop = FALSE] > 0 else NULL
    ids <- sort(unique(cl)); K <- length(ids)
    if (is.null(height)) height <- 260 + 210 * K
    if (!is.null(file)) {
        if (grepl("\\.pdf$", file, ignore.case = TRUE)) grDevices::pdf(file, width = width / 150, height = height / 150)
        else grDevices::png(file, width = width, height = height, res = 150)
        on.exit(grDevices::dev.off(), add = TRUE)
    }
    ink <- "#191919"; ink2 <- "#666666"
    gl_gain <- "#FF0000"; gl_loss <- "#7272F2"; gl_double <- "#FFA500"
    op <- graphics::par(no.readonly = TRUE); on.exit(graphics::par(op), add = TRUE)
    graphics::par(mar = c(0, 0, 0, 0), family = "sans")
    graphics::plot.new(); graphics::plot.window(c(0, 1), c(0, 1), xaxs = "i", yaxs = "i")
    x0 <- 0.17; x1 <- 0.985; p <- ncol(G)
    xr <- function(j) x0 + (j - 1) / p * (x1 - x0)
    top <- 1 - 140 / height; bottom <- 90 / height; ph <- (top - bottom) / K
    graphics::text(0.01, 1 - 40 / height, title, adj = c(0, 0.5), cex = 1.25, col = ink)
    graphics::text(0.01, 1 - 80 / height, paste0(length(cl), " samples in ", K, " clusters. Up: share with a gain; down: share with a ",
                   "hemizygous or homozygous loss", if (!is.null(Fb)) "; grey bars below: share with a fusion breakpoint" else "",
                   ". Scale 0 to 100% in every cluster."), adj = c(0, 0.5), cex = 0.8, col = ink2)
    cc <- gb$chr; starts <- which(c(TRUE, cc[-1] != cc[-length(cc)]))
    for (s in seq_along(starts)) {
        e <- if (s < length(starts)) starts[s + 1] - 1 else p
        graphics::text((xr(starts[s]) + xr(e + 1)) / 2, top + 12 / height, sub("^chr", "", cc[starts[s]]), cex = 0.55, col = ink2)
    }
    for (i in seq_len(K)) {
        w <- cl == ids[i]; n <- sum(w)
        yt <- top - (i - 1) * ph; yb <- yt - ph
        bp_h <- if (is.null(Fb)) 0 else 0.22 * ph
        mid <- yb + bp_h + (ph - bp_h) / 2; amp <- (ph - bp_h) / 2 * 0.92
        gain <- colMeans(G[w, , drop = FALSE] >= 0.5)
        homo <- colMeans(G[w, , drop = FALSE] <= -1.5)
        loss <- colMeans(G[w, , drop = FALSE] <= -0.5)
        graphics::rect(x0, yb, x1, yt, col = if (i %% 2) "#fafafa" else "#f0f0f0", border = NA)
        for (s in starts[-1]) graphics::segments(xr(s), yb, xr(s), yt, col = "#ffffff", lwd = 1)
        graphics::rect(xr(1:p), mid, xr(2:(p + 1)), mid + gain * amp, col = gl_gain, border = NA)
        graphics::rect(xr(1:p), mid, xr(2:(p + 1)), mid - loss * amp, col = gl_loss, border = NA)
        graphics::rect(xr(1:p), mid, xr(2:(p + 1)), mid - homo * amp, col = gl_double, border = NA)
        graphics::segments(x0, mid, x1, mid, col = "#9c9c9c", lwd = 0.5)
        for (f in c(0.5, 1)) graphics::segments(x0, mid + c(1, -1) * f * amp, x1, mid + c(1, -1) * f * amp, col = "#d9d9d9", lwd = 0.4, lty = 3)
        if (!is.null(Fb)) {
            br <- colMeans(Fb[w, , drop = FALSE])
            graphics::rect(xr(1:p), yb + bp_h, xr(2:(p + 1)), yb + bp_h - br * bp_h * 0.95, col = "#3d3d3d", border = NA)
            graphics::segments(x0, yb + bp_h, x1, yb + bp_h, col = "#c2c2c2", lwd = 0.5)
        }
        graphics::text(0.01, yt - 0.18 * ph, paste0("Cluster ", ids[i]), adj = c(0, 0.5), cex = 0.85, font = 2, col = ink)
        graphics::text(0.01, yt - 0.36 * ph, paste0(format(n, big.mark = ","), " samples"), adj = c(0, 0.5), cex = 0.7, col = ink2)
        if (!is.null(label_by) && !is.null(res$annotation)) {
            t <- sort(table(as.character(res$annotation[[label_by]][w])), decreasing = TRUE)
            for (r in seq_len(min(3, length(t)))) {
                lab <- names(t)[r]; if (nchar(lab) > 34) lab <- paste0(substr(lab, 1, 32), "...")
                graphics::text(0.01, yt - (0.52 + 0.15 * r) * ph, paste0(lab, " ", round(100 * t[r] / n), "%"),
                               adj = c(0, 0.5), cex = 0.55, col = ink2)
            }
        }
        graphics::text(x0 - 0.003, mid + amp, "100%", adj = c(1, 0.5), cex = 0.45, col = ink2)
        graphics::text(x0 - 0.003, mid - amp, "100%", adj = c(1, 0.5), cex = 0.45, col = ink2)
    }
    # key
    ky <- bottom - 45 / height; kx <- x0
    for (e in list(c(gl_gain, "Gain"), c(gl_loss, "Hemizygous loss"), c(gl_double, "Homozygous loss"),
                   if (!is.null(Fb)) c("#3d3d3d", "Breakpoint"))) {
        if (is.null(e)) next
        graphics::rect(kx, ky - 8 / height, kx + 0.012, ky + 8 / height, col = e[1], border = NA)
        graphics::text(kx + 0.016, ky, e[2], adj = c(0, 0.5), cex = 0.7, col = ink); kx <- kx + 0.13
    }
    invisible(NULL)
}
