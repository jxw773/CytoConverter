#' Breakpoint graph: the new chromosome breakpoints of each sample
#'
#' @description
#' One row per clone along the whole genome, like the gain/loss and fusion
#' graphs, with a tick at every new chromosome breakpoint (both ends of each
#' junction, and new ends that are breaks). Ticks are coloured by a tag key of
#' the rebuilt chromosome they belong to (default detail, in the colours of
#' the fusion graph). The altered-part highlighting is not used here.
#'
#' @param breakpoints CytoConverter Breakpoint_table (Sample ID, Kind, Chr,
#'   Position, Type, Tags)
#' @param ref_list build (GRCh38, hg19, hg18, hg17, or a cytoBand file)
#' @param color_key tag key that colours the ticks ("detail", "group", any
#'   key), or "type" for the legacy fusion types
#' @param junctions_only draw only junction ends (default FALSE: also new
#'   ends that are breaks)
#' @param ylabel print the clone names (default: when there are fewer than 50)
#' @param legend_cex text size of the legend
#' @return invisibly, the breakpoints drawn (sample, chr, position, category)
#' @examples
#' \dontrun{
#' res <- CytoConverter(x, count_fusions = TRUE)
#' png("breakpoints.png", width = 1800, height = 820, res = 110)
#' plot_breakpoint_graph(res$Breakpoint_table)
#' dev.off()
#' }
plot_breakpoint_graph <- function(breakpoints, ref_list = "GRCh38", color_key = "detail",
                                  junctions_only = FALSE, ylabel = NULL, legend_cex = 1.05) {
    source("modules/fusion_colors.R", local = TRUE)
    ref <- breakpoint_build(ref_list)
    bp <- as.data.frame(breakpoints, stringsAsFactors = FALSE, check.names = FALSE)
    if (NROW(bp) == 0) { graphics::plot.new(); graphics::text(0.5, 0.5, "No breakpoints"); return(invisible(NULL)) }
    if (junctions_only && "Kind" %in% colnames(bp)) bp <- bp[bp$Kind == "junction", , drop = FALSE]
    bp$Chr <- ifelse(grepl("^chr", bp$Chr), bp$Chr, paste0("chr", bp$Chr))
    bp <- bp[bp$Chr %in% names(ref$len) & !is.na(suppressWarnings(as.numeric(bp$Position))), , drop = FALSE]
    bp$pos <- as.numeric(bp$Position)
    bp$cat <- breakpoint_category(bp, color_key)
    ids <- unique(bp[["Sample ID"]])
    if (is.null(ylabel)) ylabel <- length(ids) < 50

    cols <- breakpoint_colors(unique(bp$cat), color_key, fusion_color_table)
    names_full <- if (identical(color_key, "type")) names(cols) else tag_full_names(color_key, names(cols))

    xm <- 0.1; y_above <- 0.9; y_below <- 0.18
    gx <- function(chr, pos) xm + (ref$start[chr] + pos) / ref$total * (1 - xm)
    row_h <- (y_above - y_below) / max(1, length(ids))
    graphics::plot.new()
    graphics::plot.window(c(0, 1), c(0, 1))
    graphics::rect(xm, y_below, 1, y_above, col = "gray90", border = NA)
    # chromosome boundaries and names
    edges <- xm + c(ref$start, ref$total) / ref$total * (1 - xm)
    graphics::segments(edges, y_below, edges, y_above, col = "white")
    graphics::segments(edges, y_above + 0.02, edges, y_above + 0.08)
    graphics::segments(xm, y_above + 0.02, 1, y_above + 0.02)
    mids <- (edges[-1] + edges[-length(edges)]) / 2
    graphics::text(mids, y_above + 0.05, sub("^chr", "", names(ref$len)), cex = 1)
    if (length(ids) > 1 && length(ids) < 20) graphics::segments(xm, y_above - row_h * seq_len(length(ids) - 1), 1,
                                             y_above - row_h * seq_len(length(ids) - 1), col = "gray60", lwd = 0.6)
    # ticks
    r <- match(bp[["Sample ID"]], ids)
    x <- gx(bp$Chr, bp$pos)
    graphics::segments(x, y_above - r * row_h + row_h * 0.1, x, y_above - (r - 1) * row_h - row_h * 0.1,
                       col = cols[bp$cat], lwd = 2.2, lend = 1)
    if (ylabel) graphics::text(xm, y_above - (seq_along(ids) - 0.5) * row_h, ids, pos = 2, cex = 0.8)
    graphics::rect(xm, y_below, 1, y_above, col = NA)
    # legend: the fewest columns that fit under the plot
    room <- (y_below - 0.025) - graphics::grconvertY(0.01, "ndc", "user")
    ttl <- paste0("Breakpoints by tag: ", color_key)
    fits <- function(nc, cx) {
        lg <- graphics::legend(xm, y_below - 0.025, legend = names_full, fill = cols, ncol = nc, cex = cx,
                               bty = "n", title = ttl, plot = FALSE, x.intersp = 0.6, y.intersp = 1.25)
        lg$rect$h <= room && lg$rect$w <= 1 - xm + 0.08
    }
    nc <- NA
    for (k in 1:8) {
        ok <- Filter(function(n) fits(n, legend_cex), seq_len(min(length(cols), 5)))
        if (length(ok)) { nc <- ok[1]; break }
        legend_cex <- legend_cex * 0.9
    }
    if (is.na(nc)) nc <- min(length(cols), 5)
    graphics::legend(xm, y_below - 0.025, legend = names_full, fill = cols, border = "white", ncol = nc,
                     cex = legend_cex, bty = "n", xpd = NA, title = ttl, title.adj = 0, title.font = 2,
                     x.intersp = 0.6, y.intersp = 1.25)
    invisible(data.frame(sample = bp[["Sample ID"]], chr = bp$Chr, position = bp$pos, category = bp$cat,
                         stringsAsFactors = FALSE))
}

#' @keywords internal
breakpoint_build <- function(ref_list) {
    if (length(ref_list) <= 1) {
        b <- if (is.null(ref_list)) "GRCh38" else ref_list
        ref_list <- utils::read.delim(if (file.exists(b)) b else file.path("Builds", paste0("cytoBand_", b, ".txt")),
                                      header = FALSE, stringsAsFactors = FALSE)
    }
    r <- as.data.frame(ref_list, stringsAsFactors = FALSE)[, 1:3]
    r[[1]] <- ifelse(grepl("^chr", r[[1]]), r[[1]], paste0("chr", r[[1]]))
    len <- tapply(as.numeric(r[[3]]), r[[1]], max)
    n <- sub("^chr", "", names(len))
    o <- suppressWarnings(as.numeric(n)); o[n == "X"] <- 23; o[n == "Y"] <- 24
    len <- len[!is.na(o)][order(o[!is.na(o)])]
    st <- c(0, cumsum(as.numeric(len)))[seq_along(len)]
    list(len = len, start = stats::setNames(st, names(len)), total = sum(as.numeric(len)))
}

#' @keywords internal
breakpoint_category <- function(bp, color_key) {
    type <- sub("\\|chrom_.*$", "", sub("^#", "", bp$Type))
    if (identical(color_key, "type") || !"Tags" %in% colnames(bp)) return(type)
    v <- vapply(strsplit(as.character(bp$Tags), ";", fixed = TRUE), function(p) {
        kv <- strsplit(p, "=", fixed = TRUE)
        hit <- vapply(kv, function(x) length(x) == 2 && x[1] == color_key, logical(1))
        if (any(hit)) kv[[which(hit)[1]]][2] else NA_character_
    }, character(1))
    ifelse(is.na(v), type, v)
}

#' @keywords internal
breakpoint_colors <- function(cats, color_key, color_table_fun) {
    ct <- tryCatch(color_table_fun(), error = function(e) NULL)
    cols <- rep(NA_character_, length(cats))
    if (!is.null(ct)) {
        sub_ct <- ct[ct$key == color_key, , drop = FALSE]
        cats <- c(intersect(sub_ct$value, cats), setdiff(cats, sub_ct$value))
        cols <- sub_ct$color[match(cats, sub_ct$value)]
    }
    fill <- c("#5171d9", "#4a935c", "#c4973d", "#d3603f", "#6f5398", "#1f9bb0", "#b34376", "#7f9fe0")
    cols[is.na(cols)] <- rep(fill, length.out = sum(is.na(cols)))
    stats::setNames(cols, cats)
}
