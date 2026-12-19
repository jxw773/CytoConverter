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

#' Share of samples with each kind of change on each chromosome
#'
#' Counts, for every chromosome, the samples with at least one gain, loss,
#' fusion (a rebuilt chromosome containing material of that chromosome) and
#' new breakpoint on it. Clones of a sample (id_1, id_2 ...) count once.
#'
#' @param gainloss CytoConverter Result (Sample ID, Chr, Start, End, Type)
#' @param fusion_table CytoConverter Fusion_table, or NULL
#' @param breakpoints CytoConverter Breakpoint_table, or NULL
#' @param ref_list build, for the chromosome names and order
#' @param n_samples number of samples the shares are of (default: every
#'   sample id in the tables)
#' @param merge_clones count the clones of a sample once (default TRUE)
#' @return data frame: Chr, then for gains, losses, fusions and breakpoints
#'   the number of samples (Gain_n ...) and the share in percent (Gain_pct ...)
chromosome_frequency_table <- function(gainloss, fusion_table = NULL, breakpoints = NULL, ref_list = "GRCh38",
                                       n_samples = NULL, merge_clones = TRUE) {
    ref <- breakpoint_build(ref_list)
    base_id <- function(x) if (merge_clones) sub("_[0-9]+$", "", x) else x
    norm_chr <- function(x) ifelse(grepl("^chr", x), x, paste0("chr", x))
    gl <- as.data.frame(gainloss, stringsAsFactors = FALSE, check.names = FALSE)
    if (nrow(gl) > 0 && identical(as.character(gl[1, 2]), "Chr")) gl <- gl[-1, ]
    gl <- if (nrow(gl) > 0) data.frame(id = base_id(gl[[1]]), chr = norm_chr(gl[[2]]), type = gl[[5]],
                                       stringsAsFactors = FALSE) else data.frame(id = character(0), chr = character(0), type = character(0))
    ft <- if (NROW(fusion_table) > 0) as.data.frame(fusion_table, stringsAsFactors = FALSE, check.names = FALSE) else NULL
    bp <- if (NROW(breakpoints) > 0) as.data.frame(breakpoints, stringsAsFactors = FALSE, check.names = FALSE) else NULL
    all_ids <- unique(c(gl$id, if (!is.null(ft)) base_id(ft[["Sample ID"]]), if (!is.null(bp)) base_id(bp[["Sample ID"]])))
    if (is.null(n_samples)) n_samples <- max(1, length(all_ids))
    count <- function(id, chr) {
        if (length(id) == 0) return(stats::setNames(rep(0, length(ref$len)), names(ref$len)))
        u <- unique(data.frame(id = id, chr = chr, stringsAsFactors = FALSE))
        vapply(names(ref$len), function(c) sum(u$chr == c), numeric(1))
    }
    g <- count(gl$id[gl$type == "Gain"], gl$chr[gl$type == "Gain"])
    l <- count(gl$id[gl$type == "Loss"], gl$chr[gl$type == "Loss"])
    f <- if (is.null(ft)) count(character(0), character(0)) else count(base_id(ft[["Sample ID"]]), norm_chr(ft$Chr))
    b <- if (is.null(bp)) count(character(0), character(0)) else count(base_id(bp[["Sample ID"]]), norm_chr(bp$Chr))
    pct <- function(n) round(100 * n / n_samples, 1)
    data.frame(Chr = names(ref$len), Gain_n = g, Gain_pct = pct(g), Loss_n = l, Loss_pct = pct(l),
               Fusion_n = f, Fusion_pct = pct(f), Breakpoint_n = b, Breakpoint_pct = pct(b),
               row.names = NULL, stringsAsFactors = FALSE)
}

#' Frequency of changes per chromosome
#'
#' @description
#' Four small panels on one shared scale: the share of samples with a gain,
#' a loss, a fusion and a new breakpoint on each chromosome
#' (chromosome_frequency_table()). Panels without data (no fusion or
#' breakpoint table) are left out.
#'
#' @inheritParams chromosome_frequency_table
#' @param title plot title
#' @param file PNG or PDF to draw into (NULL draws on the open device)
#' @param width,height size of the PNG in pixels (PDF: pixels / 150 inches)
#' @return invisibly, the frequency table; its "hover" attribute has one
#'   rectangle per chromosome in plot coordinates (0 to 1) with the counts and
#'   percentages, for a hover readout in the web app
#' @examples
#' \dontrun{
#' res <- CytoConverter(x, count_fusions = TRUE)
#' plot_chromosome_frequency(res$Result, res$Fusion_table, res$Breakpoint_table,
#'                           file = "chromosome_frequency.png")
#' }
plot_chromosome_frequency <- function(gainloss, fusion_table = NULL, breakpoints = NULL, ref_list = "GRCh38",
                                      n_samples = NULL, merge_clones = TRUE,
                                      title = "Changes per chromosome", file = NULL,
                                      width = 1800, height = 1200) {
    tab <- chromosome_frequency_table(gainloss, fusion_table, breakpoints, ref_list, n_samples, merge_clones)
    n <- if (is.null(n_samples)) {
        ids <- unique(c(sub(if (merge_clones) "_[0-9]+$" else "^$", "", as.data.frame(gainloss)[[1]]),
                        if (NROW(fusion_table)) sub(if (merge_clones) "_[0-9]+$" else "^$", "", fusion_table[["Sample ID"]]),
                        if (NROW(breakpoints)) sub(if (merge_clones) "_[0-9]+$" else "^$", "", breakpoints[["Sample ID"]])))
        length(setdiff(ids, "Sample ID"))
    } else n_samples
    panels <- list(list("Gain", "Gains", "#ec4647"), list("Loss", "Losses", "#257de0"))
    if (NROW(fusion_table) > 0) panels[[length(panels) + 1]] <- list("Fusion", "Fusions (rebuilt chromosomes with material of the chromosome)", "#6f5fc8")
    if (NROW(breakpoints) > 0) panels[[length(panels) + 1]] <- list("Breakpoint", "New breakpoints", "#555555")
    if (!is.null(file)) {
        if (grepl("\\.pdf$", file, ignore.case = TRUE)) grDevices::pdf(file, width = width / 150, height = height / 150)
        else grDevices::png(file, width = width, height = height, res = 130)
        on.exit(grDevices::dev.off(), add = TRUE)
    }
    ink <- "#191919"; ink2 <- "#666666"; grid <- "#e6e6e6"
    top <- max(5, ceiling(max(unlist(tab[paste0(vapply(panels, `[[`, "", 1), "_pct")])) / 10) * 10)
    # one coordinate system (0 to 1) for all panels, so a hover position maps
    # straight to a chromosome
    op <- graphics::par(mar = c(0, 0, 0, 0), las = 1); on.exit(graphics::par(op), add = TRUE)
    graphics::plot.new(); graphics::plot.window(c(0, 1), c(0, 1), xaxs = "i", yaxs = "i")
    graphics::text(0.01, 0.975, title, adj = c(0, 0.5), cex = 1.1, col = ink)
    graphics::text(0.01, 0.945, paste0("share of ", n, " samples with at least one change on the chromosome (clones of a sample count once)"),
                   adj = c(0, 0.5), cex = 0.8, col = ink2)
    chr_lab <- sub("^chr", "", tab$Chr)
    nchr <- length(chr_lab)
    xl <- 0.06; xr <- 0.99; cwid <- (xr - xl) / nchr
    xc <- xl + (seq_len(nchr) - 0.5) * cwid
    ptop <- 0.91; pbot <- 0.03; gap <- 0.045
    ph <- (ptop - pbot - gap * (length(panels) - 1)) / length(panels)
    ticks <- pretty(c(0, top), n = 4); ticks <- ticks[ticks <= top]
    for (j in seq_along(panels)) {
        p <- panels[[j]]
        v <- tab[[paste0(p[[1]], "_pct")]]; k <- tab[[paste0(p[[1]], "_n")]]
        y1 <- ptop - (j - 1) * (ph + gap); y0 <- y1 - ph + 0.03   # 0.03 for the chromosome names
        yv <- function(x) y0 + x / top * (y1 - 0.03 - y0)
        graphics::segments(xl, yv(ticks), xr, yv(ticks), col = grid)
        graphics::text(xl - 0.005, yv(ticks), paste0(ticks, "%"), adj = c(1, 0.5), cex = 0.75, col = ink2)
        graphics::rect(xc - cwid * 0.32, y0, xc + cwid * 0.32, yv(v), col = p[[3]], border = NA)
        graphics::segments(xl, y0, xr, y0, col = "#999999")
        graphics::text(xc, y0 - 0.012, chr_lab, cex = 0.75, col = ink2)
        hi <- which(v > 0 & v >= sort(v, decreasing = TRUE)[min(3, length(v))])
        if (length(hi)) graphics::text(xc[hi], yv(v[hi]) + 0.008, paste0(v[hi], "% (", k[hi], ")"), cex = 0.65, col = ink)
        graphics::text(xl, y1, p[[2]], adj = c(0, 0), cex = 0.85, font = 2, col = ink)
    }
    hover <- data.frame(x0 = xc - cwid / 2, x1 = xc + cwid / 2, y0 = pbot - 0.03, y1 = ptop + 0.03,
                        tab, stringsAsFactors = FALSE, check.names = FALSE)
    attr(tab, "hover") <- hover
    invisible(tab)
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
