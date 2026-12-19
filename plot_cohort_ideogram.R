#' Cohort ideogram: gains, losses and fusion breakpoints on every chromosome
#'
#' @description
#' One banded ideogram per chromosome (each in its own colour, as in the
#' ideograms), as in the cohort summaries of the Mitelman database: to the
#' right of each chromosome, the share of samples with a loss (blue), a gain
#' (red) and a fusion, stacked by the tag value of the rebuilt chromosome
#' (default detail, coloured as the fusion graph). \code{lanes} chooses which
#' of the three are drawn.
#'
#' @param gainloss CytoConverter Result (Sample ID, Chr, Start, End, Type)
#' @param breakpoints CytoConverter Breakpoint_table (needs Kind, Chr,
#'   Position and Tags; only junctions are counted), or NULL
#' @param fusions "breakpoints" counts samples with a junction end in a bin;
#'   "segments" counts samples whose rebuilt chromosomes contain the bin (every
#'   section of the fusion table, not just the joins)
#' @param fusion_table CytoConverter Fusion_table (Sample ID, Chr, Start,
#'   End, Type, Tags), needed for fusions = "segments"
#' @param ref_list build (GRCh38, hg19, hg18, hg17)
#' @param color_key tag key that colours the breakpoints ("detail", "group",
#'   any key), or "type" for the legacy fusion types
#' @param bin_size bin width of the gains and losses in bp
#' @param fusion_bin_size bin width of the fusion breakpoints in bp
#' @param merge_clones count the clones of a sample (id_1, id_2 ...) once
#' @param n_samples number of samples the shares are of (default: every
#'   sample id in the two tables)
#' @param alterations result$Alteration_table. With fusions = "segments" and
#'   highlight not "none", only the altered parts of the rebuilt chromosomes
#'   that pass highlight_filter (every altered part by default; never the original material of the main chromosome) are
#'   counted, stacked by their part tag. The breakpoint lane (fusions =
#'   "breakpoints") is never highlighted.
#' @param highlight "part" (default), "part_group" or "none" (count every
#'   section of the fusion table, stacked by color_key)
#' @param highlight_filter which altered parts to count (filter_parts() in
#'   modules/fusiontags.R): "default" uses default_highlight_filter(), NULL
#'   counts every altered part
#' @param colored_chromosomes colour each chromosome in its own colour, as in
#'   the ideograms and chromosome pictures (default TRUE); FALSE draws grey
#'   G-bands
#' @param lanes which shares to draw to the right of each chromosome, in this
#'   order: any of "loss", "gain", "fusion" (default these three) and
#'   "breakpoint" (share of samples with a new breakpoint of any kind, from
#'   \code{breakpoints}, never highlighted)
#' @param title plot title
#' @param file PNG or PDF to draw into (NULL draws on the open device)
#' @param width,height size of the PNG in pixels (PDF: pixels / 150 inches)
#' @return invisibly, a list: gain and loss (per-bin share of samples with a
#'   gain and with a loss), fusions (per-bin share with a fusion, by tag
#'   value; NULL without fusion data), n_samples and hover (one rectangle per
#'   bin in plot coordinates, 0 to 1, with the chromosome, band and the
#'   percentages of samples with a loss, gain and fusion there, for a hover
#'   readout in the web app)
#' @examples
#' \dontrun{
#' res <- CytoConverter(x, count_fusions = TRUE)
#' plot_cohort_ideogram(res$Result, res$Breakpoint_table, file = "cohort_ideogram.png")
#' }
plot_cohort_ideogram <- function(gainloss, breakpoints = NULL, ref_list = "GRCh38", color_key = "detail",
                                 fusions = c("breakpoints", "segments"), fusion_table = NULL,
                                 bin_size = 1e6, fusion_bin_size = 4e6, merge_clones = TRUE, n_samples = NULL,
                                 title = "Gains, losses and fusion breakpoints", file = NULL,
                                 width = 2400, height = 1700, alterations = NULL, highlight = "part",
                                 highlight_filter = "default", colored_chromosomes = TRUE,
                                 lanes = c("loss", "gain", "fusion")) {
    lanes <- intersect(lanes, c("loss", "gain", "fusion", "breakpoint"))
    if (!length(lanes)) lanes <- c("loss", "gain", "fusion")
    if (!exists("create_fusion_color_mapping", mode = "function")) source("modules/fusion_colors.R")
    bands <- utils::read.delim(if (file.exists(ref_list)) ref_list else file.path("Builds", paste0("cytoBand_", ref_list, ".txt")), header = FALSE,
                               stringsAsFactors = FALSE)
    chrs <- paste0("chr", c(1:22, "X", "Y"))
    bands <- bands[bands[, 1] %in% chrs, ]
    clen <- vapply(chrs, function(c) max(bands[bands[, 1] == c, 3]), numeric(1))
    base_id <- function(x) if (merge_clones) sub("_[0-9]+$", "", x) else x
    fusions <- match.arg(fusions)
    tag_cat <- function(tags, type) {
        if (identical(color_key, "type") || is.null(tags)) return(sub("\\|chrom_.*$", "", sub("^#", "", type)))
        v <- vapply(strsplit(as.character(tags), ";", fixed = TRUE), function(p) {
            h <- startsWith(p, paste0(color_key, "=")); if (any(h)) substring(p[which(h)[1]], nchar(color_key) + 2) else "none"
        }, character(1))
        paste0(color_key, "=", v)
    }

    gl <- as.data.frame(gainloss, stringsAsFactors = FALSE)
    if (nrow(gl) > 0 && identical(as.character(gl[1, 2]), "Chr")) gl <- gl[-1, ]
    gl <- gl[, 1:5]; colnames(gl) <- c("id", "chr", "start", "end", "type")
    gl$start <- as.numeric(gl$start); gl$end <- as.numeric(gl$end)
    gl$chr <- ifelse(grepl("^chr", gl$chr), gl$chr, paste0("chr", gl$chr))
    gl$sid <- base_id(gl$id)
    bp <- NULL; seg <- NULL
    if (fusions == "segments" && !is.null(alterations) && NROW(alterations) > 0 &&
        !is.null(highlight) && !identical(highlight, "none")) {
        # altered parts only, coloured by their part tag
        mod_tags <- modules::use("modules/fusiontags.R")
        if (identical(highlight_filter, "default")) highlight_filter <- mod_tags$default_highlight_filter()
        alterations <- mod_tags$filter_parts(as.data.frame(alterations, stringsAsFactors = FALSE, check.names = FALSE),
                                             highlight_filter)
        fusion_table <- alterations[alterations$Part != "original" & alterations$Chr != "?", , drop = FALSE]
        color_key <- highlight
    }
    if (fusions == "segments") {
        if (is.null(fusion_table)) stop("fusions = \"segments\" needs the fusion table")
        seg <- as.data.frame(fusion_table, stringsAsFactors = FALSE, check.names = FALSE)
        seg <- if (nrow(seg) == 0) NULL else data.frame(sid = base_id(seg[["Sample ID"]]),
                          chr = ifelse(grepl("^chr", seg$Chr), seg$Chr, paste0("chr", seg$Chr)),
                          start = as.numeric(seg$Start), end = as.numeric(seg$End),
                          cat = tag_cat(seg$Tags, seg$Type), stringsAsFactors = FALSE)
    } else if (!is.null(breakpoints) && NROW(breakpoints) > 0) {
        bp <- as.data.frame(breakpoints, stringsAsFactors = FALSE, check.names = FALSE)
        bp <- bp[bp$Kind == "junction", , drop = FALSE]
        bp$sid <- base_id(bp[["Sample ID"]])
        bp$pos <- as.numeric(bp$Position)
        bp$cat <- tag_cat(bp$Tags, bp$Type)
    }
    if (is.null(n_samples)) n_samples <- length(unique(c(gl$sid, bp$sid, seg$sid)))

    # samples with a change in each bin
    nb <- ceiling(clen / bin_size); fnb <- ceiling(clen / fusion_bin_size)
    count_ranges <- function(x) {
        out <- lapply(chrs, function(c) numeric(nb[c])); names(out) <- chrs
        x <- x[x$chr %in% chrs & x$end > x$start, ]
        if (nrow(x) == 0) return(out)
        b0 <- floor(x$start / bin_size) + 1; b1 <- floor((x$end - 1) / bin_size) + 1
        k <- unique(data.frame(sid = rep(x$sid, b1 - b0 + 1), chr = rep(x$chr, b1 - b0 + 1),
                               bin = unlist(mapply(seq, b0, b1, SIMPLIFY = FALSE)), stringsAsFactors = FALSE))
        for (c in unique(k$chr)) { t <- tabulate(k$bin[k$chr == c], nb[c]); out[[c]] <- t }
        out
    }
    gain <- count_ranges(gl[gl$type == "Gain", ])
    loss <- count_ranges(gl[gl$type == "Loss", ])
    cats <- character(0); fus <- NULL
    if (!is.null(seg) && nrow(seg) > 0) {
        seg <- seg[seg$chr %in% chrs & seg$end > seg$start, ]
        cmap <- create_fusion_color_mapping(unique(seg$cat))
        cats <- names(cmap)
        b0 <- floor(seg$start / fusion_bin_size) + 1; b1 <- floor((seg$end - 1) / fusion_bin_size) + 1
        k <- unique(data.frame(sid = rep(seg$sid, b1 - b0 + 1), chr = rep(seg$chr, b1 - b0 + 1),
                               bin = unlist(mapply(seq, b0, b1, SIMPLIFY = FALSE)),
                               cat = rep(seg$cat, b1 - b0 + 1), stringsAsFactors = FALSE))
        k$bin <- pmin(k$bin, fnb[k$chr])
        fus <- lapply(chrs, function(c) {
            m <- matrix(0, fnb[c], length(cats), dimnames = list(NULL, cats))
            kc <- k[k$chr == c, ]
            for (j in seq_along(cats)) m[, j] <- tabulate(kc$bin[kc$cat == cats[j]], fnb[c])
            m
        }); names(fus) <- chrs
    } else if (!is.null(bp) && nrow(bp) > 0) {
        bp <- bp[bp$Chr %in% chrs & !is.na(bp$pos), ]
        cmap <- create_fusion_color_mapping(unique(bp$cat))
        cats <- names(cmap)
        k <- unique(data.frame(sid = bp$sid, chr = bp$Chr, bin = floor(bp$pos / fusion_bin_size) + 1, cat = bp$cat,
                               stringsAsFactors = FALSE))
        k$bin <- pmin(k$bin, fnb[k$chr])
        fus <- lapply(chrs, function(c) {
            m <- matrix(0, fnb[c], length(cats), dimnames = list(NULL, cats))
            kc <- k[k$chr == c, ]
            for (j in seq_along(cats)) m[, j] <- tabulate(kc$bin[kc$cat == cats[j]], fnb[c])
            m
        }); names(fus) <- chrs
    }
    # every new breakpoint (any kind) per fusion bin, for the breakpoint lane
    brk <- NULL
    if ("breakpoint" %in% lanes && NROW(breakpoints) > 0) {
        b <- as.data.frame(breakpoints, stringsAsFactors = FALSE, check.names = FALSE)
        b <- data.frame(sid = base_id(b[["Sample ID"]]), chr = ifelse(grepl("^chr", b$Chr), b$Chr, paste0("chr", b$Chr)),
                        pos = as.numeric(b$Position), stringsAsFactors = FALSE)
        b <- b[b$chr %in% chrs & !is.na(b$pos), ]
        k <- unique(data.frame(sid = b$sid, chr = b$chr, bin = floor(b$pos / fusion_bin_size) + 1, stringsAsFactors = FALSE))
        k$bin <- pmin(k$bin, fnb[k$chr])
        brk <- lapply(chrs, function(c) tabulate(k$bin[k$chr == c], fnb[c])); names(brk) <- chrs
    }
    bmax <- if (is.null(brk)) 1 else max(1, unlist(brk)) / n_samples
    gmax <- max(1, unlist(gain), unlist(loss)) / n_samples
    fmax <- if (is.null(fus)) 1 else max(1, unlist(lapply(fus, rowSums))) / n_samples

    if (!is.null(file)) {
        if (grepl("\\.pdf$", file, ignore.case = TRUE)) grDevices::pdf(file, width = width / 150, height = height / 150)
        else grDevices::png(file, width = width, height = height, res = 150)
        on.exit(grDevices::dev.off(), add = TRUE)
    }
    ink <- "#191919"; ink2 <- "#666666"; gcol <- "#e8505b"; lcol <- "#3c8ce7"; bkcol <- "#7b5cd6"
    stain <- c(gneg = "#ffffff", gpos25 = "#c8c8c8", gpos50 = "#999999", gpos75 = "#666666",
               gpos100 = "#000000", gvar = "#dcdcdc", stalk = "#b4b4b4", acen = "#c0392b")
    op <- graphics::par(mar = c(0, 0, 0, 0), family = "sans"); on.exit(graphics::par(op), add = TRUE)
    graphics::plot.new(); graphics::plot.window(c(0, 1), c(0, 1), xaxs = "i", yaxs = "i")
    graphics::text(0.01, 0.975, title, adj = c(0, 0.5), cex = 1.25, col = ink)
    lane_words <- c(loss = "a loss", gain = "a gain",
                    fusion = if (fusions == "segments" && color_key %in% c("part", "part_group")) "an altered part of a rebuilt chromosome"
                             else if (fusions == "segments") "a fusion segment (any section of a rebuilt chromosome)" else "a fusion breakpoint",
                    breakpoint = "a new breakpoint (any kind)")
    lanes_drawn <- intersect(lanes, c("loss", "gain", if (!is.null(fus)) "fusion", if (!is.null(brk)) "breakpoint"))
    graphics::text(0.01, 0.945, paste0(n_samples, " samples; right of each chromosome, in this order: share with ",
                                       paste(lane_words[lanes_drawn], collapse = ", then with ")),
                   adj = c(0, 0.5), cex = 0.8, col = ink2)
    rows <- list(chrs[1:12], chrs[13:24])
    per <- if (length(cats)) ceiling(length(cats) / 4) else 0
    bottom <- 0.05 + per * 0.017 + 0.02                 # room for the scales and legend
    row_len <- c(max(clen[rows[[1]]]), max(clen[rows[[2]]]))
    yscale <- (0.9 - bottom - 0.06) / sum(row_len)
    top <- c(0.9, 0.9 - row_len[1] * yscale - 0.06); cw <- 0.98 / 12
    # every lane to the right of its chromosome, in the order asked for
    show_fus <- "fusion" %in% lanes && !is.null(fus)
    lane_set <- intersect(lanes, c("loss", "gain", if (show_fus) "fusion", if (!is.null(brk)) "breakpoint"))
    iw <- cw * 0.13; lane_w <- min(cw * 0.26, cw * 0.74 / max(1, length(lane_set)))
    lw <- gw <- fw <- lane_w
    cc_env <- new.env(); sys.source("plot_ideogram_fusion.R", envir = cc_env)
    hover <- list()   # one rectangle per gain/loss bin, for a hover readout
    full_cat <- if (length(cats)) stats::setNames(generate_fusion_legend_data(cmap)$display_name, cats) else character(0)
    band_at_pos <- function(c, p) {
        b <- bands[bands[, 1] == c & bands[, 2] <= p & bands[, 3] > p, 4]
        if (length(b)) paste0(sub("^chr", "", c), b[1]) else sub("^chr", "", c)
    }
    for (r in 1:2) for (i in seq_along(rows[[r]])) {
        c <- rows[[r]][i]
        x0 <- 0.01 + (i - 1) * cw + cw * 0.06            # left edge of the ideogram
        lane_x <- stats::setNames(x0 + iw + 0.003 + (seq_along(lane_set) - 1) * (lane_w + 0.002), lane_set)
        y <- function(p) top[r] - p * yscale
        b <- bands[bands[, 1] == c, ]
        st <- if (colored_chromosomes) vapply(as.character(b[, 5]), function(s) cc_env$chromosome_band_color(c, s), "") else
            stain[as.character(b[, 5])]
        st[is.na(st)] <- "#ffffff"
        graphics::rect(x0, y(b[, 3]), x0 + iw, y(b[, 2]), col = st, border = NA)
        graphics::rect(x0, y(clen[c]), x0 + iw, y(0), col = NA, border = "#444444", lwd = 0.6)
        ys <- y((seq_len(nb[c]) - 1) * bin_size); ye <- y(pmin(seq_len(nb[c]) * bin_size, clen[c]))
        l <- loss[[c]] / n_samples; g <- gain[[c]] / n_samples
        for (ln in lane_set) graphics::segments(lane_x[ln], y(0), lane_x[ln], y(clen[c]), col = "#e4e4e4", lwd = 0.5)
        if ("loss" %in% lane_set) { w <- l > 0; if (any(w)) graphics::rect(lane_x["loss"], ye[w], lane_x["loss"] + l[w] / gmax * lw, ys[w], col = lcol, border = NA) }
        if ("gain" %in% lane_set) { w <- g > 0; if (any(w)) graphics::rect(lane_x["gain"], ye[w], lane_x["gain"] + g[w] / gmax * gw, ys[w], col = gcol, border = NA) }
        if ("breakpoint" %in% lane_set) {
            v <- brk[[c]] / n_samples; w <- v > 0
            bys <- y((seq_len(fnb[c]) - 1) * fusion_bin_size); bye <- y(pmin(seq_len(fnb[c]) * fusion_bin_size, clen[c]))
            if (any(w)) graphics::rect(lane_x["breakpoint"], bye[w], lane_x["breakpoint"] + v[w] / bmax * lane_w, bys[w], col = bkcol, border = NA)
        }
        if (show_fus) {
            fx <- lane_x["fusion"]; left <- rep(fx, fnb[c])
            fys <- y((seq_len(fnb[c]) - 1) * fusion_bin_size); fye <- y(pmin(seq_len(fnb[c]) * fusion_bin_size, clen[c]))
            for (j in seq_along(cats)) {
                v <- fus[[c]][, j] / n_samples; w <- v > 0
                if (any(w)) graphics::rect(left[w], fye[w], left[w] + v[w] / fmax * fw, fys[w], col = cmap[j], border = NA)
                left <- left + v / fmax * fw
            }
        }
        graphics::text(x0 + iw / 2, top[r] + 0.015, sub("^chr", "", c), cex = 0.95,
                       col = if (colored_chromosomes) cc_env$chromosome_label_color(c) else ink)
        # hover regions: the whole column of the chromosome, bin by bin
        bs <- (seq_len(nb[c]) - 1) * bin_size; be <- pmin(seq_len(nb[c]) * bin_size, clen[c])
        fb <- pmin(floor((bs + be) / 2 / fusion_bin_size) + 1, fnb[c])
        fu <- if (is.null(fus)) rep("", nb[c]) else vapply(fb, function(k) {
            v <- fus[[c]][k, ] / n_samples
            v <- v[v > 0]
            if (!length(v)) "" else paste0(full_cat[names(v)], " ", round(100 * v, 1), "%", collapse = "; ")
        }, "")
        ftot <- if (is.null(fus)) rep(NA, nb[c]) else round(100 * rowSums(fus[[c]])[fb] / n_samples, 1)
        hover[[length(hover) + 1]] <- data.frame(
            x0 = x0 - 0.003, x1 = x0 + iw + 0.006 + length(lane_set) * (lane_w + 0.002), y0 = ye, y1 = ys,
            chr = sub("^chr", "", c), start = bs, end = be,
            band = vapply((bs + be) / 2, function(p) band_at_pos(c, p), ""),
            loss_pct = round(100 * loss[[c]] / n_samples, 1), gain_pct = round(100 * gain[[c]] / n_samples, 1),
            fusion_pct = ftot, fusion_detail = fu,
            breakpoint_pct = if (is.null(brk)) NA else round(100 * brk[[c]][fb] / n_samples, 1), stringsAsFactors = FALSE)
    }
    hover <- do.call(rbind, hover)
    # scales and legend
    sy <- bottom - 0.03
    if ("loss" %in% lane_set) {
        graphics::rect(0.01, sy, 0.01 + lw, sy + 0.012, col = lcol, border = NA)
        graphics::text(0.01 + lw + 0.004, sy + 0.006, paste0("loss: full width = ", round(100 * gmax), "% of samples"), adj = c(0, 0.5), cex = 0.7, col = ink2)
    }
    if ("gain" %in% lane_set) {
        graphics::rect(0.17, sy, 0.17 + gw, sy + 0.012, col = gcol, border = NA)
        graphics::text(0.17 + gw + 0.004, sy + 0.006, paste0("gain: full width = ", round(100 * gmax), "% of samples"), adj = c(0, 0.5), cex = 0.7, col = ink2)
    }
    if ("breakpoint" %in% lane_set) {
        graphics::rect(0.75, sy, 0.75 + lane_w, sy + 0.012, col = bkcol, border = NA)
        graphics::text(0.75 + lane_w + 0.004, sy + 0.006, paste0("breakpoints (", fusion_bin_size / 1e6, " Mb bins): full width = ", round(100 * bmax, 1), "% of samples"), adj = c(0, 0.5), cex = 0.7, col = ink2)
    }
    if (show_fus) {
        graphics::text(0.33, sy + 0.006, paste0(if (fusions == "segments" && color_key %in% c("part", "part_group")) "altered parts" else if (fusions == "segments") "fusion segments" else "fusion breakpoints", " (", fusion_bin_size / 1e6, " Mb bins, stacked by ", color_key, "): full width = ", round(100 * fmax, 1), "% of samples"),
                       adj = c(0, 0.5), cex = 0.7, col = ink2)
        lab <- generate_fusion_legend_data(cmap)$display_name
        for (j in seq_along(cats)) {
            cx <- 0.01 + ((j - 1) %/% per) * 0.245; cy <- sy - 0.022 - ((j - 1) %% per) * 0.017
            graphics::rect(cx, cy - 0.006, cx + 0.012, cy + 0.006, col = cmap[j], border = NA)
            graphics::text(cx + 0.016, cy, lab[j], adj = c(0, 0.5), cex = 0.62, col = ink)
        }
    }
    invisible(list(gain = gain, loss = loss, fusions = fus, breakpoints = brk, n_samples = n_samples, hover = hover))
}
