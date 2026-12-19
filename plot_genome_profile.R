#' Genome-wide profile of gains, losses and fusions across a cohort
#'
#' @description
#' Two panels along the whole genome, chromosome by chromosome: the share of
#' samples with a gain (up, red) and with a loss (down, blue) in each bin, and
#' below it, taller, the share of samples with a fusion in each bin, stacked
#' by a tag key of the rebuilt chromosome (default group). Fusions are every
#' section of the rebuilt chromosomes (segments, from the fusion table) or the
#' junction ends (breakpoints, from the breakpoint table). Banded chromosome
#' pictures run under each panel, each chromosome in its own colour as in the
#' ideograms (or grey).
#'
#' @param gainloss CytoConverter Result (Sample ID, Chr, Start, End, Type)
#' @param fusion_table CytoConverter Fusion_table (needed for fusions = "segments")
#' @param breakpoints CytoConverter Breakpoint_table (needed for fusions = "breakpoints")
#' @param fusions "segments" (default) or "breakpoints"
#' @param color_key tag key that stacks the fusions ("group", "detail", any
#'   key), or "type" for the legacy fusion types
#' @param ref_list build (GRCh38, hg19, hg18, hg17, or a cytoBand file)
#' @param bin_size bin width of the gains and losses in bp (default 1 Mb)
#' @param fusion_bin_size bin width of the fusions in bp (default 5 Mb)
#' @param merge_clones count the clones of a sample (id_1, id_2 ...) once
#' @param n_samples number of samples the shares are of (default: every
#'   sample id in the tables)
#' @param chromosome_pictures draw the banded chromosome pictures (default TRUE)
#' @param colored_chromosomes colour each chromosome picture in its own colour
#'   (default TRUE); FALSE draws grey G-bands
#' @param panels which panels to draw: "gainloss", "breakpoint" (share of
#'   samples with a new breakpoint, from \code{breakpoints}: every kind, also
#'   deletions and added material) and "fusion", drawn in this order
#' @param title plot title
#' @param file PNG or PDF to draw into (NULL draws on the open device)
#' @param width,height size of the PNG in pixels (PDF: pixels / 150 inches)
#' @return invisibly, a list: hover (one rectangle per bin in plot coordinates,
#'   0 to 1, with the chromosome, band and percentages, for a hover readout),
#'   gain, loss and fusion counts per bin, and n_samples
#' @examples
#' \dontrun{
#' res <- CytoConverter(x, count_fusions = TRUE)
#' plot_genome_profile(res$Result, res$Fusion_table, file = "genome_profile.png")
#' }
plot_genome_profile <- function(gainloss, fusion_table = NULL, breakpoints = NULL,
                                fusions = c("segments", "breakpoints"), color_key = "group",
                                ref_list = "GRCh38", bin_size = 1e6, fusion_bin_size = 5e6,
                                merge_clones = TRUE, n_samples = NULL, chromosome_pictures = TRUE,
                                colored_chromosomes = TRUE, panels = c("gainloss", "fusion"),
                                title = "Gains, losses and fusions across the cohort", file = NULL,
                                width = 2400, height = 1500) {
    fusions <- match.arg(fusions)
    env <- environment()
    source("modules/fusion_colors.R", local = env)
    cc <- new.env(); sys.source("plot_ideogram_fusion.R", envir = cc)
    f <- if (length(ref_list) == 1 && file.exists(ref_list)) ref_list else file.path("Builds", paste0("cytoBand_", ref_list, ".txt"))
    bands <- utils::read.delim(f, header = FALSE, stringsAsFactors = FALSE)
    bands[[1]] <- ifelse(grepl("^chr", bands[[1]]), bands[[1]], paste0("chr", bands[[1]]))
    chrs <- paste0("chr", c(1:22, "X", "Y")); chrs <- chrs[chrs %in% bands[[1]]]
    clen <- vapply(chrs, function(c) max(as.numeric(bands[bands[[1]] == c, 3])), numeric(1))
    off <- stats::setNames(c(0, cumsum(clen))[seq_along(chrs)], chrs); G <- sum(clen)
    base_id <- function(x) if (merge_clones) sub("_[0-9]+$", "", x) else x
    norm_chr <- function(x) ifelse(grepl("^chr", x), x, paste0("chr", x))
    tag_cat <- function(tags, type) {
        tt <- sub("\\|chrom_.*$", "", sub("^#", "", type))
        if (identical(color_key, "type") || is.null(tags)) return(tt)
        v <- vapply(strsplit(as.character(tags), ";", fixed = TRUE), function(p) {
            kv <- strsplit(p, "=", fixed = TRUE)
            hit <- vapply(kv, function(x) length(x) == 2 && x[1] == color_key, logical(1))
            if (any(hit)) kv[[which(hit)[1]]][2] else NA_character_
        }, character(1))
        ifelse(is.na(v), tt, v)
    }

    # ---- counts ---------------------------------------------------------------
    gl <- as.data.frame(gainloss, stringsAsFactors = FALSE, check.names = FALSE)
    if (nrow(gl) > 0 && identical(as.character(gl[1, 2]), "Chr")) gl <- gl[-1, ]
    gl <- if (nrow(gl) > 0) data.frame(sid = base_id(gl[[1]]), chr = norm_chr(gl[[2]]), s = as.numeric(gl[[3]]),
                                       e = as.numeric(gl[[4]]), type = gl[[5]], stringsAsFactors = FALSE) else
        data.frame(sid = character(0), chr = character(0), s = numeric(0), e = numeric(0), type = character(0))
    gl <- gl[gl$chr %in% chrs & gl$e > gl$s, ]
    seg <- NULL
    if (fusions == "segments" && NROW(fusion_table) > 0) {
        ft <- as.data.frame(fusion_table, stringsAsFactors = FALSE, check.names = FALSE)
        seg <- data.frame(sid = base_id(ft[["Sample ID"]]), chr = norm_chr(ft$Chr), s = as.numeric(ft$Start),
                          e = as.numeric(ft$End), cat = tag_cat(if ("Tags" %in% colnames(ft)) ft$Tags else NULL, ft$Type),
                          stringsAsFactors = FALSE)
    } else if (fusions == "breakpoints" && NROW(breakpoints) > 0) {
        bp <- as.data.frame(breakpoints, stringsAsFactors = FALSE, check.names = FALSE)
        if ("Kind" %in% colnames(bp)) bp <- bp[bp$Kind == "junction", , drop = FALSE]
        p <- as.numeric(bp$Position)
        seg <- data.frame(sid = base_id(bp[["Sample ID"]]), chr = norm_chr(bp$Chr), s = p, e = p + 1,
                          cat = tag_cat(if ("Tags" %in% colnames(bp)) bp$Tags else NULL, bp$Type), stringsAsFactors = FALSE)
    }
    if (!is.null(seg)) seg <- seg[seg$chr %in% chrs & !is.na(seg$s) & seg$e > seg$s, ]
    if (is.null(n_samples)) n_samples <- max(1, length(unique(c(gl$sid, seg$sid))))
    nb <- ceiling(G / bin_size); fnb <- ceiling(G / fusion_bin_size)
    bin_sets <- function(x, size, n) {   # samples per genome bin (unique)
        if (is.null(x) || nrow(x) == 0) return(numeric(n))
        b0 <- floor((off[x$chr] + x$s) / size) + 1; b1 <- pmin(floor((off[x$chr] + x$e - 1) / size) + 1, n)
        k <- unique(data.frame(sid = rep(x$sid, b1 - b0 + 1), bin = unlist(mapply(seq, b0, b1, SIMPLIFY = FALSE))))
        tabulate(k$bin, n)
    }
    gain <- bin_sets(gl[gl$type == "Gain", ], bin_size, nb)
    loss <- bin_sets(gl[gl$type == "Loss", ], bin_size, nb)
    cats <- character(0); fus <- NULL; cat_n <- integer(0)
    if (!is.null(seg) && nrow(seg) > 0) {
        ctab <- tryCatch(fusion_color_table(), error = function(e) NULL)
        order_ref <- if (!is.null(ctab)) ctab$value[ctab$key == color_key] else character(0)
        u <- unique(seg$cat)
        cats <- c(intersect(order_ref, u), sort(setdiff(u, order_ref)))
        fus <- vapply(cats, function(k) bin_sets(seg[seg$cat == k, ], fusion_bin_size, fnb), numeric(fnb))
        if (is.null(dim(fus))) fus <- matrix(fus, ncol = length(cats), dimnames = list(NULL, cats))
        cat_n <- vapply(cats, function(k) length(unique(seg$sid[seg$cat == k])), integer(1))
        cols <- if (!is.null(ctab)) ctab$color[ctab$key == color_key][match(cats, ctab$value[ctab$key == color_key])] else rep(NA, length(cats))
        fill <- c("#5b6ee1", "#14b39a", "#e99a1c", "#e5603a", "#b0408a", "#1196c2", "#6b4fa0", "#8ea8f8")
        cols[is.na(cols)] <- rep(fill, length.out = sum(is.na(cols)))
        names(cols) <- cats
        labs <- if (identical(color_key, "type")) cats else tag_full_names(color_key, cats)
    }
    show_gl <- "gainloss" %in% panels; show_fu <- "fusion" %in% panels && length(cats) > 0
    # every new breakpoint (any kind) per fusion bin
    brk <- NULL
    if ("breakpoint" %in% panels && NROW(breakpoints) > 0) {
        b <- as.data.frame(breakpoints, stringsAsFactors = FALSE, check.names = FALSE)
        p <- as.numeric(b$Position)
        b <- data.frame(sid = base_id(b[["Sample ID"]]), chr = norm_chr(b$Chr), s = p, e = p + 1, stringsAsFactors = FALSE)
        b <- b[b$chr %in% chrs & !is.na(b$s), ]
        brk <- bin_sets(b, fusion_bin_size, fnb)
    }
    show_bk <- !is.null(brk)
    n_pan <- show_gl + show_bk + show_fu

    # ---- layout (one coordinate system, 0 to 1) ---------------------------------
    if (!is.null(file)) {
        if (grepl("\\.pdf$", file, ignore.case = TRUE)) grDevices::pdf(file, width = width / 150, height = height / 150)
        else grDevices::png(file, width = width, height = height, res = 150)
        on.exit(grDevices::dev.off(), add = TRUE)
    }
    ink <- "#191919"; ink2 <- "#666666"; grid <- "#e7e7e7"; shade <- "#f5f5f5"
    gcol <- "#e8505b"; lcol <- "#3c8ce7"; bkcol <- "#7b5cd6"
    op <- graphics::par(mar = c(0, 0, 0, 0), family = "sans"); on.exit(graphics::par(op), add = TRUE)
    graphics::plot.new(); graphics::plot.window(c(0, 1), c(0, 1), xaxs = "i", yaxs = "i")
    xl <- 0.07; xr <- 0.99
    gx <- function(p) xl + p / G * (xr - xl)
    n_leg_rows <- if (show_fu) ceiling(length(cats) / 3) else 0
    leg_h <- if (show_fu) 0.03 + n_leg_rows * 0.026 else 0
    strip_h <- if (chromosome_pictures) 0.022 else 0
    lab_h <- 0.028
    top <- 0.92; bottom <- 0.02 + leg_h
    avail <- top - bottom - (strip_h + lab_h) * n_pan - 0.06 * max(0, n_pan - 1)
    wts <- c(gl = 0.42, bk = 0.24, fu = 0.58) * c(show_gl, show_bk, show_fu)   # the fusion panel is the tallest
    h1 <- avail * wts[["gl"]] / sum(wts); hb <- avail * wts[["bk"]] / sum(wts); h2 <- avail * wts[["fu"]] / sum(wts)
    graphics::text(0.01, 0.975, title, adj = c(0, 0.5), cex = 1.15, col = ink)
    sub_txt <- paste0(n_samples, " samples; share with the change in ", bin_size / 1e6, " Mb bins",
                      if (show_fu) paste0("; fusions: ", if (fusions == "segments") "every section of the rebuilt chromosomes" else "junction ends",
                                          ", ", fusion_bin_size / 1e6, " Mb bins, stacked by tag ", color_key) else "",
                      if (show_bk) paste0("; breakpoints: every new breakpoint, ", fusion_bin_size / 1e6, " Mb bins") else "")
    graphics::text(0.01, 0.948, sub_txt, adj = c(0, 0.5), cex = 0.75, col = ink2)

    draw_strip <- function(y0, y1) {
        for (c in chrs) {
            b <- bands[bands[[1]] == c, ]
            st <- as.character(b[[5]])
            col <- if (colored_chromosomes) vapply(st, function(s) cc$chromosome_band_color(c, s), "") else
                c(gneg = "#ffffff", gpos25 = "#c8c8c8", gpos50 = "#999999", gpos75 = "#666666", gpos100 = "#000000",
                  gvar = "#dcdcdc", stalk = "#b4b4b4", acen = "#c0392b")[st]
            col[is.na(col)] <- "#ffffff"
            graphics::rect(gx(off[c] + as.numeric(b[[2]])), y0, gx(off[c] + as.numeric(b[[3]])), y1, col = col, border = NA)
            graphics::rect(gx(off[c]), y0, gx(off[c] + clen[c]), y1, col = NA, border = "#555555", lwd = 0.5)
        }
    }
    draw_chr_labels <- function(y) {
        lc <- if (colored_chromosomes) vapply(chrs, function(c) cc$chromosome_label_color(c), "") else rep(ink2, length(chrs))
        graphics::text(gx(off + clen / 2), y, sub("^chr", "", chrs), cex = 0.8, col = lc)
    }
    shade_cols <- function(y0, y1) {
        for (i in seq_along(chrs)) if (i %% 2 == 1) graphics::rect(gx(off[i]), y0, gx(off[i] + clen[i]), y1, col = shade, border = NA)
    }
    # neighbouring bins of the same height as one rectangle (no seams on screen)
    run_rect <- function(x0, x1, ya, yb, w, col) {
        key <- ifelse(w, paste(round(ya, 6), round(yb, 6)), NA)
        r <- rle(key); e <- cumsum(r$lengths); s <- e - r$lengths + 1
        k <- !is.na(r$values)
        if (any(k)) graphics::rect(x0[s[k]], ya[s[k]], x1[e[k]], yb[s[k]], col = col, border = NA)
    }
    hover <- list(); y <- top
    bs <- (seq_len(nb) - 1) * bin_size; bchr <- chrs[findInterval(bs, off)]
    band_of <- function(c, p) {
        b <- bands[bands[[1]] == c & as.numeric(bands[[2]]) <= p & as.numeric(bands[[3]]) > p, 4]
        if (length(b)) paste0(sub("^chr", "", c), b[1]) else sub("^chr", "", c)
    }
    if (show_gl) {
        y1 <- y; y0 <- y - h1; mid <- (y0 + y1) / 2
        m <- max(1, gain, loss) / n_samples
        top_pct <- ceiling(100 * m / 5) * 5
        yv <- function(v) mid + v / (top_pct / 100) * (y1 - mid) * 0.95
        shade_cols(y0, y1)
        tk <- pretty(c(0, top_pct), n = 3); tk <- tk[tk <= top_pct]
        graphics::segments(xl, c(yv(tk / 100), yv(-tk / 100)), xr, c(yv(tk / 100), yv(-tk / 100)), col = grid, lwd = 0.6)
        graphics::text(xl - 0.004, c(yv(tk / 100), yv(-tk[-1] / 100)), paste0(c(tk, tk[-1]), "%"), adj = c(1, 0.5), cex = 0.7, col = ink2)
        x0 <- gx(bs); x1 <- gx(pmin(bs + bin_size, G))
        run_rect(x0, x1, rep(mid, length(x0)), yv(gain / n_samples), gain > 0, gcol)
        run_rect(x0, x1, yv(-loss / n_samples), rep(mid, length(x0)), loss > 0, lcol)
        graphics::segments(xl, mid, xr, mid, col = "#bbbbbb", lwd = 0.8)
        graphics::text(xl + 0.004, y1 - 0.012, "Gain", adj = c(0, 0.5), cex = 0.8, font = 2, col = ink)
        graphics::text(xl + 0.004, y0 + 0.012, "Loss", adj = c(0, 0.5), cex = 0.8, font = 2, col = ink)
        graphics::text(0.012, mid, "share of samples", srt = 90, cex = 0.75, col = ink2)
        pos <- bs + bin_size / 2 - off[bchr]
        hover[[1]] <- data.frame(panel = "gainloss", x0 = x0, x1 = x1, y0 = y0, y1 = y1, chr = sub("^chr", "", bchr),
                                 start = bs - off[bchr], end = pmin(bs + bin_size, G) - off[bchr],
                                 band = mapply(band_of, bchr, pos), gain_n = gain, gain_pct = round(100 * gain / n_samples, 1),
                                 loss_n = loss, loss_pct = round(100 * loss / n_samples, 1), detail = "",
                                 stringsAsFactors = FALSE)
        y <- y0
        if (chromosome_pictures) { draw_strip(y - strip_h * 0.9, y - strip_h * 0.15); y <- y - strip_h }
        draw_chr_labels(y - lab_h / 2); y <- y - lab_h - (if (show_fu || show_bk) 0.06 else 0)
    }
    if (show_bk) {
        y1 <- y; y0 <- y - hb
        m <- max(1, brk) / n_samples; top_pct <- ceiling(100 * m / 5) * 5
        yv <- function(v) y0 + v / (top_pct / 100) * (y1 - y0) * 0.95
        shade_cols(y0, y1)
        tk <- pretty(c(0, top_pct), n = 3); tk <- tk[tk <= top_pct]
        graphics::segments(xl, yv(tk / 100), xr, yv(tk / 100), col = grid, lwd = 0.6)
        graphics::text(xl - 0.004, yv(tk / 100), paste0(tk, "%"), adj = c(1, 0.5), cex = 0.7, col = ink2)
        fs <- (seq_len(fnb) - 1) * fusion_bin_size
        x0 <- gx(fs); x1 <- gx(pmin(fs + fusion_bin_size, G))
        run_rect(x0, x1, rep(yv(0), fnb), yv(brk / n_samples), brk > 0, bkcol)
        graphics::segments(xl, y0, xr, y0, col = "#bbbbbb", lwd = 0.8)
        graphics::text(xl + 0.004, y1 - 0.012, "Breakpoints", adj = c(0, 0.5), cex = 0.8, font = 2, col = ink)
        graphics::text(0.012, (y0 + y1) / 2, "share of samples", srt = 90, cex = 0.75, col = ink2)
        kchr <- chrs[findInterval(fs, off)]
        hover[[length(hover) + 1]] <- data.frame(panel = "breakpoint", x0 = x0, x1 = x1, y0 = y0, y1 = y1, chr = sub("^chr", "", kchr),
                                                 start = fs - off[kchr], end = pmin(fs + fusion_bin_size, G) - off[kchr],
                                                 band = mapply(band_of, kchr, fs + fusion_bin_size / 2 - off[kchr]),
                                                 gain_n = brk, gain_pct = round(100 * brk / n_samples, 1), loss_n = NA, loss_pct = NA,
                                                 detail = "", stringsAsFactors = FALSE)
        y <- y0
        if (chromosome_pictures) { draw_strip(y - strip_h * 0.9, y - strip_h * 0.15); y <- y - strip_h }
        draw_chr_labels(y - lab_h / 2); y <- y - lab_h - (if (show_fu) 0.06 else 0)
    }
    if (show_fu) {
        y1 <- y; y0 <- y - h2
        tot <- rowSums(fus)
        m <- max(1, tot) / n_samples; top_pct <- ceiling(100 * m / 5) * 5
        yv <- function(v) y0 + v / (top_pct / 100) * (y1 - y0) * 0.95
        shade_cols(y0, y1)
        tk <- pretty(c(0, top_pct), n = 4); tk <- tk[tk <= top_pct]
        graphics::segments(xl, yv(tk / 100), xr, yv(tk / 100), col = grid, lwd = 0.6)
        graphics::text(xl - 0.004, yv(tk / 100), paste0(tk, "%"), adj = c(1, 0.5), cex = 0.7, col = ink2)
        fs <- (seq_len(fnb) - 1) * fusion_bin_size
        x0 <- gx(fs); x1 <- gx(pmin(fs + fusion_bin_size, G)); base <- rep(0, fnb)
        for (k in cats) {
            v <- fus[, k] / n_samples; w <- v > 0
            if (any(w)) run_rect(x0, x1, yv(base), yv(base + v), w, cols[k])
            base <- base + v
        }
        graphics::segments(xl, y0, xr, y0, col = "#bbbbbb", lwd = 0.8)
        graphics::text(xl + 0.004, y1 - 0.012, if (fusions == "segments") "Fusion segments" else "Fusion breakpoints",
                       adj = c(0, 0.5), cex = 0.8, font = 2, col = ink)
        graphics::text(0.012, (y0 + y1) / 2, "share of samples", srt = 90, cex = 0.75, col = ink2)
        fchr <- chrs[findInterval(fs, off)]
        det <- vapply(seq_len(fnb), function(i) {
            v <- fus[i, ]; v <- v[v > 0]
            if (!length(v)) "" else paste0(labs[match(names(v), cats)], ": ", round(100 * v / n_samples, 1), "%", collapse = "<br>")
        }, "")
        hover[[length(hover) + 1]] <- data.frame(panel = "fusion", x0 = x0, x1 = x1, y0 = y0, y1 = y1, chr = sub("^chr", "", fchr),
                                                 start = fs - off[fchr], end = pmin(fs + fusion_bin_size, G) - off[fchr],
                                                 band = mapply(band_of, fchr, fs + fusion_bin_size / 2 - off[fchr]),
                                                 gain_n = NA, gain_pct = round(100 * tot / n_samples, 1), loss_n = NA, loss_pct = NA,
                                                 detail = det, stringsAsFactors = FALSE)
        y <- y0
        if (chromosome_pictures) { draw_strip(y - strip_h * 0.9, y - strip_h * 0.15); y <- y - strip_h }
        draw_chr_labels(y - lab_h / 2); y <- y - lab_h
        # legend: full names with the number of samples, in three columns
        ly <- y - 0.02
        graphics::text(xl, ly, paste0("tag: ", color_key, " (samples)"), adj = c(0, 0.5), cex = 0.8, font = 2, col = ink)
        cw <- (xr - xl) / 3
        for (j in seq_along(cats)) {
            cx <- xl + ((j - 1) %% 3) * cw; cy <- ly - 0.026 * (1 + (j - 1) %/% 3)
            graphics::rect(cx, cy - 0.008, cx + 0.014, cy + 0.008, col = cols[j], border = NA)
            graphics::text(cx + 0.02, cy, paste0(labs[j], " (", cat_n[j], ")"), adj = c(0, 0.5), cex = 0.8, col = ink)
        }
    }
    invisible(list(hover = do.call(rbind, hover), gain = gain, loss = loss, fusions = fus, breakpoints = brk, n_samples = n_samples))
}
