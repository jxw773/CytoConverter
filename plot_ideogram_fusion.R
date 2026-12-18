#' Karyotype ideograms with derivative chromosomes
#'
#' @description
#' Draws, for each clone, a banded ideogram of the normal chromosomes involved
#' in its structural changes, followed by the rebuilt derivative chromosomes.
#' Each derivative is drawn segment by segment from the Derivative_table that
#' CytoConverter returns with count_fusions = TRUE: bands come from the same
#' cytoband file as the run, segments in reverse orientation are drawn upside
#' down, junctions are marked, and every derivative is outlined in the colour
#' of its fusion type, using the same palette as plot_cyto_graph_fusion().
#' Every chromosome (1-22, X, Y) has its own colour from chromosome_colors():
#' G-bands are drawn as light-to-dark shades of that colour, so each piece of a
#' derivative shows which chromosome it came from. Centromeres are hatched.
#'
#' @param derivative_table result$Derivative_table from CytoConverter()
#' @param fusion_table result$Fusion_table; used so colours match the fusion
#'   graph (defaults to the types found in derivative_table)
#' @param ref_list build name ("GRCh38", "hg19", "hg18", "hg17") or a cytoband table
#' @param samples clone ids to draw (default: all clones in derivative_table)
#' @param karyotypes optional named character vector clone id -> karyotype,
#'   printed under the title
#'
#' @examples
#' \dontrun{
#' r <- CytoConverter(data, count_fusions = TRUE)
#' pdf("ideograms.pdf", width = 11, height = 8.5)
#' plot_ideogram_fusion(r$Derivative_table, r$Fusion_table)
#' dev.off()
#' }
plot_ideogram_fusion <- function(derivative_table, fusion_table = NULL, ref_list = "GRCh38",
                                 samples = NULL, karyotypes = NULL) {
    source("modules/fusion_colors.R", local = TRUE)

    if (is.null(derivative_table) || nrow(derivative_table) == 0) {
        plot.new(); text(0.5, 0.5, "No structural changes to draw")
        return(invisible(NULL))
    }
    der <- as.data.frame(derivative_table, stringsAsFactors = FALSE, check.names = FALSE)
    der$Start <- as.numeric(der$Start); der$End <- as.numeric(der$End)
    der$Copies <- as.numeric(der$Copies)

    # ---- reference bands ------------------------------------------------------
    if (length(ref_list) <= 1) {
        files <- c(GRCh38 = "Builds/cytoBand_GRCh38.txt", hg19 = "Builds/cytoBand_hg19.txt",
                   hg18 = "Builds/cytoBand_hg18.txt", hg17 = "Builds/cytoBand_hg17.txt")
        ref_list <- utils::read.delim(files[[if (is.null(ref_list)) "GRCh38" else ref_list]],
                                      header = FALSE, stringsAsFactors = FALSE)
    }
    bands <- as.data.frame(ref_list, stringsAsFactors = FALSE)[, 1:5]
    colnames(bands) <- c("chr", "start", "end", "band", "stain")
    bands$start <- as.numeric(bands$start); bands$end <- as.numeric(bands$end)
    chr_len <- tapply(bands$end, bands$chr, max)
    stain_col <- c(gneg = "white", gpos25 = "#D0D0D0", gpos33 = "#B8B8B8", gpos50 = "#909090",
                   gpos66 = "#686868", gpos75 = "#505050", gpos100 = "#202020",
                   acen = "#C0392B", gvar = "#9AA0C8", stalk = "#C8D8F0")
    chr_col <- chromosome_colors()

    # ---- colours shared with the fusion graph -------------------------------
    ft <- if (!is.null(fusion_table) && nrow(fusion_table) > 0) as.data.frame(fusion_table) else
        der[, c("Sample ID", "Chr", "Start", "End", "Type")]
    color_mapping <- create_fusion_color_mapping(extract_fusion_types(ft))
    type_of <- function(t) gsub("\\|chrom_.*$", "", gsub("^#", "", t))
    color_of <- function(t) {
        k <- type_of(t)
        if (k %in% names(color_mapping)) color_mapping[[k]] else "#CCCCCC"
    }

    chr_order <- function(x) {
        n <- gsub("^chr", "", x)
        o <- suppressWarnings(as.numeric(n))
        o[n == "X"] <- 23; o[n == "Y"] <- 24; o[is.na(o)] <- 25
        x[order(o)]
    }

    # draw one reference segment (chr, start, end, strand) as a banded block
    # whose top is at y_top, scale = y units per bp
    draw_segment <- function(x, w, y_top, chr, s, e, strand, scale) {
        if (chr == "?") {
            h <- 6e6 * scale
            rect(x, y_top - h, x + w, y_top, col = "white", density = 20, angle = 45)
            text(x + w / 2, y_top - h / 2, "?", cex = 0.7)
            return(h)
        }
        b <- bands[bands$chr == chr & bands$end > s & bands$start < e, , drop = FALSE]
        for (k in seq_len(nrow(b))) {
            bs <- max(b$start[k], s); be <- min(b$end[k], e)
            off1 <- if (strand == "+") bs - s else e - be
            off2 <- if (strand == "+") be - s else e - bs
            col <- chromosome_band_color(chr, b$stain[k], chr_col)
            if (is.na(col)) { col <- stain_col[b$stain[k]]; if (is.na(col)) col <- "white" }
            rect(x, y_top - off2 * scale, x + w, y_top - off1 * scale, col = col, border = NA)
            if (b$stain[k] %in% c("acen", "gvar", "stalk")) {
                rect(x, y_top - off2 * scale, x + w, y_top - off1 * scale, col = "grey15",
                     border = NA, density = 40, angle = if (b$stain[k] == "acen") 45 else -45, lwd = 0.7)
            }
        }
        rect(x, y_top - (e - s) * scale, x + w, y_top, col = NA, border = "grey30", lwd = 0.6)
        (e - s) * scale
    }

    ids <- if (is.null(samples)) unique(der[["Sample ID"]]) else samples
    for (id in ids) {
        d <- der[der[["Sample ID"]] == id, , drop = FALSE]
        if (nrow(d) == 0) next
        fids <- unique(d$Fusion_ID)
        normals <- chr_order(unique(d$Chr[d$Chr != "?"]))
        der_len <- sapply(fids, function(f) {
            x <- d[d$Fusion_ID == f, ]
            sum(ifelse(x$Chr == "?", 6e6, x$End - x$Start))
        })
        maxlen <- max(c(chr_len[normals], der_len))
        n_slots <- length(normals) + length(fids) + 1
        plot.new()
        par(mar = c(0.5, 0.5, 2.5, 0.5))
        plot.window(xlim = c(0, n_slots), ylim = c(-0.42, 1.02))
        title(main = paste0(id, if (!is.null(karyotypes) && !is.na(karyotypes[id])) paste0("    ", karyotypes[id]) else ""),
              cex.main = 0.9, font.main = 1, adj = 0)
        scale <- 0.9 / maxlen
        w <- 0.32
        y_top <- 0.95

        # normal homologs
        for (k in seq_along(normals)) {
            cx <- k - 0.5 - w / 2
            draw_segment(cx, w, y_top, normals[k], 0, chr_len[[normals[k]]], "+", scale)
            text(k - 0.5, y_top + 0.03, gsub("^chr", "", normals[k]), cex = 0.85, font = 2,
                 col = chromosome_label_color(normals[k], chr_col))
        }
        text(length(normals) / 2, -0.02, "normal homologs", cex = 0.75, col = "grey30")
        abline(v = length(normals) + 0.5, col = "grey80", lty = 3)

        # derivatives
        legend_rows <- character(0)
        for (k in seq_along(fids)) {
            x <- d[d$Fusion_ID == fids[k], , drop = FALSE]
            x <- x[order(as.numeric(x$Segment)), ]
            col <- color_of(x$Type[1])
            slot <- length(normals) + 1 + k - 0.5
            cx <- slot - w / 2
            y <- y_top
            seg_mid <- c()
            for (s in seq_len(nrow(x))) {
                h <- draw_segment(cx, w, y, sub("^chr", "chr", x$Chr[s]), x$Start[s], x$End[s], x$Strand[s], scale)
                seg_mid <- c(seg_mid, y - h / 2)
                lab <- gsub("^chr", "", x$Chr[s])
                text(cx + w + 0.03, y - h / 2, paste0(lab, if (x$Strand[s] == "-") " rev" else ""),
                     cex = 0.65, adj = 0, font = 2, col = chromosome_label_color(x$Chr[s], chr_col))
                if (s > 1) segments(cx - 0.06, y, cx + w + 0.06, y, lwd = 1.5, col = "black")
                y <- y - h
            }
            # outline and side strip in the fusion colour
            rect(cx - 0.02, y - 0.004, cx + w + 0.02, y_top + 0.004, border = col, lwd = 3)
            rect(cx - 0.09, y, cx - 0.05, y_top, col = col, border = NA)
            if (grepl("ring", x$Rebuilt[1])) {
                arrows(cx + w + 0.12, y, cx + w + 0.12, y_top, code = 3, length = 0.04, col = col, lwd = 1.2)
            }
            copies <- if (x$Copies[1] > 1) paste0(" x", x$Copies[1]) else ""
            plus <- if (isTRUE(as.logical(x$Added[1]))) "+" else ""
            text(slot, y_top + 0.03, paste0(plus, sub("fus_", "d", fids[k]), copies), cex = 0.75, col = col, font = 2)
            legend_rows <- c(legend_rows, paste0(plus, sub("fus_", "d", fids[k]), copies, "  ",
                                                 x$Abnormality[1], "   ", x$Rebuilt[1]))
            legend_cols <- if (k == 1) col else c(legend_cols, col)
        }
        text(length(normals) + 1 + length(fids) / 2, -0.02, "derivative chromosomes", cex = 0.75, col = "grey30")

        # key: derivative names, long form, fusion type colours
        yk <- -0.08
        for (k in seq_along(legend_rows)) {
            rect(0.05, yk - 0.012, 0.2, yk + 0.012, col = legend_cols[k], border = NA)
            text(0.25, yk, legend_rows[k], adj = 0, cex = 0.62, family = "mono")
            yk <- yk - 0.035
            if (yk < -0.4) { text(0.25, yk, "...", adj = 0, cex = 0.62); break }
        }
        types <- unique(sapply(unique(d$Type), type_of))
        lg <- generate_fusion_legend_data(color_mapping[names(color_mapping) %in% types])
        if (nrow(lg) > 0) {
            legend("bottomright", legend = lg$display_name, fill = lg$color, cex = 0.65,
                   title = "Fusion types", bty = "o", inset = 0.005)
        }
    }
    invisible(NULL)
}

#' One distinct colour per chromosome
#'
#' @description
#' Returns a named vector (chr1 ... chr22, chrX, chrY) of 24 saturated
#' colours chosen greedily to be as far apart as possible in CIELAB (every
#' pair differs by at least 32 delta-E), ordered so that nearby chromosome
#' numbers get unrelated colours. Bands are drawn as tints (gneg) and shades (gpos100) of these.
chromosome_colors <- function() {
    stats::setNames(c(
        "#E61A1A", "#331AFF", "#00E600", "#00CCFF", "#FF8033", "#FF00FF",
        "#008000", "#B3B3FF", "#FFB300", "#FF0080", "#00CC99", "#0066E6",
        "#994D00", "#B30080", "#33804D", "#B3CC33", "#FFB380", "#801AB3",
        "#99334D", "#66661A", "#FF80E6", "#804D99", "#B3CC80", "#FF99B3"),
        paste0("chr", c(1:22, "X", "Y")))
}

# mix a colour with white (amount > 0) or black (amount < 0)
.mix_color <- function(col, amount) {
    rgb <- grDevices::col2rgb(col)[, 1] / 255
    target <- if (amount >= 0) 1 else 0
    a <- abs(amount)
    grDevices::rgb(rgb[1] * (1 - a) + target * a, rgb[2] * (1 - a) + target * a,
                   rgb[3] * (1 - a) + target * a)
}

#' Band fill: a tint of the chromosome colour for gneg, a shade for gpos100
chromosome_band_color <- function(chr, stain, chr_col = chromosome_colors()) {
    base <- chr_col[chr]
    if (is.na(base)) return(NA_character_)
    amount <- switch(stain,
                     gneg = 0.62, gpos25 = 0.45, gpos33 = 0.38, gpos50 = 0.22,
                     gpos66 = 0.06, gpos75 = -0.12, gpos100 = -0.3,
                     acen = 0.35, gvar = 0.5, stalk = 0.55, 0.62)
    .mix_color(base, amount)
}

# text colour for a chromosome label (darkened so light colours stay readable)
chromosome_label_color <- function(chr, chr_col = chromosome_colors()) {
    base <- chr_col[chr]
    if (is.na(base)) return("grey20")
    .mix_color(base, -0.25)
}
