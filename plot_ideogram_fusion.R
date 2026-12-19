#' Karyotype ideograms with derivative chromosomes
#'
#' @description
#' Draws banded ideograms for each clone, one page per clone, in one of three
#' views:
#' \itemize{
#'   \item "involved" (default): the normal homologs of the chromosomes
#'     involved in the clone's structural changes, then the rebuilt
#'     derivative chromosomes. This is the view for a segment, and the only
#'     one available for input with no chromosome count.
#'   \item "derivatives": the rebuilt derivative chromosomes only.
#'   \item "full": the whole chromosome set of the clone, karyogram style:
#'     every chromosome 1-22, X, Y with its normal copies, extra copies for
#'     whole-chromosome gains (+8, marked "+"), an empty dashed outline for
#'     each whole-chromosome loss (-7, marked "-"), each derivative next to
#'     the chromosome it replaces, and markers as "?" boxes. It needs the
#'     clone's karyotype with its chromosome count; a segment such as
#'     del(5)(q13q33) has none, so that clone falls back to "involved".
#' }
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
#' @param samples clone ids to draw (default: all clones in derivative_table,
#'   plus, in the "full" view, every clone named in karyotypes)
#' @param karyotypes optional named character vector clone id -> karyotype of
#'   that clone, printed under the title; needed for the "full" view (see
#'   clone_karyotypes() to build it from sample-level karyotypes)
#' @param view "involved", "derivatives" or "full"
#' @param alterations result$Alteration_table: the parts of each rebuilt
#'   chromosome (original, foreign, inverted, duplicated ...). With it, the
#'   altered parts are highlighted: the bar left of each derivative is drawn
#'   part by part in the colour of its tag value, and each altered part is
#'   boxed in that colour on the chromosome. NULL draws the bar in the colour
#'   of the whole chromosome, as before.
#' @param highlight tag key of the parts to colour: "part" (default) or
#'   "part_group"; "none" turns the highlighting off
#' @param highlight_filter which altered parts to highlight (filter_parts() in
#'   modules/fusiontags.R); the others are drawn as original material.
#'   "default" uses default_highlight_filter() (every altered part), NULL
#'   also highlights every part. Deleted parts are not on the rebuilt
#'   chromosome: the involved view marks them on the normal homolog the
#'   material is missing from.
#' @return invisibly NULL; draws one page per clone on the open device
#'
#' @examples
#' \dontrun{
#' r <- CytoConverter(data, count_fusions = TRUE)
#' pdf("ideograms.pdf", width = 11, height = 8.5)
#' plot_ideogram_fusion(r$Derivative_table, r$Fusion_table,
#'                      karyotypes = clone_karyotypes(data[, 1], data[, 2]), view = "full")
#' dev.off()
#' }
plot_ideogram_fusion <- function(derivative_table, fusion_table = NULL, ref_list = "GRCh38",
                                 samples = NULL, karyotypes = NULL,
                                 view = c("involved", "derivatives", "full"),
                                 alterations = NULL, highlight = "part", highlight_filter = "default") {
    source("modules/fusion_colors.R", local = TRUE)
    view <- match.arg(view)
    if (is.null(highlight) || identical(highlight, "none") || is.null(alterations) || NROW(alterations) == 0) {
        alterations <- NULL
    } else {
        mod_tags <- modules::use("modules/fusiontags.R")
        if (identical(highlight_filter, "default")) highlight_filter <- mod_tags$default_highlight_filter()
        alterations <- mod_tags$filter_parts(as.data.frame(alterations, stringsAsFactors = FALSE, check.names = FALSE),
                                             highlight_filter)
        # deleted parts are not on the rebuilt chromosome: they are marked on
        # the normal homolog instead (involved view)
        on_der <- !is.na(alterations$Segment) & nzchar(as.character(alterations$Segment))
        alterations$Start <- as.numeric(alterations$Start); alterations$End <- as.numeric(alterations$End)
        hl_value <- if (highlight == "part_group") alterations$Part_group else alterations$Part
        alterations$hl <- hl_value
        ctab <- fusion_color_table()
        ctab <- ctab[ctab$key == highlight, , drop = FALSE]
        hl_vals <- intersect(ctab$value, unique(hl_value))
        hl_vals <- c(hl_vals, setdiff(unique(hl_value), hl_vals))
        hl_col <- stats::setNames(ctab$color[match(hl_vals, ctab$value)], hl_vals)
        hl_col[is.na(hl_col)] <- "#888888"
        hl_name <- tag_full_names(highlight, hl_vals)
        deleted_parts <- alterations[!on_der & alterations$Part == "deleted", , drop = FALSE]
        alterations <- alterations[on_der, , drop = FALSE]
    }
    if (is.null(alterations)) deleted_parts <- NULL

    no_der <- is.null(derivative_table) || nrow(derivative_table) == 0
    if (no_der && !(view == "full" && length(karyotypes) > 0)) {
        plot.new(); text(0.5, 0.5, "No structural changes to draw")
        return(invisible(NULL))
    }
    dcols <- c("Sample ID", "Fusion_ID", "Abnormality", "Copies", "Added", "Segment", "Chr",
               "Start", "End", "Strand", "Type", "Replaces", "Rebuilt", "Neocentromere")
    der <- if (no_der) {
        m <- as.data.frame(matrix(character(0), nrow = 0, ncol = length(dcols)), stringsAsFactors = FALSE)
        colnames(m) <- dcols; m
    } else as.data.frame(derivative_table, stringsAsFactors = FALSE, check.names = FALSE)
    der$Start <- as.numeric(der$Start); der$End <- as.numeric(der$End)
    der$Copies <- as.numeric(der$Copies)
    if (!"Replaces" %in% colnames(der)) der$Replaces <- rep("", nrow(der))

    # ---- reference bands ------------------------------------------------------
    if (length(ref_list) <= 1) {
        b <- if (is.null(ref_list)) "GRCh38" else ref_list
        ref_list <- utils::read.delim(if (file.exists(b)) b else file.path("Builds", paste0("cytoBand_", b, ".txt")),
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
    color_mapping <- if (nrow(ft) > 0) create_fusion_color_mapping(extract_fusion_types(ft)) else list()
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
            rect(x, y_top - h, x + w, y_top, col = "white", border = "grey30")
            rect(x, y_top - h, x + w, y_top, col = "grey55", density = 20, angle = 45, border = NA)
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

    # draw one derivative (rows of the Derivative_table) with its top at y_top;
    # returns the y of its bottom end
    draw_derivative <- function(x, cx, w, y_top, scale, seg_labels = TRUE, lwd = 3) {
        x <- x[order(as.numeric(x$Segment)), , drop = FALSE]
        col <- color_of(x$Type[1])
        y <- y_top
        seg_top <- numeric(nrow(x)); seg_h <- numeric(nrow(x))
        for (s in seq_len(nrow(x))) {
            h <- draw_segment(cx, w, y, x$Chr[s], x$Start[s], x$End[s], x$Strand[s], scale)
            seg_top[s] <- y; seg_h[s] <- h
            if (seg_labels) {
                lab <- gsub("^chr", "", x$Chr[s])
                text(cx + w + 0.03, y - h / 2, paste0(lab, if (x$Strand[s] == "-") " rev" else ""),
                     cex = 0.65, adj = 0, font = 2, col = chromosome_label_color(x$Chr[s], chr_col))
            }
            if (s > 1) segments(cx - w * 0.19, y, cx + w * 1.19, y, lwd = 1.5, col = "black")
            neo <- if ("Neocentromere" %in% names(x)) x$Neocentromere[s] else ""
            if (!is.na(neo) && nzchar(neo)) {
                # a new centromere (neo): drawn as a generic centromere, a
                # constriction of two dark wedges, rather than reference acen bands
                pos <- as.numeric(sub("^.*:", "", neo))
                off <- if (x$Strand[s] == "+") pos - x$Start[s] else x$End[s] - pos
                yc <- y - max(0, min(off, x$End[s] - x$Start[s])) * scale
                dh <- max(2.5e6 * scale, 0.006)
                polygon(c(cx, cx + w * 0.42, cx), c(yc + dh, yc, yc - dh), col = "grey15", border = NA)
                polygon(c(cx + w, cx + w * 0.58, cx + w), c(yc + dh, yc, yc - dh), col = "grey15", border = NA)
                text(cx - w * 0.34, yc, "neo", cex = 0.55, adj = 1, font = 3, col = "grey15")
            }
            y <- y - h
        }
        pad <- w * 0.06
        rect(cx - pad, y - 0.004, cx + w + pad, y_top + 0.004, border = col, lwd = lwd)
        parts <- if (is.null(alterations)) NULL else
            alterations[alterations[["Sample ID"]] == x[["Sample ID"]][1] & alterations$Fusion_ID == x$Fusion_ID[1], , drop = FALSE]
        if (is.null(parts) || nrow(parts) == 0) {
            rect(cx - w * 0.28, y, cx - w * 0.16, y_top, col = col, border = NA)
        } else {
            # the bar left of the chromosome, part by part, in the colour of the
            # part's tag value; altered parts are also boxed on the chromosome
            for (k in seq_len(nrow(parts))) {
                s <- match(as.character(parts$Segment[k]), as.character(x$Segment))
                if (is.na(s)) next
                if (x$Chr[s] == "?") { t1 <- seg_top[s]; t2 <- seg_top[s] - seg_h[s] } else {
                    off1 <- if (x$Strand[s] == "+") parts$Start[k] - x$Start[s] else x$End[s] - parts$End[k]
                    off2 <- if (x$Strand[s] == "+") parts$End[k] - x$Start[s] else x$End[s] - parts$Start[k]
                    t1 <- seg_top[s] - off1 * scale; t2 <- seg_top[s] - off2 * scale
                }
                pc <- hl_col[[parts$hl[k]]]
                rect(cx - w * 0.32, t2, cx - w * 0.12, t1, col = pc, border = NA)
                if (parts$Part[k] != "original")
                    rect(cx - w * 0.02, t2, cx + w * 1.02, t1, col = NA, border = pc, lwd = 2.2)
            }
        }
        if (grepl("ring", x$Rebuilt[1])) {
            arrows(cx + w + w * 0.37, y, cx + w + w * 0.37, y_top, code = 3, length = 0.04, col = col, lwd = 1.2)
        }
        y
    }
    der_name <- function(x) {
        copies <- if (x$Copies[1] > 1) paste0(" x", x$Copies[1]) else ""
        plus <- if (isTRUE(as.logical(x$Added[1]))) "+" else ""
        paste0(plus, sub("fus_", "d", x$Fusion_ID[1]), copies)
    }
    draw_key <- function(d, fids, x0 = 0.05, yk = -0.08, ymin = -0.4) {
        for (f in fids) {
            x <- d[d$Fusion_ID == f, , drop = FALSE]
            rect(x0, yk - 0.012, x0 + 0.15, yk + 0.012, col = color_of(x$Type[1]), border = NA)
            text(x0 + 0.2, yk, paste0(der_name(x), "  ", x$Abnormality[1], "   ", x$Rebuilt[1]),
                 adj = 0, cex = 0.62, family = "mono")
            yk <- yk - 0.035
            if (yk < ymin) { text(x0 + 0.2, yk, "...", adj = 0, cex = 0.62); break }
        }
        if (!is.null(alterations)) {
            av <- rbind(alterations, deleted_parts)
            used <- unique(av$hl[paste(av[["Sample ID"]], av$Fusion_ID) %in% paste(d[["Sample ID"]], d$Fusion_ID)])
            used <- names(hl_col)[names(hl_col) %in% used]
            if (length(used) > 0)
                legend("bottom", legend = hl_name[match(used, names(hl_col))], fill = hl_col[used], cex = 0.65,
                       title = paste0("Parts (tag: ", highlight, ")"), bty = "o", inset = 0.005)
        }
        types <- unique(sapply(unique(d$Type), type_of))
        if (length(types) > 0) {
            lg <- generate_fusion_legend_data(color_mapping[names(color_mapping) %in% types])
            if (nrow(lg) > 0) {
                legend("bottomright", legend = lg$display_name, fill = lg$color, cex = 0.65,
                       title = fusion_legend_title(lg$fusion_type, "Fusion types"), bty = "o", inset = 0.005)
            }
        }
    }
    page_title <- function(id, note = "") {
        kt <- if (!is.null(karyotypes) && id %in% names(karyotypes)) karyotypes[[id]] else NA
        title(main = paste0(id, if (!is.na(kt)) paste0("    ", kt) else ""),
              cex.main = 0.9, font.main = 1, adj = 0)
        if (nchar(note) > 0) mtext(note, side = 3, line = 0.1, adj = 0, cex = 0.7, col = "grey30")
    }

    # ---- involved chromosomes / derivatives only ------------------------------
    draw_involved <- function(id, d, show_normals = TRUE, note = "") {
        fids <- unique(d$Fusion_ID)
        normals <- if (show_normals) chr_order(unique(d$Chr[d$Chr != "?"])) else character(0)
        der_len <- vapply(fids, function(f) {
            x <- d[d$Fusion_ID == f, ]
            sum(ifelse(x$Chr == "?", 6e6, x$End - x$Start))
        }, numeric(1))
        maxlen <- max(c(chr_len[normals], der_len))
        n_slots <- length(normals) + length(fids) + (if (show_normals) 1 else 0)
        n_slots <- max(n_slots, 4)
        plot.new()
        par(mar = c(0.5, 0.5, 2.5, 0.5))
        plot.window(xlim = c(0, n_slots), ylim = c(-0.42, 1.02))
        page_title(id, note)
        scale <- 0.9 / maxlen
        w <- 0.32
        y_top <- 0.95

        for (k in seq_along(normals)) {
            cx <- k - 0.5 - w / 2
            draw_segment(cx, w, y_top, normals[k], 0, chr_len[[normals[k]]], "+", scale)
            text(k - 0.5, y_top + 0.03, gsub("^chr", "", normals[k]), cex = 0.85, font = 2,
                 col = chromosome_label_color(normals[k], chr_col))
            # material deleted from a derivative of this clone, marked on the
            # normal homolog it is missing from
            dl <- if (is.null(deleted_parts)) NULL else
                deleted_parts[deleted_parts$Chr == normals[k] &
                              paste(deleted_parts[["Sample ID"]], deleted_parts$Fusion_ID) %in%
                              paste(d[["Sample ID"]], d$Fusion_ID), , drop = FALSE]
            for (j in seq_len(NROW(dl))) {
                pc <- hl_col[[dl$hl[j]]]
                t1 <- y_top - dl$Start[j] * scale; t2 <- y_top - dl$End[j] * scale
                rect(cx - w * 0.32, t2, cx - w * 0.12, t1, col = pc, border = NA)
                rect(cx - w * 0.02, t2, cx + w * 1.02, t1, col = NA, border = pc, lwd = 2.2)
            }
        }
        off <- 0
        if (show_normals) {
            text(length(normals) / 2, -0.02, "normal homologs", cex = 0.75, col = "grey30")
            abline(v = length(normals) + 0.5, col = "grey80", lty = 3)
            off <- length(normals) + 1
        }
        for (k in seq_along(fids)) {
            x <- d[d$Fusion_ID == fids[k], , drop = FALSE]
            slot <- off + k - 0.5
            draw_derivative(x, slot - w / 2, w, y_top, scale)
            text(slot, y_top + 0.03, der_name(x), cex = 0.75, col = color_of(x$Type[1]), font = 2)
        }
        text(off + length(fids) / 2, -0.02, "derivative chromosomes", cex = 0.75, col = "grey30")
        draw_key(d, fids)
    }

    # ---- whole chromosome set of a clone -------------------------------------
    draw_full <- function(id, d, cs) {
        chrs <- paste0("chr", c(1:22, "X", "Y"))
        fids <- unique(d$Fusion_ID)
        # each derivative sits with the chromosome it replaces (or, for an
        # added one, the chromosome named in it / its first segment)
        home <- vapply(fids, function(f) {
            x <- d[d$Fusion_ID == f, , drop = FALSE]
            r <- strsplit(as.character(x$Replaces[1]), ";")[[1]]
            r <- r[r != "" & !is.na(r)]
            if (length(r) > 0) return(paste0("chr", r[1]))
            m <- regmatches(x$Abnormality[1], regexec("^\\+?[a-z]+\\(([0-9XY]+)", x$Abnormality[1]))[[1]]
            if (length(m) > 1) return(paste0("chr", m[2]))
            as.character(x$Chr[x$Chr != "?"][1])
        }, character(1))
        items <- lapply(chrs, function(ch) {
            it <- list()
            n <- cs$copies[[ch]]; g <- cs$gained[[ch]]
            for (k in seq_len(n)) it[[length(it) + 1]] <- list(kind = "normal", gain = k > n - g)
            for (k in seq_len(cs$lost[[ch]])) it[[length(it) + 1]] <- list(kind = "missing")
            for (f in fids[home == ch]) {
                x <- d[d$Fusion_ID == f, , drop = FALSE]
                for (k in seq_len(max(1, x$Copies[1]))) it[[length(it) + 1]] <- list(kind = "der", fid = f)
            }
            it
        })
        names(items) <- chrs
        if (cs$markers > 0) items[["mar"]] <- rep(list(list(kind = "marker")), cs$markers)
        rows <- list(chrs[1:12], c(chrs[13:24], if (cs$markers > 0) "mar"))
        gap <- 0.7
        row_slots <- sapply(rows, function(r) sum(sapply(items[r], function(i) max(length(i), 1))) + gap * length(r))
        der_len <- vapply(fids, function(f) {
            x <- d[d$Fusion_ID == f, ]
            sum(ifelse(x$Chr == "?", 6e6, x$End - x$Start))
        }, numeric(1))
        maxlen <- max(c(chr_len[["chr1"]], der_len))
        plot.new()
        par(mar = c(0.5, 0.5, 2.5, 0.5))
        plot.window(xlim = c(0, max(row_slots)), ylim = c(-0.3, 1.02))
        drawn <- sum(vapply(items, function(i) sum(vapply(i, function(e) e$kind != "missing", logical(1))), numeric(1)))
        page_title(id, paste0("Whole chromosome set: ", drawn, " chromosomes drawn",
                              if (!is.na(cs$count)) paste0(", karyotype count ", cs$count_text) else "",
                              if (cs$ploidy != 2) paste0(", ", cs$ploidy, "n baseline") else ""))
        row_h <- 0.36
        scale <- row_h / maxlen
        w <- 0.55
        tops <- c(0.95, 0.47)
        for (ri in seq_along(rows)) {
            xpos <- 0
            y_top <- tops[ri]
            for (ch in rows[[ri]]) {
                it <- items[[ch]]
                n_it <- max(length(it), 1)
                for (k in seq_along(it)) {
                    e <- it[[k]]
                    cx <- xpos + k - 1 + (1 - w) / 2
                    if (e$kind == "normal") {
                        draw_segment(cx, w, y_top, ch, 0, chr_len[[ch]], "+", scale)
                        if (isTRUE(e$gain)) text(cx + w / 2, y_top + 0.022, "+", col = "#1A7F37", font = 2, cex = 0.9)
                    } else if (e$kind == "missing") {
                        rect(cx, y_top - chr_len[[ch]] * scale, cx + w, y_top, border = "#C0392B", lty = 2, lwd = 0.8)
                        text(cx + w / 2, y_top + 0.022, "\u2212", col = "#C0392B", font = 2, cex = 0.9)
                    } else if (e$kind == "marker") {
                        h <- 0.25 * row_h
                        rect(cx, y_top - h, cx + w, y_top, col = "white", border = "grey30")
                        rect(cx, y_top - h, cx + w, y_top, col = "grey55", density = 20, angle = 45, border = NA)
                        text(cx + w / 2, y_top - h / 2, "?", cex = 0.8, font = 2)
                    } else {
                        x <- d[d$Fusion_ID == e$fid, , drop = FALSE]
                        draw_derivative(x, cx, w, y_top, scale, seg_labels = FALSE, lwd = 1.8)
                        text(cx + w / 2, y_top + 0.022, der_name(x), cex = 0.5, col = color_of(x$Type[1]), font = 2)
                    }
                }
                lab <- if (ch == "mar") "mar" else gsub("^chr", "", ch)
                text(xpos + n_it / 2, y_top - row_h - 0.035, lab, cex = 0.75, font = 2,
                     col = if (ch == "mar") "grey20" else chromosome_label_color(ch, chr_col))
                xpos <- xpos + n_it + gap
            }
        }
        if (length(fids) > 0) draw_key(d, fids, yk = -0.06, ymin = -0.28)
    }

    ids <- if (!is.null(samples)) samples else {
        u <- unique(der[["Sample ID"]])
        if (view == "full" && length(karyotypes) > 0) union(u, names(karyotypes)) else u
    }
    for (id in ids) {
        d <- der[der[["Sample ID"]] == id, , drop = FALSE]
        kt <- if (!is.null(karyotypes) && id %in% names(karyotypes)) karyotypes[[id]] else NA
        if (view == "full") {
            cs <- clone_chromosome_set(kt, d)
            if (!is.null(cs)) { draw_full(id, d, cs); next }
            note <- "Whole chromosome set not available (no chromosome count, e.g. a segment): showing the involved chromosomes"
            if (nrow(d) == 0) {
                plot.new(); page_title(id, note); text(0.5, 0.5, "No structural changes to draw")
                next
            }
            draw_involved(id, d, TRUE, note)
        } else {
            if (nrow(d) == 0) next
            draw_involved(id, d, show_normals = view == "involved")
        }
    }
    invisible(NULL)
}

#' Per-clone karyotypes from sample-level karyotypes
#'
#' @description
#' Splits each sample's karyotype into its cell lines ("/"), drops the
#' non-karyotype method parts (.ish, .arr ...) and cell counts, expands idem,
#' sl and sdl from the stemline / previous clone, and names each clone the way
#' CytoConverter numbers them (<sample>_1, <sample>_2 ...).
#' @param ids sample ids
#' @param karyotypes karyotypes, same length as ids
#' @return named character vector clone id -> clone karyotype
clone_karyotypes <- function(ids, karyotypes) {
    out <- c()
    for (i in seq_along(ids)) {
        k <- as.character(karyotypes[i])
        k <- gsub("\u2192", "->", gsub("\u00d7", "x", k))
        k <- sub("\\.(nuc ish|ish|arr|rsa|ogm|seq|sseq|rsa-ms)\\b.*$", "", k, perl = TRUE)
        k <- sub("^(mos|chi)\\s+", "", k)
        clones <- trimws(strsplit(k, "/")[[1]])
        clones <- clones[clones != ""]
        prev <- NULL; stem <- NULL; res <- character(0)
        for (cl in clones) {
            cl <- trimws(gsub("\\[[^]]*\\]", "", cl))
            parts <- trimws(strsplit(cl, ",")[[1]])
            ref <- if (any(parts %in% c("idem", "sl"))) stem else if (any(parts == "sdl" | grepl("^sdl[0-9]*$", parts))) prev else NULL
            if (!is.null(ref)) {
                rp <- trimws(strsplit(ref, ",")[[1]])
                parts <- c(parts[1], rp[-1][!grepl("^[0-9]", rp[-1])],
                           parts[-1][!(parts[-1] %in% c("idem", "sl") | grepl("^sdl[0-9]*$", parts[-1]))])
                cl <- paste(parts, collapse = ",")
            }
            if (is.null(stem)) stem <- cl
            prev <- cl
            res <- c(res, cl)
        }
        if (length(res) > 0) out[paste0(ids[i], "_", seq_along(res))] <- res
    }
    out
}

#' Normal copies of each chromosome in one clone
#'
#' @description
#' From a clone karyotype and its rows of the Derivative_table: autosomes start
#' at the ploidy (from <3n> or the chromosome count), plus whole-chromosome
#' gains, minus losses, minus the homologs each structural derivative stands
#' in for (its Replaces column; added +der copies replace nothing). Sex
#' chromosomes are counted from the sex field (which lists the normal ones),
#' plus +X/+Y and minus -X/-Y.
#'
#' @param karyotype the clone's karyotype string
#' @param derivatives the clone's rows of the Derivative_table, or NULL
#' @return list(copies = normal copies per chromosome (named chr1 ... chrY),
#'   gained, lost, markers, count, count_text, ploidy), or NULL when the karyotype has no chromosome
#'   count (a segment), so the whole set cannot be drawn
clone_chromosome_set <- function(karyotype, derivatives = NULL) {
    if (is.null(karyotype) || is.na(karyotype)) return(NULL)
    parts <- trimws(strsplit(gsub("\\[[^]]*\\]", "", karyotype), ",")[[1]])
    m <- regmatches(parts[1], regexec("^([0-9]+)(?:[~-]([0-9]+))?(?:<([0-9])n>)?", parts[1], perl = TRUE))[[1]]
    if (length(m) == 0) return(NULL)
    count <- as.numeric(m[2])
    ploidy <- if (m[4] != "") as.numeric(m[4]) else max(1, round(count / 23))
    chrs <- paste0("chr", c(1:22, "X", "Y"))
    copies <- stats::setNames(rep(ploidy, 24), chrs)
    sexf <- if (length(parts) > 1 && grepl("^[XY]+$", parts[2])) parts[2] else ""
    if (sexf != "" || (length(parts) > 1 && grepl("^[XY?]+$", parts[2]))) {
        copies["chrX"] <- lengths(regmatches(sexf, gregexpr("X", sexf)))
        copies["chrY"] <- lengths(regmatches(sexf, gregexpr("Y", sexf)))
    } else {
        copies["chrX"] <- 2; copies["chrY"] <- 0
    }
    gained <- stats::setNames(rep(0, 24), chrs); lost <- gained
    markers <- 0
    for (p in parts[-1]) {
        p <- sub("c$", "", p)
        w <- regmatches(p, regexec("^([+-])([0-9]+|X|Y)(?:x([0-9]+))?$", p, perl = TRUE))[[1]]
        if (length(w) > 0) {
            ch <- paste0("chr", w[3]); n <- if (w[4] != "") as.numeric(w[4]) else 1
            if (w[2] == "+") gained[ch] <- gained[ch] + n else lost[ch] <- lost[ch] + n
            next
        }
        mk <- regmatches(p, regexec("^\\+([0-9]*)(?:~[0-9]+)?(mar[0-9]*|r)$", p, perl = TRUE))[[1]]
        if (length(mk) > 0) markers <- markers + if (mk[2] != "") as.numeric(mk[2]) else 1
    }
    copies <- copies + gained
    # sex chromosome losses: the sex field already lists what is present when
    # the -X/-Y would take it below zero (45,X,-Y)
    copies <- copies - lost
    lost[copies < 0] <- pmax(0, lost[copies < 0] + copies[copies < 0])
    copies[copies < 0] <- 0
    if (!is.null(derivatives) && nrow(derivatives) > 0) {
        u <- derivatives[!duplicated(derivatives$Fusion_ID), , drop = FALSE]
        for (j in seq_len(nrow(u))) {
            if (isTRUE(as.logical(u$Added[j]))) next
            r <- strsplit(as.character(u$Replaces[j]), ";")[[1]]
            r <- unique(r[r != "" & !is.na(r) & !(r %in% c("X", "Y"))])
            for (ch in paste0("chr", r)) if (ch %in% chrs) copies[ch] <- max(0, copies[ch] - max(1, as.numeric(u$Copies[j])))
        }
    }
    gained <- pmin(gained, copies)
    list(copies = copies, gained = gained, lost = lost, markers = markers,
         count = count, count_text = sub("<.*$", "", parts[1]), ploidy = ploidy)
}

#' One distinct colour per chromosome
#'
#' @description
#' Returns a named vector (chr1 ... chr22, chrX, chrY) of 24 saturated
#' colours chosen greedily to be as far apart as possible in CIELAB (every
#' pair differs by at least 32 delta-E), ordered so that nearby chromosome
#' numbers get unrelated colours. Bands are drawn as tints (gneg) and shades (gpos100) of these.
#'
#' @return named character vector of 24 colours
chromosome_colors <- function() {
    stats::setNames(c(
        "#E61A1A", "#331AFF", "#00E600", "#00CCFF", "#FF8033", "#FF00FF",
        "#008000", "#B3B3FF", "#FFB300", "#FF0080", "#00CC99", "#0066E6",
        "#994D00", "#B30080", "#33804D", "#B3CC33", "#FFB380", "#801AB3",
        "#99334D", "#66661A", "#FF80E6", "#804D99", "#B3CC80", "#FF99B3"),
        paste0("chr", c(1:22, "X", "Y")))
}

# mix a colour with white (amount > 0) or black (amount < 0)
#' Mix a colour with white or black
#'
#' @param col one colour
#' @param amount 0 to 1 mixes towards white, 0 to -1 towards black
#' @return hex colour
#' @noRd
.mix_color <- function(col, amount) {
    rgb <- grDevices::col2rgb(col)[, 1] / 255
    target <- if (amount >= 0) 1 else 0
    a <- abs(amount)
    grDevices::rgb(rgb[1] * (1 - a) + target * a, rgb[2] * (1 - a) + target * a,
                   rgb[3] * (1 - a) + target * a)
}

#' Band fill colour of an ideogram band
#'
#' A tint of the chromosome colour for gneg, a shade for gpos100.
#'
#' @param chr chromosome, e.g. "chr7"
#' @param stain cytoband stain (gneg, gpos25 ... gpos100, acen, gvar, stalk)
#' @param chr_col colour of each chromosome (chromosome_colors())
#' @return hex colour, NA for an unknown chromosome
chromosome_band_color <- function(chr, stain, chr_col = chromosome_colors()) {
    base <- chr_col[chr]
    if (is.na(base)) return(NA_character_)
    amount <- switch(stain,
                     gneg = 0.82, gpos25 = 0.68, gpos33 = 0.62, gpos50 = 0.5,
                     gpos66 = 0.36, gpos75 = 0.24, gpos100 = 0.05,
                     acen = 0.6, gvar = 0.7, stalk = 0.75, 0.82)
    .mix_color(base, amount)
}

#' Text colour of a chromosome label
#'
#' The chromosome colour darkened so light colours stay readable.
#'
#' @param chr chromosome, e.g. "chr7"
#' @param chr_col colour of each chromosome (chromosome_colors())
#' @return colour ("grey20" for an unknown chromosome)
chromosome_label_color <- function(chr, chr_col = chromosome_colors()) {
    base <- chr_col[chr]
    if (is.na(base)) return("grey20")
    .mix_color(base, -0.25)
}
