#' Derivative Chromosome Path Module for CytoConverter (fusion nomenclature)
#'
#' @description
#' Rebuilds every structurally abnormal chromosome of a karyotype as an ordered
#' path of reference segments (ISCN long form, pter -> qter), and extracts the
#' qualitative fusions (junctions) that join those segments.
#'
#' The gain/loss engine only keeps net copy number, so it cannot say which
#' pieces are joined, in which order, or in which orientation. This module keeps
#' that information. Its output can be used to:
#' \itemize{
#'   \item rebuild each derivative chromosome segment by segment
#'         (column Segment gives the order, Strand the orientation),
#'   \item list each fusion junction once (e.g. chr9:q34 :: chr22:q11.2),
#'   \item compute the copy number implied by the karyotype without counting a
#'         segment twice unless it really is present twice (dup, i(), +der ...).
#' }
#'
#' Breakpoint conventions follow the rest of CytoConverter so that the paths
#' line up with the gain/loss table:
#' \itemize{
#'   \item single breakpoint in a p band: break at the band's end (the named band
#'         goes with the distal, pter side)
#'   \item single breakpoint in a q band: break at the band's start (the named
#'         band goes with the distal, qter side)
#'   \item p10 / q10 / cen: the centromere (end of p11.1)
#'   \item an interval (del, dup, inv, trp, inserted piece) covers both named
#'         bands completely
#' }

mod_utils <- modules::use('modules/utils.R')

# --------------------------------------------------------------------------
# Reference helpers
# --------------------------------------------------------------------------

#' Build a lookup of cytobands per chromosome from the cyto reference table
#' @param cyto_ref_table matrix/data.frame: chr, start, end, band, stain
#' @return list with one data.frame (start, end, band) per chromosome name
make_band_index <- function(cyto_ref_table) {
    ref <- as.data.frame(cyto_ref_table, stringsAsFactors = FALSE)
    ref <- ref[, 1:4]
    colnames(ref) <- c("chr", "start", "end", "band")
    ref$start <- as.numeric(as.character(ref$start))
    ref$end <- as.numeric(as.character(ref$end))
    ref$chr <- gsub("^chr", "", as.character(ref$chr))
    ref$band <- as.character(ref$band)
    idx <- split(ref[, c("start", "end", "band")], ref$chr)
    lapply(idx, function(x) x[order(x$start), ])
}

#' Length of a chromosome
#'
#' @param bidx band index (make_band_index())
#' @param chr chromosome name without "chr"
#' @return length in bp (end of the last band)
#' @keywords internal
chr_length <- function(bidx, chr) {
    max(bidx[[chr]]$end)
}

#' Centromere position of a chromosome
#'
#' @param bidx band index (make_band_index())
#' @param chr chromosome name without "chr"
#' @return the end of the last p band in bp (0 without p bands)
#' @keywords internal
chr_centromere <- function(bidx, chr) {
    b <- bidx[[chr]]
    p <- b[grepl("^p", b$band), ]
    if (nrow(p) == 0) return(0)
    max(p$end)
}

#' Rows of the band table that a band designation covers
#'
#' e.g. "q1" covers q11.1 ... q14, "q11.2" covers q11.21 ... q11.23; a band
#' finer than the table falls back to its main band.
#'
#' @param bidx band index (make_band_index())
#' @param chr chromosome name without "chr"
#' @param band band designation (? and ~ are ignored)
#' @return data frame rows (start, end, band); stops when nothing matches
#' @keywords internal
band_rows <- function(bidx, chr, band) {
    b <- bidx[[chr]]
    if (is.null(b)) stop(paste("unknown chromosome", chr))
    band <- gsub("[?~]", "", band)
    hits <- b[startsWith(b$band, band), ]
    if (nrow(hits) == 0) {
        # resolution mismatch: try dropping trailing sub-band digits (q11.21 -> q11.2 -> q11)
        shorter <- band
        while (nrow(hits) == 0 && nchar(shorter) > 2) {
            shorter <- sub("\\.?[0-9]$", "", shorter)
            hits <- b[startsWith(b$band, shorter), ]
        }
    }
    if (nrow(hits) == 0) stop(paste("unknown band", paste0(chr, band)))
    hits
}

#' Coordinate of a single breakpoint
#'
#' A p band breaks at its end and a q band at its start (the named band goes
#' with the distal side); p10, q10 and cen break at the centromere.
#'
#' @param bidx band index (make_band_index())
#' @param chr chromosome name without "chr"
#' @param band band, "pter", "qter", "cen", "p10" or "q10"
#' @return position in bp
#' @keywords internal
break_pos <- function(bidx, chr, band) {
    band <- gsub("[?~]", "", band)
    if (band %in% c("pter")) return(0)
    if (band %in% c("qter")) return(chr_length(bidx, chr))
    if (band %in% c("cen", "p10", "q10")) {
        pos <- chr_centromere(bidx, chr)
        remember_band(chr, pos, band)
        return(pos)
    }
    h <- band_rows(bidx, chr, band)
    pos <- if (startsWith(band, "p")) max(h$end) else min(h$start)
    remember_band(chr, pos, band)
    pos
}

#' Position of a single break on a derivative
#'
#' As break_pos(), but when an earlier step deleted the named band up to the
#' break (der(1)del(1)(p34p22)ins(1;17)(p34;q25q11.2), ISCN 2024 5.5.3), the
#' edge of the deletion.
#'
#' @param bidx band index (make_band_index())
#' @param p derivative path: data frame of segments (chr, start, end, strand, cen)
#' @param chr chromosome name without "chr"
#' @param band band
#' @return position in bp
#' @keywords internal
break_on <- function(bidx, p, chr, band) {
    pos <- break_pos(bidx, chr, band)
    if (!is.na(locate(p, chr, pos)) || !grepl("^[pq][1-9]", band)) return(pos)
    h <- band_rows(bidx, chr, band)
    ends <- c(p$start[p$chr == chr], p$end[p$chr == chr])
    ends <- ends[ends >= min(h$start) & ends <= max(h$end)]
    if (length(ends) == 0) return(pos)
    ends[which.min(abs(ends - pos))]
}

#' Coordinates covered by an interval of two bands (both bands included)
#'
#' @param bidx band index (make_band_index())
#' @param chr chromosome name without "chr"
#' @param b1,b2 the two bands, in either order
#' @return c(start, end) in bp
#' @keywords internal
interval_pos <- function(bidx, chr, b1, b2) {
    edge <- function(b) {
        b <- gsub("[?~]", "", b)
        if (b == "pter") return(c(0, 0))
        if (b == "qter") return(rep(chr_length(bidx, chr), 2))
        if (b %in% c("cen", "p10", "q10")) return(rep(chr_centromere(bidx, chr), 2))
        h <- band_rows(bidx, chr, b)
        remember_band(chr, min(h$start), b); remember_band(chr, max(h$end), b)
        c(min(h$start), max(h$end))
    }
    e <- c(edge(b1), edge(b2))
    c(min(e), max(e))
}

# --------------------------------------------------------------------------
# Segment path primitives
# A path is a data.frame with columns chr, start, end, strand ("+" pter->qter,
# "-" qter->pter) and cen (TRUE on the segment that carries the active
# centromere of the derivative). Segments are listed pter -> qter of the
# derivative chromosome.
# --------------------------------------------------------------------------

#' Make path segments
#'
#' @param chr chromosome(s), "?" for unknown material
#' @param start,end reference coordinates in bp
#' @param strand "+" (pter to qter on the reference) or "-"
#' @param cen TRUE for the segment that carries the active centromere
#' @return data frame (chr, start, end, strand, cen)
#' @keywords internal
seg <- function(chr, start, end, strand = "+", cen = FALSE) {
    data.frame(
        chr = as.character(chr), start = as.numeric(start), end = as.numeric(end),
        strand = strand, cen = cen, stringsAsFactors = FALSE
    )
}

#' A path with no segments
#'
#' @return zero-row seg() data frame
#' @keywords internal
empty_path <- function() seg(character(0), numeric(0), numeric(0), character(0), logical(0))

#' Path of an unchanged chromosome
#'
#' @param bidx band index (make_band_index())
#' @param chr chromosome name without "chr"
#' @return one-segment path, pter to qter, carrying the centromere
#' @keywords internal
normal_chrom <- function(bidx, chr) {
    seg(chr, 0, chr_length(bidx, chr), "+", TRUE)
}

#' Orient a piece of chromosome so that it runs from one coordinate to another
#'
#' @param chr chromosome name without "chr"
#' @param from,to start and end of the piece along the derivative; from > to
#'   gives a "-" strand segment
#' @return one-segment path
#' @keywords internal
piece <- function(chr, from, to) {
    if (from <= to) seg(chr, from, to, "+") else seg(chr, to, from, "-")
}

#' Reverse a path
#'
#' @param p derivative path: data frame of segments (chr, start, end, strand, cen)
#' @return p in reverse order with every strand flipped
#' @keywords internal
rev_path <- function(p) {
    if (nrow(p) == 0) return(p)
    p <- p[nrow(p):1, , drop = FALSE]
    p$strand <- ifelse(p$strand == "+", "-", "+")
    p
}

#' Drop zero-length segments of a path
#'
#' @param p derivative path: data frame of segments (chr, start, end, strand, cen)
#' @return p without empty segments (unknown "?" segments are kept)
#' @keywords internal
drop_empty <- function(p) {
    p[p$end > p$start | p$chr == "?", , drop = FALSE]
}

#' Locate a chromosome coordinate inside a path
#'
#' When the coordinate occurs more than once (after an inversion or a
#' duplication), the occurrence farthest from the centromere along the
#' derivative is used: a later break written at that band refers to the
#' rearranged end of the chromosome.
#'
#' When the arm of the break is known, the copy that still runs on to that
#' telomere comes first: a break at 7q22 moves or deletes 7q22->7qter, also
#' after inv(7)(p13q22) (ISCN 2024 5.7, der(7)inv(7)(p13q22)del(7)(q22)).
#'
#' @param p derivative path: data frame of segments (chr, start, end, strand, cen)
#' @param chr chromosome name without "chr"
#' @param pos reference position in bp
#' @param arm "p" or "q", the arm of the break band, or NULL
#' @return row index of the segment holding pos, or NA
#' @keywords internal
locate <- function(p, chr, pos, arm = NULL) {
    w <- which(p$chr == chr & p$start <= pos & (p$end >= pos))
    if (length(w) == 0) return(NA)
    # a break that falls on an existing junction and also inside an untouched
    # segment (the second t(9;22)(q34;q11) of der(9;9)t(9;9)...) means the
    # untouched copy
    inner <- w[p$start[w] < pos & p$end[w] > pos]
    if (length(inner) > 0 && length(inner) < length(w)) w <- inner
    if (length(w) > 1 && !is.null(arm) && arm %in% c("p", "q")) {
        on <- if (arm == "q") w[w == nrow(p) & p$end[w] > pos & p$strand[w] == "+"] else
            w[w == 1 & p$start[w] < pos & p$strand[w] == "+"]
        if (length(on) > 0) w <- on
    }
    if (length(w) == 1 || !any(p$cen)) return(w[1])
    len <- p$end - p$start
    offset <- c(0, cumsum(len))[seq_len(nrow(p))]
    path_pos <- function(k, x) if (p$strand[k] == "+") offset[k] + (x - p$start[k]) else offset[k] + (p$end[k] - x)
    ck <- which(p$cen)[1]
    cpos <- attr(p, "cenpos")
    cpath <- if (!is.null(cpos) && cpos >= p$start[ck] && cpos <= p$end[ck]) path_pos(ck, cpos) else offset[ck] + len[ck] / 2
    d <- sapply(w, function(k) abs(path_pos(k, pos) - cpath))
    # occurrences at the same physical point (end of one segment, start of the
    # next) are equivalent; keep the first of the farthest
    w[which(d >= max(d) - 1e-6)[1]]
}

#' Split a path at a reference coordinate
#'
#' @param p derivative path: data frame of segments (chr, start, end, strand, cen)
#' @param chr chromosome name without "chr"
#' @param pos reference position in bp
#' @param arm "p" or "q", the arm of the break band; decides which half keeps
#'   the centromere when the break falls exactly on it (e.g. 9p11 or 21q11)
#' @return list(left, right), left being the part on the pter side of the
#'   derivative; NULL when the coordinate is not on the path
#' @keywords internal
split_path <- function(p, chr, pos, arm = NULL) {
    w <- locate(p, chr, pos, arm)
    if (is.na(w)) return(NULL)
    s <- p[w, ]
    if (s$strand == "+") {
        a <- s; a$end <- pos
        b <- s; b$start <- pos
    } else {
        a <- s; a$start <- pos
        b <- s; b$end <- pos
    }
    # the centromere flag follows the half that holds the reference centromere
    if (s$cen) {
        cpos <- attr(p, "cenpos")
        if (is.null(cpos)) cpos <- s$start
        in_a <- cpos >= a$start && cpos <= a$end
        in_b <- cpos >= b$start && cpos <= b$end
        if (cpos == pos && !is.null(arm) && arm %in% c("p", "q") && s$chr == chr) {
            # the named band goes with the distal piece, so the centromere stays
            # on the other arm
            ref_q_side_is_b <- s$strand == "+"
            a$cen <- if (arm == "p") !ref_q_side_is_b else ref_q_side_is_b
        } else {
            a$cen <- in_a && (!in_b || cpos != pos || s$strand == "+")
        }
        b$cen <- !a$cen
    }
    left <- rbind(p[seq_len(w - 1), , drop = FALSE], a)
    right <- rbind(b, p[seq_len(nrow(p) - w) + w, , drop = FALSE])
    left <- drop_empty(left); right <- drop_empty(right)
    attr(left, "cenpos") <- attr(p, "cenpos")
    attr(right, "cenpos") <- attr(p, "cenpos")
    list(left = left, right = right)
}

#' Does a path carry a centromere?
#'
#' @param p derivative path: data frame of segments (chr, start, end, strand, cen)
#' @return TRUE when any segment carries the active centromere
#' @keywords internal
has_cen <- function(p) nrow(p) > 0 && any(p$cen)

#' Carry the centromere position over to a new path
#'
#' @param new,old paths; the "cenpos" attribute of old is set on new
#' @return new
#' @keywords internal
keep_attr <- function(new, old) {
    attr(new, "cenpos") <- attr(old, "cenpos")
    new
}

#' Distal piece of a normal chromosome beyond a single breakpoint
#'
#' @param bidx band index (make_band_index())
#' @param chr chromosome name without "chr"
#' @param band the breakpoint band
#' @param attach_after TRUE orients the piece break end first (to attach after
#'   a break), FALSE break end last
#' @return one-segment path
#' @keywords internal
distal_piece <- function(bidx, chr, band, attach_after) {
    pos <- break_pos(bidx, chr, band)
    if (startsWith(band, "p") || band == "pter") {
        pc <- piece(chr, pos, 0)          # break -> pter
    } else {
        pc <- piece(chr, pos, chr_length(bidx, chr))  # break -> qter
    }
    if (attach_after) pc else rev_path(pc)
}

#' Replace everything distal of a break in a path
#'
#' Distal means away from the centromere.
#'
#' @param p derivative path: data frame of segments (chr, start, end, strand, cen)
#' @param chr chromosome name without "chr"
#' @param pos reference position of the break
#' @param incoming_after path to attach, oriented break end first (as from
#'   distal_piece(..., TRUE))
#' @param arm arm of the break band (see split_path())
#' @return the new path, or NULL when the break is not on the path
#' @keywords internal
replace_distal <- function(p, chr, pos, incoming_after, arm = NULL) {
    sp <- split_path(p, chr, pos, arm)
    if (is.null(sp)) return(NULL)
    if (has_cen(sp$left)) {
        out <- rbind(sp$left, incoming_after)
    } else {
        out <- rbind(rev_path(incoming_after), sp$right)
    }
    keep_attr(drop_empty(out), p)
}

#' Junctions of a path
#'
#' Every boundary between two segments that are not continuous on the reference.
#'
#' @param p derivative path: data frame of segments (chr, start, end, strand, cen)
#' @return data frame (After_segment, Chr_A, Pos_A, Strand_A, Chr_B, Pos_B,
#'   Strand_B), empty when there is none
#' @keywords internal
path_junctions <- function(p) {
    if (nrow(p) < 2) return(data.frame())
    out <- list()
    for (k in 1:(nrow(p) - 1)) {
        a <- p[k, ]; b <- p[k + 1, ]
        a_end <- if (a$strand == "+") a$end else a$start
        b_start <- if (b$strand == "+") b$start else b$end
        continuous <- a$chr == b$chr && a$strand == b$strand && a_end == b_start
        if (!continuous) {
            out[[length(out) + 1]] <- data.frame(
                After_segment = k,
                Chr_A = a$chr, Pos_A = a_end, Strand_A = a$strand,
                Chr_B = b$chr, Pos_B = b_start, Strand_B = b$strand,
                stringsAsFactors = FALSE
            )
        }
    }
    if (length(out) == 0) return(data.frame())
    do.call(rbind, out)
}

#' Band of the reference at a segment end
#'
#' @param bidx band index (make_band_index())
#' @param chr chromosome name without "chr" ("?" gives "?")
#' @param pos position in bp
#' @param side "start" for the band a segment starts in, "end" for the band it ends in
#' @return band name
#' @keywords internal
band_at <- function(bidx, chr, pos, side) {
    if (chr == "?") return("?")
    b <- bidx[[chr]]
    w <- if (side == "start") which(b$start <= pos & b$end > pos) else which(b$start < pos & b$end >= pos)
    if (length(w) == 0) return(if (pos <= 0) b$band[1] else b$band[nrow(b)])
    b$band[w[1]]
}

#' Name of the breakpoint band at a coordinate
#'
#' The band as written in the karyotype when it is known (remember_band()),
#' otherwise the band on the telomeric side of the break (the side the
#' breakpoint conventions assign the named band to).
#'
#' @param bidx band index (make_band_index())
#' @param chr chromosome name without "chr"
#' @param pos position in bp
#' @return band name, "pter", "qter" or "?"
#' @keywords internal
break_band <- function(bidx, chr, pos) {
    if (chr == "?") return("?")
    key <- paste(chr, pos)
    if (!is.null(.typed_bands[[key]])) return(.typed_bands[[key]])
    if (pos <= 0) return("pter")
    if (pos >= chr_length(bidx, chr)) return("qter")
    if (pos <= chr_centromere(bidx, chr)) band_at(bidx, chr, pos, "end") else band_at(bidx, chr, pos, "start")
}

.typed_bands <- new.env()

#' Remember the band a karyotype wrote for a breakpoint
#'
#' The first band written for a position wins; reset for each clone by build_sample().
#'
#' @param chr chromosome name without "chr"
#' @param pos position in bp
#' @param band band as written
#' @return called for its side effect
#' @keywords internal
remember_band <- function(chr, pos, band) {
    key <- paste(chr, pos)
    if (is.null(.typed_bands[[key]])) assign(key, band, envir = .typed_bands)
}

#' ISCN-style long form of a rebuilt chromosome
#'
#' e.g. "9pter->9q34::22q11.2->22qter". Segment ends use the breakpoint band names.
#'
#' @param bidx band index (make_band_index())
#' @param p derivative path: data frame of segments (chr, start, end, strand, cen)
#' @return the long form, "" for an empty path
#' @keywords internal
long_form <- function(bidx, p) {
    if (nrow(p) == 0) return("")
    parts <- character(0)
    for (k in seq_len(nrow(p))) {
        s <- p[k, ]
        if (s$chr == "?") { parts <- c(parts, "?"); next }
        a <- if (s$strand == "+") s$start else s$end
        b <- if (s$strand == "+") s$end else s$start
        parts <- c(parts, paste0(s$chr, break_band(bidx, s$chr, a), "->", s$chr, break_band(bidx, s$chr, b)))
    }
    paste(parts, collapse = "::")
}

# --------------------------------------------------------------------------
# Karyotype component parsing
# --------------------------------------------------------------------------

#' Split a band group into band tokens
#'
#' @param x band group: "q21q31", "p13.1q22", "pterq21" (? and ~ ignored)
#' @return character vector of bands
#' @keywords internal
split_bands <- function(x) {
    x <- gsub("[?~]", "", x)
    if (x == "") return(character(0))
    regmatches(x, gregexpr("(pter|qter|cen|[pq][0-9]+(\\.[0-9]+)?|[pq])", x))[[1]]
}

#' Tokenise one karyotype component into its operations
#'
#' "+der(1)t(1;3)(p32;q21)del(1)(q31)x2" gives list(prefix = "+", copies = 2,
#' ops = list(list(op = "der", chrs = "1", bands = NULL), ...)).
#'
#' @param comp one karyotype component
#' @return list(prefix, copies, ops, unparsed); unparsed holds any text that
#'   could not be tokenised ("" when all of it was)
#' @keywords internal
parse_component <- function(comp) {
    comp <- gsub("\\s", "", comp)
    prefix <- ""
    extra <- 1
    if (grepl("^\\+\\+", comp)) {
        # Mitelman writes two extra copies as ++der(...)
        extra <- nchar(sub("^(\\++).*$", "\\1", comp))
        comp <- sub("^\\++", "+", comp)
    }
    if (grepl("^[+-]", comp)) {
        prefix <- substr(comp, 1, 1)
        comp <- substr(comp, 2, nchar(comp))
    }
    copies <- 1
    m <- regmatches(comp, regexec("\\)[xX]([0-9]+)$", comp))[[1]]
    if (length(m) == 2) {
        copies <- as.numeric(m[2])
        comp <- sub("[xX][0-9]+$", "", comp)
    }
    copies <- copies * extra
    comp <- sub("(c|\\?)+$", "", comp)
    ops <- list()
    rest <- comp
    re <- "^\\??([a-z]+)\\(([^()]*)\\)(\\(([^()]*)\\))?"
    while (nchar(rest) > 0) {
        mm <- regmatches(rest, regexec(re, rest))[[1]]
        if (length(mm) == 0) {
            return(list(prefix = prefix, copies = copies, ops = ops, unparsed = rest))
        }
        chrs <- strsplit(mm[3], ";")[[1]]
        bands <- if (mm[5] != "") strsplit(mm[5], ";", fixed = TRUE)[[1]] else NULL
        ops[[length(ops) + 1]] <- list(op = mm[2], chrs = chrs, bands = bands)
        rest <- substr(rest, nchar(mm[1]) + 1, nchar(rest))
    }
    list(prefix = prefix, copies = copies, ops = ops, unparsed = "")
}

# --------------------------------------------------------------------------
# Building derivative chromosomes
# --------------------------------------------------------------------------

#' Mark a component that cannot be rebuilt
#'
#' @param msg reason, written to the fusion notes
#' @return an object of class fp_unsupported
#' @keywords internal
unsupported <- function(msg) structure(list(msg = msg), class = "fp_unsupported")

#' Are all chromosomes in the band index?
#'
#' @param bidx band index (make_band_index())
#' @param chrs chromosome names without "chr"
#' @return TRUE or FALSE
#' @keywords internal
valid_chr <- function(bidx, chrs) all(chrs %in% names(bidx))

#' Parse an ISCN long-form description into a path
#'
#' @param bidx band index (make_band_index())
#' @param txt long form such as "1pter->1q21::3q21->3qter" (:: joins, ? is
#'   unknown material, neo marks a neocentromere)
#' @return the new path, or an fp_unsupported object (unsupported()) when it cannot be rebuilt
#' @keywords internal
long_form_path <- function(bidx, txt) {
    txt <- gsub("(^:+(?!:))|((?<!:):+$)", "", txt, perl = TRUE)
    parts <- strsplit(txt, "::")[[1]]
    out <- empty_path()
    for (pt in parts) {
        # unknown material (::?::) adds nothing that can be placed
        if (pt %in% c("?", "")) next
        pt <- sub("->$", "", pt)
        ends <- strsplit(pt, "->|~>")[[1]]
        # neo marks a new centromere: 3q26->neo->3q26 (at the band before it)
        # or neo3qter (at that end)
        neo_at <- NULL
        w <- which(ends == "neo")
        if (length(w) > 0) { neo_at <- if (w[1] > 1) ends[w[1] - 1] else ends[min(w[1] + 1, length(ends))]; ends <- ends[-w] }
        wn <- grep("^neo", ends)
        if (length(wn) > 0) { ends <- sub("^neo", "", ends); if (is.null(neo_at)) neo_at <- ends[wn[1]] }
        if (length(ends) == 1) ends <- c(ends, ends)
        # a chain 3q11->3q26->3qter runs end to end
        if (length(ends) > 2) ends <- ends[c(1, length(ends))]
        parse_end <- function(e) {
            mm <- regmatches(e, regexec("^([0-9]+|X|Y)(pter|qter|cen|[pq][0-9.]*)$", e))[[1]]
            if (length(mm) == 0) stop(paste("cannot read long form end", e))
            list(chr = mm[2], band = mm[3])
        }
        a <- parse_end(ends[1]); b <- parse_end(ends[2])
        if (a$chr != b$chr) stop("long form segment spans two chromosomes")
        from <- break_pos(bidx, a$chr, a$band)
        to <- break_pos(bidx, b$chr, b$band)
        out <- rbind(out, piece(a$chr, from, to))
        if (!is.null(neo_at)) {
            n <- parse_end(neo_at)
            neo <- list(chr = n$chr, pos = break_pos(bidx, n$chr, n$band), row = nrow(out))
        }
    }
    if (exists("neo", inherits = FALSE)) attr(out, "neo") <- neo
    out
}

#' Put the active centromere on a neocentromere recorded by long_form_path()
#'
#' @param p derivative path: data frame of segments (chr, start, end, strand, cen)
#' @return p with cen and the "cenpos" attribute moved to the neocentromere
#' @keywords internal
mark_neocentromere <- function(p) {
    neo <- attr(p, "neo")
    if (is.null(neo) || nrow(p) == 0) return(p)
    p$cen <- FALSE
    p$cen[min(neo$row, nrow(p))] <- TRUE
    attr(p, "cenpos") <- neo$pos
    attr(p, "neo") <- neo
    p
}

#' Carry the neocentromere record over to a new path
#'
#' @param new,old paths; the "neo" attribute of old is set on new
#' @return new
#' @keywords internal
keep_neo <- function(new, old) { attr(new, "neo") <- attr(old, "neo"); new }

#' Mark the segment that carries the centromere of the main chromosome
#'
#' @param bidx band index (make_band_index())
#' @param p derivative path: data frame of segments (chr, start, end, strand, cen)
#' @param main_chr chromosome whose centromere is active
#' @return p with cen set on the first segment holding that centromere
#' @keywords internal
mark_centromere <- function(bidx, p, main_chr) {
    p$cen <- FALSE
    if (nrow(p) == 0) return(p)
    cpos <- chr_centromere(bidx, main_chr)
    w <- which(p$chr == main_chr & p$start <= cpos & p$end >= cpos)
    if (length(w) > 0) p$cen[w[1]] <- TRUE
    attr(p, "cenpos") <- cpos
    p
}

#' Apply one t() to a derivative path
#'
#' @param bidx band index (make_band_index())
#' @param p derivative path: data frame of segments (chr, start, end, strand, cen)
#' @param chrs chromosomes of the translocation
#' @param bands one band group per chromosome
#' @param main_chr chromosome of the derivative
#' @param side with t(1;1), which of the two homologs the derivative is
#' @return the new path, or an fp_unsupported object (unsupported()) when it cannot be rebuilt
#' @keywords internal
apply_translocation <- function(bidx, p, chrs, bands, main_chr, side = 1) {
    n <- length(chrs)
    if (length(bands) != n) stop("translocation needs one band group per chromosome")
    bl <- lapply(bands, split_bands)
    if (any(sapply(bl, length) != 1)) return(unsupported("translocation with more than one band on a chromosome"))
    bl <- unlist(bl)
    # which participant is (still) on this derivative and carries its centromere side?
    cand <- c()
    for (i in seq_len(n)) {
        pos <- break_on(bidx, p, chrs[i], bl[i])
        if (!is.na(locate(p, chrs[i], pos))) cand <- c(cand, i)
    }
    if (length(cand) == 0) return(unsupported("translocation breakpoint not on this derivative"))
    # prefer the main chromosome; with t(1;1) the first listed homolog
    own <- cand[chrs[cand] == main_chr]
    i <- if (length(own) > 0) own[min(side, length(own))] else cand[1]
    donor <- if (i == 1) n else i - 1
    incoming <- distal_piece(bidx, chrs[donor], bl[donor], attach_after = TRUE)
    out <- replace_distal(p, chrs[i], break_on(bidx, p, chrs[i], bl[i]), incoming, substr(bl[i], 1, 1))
    if (is.null(out)) return(unsupported("could not split derivative at translocation breakpoint"))
    out
}

#' Apply a del() to a derivative path
#'
#' One band deletes from the break to the telomere; two bands delete the
#' interval (both bands included). A stretch the derivative holds more than
#' once (dup(21)(q21q22)del(21)(q22q22), i(8)(q10)del(8)(q24q24)) is deleted
#' from one copy only, the last one.
#'
#' @param bidx band index (make_band_index())
#' @param p derivative path: data frame of segments (chr, start, end, strand, cen)
#' @param chr chromosome
#' @param bands band group
#' @return the new path, or an fp_unsupported object (unsupported()) when it cannot be rebuilt
#' @keywords internal
apply_deletion <- function(bidx, p, chr, bands) {
    b <- split_bands(bands)
    if (length(b) == 1) {
        pos <- break_pos(bidx, chr, b[1])
        # the band itself was moved away (ins(5)(q14q34q31)del(5)(q34)): the
        # break is at the end of the chromosome, not in the moved copy
        L <- chr_length(bidx, chr)
        h <- if (grepl("^[pq][1-9]", b[1])) band_rows(bidx, chr, b[1]) else list(start = pos, end = pos)
        band <- c(min(h$start), max(h$end))
        if (startsWith(b[1], "q")) {
            tip <- which(p$chr == chr & p$strand == "+" & p$end == L & p$start > pos & p$start <= band[2])
            if (length(tip) == 1 && tip == nrow(p)) pos <- p$start[tip]
        } else {
            tip <- which(p$chr == chr & p$strand == "+" & p$start == 0 & p$end < pos & p$end >= band[1])
            if (length(tip) == 1 && tip == 1) pos <- p$end[tip]
        }
        sp <- split_path(p, chr, pos, substr(b[1], 1, 1))
        if (is.null(sp)) return(unsupported("deletion breakpoint not on this derivative"))
        on_left <- has_cen(sp$left)
        kept <- if (on_left) sp$left else sp$right
        gone <- if (on_left) sp$right else rev_path(sp$left)
        # der(17)t(15;17)del(17)(q21): the piece of chromosome 15 that ends the
        # derivative stays; only the part of chromosome 17 before it is deleted
        if (nrow(gone) > 0 && any(kept$chr == chr) && !gone$chr[nrow(gone)] %in% c(chr, "?")) {
            stay <- gone[which(gone$chr != chr)[1]:nrow(gone), , drop = FALSE]
            kept <- if (on_left) rbind(kept, stay) else rbind(rev_path(stay), kept)
        }
        return(keep_attr(kept, p))
    }
    if (length(b) != 2) return(unsupported("deletion needs one or two bands"))
    iv <- interval_pos(bidx, chr, b[1], b[2])
    out <- empty_path()
    todo <- list(iv)   # parts of the interval not deleted yet
    for (k in rev(seq_len(nrow(p)))) {
        kept <- p[k, ]
        left <- list()
        for (d in todo) {
            hit <- if (kept$chr[1] == chr) c(max(d[1], p$start[k]), min(d[2], p$end[k])) else c(0, 0)
            if (hit[1] >= hit[2]) { left <- c(left, list(d)); next }
            kept <- do.call(rbind, lapply(seq_len(nrow(kept)), function(j) {
                s <- kept[j, ]
                if (s$end <= hit[1] || s$start >= hit[2]) return(s)
                lo <- s; lo$end <- hit[1]
                hi <- s; hi$start <- hit[2]
                lo$cen <- s$cen && attr(p, "cenpos") <= hit[1]
                hi$cen <- s$cen && attr(p, "cenpos") >= hit[2]
                if (s$strand == "+") rbind(lo, hi) else rbind(hi, lo)
            }))
            if (d[1] < hit[1]) left <- c(left, list(c(d[1], hit[1])))
            if (d[2] > hit[2]) left <- c(left, list(c(hit[2], d[2])))
        }
        todo <- left
        out <- rbind(kept, out)
    }
    keep_attr(drop_empty(out), p)
}

#' Tandem duplication (dup), triplication (trp) or quadruplication (qdp)
#'
#' @param bidx band index (make_band_index())
#' @param p derivative path: data frame of segments (chr, start, end, strand, cen)
#' @param chr chromosome
#' @param bands band group (an inverted order gives inverted copies)
#' @param times total copies of the segment (2, 3 or 4)
#' @return the new path, or an fp_unsupported object (unsupported()) when it cannot be rebuilt
#' @keywords internal
apply_multiplication <- function(bidx, p, chr, bands, times) {
    b <- split_bands(bands)
    if (length(b) == 1) b <- c(b, b)
    if (length(b) != 2) return(unsupported("duplication needs one or two bands"))
    iv <- interval_pos(bidx, chr, b[1], b[2])
    inverted <- break_pos(bidx, chr, b[1]) > break_pos(bidx, chr, b[2])
    out <- empty_path()
    done <- FALSE
    for (k in seq_len(nrow(p))) {
        s <- p[k, ]
        if (done || s$chr != chr || s$start > iv[1] || s$end < iv[2]) {
            out <- rbind(out, s)
            next
        }
        # split s into before / block / after (in s orientation)
        a <- s; a$end <- iv[1]
        m <- s; m$start <- iv[1]; m$end <- iv[2]
        z <- s; z$start <- iv[2]
        cp <- attr(p, "cenpos")
        a$cen <- s$cen && cp <= iv[1]; z$cen <- s$cen && cp >= iv[2]
        m$cen <- s$cen && !a$cen && !z$cen
        extra <- m; extra$cen <- FALSE
        if (inverted) extra$strand <- ifelse(extra$strand == "+", "-", "+")
        block <- m
        for (t in seq_len(times)) block <- rbind(block, extra)
        if (s$strand == "+") out <- rbind(out, a, block, z) else out <- rbind(out, z, block, a)
        done <- TRUE
    }
    if (!done) return(unsupported("duplicated segment not on this derivative"))
    keep_attr(drop_empty(out), p)
}

#' Apply an inv() to a derivative path
#'
#' Breaks use the single-break convention, so that a following t() at the same
#' band finds its tip.
#'
#' @param bidx band index (make_band_index())
#' @param p derivative path: data frame of segments (chr, start, end, strand, cen)
#' @param chr chromosome
#' @param bands two bands
#' @return the new path, or an fp_unsupported object (unsupported()) when it cannot be rebuilt
#' @keywords internal
apply_inversion <- function(bidx, p, chr, bands) {
    b <- split_bands(bands)
    if (length(b) != 2) return(unsupported("inversion needs two bands"))
    # inversion breaks use the single-break convention, so that a following
    # t() at the same band (der(1)inv(1)(p36q32)t(1;13)(p36;q14)) finds its tip
    iv <- sort(c(break_pos(bidx, chr, b[1]), break_pos(bidx, chr, b[2])))
    if (iv[1] == iv[2]) return(p)
    sp1 <- split_path(p, chr, iv[1]); if (is.null(sp1)) return(unsupported("inversion not on this derivative"))
    # find which side holds iv[2]
    q <- p
    s1 <- split_path(q, chr, iv[1])
    left <- s1$left; right <- s1$right
    target <- if (!is.na(locate(right, chr, iv[2]))) "right" else "left"
    if (target == "right") {
        s2 <- split_path(right, chr, iv[2])
        mid <- s2$left; tail <- s2$right
        cen_in_mid <- has_cen(mid)
        out <- rbind(left, rev_path(mid), tail)
    } else {
        s2 <- split_path(left, chr, iv[2])
        mid <- s2$right; head <- s2$left
        out <- rbind(head, rev_path(mid), right)
    }
    keep_attr(drop_empty(out), p)
}

#' Apply an add(): unknown material replaces the part distal of the break
#'
#' @param bidx band index (make_band_index())
#' @param p derivative path: data frame of segments (chr, start, end, strand, cen)
#' @param chr chromosome
#' @param bands one band
#' @return the new path, or an fp_unsupported object (unsupported()) when it cannot be rebuilt
#' @keywords internal
apply_add <- function(bidx, p, chr, bands) {
    b <- split_bands(bands)
    if (length(b) != 1) return(unsupported("add needs one band"))
    pos <- break_pos(bidx, chr, b[1])
    unknown <- seg("?", 0, 0, "+")
    out <- replace_distal(p, chr, pos, unknown, substr(b[1], 1, 1))
    if (is.null(out)) return(unsupported("add breakpoint not on this derivative"))
    out
}

#' Insert a piece of another chromosome into a path
#'
#' @param bidx band index (make_band_index())
#' @param p derivative path: data frame of segments (chr, start, end, strand, cen)
#' @param chr recipient chromosome
#' @param at_band band of the recipient where the piece goes in
#' @param donor_chr donor chromosome
#' @param donor_bands donor bands b1..b2 (an inverted order inserts the piece inverted)
#' @return the new path, or an fp_unsupported object (unsupported()) when it cannot be rebuilt
#' @keywords internal
apply_insertion_recipient <- function(bidx, p, chr, at_band, donor_chr, donor_bands) {
    db <- split_bands(donor_bands)
    if (length(db) == 1) db <- c(db, db)
    if (length(db) != 2) return(unsupported("insertion needs two donor bands"))
    iv <- interval_pos(bidx, donor_chr, db[1], db[2])
    inverted <- break_pos(bidx, donor_chr, db[1]) > break_pos(bidx, donor_chr, db[2]) ||
        (db[1] == db[2] && FALSE)
    ins <- if (!inverted) seg(donor_chr, iv[1], iv[2], "+") else seg(donor_chr, iv[1], iv[2], "-")
    pos <- break_on(bidx, p, chr, at_band)
    sp <- split_path(p, chr, pos)
    if (is.null(sp)) return(unsupported("insertion site not on this derivative"))
    keep_attr(drop_empty(rbind(sp$left, ins, sp$right)), p)
}

#' Part of a chromosome kept in a dicentric or whole-arm join
#'
#' Oriented so that it ends at the break (the named arm is kept for p10/q10).
#' A dicentric keeps the centromere side of every break (ISCN 2024 5.5.4), so
#' dic(1;10)(q10;q24) keeps 1pter->1q10; p10/q10 on both chromosomes is the
#' whole-arm notation.
#'
#' @param bidx band index (make_band_index())
#' @param chr chromosome
#' @param band the break band
#' @param dicentric TRUE to keep the centromere side of a p10/q10 break
#' @return one-segment path
#' @keywords internal
retained_arm_ending <- function(bidx, chr, band, dicentric = FALSE) {
    L <- chr_length(bidx, chr); cpos <- chr_centromere(bidx, chr)
    if (band %in% c("p10", "q10")) remember_band(chr, cpos, band)
    if (dicentric && band %in% c("p10", "q10")) band <- if (band == "p10") "q10" else "p10"
    if (band == "p10") return(piece(chr, 0, cpos))       # pter -> cen
    if (band == "q10") return(piece(chr, L, cpos))       # qter -> cen
    if (band == "pter") return(piece(chr, L, 0))
    if (band == "qter") return(piece(chr, 0, L))
    pos <- break_pos(bidx, chr, band)
    if (startsWith(band, "p")) piece(chr, L, pos) else piece(chr, 0, pos)
}

#' Join two chromosomes at their breaks (dic, whole-arm der, rob)
#'
#' @param bidx band index (make_band_index())
#' @param chrs the two chromosomes
#' @param bands one band per chromosome
#' @param dicentric TRUE for dic()
#' @return the new path, or an fp_unsupported object (unsupported()) when it cannot be rebuilt
#' @keywords internal
join_centric <- function(bidx, chrs, bands, dicentric = FALSE) {
    b <- sapply(bands, function(x) { s <- split_bands(x); if (length(s) != 1) NA else s })
    if (any(is.na(b))) return(unsupported("dicentric/whole-arm join needs one band per chromosome"))
    if (all(b %in% c("p10", "q10"))) dicentric <- FALSE
    first <- retained_arm_ending(bidx, chrs[1], b[1], dicentric)
    second <- rev_path(retained_arm_ending(bidx, chrs[2], b[2], dicentric))
    p <- rbind(first, second)
    p$cen <- FALSE
    p$cen[1] <- TRUE
    attr(p, "cenpos") <- chr_centromere(bidx, chrs[1])
    p
}

#' Telomeric association: whole A joined at telomere band a to whole B at b
#'
#' @param bidx band index (make_band_index())
#' @param chrs the two chromosomes
#' @param bands one telomere band per chromosome (p.. or q..)
#' @return the joined path (centromere on A)
#' @keywords internal
join_telomeric <- function(bidx, chrs, bands) {
    b <- sapply(bands, function(x) split_bands(x)[1])
    A <- normal_chrom(bidx, chrs[1]); B <- normal_chrom(bidx, chrs[2])
    if (startsWith(b[1], "p")) A <- rev_path(A)          # end of A must be its p telomere
    if (startsWith(b[2], "q")) B <- rev_path(B)          # start of B must be its q telomere
    p <- rbind(A, B); p$cen <- c(TRUE, FALSE)
    attr(p, "cenpos") <- chr_centromere(bidx, chrs[1])
    p
}

#' Isochromosome of a path: the named arm twice, mirrored at the centromere
#'
#' @param bidx band index (make_band_index())
#' @param p derivative path: data frame of segments (chr, start, end, strand, cen)
#' @param band "p10" or "q10" (or a break band) naming the arm kept,
#'   relative to the active centromere
#' @return the new path, or an fp_unsupported object (unsupported()) when it cannot be rebuilt
#' @keywords internal
isochromosome <- function(bidx, p, band) {
    # keep the arm named by band (relative to the active centromere) twice
    cpos <- attr(p, "cenpos")
    w <- which(p$cen)
    if (length(w) == 0) return(unsupported("isochromosome without centromere"))
    cchr <- p$chr[w[1]]
    remember_band(cchr, cpos, if (startsWith(band, "p")) "p10" else "q10")
    # split the segment that holds the centromere, so that copies of a dup()
    # that start at it (qdp(21)(q11q22)) all stay with their arm
    k <- w[1]
    sp <- if (p$start[k] <= cpos && p$end[k] >= cpos) {
        a <- p[k, ]; b <- p[k, ]
        if (a$strand == "+") { a$end <- cpos; b$start <- cpos } else { a$start <- cpos; b$end <- cpos }
        list(left = drop_empty(rbind(p[seq_len(k - 1), , drop = FALSE], a)),
             right = drop_empty(rbind(b, p[seq_len(nrow(p) - k) + k, , drop = FALSE])))
    } else split_path(p, cchr, cpos)
    if (is.null(sp)) return(unsupported("isochromosome centromere not found"))
    arm <- if (startsWith(band, "p")) sp$left else sp$right
    if (startsWith(band, "p")) {
        out <- rbind(arm, rev_path(arm))
    } else {
        out <- rbind(rev_path(arm), arm)
    }
    out$cen <- FALSE; out$cen[1] <- TRUE
    keep_attr(drop_empty(out), p)
}

#' Isodicentric chromosome of a normal chromosome
#'
#' The side of the break that carries the centromere, mirrored at the break.
#'
#' @param bidx band index (make_band_index())
#' @param chr chromosome
#' @param band the break band
#' @return path with two centromeres
#' @keywords internal
isodicentric <- function(bidx, chr, band) {
    b <- split_bands(band)[1]
    pos <- break_pos(bidx, chr, b)
    L <- chr_length(bidx, chr)
    keep <- if (startsWith(b, "p")) piece(chr, L, pos) else piece(chr, 0, pos)
    out <- rbind(keep, rev_path(keep))
    out$cen <- c(TRUE, FALSE)
    attr(out, "cenpos") <- chr_centromere(bidx, chr)
    out
}

#' idic() applied to a chromosome that is already changed
#'
#' e.g. der(20)del(20)(q11)idic(20)(p11): keep the side of the break that
#' carries the centromere and mirror it.
#'
#' @param bidx band index (make_band_index())
#' @param p derivative path: data frame of segments (chr, start, end, strand, cen)
#' @param chr chromosome of the break
#' @param band the break band
#' @return the new path, or an fp_unsupported object (unsupported()) when it cannot be rebuilt
#' @keywords internal
isodicentric_path <- function(bidx, p, chr, band) {
    b <- split_bands(band)[1]
    sp <- split_path(p, chr, break_pos(bidx, chr, b), substr(b, 1, 1))
    if (is.null(sp)) return(unsupported("isodicentric break not on this derivative"))
    use_left <- if (nrow(sp$right) == 0) TRUE else if (nrow(sp$left) == 0) FALSE else has_cen(sp$left)
    out <- if (use_left) rbind(sp$left, rev_path(sp$left)) else rbind(rev_path(sp$right), sp$right)
    if (nrow(out) == 0) return(unsupported("isodicentric of an empty derivative"))
    out$cen <- FALSE
    out$cen[if (use_left) nrow(sp$left) else nrow(sp$right)] <- TRUE
    keep_attr(drop_empty(out), p)
}

#' Ring chromosome
#'
#' The segment between the two breaks (named bands kept), closed into a ring.
#'
#' @param bidx band index (make_band_index())
#' @param chr chromosome
#' @param bands two bands
#' @return one-segment path between the breaks (carrying the centromere when
#'   it lies inside), or an fp_unsupported object (unsupported())
#' @keywords internal
ring <- function(bidx, chr, bands) {
    b <- split_bands(bands)
    if (length(b) != 2) return(unsupported("ring needs two bands"))
    # a ring keeps the segment between its breaks; the named bands are kept
    # (interval convention), so r(7)(p11q11) and r(9)(q34q34) are not empty
    iv <- interval_pos(bidx, chr, b[1], b[2])
    cpos <- chr_centromere(bidx, chr)
    out <- seg(chr, iv[1], iv[2], "+", iv[1] <= cpos && iv[2] >= cpos)
    attr(out, "cenpos") <- cpos
    out
}

#' Main fusion tag of a component
#'
#' The legacy fusion type (#translocation_balanced, #derivative_chrom::..., ...),
#' following Fusion_tags_WIP.txt.
#'
#' @param ops operations of the component (parse_component()$ops)
#' @param prefix "+" for an added chromosome, "" otherwise
#' @return the legacy type string, starting with "#"
#' @keywords internal
component_tag <- function(ops, prefix) {
    first <- ops[[1]]$op
    rest <- if (length(ops) > 1) sapply(ops[-1], function(o) o$op) else character(0)
    switch(first,
        "t" = "#translocation_balanced",
        "der" = {
            if (length(ops[[1]]$chrs) == 2 && length(rest) == 0) "#derivative_chrom::whole_arm_translocation"
            else if ("t" %in% rest) "#derivative_chrom::translocation"
            else if ("ins" %in% rest) "#derivative_chrom::insertion_recipiant_chrom"
            else if ("dic" %in% rest) "#centric_chrom::dicentric_chrom"
            else if ("idic" %in% rest) "#concentric_chrom::dicentric_chrom::isometric_chrom"
            else if ("i" %in% rest) "#derivative_chrom::isometric_chrom"
            else "#derivative_chrom"
        },
        "rec" = "#recombinate_chrom",
        "dic" = "#centric_chrom::dicentric_chrom",
        "idic" = "#concentric_chrom::dicentric_chrom::isometric_chrom",
        "trc" = "#centric_chrom_tri",
        "i" = "#isometric_chrom",
        "ider" = "#ider::isochrom::der",
        "rob" = "#derivative_chrom::translocation_robertsonian",
        "r" = "#ring_chrom",
        "dicr" = "#ring_chrom::dicentric_chrom",
        "trcr" = "#ring_chrom::tricentric_chrom",
        "psudic" = "#centric_chrom::dicentric_chrom",
        "psuidic" = "#concentric_chrom::dicentric_chrom::isometric_chrom",
        "neo" = "#neocentric_chrom",
        "inv" = "#inversion",
        "ins" = "#insertion",
        "tas" = "#telomeric_association",
        "dup" = "#duplication",
        "trp" = "#triplication",
        "qdp" = "#quadruplication",
        "del" = "#deletion",
        "add" = "#additional_material",
        "hsr" = "#homogeneously_staining_region",
        "fra" = "#fragile",
        "fis" = "#fission_centromere",
        paste0("#", first)
    )
}

#' Breakpoints of a rearrangement written without them
#'
#' ISCN gives breakpoints once; der(17)t(15;17) later in the sample is the
#' partner chromosome of that t(15;17). The order of the chromosomes may differ
#' between the two mentions.
#'
#' @param translocs table of the rearrangements of the sample: a list of band
#'   groups named by op and chromosomes, "t(15;17)"
#' @param op operation, e.g. "t"
#' @param chrs its chromosomes
#' @return the band groups in the order of chrs, or NULL
#' @keywords internal
recall_bands <- function(translocs, op, chrs) {
    exact <- translocs[[paste0(op, "(", paste(chrs, collapse = ";"), ")")]]
    n <- length(chrs)
    if (!is.null(exact) || op != "t" || n < 2 || anyDuplicated(chrs)) return(exact)
    # t(17;15) is t(15;17), t(9;22;6) is t(6;9;22)
    for (k in seq_len(n - 1)) {
        turn <- (seq_len(n) + k - 1) %% n + 1
        b <- translocs[[paste0(op, "(", paste(chrs[turn], collapse = ";"), ")")]]
        if (length(b) == n) return(b[order(turn)])
    }
    NULL
}

#' Table of the rearrangements whose breakpoints are written
#'
#' @param items karyotype fields
#' @param translocs table to add to (see recall_bands()); entries already in it stay
#' @param replace TRUE to let the items overwrite earlier entries
#' @return the table
remember_bands <- function(items, translocs = list(), replace = FALSE) {
    seen <- character(0)
    for (it in items) for (o in parse_component(gsub("\\s|\\]", "", it))$ops) {
        if (is.null(o$bands) || !o$op %in% c("t", "ins", "dic")) next
        key <- paste0(o$op, "(", paste(o$chrs, collapse = ";"), ")")
        if (is.null(translocs[[key]]) || (replace && !key %in% seen)) translocs[[key]] <- o$bands
        seen <- c(seen, key)
    }
    translocs
}

#' Write the breakpoints into translocations given without them
#'
#' t(1;1) is left as it is: which homolog is meant depends on what was
#' described before (build_sample()).
#'
#' @param items karyotype fields
#' @param translocs see recall_bands()
#' @param all FALSE to fill in only what the engine's own table cannot find:
#'   a translocation whose breakpoints come later, or whose chromosomes are
#'   written in another order
#' @param before table of the earlier clones of the sample
#' @return the fields
fill_bands <- function(items, translocs, all = TRUE, before = list()) {
    re <- "(?<![a-z])(?:t|ins)\\(([0-9XY]+(?:;[0-9XY]+)+)\\)(?!\\()"
    for (k in seq_along(items)) {
        hits <- unique(regmatches(items[k], gregexpr(re, items[k], perl = TRUE))[[1]])
        for (h in hits) {
            op <- sub("\\(.*$", "", h)
            chrs <- strsplit(sub("^[a-z]+\\((.*)\\)$", "\\1", h), ";")[[1]]
            if (anyDuplicated(chrs) || (!all && !is.null(before[[h]]))) next
            b <- recall_bands(translocs, op, chrs)
            if (is.null(b)) next
            full <- paste0(h, "(", paste(b, collapse = ";"), ")")
            items[k] <- gsub(paste0("(?<![a-z])", gsub("([()])", "\\\\\\1", h), "(?!\\()"), full, items[k], perl = TRUE)
        }
        before <- remember_bands(items[k], before)
    }
    items
}

#' Apply the operations that follow der(A)/rec(A)/ider(A)
#'
#' @param bidx band index (make_band_index())
#' @param p derivative path: data frame of segments (chr, start, end, strand, cen)
#' @param ops operations (parse_component()$ops without the first)
#' @param main_chr chromosome of the derivative
#' @param translocs named list of band groups for shorthand lookups, e.g.
#'   list("t(9;22)" = c("q34", "q11.2"))
#' @return the new path, or an fp_unsupported object (unsupported()) when it cannot be rebuilt
#' @keywords internal
apply_ops <- function(bidx, p, ops, main_chr, translocs) {
    for (o in ops) {
        if (inherits(p, "fp_unsupported")) return(p)
        chrs <- o$chrs; bands <- o$bands
        if (!valid_chr(bidx, chrs)) return(unsupported(paste("unknown chromosome in", o$op)))
        if (is.null(bands)) {
            key <- paste0(o$op, "(", paste(chrs, collapse = ";"), ")")
            bands <- recall_bands(translocs, o$op, chrs)
            if (is.null(bands)) return(unsupported(paste(key, "has no breakpoints")))
        }
        p <- switch(o$op,
            "t" = apply_translocation(bidx, p, chrs, as.character(bands), main_chr,
                                      if (is.null(attr(bands, "side"))) 1 else attr(bands, "side")),
            "del" = apply_deletion(bidx, p, chrs[1], bands[1]),
            "dup" = apply_multiplication(bidx, p, chrs[1], bands[1], 1),
            "trp" = apply_multiplication(bidx, p, chrs[1], bands[1], 2),
            "qdp" = apply_multiplication(bidx, p, chrs[1], bands[1], 3),
            "inv" = apply_inversion(bidx, p, chrs[1], bands[1]),
            "add" = apply_add(bidx, p, chrs[1], bands[1]),
            "hsr" = p,
            "fra" = p,
            "recins" = apply_insertion_recipient(bidx, p, chrs[1], bands[1], chrs[1], bands[2]),
            "idic" = isodicentric_path(bidx, p, chrs[1], bands[1]),
            "ins" = {
                if (length(chrs) == 1) {
                    b <- split_bands(bands[1])
                    if (length(b) != 3) unsupported("ins(A) needs three bands") else {
                        q <- apply_deletion(bidx, p, chrs[1], paste0(b[2], b[3]))
                        if (inherits(q, "fp_unsupported")) q else
                            apply_insertion_recipient(bidx, q, chrs[1], b[1], chrs[1], paste0(b[2], b[3]))
                    }
                } else if (!is.na(locate(p, chrs[1], break_on(bidx, p, chrs[1], split_bands(bands[1])[1])))) {
                    apply_insertion_recipient(bidx, p, chrs[1], split_bands(bands[1])[1], chrs[2], bands[2])
                } else {
                    db <- split_bands(bands[2])
                    apply_deletion(bidx, p, chrs[2], if (length(db) == 1) paste0(db, db) else bands[2])
                }
            },
            "i" = isochromosome(bidx, p, bands[1]),
            unsupported(paste("operation", o$op, "inside a derivative is not supported"))
        )
    }
    p
}

#' Build all abnormal chromosomes described by one karyotype component
#'
#' @param bidx band index (make_band_index())
#' @param comp one karyotype component, e.g. "der(9)t(9;22)(q34;q11.2)"
#' @param translocs named list of band groups for shorthand lookups, e.g.
#'   list("t(9;22)" = c("q34", "q11.2"))
#' @return list of entries, each with name, tag, path, copies, added, replaces
#'   (character vector of normal homologs it replaces), or an fp_unsupported
build_component <- function(bidx, comp, translocs = list()) {
    pc <- parse_component(comp)
    if (length(pc$ops) == 0 || pc$unparsed != "") {
        return(unsupported(paste("could not tokenise", comp)))
    }
    ops <- pc$ops
    tag <- component_tag(ops, pc$prefix)
    # pseudodicentrics are dicentrics with one centromere inactive
    ops <- lapply(ops, function(o) { o$op <- sub("^psu", "", o$op); o })
    # der(3)dic(3;10)(p11;q25)del(3)(q13): the derivative is the dicentric,
    # changed further by the operations after it
    if (length(ops) >= 2 && ops[[1]]$op == "der" && is.null(ops[[1]]$bands) &&
        ops[[2]]$op == "dic" && !is.null(ops[[2]]$bands) &&
        all(ops[[1]]$chrs %in% ops[[2]]$chrs)) ops <- ops[-1]
    # dic(12)t(12;21)(p11;p11), idic(17)t(15;17)(q22;q11): a dicentric named
    # by the rearrangements that follow it, read like der()
    if (length(ops) >= 2 && ops[[1]]$op %in% c("dic", "idic") && is.null(ops[[1]]$bands) &&
        is.null(translocs[[paste0(ops[[1]]$op, "(", paste(ops[[1]]$chrs, collapse = ";"), ")")]])) {
        o2 <- ops[[2]]
        if (ops[[1]]$op == "dic" && length(ops[[1]]$chrs) == 1 && o2$op == "t" && length(o2$chrs) == 2 &&
            ops[[1]]$chrs %in% o2$chrs && length(o2$bands) == 2) {
            # dic(12)t(12;21)(p11;p11): the two chromosomes joined at the
            # translocation breakpoints, both centromeres kept
            ops <- c(list(list(op = "dic", chrs = o2$chrs, bands = o2$bands)), ops[-(1:2)])
        } else ops[[1]]$op <- "der"
    }
    # inside a derivative idic() mirrors the finished chromosome
    # (der(22)idic(22)(p11)t(9;22)(q34;q11) is an isodicentric Ph), so apply it last
    if (ops[[1]]$op == "der" && length(ops) > 2) {
        w <- which(vapply(ops, function(o) o$op == "idic", logical(1)))
        w <- w[w > 1]
        if (length(w) > 0) ops <- c(ops[-w], ops[w])
    }
    # recombinants named by the duplicated or deleted part:
    # rec(1)dup(5q)ins(1;5)(q32;q11.2q22) is the chromosome 1 that received the
    # insertion, rec(21)del(21)ins(21)(p13q22.2q22.3) the one that lost it
    if (ops[[1]]$op == "rec" && length(ops) >= 3 && ops[[2]]$op %in% c("dup", "del") &&
        is.null(ops[[2]]$bands) && ops[[3]]$op == "ins" && !is.null(ops[[3]]$bands)) {
        kind <- ops[[2]]$op; ins <- ops[[3]]
        if (length(ins$chrs) == 1) {
            b <- split_bands(ins$bands[1])
            if (length(b) != 3) return(unsupported(paste("cannot read", comp)))
            seg_b <- paste0(b[2], b[3])
            ops <- c(list(list(op = "der", chrs = ins$chrs, bands = NULL)),
                     if (kind == "del") list(list(op = "del", chrs = ins$chrs, bands = seg_b))
                     else list(list(op = "recins", chrs = ins$chrs, bands = c(b[1], seg_b))), ops[-(1:3)])
        } else {
            ops <- c(list(list(op = "der", chrs = ops[[1]]$chrs, bands = NULL)), list(ins), ops[-(1:3)])
        }
    }
    head <- ops[[1]]
    added <- pc$prefix == "+"
    entry <- function(name, path, replaces, tag_, circular = FALSE) {
        list(name = name, tag = tag_, path = path, copies = pc$copies,
             added = added, replaces = if (added) character(0) else replaces,
             circular = circular)
    }
    if (!valid_chr(bidx, head$chrs)) return(unsupported(paste("unknown chromosome in", comp)))
    # long form der(1)(1pter->1q21::3q21->3qter)
    if (!is.null(head$bands) && any(grepl("->|::", head$bands))) {
        # t(9;9)(9qter->...;9pter->...): one detailed derivative per chromosome
        if (length(head$chrs) > 1 && length(head$bands) == length(head$chrs)) {
            res <- list()
            for (i in seq_along(head$bands)) {
                p <- tryCatch(long_form_path(bidx, head$bands[i]), error = function(e) unsupported(conditionMessage(e)))
                if (inherits(p, "fp_unsupported")) return(p)
                # the derivative is named after the chromosome whose centromere it carries
                own <- unique(p$chr)
                mc <- head$chrs[i]
                for (ch in own) {
                    cp <- chr_centromere(bidx, ch)
                    if (any(p$chr == ch & pmin(p$start, p$end) <= cp & pmax(p$start, p$end) >= cp)) { mc <- ch; break }
                }
                p <- mark_neocentromere(keep_neo(mark_centromere(bidx, p, mc), p))
                res[[i]] <- entry(comp, p, head$chrs[i], tag)
            }
            return(res)
        }
        p <- tryCatch(long_form_path(bidx, paste(head$bands, collapse = ";")),
                      error = function(e) unsupported(conditionMessage(e)))
        if (inherits(p, "fp_unsupported")) return(p)
        p <- mark_neocentromere(keep_neo(mark_centromere(bidx, p, head$chrs[1]), p))
        return(list(entry(comp, p, head$chrs, tag)))
    }
    if (head$op == "rec" && length(ops) == 3 && ops[[2]]$op %in% c("dup", "del") &&
        ops[[3]]$op == "inv" && !is.null(ops[[3]]$bands)) {
        # recombinant from a pericentric inversion: rec(8)dup(8p)inv(8)(p23q22)
        a <- head$chrs[1]
        b <- split_bands(ops[[3]]$bands[1])
        arm <- substr(ops[[2]]$chrs[1], nchar(ops[[2]]$chrs[1]), nchar(ops[[2]]$chrs[1]))
        if (length(b) != 2 || !(arm %in% c("p", "q"))) return(unsupported(paste("cannot read", comp)))
        if (ops[[2]]$op == "del") arm <- if (arm == "p") "q" else "p"
        bp <- break_pos(bidx, a, b[1]); bq <- break_pos(bidx, a, b[2]); L <- chr_length(bidx, a)
        p <- if (arm == "p") rbind(piece(a, 0, bq), piece(a, bp, 0)) else rbind(piece(a, L, bp), piece(a, bq, L))
        p <- mark_centromere(bidx, p, a)
        return(list(entry(comp, p, a, tag)))
    }
    if (head$op %in% c("der", "rec")) {
        if (length(head$chrs) == 2) {
            # der(A;B)(q10;p10) whole-arm / der(A;B)dic(A;B)(..)  / der(A;B)t(A;B)..
            if (!is.null(head$bands)) {
                p <- join_centric(bidx, head$chrs, head$bands)
                if (inherits(p, "fp_unsupported")) return(p)
                p <- apply_ops(bidx, p, ops[-1], head$chrs[1], translocs)
            } else if (length(ops) > 1 && ops[[2]]$op %in% c("dic", "t") &&
                       identical(sort(ops[[2]]$chrs), sort(head$chrs)) && !is.null(ops[[2]]$bands)) {
                p <- join_centric(bidx, ops[[2]]$chrs, ops[[2]]$bands, ops[[2]]$op == "dic")
                if (inherits(p, "fp_unsupported")) return(p)
                p <- apply_ops(bidx, p, ops[-(1:2)], head$chrs[1], translocs)
            } else {
                return(unsupported(paste("der of two chromosomes without a join is not supported:", comp)))
            }
            if (inherits(p, "fp_unsupported")) return(p)
            return(list(entry(comp, p, head$chrs, tag)))
        }
        if (length(head$chrs) != 1) return(unsupported(comp))
        main <- head$chrs[1]
        p <- normal_chrom(bidx, main); attr(p, "cenpos") <- chr_centromere(bidx, main)
        if (!is.null(head$bands)) {
            # der(9)(p21) shorthand for an unspecified change at a band
            return(unsupported(paste("derivative with a band but no rearrangement:", comp)))
        }
        if (length(ops) == 1) return(unsupported(paste("derivative without rearrangements:", comp)))
        p <- apply_ops(bidx, p, ops[-1], main, translocs)
        if (inherits(p, "fp_unsupported")) return(p)
        return(list(entry(comp, p, main, tag)))
    }
    if (is.null(head$bands)) {
        key <- paste0(head$op, "(", paste(head$chrs, collapse = ";"), ")")
        if (!is.null(recall_bands(translocs, head$op, head$chrs))) head$bands <- as.character(recall_bands(translocs, head$op, head$chrs))
        else return(unsupported(paste(comp, "has no breakpoints")))
    }
    out <- switch(head$op,
        "t" = {
            n <- length(head$chrs)
            if (length(head$bands) != n) return(unsupported("band count does not match chromosomes"))
            bl <- lapply(head$bands, split_bands)
            if (any(sapply(bl, length) != 1)) return(unsupported("translocation with more than one band on a chromosome"))
            res <- list()
            for (i in seq_len(n)) {
                p <- normal_chrom(bidx, head$chrs[i]); attr(p, "cenpos") <- chr_centromere(bidx, head$chrs[i])
                donor <- if (i == 1) n else i - 1
                inc <- distal_piece(bidx, head$chrs[donor], bl[[donor]], TRUE)
                q <- replace_distal(p, head$chrs[i], break_pos(bidx, head$chrs[i], bl[[i]]), inc,
                                    substr(bl[[i]], 1, 1))
                if (is.null(q)) return(unsupported("translocation split failed"))
                res[[i]] <- entry(paste0("der(", head$chrs[i], ")", comp), q, head$chrs[i], tag)
            }
            res
        },
        "dic" = {
            if (length(head$chrs) == 1) {
                b <- split_bands(head$bands[1])
                if (length(b) != 2) return(unsupported("dic of one chromosome needs two bands"))
                return(unsupported("dic of a single chromosome is not supported"))
            }
            if (length(head$chrs) != 2) return(unsupported("dic of more than two chromosomes"))
            p <- join_centric(bidx, head$chrs, head$bands, TRUE)
            if (inherits(p, "fp_unsupported")) return(p)
            p <- apply_ops(bidx, p, ops[-1], head$chrs[1], translocs)
            if (inherits(p, "fp_unsupported")) return(p)
            list(entry(comp, p, head$chrs, tag))
        },
        "rob" = {
            p <- join_centric(bidx, head$chrs, head$bands)
            if (inherits(p, "fp_unsupported")) return(p)
            list(entry(comp, p, head$chrs, tag))
        },
        "tas" = {
            if (length(head$chrs) != 2) return(unsupported("tas of more than two chromosomes"))
            list(entry(comp, join_telomeric(bidx, head$chrs, head$bands), head$chrs, tag))
        },
        "trc" = {
            if (length(head$chrs) != 3) return(unsupported("trc needs three chromosomes"))
            b <- lapply(head$bands, split_bands)
            if (length(b[[2]]) != 2) return(unsupported("trc middle chromosome needs two bands"))
            first <- retained_arm_ending(bidx, head$chrs[1], b[[1]][1])
            iv <- c(break_pos(bidx, head$chrs[2], b[[2]][1]), break_pos(bidx, head$chrs[2], b[[2]][2]))
            mid <- piece(head$chrs[2], iv[1], iv[2])
            last <- rev_path(retained_arm_ending(bidx, head$chrs[3], b[[3]][1]))
            p <- rbind(first, mid, last); p$cen <- FALSE; p$cen[1] <- TRUE
            attr(p, "cenpos") <- chr_centromere(bidx, head$chrs[1])
            list(entry(comp, p, head$chrs, tag))
        },
        "i" = {
            p <- normal_chrom(bidx, head$chrs[1]); attr(p, "cenpos") <- chr_centromere(bidx, head$chrs[1])
            b <- split_bands(head$bands[1])
            if (length(b) != 1) return(unsupported("isochromosome needs one band"))
            if (!(b %in% c("p10", "q10"))) {
                # i(17)(q11) style: break off-centromere -> treat as isodicentric-like
                p <- isodicentric(bidx, head$chrs[1], b)
            } else {
                p <- isochromosome(bidx, p, b)
            }
            if (inherits(p, "fp_unsupported")) return(p)
            list(entry(comp, p, head$chrs[1], tag))
        },
        "ider" = {
            p <- normal_chrom(bidx, head$chrs[1]); attr(p, "cenpos") <- chr_centromere(bidx, head$chrs[1])
            p <- apply_ops(bidx, p, ops[-1], head$chrs[1], translocs)
            if (inherits(p, "fp_unsupported")) return(p)
            p <- isochromosome(bidx, p, split_bands(head$bands[1])[1])
            if (inherits(p, "fp_unsupported")) return(p)
            list(entry(comp, p, head$chrs[1], tag))
        },
        "idic" = {
            if (length(head$chrs) != 1) return(unsupported("idic of two chromosomes"))
            p <- isodicentric(bidx, head$chrs[1], head$bands[1])
            p <- apply_ops(bidx, p, ops[-1], head$chrs[1], translocs)
            if (inherits(p, "fp_unsupported")) return(p)
            list(entry(comp, p, head$chrs[1], tag))
        },
        "dicr" = ,
        "trcr" = {
            # dicentric ring: dicr(1;3)(p36.1q32;p24q26.2) keeps 1p36.1->1q32 and
            # 3p24->3q26.2 joined end to end in a circle
            if (length(head$bands) != length(head$chrs)) return(unsupported("ring needs one band pair per chromosome"))
            pcs <- lapply(seq_along(head$chrs), function(i) ring(bidx, head$chrs[i], head$bands[i]))
            if (any(vapply(pcs, inherits, logical(1), "fp_unsupported"))) return(unsupported("ring needs two bands per chromosome"))
            p <- do.call(rbind, pcs)
            p$cen <- FALSE; p$cen[which(vapply(pcs, function(x) any(x$cen), logical(1)))[1]] <- TRUE
            if (!any(p$cen)) p$cen[1] <- TRUE
            attr(p, "cenpos") <- chr_centromere(bidx, head$chrs[1])
            p <- apply_ops(bidx, p, ops[-1], head$chrs[1], translocs)
            if (inherits(p, "fp_unsupported")) return(p)
            list(entry(comp, p, head$chrs, tag, circular = TRUE))
        },
        "r" = {
            if (length(head$chrs) != 1) return(unsupported("ring of several chromosomes"))
            p <- ring(bidx, head$chrs[1], head$bands[1])
            if (inherits(p, "fp_unsupported")) return(p)
            list(entry(comp, p, head$chrs[1], tag, circular = TRUE))
        },
        "ins" = {
            if (length(head$chrs) == 1) {
                b <- split_bands(head$bands[1])
                if (length(b) != 3) return(unsupported("ins(A) needs three bands"))
                p <- normal_chrom(bidx, head$chrs[1]); attr(p, "cenpos") <- chr_centromere(bidx, head$chrs[1])
                p <- apply_ops(bidx, p, ops, head$chrs[1], translocs)
                if (inherits(p, "fp_unsupported")) return(p)
                return(list(entry(comp, p, head$chrs[1], tag)))
            }
            if (length(head$chrs) != 2 || length(head$bands) != 2) return(unsupported("ins needs two chromosomes"))
            a <- head$chrs[1]; d <- head$chrs[2]
            pa <- normal_chrom(bidx, a); attr(pa, "cenpos") <- chr_centromere(bidx, a)
            pa <- apply_insertion_recipient(bidx, pa, a, split_bands(head$bands[1])[1], d, head$bands[2])
            if (inherits(pa, "fp_unsupported")) return(pa)
            pd <- normal_chrom(bidx, d); attr(pd, "cenpos") <- chr_centromere(bidx, d)
            db <- split_bands(head$bands[2])
            pd <- apply_deletion(bidx, pd, d, if (length(db) == 1) paste0(db, db) else head$bands[2])
            if (inherits(pd, "fp_unsupported")) return(pd)
            list(entry(paste0("der(", a, ")", comp), pa, a, "#insertion_chrom::recipiant_chrom"),
                 entry(paste0("der(", d, ")", comp), pd, d, "#insertion_chrom::donor_chrom"))
        },
        "fis" = {
            c1 <- head$chrs[1]; cpos <- chr_centromere(bidx, c1)
            pp <- seg(c1, 0, cpos, "+", TRUE); attr(pp, "cenpos") <- cpos
            qq <- seg(c1, cpos, chr_length(bidx, c1), "+", TRUE); attr(qq, "cenpos") <- cpos
            list(entry(paste0(comp, "p"), pp, c1, tag), entry(paste0(comp, "q"), qq, character(0), tag))
        },
        {
            # single-chromosome operations: del, dup, trp, qdp, inv, add, hsr, fra
            if (!(head$op %in% c("del", "dup", "trp", "qdp", "inv", "add", "hsr", "fra"))) {
                return(unsupported(paste("operation", head$op, "is not supported")))
            }
            p <- normal_chrom(bidx, head$chrs[1]); attr(p, "cenpos") <- chr_centromere(bidx, head$chrs[1])
            p <- apply_ops(bidx, p, ops, head$chrs[1], translocs)
            if (inherits(p, "fp_unsupported")) return(p)
            list(entry(comp, p, head$chrs[1], tag))
        }
    )
    out
}

# --------------------------------------------------------------------------
# Whole-karyotype processing
# --------------------------------------------------------------------------

# a whole-arm derivative, der(4;5)(p10;q10)...
WHOLE_ARM <- "^der\\(([0-9XY]+);([0-9XY]+)\\)\\([pq]10;[pq]10\\).*$"

#' Do two whole-arm derivatives share out one pair of chromosomes?
#'
#' @param items fields of one clone
#' @return TRUE for der(4;5)(p10;q10)...,der(4;5)(q10;p10)...: together they
#'   hold each arm of one chromosome 4 and one chromosome 5
whole_arm_pair <- function(items) {
    w <- items[grepl(WHOLE_ARM, items)]
    if (length(w) < 2) return(FALSE)
    pair <- sub(WHOLE_ARM, "\\1;\\2", w)
    arms <- sub("^der\\([^()]*\\)\\(([pq])10;([pq])10\\).*$", "\\1\\2", w)
    any(vapply(unique(pair), function(x) sum(pair == x) == 2 && identical(arms[pair == x][1], chartr("pq", "qp", arms[pair == x][2])), logical(1)))
}

#' Translocated pieces that no derivative of the clone carries
#'
#' der(2)...t(2;12)(q21;q15),der(12)del(12)(q15): both partners are written
#' out, but 2q21->2qter is on neither.
#'
#' @param items fields of one clone
#' @param rows its gains and losses (chromosome, start, end, type)
#' @param bidx band index (make_band_index())
#' @param translocs see recall_bands()
#' @return one message per piece
unplaced_pieces <- function(items, rows, bidx, translocs = list()) {
    msg <- character(0)
    if (NROW(rows) == 0) return(msg)
    loss <- rows[as.character(rows[, 4]) == "Loss", , drop = FALSE]
    ders <- items[grepl("^der\\([0-9XY;]+\\)[a-z]", items) & !grepl("[?~]|->", items)]
    named <- strsplit(sub("^der\\(([0-9XY;]+)\\).*$", "\\1", ders), ";")
    for (k in seq_along(ders)) for (o in parse_component(ders[k])$ops[-1]) {
        if (o$op != "t" || length(named[[k]]) != 1 || sum(o$chrs == named[[k]]) != 1) next
        main <- named[[k]]
        bands <- if (is.null(o$bands)) recall_bands(translocs, "t", o$chrs) else o$bands
        band <- bands[o$chrs == main]
        if (length(bands) != length(o$chrs) || !grepl("^[pq][0-9.]+$", band) || !valid_chr(bidx, main) ||
            !all(setdiff(o$chrs, main) %in% unlist(named))) next
        pos <- tryCatch(break_pos(bidx, main, band), error = function(e) NA)
        if (is.na(pos)) next
        iv <- if (startsWith(band, "p")) c(0, pos) else c(pos, chr_length(bidx, main))
        x <- loss[as.character(loss[, 1]) == paste0("chr", main), , drop = FALSE]
        if (any(as.numeric(as.character(x[, 2])) <= iv[1] + 1 & as.numeric(as.character(x[, 3])) >= iv[2] - 1))
            msg <- c(msg, paste0(main, band, " to ", main, substr(band, 1, 1), "ter is on no derivative in this karyotype and is counted as lost"))
    }
    unique(msg)
}

#' Can the order of events of a derivative be told from the text?
#'
#' @param item one karyotype field
#' @param bidx band index (make_band_index())
#' @return a short reason when it cannot, else NA
unclear_item <- function(item, bidx) {
    if (!grepl("^[+]?(der|dic|idic|ider)\\(", item) || grepl("->|[?~]", item)) return(NA_character_)
    ops <- parse_component(item)$ops
    if (length(ops) < 2) return(NA_character_)
    if (!item_bands_valid(item, bidx)) return("a band is not in the band table")
    head <- ops[[1]]; rest <- ops[-1]
    if (length(head$chrs) > 1 && any(vapply(rest[-1], function(o) o$op == "i", logical(1))))
        return("an isochromosome after two chromosomes were joined")
    if (head$op == "idic" && !is.null(head$bands))
        for (o in rest) if (o$op == "t" && !is.null(o$bands) && any(o$chrs == head$chrs[1] & o$bands == head$bands[1]))
            return("the translocation uses the band where the two halves of the idic join")
    if (length(head$chrs) != 1 || any(vapply(rest, function(o) is.null(o$bands), logical(1)))) return(NA_character_)
    main <- head$chrs[1]
    # 22q12 and 22q13 may be the same break, read differently
    next_band <- function(a, b) {
        n <- function(x) as.numeric(sub("^[0-9XY]+[pq]([0-9]+).*$", "\\1", x))
        sub("[0-9.]+$", "", a) == sub("[0-9.]+$", "", b) && isTRUE(n(a) %/% 10 == n(b) %/% 10 && abs(n(a) - n(b)) <= 1)
    }
    # t(1;3)(q31;q13)...t(1;3)(q31;q21): one break joined to two places
    joins <- list()
    for (o in rest) if (o$op == "t" && length(o$chrs) == 2 && sum(o$chrs == main) == 1) {
        at <- paste0(main, o$bands[o$chrs == main]); to <- paste0(o$chrs[o$chrs != main], o$bands[o$chrs != main])
        if (!is.null(joins[[at]]) && joins[[at]] != to && !next_band(joins[[at]], to)) return(paste(at, "is joined to both", joins[[at]], "and", to))
        joins[[at]] <- to
    }
    # an insertion into a part that an earlier step removed
    p <- normal_chrom(bidx, main); attr(p, "cenpos") <- chr_centromere(bidx, main)
    for (o in rest) {
        if (o$op == "ins" && length(o$chrs) > 1 && o$chrs[1] == main) {
            at <- split_bands(o$bands[1])[1]
            if (is.na(locate(p, main, break_on(bidx, p, main, at)))) return(paste0(main, at, " was already removed by an earlier step"))
        }
        p <- tryCatch(apply_ops(bidx, p, list(o), main, list()), error = function(e) NULL)
        if (is.null(p) || inherits(p, "fp_unsupported")) return(NA_character_)
    }
    NA_character_
}

#' Rebuild the abnormal chromosomes of one clone.
#'
#' @param cyto_ref_table cytoband reference (same build as the rest of the run)
#' @param cyto_sample character vector of karyotype components, as produced by
#'   CytoConverter's splitting (count, sex chromosomes, abnormalities ...)
#' @param sample_id sample/clone id written to the output
#' @param translocs named list of band groups for shorthand lookups, e.g.
#'   list("t(9;22)"=c("q34","q11.2")); updated and returned
#' @param bidx band index (make_band_index()); NULL builds it from cyto_ref_table
#' @param reciprocal TRUE when two whole-arm derivatives of the same two
#'   chromosomes (der(4;5)(p10;q10),der(4;5)(q10;p10)) replace one pair between
#'   them, as the chromosome count shows
#' @return list(derivatives, junctions, notes, translocs, model)
#'   derivatives: Sample ID, Fusion_ID, Abnormality, Copies, Added, Segment,
#'                Chr, Start, End, Strand, Start_band, End_band, Type,
#'                Replaces (normal homologs this chromosome stands in for),
#'                Rebuilt (ISCN long form of the whole chromosome)
#'   junctions:   Sample ID, Fusion_ID, Abnormality, Junction, Chr_A, Pos_A,
#'                Chr_B, Pos_B, Type
#'   notes:       components that could not be rebuilt, with the reason
#'   model:       per-chromosome normal homolog changes, for copy-number checks
build_sample <- function(cyto_ref_table, cyto_sample, sample_id, translocs = list(), bidx = NULL, reciprocal = FALSE) {
    if (is.null(bidx)) bidx <- make_band_index(cyto_ref_table)
    rm(list = ls(envir = .typed_bands), envir = .typed_bands)
    derivs <- list(); juncs <- list(); notes <- list()
    replaced <- c(); whole <- c(); unknown_struct <- FALSE
    fid <- 0
    pair_seen <- character(0)
    comps <- cyto_sample[-1]
    # table of the clone's rearrangements, so that one written without
    # breakpoints is found wherever they are given
    translocs <- remember_bands(comps, lapply(translocs, as.character))
    sides <- list()   # t(1;1): homologs already described
    for (comp in comps) {
        comp <- gsub("\\s|\\]", "", comp)
        if (comp == "" || !grepl("\\(", comp)) {
            # whole-chromosome gains/losses: +8, -7, +8X2
            m <- regmatches(comp, regexec("^([+-])([0-9]+|X|Y)(X([0-9]+))?c?$", comp))[[1]]
            if (length(m) > 0) {
                k <- if (m[5] != "") as.numeric(m[5]) else 1
                whole <- c(whole, stats::setNames(rep(if (m[2] == "+") 1 else -1, k), rep(m[3], k)))
            } else if (grepl("mar|^[+-]?[0-9]*r$|dmin", comp)) {
                unknown_struct <- TRUE
            }
            next
        }
        # remember explicit translocations for later shorthand references
        pc <- parse_component(comp)
        for (o in pc$ops) {
            if (!is.null(o$bands) && o$op %in% c("t", "ins", "dic")) {
                translocs[[paste0(o$op, "(", paste(o$chrs, collapse = ";"), ")")]] <- o$bands
            }
        }
        # der(1)t(1;1)(p31;q32),der(1)t(1;1): the second der(1) is the other homolog
        if (length(pc$ops) > 1 && pc$ops[[1]]$op == "der") for (o in pc$ops[-1]) {
            if (o$op != "t" || length(o$chrs) != 2 || o$chrs[1] != o$chrs[2] || !identical(o$chrs[1], pc$ops[[1]]$chrs)) next
            key <- paste0("t(", paste(o$chrs, collapse = ";"), ")")
            side <- if (is.null(o$bands) && identical(sides[[key]], 1)) 2 else 1
            sides[[key]] <- side
            if (!is.null(translocs[[key]])) attr(translocs[[key]], "side") <- side
        }
        res <- tryCatch(build_component(bidx, comp, translocs),
                        error = function(e) unsupported(conditionMessage(e)))
        if (inherits(res, "fp_unsupported")) {
            notes[[length(notes) + 1]] <- c(sample_id, comp, res$msg)
            unknown_struct <- TRUE
            next
        }
        for (d in res) {
            fid <- fid + 1
            p <- d$path
            if (reciprocal && grepl(WHOLE_ARM, comp)) {
                pair <- sub(WHOLE_ARM, "\\1;\\2", comp)
                if (pair %in% pair_seen) d$replaces <- character(0) else pair_seen <- c(pair_seen, pair)
            }
            if (nrow(p) == 0) {
                # everything but the centromere was deleted (dic(20;20)(p11;p11)
                # with both q arms deleted): keep a zero-length centromere
                mc <- c(d$replaces, sub("^[a-z]+\\(([0-9XY]+).*$", "\\1", d$name))[1]
                if (!is.null(bidx[[mc]])) { cp <- chr_centromere(bidx, mc); p <- seg(mc, cp, cp, "+", TRUE) }
            }
            label <- paste0("fus_", fid)
            if (length(d$replaces) > 0) replaced <- c(replaced, rep(d$replaces, d$copies))
            derivs[[length(derivs) + 1]] <- data.frame(
                "Sample ID" = sample_id, Fusion_ID = label, Abnormality = d$name,
                Copies = d$copies, Added = d$added, Segment = seq_len(nrow(p)),
                Chr = ifelse(p$chr == "?", "?", paste0("chr", p$chr)),
                Start = p$start, End = p$end, Strand = p$strand,
                Start_band = mapply(function(c, s, e, st) if (st == "+") band_at(bidx, c, s, "start") else band_at(bidx, c, e, "end"), p$chr, p$start, p$end, p$strand),
                End_band = mapply(function(c, s, e, st) if (st == "+") band_at(bidx, c, e, "end") else band_at(bidx, c, s, "start"), p$chr, p$start, p$end, p$strand),
                Type = paste0(d$tag, "|chrom_", fid),
                Replaces = paste(d$replaces, collapse = ";"),
                Rebuilt = paste0(long_form(bidx, p), if (isTRUE(d$circular)) " (ring: ends joined)" else "",
                                 if (!is.null(attr(p, "neo"))) paste0(" (neocentromere at ", attr(p, "neo")$chr,
                                     break_band(bidx, attr(p, "neo")$chr, attr(p, "neo")$pos), ")") else ""),
                # new centromere (neo in the detailed system): chr:position on its segment
                Neocentromere = if (is.null(attr(p, "neo"))) rep("", nrow(p)) else
                    ifelse(seq_len(nrow(p)) == min(attr(p, "neo")$row, nrow(p)),
                           paste0("chr", attr(p, "neo")$chr, ":", attr(p, "neo")$pos), ""),
                # TRUE on the segment that carries the active centromere
                Centromere = as.logical(p$cen),
                check.names = FALSE, stringsAsFactors = FALSE
            )
            j <- path_junctions(p)
            if (isTRUE(d$circular) && nrow(p) > 0) {
                # the ring closes: the end of the last segment joins the first
                a <- p[nrow(p), ]; b <- p[1, ]
                j <- rbind(j, data.frame(
                    After_segment = nrow(p),
                    Chr_A = a$chr, Pos_A = if (a$strand == "+") a$end else a$start, Strand_A = a$strand,
                    Chr_B = b$chr, Pos_B = if (b$strand == "+") b$start else b$end, Strand_B = b$strand,
                    stringsAsFactors = FALSE
                ))
            }
            if (nrow(j) > 0) {
                jb <- mapply(function(ca, pa, cb, pb) {
                    paste0(ifelse(ca == "?", "?", paste0(ca, break_band(bidx, ca, pa))), "::",
                           ifelse(cb == "?", "?", paste0(cb, break_band(bidx, cb, pb))))
                }, j$Chr_A, j$Pos_A, j$Chr_B, j$Pos_B)
                juncs[[length(juncs) + 1]] <- data.frame(
                    "Sample ID" = sample_id, Fusion_ID = label, Abnormality = d$name,
                    Junction = jb,
                    Chr_A = ifelse(j$Chr_A == "?", "?", paste0("chr", j$Chr_A)), Pos_A = j$Pos_A,
                    Chr_B = ifelse(j$Chr_B == "?", "?", paste0("chr", j$Chr_B)), Pos_B = j$Pos_B,
                    Type = paste0(d$tag, "|chrom_", fid),
                    check.names = FALSE, stringsAsFactors = FALSE
                )
            }
        }
    }
    bind <- function(l, cols) if (length(l) == 0) {
        m <- as.data.frame(matrix(nrow = 0, ncol = length(cols))); colnames(m) <- cols; m
    } else do.call(rbind, l)
    dcols <- c("Sample ID", "Fusion_ID", "Abnormality", "Copies", "Added", "Segment", "Chr",
               "Start", "End", "Strand", "Start_band", "End_band", "Type", "Replaces", "Rebuilt", "Neocentromere",
               "Centromere")
    jcols <- c("Sample ID", "Fusion_ID", "Abnormality", "Junction", "Chr_A", "Pos_A",
               "Chr_B", "Pos_B", "Type")
    notes_df <- if (length(notes) == 0) {
        data.frame("Sample ID" = character(0), Abnormality = character(0), Note = character(0), check.names = FALSE)
    } else {
        n <- do.call(rbind, notes); colnames(n) <- c("Sample ID", "Abnormality", "Note"); as.data.frame(n, stringsAsFactors = FALSE)
    }
    list(
        derivatives = bind(derivs, dcols),
        junctions = bind(juncs, jcols),
        notes = notes_df,
        translocs = translocs,
        model = list(replaced = replaced, whole = whole, unknown = unknown_struct)
    )
}

#' Fusion table in the classic 5-column format (Sample ID, Chr, Start, End, Type)
#' built from the derivative paths. One row per segment of each abnormal
#' chromosome; Type keeps the "#tag|chrom_N" layout used by the fusion plots.
#' Rows of added copies (+der, X2) are listed once per derivative: the copy
#' count lives in the derivative table, so no segment is listed twice unless it
#' is present twice on the chromosome itself (dup, i(), idic ...).
#'
#' @param derivatives Derivative_table (build_sample()$derivatives of every sample)
#' @return data frame (Sample ID, Chr, Start, End, Type), unknown ("?") segments dropped
as_fusion_table <- function(derivatives) {
    d <- derivatives[derivatives$Chr != "?", , drop = FALSE]
    out <- data.frame(
        "Sample ID" = d[["Sample ID"]], Chr = d$Chr,
        Start = as.integer(d$Start), End = as.integer(d$End), Type = d$Type,
        check.names = FALSE, stringsAsFactors = FALSE
    )
    out
}

#' Gain/loss rows for one abnormality from its rebuilt derivative(s)
#'
#' Used when the gain/loss engine cannot parse a field that the fusion-path
#' model did rebuild (same-chromosome translocations such as t(1;1),
#' der(21;21), rings ...). Each derivative adds one copy of every segment it
#' carries (times its copy number); each homolog it stands in for (Replaces,
#' not for added +der copies) removes one whole chromosome. The net copy
#' change along each chromosome becomes Gain/Loss rows, one row per copy,
#' in the Final_table layout (Chr, Start, End, Type).
#' @param derivatives rows of build_sample()$derivatives for one sample
#' @param item the karyotype field, e.g. "der(1)t(1;1)(p31;q32)"
#' @param bidx band index (make_band_index)
#' @return matrix with columns Chr, Start, End, Type, or NULL if the item was
#'   not rebuilt
gainloss_from_derivatives <- function(derivatives, item, bidx) {
    if (is.null(derivatives) || nrow(derivatives) == 0) return(NULL)
    key <- function(x) sub("[xX][0-9]+$", "", sub("^[+]+", "", gsub("\\s", "", x)))
    # item may be several fields: their changes are netted together (a
    # translocation written as two detailed-system der()s is balanced)
    same <- rep(FALSE, nrow(derivatives))
    for (it in item) {
        s1 <- gsub("\\s", "", derivatives$Abnormality) == gsub("\\s", "", it)
        if (!any(s1)) s1 <- key(derivatives$Abnormality) == key(it) &
            startsWith(gsub("\\s", "", derivatives$Abnormality), "+") == startsWith(gsub("\\s", "", it), "+")
        if (!any(s1)) return(NULL)
        same <- same | s1
    }
    d <- derivatives[same, , drop = FALSE]
    if (nrow(d) == 0 || any(d$Chr == "?")) return(NULL)
    ev <- list()   # per chromosome: data.frame(pos, delta)
    add_ev <- function(chr, s, e, delta) {
        ev[[chr]] <<- rbind(ev[[chr]], data.frame(pos = c(s, e), delta = c(delta, -delta)))
    }
    for (f in unique(d$Fusion_ID)) {
        x <- d[d$Fusion_ID == f, , drop = FALSE]
        cp <- max(1, as.numeric(x$Copies[1]))
        for (k in seq_len(nrow(x))) add_ev(sub("^chr", "", x$Chr[k]), as.numeric(x$Start[k]), as.numeric(x$End[k]), cp)
        if (!isTRUE(as.logical(x$Added[1]))) {
            r <- strsplit(as.character(x$Replaces[1]), ";")[[1]]
            for (ch in r[r != "" & !is.na(r)]) if (!is.null(bidx[[ch]])) add_ev(ch, 0, chr_length(bidx, ch), -cp)
        }
    }
    out <- list()
    for (ch in names(ev)) {
        e <- ev[[ch]]
        e <- stats::aggregate(delta ~ pos, data = e, FUN = sum)
        e <- e[order(e$pos), ]
        level <- cumsum(e$delta)
        for (k in seq_len(nrow(e) - 1)) {
            if (level[k] == 0 || e$pos[k + 1] <= e$pos[k]) next
            out[[length(out) + 1]] <- data.frame(Chr = paste0("chr", ch), Start = e$pos[k], End = e$pos[k + 1],
                                                 Type = if (level[k] > 0) "Gain" else "Loss", n = abs(level[k]),
                                                 stringsAsFactors = FALSE)
        }
    }
    if (length(out) == 0) return(matrix(character(0), ncol = 4, dimnames = list(NULL, c("Chr", "Start", "End", "Type"))))
    o <- do.call(rbind, out)
    # merge touching intervals with the same change
    m <- o[1, , drop = FALSE]
    for (k in seq_len(nrow(o))[-1]) {
        last <- nrow(m)
        if (o$Chr[k] == m$Chr[last] && o$Type[k] == m$Type[last] && o$n[k] == m$n[last] && o$Start[k] == m$End[last]) {
            m$End[last] <- o$End[k]
        } else m <- rbind(m, o[k, ])
    }
    m <- m[rep(seq_len(nrow(m)), m$n), c("Chr", "Start", "End", "Type")]
    as.matrix(data.frame(Chr = m$Chr, Start = as.character(as.integer(m$Start)), End = as.character(as.integer(m$End)),
                         Type = m$Type, stringsAsFactors = FALSE))
}

#' TRUE when every band named in a karyotype field exists on its chromosome
#' (a band finer than the table, e.g. q11.221, counts when its main band
#' exists). Used to keep the derivative fallback away from fields whose
#' bands the band table does not have (e.g. 6p13), where any position would
#' be a guess.
#'
#' @param item one karyotype field
#' @param bidx band index (make_band_index())
#' @return TRUE or FALSE
item_bands_valid <- function(item, bidx) {
    ops <- regmatches(item, gregexpr("[a-z]+\\([^()]*\\)(\\([^()]*\\))?", item))[[1]]
    ok_band <- function(ch, b) {
        if (b %in% c("pter", "qter", "cen", "p10", "q10")) return(TRUE)
        names <- bidx[[ch]]$band
        if (is.null(names)) return(FALSE)
        hit <- function(b) any(names == b | (startsWith(names, b) &
                               substr(names, nchar(b) + 1, nchar(b) + 1) %in% c(".", as.character(0:9))))
        hit(b) || (grepl("\\.", b) && hit(sub("\\..*$", "", b)))
    }
    for (o in ops) {
        m <- regmatches(o, regexec("^[a-z]+\\(([^()]*)\\)(?:\\(([^()]*)\\))?$", o, perl = TRUE))[[1]]
        chrs <- strsplit(m[2], ";")[[1]]
        if (length(m) < 3 || m[3] == "") next
        parts <- strsplit(m[3], ";")[[1]]
        for (k in seq_along(parts)) {
            ch <- if (length(chrs) == length(parts)) chrs[k] else chrs[1]
            toks <- regmatches(parts[k], gregexpr("pter|qter|cen|[pq][0-9]+(\\.[0-9]+)?", parts[k]))[[1]]
            for (t in toks) if (!ok_band(ch, t)) return(FALSE)
        }
    }
    TRUE
}

#' New chromosome breakpoints: one row for each end of each junction of a
#' rebuilt chromosome (where two pieces of reference sequence are joined), and
#' one for each new chromosome end that is not a reference telomere (a
#' terminal deletion or the outer end of a piece that ends at a break).
#' @param derivatives Derivative_table (build_sample()$derivatives, all samples)
#' @param junctions Fusion_junctions (build_sample()$junctions, all samples)
#' @param bidx band index (make_band_index)
#' @return data.frame: Sample ID, Fusion_ID, Abnormality, Kind (junction or
#'   terminal break), Chr, Position, Band, Partner (the band joined to it, for
#'   junctions), Junction, Copies, Added, Type, Rebuilt
breakpoint_table <- function(derivatives, junctions, bidx) {
    cols <- c("Sample ID", "Fusion_ID", "Abnormality", "Kind", "Chr", "Position", "Band", "Partner",
              "Junction", "Copies", "Added", "Type", "Rebuilt")
    empty <- as.data.frame(matrix(character(0), nrow = 0, ncol = length(cols)), stringsAsFactors = FALSE)
    colnames(empty) <- cols
    if (is.null(derivatives) || nrow(derivatives) == 0) return(empty)
    d <- as.data.frame(derivatives, stringsAsFactors = FALSE, check.names = FALSE)
    key <- paste(d[["Sample ID"]], d$Fusion_ID)
    info <- d[!duplicated(key), c("Sample ID", "Fusion_ID", "Abnormality", "Copies", "Added", "Type", "Rebuilt")]
    rownames(info) <- paste(info[["Sample ID"]], info$Fusion_ID)
    # rows are collected as plain vectors and made into one table at the end
    # (a one-row table per breakpoint, and a row-name search per lookup, made
    # this slow on large cohorts)
    info_keys <- rownames(info)
    r_k <- integer(0); r_kind <- character(0); r_chr <- character(0); r_pos <- numeric(0)
    r_band <- character(0); r_partner <- character(0); r_junction <- character(0)
    n_rows <- 0L
    info_row <- function(k) {
        i <- match(k, info_keys)
        if (is.na(i)) i <- pmatch(k, info_keys, duplicates.ok = TRUE)
        i
    }
    add <- function(k, kind, chr, pos, band, partner, junction) {
        n_rows <<- n_rows + 1L
        r_k[n_rows] <<- info_row(k); r_kind[n_rows] <<- kind; r_chr[n_rows] <<- chr
        r_pos[n_rows] <<- pos; r_band[n_rows] <<- band; r_partner[n_rows] <<- partner
        r_junction[n_rows] <<- junction
    }
    if (!is.null(junctions) && nrow(junctions) > 0) {
        j <- as.data.frame(junctions, stringsAsFactors = FALSE, check.names = FALSE)
        j_id <- j[["Sample ID"]]; j_fid <- j$Fusion_ID; j_junc <- j$Junction
        j_ca <- j$Chr_A; j_pa <- j$Pos_A; j_cb <- j$Chr_B; j_pb <- j$Pos_B
        for (r in seq_len(nrow(j))) {
            k <- paste(j_id[r], j_fid[r])
            ab <- strsplit(j_junc[r], "::", fixed = TRUE)[[1]]
            if (length(ab) != 2) ab <- c("?", "?")
            add(k, "junction", j_ca[r], as.numeric(j_pa[r]), ab[1], ab[2], j_junc[r])
            add(k, "junction", j_cb[r], as.numeric(j_pb[r]), ab[2], ab[1], j_junc[r])
        }
    }
    # outer ends of each rebuilt chromosome that are breaks, not telomeres
    d_chr <- d$Chr; d_strand <- d$Strand; d_start <- d$Start; d_end <- d$End
    d_rebuilt <- d$Rebuilt; d_seg <- as.numeric(d$Segment)
    by_key <- split(seq_len(nrow(d)), factor(key, levels = unique(key)))
    for (k in names(by_key)) {
        rws <- by_key[[k]]
        rws <- rws[order(d_seg[rws])]
        if (grepl("ring", d_rebuilt[rws[1]])) next
        ends <- list(list(s = rws[1], first = TRUE), list(s = rws[length(rws)], first = FALSE))
        for (e in ends) {
            s <- e$s
            if (d_chr[s] == "?") next
            ch <- sub("^chr", "", d_chr[s])
            if (is.null(bidx[[ch]])) next
            pos <- if (e$first == (d_strand[s] == "+")) as.numeric(d_start[s]) else as.numeric(d_end[s])
            if (pos <= 0 || pos >= chr_length(bidx, ch)) next
            if (as.numeric(d_end[s]) <= as.numeric(d_start[s])) next
            add(k, "terminal break", d_chr[s], pos, paste0(ch, break_band(bidx, ch, pos)), "", "")
        }
    }
    if (n_rows == 0) return(empty)
    out <- data.frame(
        "Sample ID" = info[["Sample ID"]][r_k], Fusion_ID = info$Fusion_ID[r_k], Abnormality = info$Abnormality[r_k],
        Kind = r_kind, Chr = r_chr, Position = r_pos, Band = r_band, Partner = r_partner, Junction = r_junction,
        Copies = info$Copies[r_k], Added = info$Added[r_k], Type = sub("\\|chrom_.*$", "", info$Type[r_k]),
        Rebuilt = info$Rebuilt[r_k],
        check.names = FALSE, stringsAsFactors = FALSE)
    rownames(out) <- NULL
    out
}

#' Altered parts of the rebuilt chromosomes
#'
#' Splits every rebuilt chromosome into parts and says, for each part, how it
#' differs from the normal chromosome it is built on (the main chromosome: the
#' one whose centromere it carries). A part is
#' \itemize{
#'   \item \code{original}: material of the main chromosome, once and in its
#'     usual orientation;
#'   \item \code{translocated_balanced}, \code{translocated_unbalanced}:
#'     material of another chromosome brought in by a translocation (event=t
#'     in the chromosome's Tags), split by its balance tag;
#'   \item \code{foreign}: other material of another chromosome (the piece
#'     inserted by ins, the partner of a dicentric ..., or a translocation
#'     whose balance is not known);
#'   \item \code{unknown}: unidentified material (add, ?, hsr);
#'   \item \code{inverted}: main-chromosome material in the opposite orientation
#'     to the rest of it (inv; the orientation of the first main-chromosome
#'     segment along the derivative is taken as the usual one);
#'   \item \code{duplicated}, \code{triplicated}, \code{quadruplicated},
#'     \code{amplified}: main-chromosome material present 2, 3, 4 or more times
#'     on the chromosome (dup, trp, qdp, i(), idic ...). Only the repeated
#'     region is marked, every copy of it, not the whole chromosome;
#'   \item \code{deleted}: stretches of the main chromosome missing from the
#'     rebuilt chromosome (Segment NA, Strand empty, 0 copies; needs
#'     \code{bidx} for the chromosome length). Not for balanced
#'     rearrangements (balance=balanced in Tags), whose material moved to the
#'     partner chromosome and is not lost.
#' }
#' and belongs to a part_group: original, translocated (translocated material,
#' never tagged foreign), inserted (foreign and unknown material), rearranged
#' (inverted), multiplied or deleted. A segment is split where the number of
#' copies changes, so a part never mixes two kinds.
#'
#' @param derivatives Derivative_table (with its Centromere column; with its
#'   Tags column, translocated material is told apart from other foreign
#'   material)
#' @param bidx band index (make_band_index()), for the band names; NULL leaves
#'   them empty
#' @return data frame, one row per part, in segment order: Sample ID,
#'   Fusion_ID, Abnormality, Segment, Chr, Start, End, Strand, Start_band,
#'   End_band, Main_chr, Part, Part_group, Copies_on_chromosome, Type
alteration_parts <- function(derivatives, bidx = NULL) {
    cols <- c("Sample ID", "Fusion_ID", "Abnormality", "Segment", "Chr", "Start", "End", "Strand",
              "Start_band", "End_band", "Main_chr", "Part", "Part_group", "Copies_on_chromosome", "Type")
    empty <- as.data.frame(matrix(character(0), nrow = 0, ncol = length(cols)), stringsAsFactors = FALSE)
    colnames(empty) <- cols
    if (is.null(derivatives) || NROW(derivatives) == 0) return(empty)
    d <- as.data.frame(derivatives, stringsAsFactors = FALSE, check.names = FALSE)
    d$Start <- as.numeric(d$Start); d$End <- as.numeric(d$End)
    cen <- if ("Centromere" %in% colnames(d)) as.logical(d$Centromere) else rep(NA, nrow(d))
    group_of <- c(original = "original", translocated_balanced = "translocated", translocated_unbalanced = "translocated",
                  foreign = "inserted", unknown = "inserted", inverted = "rearranged",
                  duplicated = "multiplied", triplicated = "multiplied", quadruplicated = "multiplied",
                  amplified = "multiplied", deleted = "deleted")
    multi <- function(n) ifelse(n >= 5, "amplified", c("original", "duplicated", "triplicated", "quadruplicated")[pmin(n, 4)])
    key <- paste(d[["Sample ID"]], d$Fusion_ID, sep = "\r")
    out <- vector("list", length(unique(key))); oi <- 0L
    for (k in unique(key)) {
        w <- which(key == k)
        x <- d[w, , drop = FALSE]; xc <- cen[w]
        x <- x[order(as.numeric(x$Segment)), , drop = FALSE]; xc <- xc[order(as.numeric(d$Segment[w]))]
        known <- x$Chr != "?"
        main <- if (any(xc %in% TRUE & known)) x$Chr[which(xc %in% TRUE & known)[1]] else {
            r <- strsplit(as.character(x$Replaces[1]), ";")[[1]]
            r <- r[nzchar(r)]
            if (length(r) && paste0("chr", r[1]) %in% x$Chr) paste0("chr", r[1])
            else if (any(known)) x$Chr[which(known)[1]] else "?"
        }
        is_main <- x$Chr == main & known
        # foreign material of a translocation is named by its balance
        foreign_part <- "foreign"
        tg <- if ("Tags" %in% colnames(x)) paste0(";", as.character(x$Tags[1]), ";") else ";"
        if ("Tags" %in% colnames(x)) {
            if (grepl(";event=t;", tg, fixed = TRUE)) {
                if (grepl(";balance=balanced;", tg, fixed = TRUE)) foreign_part <- "translocated_balanced"
                else if (grepl(";balance=unbalanced;", tg, fixed = TRUE)) foreign_part <- "translocated_unbalanced"
            }
        }
        ref_strand <- if (any(is_main)) x$Strand[which(is_main)[1]] else "+"
        # copies of each stretch of the main chromosome on this chromosome
        brk <- sort(unique(c(x$Start[is_main], x$End[is_main])))
        rows <- list()
        for (i in seq_len(nrow(x))) {
            s <- x[i, ]
            if (!known[i] || !is_main[i]) {
                part <- if (!known[i]) "unknown" else foreign_part
                rows[[length(rows) + 1]] <- list(i = i, start = s$Start, end = s$End, part = part, n = 1)
                next
            }
            cut <- c(s$Start, brk[brk > s$Start & brk < s$End], s$End)
            if (length(cut) < 2 || s$End <= s$Start) cut <- c(s$Start, s$End)
            pieces <- NULL
            for (j in seq_len(length(cut) - 1)) {
                a <- cut[j]; b <- cut[j + 1]
                mid <- (a + b) / 2
                n <- if (b > a) sum(is_main & x$Start <= mid & x$End >= mid) else 1
                part <- if (n >= 2) multi(n) else if (s$Strand != ref_strand) "inverted" else "original"
                if (!is.null(pieces) && pieces$part[nrow(pieces)] == part && pieces$n[nrow(pieces)] == n) {
                    pieces$end[nrow(pieces)] <- b
                } else pieces <- rbind(pieces, data.frame(start = a, end = b, part = part, n = n, stringsAsFactors = FALSE))
            }
            # along the derivative: a "-" segment runs from its end to its start
            if (s$Strand == "-") pieces <- pieces[rev(seq_len(nrow(pieces))), , drop = FALSE]
            for (j in seq_len(nrow(pieces)))
                rows[[length(rows) + 1]] <- list(i = i, start = pieces$start[j], end = pieces$end[j],
                                                 part = pieces$part[j], n = pieces$n[j])
        }
        ii <- vapply(rows, `[[`, integer(1), "i")
        st <- vapply(rows, `[[`, numeric(1), "start"); en <- vapply(rows, `[[`, numeric(1), "end")
        pt <- vapply(rows, `[[`, character(1), "part"); nn <- vapply(rows, `[[`, numeric(1), "n")
        ch <- x$Chr[ii]; sd <- x$Strand[ii]
        band <- function(c, pos, side) {
            if (is.null(bidx)) return("")
            cc <- sub("^chr", "", c)
            if (c == "?" || is.null(bidx[[cc]])) return("?")
            band_at(bidx, cc, pos, side)
        }
        sb <- mapply(function(c, a, b, str) if (str == "+") band(c, a, "start") else band(c, b, "end"), ch, st, en, sd)
        eb <- mapply(function(c, a, b, str) if (str == "+") band(c, b, "end") else band(c, a, "start"), ch, st, en, sd)
        oi <- oi + 1L
        out[[oi]] <- data.frame(
            "Sample ID" = x[["Sample ID"]][ii], Fusion_ID = x$Fusion_ID[ii], Abnormality = x$Abnormality[ii],
            Segment = x$Segment[ii], Chr = ch, Start = st, End = en, Strand = sd,
            Start_band = unname(sb), End_band = unname(eb), Main_chr = main,
            Part = pt, Part_group = unname(group_of[pt]), Copies_on_chromosome = nn, Type = x$Type[ii],
            check.names = FALSE, stringsAsFactors = FALSE)
        # deleted material: stretches of the main chromosome missing from this
        # chromosome (not for balanced rearrangements, where the material moved
        # to the partner chromosome and is not lost)
        mc <- sub("^chr", "", main)
        if (!is.null(bidx) && main != "?" && !is.null(bidx[[mc]]) && !grepl(";balance=balanced;", tg, fixed = TRUE)) {
            len <- chr_length(bidx, mc)
            iv <- x[is_main, c("Start", "End"), drop = FALSE]
            iv <- iv[order(iv$Start), , drop = FALSE]
            gaps <- NULL; at <- 0
            for (r in seq_len(nrow(iv))) {
                if (iv$Start[r] - at > 1000) gaps <- rbind(gaps, c(at, iv$Start[r]))
                at <- max(at, iv$End[r])
            }
            if (len - at > 1000) gaps <- rbind(gaps, c(at, len))
            if (!is.null(gaps)) {
                out[[oi]] <- rbind(out[[oi]], data.frame(
                    "Sample ID" = x[["Sample ID"]][1], Fusion_ID = x$Fusion_ID[1], Abnormality = x$Abnormality[1],
                    Segment = NA, Chr = main, Start = gaps[, 1], End = gaps[, 2], Strand = "",
                    Start_band = vapply(gaps[, 1], function(a) band(main, a, "start"), ""),
                    End_band = vapply(gaps[, 2], function(b) band(main, b, "end"), ""), Main_chr = main,
                    Part = "deleted", Part_group = "deleted", Copies_on_chromosome = 0, Type = x$Type[1],
                    check.names = FALSE, stringsAsFactors = FALSE))
            }
        }
    }
    do.call(rbind, out)
}
