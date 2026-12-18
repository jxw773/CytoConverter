#' Mixed-method and microarray-format module for CytoConverter
#'
#' @description
#' ISCN 2024 (Sections 4.6, 4.7, Chapters 7-11) lets one result string hold
#' several techniques: the banded karyotype first, then each further
#' technique after a period, e.g.
#' \code{46,XX,del(5)(q13q33)[20].ish del(5)(q13q33)(EGR1-)[10].arr[GRCh38] 5q23.1q33.1(119,000,000_150,000,000)x1}.
#'
#' This module
#' \itemize{
#'   \item splits such strings into their technique parts (split_methods),
#'   \item turns abnormality-only "segments" (no chromosome count, e.g.
#'         \code{del(5)(q13q33)} or the banded part of a metaphase ish) into a
#'         runnable karyotype (segment_karyotype, ish_segments),
#'   \item parses microarray-format results (arr, sseq, rsa, and the
#'         copy-number form of ogm and seq) into gain/loss rows with the same
#'         columns as CytoConverter's Result table (parse_array).
#' }
#'
#' Copy number is compared with the normal for the chromosome: 2 for
#' autosomes, and for X and Y the sex given (XX: X=2, Y=0; XY: X=1, Y=1).
#' Each copy away from normal is one row, as the karyotype engine does
#' (48,XX,+8,+8 gives two chr8 Gain rows; x0 on an autosome gives two Loss
#' rows). Copy-neutral results (hmz/LOH, methylation, inversions) give no
#' row and are listed as notes.

TECH_RE <- "^(nuc ish|ish|arr|sseq|rsa-ms|rsa|ogm|seq|cht)\\b"

#' Split a result string into technique parts
#'
#' @param s one result string
#' @return list(karyotype = "", parts = data.frame(method, text)) where
#'   method is one of karyotype, ish, nuc ish, arr, sseq, rsa, rsa-ms, ogm, seq
split_methods <- function(s) {
    s <- trimws(gsub("\\s+", " ", as.character(s)))
    # technique boundaries: ".ish", ". nuc ish", ".arr[GRCh38]" ...
    pieces <- unlist(strsplit(s, "\\.\\s*(?=(nuc ish|ish|arr|sseq|rsa-ms|rsa|ogm|seq)(\\b|\\[))", perl = TRUE))
    pieces <- trimws(pieces[nchar(trimws(pieces)) > 0])
    method <- vapply(pieces, function(p) {
        m <- regmatches(p, regexpr(TECH_RE, p, perl = TRUE))
        if (length(m) == 0) "karyotype" else m
    }, character(1), USE.NAMES = FALSE)
    list(karyotype = paste(pieces[method == "karyotype"], collapse = ","),
         parts = data.frame(method = method, text = pieces, stringsAsFactors = FALSE))
}

#' Does a result string hold another technique?
#'
#' @param s one result string
#' @return TRUE when s has a part other than the banded karyotype (ish, nuc
#'   ish, arr, sseq, rsa, rsa-ms, ogm, seq)
is_mixed <- function(s) {
    p <- split_methods(s)$parts
    any(p$method != "karyotype")
}

#' Is a karyotype-format string a segment?
#'
#' @param s one karyotype-format string
#' @return TRUE when s has no chromosome count but starts with an abnormality
#'   or a numerical change (\code{del(5)(q13q33)}, \code{+8})
is_segment <- function(s) {
    s <- trimws(s)
    nchar(s) > 0 && !grepl("^(mos |chi )?\\d{1,3}(~\\d{1,3})?(<[0-9n]+>)?(,|$|\\[)", s) &&
        grepl("^[+-]?\\??(add|del|der|dic|dup|fis|fra|hsr|i|idic|ider|ins|inv|mar|neo|psu|qdp|r|rec|rob|t|tas|trc|trp)\\(|^[+-]\\d|^[+-][XY]", s)
}

#' Make a runnable karyotype from abnormality-only segments
#'
#' Prefixes a normal 46-chromosome complement so the karyotype engine accepts
#' the string. The count is only nominal: gains and losses come from the
#' abnormalities themselves.
#'
#' @param s abnormalities, comma-separated (\code{t(9;22)(q34;q11.2),del(7)(q22)})
#' @param sex sex chromosomes of the nominal complement, e.g. "XX" or "XY"
#' @return a karyotype string, "46,<sex>,<s>"
segment_karyotype <- function(s, sex = "XX") {
    paste0("46,", sex, ",", sub("^,", "", trimws(s)))
}

#' Banded abnormalities from a metaphase ish result, as karyotype segments
#'
#' \code{ish del(22)(q11.2q11.2)(HIRA-)} gives \code{del(22)(q11.2q11.2)}.
#' Items whose second parentheses hold probes rather than bands
#' (\verb{der(4)(3'KMT2A+)}) and enumeration items (\code{22(HIRA)x2}) are
#' left for the FISH decoder.
#'
#' @param s one ish result ("ish ...", with or without a cell count)
#' @return comma-separated karyotype segment, "" when there is none
ish_segments <- function(s) {
    s <- sub("^ish\\s*", "", trimws(s))
    s <- sub("\\[[^]]*\\]\\s*$", "", s)
    items <- split_top(s, ",")
    out <- character(0)
    for (it in items) {
        m <- regmatches(it, regexec("^(\\+?[a-z]+(?: [a-z]+)?\\([^()]*\\))(\\([^()]*\\))", it, perl = TRUE))[[1]]
        if (length(m) == 0) next
        bands <- gsub("[()]", "", m[3])
        if (grepl("^[pq;0-9.?~ -]+$", bands) && grepl("[pq]", bands)) out <- c(out, paste0(m[2], m[3]))
    }
    out
}

#' Split a string at a separator outside () and []
#'
#' @param s one string
#' @param sep one-character separator
#' @return the trimmed, non-empty pieces
#' @noRd
split_top <- function(s, sep = ",") {
    ch <- strsplit(s, "")[[1]]
    depth <- 0; cur <- ""; out <- character(0)
    for (c in ch) {
        if (c %in% c("(", "[")) depth <- depth + 1
        if (c %in% c(")", "]")) depth <- depth - 1
        if (c == sep && depth == 0) { out <- c(out, cur); cur <- "" } else cur <- paste0(cur, c)
    }
    out <- c(out, cur)
    trimws(out[nchar(trimws(out)) > 0])
}

# cytoband helpers -----------------------------------------------------------

#' Band table of a build
#'
#' @param build build name, cytoband file (see cytoband_file()), or NULL for GRCh38
#' @return data frame with columns chr, start, end, band (numeric start and end)
band_table <- function(build = "GRCh38") {
    f <- if (is.null(build)) "Builds/cytoBand_GRCh38.txt" else if (file.exists(build)) build else file.path("Builds", paste0("cytoBand_", build, ".txt"))
    b <- utils::read.delim(f, header = FALSE, stringsAsFactors = FALSE)[, 1:4]
    colnames(b) <- c("chr", "start", "end", "band")
    b$start <- as.numeric(b$start); b$end <- as.numeric(b$end)
    b
}

#' Coordinates of a band on a chromosome
#'
#' @param bt band table (band_table())
#' @param chr chromosome, e.g. "chr7"
#' @param band band name ("p36.33", "q2", "p"), "pter", "qter", "cen",
#'   "p10", "q10", or "" / NULL for the whole chromosome
#' @return c(start, end) in bp, c(NA, NA) when not found
band_span <- function(bt, chr, band) {
    rows <- bt[bt$chr == chr, , drop = FALSE]
    if (nrow(rows) == 0) return(c(NA, NA))
    if (is.null(band) || band == "") return(c(0, max(rows$end)))
    if (band %in% c("pter")) return(c(0, 0))
    if (band %in% c("qter")) return(c(max(rows$end), max(rows$end)))
    if (band %in% c("p10", "cen")) { p <- rows[startsWith(rows$band, "p"), ]; return(c(max(p$end), max(p$end))) }
    if (band == "q10") { p <- rows[startsWith(rows$band, "p"), ]; return(c(max(p$end), max(p$end))) }
    hit <- rows[rows$band == band | startsWith(rows$band, band) &
                  (nchar(rows$band) == nchar(band) | substr(rows$band, nchar(band) + 1, nchar(band) + 1) %in% c(".", as.character(0:9))), , drop = FALSE]
    if (nrow(hit) == 0) {
        # sub-band finer than the file (e.g. q11.221 vs q11.22): trim digits
        b2 <- band
        while (nrow(hit) == 0 && nchar(b2) > 2) {
            b2 <- sub("\\.$", "", substr(b2, 1, nchar(b2) - 1))
            hit <- rows[startsWith(rows$band, b2), , drop = FALSE]
        }
    }
    if (nrow(hit) == 0) return(c(NA, NA))
    c(min(hit$start), max(hit$end))
}

#' Normal copy number of a chromosome
#'
#' @param chr chromosome, e.g. "chrX"
#' @param sex sex chromosome complement, e.g. "XY"
#' @return 2 for autosomes; for X and Y, the copies the complement implies
#' @noRd
normal_copies <- function(chr, sex) {
    if (chr == "chrX") return(if (grepl("Y", sex)) 1 else 2)
    if (chr == "chrY") return(if (grepl("Y", sex)) 1 else 0)
    2
}

#' Expand a list of whole chromosomes and arms
#'
#' @param x list such as "X,1-22" or "8,9p"
#' @return list of c(chr, arm), arm "" for a whole chromosome
#' @noRd
expand_chrom_list <- function(x) {
    out <- list()
    for (it in trimws(unlist(strsplit(x, ",")))) {
        it <- gsub("–", "-", it)
        if (grepl("^\\d+-\\d+$", it)) {
            r <- as.integer(strsplit(it, "-")[[1]])
            for (k in seq(r[1], r[2])) out[[length(out) + 1]] <- c(paste0("chr", k), "")
        } else if (grepl("^([0-9]{1,2}|X|Y)([pq])?$", it)) {
            out[[length(out) + 1]] <- c(paste0("chr", sub("[pq]$", "", it)), sub("^([0-9]{1,2}|X|Y)", "", it))
        }
    }
    out
}

#' Parse a microarray-format result into gain/loss rows
#'
#' Handles the abbreviated system (\code{arr (X,1-22)x2}, \code{arr (18)x3},
#' \code{rsa (21)x3}), the short system
#' (\code{arr[GRCh38] 1p36.33p36.31(632,287_5,983,870)x1}), the extended
#' system (\code{22q11.21(18855621x2,18858640_21290760x1,21294586x2)}), and
#' targeted results that give probes or genes instead of coordinates
#' (\code{rsa 13q14.2(RB1,DLEU2)x1}: band coordinates are used). Clones split by
#' "/" become separate units. Mosaic fractions ([0.3]) go into Cells Present.
#'
#' @param s the technique part, starting with arr, sseq, rsa, ogm or seq
#' @param sample_id id written into the Sample ID column (clone suffix added)
#' @param build the run's build; a different build named in the string is
#'   reported in the notes
#' @param sex sex chromosome complement used for X/Y copy number ("XX", "XY")
#' @param bt optional band table from band_table(build)
#' @return list(rows = data.frame(Sample ID, Chr, Start, End, Type, Cells
#'   Present), notes = character)
parse_array <- function(s, sample_id, build = "GRCh38", sex = "XX", bt = NULL) {
    if (is.null(bt)) bt <- band_table(build)
    notes <- character(0)
    s <- gsub("×", "x", s); s <- gsub("[–−]", "-", s); s <- gsub("∼", "~", s)
    tech <- regmatches(s, regexpr(TECH_RE, s, perl = TRUE))
    m <- regmatches(s, regexec("^(?:nuc ish|ish|arr|sseq|rsa-ms|rsa|ogm|seq)(\\[([^]]+)\\])?\\s*(.*)$", s, perl = TRUE))[[1]]
    sbuild <- m[3]; body <- m[4]
    if (length(m) == 0) return(list(rows = NULL, notes = paste("not a microarray-format result:", s)))
    if (nchar(sbuild) > 0) {
        same <- (sbuild %in% c("GRCh38", "hg38") && build == "GRCh38") ||
            (sbuild %in% c("GRCh37", "hg19") && build == "hg19") || (sbuild == build)
        if (!same) notes <- c(notes, paste0("result is on ", sbuild, " but the run uses ", build,
                                            "; coordinates were used as given"))
    }
    clones <- split_top(gsub("//", "/", body), "/")
    rows <- list()
    for (ci in seq_along(clones)) {
        cl <- clones[ci]
        # clone-level cell fraction: trailing [..] after the whole clone is per item in arr
        sid <- if (length(clones) > 1) paste0(sample_id, "_", ci) else sample_id
        for (it in split_top(cl, ",")) {
            it <- trimws(sub("^(cx|cth|chp|cha) ", "", it))
            it <- sub("^<[0-9]*n>", "", it)                       # ploidy prefix <4n>
            it <- sub("(x\\d+(~\\d+)?[a-z]*)( (mat|pat|dn|inh|htz|hmz))+$", "\\1", it)  # "x4mat pat"
            it <- gsub("~([pq]?[0-9.]+)(?=[pq(])", "", it, perl = TRUE)  # band ranges 17p13.3~p13.1: keep outer band
            frac <- regmatches(it, regexpr("\\[[^]]*\\]$", it))
            cells <- "unknown"
            if (length(frac) == 1) {
                f <- gsub("\\[|\\]|VAF", "", frac)
                cells <- if (grepl("^[0-9.]+$", f)) paste0(round(100 * as.numeric(f)), "% of sample") else
                    if (grepl("^[0-9.]+~[0-9.]+$", f)) paste0(paste(round(100 * as.numeric(strsplit(f, "~")[[1]])), collapse = "-"), "% of sample") else f
                it <- sub("\\[[^]]*\\]$", "", it)
            }
            if (grepl("^cht", it)) { notes <- c(notes, paste("polar body chromatid result not converted:", it)); next }
            # copy number suffix
            cnm <- regmatches(it, regexec("x(\\d+)(?:~(\\d+))?([a-z]*)$|(amp)$", it, perl = TRUE))[[1]]
            extended <- length(cnm) == 0 && grepl("\\(.*_.*x\\d.*\\)[a-z]*$", it)
            if (length(cnm) == 0 && !extended) { notes <- c(notes, paste("no copy number, not converted:", it)); next }
            cn_hi <- NA
            if (extended) {
                cn <- NA; extra <- sub("^.*\\)", "", it)
            } else if (!is.na(cnm[5]) && nchar(cnm[5]) > 0) { cn <- 3; extra <- "amp" } else {
                cn <- as.numeric(cnm[2]); extra <- cnm[4]
                if (!is.na(cnm[3]) && nchar(cnm[3]) > 0) cn_hi <- as.numeric(cnm[3])
            }
            loc <- if (extended) sub("\\)[a-z]*$", ")", it) else sub("x\\d+(~\\d+)?[a-z]*$|amp$", "", it, perl = TRUE)
            loc <- sub("(met|gom|lom)$", "", loc)
            segs <- list()
            if (grepl("^\\(", loc)) {
                for (ca in expand_chrom_list(gsub("[()]", "", loc))) {
                    sp <- if (ca[2] == "") band_span(bt, ca[1], "") else {
                        a <- bt[bt$chr == ca[1] & startsWith(bt$band, ca[2]), ]
                        c(min(a$start), max(a$end))
                    }
                    segs[[length(segs) + 1]] <- list(chr = ca[1], start = sp[1], end = sp[2], cn = cn)
                }
            } else {
                lm <- regmatches(loc, regexec("^([0-9]{1,2}|X|Y)([pq][0-9.]*)?([pq][0-9.]*)?(?:\\((.*)\\))?$", loc, perl = TRUE))[[1]]
                if (length(lm) == 0) { notes <- c(notes, paste("not a copy-number item, not converted:", it)); next }
                chr <- paste0("chr", lm[2]); inner <- lm[5]
                if (grepl("x\\d", inner)) {
                    # extended system: flanking normal, abnormal range, flanking normal
                    for (sub_it in split_top(inner, ",")) {
                        sm <- regmatches(sub_it, regexec("^([0-9,~]+)_([0-9,~]+)x(\\d+)", sub_it))[[1]]
                        if (length(sm) == 0) next
                        segs[[length(segs) + 1]] <- list(chr = chr,
                            start = as.numeric(gsub(",", "", sub("~.*", "", sm[2]))),
                            end = as.numeric(gsub(",", "", sub(".*~", "", sm[3]))), cn = as.numeric(sm[4]))
                    }
                } else if (grepl("^[0-9,~?]+_[0-9,~?]+$", inner) || grepl("^(pter|[0-9,~]+)_(qter|[0-9,~]+)$", inner)) {
                    ab <- strsplit(inner, "_")[[1]]
                    st <- if (ab[1] == "pter") 0 else as.numeric(gsub(",", "", sub("~.*", "", ab[1])))
                    en <- if (ab[2] == "qter") band_span(bt, chr, "")[2] else as.numeric(gsub(",", "", sub(".*~", "", ab[2])))
                    segs[[length(segs) + 1]] <- list(chr = chr, start = st, end = en, cn = cn)
                } else {
                    # band only (targeted assays name probes or genes): use band coordinates
                    b1 <- band_span(bt, chr, if (nchar(lm[3]) > 0) lm[3] else "")
                    b2 <- if (nchar(lm[4]) > 0) band_span(bt, chr, lm[4]) else b1
                    if (any(is.na(c(b1, b2)))) { notes <- c(notes, paste("band not found, not converted:", it)); next }
                    segs[[length(segs) + 1]] <- list(chr = chr, start = min(b1[1], b2[1]), end = max(b1[2], b2[2]), cn = cn)
                    if (nchar(inner) > 0) notes <- c(notes, paste0(it, ": no coordinates given (", inner, "), used band coordinates"))
                }
            }
            for (sg in segs) {
                if (is.na(sg$start) || is.na(sg$end)) { notes <- c(notes, paste("coordinates not found:", it)); next }
                nc <- normal_copies(sg$chr, sex)
                d <- sg$cn - nc
                if (!is.na(cn_hi) && d == 0 && cn_hi != nc) {
                    # a range that includes normal (x2~4): report the direction it reaches, once
                    d <- sign(cn_hi - nc)
                    notes <- c(notes, paste0(it, ": copy number range ", sg$cn, "~", cn_hi, ", reported as one ", if (d > 0) "gain" else "loss"))
                } else if (!is.na(cn_hi) && sign(cn_hi - nc) == sign(d)) {
                    d <- sign(d) * min(abs(d), abs(cn_hi - nc))
                }
                if (d == 0) {
                    if (grepl("hmz", extra)) notes <- c(notes, paste0(it, ": copy-neutral loss of heterozygosity (no gain/loss row)"))
                    next
                }
                for (k in seq_len(abs(d))) {
                    rows[[length(rows) + 1]] <- data.frame(sid, sg$chr, as.integer(round(sg$start)), as.integer(round(sg$end)),
                        if (d > 0) "Gain" else "Loss", cells, stringsAsFactors = FALSE, check.names = FALSE)
                }
            }
        }
    }
    out <- if (length(rows)) do.call(rbind, rows) else
        data.frame(character(0), character(0), numeric(0), numeric(0), character(0), character(0))
    colnames(out) <- c("Sample ID", "Chr", "Start", "End", "Type", "Cells Present")
    list(rows = out, notes = notes)
}

#' Sex chromosome complement of a karyotype
#'
#' @param s karyotype string; for several clones the last one with a count is used
#' @return the sex chromosomes after the count ("XX", "XY", ...), NA when none
karyotype_sex <- function(s) {
    lines <- trimws(unlist(strsplit(s, "/+")))
    lines <- lines[grepl("^(mos |chi )?\\d", lines)]
    if (length(lines)) s <- lines[length(lines)]
    m <- regmatches(s, regexec("^(?:mos |chi )?\\d{1,3}(?:~\\d{1,3})?(?:<[0-9n]+>)?,([XYU]+)", s, perl = TRUE))[[1]]
    if (length(m) == 0) NA_character_ else m[2]
}

#' Sex chromosome complement implied by a non-karyotype result
#'
#' arr/rsa/ogm/seq give X and Y copy numbers ("(X,Y)x1", "Yp11.32p11.2(..)x1",
#' "(DXZ1x1,DYZ3x1)"); any Y at one copy or more means a male profile.
#'
#' @param s one microarray-format or FISH result string
#' @return "XY", "XX", or NA when nothing is said about Y
result_sex <- function(s) {
    s <- gsub("\u00d7", "x", s)
    if (grepl("\\(X,Y\\)\\s*(\\([^)]*\\))?x[1-9]|\\bY[pq0-9.]*\\([^)]*\\)x[1-9]|\\(Y\\)x[1-9]|DYZ\\d+x[1-9]|SRYx[1-9]|Y\\(SRY\\)x[1-9]|\\bY\\(", s)) return("XY")
    if (grepl("\\(X,Y\\)x0|Yx0|DYZ\\d+x0|SRYx0", s)) return("XX")
    NA_character_
}

#' Karyotype segment from a targeted (rsa) result with structural chromosomes
#'
#' ISCN 10.2.1: \code{rsa (21)x1,i(21)(q10)x1} lists the normal homologues and
#' the rearranged ones with their copy numbers.
#'
#' @param s one rsa (or similar) result string
#' @return a karyotype segment (\code{-21,+i(21)(q10)}) to run through the
#'   karyotype engine, or NA when the result has no structural item
rsa_structural_segment <- function(s) {
    body <- sub("^(nuc ish|ish|arr|sseq|rsa-ms|rsa|ogm|seq)(\\[[^]]+\\])?\\s*", "", gsub("\u00d7", "x", s))
    body <- sub("\\[[^]]*\\]$", "", body)
    items <- split_top(body, ",")
    st <- grepl("^(add|del|der|dic|dup|i|idic|ins|inv|r|t|trp)\\(", items)
    if (!any(st)) return(NA_character_)
    seg <- character(0)
    has_normals <- any(grepl("^\\([0-9XY,]+\\)x\\d", items))
    for (it in items) {
        m <- regmatches(it, regexec("^(.*?)x(\\d+)[a-z]*$", it))[[1]]
        if (length(m) == 0) next
        what <- m[2]; k <- as.integer(m[3])
        if (grepl("^\\(", what)) {
            for (ch in trimws(unlist(strsplit(gsub("[()]", "", what), ",")))) {
                d <- k - 2
                if (d > 0) seg <- c(seg, rep(paste0("+", ch), d))
                if (d < 0) seg <- c(seg, rep(paste0("-", ch), -d))
            }
        } else {
            seg <- c(seg, rep(paste0(if (has_normals) "+" else "", what), k))
        }
    }
    paste(seg, collapse = ",")
}

# band groups the gain/loss engine cannot place -------------------------------

#' Rewrite bands the gain/loss engine cannot place
#'
#' Inside each op(chromosomes)(bands) group of a karyotype:
#' \itemize{
#'   \item a band range written with "-" (q21-32, p23-21, q13-q21) becomes its
#'     first band (or its second, with band_range = "second"), as the engine
#'     already reads it in add() and t();
#'   \item a sub-band finer than the band table, or one the table does not have
#'     at that level (17p11.3 when the table has p11.1/p11.2), becomes its main
#'     band (17p11), when the main band exists.
#' }
#'
#' @param k karyotype string
#' @param bt band table (band_table())
#' @param band_range "first" or "second": which end of a dashed range to use
#' @return list(k = new karyotype, notes = character vector of what changed)
normalize_bands <- function(k, bt, band_range = "first") {
    use_second <- identical(band_range, "second")
    notes <- character(0)
    m <- gregexpr("[a-z]+\\(([0-9XY]+(;[0-9XY]+)*)\\)\\([^()]*\\)", k, perl = TRUE)
    pieces <- regmatches(k, m)[[1]]
    if (length(pieces) == 0) return(list(k = k, notes = notes))
    has_band <- function(ch, b) {
        names <- bt$band[bt$chr == paste0("chr", ch)]
        any(names == b | (startsWith(names, b) & substr(names, nchar(b) + 1, nchar(b) + 1) %in% c(".", as.character(0:9))))
    }
    fixed <- vapply(pieces, function(pc) {
        g <- regmatches(pc, regexec("^([a-z]+)\\(([^()]*)\\)\\(([^()]*)\\)$", pc))[[1]]
        chrs <- strsplit(g[3], ";")[[1]]
        parts <- strsplit(g[4], ";", fixed = TRUE)[[1]]
        if (length(parts) == 0) return(pc)
        for (i in seq_along(parts)) {
            ch <- if (length(chrs) == length(parts)) chrs[i] else chrs[1]
            p0 <- parts[i]
            # a range q21-32 is read as one of its two bands, chosen by
            # band_range: first (q21, the default, which matches how the
            # engine already places add(3)(q27-29)) or second (q32). The
            # second band takes the first band's arm when it has none.
            rng <- "([pq])([0-9]+(?:\\.[0-9]+)?)-([pq]?)([0-9]+(?:\\.[0-9]+)?)"
            p1 <- if (use_second) {
                gsub(rng, "\\3\\4", gsub("([pq])([0-9]+(?:\\.[0-9]+)?)-([0-9])", "\\1\\2-\\1\\3", p0, perl = TRUE), perl = TRUE)
            } else gsub(rng, "\\1\\2", p0, perl = TRUE)
            if (p1 != p0) {
                ranges <- regmatches(p0, gregexpr("[pq][0-9]+(?:\\.[0-9]+)?-[pq]?[0-9]+(?:\\.[0-9]+)?", p0, perl = TRUE))[[1]]
                used <- vapply(ranges, function(r) {
                    ab <- strsplit(r, "-", fixed = TRUE)[[1]]
                    if (use_second) { if (grepl("^[pq]", ab[2])) ab[2] else paste0(substr(ab[1], 1, 1), ab[2]) } else ab[1]
                }, character(1))
                notes <<- c(notes, paste0("Warning in ", pc, ": band range ", ch, ranges, " read as ", ch, used,
                                          " (", band_range, " band of the range used; set the band range option to '",
                                          if (use_second) "first" else "second", "' for ", ch,
                                          vapply(ranges, function(r) { ab <- strsplit(r, "-", fixed = TRUE)[[1]]
                                              if (use_second) ab[1] else if (grepl("^[pq]", ab[2])) ab[2] else paste0(substr(ab[1], 1, 1), ab[2]) }, character(1)), ")"))
            }
            toks <- regmatches(p1, gregexpr("[pq][0-9]+\\.[0-9]+", p1))[[1]]
            for (t in unique(toks)) {
                if (has_band(ch, t)) next
                main <- sub("\\..*$", "", t)
                if (has_band(ch, main)) {
                    p1 <- gsub(t, main, p1, fixed = TRUE)
                    notes <<- c(notes, paste0("Note in ", pc, ": band ", ch, t, " is not in the band table, used ", ch, main))
                }
            }
            parts[i] <- p1
        }
        paste0(g[2], "(", g[3], ")(", paste(parts, collapse = ";"), ")")
    }, character(1))
    regmatches(k, m) <- list(unname(fixed))
    list(k = k, notes = notes)
}

#' Explain why a karyotype field cannot be converted
#'
#' Used to replace the engine's internal R error with a plain message.
#'
#' @param item one karyotype field, e.g. "del(5)(q13q99)"
#' @param bt band table (band_table())
#' @return a message naming the input problem (unknown band, ...), NA when
#'   there is no obvious one
diagnose_item <- function(item, bt) {
    item <- sub("\\[.*$", "", gsub("\\s", "", item))
    ops <- regmatches(item, gregexpr("[a-z]+\\([^()]*\\)(\\([^()]*\\))?", item))[[1]]
    has_band <- function(ch, b) {
        if (b %in% c("pter", "qter", "cen", "p10", "q10")) return(TRUE)
        names <- bt$band[bt$chr == paste0("chr", ch)]
        hit <- function(b) any(names == b | (startsWith(names, b) & substr(names, nchar(b) + 1, nchar(b) + 1) %in% c(".", as.character(0:9))))
        hit(b) || (grepl("\\.", b) && hit(sub("\\..*$", "", b)))
    }
    for (o in ops) {
        g <- regmatches(o, regexec("^([a-z]+)\\(([^()]*)\\)(?:\\(([^()]*)\\))?$", o, perl = TRUE))[[1]]
        op <- g[2]; chrs <- strsplit(g[3], ";")[[1]]; bands <- if (length(g) > 3) g[4] else ""
        if (op %in% c("der", "ider", "rec") && bands == "") next
        if (any(chrs %in% c("?", ""))) return(paste0("unknown chromosome in ", o))
        if (bands == "") {
            if (length(chrs) > 1 && op %in% c("t", "ins", "dic", "idic", "der"))
                return(paste0("no breakpoints given for ", o, " and none written earlier in the karyotype"))
            if (op == "r") return(paste0("ring ", o, " has no breakpoints"))
            if (op %in% c("inv", "del", "dup", "add", "ins")) return(paste0("no breakpoints given for ", o))
            next
        }
        if (grepl("[?~]", bands)) next
        parts <- strsplit(bands, ";", fixed = TRUE)[[1]]
        if (length(chrs) > 1 && length(parts) != length(chrs))
            return(paste0(o, " has ", length(parts), " breakpoint groups for ", length(chrs), " chromosomes"))
        for (k in seq_along(parts)) {
            ch <- if (length(chrs) == length(parts)) chrs[k] else chrs[1]
            if (grepl("(^|[^pq0-9.])[0-9]", parts[k])) return(paste0("band without p/q arm in ", o))
            toks <- regmatches(parts[k], gregexpr("pter|qter|cen|[pq][0-9]+(\\.[0-9]+)?", parts[k]))[[1]]
            for (t in toks) if (!has_band(ch, t)) return(paste0("band ", ch, t, " in ", o, " is not in the band table"))
            if (op == "t" && length(chrs) > 1 && length(toks) > 1)
                return(paste0(o, " gives ", length(toks), " bands for chromosome ", ch, " (a translocation takes one breakpoint per chromosome)"))
        }
    }
    NA_character_
}

#' Add chromosome numbers to detailed-system groups
#'
#' A single-chromosome rearrangement written without them,
#' der(6)(pter->q25.1::q21->qter), becomes (6pter->6q25.1::6q21->6qter) so the
#' derivative can be rebuilt. Also rewrites recombinants of pericentric
#' inversions (rec(8)dup(8p)inv(8)(p23q22)) as detailed-system derivatives and
#' drops parental-origin suffixes after detailed groups.
#'
#' @param k karyotype string
#' @return the rewritten karyotype
prefix_detailed <- function(k) {
    # recombinant of a pericentric inversion: rec(8)dup(8p)inv(8)(p23q22) is
    # 8pter->8q22::8p23->8pter; rec(2)dup(2q)inv(2)(p21q31) is 2qter->2q31::2p21->2qter
    k <- gsub("rec\\(([0-9XY]+)\\)dup\\(\\1p\\)inv\\(\\1\\)\\(p([0-9.]+)q([0-9.]+)\\)",
              "der(\\1)(\\1pter->\\1q\\3::\\1p\\2->\\1pter)", k)
    k <- gsub("rec\\(([0-9XY]+)\\)dup\\(\\1q\\)inv\\(\\1\\)\\(p([0-9.]+)q([0-9.]+)\\)",
              "der(\\1)(\\1qter->\\1q\\3::\\1p\\2->\\1qter)", k)
    # parental origin after a detailed-system chromosome (dmat, pat ...) is not
    # needed for gain/loss and stops the rebuild
    k <- gsub("(\\([^()]*->[^()]*\\))d?(mat|pat|dn|inh)\\b", "\\1", k, perl = TRUE)
    # and after any abnormality (rec(1)dup(5q)ins(1;5)(q32;q11.2q22)dinh)
    k <- gsub("\\)d(mat|pat|inh|n)(?=,|$|\\[|/|\\s)", ")", k, perl = TRUE)
    # sequence-level leftovers glued after a detailed group (146206645inv;aa]])
    k <- gsub("(\\([^()]*->[^()]*\\))[^,()/\\[]*[0-9a-z;]+\\]+", "\\1", k, perl = TRUE)
    # a single ':' at either end of a detailed group is a break, i.e. the
    # segment ends there (neo, a new centromere, is read by the derivative model)
    k <- gsub("\\(:(?!:)", "(", k, perl = TRUE)
    k <- gsub("(?<!:):\\)", ")", k, perl = TRUE)
    m <- gregexpr("[a-z]+\\([0-9XY]+\\)\\([^()]*->[^()]*\\)", k, perl = TRUE)
    pcs <- regmatches(k, m)[[1]]
    if (length(pcs) == 0) return(k)
    new <- vapply(pcs, function(pc) {
        g <- regmatches(pc, regexec("^([a-z]+\\(([0-9XY]+)\\)\\()(.*)\\)$", pc))[[1]]
        body <- gsub("(?<![0-9XY])(pter|qter|cen|[pq][0-9]+(?:\\.[0-9]+)?)", paste0(g[3], "\\1"), g[4], perl = TRUE)
        paste0(g[2], body, ")")
    }, character(1))
    regmatches(k, m) <- list(unname(new))
    k
}
