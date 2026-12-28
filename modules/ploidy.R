#' Ploidy baseline: gains and losses against the sample's own ploidy
#'
#' @description
#' The engine reports copies against a normal 2n genome, so every chromosome of
#' a 92,XXXX clone is a gain. ISCN writes the abnormalities of a polyploid
#' clone against its own ploidy level (69<3n>,XXY,-5 has lost one of three
#' chromosomes 5). own_ploidy_rows() moves the 2n rows to that baseline.

export("PLOIDY_BASELINES", "check_baseline", "stated_level", "sex_complement", "own_ploidy_rows", "cancel_rows", "listed_sex")

PLOIDY_BASELINES <- c("2n", "sample")

#' Check a ploidy baseline option
#'
#' @param x "2n" or "sample"
#' @return the option in lower case; stops on anything else
check_baseline <- function(x) {
    x <- tolower(as.character(x))
    if (length(x) != 1 || !x %in% PLOIDY_BASELINES)
        stop("ploidy baseline must be 2n or sample, not ", paste(x, collapse = ", "))
    x
}

#' Ploidy level written in a chromosome count
#'
#' @param count first field of a karyotype, e.g. "69<3n>"
#' @return the level (3), or NA when the count has no "<n>"
stated_level <- function(count) {
    m <- regmatches(count, regexec("<([0-9]+)n[+-]?>", count))[[1]]
    if (length(m) == 2) as.numeric(m[2]) else NA_real_
}

#' Sex chromosomes a clone started from
#'
#' The listed sex chromosomes plus those written as lost (68,XX,-X started
#' from XXX), topped up to one per chromosome set.
#' @param items fields of one clone, count first
#' @param level ploidy level
#' @return c(X = , Y = )
sex_complement <- function(items, level) {
    items <- gsub("\\s|\\[.*$", "", items)
    sx <- if (length(items) > 1 && grepl("^[XY?]+c?$", items[2])) items[2] else ""
    count <- function(ch) nchar(gsub(paste0("[^", ch, "]"), "", sx)) + sum(items == paste0("-", ch))
    x <- count("X"); y <- count("Y")
    if (x + y != level) {
        # a sex chromosome in a rearrangement (46,Y,t(X;1)) or not written
        if (y == 0 && any(grepl("[(;]Y[;)]", items[-1]))) y <- 1
        y <- if (y == 0) 0 else min(y, max(1, level - 1))
        x <- level - y
    }
    c(X = x, Y = y)
}

#' Sex chromosomes as the count shows them
#'
#' ISCN lists the sex chromosomes that are present and unchanged: 45,X,-Y and
#' 46,X,t(X;9;22). Many karyotypes list the full pair instead (45,XY,-Y;
#' 46,XX,t(X;9;22)) or only one of it (47,X,+X). When the chromosome count
#' shows that this happened, the field is put in the ISCN form.
#' @param items fields of one clone, count first
#' @param fits function(items) giving the lowest and highest count the fields
#'   can add up to (status.R implied_count())
#' @return the sex chromosome field, changed or not
listed_sex <- function(items, fits) {
    sx <- if (length(items) > 1) items[2] else ""
    said <- suppressWarnings(as.numeric(items[1]))
    if (is.na(said) || !grepl("^(X|XX|XY)$", sx)) return(sx)
    ab <- items[-(1:2)]
    on_sex <- grepl("[XY]", gsub("[xX][0-9]+$", "", ab))
    if (!any(on_sex) || any(grepl("\\?|~|mar|ids|c$|or|upd", ab))) return(sx)
    if (sx == "X") {
        if (sum(on_sex) == 1 && any(ab == "+X") && isTRUE(all(fits(items) == said - 1))) return("XX")
        return(sx)
    }
    # one sex chromosome lost or changed, and the count only fits when the
    # listed pair is the one before the change
    if (sum(on_sex) != 1) return(sx)
    it <- ab[on_sex]
    ch <- if (grepl("^-[XY]$", it)) sub("^-", "", it) else if (grepl("^[a-z]+\\(", it) && lengths(regmatches(it, gregexpr("[XY](?=[;)])", it, perl = TRUE))) == 1)
        regmatches(it, regexpr("[XY]", it)) else return(sx)
    if (!grepl(ch, sx)) return(sx)
    short <- sub(ch, "", sx)
    if (isTRUE(said == fits(c(items[1], short, ab))[2])) short else sx
}

#' Cancel gains against losses of the same stretch
#'
#' @param rows gain/loss rows (chromosome, start, end, type)
#' @return rows without the stretches that are both gained and lost
cancel_rows <- function(rows) {
    d <- as.data.frame(rows, stringsAsFactors = FALSE)
    if (NROW(d) == 0 || ncol(d) < 4) return(rows)
    d <- data.frame(chr = as.character(d[, 1]), start = as.numeric(as.character(d[, 2])),
                    end = as.numeric(as.character(d[, 3])), type = as.character(d[, 4]), stringsAsFactors = FALSE)
    changed <- FALSE
    repeat {
        hit <- NULL
        for (k in which(d$type == "Loss")) {
            g <- which(d$type == "Gain" & d$chr == d$chr[k] & d$start < d$end[k] & d$end > d$start[k])
            if (length(g)) { hit <- c(k, g[1]); break }
        }
        if (is.null(hit)) break
        changed <- TRUE
        from <- max(d$start[hit]); to <- min(d$end[hit])
        parts <- do.call(rbind, lapply(hit, function(k) {
            a <- d[k, ]; a$end <- from
            b <- d[k, ]; b$start <- to
            rbind(a, b)
        }))
        d <- rbind(d[-hit, ], parts[parts$end > parts$start, ])
    }
    if (!changed) return(rows)
    out <- data.frame(d$chr, as.integer(d$start), as.integer(d$end), d$type, stringsAsFactors = FALSE)
    colnames(out) <- colnames(as.data.frame(rows))[1:4]
    rownames(out) <- NULL
    out
}

#' Net copy change along one chromosome
#'
#' @param r rows (Chr, Start, End, Type) of one chromosome
#' @param end chromosome length
#' @param shift added to the net change everywhere
#' @return data frame Start, End, delta with touching equal pieces joined
#' @noRd
net_change <- function(r, end, shift) {
    br <- sort(unique(c(0, end, r$Start, r$End)))
    lo <- br[-length(br)]; hi <- br[-1]
    delta <- vapply(seq_along(lo), function(k) {
        on <- r$Start <= lo[k] & r$End >= hi[k]
        sum(ifelse(grepl("Gain", r$Type[on]), 1, -1))
    }, numeric(1)) + shift
    run <- cumsum(c(TRUE, delta[-1] != delta[-length(delta)]))
    data.frame(Start = tapply(lo, run, min), End = tapply(hi, run, max), delta = tapply(delta, run, `[`, 1))
}

#' Gains and losses of one clone against its own ploidy
#'
#' @param rows the clone's rows against 2n (Chr, Start, End, Type; one row per copy)
#' @param items fields of the clone, count first
#' @param sets chromosome sets the engine added to 2n (1 for 3n, -1 for 1n)
#' @param ref_table chromosome lengths (Chr, End)
#' @return rows in the same layout; unchanged for a diploid clone
own_ploidy_rows <- function(rows, items, sets, ref_table) {
    said <- stated_level(items[1])
    level <- if (is.na(said)) sets + 2 else said
    if (sets == 0 && level == 2) return(rows)
    rows <- as.data.frame(rows, stringsAsFactors = FALSE)
    r <- data.frame(Chr = as.character(rows[, 1]), Start = as.numeric(as.character(rows[, 2])),
                    End = as.numeric(as.character(rows[, 3])), Type = as.character(rows[, 4]),
                    stringsAsFactors = FALSE)
    # the engine's 2n reference is XY when a Y is written anywhere, else XX
    male <- any(grepl("Y", items) & !grepl("^[+]Y", items))
    normal <- if (male) c(X = 1, Y = 1) else c(X = 2, Y = 0)
    own <- sex_complement(items, level)
    out <- list()
    for (k in seq_len(nrow(ref_table))) {
        chr <- as.character(ref_table[k, 1]); ch <- sub("^chr", "", chr)
        shift <- if (ch %in% c("X", "Y")) normal[[ch]] - own[[ch]] else if (ch %in% as.character(1:22)) -sets else next
        n <- net_change(r[r$Chr == chr, , drop = FALSE], as.numeric(ref_table[k, 2]), shift)
        n <- n[n$delta != 0, , drop = FALSE]
        if (nrow(n) == 0) next
        n <- n[rep(seq_len(nrow(n)), abs(n$delta)), , drop = FALSE]
        out[[length(out) + 1]] <- data.frame(Chr = chr, Start = as.integer(n$Start), End = as.integer(n$End),
                                             Type = ifelse(n$delta > 0, "Gain", "Loss"), stringsAsFactors = FALSE)
    }
    res <- if (length(out)) do.call(rbind, out) else r[0, ]
    colnames(res) <- colnames(rows)[1:4]
    rownames(res) <- NULL
    res
}
