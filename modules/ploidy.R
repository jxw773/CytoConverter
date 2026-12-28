#' Ploidy baseline: gains and losses against the sample's own ploidy
#'
#' @description
#' The engine reports copies against a normal 2n genome, so every chromosome of
#' a 92,XXXX clone is a gain. ISCN writes the abnormalities of a polyploid
#' clone against its own ploidy level (69<3n>,XXY,-5 has lost one of three
#' chromosomes 5). own_ploidy_rows() moves the 2n rows to that baseline.

export("PLOIDY_BASELINES", "check_baseline", "stated_level", "sex_complement", "own_ploidy_rows")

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
