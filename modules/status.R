#' Reading status of each clone
#'
#' @description
#' The engine skips a field it does not recognise and says nothing, so
#' "dle(5)(q13q33)" used to look like a normal karyotype. This module checks
#' every field of a clone against the ISCN notation, compares the chromosome
#' count with the abnormalities listed, and sums the clone up in one status:
#' \itemize{
#'   \item converted: every abnormality was read and gave gains or losses
#'   \item balanced: abnormalities were read, none gains or loses material
#'   \item unknown material: nothing gained or lost could be placed, but there
#'     is material of unknown origin (markers, add(), "?")
#'   \item normal: no abnormality is listed
#'   \item partly read: some abnormalities were not read, or may be misread
#'   \item failed: nothing could be read
#' }

export("STATUS_LEVELS", "item_problem", "item_unknown", "implied_count", "clone_status", "method_status", "empty_status")

mod_methods <- modules::use('modules/methods.R')
mod_fusionpaths <- modules::use('modules/fusionpaths.R')

STATUS_LEVELS <- c("converted", "balanced", "unknown material", "normal", "partly read", "failed")

# abnormality symbols that take a chromosome in brackets
SYMBOLS <- c("add", "del", "der", "dic", "dicr", "dirdup", "dirins", "dup", "fis", "fra", "hsr", "i", "ider",
             "idic", "ins", "inv", "invdup", "invins", "mar", "neo", "psudic", "psuidic", "qdp", "r", "rea",
             "rec", "rob", "t", "tas", "trc", "trcr", "trp", "upd", "var")
CHROMS <- c(as.character(1:22), "X", "Y")
CHR_RE <- "([0-9]+|X|Y)"
# what may follow an abnormality: copies, origin, constitutional
SUFFIX_RE <- "(\\?|c|mat|pat|dn|dmat|dpat|dinh|inh|mos|[xX][0-9]+([~-][0-9]+)?)*"

#' Lost brackets in a field
#'
#' @param x field
#' @return message or NA
#' @noRd
bracket_problem <- function(x) {
    depth <- cumsum(c(`(` = 1, `)` = -1)[strsplit(gsub("[^()]", "", x), "")[[1]]])
    if (!length(depth)) return(NA_character_)
    if (min(depth) < 0) return("a closing bracket too many")
    if (depth[length(depth)] > 0) return("a bracket is not closed")
    NA_character_
}

#' Why a karyotype field cannot be read
#'
#' @param item one field, without its cell count
#' @param bt band table (methods.R band_table())
#' @param defined abnormalities whose breakpoints are written elsewhere in
#'   the sample, e.g. "t(9;22)", so a later t(9;22) needs none
#' @return a short reason, or NA when the field follows the notation
item_problem <- function(item, bt, defined = character(0)) {
    x <- gsub("\\s", "", item)
    # del(5)(q13)ordel(5)(q15): each alternative on its own
    x <- gsub("or[pq][0-9.]+(?=[^(]*\\))", "", x, perl = TRUE)   # add(19)(p13.3orq13.3)
    alt <- strsplit(x, "(?<=[)XY0-9])or(?=[a-zXY0-9+?-])", perl = TRUE)[[1]]
    if (length(alt) > 1) {
        why <- vapply(alt, item_problem, character(1), bt = bt, defined = defined)
        why <- why[!is.na(why)]
        return(if (length(why)) why[[1]] else NA_character_)
    }
    b <- bracket_problem(x)
    if (!is.na(b)) return(b)
    # uncertain signs and chromosomes (?-14, t(?6;12)): check the rest
    x <- gsub("^\\?(?=[+-])", "", gsub("\\)\\?\\(", ")(", gsub("([(;])\\?(?=[0-9XY])", "\\1", x, perl = TRUE)), perl = TRUE)
    # +8, -7, +X, +21c, +8x2
    if (grepl(paste0("^[+-]+\\??", CHR_RE, SUFFIX_RE, "$"), x)) {
        ch <- sub(paste0("^[+-]+\\??", CHR_RE, ".*$"), "\\1", x)
        return(if (ch %in% CHROMS) NA_character_ else paste("there is no chromosome", ch))
    }
    # +mar, +2~5mar, +mar1x2, 1~20dmin, +r, +ace, hsr, inc
    if (grepl(paste0("^[+-]?\\??([>~]?[0-9]+([~-]>?[0-9]+)?)?(mar|r|dmin|min|ace|hsr|frag|f|inc)[0-9]*", SUFFIX_RE, "$"), x)) return(NA_character_)
    # heteromorphisms: 16qh+, 21ps+, 15cenh+, Yqh-
    if (grepl(paste0("^", CHR_RE, "(p|q|cen)?(h|s|stk|ps|pstk|ph|qh)*([+-]|", SUFFIX_RE, ")$"), x) && grepl("[a-z+-]", x)) return(NA_character_)
    if (!grepl("(", x, fixed = TRUE)) return("not ISCN notation")
    body <- gsub("^[+-]*[0-9]*\\??", "", x)
    ops <- regmatches(body, gregexpr("[A-Za-z]+(?=\\??\\()", body, perl = TRUE))[[1]]
    bad <- setdiff(sub("^(c|mat|pat|dn)(?=[a-z])", "", ops, perl = TRUE), SYMBOLS)
    bad <- bad[!bad %in% SYMBOLS]
    bad <- setdiff(bad, paste0("c", SYMBOLS))
    if (length(bad)) return(paste0("'", bad[1], "' is not an ISCN symbol"))
    rest <- gsub("\\??[a-z]+\\??(\\([^()]*\\))+", "", body)
    if (grepl("^[+-]", rest)) return(paste("a comma is missing before", substr(rest, 1, 1)))
    if (!grepl(paste0("^", SUFFIX_RE, "$"), rest)) return(paste0("'", rest, "' was not understood"))
    if (grepl("^upd\\(", body)) return(NA_character_)
    # chromosomes that do not exist
    g <- regmatches(body, gregexpr("[a-z]+\\??\\([^()]*\\)", body))[[1]]
    for (o in g) for (ch in strsplit(sub("^[a-z]+\\??\\((.*)\\)$", "\\1", o), ";")[[1]])
        if (grepl("^[0-9]+$", ch) && !ch %in% CHROMS) return(paste("there is no chromosome", ch))
    # one breakpoint group per chromosome: del(5)(q13;q33) is read as a terminal deletion
    if (grepl("->", x, fixed = TRUE)) return(NA_character_)   # detailed system
    for (o in regmatches(body, gregexpr("[a-z]+\\([^()]*\\)\\([^()]*\\)", body))[[1]]) {
        n <- lengths(regmatches(strsplit(o, ")(", fixed = TRUE)[[1]], gregexpr(";", strsplit(o, ")(", fixed = TRUE)[[1]], fixed = TRUE)))
        if (n[2] > n[1]) return(paste0(o, " has ", n[2] + 1, " breakpoint groups for ", n[1] + 1, " chromosome", if (n[1] > 0) "s"))
    }
    if (grepl("^i\\([^()]*\\)[^(]*$", body) && !any(startsWith(body, defined))) return(paste("no breakpoints given for", body))
    why <- mod_methods$diagnose_item(sub("^[+-]+", "", x), bt)
    if (is.na(why) || grepl("^unknown chromosome", why)) return(NA_character_)
    for (d in defined) if (grepl(paste0("no breakpoints given for ", d), why, fixed = TRUE)) return(NA_character_)
    why
}

#' Does a field name material that has no position?
#'
#' @param item one field
#' @return TRUE for markers, add(), double minutes, unnamed rings, a der()
#'   with nothing after it, and "?"
item_unknown <- function(item) {
    grepl("\\?|~|inc|mar|add\\(|dmin|min|ace|hsr|^[+-]?[0-9~-]*r[0-9]*$|^[+-]?der\\([^()]*\\)$", item)
}

#' Chromosome counts a list of abnormalities can add up to
#'
#' @param items fields of one clone, count first
#' @param level ploidy level
#' @return c(lowest, highest); more than one count fits when a lost sex
#'   chromosome may or may not still be listed (45,X,-Y and 45,XY,-Y are both
#'   written). NA when it cannot be worked out (inc, ranges, "?", telomeric
#'   associations)
implied_count <- function(items, level) {
    items <- gsub("\\s", "", items)
    if (length(items) < 2 || !grepl("^[XY]+c?$", items[2])) return(c(NA_real_, NA_real_))
    ab <- items[-(1:2)]
    if (any(grepl("\\?|~|inc|or[^a-z]|[0-9]-[0-9]|tas", ab))) return(c(NA_real_, NA_real_))
    listed <- nchar(gsub("[^XY]", "", items[2]))
    n <- 22 * level; sex_in <- 0; sex_lost <- 0; undone <- 0
    # der(4;5)(p10;q10),der(4;5)(q10;p10) may stand for one 4 and one 5
    shared <- if (mod_fusionpaths$whole_arm_pair(ab)) 2 else 0
    for (it in ab) {
        copies <- if (grepl("[xX][0-9]+$", it)) as.numeric(sub("^.*[xX]([0-9]+)$", "\\1", it)) else 1
        core <- sub("[xX][0-9]+$", "", it)
        if (grepl("dmin|min$|ace|^[+]?hsr$|upd", core)) next
        if (grepl("^[+-]?[0-9]+(mar|r)", core)) copies <- as.numeric(sub("^[+-]?([0-9]+).*$", "\\1", core))
        if (core %in% c("-X", "-Y")) { sex_lost <- sex_lost + copies; next }
        sign <- if (startsWith(core, "+")) 1 else if (startsWith(core, "-")) -1 else 0
        if (sign != 0) {
            n <- n + sign * copies
            # -inv(6) in a subclone: the abnormality is gone, the chromosome may not be
            if (sign < 0 && grepl("(", core, fixed = TRUE)) undone <- undone + copies
            next
        }
        # der(13;14), dic(), rob(), trc(): several chromosomes became one
        m <- regmatches(core, regexec("^([a-z]+)\\(([^()]*)\\)", core))[[1]]
        if (length(m) < 3) next
        chrs <- strsplit(m[3], ";")[[1]]
        if (m[2] %in% c("der", "dic", "psudic", "rob", "trc", "dicr", "trcr", "r", "idic", "psuidic"))
            n <- n - (length(chrs) - 1) * copies
        sex_in <- sex_in + sum(chrs %in% c("X", "Y")) * copies
    }
    # 46,X,del(X)(q13): the sex chromosome that is not listed is the del(X)
    n + c(if (listed >= level) listed - sex_lost else listed, max(listed, min(level, listed + sex_in)) + undone + shared)
}

#' Put nucleotide positions and gene names back out of the fields
#'
#' t(6;7)(q21;q32)(108,985,886;128,310,022) is cut at its commas by the
#' engine; the pieces are not fields of their own.
#' @param items fields
#' @return fields without position and gene groups
#' @noRd
drop_positions <- function(items) {
    k <- 2
    while (k <= length(items)) {
        if (identical(bracket_problem(items[k - 1]), "a bracket is not closed") && grepl("^[0-9]{3}([^0-9]|$)", items[k])) {
            items[k - 1] <- paste0(items[k - 1], ",", items[k]); items <- items[-k]
        } else k <- k + 1
    }
    gsub("\\([0-9,;~_-]*[0-9]{3}[0-9,;~_-]*\\)|\\([A-Za-z0-9-]+::[A-Za-z0-9:-]+\\)", "", items)
}

#' Status of one clone
#'
#' @param id clone id
#' @param karyotype the clone as run
#' @param items its fields after shorthand was filled in (count first; cell
#'   counts and "ids" are ignored)
#' @param rows its gains and losses against its own ploidy
#' @param level its ploidy level
#' @param errors messages logged for the clone
#' @param bt band table
#' @param defined see item_problem()
#' @param check_count FALSE when the count was not written by the user
#' @param unclear reasons, named by field, for derivatives left out of the
#'   gains and losses because their text can be read in more than one way
#' @param remarks further messages that do not change the status
#' @return one-row data frame: Sample ID, Karyotype, Status, Ploidy, Rows,
#'   Not read, Unknown material, Message
clone_status <- function(id, karyotype, items, rows, level, errors, bt, defined = character(0),
                         check_count = TRUE, unclear = character(0), remarks = character(0)) {
    items <- gsub("\\s", "", items)
    # 46XXdel(5)(q13q33): commas left out
    glued <- regmatches(items[1], regexec("^([0-9~-]+(?:<[0-9]+n[+-]?>)?)([XY]+)(.+)$", items[1], perl = TRUE))[[1]]
    if (length(glued)) items <- c(glued[2:4], items[-1])
    if (any(grepl("^cp[0-9]", items))) check_count <- FALSE   # composite: not every cell has them all
    items <- items[nzchar(items) & !grepl("\\]", items) & !items %in% c("ids", "idem", "sl", "sdl")]
    items <- drop_positions(items)
    n_rows <- NROW(rows)
    has_sex <- length(items) > 1 && grepl("^[XY?]+c?$", items[2])
    ab <- items[-seq_len(min(length(items), if (has_sex) 2 else 1))]
    why <- vapply(ab, item_problem, character(1), bt = bt, defined = defined, USE.NAMES = FALSE)
    hit <- match(ab, names(unclear))
    for (k in which(!is.na(hit))) why[k] <- paste0(
        if (is.na(why[k])) unclear[hit[k]] else why[k], "; gains and losses are not given for chromosome ",
        paste(unique(regmatches(ab[k], gregexpr("(?<=[(;])([0-9]+|X|Y)(?=[;)])", ab[k], perl = TRUE))[[1]]), collapse = " and "))
    # a plain gain or loss that left no trace in the result
    row_chr <- if (n_rows) sub("^chr", "", as.character(rows[, 1])) else character(0)
    for (k in which(is.na(why) & !item_unknown(ab))) {
        m <- regmatches(ab[k], regexec("^(?:[+-]([0-9]+)|(?:del|dup|trp|i)\\(([0-9]+)\\)\\([^()]+\\))(?:[xX][0-9]+)?$", ab[k], perl = TRUE))[[1]]
        if (!length(m)) next
        ch <- if (nzchar(m[2])) m[2] else m[3]
        others <- ab[-k]
        if (!ch %in% row_chr && !any(grepl(paste0("(^[+-]|[(;])", ch, "([;)c]|$)"), others)))
            why[k] <- "gave no gain or loss"
    }
    # 47,X,+X: the added sex chromosome only makes the pair up
    for (k in which(is.na(why) & grepl("^[+][XY]([xX][0-9]+)?$", ab)))
        if (!any(c("X", "Y") %in% row_chr) && !any(grepl("^-[XY]", ab))) why[k] <- "gave no gain or loss"
    if (length(glued)) why[1] <- "commas are missing before it"
    bad <- which(!is.na(why))
    errors <- errors[grepl("^Error", errors)]
    # engine errors about a field already explained add nothing
    if (length(bad)) errors <- errors[!vapply(errors, function(e) any(vapply(bad, function(b) grepl(why[b], e, fixed = TRUE), logical(1))), logical(1))]
    msg <- if (length(bad)) paste0(ab[bad], ": ", why[bad]) else character(0)
    notes <- character(0)
    if (check_count && length(items) && grepl("^[0-9]", items[1])) {
        said <- suppressWarnings(as.numeric(strsplit(gsub("<.*$|[^0-9~-]", "", items[1]), "[~-]")[[1]]))
        said <- said[!is.na(said)]
        adds <- lapply(unique(c(level, 2)), function(l) implied_count(items, l))
        if (length(said) && !anyNA(unlist(adds)) && !any(vapply(adds, function(a) a[2] >= min(said) && a[1] <= max(said), logical(1))))
            notes <- paste0("the count is ", items[1], " but the abnormalities listed add up to ", adds[[1]][2])
    }
    status <- if (!length(items) || (length(errors) && !n_rows && !length(ab))) "failed"
        else if (length(bad) || length(errors)) {
            if (n_rows == 0 && (length(bad) == length(ab) || (length(errors) && length(ab) <= length(errors)))) "failed" else "partly read"
        } else if (n_rows > 0) "converted"
        else if (any(item_unknown(ab))) "unknown material"
        else if (length(ab)) "balanced"
        else "normal"
    data.frame(`Sample ID` = id, Karyotype = karyotype, Status = status, Ploidy = if (is.na(level)) "" else paste0(level, "n"),
               Rows = n_rows, `Not read` = paste(ab[bad], collapse = ","),
               `Unknown material` = paste(ab[item_unknown(ab) & is.na(why)], collapse = ","),
               Message = paste(c(msg, errors, notes, remarks), collapse = "; "),
               check.names = FALSE, stringsAsFactors = FALSE)
}

#' Status of one FISH, array or sequencing part of a mixed result
#'
#' @param id part id (<sample>_arr ...)
#' @param text the part as written
#' @param n_rows gain/loss rows it gave
#' @param messages messages logged for it
#' @return one-row data frame as clone_status()
method_status <- function(id, text, n_rows, messages) {
    msg <- messages[grepl("^(Error|Warning)", messages)]
    status <- if (length(msg)) { if (n_rows > 0) "partly read" else "failed" } else if (n_rows > 0) "converted" else "normal"
    data.frame(`Sample ID` = id, Karyotype = text, Status = status, Ploidy = "", Rows = n_rows, `Not read` = "",
               `Unknown material` = "", Message = paste(msg, collapse = "; "), check.names = FALSE, stringsAsFactors = FALSE)
}

#' Status of an input with no karyotype
#'
#' @param id sample id
#' @return one-row data frame as clone_status()
empty_status <- function(id) {
    data.frame(`Sample ID` = id, Karyotype = "", Status = "failed", Ploidy = "", Rows = 0, `Not read` = "",
               `Unknown material` = "", Message = "no karyotype given", check.names = FALSE, stringsAsFactors = FALSE)
}
