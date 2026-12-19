#' Faceted tags for rebuilt chromosomes
#'
#' @description
#' Each rebuilt chromosome gets one tag string of key=value pairs, for example
#'   event=t;product=derivative;role=partner;chromosomes=2;centromeres=1;...
#' The pairs can be read in any order: tag_value(tags, "event") pulls one key,
#' has_tag(tags, "centromeres", "2") tests one value. Values are matched as
#' whole tokens, never as substrings, so "dic" does not match "idic".
#'
#' Rules come from modules/fusion_tag_rules.tsv and, optionally, the user's
#' own file in the same format (columns rule, match, key, value, description):
#'   vocabulary  -        key  value  what it means  (declares a key or a value;
#'                                                    value empty declares the key)
#'   descriptor  <legacy descriptor, e.g. deletion>  key  value  (sets a pair
#'                                                    for that descriptor)
#'   pattern     <Perl regular expression on the abnormality, e.g. t\(9;22\)>
#'               key  value  (sets a pair when the abnormality matches)
#' A user's rows add to the defaults; a descriptor or pattern row for a key the
#' defaults already set replaces that value. Every pair must be declared in the
#' vocabulary, or loading stops with the rows at fault.
#'
#' Pairs are applied in this order, later ones replacing earlier ones:
#'   1. descriptor rules (the legacy descriptor, the "#..." part of Type)
#'   2. computed from the rebuilt chromosome: chromosomes (distinct
#'      chromosomes in its segments), material (unknown if it has a ? segment),
#'      neocentromere, shape (ring when the rebuilt form is a ring)
#'   3. pattern rules, in file order
#' A descriptor no rule knows gets unmapped=yes.

# the original rules, never written to; the active rules start as a copy of it
# and take the rules a user saves with add_tag_rules()
original_rules_file <- "modules/fusion_tag_rules_default.tsv"
default_rules_file <- "modules/fusion_tag_rules.tsv"

#' Path of the active tag rules file
#'
#' @param file active rules file (default modules/fusion_tag_rules.tsv); made
#'   from the original rules when missing
#' @return file
#' @keywords internal
active_rules_file <- function(file = default_rules_file) {
    if (!file.exists(file)) file.copy(original_rules_file, file)
    file
}

#' Save tag rules for every later run
#'
#' Adds rules to the active rules file. They are checked against the vocabulary
#' first; nothing is written if any row is at fault. A descriptor row replaces
#' the active descriptor row for the same descriptor and key.
#'
#' @param rules TSV file or data frame with columns rule, match, key, value,
#'   description (rule: vocabulary, descriptor or pattern)
#' @param file active rules file
#' @return invisibly, the active rules file
#' @examples
#' \dontrun{
#' add_tag_rules("my_tags.tsv")
#' }
add_tag_rules <- function(rules, file = default_rules_file) {
    f <- active_rules_file(file)
    cur <- read_rules(f); new <- read_rules(rules)
    bad <- !new$rule %in% c("vocabulary", "descriptor", "pattern")
    if (any(bad)) stop("tag rules: unknown rule type(s) ", paste(unique(new$rule[bad]), collapse = ", "))
    nd <- new[new$rule == "descriptor", ]
    cur <- cur[!(cur$rule == "descriptor" & paste(cur$match, cur$key) %in% paste(nd$match, nd$key)), ]
    all <- rbind(cur, new)
    all <- all[!duplicated(all), ]
    tmp <- all; tmp$source <- "active"; validate_tag_rules(tmp)
    utils::write.table(all, f, sep = "\t", quote = FALSE, row.names = FALSE, na = "")
    invisible(f)
}

#' Put the original tag rules back
#'
#' Every rule added since (descriptor, pattern and vocabulary rows saved with
#' add_tag_rules() or by editing the file) is lost, so it only runs with
#' confirm = TRUE; the replaced file is kept as <file>.before_reset.
#'
#' @param confirm TRUE to reset; FALSE (default) only warns
#' @param file active rules file
#' @return invisibly TRUE when reset, FALSE when not confirmed
reset_tag_rules <- function(confirm = FALSE, file = default_rules_file) {
    msg <- paste0("Resetting the tag rules to the defaults: all user tag rules in ", file, " will be lost.")
    if (!isTRUE(confirm)) {
        warning(msg, " Nothing was changed; call again with confirm = TRUE to reset.", call. = FALSE)
        return(invisible(FALSE))
    }
    warning(msg, call. = FALSE)
    if (file.exists(file)) file.copy(file, paste0(file, ".before_reset"), overwrite = TRUE)
    file.copy(original_rules_file, file, overwrite = TRUE)
    invisible(TRUE)
}

#' The user's saved tag rules
#'
#' @param file active rules file
#' @return data frame of the rows of the active rules that the original rules
#'   (modules/fusion_tag_rules_default.tsv) do not have
user_tag_rules <- function(file = default_rules_file) {
    a <- read_rules(active_rules_file(file)); o <- read_rules(original_rules_file)
    a[!paste(a$rule, a$match, a$key, a$value) %in% paste(o$rule, o$match, o$key, o$value), , drop = FALSE]
}

#' Read a tag rules table
#'
#' @param x TSV file or data frame
#' @return data frame with columns rule, match, key, value, description (all
#'   character, trimmed); stops when a column is missing
#' @keywords internal
read_rules <- function(x) {
    if (is.data.frame(x)) r <- x
    else r <- utils::read.delim(x, stringsAsFactors = FALSE, colClasses = "character", quote = "",
                                na.strings = character(0), check.names = FALSE)
    need <- c("rule", "match", "key", "value", "description")
    miss <- setdiff(need, colnames(r))
    if (length(miss)) stop("tag rules: missing column(s) ", paste(miss, collapse = ", "))
    r <- r[, need]
    r[] <- lapply(r, function(v) { v <- as.character(v); v[is.na(v)] <- ""; trimws(v) })
    r[nchar(r$rule) > 0, , drop = FALSE]
}

#' Load the tag rules for a run
#'
#' The active rules (defaults plus saved rules) with this run's rules added; a
#' user descriptor row replaces the active one for the same descriptor and key.
#' The result is checked with validate_tag_rules().
#'
#' @param user TSV file or data frame of rules for this run only, or NULL
#' @param defaults active rules file
#' @return data frame of rules (rule, match, key, value, description) with a
#'   source column: "default", "saved" or "user"
load_tag_rules <- function(user = NULL, defaults = default_rules_file) {
    d <- read_rules(active_rules_file(defaults))
    o <- read_rules(original_rules_file)
    # rows saved into the active file by a user are marked "saved"
    d$source <- ifelse(paste(d$rule, d$match, d$key, d$value) %in% paste(o$rule, o$match, o$key, o$value),
                       "default", "saved")
    if (!is.null(user)) {
        u <- read_rules(user); u$source <- "user"
        # rows already in the rules (e.g. a downloaded full rule set) are not added twice
        u <- u[!paste(u$rule, u$match, u$key, u$value) %in% paste(d$rule, d$match, d$key, d$value), , drop = FALSE]
        bad <- !u$rule %in% c("vocabulary", "descriptor", "pattern")
        if (any(bad)) stop("tag rules: unknown rule type(s) ", paste(unique(u$rule[bad]), collapse = ", "),
                           " (use vocabulary, descriptor or pattern)")
        # a user's descriptor row replaces the default for the same descriptor and key
        ud <- u[u$rule == "descriptor", ]
        drop <- d$rule == "descriptor" & paste(d$match, d$key) %in% paste(ud$match, ud$key)
        d <- rbind(d[!drop, ], u)
    }
    validate_tag_rules(d)
    d
}

#' Check tag rules against their vocabulary
#'
#' Every key=value a descriptor or pattern rule sets must be declared as a
#' vocabulary row; keys and values may use letters, digits and _ + . -; every
#' pattern must be a valid regular expression.
#'
#' @param r data frame of rules (as from read_rules())
#' @return invisibly NULL; stops listing every row at fault
#' @keywords internal
validate_tag_rules <- function(r) {
    v <- r[r$rule == "vocabulary", ]
    keys <- unique(v$key)
    vals <- paste(v$key, v$value)[nchar(v$value) > 0]
    tok <- "^[A-Za-z0-9_+.-]+$"
    probs <- character(0)
    bad_tok <- r$rule != "vocabulary" | nchar(r$value) > 0
    for (i in which(!grepl(tok, r$key) | (bad_tok & !grepl(tok, r$value))))
        probs <- c(probs, sprintf("%s row %s: key and value may use letters, digits and _ + . - only ('%s=%s')",
                                  r$rule[i], r$match[i], r$key[i], r$value[i]))
    a <- r[r$rule %in% c("descriptor", "pattern"), ]
    for (i in seq_len(nrow(a))) {
        if (!a$key[i] %in% keys) probs <- c(probs, sprintf("%s '%s': key '%s' is not in the vocabulary",
                                                           a$rule[i], a$match[i], a$key[i]))
        else if (!paste(a$key[i], a$value[i]) %in% vals) probs <- c(probs, sprintf("%s '%s': value '%s' is not declared for key '%s'",
                                                                                   a$rule[i], a$match[i], a$value[i], a$key[i]))
        if (a$rule[i] == "pattern" && inherits(tryCatch(grepl(a$match[i], "", perl = TRUE), error = function(e) e), "error"))
            probs <- c(probs, sprintf("pattern '%s' is not a valid regular expression", a$match[i]))
    }
    if (length(probs)) stop("tag rules:\n  ", paste(unique(probs), collapse = "\n  "), call. = FALSE)
    invisible(TRUE)
}

#' Write key=value pairs as a tag string
#'
#' @param p named character vector of values (names are keys); empty values dropped
#' @param key_order keys in vocabulary order
#' @return "key=value;key=value..." in vocabulary key order
#' @noRd
pairs_to_tag <- function(p, key_order) {
    p <- p[nchar(p) > 0]
    o <- order(match(names(p), key_order), names(p))
    paste0(names(p)[o], "=", p[o], collapse = ";")
}

#' Tags for rebuilt chromosomes
#'
#' Joins the descriptor rules of the legacy type, the pattern rules that match
#' the abnormality, and the computed facets (chromosomes, material,
#' neocentromere, shape) into one tag per chromosome.
#'
#' @param type legacy Type ("#deletion|chrom_1")
#' @param abnormality the abnormality as written
#' @param rules tag rules (load_tag_rules())
#' @param chrs,unknown,neo,ring per chromosome: number of distinct
#'   chromosomes, has a ? segment, has a neocentromere, is a ring (NA: not computed)
#' @return character vector of tags, one per element of type
tag_chromosomes <- function(type, abnormality, rules, chrs = NA, unknown = NA, neo = NA, ring = NA) {
    n <- length(type)
    rec <- function(x) rep_len(x, n)
    chrs <- rec(chrs); unknown <- rec(unknown); neo <- rec(neo); ring <- rec(ring)
    key_order <- unique(rules$key[rules$rule == "vocabulary"])
    desc <- sub("\\|.*$", "", sub("^#", "", type))
    dr <- rules[rules$rule == "descriptor", ]
    by_desc <- split(stats::setNames(dr$value, dr$key), dr$match)
    pr <- rules[rules$rule == "pattern", ]
    pat_hit <- lapply(seq_len(nrow(pr)), function(i) grepl(pr$match[i], abnormality, perl = TRUE))
    vapply(seq_len(n), function(i) {
        p <- by_desc[[desc[i]]]
        if (is.null(p)) p <- c(unmapped = "yes")
        p <- p[!duplicated(names(p), fromLast = TRUE)]
        set <- function(k, v) p[k] <<- v
        if (!is.na(chrs[i]) && chrs[i] > 0) set("chromosomes", if (chrs[i] >= 3) "3+" else as.character(chrs[i]))
        if (!is.na(unknown[i])) set("material", if (unknown[i]) "unknown" else "identified")
        if (isTRUE(neo[i])) set("neocentromere", "yes")
        if (isTRUE(ring[i])) set("shape", "ring")
        for (j in seq_len(nrow(pr))) if (pat_hit[[j]][i]) set(pr$key[j], pr$value[j])
        pairs_to_tag(p, key_order)
    }, character(1))
}

#' Add a Tags column to a derivative table
#'
#' One row per segment; the tag is worked out once per rebuilt chromosome.
#'
#' @param d Derivative_table (Sample ID, Fusion_ID, Chr, Type, Abnormality,
#'   Rebuilt, optional Neocentromere, ...)
#' @param rules tag rules (load_tag_rules())
#' @return d with a Tags column (unchanged when empty)
tag_derivative_table <- function(d, rules) {
    if (is.null(d) || NROW(d) == 0) return(d)
    d <- as.data.frame(d, stringsAsFactors = FALSE, check.names = FALSE)
    key <- paste(d[["Sample ID"]], d$Fusion_ID)
    first <- !duplicated(key)
    chrs <- tapply(d$Chr, key, function(x) length(unique(x[x != "?"])))
    unk <- tapply(d$Chr, key, function(x) any(x == "?"))
    neo <- if ("Neocentromere" %in% colnames(d)) tapply(d$Neocentromere, key, function(x) any(nchar(x) > 0)) else NULL
    k1 <- key[first]
    tags <- tag_chromosomes(d$Type[first], d$Abnormality[first], rules,
                            chrs = as.numeric(chrs[k1]), unknown = as.logical(unk[k1]),
                            neo = if (is.null(neo)) NA else as.logical(neo[k1]),
                            ring = grepl("ring", d$Rebuilt[first]))
    d$Tags <- tags[match(key, k1)]
    d
}

#' Value of one key in each tag string
#'
#' @param tags tag strings ("key=value;key=value...")
#' @param key tag key
#' @return character vector, NA where the key is absent
#' @examples
#' tag_value("event=t;group=exchange", "group")   # "exchange"
tag_value <- function(tags, key) {
    vapply(strsplit(as.character(tags), ";", fixed = TRUE), function(p) {
        kv <- strsplit(p, "=", fixed = TRUE)
        hit <- vapply(kv, function(x) length(x) == 2 && x[1] == key, logical(1))
        if (any(hit)) kv[[which(hit)[1]]][2] else NA_character_
    }, character(1))
}

#' Test tags for a key or a key=value
#'
#' @param tags tag strings
#' @param key tag key
#' @param value one or more values; NULL tests only that the key is present
#' @return logical vector
has_tag <- function(tags, key, value = NULL) {
    v <- tag_value(tags, key)
    if (is.null(value)) !is.na(v) else !is.na(v) & v %in% value
}

#' Graph colours section of the tag lookup document
#'
#' @param keys tag keys of the vocabulary
#' @param file saved colour table
#' @param original default colour table (marks each colour default or saved)
#' @return Markdown lines; empty when there is no colour table
#' @keywords internal
tag_color_section <- function(keys, file = "modules/fusion_tag_colors.tsv",
                              original = "modules/fusion_tag_colors_default.tsv") {
    f <- if (file.exists(file)) file else original
    if (!file.exists(f)) return(character(0))
    t <- utils::read.delim(f, colClasses = "character", quote = "", check.names = FALSE)
    o <- if (file.exists(original)) utils::read.delim(original, colClasses = "character", quote = "", check.names = FALSE) else t[0, ]
    src <- ifelse(paste(t$key, t$value, t$color) %in% paste(o$key, o$value, o$color), "default", "saved")
    c("", "## Graph colours", "",
      "The fusion graph and the ideograms colour each rebuilt chromosome by one key: `detail` by default,",
      "one value per legacy fusion type, each in the colour family of its group (exchange violet and blue,",
      "intrachromosomal green, copy change yellow, centromere red and orange, unidentified grey).",
      "`main.R --color-by group` shows the five groups, `--color-by event` or any key another level, and",
      "`--color-by type` the legacy fusion types. Colours set here:", "",
      "| Key | Value | Colour | Source |", "|---|---|---|---|",
      paste0("| ", t$key, " | `", t$value, "` | `", t$color, "` | ", src, " |"), "",
      "Values without a colour take the palette in the order the vocabulary declares them, so a value",
      "keeps its colour in every cohort; a chromosome without the key is grey (`none`).", "",
      "To change colours write a tab-separated file with the columns `key`, `value`, `color` (a name or",
      "`#RRGGBB`), and use it for one run with `main.R --colors my_colors.tsv`, or keep it with",
      "`main.R --save-colors my_colors.tsv`. In R: `set_fusion_colors(c(exchange = \"#1b9e77\"), key = \"group\")`",
      "(this session) or with `save = TRUE` (every run). `main.R --reset-colors --confirm` or",
      "`reset_fusion_colors(confirm = TRUE)` puts back the original colours and your saved colours are lost.")
}

#' Write the tag lookup document
#'
#' Every key and value, every descriptor and pattern rule, how the tags are
#' built, how to add rules, and the graph colours, as Markdown (main.R --tag-doc).
#'
#' @param rules tag rules (load_tag_rules())
#' @param file Markdown file to write
#' @return invisibly, file
tag_lookup_document <- function(rules, file) {
    md <- function(x) gsub("\\|", "\\\\|", x)
    v <- rules[rules$rule == "vocabulary", ]
    keys <- unique(v$key)
    out <- c("# CytoConverter fusion tag lookup", "",
             "Every rebuilt chromosome (Derivative_table and Breakpoint_table, column Tags) carries one tag:",
             "key=value pairs separated by `;`, for example", "",
             "    event=t;product=derivative;role=partner;chromosomes=2;centromeres=1;arms=segment;balance=balanced;copy=neutral;shape=linear;material=identified;group=exchange",
             "",
             "The pairs can be read in any order. In R: `tag_value(tags, \"event\")` returns one key's value,",
             "`has_tag(tags, \"centromeres\", \"2\")` tests a value. Values are matched as whole tokens, so `dic` never",
             "matches `idic`. On the command line, split on `;` and match `key=value` exactly.", "",
             "## How a tag is built", "",
             "1. Descriptor rules: the legacy descriptor (the `#...` part of Type, kept for the fusion graph colours) sets its pairs.",
             "2. Computed from the rebuilt chromosome: `chromosomes` (distinct chromosomes in its segments), `material`",
             "   (`unknown` when a segment is `?`), `neocentromere`, `shape` (`ring` for a ring).",
             "3. Pattern rules: a Perl regular expression on the abnormality as written sets a pair when it matches.",
             "",
             "Later steps replace earlier values of the same key. A descriptor with no rule gets `unmapped=yes`.", "",
             "## Keys and values", "")
    for (k in keys) {
        kd <- v$description[v$key == k & v$value == ""][1]
        out <- c(out, paste0("### ", k), "", if (!is.na(kd) && nchar(kd)) c(md(kd), "") else NULL,
                 "| Value | Meaning | Source |", "|---|---|---|")
        kv <- v[v$key == k & v$value != "", ]
        out <- c(out, if (nrow(kv)) paste0("| `", kv$value, "` | ", md(kv$description), " | ", kv$source, " |")
                      else "| (any declared value) | | |", "")
    }
    d <- rules[rules$rule == "descriptor", ]
    out <- c(out, "## Descriptor rules", "", "| Descriptor | Tag | Source |", "|---|---|---|")
    for (ds in unique(d$match)) {
        x <- d[d$match == ds, ]; x <- x[!duplicated(x$key, fromLast = TRUE), ]
        out <- c(out, paste0("| `", md(ds), "` | `", pairs_to_tag(stats::setNames(x$value, x$key), keys), "` | ",
                             paste(unique(x$source), collapse = ", "), " |"))
    }
    p <- rules[rules$rule == "pattern", ]
    out <- c(out, "", "## Pattern rules", "")
    out <- c(out, if (nrow(p) == 0) "None. Add them in a rules file (below)." else
        c("| Pattern (on the abnormality) | Sets | Meaning | Source |", "|---|---|---|---|",
          paste0("| `", md(p$match), "` | `", p$key, "=", p$value, "` | ", md(p$description), " | ", p$source, " |")))
    out <- c(out, "", "## Adding your own tags", "",
             "Write a tab-separated file with the columns `rule`, `match`, `key`, `value`, `description` and pass it",
             "to CytoConverter (`tag_rules = \"my_tags.tsv\"`, or `main.R --tag-rules my_tags.tsv`). Its rows add to",
             "the defaults; a descriptor row for a key the defaults set replaces that value.", "",
             "| rule | match | key | value | description |", "|---|---|---|---|---|",
             "| vocabulary | | fusion_gene | | named gene fusion |",
             "| vocabulary | | fusion_gene | BCR_ABL1 | BCR::ABL1 |",
             "| pattern | `t\\(9;22\\)\\(q34;q11` | fusion_gene | BCR_ABL1 | Philadelphia translocation |",
             "| descriptor | deletion | copy | loss | (replaces the default) |", "",
             "Keys and values may use letters, digits and `_ + . -`. Every pair a rule sets must be declared as",
             "vocabulary (by the defaults or by you); loading stops and lists the rows at fault otherwise.",
             "`main.R --tag-doc tags.md` writes this document for the rules in use.",
             "To keep your rules for every run, `main.R --add-tags my_tags.tsv` saves them into",
             "`modules/fusion_tag_rules.tsv`; `main.R --reset-tags --confirm` puts back the original rules",
             "(kept in `modules/fusion_tag_rules_default.tsv`) and your saved rules are lost.")
    out <- c(out, tag_color_section(keys))
    writeLines(out, file, useBytes = TRUE)
    invisible(file)
}

#' Recolour a fusion table by a tag key
#'
#' Type becomes "#<key>=<value>|chrom_N", so the fusion graph, the ideograms
#' and the cluster heatmap colour and label each chromosome by that key's value
#' (rows without the key get <key>=none).
#'
#' @param x Fusion_table, Derivative_table or Breakpoint_table with a Tags column
#' @param key tag key; NULL, "" or "type" keep the legacy types
#' @return x with Type rewritten; unchanged without a Tags column
retype_by_tag <- function(x, key) {
    if (is.null(x) || NROW(x) == 0 || is.null(key) || !nchar(key) || key == "type" || !"Tags" %in% colnames(x)) return(x)
    v <- tag_value(x$Tags, key); v[is.na(v)] <- "none"
    lab <- regmatches(x$Type, regexpr("\\|chrom_.*$", x$Type))
    suffix <- rep("", NROW(x)); suffix[grepl("\\|chrom_", x$Type)] <- lab
    x$Type <- paste0("#", key, "=", v, suffix)
    x
}

#' Filter a table by its tags
#'
#' Keeps the rows of any table with a Tags column (fusion, derivative,
#' breakpoint or alteration table) whose tags match \code{include} and none of
#' \code{exclude}. Filters are "key=value" strings or a named list
#' (\code{list(part = c("foreign", "deleted"))}). Values of the same key are
#' alternatives; different keys must all match.
#'
#' @param x table with a Tags column
#' @param include "key=value" strings or named list; NULL keeps every row
#' @param exclude "key=value" strings or named list of tags to drop; NULL
#'   drops none
#' @param keep return the logical vector instead of the rows
#' @return the rows of x that pass (or, with keep = TRUE, a logical vector)
#' @examples
#' \dontrun{
#' filter_tags(result$Fusion_table, "group=exchange")
#' filter_tags(result$Alteration_table, list(part = c("foreign", "deleted")))
#' filter_tags(result$Derivative_table, exclude = "balance=balanced")
#' }
filter_tags <- function(x, include = NULL, exclude = NULL, keep = FALSE) {
    as_list <- function(f) {
        if (is.null(f) || is.list(f)) return(f)
        f <- as.character(f); f <- f[nzchar(f)]
        kv <- strsplit(f, "=", fixed = TRUE)
        bad <- vapply(kv, length, integer(1)) != 2
        if (any(bad)) stop("tag filters are written key=value: ", paste(f[bad], collapse = ", "))
        split(vapply(kv, `[`, "", 2), vapply(kv, `[`, "", 1))
    }
    include <- as_list(include); exclude <- as_list(exclude)
    n <- NROW(x)
    tags <- if (n > 0 && "Tags" %in% colnames(x)) x$Tags else rep(NA_character_, n)
    ok <- rep(TRUE, n)
    for (k in names(include)) ok <- ok & has_tag(tags, k, include[[k]])
    for (k in names(exclude)) ok <- ok & !has_tag(tags, k, exclude[[k]])
    if (keep) return(ok)
    x[ok, , drop = FALSE]
}

#' Default filter of the highlighted parts
#'
#' The altered parts that the graphs highlight by default: translocated
#' material (balanced and unbalanced translocations), other foreign material,
#' deleted material, unknown material, inverted segments and multiplied
#' (duplicated, triplicated, quadruplicated, amplified) segments. Set
#' \code{options(cytoconverter.highlight_filter = ...)} to change it for a
#' session.
#'
#' @return "key=value" strings for filter_tags()
#' @examples
#' default_highlight_filter()
#' # only translocated and deleted material
#' options(cytoconverter.highlight_filter = c("part_group=translocated", "part=deleted"))
default_highlight_filter <- function() {
    f <- getOption("cytoconverter.highlight_filter")
    if (!is.null(f)) return(f)
    highlight_presets()$all
}

#' Ready-made highlight filters
#'
#' Named filters for the highlighted parts, for \code{--highlight-filter},
#' the web app and \code{highlight_filter()}:
#' \itemize{
#'   \item \code{all}: every altered part (the default)
#'   \item \code{translocations}: translocated material, balanced and unbalanced
#'   \item \code{balanced}: translocated material of balanced translocations
#'   \item \code{unbalanced}: material gained or lost: unbalanced translocated,
#'     deleted, multiplied and unknown material
#'   \item \code{copy_number}: material lost or repeated on the chromosome
#'     (deleted and multiplied: dup, trp, qdp, isochromosomes, amplification)
#'   \item \code{deletions}: deleted material
#'   \item \code{multiplied}: duplicated, triplicated, quadruplicated and
#'     amplified material (dup, trp, qdp, i(), idic)
#'   \item \code{foreign}: all material from another chromosome
#'     (translocated, inserted, dicentric partner) and unknown material
#'   \item \code{insertions}: inserted (foreign and unknown) material
#'   \item \code{inversions}: inverted segments
#'   \item \code{qualitative}: whole chromosomes changed in kind: rings,
#'     dicentric, tricentric, isochromosomes, acentric fragments and
#'     neocentromeres
#'   \item \code{rings}, \code{dicentrics} (dicentric and tricentric),
#'     \code{isochromosomes}, \code{fragments}, \code{neocentromeres}: one
#'     of these kinds each
#' }
#' Tags other than part and part_group (shape=ring, product=dicentric,
#' centromeres=2, detail=idic, event=r ...) pick whole chromosomes: see
#' filter_parts().
#'
#' @return named list of "key=value" filters
#' @examples
#' names(highlight_presets())
#' highlight_presets()$copy_number
highlight_presets <- function() {
    all <- c("part=translocated_balanced", "part=translocated_unbalanced", "part=foreign", "part=deleted",
             "part=unknown", "part=inverted", "part=duplicated", "part=triplicated", "part=quadruplicated",
             "part=amplified")
    list(all = all,
         translocations = "part_group=translocated",
         balanced = "part=translocated_balanced",
         unbalanced = c("part=translocated_unbalanced", "part=deleted", "part_group=multiplied", "part=unknown"),
         copy_number = c("part=deleted", "part_group=multiplied"),
         deletions = "part=deleted",
         multiplied = "part_group=multiplied",
         foreign = c("part_group=translocated", "part_group=inserted"),
         insertions = "part_group=inserted",
         inversions = "part=inverted",
         qualitative = c("shape=ring", "product=dicentric", "product=tricentric", "product=isochromosome",
                         "product=fragment", "neocentromere=yes"),
         rings = "shape=ring",
         dicentrics = c("product=dicentric", "product=tricentric"),
         isochromosomes = "product=isochromosome",
         fragments = "product=fragment",
         neocentromeres = "neocentromere=yes")
}

#' Build a highlight filter from preset names and tags
#'
#' @param x preset names (highlight_presets()) and "key=value" tags, in one
#'   vector or one string separated by commas or "+", e.g.
#'   "translocations,deletions" or "copy_number+part=inverted". "default"
#'   is default_highlight_filter(); "all" alone means every altered part and
#'   "none" no part.
#' @return "key=value" strings for filter_parts() (an empty vector for
#'   "none")
#' @examples
#' highlight_filter("translocations,deletions")
#' highlight_filter("copy_number+part=inverted")
highlight_filter <- function(x = "default") {
    x <- trimws(unlist(strsplit(as.character(x), "[,+]")))
    x <- x[nzchar(x)]
    if (length(x) == 0 || identical(tolower(x), "default")) return(default_highlight_filter())
    if (identical(tolower(x), "none")) return(character(0))
    p <- highlight_presets()
    out <- character(0)
    for (v in x) {
        if (tolower(v) == "default") out <- c(out, default_highlight_filter())
        else if (tolower(v) %in% names(p)) out <- c(out, p[[tolower(v)]])
        else if (grepl("=", v, fixed = TRUE)) out <- c(out, v)
        else stop("unknown highlight filter '", v, "': use ", paste(c("default", "none", names(p)), collapse = ", "),
                  " or key=value tags")
    }
    unique(out)
}

#' Apply a highlight filter to the altered parts
#'
#' Altered parts that do not pass \code{filter} are shown as context: their
#' part and part_group become "original" (also in Tags), so they keep their
#' place on the chromosome in grey. Deleted parts that do not pass are dropped,
#' since they are not on the chromosome.
#'
#' part and part_group tags pick parts. Any other tag of the rebuilt
#' chromosome (shape=ring, product=dicentric, centromeres=2, detail=idic ...)
#' picks whole chromosomes, for qualitative changes that alter no part: on a
#' chromosome that matches, every part on the chromosome that the part tags
#' do not pick is highlighted as the kind of chromosome (part = ring,
#' dicentric, tricentric, isochromosome, fragment, neocentromere ...; for
#' other tags key_value; part_group = whole_chromosome). Its deleted parts
#' are highlighted only when the part tags pick them.
#'
#' @param alterations Alteration_table
#' @param filter "key=value" strings or named list (filter_tags()); values of
#'   one key are alternatives, and a part passes if it matches any key (so
#'   "part=foreign" and "part_group=multiplied" can be combined). NULL keeps
#'   every part.
#' @return alterations with the parts outside the filter shown as original
#' @examples
#' \dontrun{
#' at <- filter_parts(result$Alteration_table)            # default filter
#' at <- filter_parts(result$Alteration_table, NULL)      # every part
#' at <- filter_parts(result$Alteration_table, "part_group=multiplied")
#' }
filter_parts <- function(alterations, filter = default_highlight_filter()) {
    if (is.null(alterations) || NROW(alterations) == 0 || is.null(filter)) return(alterations)
    a <- as.data.frame(alterations, stringsAsFactors = FALSE, check.names = FALSE)
    if (!"Tags" %in% colnames(a)) a$Tags <- paste0("part=", a$Part, ";part_group=", a$Part_group)
    if (!is.list(filter)) {
        filter <- as.character(filter); filter <- filter[nzchar(filter)]
        filter <- if (length(filter)) {
            kv <- strsplit(filter, "=", fixed = TRUE)
            split(vapply(kv, `[`, "", 2), vapply(kv, `[`, "", 1))
        } else list()
    }
    part_keys <- intersect(names(filter), c("part", "part_group"))
    chrom_keys <- setdiff(names(filter), part_keys)
    passes <- function(tags) {
        p <- rep(FALSE, length(tags))
        for (k in part_keys) p <- p | has_tag(tags, k, filter[[k]])
        p
    }
    # the kind of chromosome that a whole-chromosome tag picked (NA: none)
    kind <- rep(NA_character_, nrow(a))
    for (k in chrom_keys) {
        v <- tag_value(a$Tags, k)
        hit <- is.na(kind) & !is.na(v) & v %in% filter[[k]]
        kind[hit] <- chromosome_kind(k, v[hit])
    }
    keep <- !(a$Part == "deleted" & !passes(a$Tags))
    a <- a[keep, , drop = FALSE]; kind <- kind[keep]
    p <- passes(a$Tags)
    whole <- !is.na(kind) & !p
    off <- a$Part != "original" & !p & !whole
    set_part <- function(a, w, part, group) {
        a$Part[w] <- part; a$Part_group[w] <- group
        a$Tags[w] <- mapply(function(t, pt, g) sub("(^|;)part_group=[^;]*", paste0("\\1part_group=", g),
                                                   sub("(^|;)part=[^;]*", paste0("\\1part=", pt), t)),
                            a$Tags[w], part, group, USE.NAMES = FALSE)
        a
    }
    if (any(off)) a <- set_part(a, off, "original", "original")
    if (any(whole)) a <- set_part(a, whole, kind[whole], "whole_chromosome")
    rownames(a) <- NULL
    a
}

#' Part name for a whole chromosome picked by a tag
#'
#' @param key,value the tag that picked the chromosome
#' @return ring, dicentric, tricentric, isochromosome, fragment,
#'   neocentromere, derivative, rearranged_chromosome, or key_value
#' @examples
#' chromosome_kind("shape", "ring")
#' chromosome_kind("centromeres", "2")
chromosome_kind <- function(key, value) {
    known <- c(shape.ring = "ring", product.ring = "ring", product.dicentric = "dicentric",
               product.tricentric = "tricentric", product.isochromosome = "isochromosome",
               product.fragment = "fragment", product.derivative = "derivative",
               product.rearranged = "rearranged_chromosome", neocentromere.yes = "neocentromere",
               centromeres.0 = "fragment", centromeres.2 = "dicentric", centromeres.3 = "tricentric",
               detail.r = "ring", detail.dicr = "ring", detail.trcr = "ring", detail.dic = "dicentric",
               detail.idic = "dicentric", detail.trc = "tricentric", detail.i = "isochromosome",
               detail.der_i = "isochromosome", detail.ider = "isochromosome", detail.neo = "neocentromere",
               event.r = "ring", event.dicr = "ring", event.trcr = "ring", event.dic = "dicentric",
               event.idic = "dicentric", event.trc = "tricentric", event.i = "isochromosome",
               event.ider = "isochromosome", event.neo = "neocentromere")
    k <- paste(key, value, sep = ".")
    out <- unname(known[k])
    ifelse(is.na(out), paste(key, value, sep = "_"), out)
}

#' Table of altered parts for the fusion graph
#'
#' Turns the Alteration_table into a fusion-graph table whose Type is
#' "#<key>=<value>|chrom_N", so the graph colours each part by its tag: the
#' altered parts that pass the highlight filter (translocated, foreign,
#' deleted ... material) in their own colours and the original material of the
#' main chromosome in grey, drawn first so the altered parts lie on top.
#' Deleted parts are drawn where the material is missing on the main
#' chromosome. Unknown material has no coordinates and is left out.
#'
#' @param alterations Alteration_table (with Tags)
#' @param key "part" (default) or "part_group"
#' @param original keep the original material (grey context); FALSE draws only
#'   the altered parts
#' @param filter which altered parts to highlight (filter_parts()); the
#'   others are drawn as original material. Default default_highlight_filter()
#'   (every altered part); NULL also highlights every part.
#' @return data frame (Sample ID, Chr, Start, End, Type, Tags), or NULL when
#'   there are no parts
highlight_table <- function(alterations, key = "part", original = TRUE, filter = default_highlight_filter()) {
    if (is.null(alterations) || NROW(alterations) == 0) return(NULL)
    a <- filter_parts(as.data.frame(alterations, stringsAsFactors = FALSE, check.names = FALSE), filter)
    a <- a[a$Chr != "?", , drop = FALSE]
    if (!original) a <- a[a$Part != "original", , drop = FALSE]
    if (nrow(a) == 0) return(NULL)
    a <- a[order(a$Part != "original"), , drop = FALSE]
    out <- retype_by_tag(a[, c("Sample ID", "Chr", "Start", "End", "Type", "Tags")], key)
    rownames(out) <- NULL
    out
}

#' Copy the tags of the rebuilt chromosomes onto a fusion table
#'
#' Rows are matched by Sample ID and the chromosome label of Type ("|chrom_N"
#' is chromosome fus_N of the derivative table).
#'
#' @param ft Fusion_table
#' @param derivatives tagged Derivative_table
#' @return ft with a Tags column; unchanged when either table is empty or
#'   derivatives has no Tags
tags_for_fusion_table <- function(ft, derivatives) {
    if (is.null(ft) || NROW(ft) == 0 || is.null(derivatives) || !"Tags" %in% colnames(derivatives)) return(ft)
    n <- sub("^.*\\|chrom_", "", ft$Type)
    dk <- paste(derivatives[["Sample ID"]], derivatives$Fusion_ID)
    ft$Tags <- derivatives$Tags[match(paste(ft[["Sample ID"]], paste0("fus_", n)), dk)]
    ft
}
