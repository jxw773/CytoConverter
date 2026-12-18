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

active_rules_file <- function(file = default_rules_file) {
    if (!file.exists(file)) file.copy(original_rules_file, file)
    file
}

#' Save rules into the active rules file, so they apply to every later run.
#' They are checked against the vocabulary first; nothing is written if any
#' row is at fault. Returns the active file.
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

#' Put the original rules back. Every rule added since (descriptor, pattern
#' and vocabulary rows saved with add_tag_rules or by editing the file) is
#' lost, so it only runs with confirm = TRUE; the replaced file is kept as
#' <file>.before_reset.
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

#' Rows of the active rules that the original rules do not have (the user's)
user_tag_rules <- function(file = default_rules_file) {
    a <- read_rules(active_rules_file(file)); o <- read_rules(original_rules_file)
    a[!paste(a$rule, a$match, a$key, a$value) %in% paste(o$rule, o$match, o$key, o$value), , drop = FALSE]
}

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

#' Load the default rules plus a user's rules (file path or data.frame)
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

# pairs (named character vector) -> tag string in vocabulary key order
pairs_to_tag <- function(p, key_order) {
    p <- p[nchar(p) > 0]
    o <- order(match(names(p), key_order), names(p))
    paste0(names(p)[o], "=", p[o], collapse = ";")
}

#' Tags for rebuilt chromosomes
#' @param type legacy Type ("#deletion|chrom_1")
#' @param abnormality the abnormality as written
#' @param chrs,unknown,neo,ring per chromosome: number of distinct
#'   chromosomes, has a ? segment, has a neocentromere, is a ring (NA: not computed)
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

#' Add a Tags column to a derivative table (one row per segment; the tag is
#' worked out once per rebuilt chromosome)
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

#' Tag lookup: the value of one key for each tag string (NA when absent)
tag_value <- function(tags, key) {
    vapply(strsplit(as.character(tags), ";", fixed = TRUE), function(p) {
        kv <- strsplit(p, "=", fixed = TRUE)
        hit <- vapply(kv, function(x) length(x) == 2 && x[1] == key, logical(1))
        if (any(hit)) kv[[which(hit)[1]]][2] else NA_character_
    }, character(1))
}

#' TRUE where the tag has key=value (value NULL: has the key at all)
has_tag <- function(tags, key, value = NULL) {
    v <- tag_value(tags, key)
    if (is.null(value)) !is.na(v) else !is.na(v) & v %in% value
}

# colours of the fusion graph and ideograms, for the lookup document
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

#' Write the lookup document: every key and value, every descriptor and
#' pattern rule, how the tags are built and how to add rules (Markdown)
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

#' Recolour by a tag key: Type becomes "#<key>=<value>|chrom_N", so the fusion
#' graph, the ideograms and the cluster heatmap colour and label each
#' chromosome by that key's value (rows without the key get <key>=none).
#' Needs the Tags column; the table is returned unchanged without it.
retype_by_tag <- function(x, key) {
    if (is.null(x) || NROW(x) == 0 || is.null(key) || !nchar(key) || key == "type" || !"Tags" %in% colnames(x)) return(x)
    v <- tag_value(x$Tags, key); v[is.na(v)] <- "none"
    lab <- regmatches(x$Type, regexpr("\\|chrom_.*$", x$Type))
    suffix <- rep("", NROW(x)); suffix[grepl("\\|chrom_", x$Type)] <- lab
    x$Type <- paste0("#", key, "=", v, suffix)
    x
}

#' Tags for a table keyed by Sample ID and the chromosome label of Type
#' ("|chrom_N" is chromosome fus_N of the derivative table)
tags_for_fusion_table <- function(ft, derivatives) {
    if (is.null(ft) || NROW(ft) == 0 || is.null(derivatives) || !"Tags" %in% colnames(derivatives)) return(ft)
    n <- sub("^.*\\|chrom_", "", ft$Type)
    dk <- paste(derivatives[["Sample ID"]], derivatives$Fusion_ID)
    ft$Tags <- derivatives$Tags[match(paste(ft[["Sample ID"]], paste0("fus_", n)), dk)]
    ft
}
