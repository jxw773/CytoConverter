#!/usr/bin/env Rscript
#
# Fusion validation for CytoConverter
#
# Runs CytoConverter (count_fusions = TRUE) on the example corpora in this
# folder and checks, for every clone:
#
#   rebuild    every abnormal chromosome in Derivative_table can be rebuilt:
#              segments numbered 1..n, inside the chromosome, Start < End, a
#              long form (Rebuilt) present, and every Fusion_table row carries
#              a "#tag|chrom_N" label that points at one of those chromosomes
#   duplicate  no reference segment appears twice in one chromosome unless the
#              abnormality really duplicates it (dup, trp, qdp, i, ider, idic,
#              same-chromosome insertion), and no Fusion_table row is repeated
#   copynumber the copy number implied by the rebuilt chromosomes (plus whole
#              chromosome gains and losses) matches the gain/loss table, on
#              autosomes, for single-clone karyotypes without unknown material
#   fusion     (gene corpus only) a junction joins the chromosomes named in the
#              abnormality, so the qualitative fusion is extracted
#
# Usage, from the repository root:
#   Rscript tests/fusion_validation/validate_fusions.R            # all corpora
#   Rscript tests/fusion_validation/validate_fusions.R file.tsv   # one corpus
#
# Corpus files are tab separated with columns id and karyotype (more columns
# are carried into the report). Reports are written to
# tests/fusion_validation/results/ (or the folder in CC_RESULTS), with the
# gain/loss rows of each corpus in <corpus>_gainloss.tsv.

options(scipen = 999, warn = 1)

here <- "tests/fusion_validation"
args <- commandArgs(trailingOnly = TRUE)
corpora <- if (length(args) > 0) args else file.path(here, c(
    "mitelman_signatures.tsv", "mitelman_gene_fusions.tsv",
    "mitelman_complex.tsv", "fish_examples.tsv"
))
build <- Sys.getenv("CC_BUILD", "GRCh38")

mod_cytoconverter <- modules::use("modules/cytoconverter.R")
mod_fusionpaths <- modules::use("modules/fusionpaths.R")

ref_file <- c(GRCh38 = "Builds/cytoBand_GRCh38.txt", hg19 = "Builds/cytoBand_hg19.txt",
              hg18 = "Builds/cytoBand_hg18.txt", hg17 = "Builds/cytoBand_hg17.txt")[[build]]
cyto_ref <- sapply(as.data.frame(utils::read.delim(ref_file, header = FALSE)), as.character)
bidx <- mod_fusionpaths$make_band_index(cyto_ref)
chr_len <- sapply(bidx, function(b) max(b$end))

# abnormalities that really put the same reference segment twice on one
# chromosome: duplications, isochromosomes, recombinants, and rearrangements
# between two homologs of the same chromosome (t(1;1), tas(21;21), ins(3;3) ...)
real_dup <- "(^|[^a-z])(dup|trp|qdp|i|ider|idic|rec)\\(|ins\\([0-9XY]+\\)\\(|\\(([0-9XY]+;)*([0-9XY]+);([0-9XY]+;)*\\4[;)]"

#' Data frame or NULL
#'
#' @param x matrix, data frame or NULL
#' @return x as a data frame (names kept), NULL for NULL
#' @noRd
as_df <- function(x) {
    if (is.null(x)) return(NULL)
    x <- as.data.frame(x, stringsAsFactors = FALSE, check.names = FALSE)
    x
}

# ---- copy number from the rebuilt chromosomes --------------------------------

#' Whole-chromosome gains and losses of a karyotype
#'
#' @param karyotype karyotype string
#' @return named numeric vector, +1 per gained and -1 per lost copy, named by chromosome
#' @noRd
whole_changes <- function(karyotype) {
    comps <- strsplit(karyotype, ",")[[1]][-1]
    out <- c()
    for (cmp in comps) {
        m <- regmatches(cmp, regexec("^([+-])([0-9]+|X|Y)([xX]([0-9]+))?c?$", cmp))[[1]]
        if (length(m) > 0) {
            k <- if (m[5] != "") as.numeric(m[5]) else 1
            out <- c(out, stats::setNames(rep(if (m[2] == "+") 1 else -1, k), rep(m[3], k)))
        }
    }
    out
}

#' Piecewise-constant copy-number change on one chromosome
#'
#' @param starts,ends interval ends in bp
#' @param weights copy change of each interval
#' @param L chromosome length
#' @return data frame of start, end, delta covering 0..L
#' @noRd
step_profile <- function(starts, ends, weights, L) {
    br <- sort(unique(c(0, L, starts, ends)))
    br <- br[br >= 0 & br <= L]
    v <- numeric(length(br) - 1)
    for (k in seq_along(starts)) {
        hit <- br[-length(br)] >= starts[k] & br[-1] <= ends[k]
        v[hit] <- v[hit] + weights[k]
    }
    data.frame(start = br[-length(br)], end = br[-1], delta = v)
}

#' Compare the copy number of the rebuilt chromosomes with the gain/loss output
#'
#' @param der the clone's Derivative_table rows
#' @param gl the clone's gain/loss rows
#' @param karyotype the clone's karyotype (for whole-chromosome changes)
#' @return character vector of mismatches ("chr5:...-... paths -1, gain/loss +0"), empty when they agree
#' @noRd
cn_compare <- function(der, gl, karyotype) {
    whole <- whole_changes(karyotype)
    autos <- as.character(1:22)
    issues <- character(0)
    for (c in autos) {
        L <- chr_len[[c]]
        s <- c(); e <- c(); w <- c()
        if (!is.null(der) && nrow(der) > 0) {
            d <- der[der$Chr == paste0("chr", c), , drop = FALSE]
            if (nrow(d) > 0) {
                s <- c(s, as.numeric(d$Start)); e <- c(e, as.numeric(d$End)); w <- c(w, as.numeric(d$Copies))
            }
            reps <- unique(der[, c("Fusion_ID", "Replaces", "Copies")])
            n_rep <- sum(sapply(seq_len(nrow(reps)), function(k) {
                sum(strsplit(reps$Replaces[k], ";")[[1]] == c) * as.numeric(reps$Copies[k])
            }))
            if (n_rep > 0) { s <- c(s, 0); e <- c(e, L); w <- c(w, -n_rep) }
        }
        if (c %in% names(whole)) { s <- c(s, 0); e <- c(e, L); w <- c(w, sum(whole[names(whole) == c])) }
        model <- step_profile(s, e, w, L)
        g <- gl[gl$Chr == paste0("chr", c), , drop = FALSE]
        obs <- step_profile(as.numeric(g$Start), as.numeric(g$End),
                            ifelse(g$Type == "Gain", 1, -1), L)
        br <- sort(unique(c(model$start, model$end, obs$start, obs$end)))
        for (k in seq_len(length(br) - 1)) {
            mid <- (br[k] + br[k + 1]) / 2
            mv <- model$delta[model$start <= mid & model$end > mid]
            ov <- obs$delta[obs$start <= mid & obs$end > mid]
            if (length(mv) && length(ov) && mv != ov) {
                issues <- c(issues, sprintf("chr%s:%s-%s paths %+d, gain/loss %+d", c, br[k], br[k + 1], mv, ov))
            }
        }
    }
    issues
}

#' Bands written in an abnormality
#'
#' @param abnormality one abnormality, e.g. "t(9;22)(q34;q11.2)"
#' @return list chromosome -> band tokens
#' @noRd
typed_bands <- function(abnormality) {
    pc <- mod_fusionpaths$parse_component(abnormality)
    out <- list()
    for (o in pc$ops) {
        if (is.null(o$bands) || length(o$bands) != length(o$chrs)) next
        for (k in seq_along(o$chrs)) {
            out[[o$chrs[k]]] <- c(out[[o$chrs[k]]], mod_fusionpaths$split_bands(o$bands[k]))
        }
    }
    out
}

#' Is an overlap only a band-convention artefact?
#'
#' TRUE when an overlap [s, e) on chr lies inside one band that the abnormality
#' names: an inserted piece includes its named bands, a single break gives the
#' band to the distal side; not a duplicated chromosome segment.
#'
#' @param abnormality the abnormality as written
#' @param chr chromosome
#' @param s,e overlap in bp
#' @return TRUE or FALSE
#' @noRd
band_edge_overlap <- function(abnormality, chr, s, e) {
    tb <- typed_bands(abnormality)[[chr]]
    for (b in unique(tb)) {
        iv <- tryCatch(mod_fusionpaths$interval_pos(bidx, chr, b, b), error = function(x) NULL)
        if (!is.null(iv) && s >= iv[1] && e <= iv[2]) return(TRUE)
    }
    FALSE
}

# ---- checks per clone ---------------------------------------------------------

#' Run every validation check on one clone
#'
#' @param id clone id
#' @param der,fus,junc,notes the run's Derivative_table, Fusion_table,
#'   Fusion_junctions and Fusion_notes
#' @param gl the run's gain/loss result
#' @param errs the run's Error_log
#' @param karyotype the clone's karyotype
#' @param gene_fusion expected gene fusion from the source (e.g. "BCR::ABL1"), or NA
#' @return list of check results: clone, derivatives, junctions, rebuild,
#'   duplicate, copynumber, fusion, gainloss_error, notes, detail, rebuilt
#' @noRd
check_clone <- function(id, der, fus, junc, notes, gl, errs, karyotype, gene_fusion) {
    r <- list(clone = id, derivatives = 0, junctions = 0, rebuild = "pass",
              duplicate = "pass", copynumber = "not checked", fusion = "",
              gainloss_error = "", notes = "", detail = "", rebuilt = "")
    if (!is.null(errs) && nrow(errs) > 0) {
        e <- errs[errs[, 1] == id & grepl("^Error", errs[, 3]), 3]
        if (length(e)) r$gainloss_error <- e[1]
    }
    if (!is.null(notes) && nrow(notes) > 0) {
        n <- notes[notes[["Sample ID"]] == id, , drop = FALSE]
        if (nrow(n)) r$notes <- paste(paste0(n$Abnormality, ": ", n$Note), collapse = " | ")
    }
    d <- if (!is.null(der)) der[der[["Sample ID"]] == id, , drop = FALSE] else NULL
    detail <- character(0)
    if (!is.null(d) && nrow(d) > 0) {
        d$Start <- as.numeric(d$Start); d$End <- as.numeric(d$End)
        r$derivatives <- length(unique(d$Fusion_ID))
        r$rebuilt <- paste(unique(paste0(d$Abnormality, " = ", d$Rebuilt)), collapse = " | ")
        for (f in unique(d$Fusion_ID)) {
            x <- d[d$Fusion_ID == f, , drop = FALSE]
            known <- x$Chr != "?"
            ln <- chr_len[gsub("^chr", "", x$Chr[known])]
            ok <- identical(as.integer(x$Segment), seq_len(nrow(x))) &&
                all(x$Start[known] < x$End[known]) && all(x$Start[known] >= 0) &&
                all(x$End[known] <= ln) && all(nchar(x$Rebuilt) > 0) &&
                length(unique(x$Type)) == 1 && grepl("^#.+\\|chrom_[0-9]+$", x$Type[1])
            if (!ok) { r$rebuild <- "FAIL"; detail <- c(detail, paste(f, "cannot be rebuilt")) }
            # same reference bases twice on one chromosome?
            y <- x[known, , drop = FALSE]
            if (nrow(y) > 1) {
                twice <- FALSE; edge_only <- TRUE
                for (a in 1:(nrow(y) - 1)) for (b in (a + 1):nrow(y)) {
                    os <- max(y$Start[a], y$Start[b]); oe <- min(y$End[a], y$End[b])
                    if (y$Chr[a] == y$Chr[b] && oe > os) {
                        twice <- TRUE
                        if (!band_edge_overlap(x$Abnormality[1], sub("^chr", "", y$Chr[a]), os, oe)) edge_only <- FALSE
                    }
                }
                if (twice && edge_only && !grepl(real_dup, x$Abnormality[1], perl = TRUE)) {
                    if (!grepl("FAIL", r$duplicate)) r$duplicate <- "pass (one breakpoint band counted on both sides)"
                    detail <- c(detail, paste(f, "repeats only a breakpoint band"))
                } else if (twice) {
                    if (grepl(real_dup, x$Abnormality[1], perl = TRUE)) {
                        if (r$duplicate == "pass") r$duplicate <- "pass (real duplication)"
                    } else {
                        r$duplicate <- "FAIL"
                        detail <- c(detail, paste(f, x$Abnormality[1], "lists a segment twice"))
                    }
                }
            }
        }
        # Fusion_table rows must map back to the derivative rows
        ft <- if (!is.null(fus)) fus[fus[["Sample ID"]] == id, , drop = FALSE] else NULL
        if (is.null(ft) || nrow(ft) != sum(d$Chr != "?")) {
            r$rebuild <- "FAIL"; detail <- c(detail, "Fusion_table rows do not match derivative segments")
        } else if (any(duplicated(ft)) && !grepl(real_dup, paste(d$Abnormality, collapse = " "), perl = TRUE) &&
                   !grepl("breakpoint band", r$duplicate)) {
            r$duplicate <- "FAIL"; detail <- c(detail, "Fusion_table has repeated rows")
        }
    }
    j <- if (!is.null(junc)) junc[junc[["Sample ID"]] == id, , drop = FALSE] else NULL
    if (!is.null(j)) r$junctions <- nrow(j)
    # copy number
    single_clone <- !grepl("/|idem|sl|sdl|~|-[0-9]+,|<", karyotype) &&
        !grepl("mar|add|\\?|inc|hsr|dmin", karyotype)
    count <- suppressWarnings(as.numeric(strsplit(karyotype, ",")[[1]][1]))
    if (!single_clone || is.na(count) || count > 57) {
        r$copynumber <- "not checked (clones, polyploid or unknown material)"
    } else if (!is.null(errs) && any(errs[, 1] == id & grepl("gains and losses are not given", errs[, 3]))) {
        r$copynumber <- "not checked (unclear derivative, reported as partly read)"
    } else if (nchar(r$notes) > 0) {
        r$copynumber <- "not checked (abnormality not rebuilt)"
    } else if (nchar(r$gainloss_error) > 0) {
        r$copynumber <- "not checked (gain/loss engine error)"
    } else {
        g <- if (!is.null(gl)) gl[gl[["Sample ID"]] == id, , drop = FALSE] else data.frame()
        if (nrow(g) == 0) g <- data.frame(Chr = character(0), Start = numeric(0), End = numeric(0), Type = character(0))
        # constitutional changes ("c") are left out of the gains and losses
        iss <- cn_compare(if (is.null(d)) d else d[!grepl("\\)c$", d$Abnormality), , drop = FALSE], g, karyotype)
        if (length(iss) == 0) r$copynumber <- "pass" else {
            r$copynumber <- "MISMATCH"
            detail <- c(detail, iss)
        }
    }
    # gene fusion extraction
    if (!is.na(gene_fusion) && nchar(gene_fusion) > 0 && grepl("::", gene_fusion) && !grepl("^\\+", gene_fusion)) {
        abn <- sub("^[0-9]+,[XY]+,", "", karyotype)
        groups <- regmatches(abn, gregexpr("[a-z]+\\(([0-9XY;]+)\\)", abn))[[1]]
        chrs <- unique(paste0("chr", unlist(strsplit(gsub("^[a-z]+\\(|\\)$", "", groups), ";"))))
        if (is.null(j) || nrow(j) == 0) {
            r$fusion <- if (nchar(r$notes) > 0) "not rebuilt" else "no junction at band resolution"
        } else {
            inter <- any(j$Chr_A %in% chrs & j$Chr_B %in% chrs)
            r$fusion <- if (inter) paste("pass:", paste(unique(j$Junction), collapse = ", ")) else
                paste("FAIL: junctions", paste(unique(j$Junction), collapse = ", "))
        }
    }
    r$detail <- paste(detail, collapse = " | ")
    as.data.frame(r, stringsAsFactors = FALSE)
}

# ---- run ----------------------------------------------------------------------

out_dir <- Sys.getenv("CC_RESULTS", file.path(here, "results"))
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
summary_lines <- c("# Fusion validation summary", "",
                   paste0("Build: ", build, ". Generated by tests/fusion_validation/validate_fusions.R."), "")

for (cf in corpora) {
    corpus <- utils::read.delim(cf, header = TRUE, sep = "\t", quote = "", stringsAsFactors = FALSE,
                                check.names = FALSE)
    input <- as.matrix(corpus[, c("id", "karyotype")])
    res <- suppressWarnings(utils::capture.output(
        out <- mod_cytoconverter$CytoConverter(input, build = build, constitutional = FALSE,
                                               guess = TRUE, count_fusions = TRUE)
    ))
    der <- as_df(out$Derivative_table); fus <- as_df(out$Fusion_table)
    junc <- as_df(out$Fusion_junctions); notes <- as_df(out$Fusion_notes)
    gl <- as_df(out$Result); errs <- as.matrix(out$Error_log)
    if (!is.null(gl) && nrow(gl) > 0) colnames(gl)[1:5] <- c("Sample ID", "Chr", "Start", "End", "Type")
    rows <- list()
    for (k in seq_len(nrow(corpus))) {
        kid <- corpus$id[k]
        clones <- strsplit(corpus$karyotype[k], "/")[[1]]
        for (ci in seq_along(clones)) {
            cid <- paste0(kid, "_", ci)
            rr <- check_clone(cid, der, fus, junc, notes, gl, errs, corpus$karyotype[k],
                              if ("gene_fusion" %in% names(corpus)) corpus$gene_fusion[k] else NA)
            rows[[length(rows) + 1]] <- cbind(id = kid, karyotype = corpus$karyotype[k], rr)
        }
    }
    rep <- do.call(rbind, rows)
    name <- sub("\\.tsv$", "", basename(cf))
    if (!is.null(gl)) utils::write.table(gl, file.path(out_dir, paste0(name, "_gainloss.tsv")),
                                         sep = "\t", quote = FALSE, row.names = FALSE)
    utils::write.table(rep, file.path(out_dir, paste0(name, "_report.tsv")),
                       sep = "\t", quote = FALSE, row.names = FALSE)
    tab <- function(col) {
        v <- sub(":.*$", "", rep[[col]]); v <- sub(" \\(.*$", "", v); v[v == ""] <- "n/a"
        paste(paste0(names(table(v)), " ", as.integer(table(v))), collapse = ", ")
    }
    summary_lines <- c(summary_lines, paste0("## ", name), "",
        paste0("- karyotypes: ", nrow(corpus), ", clones: ", nrow(rep)),
        paste0("- clones with rebuilt chromosomes: ", sum(rep$derivatives > 0),
               " (", sum(rep$derivatives), " chromosomes, ", sum(rep$junctions), " junctions)"),
        paste0("- abnormalities not rebuilt (see notes column): ", sum(nchar(rep$notes) > 0), " clones"),
        paste0("- gain/loss engine errors: ", sum(nchar(rep$gainloss_error) > 0), " clones"),
        paste0("- rebuild: ", tab("rebuild")),
        paste0("- duplicate: ", tab("duplicate")),
        paste0("- copy number vs gain/loss: ", tab("copynumber")),
        if (any(nchar(rep$fusion) > 0)) paste0("- gene fusion junction: ", tab("fusion")) else NULL,
        "")
    cat(name, "done\n")
}
writeLines(summary_lines, file.path(out_dir, "SUMMARY.md"))
cat(summary_lines, sep = "\n")
