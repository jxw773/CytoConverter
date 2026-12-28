#!/usr/bin/env Rscript
#
# Pass/fail tests for CytoConverter. From the repository root:
#
#   Rscript tests/run_tests.R            everything (about two minutes)
#   Rscript tests/run_tests.R --quick    without the Mitelman corpora
#   Rscript tests/run_tests.R --update   run the corpora and accept their results
#
# Stops with exit status 1 when a test fails.
#
#   gain/loss   tests/regression/gain_loss.tsv: karyotypes with the rows they
#               must give. A reason in the "known" column marks a wrong result
#               that is not fixed yet: it is listed, but does not fail the run.
#   status      tests/regression/status.tsv: the reading status of a clone and
#               words its message must hold
#   programs    main.R, the parallel wrapper and the web app's files
#   corpora     638 karyotypes from tests/fusion_validation: every gain/loss
#               row must match the stored results, and no check that passed may
#               stop passing. After an intended change, look at the difference
#               and run with --update.

args <- commandArgs(trailingOnly = TRUE)
if (!file.exists("modules/cytoconverter.R")) stop("run this from the repository root")
options(cytoconverter.debug = FALSE, scipen = 999)
mod_cytoconverter <- modules::use("modules/cytoconverter.R")

failed <- 0; passed <- 0; known <- 0
#' Record one test
#'
#' @param name what was tested
#' @param ok TRUE when it passed
#' @param detail lines printed when it did not
#' @param reason why a wrong result is expected, or ""
#' @noRd
check <- function(name, ok, detail = "", reason = "") {
    if (isTRUE(ok)) {
        passed <<- passed + 1
        if (nzchar(reason)) cat("now right: ", name, " (clear its \"known\" column)\n", sep = "")
    } else if (nzchar(reason)) {
        known <<- known + 1
        cat("known:     ", name, "\n           ", reason, "\n", sep = "")
    } else {
        failed <<- failed + 1
        cat("FAIL:      ", name, "\n", paste0("           ", detail, "\n"), sep = "")
    }
}
read_tsv <- function(f) utils::read.delim(f, quote = "", colClasses = "character", na.strings = character(0), check.names = FALSE)
run <- function(...) {
    utils::capture.output(r <- suppressWarnings(mod_cytoconverter$CytoConverter(..., constitutional = FALSE, guess = TRUE)))
    r
}
#' Result rows as sorted text, "Loss chr5:67400000-160500000"
#' @noRd
as_text <- function(r, clone = FALSE) {
    r <- as.data.frame(r, stringsAsFactors = FALSE)
    if (nrow(r) == 0) return(character(0))
    sort(paste0(if (clone) paste0(r[[1]], " "), r[[5]], " ", r[[2]], ":", as.integer(r[[3]]), "-", as.integer(r[[4]])), method = "radix")
}

cat("gain/loss\n")
cases <- read_tsv("tests/regression/gain_loss.tsv")
for (k in seq_len(nrow(cases))) {
    x <- cases[k, ]
    got <- tryCatch(as_text(run(cbind(x$id, x$karyotype), build = x$build, ploidy_baseline = x$ploidy)$Result),
                    error = function(e) paste("stopped:", conditionMessage(e)))
    want <- sort(trimws(strsplit(x$expected, ";")[[1]]), method = "radix")
    check(paste(x$karyotype, if (x$ploidy != "2n") "(own ploidy)"), identical(got, want),
          c(paste("expected:", paste(want, collapse = "; ")), paste("got:     ", paste(got, collapse = "; "))), x$known)
}

cat("status\n")
cases <- read_tsv("tests/regression/status.tsv")
for (k in seq_len(nrow(cases))) {
    x <- cases[k, ]
    r <- tryCatch(run(cbind(x$id, x$karyotype)), error = function(e) NULL)
    s <- r$Status_table
    n <- as.integer(x$clone)
    ok <- !is.null(s) && nrow(s) >= n && s$Status[n] == x$status &&
        (if (nzchar(x$message)) grepl(x$message, s$Message[n], fixed = TRUE) else !nzchar(s$Message[n]))
    check(x$karyotype, ok, c(paste0("expected: ", x$status, ", ", x$message),
                             paste0("got:      ", s$Status[n], ", ", s$Message[n])))
    # a clone that was not read must never pass in silence
    if (x$status %in% c("partly read", "failed") && nzchar(x$karyotype))
        check(paste(x$karyotype, "is in the error log"), NROW(r$Error_log) > 0)
}

cat("programs\n")
tmp <- tempfile("cc_tests"); dir.create(tmp)
rscript <- file.path(R.home("bin"), "Rscript")
one <- file.path(tmp, "one.tsv"); two <- file.path(tmp, "two.tsv")
system2(rscript, c("main.R", "-i", "cyto_example.txt", "-o", one, "-f", "-q"), stdout = FALSE, stderr = FALSE)
check("main.R writes results, status and fusion tables",
      all(file.exists(one, file.path(tmp, paste0("one", c("_status", "_fusion_table", "_derivatives"), ".tsv")))))
path <- Sys.getenv("PATH")
Sys.setenv(PATH = paste(R.home("bin"), path, sep = ":"))
system2("./cytoconverter", c("--input", "cyto_example.txt", "--threads", "2", "--output", two, "--log", file.path(tmp, "two.log")),
        stdout = FALSE, stderr = FALSE)
Sys.setenv(PATH = path)
same <- function(a, b) file.exists(a) && file.exists(b) && identical(readLines(a), readLines(b))
check("the parallel wrapper gives the same results as main.R", same(one, two))
check("the parallel wrapper gives the same status as main.R",
      same(file.path(tmp, "one_status.tsv"), file.path(tmp, "two_status.tsv")))
for (f in c("ui.R", "server.R")) check(paste(f, "can be read by R"), !inherits(try(parse(f), silent = TRUE), "try-error"))

if (!"--quick" %in% args) {
    cat("corpora\n")
    here <- "tests/fusion_validation"
    files <- file.path(here, paste0(c("mitelman_signatures", "mitelman_gene_fusions", "mitelman_complex", "fish_examples"), ".tsv"))
    # the corpora run side by side, the largest one in parts
    big <- readLines(files[1], encoding = "UTF-8")
    part <- cut(seq_along(big[-1]), 3, labels = FALSE)
    jobs <- c(lapply(1:3, function(p) {
        d <- file.path(tmp, paste0("part", p)); dir.create(d)
        f <- file.path(d, basename(files[1])); writeLines(big[c(TRUE, part == p)], f, useBytes = TRUE); f
    }), list(files[-1]))
    out <- file.path(tmp, paste0("out", seq_along(jobs)))
    done <- parallel::mclapply(seq_along(jobs), function(j)
        system2(rscript, c(file.path(here, "validate_fusions.R"), jobs[[j]]), stdout = FALSE, stderr = FALSE,
                env = paste0("CC_RESULTS=", out[j])), mc.cores = max(1, min(4, parallel::detectCores())))
    for (f in files) {
        name <- sub("\\.tsv$", "", basename(f))
        gather <- function(what) {
            p <- file.path(out, paste0(name, what)); p <- p[file.exists(p)]
            if (length(p)) do.call(rbind, lapply(p, read_tsv)) else NULL
        }
        rep <- gather("_report.tsv"); gl <- gather("_gainloss.tsv")
        if (is.null(rep) || is.null(gl)) { check(paste(name, "runs"), FALSE, "no results were written"); next }
        ref_rep <- file.path(here, "results", paste0(name, "_report.tsv"))
        ref_gl <- file.path(here, "results", paste0(name, "_gainloss.tsv"))
        if ("--update" %in% args) {
            utils::write.table(rep, ref_rep, sep = "\t", quote = FALSE, row.names = FALSE)
            utils::write.table(gl, ref_gl, sep = "\t", quote = FALSE, row.names = FALSE)
            cat("stored:    ", name, "\n", sep = "")
            next
        }
        old <- as_text(read_tsv(ref_gl), clone = TRUE); new <- as_text(gl, clone = TRUE)
        # counted, so a row given twice is not the same as once
        n_old <- table(old); n_new <- table(new)
        all_rows <- sort(union(old, new), method = "radix")
        d <- as.integer(n_new[all_rows]); d[is.na(d)] <- 0
        o <- as.integer(n_old[all_rows]); o[is.na(o)] <- 0
        diff <- c(paste("lost:", rep(all_rows, pmax(o - d, 0))), paste("new: ", rep(all_rows, pmax(d - o, 0))))
        diff <- if (identical(old, new)) character(0) else diff[nchar(diff) > 6]
        check(paste0(name, ": ", length(new), " gain/loss rows as stored"), !length(diff),
              c(utils::head(diff, 20), if (length(diff) > 20) paste("...", length(diff) - 20, "more")))
        was <- read_tsv(ref_rep)
        m <- match(was$clone, rep$clone)
        for (col in c("rebuild", "duplicate", "copynumber", "fusion")) {
            broke <- which(startsWith(was[[col]], "pass") & !(startsWith(rep[[col]][m], "pass") %in% TRUE))
            check(paste0(name, ": every ", col, " check that passed still passes"), !length(broke),
                  utils::head(paste(was$clone[broke], was$karyotype[broke], "now", rep[[col]][m[broke]]), 20))
        }
    }
}
unlink(tmp, recursive = TRUE)
cat("\n", passed, " passed, ", failed, " failed, ", known, " known wrong results\n", sep = "")
if (failed > 0) quit(save = "no", status = 1)
