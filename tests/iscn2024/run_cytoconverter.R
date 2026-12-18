# usage (from the repo root):
#   Rscript tests/iscn2024/run_cytoconverter.R <id_karyotype.tsv> <results.tsv> [guess]
# Runs each (id, notation) row through CytoConverter on its own (mixed
# methods and segments on "auto") and records status, gain/loss rows by
# method, rebuilt derivatives and messages. "guess" turns on guess, guess_q,
# guess_by_first_val and allow_Shorthand.
args <- commandArgs(trailingOnly = TRUE)
suppressMessages(source("modules/cytoconverter.R"))
`%overlaps%` <- DescTools::`%overlaps%`
g <- length(args) > 2 && args[3] == "guess"
inp <- read.delim(args[1], header = FALSE, quote = "", stringsAsFactors = FALSE)
out <- data.frame(example_id = inp$V1, notation = inp$V2, status = NA, gain_loss_rows = NA,
                  rows_by_method = NA, derivatives = NA, message = NA)
for (i in seq_len(nrow(inp))) {
  r <- tryCatch({
    invisible(capture.output(res <- suppressWarnings(CytoConverter(
      matrix(c(inp$V1[i], inp$V2[i]), ncol = 2), "GRCh38", constitutional = T, guess = g, guess_q = g,
      guess_by_first_val = g, forMtn = F, orOption = T, allow_Shorthand = g, count_fusions = TRUE))))
    err <- as.matrix(res$Error_log)
    msg <- if (NROW(err) > 0) paste(unique(err[, ncol(err)]), collapse = "; ") else ""
    rs <- as.data.frame(res$Result, check.names = FALSE)
    gl <- NROW(rs)
    meth <- if (gl > 0) { m <- sub("^.*_(arr|ish|nucish|sseq|rsa|ogm|seq)(_\\d+)?$", "\\1", rs[["Sample ID"]]); m[m == rs[["Sample ID"]]] <- "karyotype"; t <- table(m); paste(names(t), t, sep = ":", collapse = " ") } else ""
    dv <- if (!is.null(res$Derivative_table)) length(unique(paste(res$Derivative_table[["Sample ID"]], res$Derivative_table$Fusion_ID))) else 0
    hard <- grepl("Error in", msg)
    list(status = if (hard && gl == 0) "error" else if (gl == 0 && nchar(msg) > 0) "no rows, warning" else if (gl == 0) "no rows (normal or balanced)" else if (hard || grepl("Warning", msg)) "converted with warning" else "converted",
         gl = gl, meth = meth, dv = dv, msg = msg)
  }, error = function(e) list(status = "crash", gl = 0, meth = "", dv = 0, msg = conditionMessage(e)))
  out[i, 3:7] <- list(r$status, r$gl, r$meth, r$dv, substr(gsub("[\t\n]", " ", r$msg), 1, 400))
}
write.table(out, args[2], sep = "\t", quote = FALSE, row.names = FALSE)
print(table(out$status))
