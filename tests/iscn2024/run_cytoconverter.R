# usage (from the repo root): Rscript tests/iscn2024/run_cytoconverter.R <id_karyotype.tsv> <results.tsv>
args <- commandArgs(trailingOnly = TRUE)
suppressMessages(source("modules/cytoconverter.R"))
`%overlaps%` <- DescTools::`%overlaps%`
inp <- read.delim(args[1], header = FALSE, quote = "", stringsAsFactors = FALSE)
out <- data.frame(example_id = inp$V1, karyotype = inp$V2, status = NA, gain_loss_rows = NA, derivatives = NA, message = NA)
for (i in seq_len(nrow(inp))) {
  r <- tryCatch({
    invisible(capture.output(res <- suppressWarnings(CytoConverter(matrix(c(inp$V1[i], inp$V2[i]), ncol = 2), "GRCh38", T, T, F, forMtn = F, orOption = T, count_fusions = TRUE))))
    err <- res[[2]]
    msg <- if (!is.null(err) && length(err) > 0 && NROW(err) > 0) paste(unique(as.character(as.matrix(err)[, ncol(as.matrix(err))])), collapse = "; ") else ""
    gl <- NROW(res[[1]]); dv <- if (!is.null(res$Derivative_table)) length(unique(res$Derivative_table$Fusion_ID)) else 0
    list(status = if (nchar(msg) > 0 && gl == 0) "error" else if (nchar(msg) > 0) "warning" else "ok", gl = gl, dv = dv, msg = msg)
  }, error = function(e) list(status = "crash", gl = 0, dv = 0, msg = conditionMessage(e)))
  out$status[i] <- r$status; out$gain_loss_rows[i] <- r$gl; out$derivatives[i] <- r$dv; out$message[i] <- substr(r$msg, 1, 300)
}
write.table(out, args[2], sep = "\t", quote = FALSE, row.names = FALSE)
print(table(out$status))
