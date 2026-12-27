#!/usr/bin/env Rscript
# Pass/fail tests of modules/genefusions.R. Run from the repository root:
#   Rscript tests/gene_report/test_gene_report.R
# Stops with exit status 1 when a check fails.

options(scipen = 999, cytoconverter.debug = FALSE)
input <- as.matrix(read.delim("tests/gene_report/karyotypes.tsv", header = FALSE))
cc <- modules::use("modules/cytoconverter.R")
gf <- modules::use("modules/genefusions.R")

failed <- 0
check <- function(what, ok) {
    ok <- isTRUE(ok)
    cat(if (ok) "PASS " else "FAIL ", what, "\n", sep = "")
    if (!ok) failed <<- failed + 1
}

invisible(utils::capture.output(suppressWarnings(
    result <- cc$CytoConverter(input, constitutional = FALSE, guess = TRUE, count_fusions = TRUE))))
report <- gf$gene_report(result, samples = input[, 1])
lf <- report$Likely_fusions
fusion <- function(id) lf$Likely_fusion[lf[["Sample ID"]] == id]
evidence <- function(id, name) lf$Evidence[lf[["Sample ID"]] == id & lf$Likely_fusion == name]

check("t(9;22) is BCR::ABL1, once per clone", identical(c(fusion("A_1"), fusion("A_2")), rep("BCR::ABL1", 2)))
check("three-way t(9;22;11) has BCR::ABL1", "BCR::ABL1" %in% fusion("B_1"))
check("sub-band 19p13.1 gives ELL", identical(fusion("C_1"), "KMT2A::ELL"))
check("sub-band 19p13.3 gives MLLT1", identical(fusion("D_1"), "KMT2A::MLLT1"))
check("variant t(7;9;13;22) is marked variant", identical(evidence("E_1", "BCR::ABL1"), "variant"))
check("normal karyotype has no fusion", length(fusion("F_1")) == 0)
check("del(5)(q13q33) has no fusion", length(fusion("G_1")) == 0)
check("del(9)(p21p21) has no fusion", length(fusion("H_1")) == 0)
check("del(4)(q12q12) is FIP1L1::PDGFRA", identical(fusion("I_1"), "FIP1L1::PDGFRA"))
check("inv(16) is CBFB::MYH11", identical(fusion("J_1"), "CBFB::MYH11"))
check("older band spelling of t(15;17) is PML::RARA", identical(fusion("L_1"), "PML::RARA"))

ff <- report$Fusion_frequency
bcr <- ff[ff$Fusion == "BCR::ABL1", ]
check("BCR::ABL1 ranks first", ff$Fusion[1] == "BCR::ABL1" && ff$Rank[1] == 1)
check("samples counted once, clones apart", bcr$Samples == 5 && bcr$Clones == 6)
check("percent is of all samples", bcr$Percent == round(100 * 5 / 15, 2))
check("unnamed translocation is listed by its bands", "1p22::5q22" %in% ff$Fusion)
check("unknown partner is not a fusion", !any(grepl("?", ff$Fusion, fixed = TRUE)))
all <- gf$fusion_frequency(result, samples = input[, 1], unnamed = "all")
check("sample id ending in _1 is kept", "N_1" %in% all$Sample_IDs)
check("unnamed = none keeps named fusions only",
      all(gf$fusion_frequency(result, unnamed = "none")$Evidence != ""))
by_band <- gf$fusion_frequency(result, by = "breakpoint", samples = input[, 1])
check("by breakpoint, both t(11;19) share a row", by_band$Samples[by_band$Breakpoints == "11q23::19p13"] == 2)

genes <- report$Genes
row <- genes[genes[["Sample ID"]] == "A_2" & genes$Chr == "chr8", ]
check("one row per gained or lost region", nrow(genes) == nrow(result$Result))
check("MYC matches a gain of chromosome 8", grepl("(^|,)MYC(,|$)", row$Matching_genes))
row <- genes[genes[["Sample ID"]] == "H_1", ]
check("CDKN2A matches a loss of 9p21", grepl("(^|,)CDKN2A(,|$)", row$Matching_genes))
own <- gf$genes_by_region(result, genes = data.frame(symbol = "IKZF1", role = "tsg"))
check("own gene list is used", identical(own$Matching_genes[own$Cancer_genes > 0], "IKZF1"))

for (build in c("GRCh38", "hg19", "hg18", "hg17"))
    check(paste("every cancer gene has a position in", build),
          nrow(gf$cancer_genes(build)) == nrow(read.delim("Builds/genes/cancer_genes.txt")))

invisible(utils::capture.output(suppressWarnings(
    normal <- cc$CytoConverter(input[input[, 1] == "F", , drop = FALSE], constitutional = FALSE, guess = TRUE,
                               count_fusions = TRUE))))
empty <- gf$gene_report(normal)
check("a normal karyotype gives empty tables", all(vapply(empty, nrow, 0L) == 0))
check("a result without fusions stops with a message",
      inherits(try(gf$likely_fusions(list(Result = normal$Result)), silent = TRUE), "try-error"))

cat(if (failed) paste(failed, "checks failed\n") else "all checks passed\n")
if (failed) quit(save = "no", status = 1)
