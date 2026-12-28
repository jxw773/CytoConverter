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

has <- function(genes, symbol) grepl(paste0("(^|,)", symbol, "(,|$)"), genes)
region <- function(tab, id, chr) tab[tab[["Sample ID"]] == id & tab$Chr == chr, ]
genes <- report$Genes
check("one row per gained or lost region", nrow(genes) == nrow(result$Result))
check("no cancer gene columns without your own list", !"Cancer_genes" %in% names(genes))
check("MYC is in a gain of chromosome 8", has(region(genes, "A_2", "chr8")$Genes, "MYC"))
loss <- region(genes, "H_1", "chr9")
check("CDKN2A and IFNB1 are in a loss of 9p21, JAK2 is not",
      has(loss$Genes, "CDKN2A") && has(loss$Genes, "IFNB1") && !has(loss$Genes, "JAK2"))
check("non-coding genes are left out", !has(loss$Genes, "CDKN2B-AS1"))

# your own lists
cancer <- data.frame(symbol = c("MYC", "RUNX1T1", "MYGENE"), role = c("oncogene", "", "tsg"), chr = c("", "", "8"),
                     start = c("", "", "1000"), end = c("", "", "2000"))
own <- region(gf$genes_by_region(result, cancer = cancer), "A_2", "chr8")
check("own cancer genes: role that fits, others, and own position",
      own$Cancer_genes == 3 && own$Matching_genes == "MYC" && own$Other_genes == "MYGENE,RUNX1T1")
mine <- data.frame(symbol = "MINE", chr = "chr9", start = 21e6, end = 21.1e6)
own <- region(gf$genes_by_region(result, gene_list = mine), "H_1", "chr9")
check("own gene list is added to the annotation", has(own$Genes, "MINE") && own$Gene_count == loss$Gene_count + 1)
own <- gf$genes_by_region(result, gene_list = mine, gene_list_mode = "replace")
check("own gene list in place of the annotation", identical(unique(own$Genes[own$Gene_count > 0]), "MINE"))

# public annotations by build
shipped <- gf$list_annotations()
check("annotations shipped for each build",
      setequal(shipped$annotation[shipped$build == "GRCh38"], c("refgene", "refseq", "gencode")) &&
          setequal(shipped$annotation[shipped$build == "hg19"], c("refgene", "refseq", "gencode", "ucsc")) &&
          setequal(shipped$annotation[shipped$build == "hg18"], c("refgene", "ucsc")) && !"hg17" %in% shipped$build)
starts <- c()
for (i in seq_len(nrow(shipped))) {
    b <- shipped$build[i]; a <- shipped$annotation[i]
    g <- gf$annotation_genes(b, annotation = a)
    starts[paste(b, a)] <- g$start[g$symbol == "ABL1"]
    check(paste("18,000 to 22,000 coding genes with current HGNC names:", b, a),
          nrow(g) > 18000 && nrow(g) < 22000 && all(c("KMT2A", "NSD2", "TP53") %in% g$symbol) && !"MLL" %in% g$symbol)
}
check("ABL1 starts within 2 kb in every annotation of a build, and differs between builds",
      all(tapply(starts, sub(" .*", "", names(starts)), function(x) diff(range(x))) < 2000) &&
          abs(starts[["GRCh38 refgene"]] - starts[["hg19 refgene"]]) > 1e6)
check("an annotation that a build lacks stops with a message",
      grepl("use refgene, ucsc", tryCatch(gf$annotation_genes("hg18", "refseq"), error = conditionMessage)))
g <- gf$annotation_genes("hg17")
check("hg17 has no annotation, so HGNC genes are placed by band",
      nrow(g) > 17000 && identical(g$chr[g$symbol == "ABL1"], "chr9"))
g <- gf$annotation_genes("hg17", gene_list = mine)
check("hg17 takes an own gene list too", "MINE" %in% g$symbol && nrow(g) > 17000)

invisible(utils::capture.output(suppressWarnings(
    normal <- cc$CytoConverter(input[input[, 1] == "F", , drop = FALSE], constitutional = FALSE, guess = TRUE,
                               count_fusions = TRUE))))
empty <- gf$gene_report(normal)
check("a normal karyotype gives empty tables", all(vapply(empty, nrow, 0L) == 0))
check("a result without fusions stops with a message",
      inherits(try(gf$likely_fusions(list(Result = normal$Result)), silent = TRUE), "try-error"))

cat(if (failed) paste(failed, "checks failed\n") else "all checks passed\n")
if (failed) quit(save = "no", status = 1)
