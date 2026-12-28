#' Genes and gene fusions of a CytoConverter result
#'
#' @description
#' Stand-alone functions that work on the list CytoConverter() returns. They
#' read the result and do not change it.
#'
#' \itemize{
#'   \item \code{genes_by_region()}: the genes inside each gained or lost region
#'   \item \code{likely_fusions()}: the gene fusion each rearrangement most likely
#'         makes, e.g. BCR::ABL1 for t(9;22)(q34;q11.2)
#'   \item \code{fusion_frequency()}: how many samples have each fusion, most frequent first
#'   \item \code{gene_report()}: the three tables in one call
#' }
#'
#' A karyotype shows bands, not genes. A fusion name here means that published
#' tumours with the same two breakpoint bands had that fusion; it needs a
#' molecular test (FISH, RT-PCR, sequencing) to confirm.
#'
#' Tables read:
#' \itemize{
#'   \item Builds/genes/fusion_breakpoints.txt: fusions by breakpoint bands with the
#'         number of publications, from the Mitelman Database (tools/build_fusion_table.py)
#'   \item Builds/genes/genes_<build>*.txt.gz: genes of the public annotations, with
#'         HGNC (HUGO) symbols (list_annotations(); tools/build_gene_tables.py)
#' }

mod_fish <- modules::use('modules/fishparser.R')

# publications from which a fusion counts as well reported
STRONG_REPORTS <- 5
# publications a fusion needs to be named for a variant translocation, see add_variants()
VARIANT_REPORTS <- 10

# technique suffixes CytoConverter() adds to a sample id (mixed-method results)
TECHNIQUE_SUFFIX <- "_(arr|ish|nucish|rsa|ogm|seq|sseq)$"

#' Read a tab-separated table of the gene data folder
#'
#' @param file path
#' @return data frame with text columns
read_gene_file <- function(file) {
    if (!file.exists(file)) stop("cannot find ", file, "; run from the CytoConverter folder")
    utils::read.delim(file, stringsAsFactors = FALSE, quote = "", colClasses = "character", encoding = "UTF-8")
}

#' Gene annotations that can be chosen
#'
#' @param build only this build, or NULL for all
#' @return data frame with build, annotation and source
list_annotations <- function(build = NULL) mod_fish$list_annotations(build)

#' Choose where gene coordinates come from
#'
#' @param build build name
#' @param annotation refgene, refseq, gencode or ucsc (list_annotations())
#' @param gene_list your own gene coordinates, a file or data frame with symbol,
#'   chr, start, end (in the coordinates of build), or NULL
#' @param gene_list_mode "append" adds gene_list to the annotation, a row
#'   replacing the gene of the same symbol; "replace" uses gene_list alone
#' @return called for its side effect
use_annotation <- function(build, annotation = "refgene", gene_list = NULL, gene_list_mode = "append") {
    mod_fish$reset_user_lists()
    mod_fish$set_annotation(annotation, build)
    if (!is.null(gene_list)) mod_fish$set_gene_list(gene_list, mode = gene_list_mode)
}

#' HGNC bands of genes
#'
#' @param symbols gene symbols
#' @return bands such as 9q34.12, "" when unknown
hgnc_band <- function(symbols) {
    tab <- mod_fish$read_fish_file("genes_GRCh38.txt.gz")
    band <- tab$band[match(toupper(symbols), toupper(tab$symbol))]
    band[is.na(band)] <- ""
    band
}

#' Protein-coding genes of the chosen annotation
#'
#' A build without an annotation (hg17, added builds) gets the HGNC genes placed at
#' their bands.
#'
#' @param build build name (GRCh38, hg19, hg18, hg17) or cytoBand file
#' @param annotation,gene_list,gene_list_mode see use_annotation()
#' @return data frame with symbol, chr, start, end. All genes of your own gene_list
#'   are kept, whatever their type
annotation_genes <- function(build = "GRCh38", annotation = "refgene", gene_list = NULL, gene_list_mode = "append") {
    use_annotation(build, annotation, gene_list, gene_list_mode)
    tab <- mod_fish$load_gene_table(build)
    if (!annotation_shipped(build) && !(!is.null(gene_list) && gene_list_mode == "replace")) {
        tab <- rbind(genes_by_band(build, skip = tab$symbol), tab[c("symbol", "chr", "start", "end", "type")])
    }
    tab <- tab[tab$type != "other", c("symbol", "chr", "start", "end")]
    tab$start <- as.numeric(tab$start); tab$end <- as.numeric(tab$end)
    tab <- tab[order(tab$chr, tab$start), ]
    rownames(tab) <- NULL
    tab
}

#' Is a gene annotation shipped for a build?
#'
#' @param build build name or cytoBand file
#' @return TRUE or FALSE
annotation_shipped <- function(build) nrow(mod_fish$list_annotations(build)) > 0

#' Protein-coding genes placed at their HGNC bands
#'
#' @param build build name or cytoBand file
#' @param skip symbols to leave out
#' @return data frame with symbol, chr, start, end, type
genes_by_band <- function(build, skip = NULL) {
    tab <- mod_fish$read_fish_file("genes_GRCh38.txt.gz")
    tab <- tab[tab$type == "protein_coding" & nzchar(tab$band) & !toupper(tab$symbol) %in% toupper(skip), ]
    cyto <- mod_fish$load_cytobands(build)
    bands <- unique(tab$band)
    place <- do.call(rbind, lapply(bands, function(b) {
        loc <- mod_fish$split_location(b)
        coords <- if (!is.null(loc)) mod_fish$band_to_coords(loc$chr, loc$band, cyto)
        if (is.null(coords)) c(NA, NA) else as.numeric(coords)
    }))
    at <- match(tab$band, bands)
    tab$start <- place[at, 1]; tab$end <- place[at, 2]
    tab[!is.na(tab$start), c("symbol", "chr", "start", "end", "type")]
}

#' Your own cancer genes with their coordinates in a build
#'
#' @param genes a file or data frame with the column symbol, and optionally role
#'   (oncogene, tsg, both or fusion) and chr, start, end in the coordinates of build
#' @param build build name (GRCh38, hg19, hg18, hg17) or cytoBand file
#' @return data frame with symbol, role, chr, start, end. Genes without coordinates
#'   of their own take those of the annotation in use, else their HGNC band; genes
#'   that cannot be placed are left out with a warning
cancer_genes <- function(genes, build = "GRCh38") {
    genes <- mod_fish$read_user_table(genes, "symbol", list(role = "", chr = NA, start = NA, end = NA))
    genes$symbol <- trimws(genes$symbol)
    genes$role[is.na(genes$role)] <- ""
    genes$role <- tolower(trimws(genes$role))
    genes <- genes[!duplicated(toupper(genes$symbol)) & nzchar(genes$symbol), ]
    bad <- setdiff(genes$role, c("oncogene", "tsg", "both", "fusion", ""))
    if (length(bad)) stop("unknown role in the cancer gene list: ", paste(bad, collapse = ", "),
                          " (use oncogene, tsg, both or fusion)")

    cyto <- mod_fish$load_cytobands(build)
    own <- !is.na(genes$chr) & nzchar(genes$chr)
    numbers <- suppressWarnings(as.numeric(c(genes$start[own], genes$end[own])))
    if (anyNA(numbers)) stop("the cancer gene list has start or end values that are not numbers")
    band <- hgnc_band(genes$symbol)
    place <- lapply(seq_len(nrow(genes)), function(i) {
        if (own[i]) return(list(chr = paste0("chr", sub("^chr", "", genes$chr[i])), start = genes$start[i], end = genes$end[i]))
        mod_fish$gene_coords(genes$symbol[i], build, cyto, band[i])
    })
    found <- !vapply(place, is.null, logical(1))
    if (any(!found)) warning("no position in ", build, " for: ", paste(genes$symbol[!found], collapse = ", "))
    place <- place[found]
    out <- data.frame(symbol = genes$symbol[found], role = genes$role[found],
                      chr = vapply(place, function(p) p$chr, ""),
                      start = vapply(place, function(p) as.numeric(p$start), 0),
                      end = vapply(place, function(p) as.numeric(p$end), 0), stringsAsFactors = FALSE)
    out[order(out$chr, out$start), ]
}

#' Genes in each gained or lost region
#'
#' Lists the protein-coding genes of a public annotation, with HGNC (HUGO) symbols.
#' A gene is listed when any part of it overlaps the region. Region ends are band
#' borders, so genes near an end are less certain than genes in the middle.
#'
#' @param result list returned by CytoConverter(), or its Result table
#' @param build build the result was made with
#' @param annotation,gene_list,gene_list_mode see use_annotation()
#' @param cancer your own cancer genes, see cancer_genes(), or NULL. No cancer gene
#'   list is shipped
#' @return data frame with one row per row of the Result table, its columns, and
#'   \itemize{
#'     \item Gene_count, Genes: number and names of the genes, in chromosome order
#'     \item with cancer: Cancer_genes, the number of your genes in the region;
#'           Matching_genes, those whose role fits the change (oncogenes in a gain,
#'           tumour suppressors in a loss); Other_genes, the rest
#'   }
genes_by_region <- function(result, build = "GRCh38", annotation = "refgene", gene_list = NULL,
                            gene_list_mode = "append", cancer = NULL) {
    tab <- if (is.list(result) && !is.data.frame(result)) result$Result else result
    tab <- as.data.frame(tab, stringsAsFactors = FALSE)
    tab[] <- lapply(tab, as.character)
    genes <- annotation_genes(build, annotation, gene_list, gene_list_mode)
    if (!is.null(cancer)) cancer <- cancer_genes(cancer, build)

    # large cohorts repeat the same regions, so look each one up once
    key <- paste(tab$Chr, tab$Start, tab$End, tab$Type, sep = "\t")
    first <- which(!duplicated(key))
    at <- match(key, key[first])
    listed <- function(x) paste(x, collapse = ",")
    within <- function(g, i) g[g$chr == tab$Chr[i] & g$start < as.numeric(tab$End[i]) & g$end > as.numeric(tab$Start[i]), ]
    found <- lapply(first, function(i) unique(within(genes, i)$symbol))
    tab$Gene_count <- lengths(found)[at]
    tab$Genes <- vapply(found, listed, "")[at]
    if (!is.null(cancer)) {
        own <- lapply(first, function(i) {
            inside <- within(cancer, i)
            role <- if (grepl("^gain", tab$Type[i], ignore.case = TRUE)) "oncogene" else "tsg"
            split(inside$symbol, factor(inside$role %in% c("both", role), c(TRUE, FALSE)))
        })
        tab$Cancer_genes <- vapply(own, function(x) sum(lengths(x)), 0L)[at]
        tab$Matching_genes <- vapply(own, function(x) listed(x[["TRUE"]]), "")[at]
        tab$Other_genes <- vapply(own, function(x) listed(x[["FALSE"]]), "")[at]
    }
    rownames(tab) <- NULL
    tab
}

#' Split a band into chromosome, arm and band numbers
#'
#' @param x bands such as 9q34, 22q11.2 or the range 1p3432 (1p34 to 1p32)
#' @return data frame with band (as given), chr, arm, major (band without
#'   sub-band, the first one of a range), major2 (second one of a range, else the
#'   same) and sub (TRUE when a sub-band is given); NA when x is not a band
split_band <- function(x) {
    m <- stringr::str_match(x, "^([0-9]{1,2}|X|Y)([pq])([0-9]{1,2})([0-9]{2})?(\\.[0-9]+)?$")
    data.frame(band = x, chr = m[, 2], arm = m[, 3], major = m[, 4],
               major2 = ifelse(is.na(m[, 5]), m[, 4], m[, 5]), sub = !is.na(m[, 6]), stringsAsFactors = FALSE)
}

#' Put the two bands of a rearrangement in chromosome order
#'
#' Both reciprocal derivatives (9q34::22q11 and 22q11::9q34) then have one name.
#'
#' @param a,b bands
#' @return character vector "band::band"
band_pair <- function(a, b) {
    sa <- split_band(a); sb <- split_band(b)
    rank <- function(s) {
        n <- match(s$chr, c(1:22, "X", "Y"))
        n * 1e4 + (s$arm %in% "q") * 1e3 + suppressWarnings(as.numeric(s$major))
    }
    ra <- rank(sa); rb <- rank(sb)
    swap <- !is.na(ra) & !is.na(rb) & (rb < ra | (rb == ra & b < a))
    ifelse(swap, paste0(b, "::", a), paste0(a, "::", b))
}

#' Kind of rearrangement of a fusion type
#'
#' @param type Type column, e.g. "#translocation_balanced|chrom_1"
#' @return t, inv, del, dup, ins or other
event_of <- function(type) {
    type <- sub("\\|.*$", "", type)
    out <- rep("other", length(type))
    out[grepl("translocation", type)] <- "t"
    out[grepl("insertion", type)] <- "ins"
    out[grepl("^#inversion", type)] <- "inv"
    out[grepl("^#deletion", type)] <- "del"
    out[grepl("^#(dup|trip|quadrup)lication", type)] <- "dup"
    out
}

#' Every rearrangement of every clone, once
#'
#' Takes the junctions of the rebuilt chromosomes. A change with both breaks in
#' one band, such as del(4)(q12q12), has no junction at band level, so those are
#' read from the abnormality itself (Derivative_table and Fusion_notes).
#'
#' @param result list returned by CytoConverter(count_fusions = TRUE)
#' @return data frame with id (clone), pair (see band_pair()), a, b, event and abnormality
rearrangements <- function(result) {
    none <- data.frame(id = character(0), pair = character(0), a = character(0), b = character(0),
                       event = character(0), abnormality = character(0), stringsAsFactors = FALSE)
    j <- as.data.frame(result$Fusion_junctions, stringsAsFactors = FALSE)
    out <- none
    if (nrow(j) > 0) {
        ends <- strsplit(j$Junction, "::", fixed = TRUE)
        a <- vapply(ends, function(e) e[1], ""); b <- vapply(ends, function(e) e[2], "")
        out <- data.frame(id = j[["Sample ID"]], pair = band_pair(a, b), a = a, b = b,
                          event = event_of(j$Type), abnormality = j$Abnormality, stringsAsFactors = FALSE)
    }

    listed <- rbind(
        if (NROW(result$Derivative_table)) unique(result$Derivative_table[, c("Sample ID", "Abnormality")]),
        if (NROW(result$Fusion_notes)) unique(result$Fusion_notes[, c("Sample ID", "Abnormality")]))
    if (NROW(listed)) {
        found <- stringr::str_match_all(listed$Abnormality,
            "(t|inv|del|dup|ins|r|der)\\(([0-9]{1,2}|X|Y)(?:;([0-9]{1,2}|X|Y))?\\)\\(([pq][0-9.]+);?([pq][0-9.]+)\\)")
        n <- vapply(found, nrow, 0L)
        if (sum(n) > 0) {
            m <- do.call(rbind, found[n > 0]); row <- rep(seq_along(n), n)
            chr2 <- ifelse(is.na(m[, 4]), m[, 3], m[, 4])
            same <- m[, 3] == chr2 & sub("\\..*$", "", m[, 5]) == sub("\\..*$", "", m[, 6])
            a <- paste0(m[, 3], m[, 5])[same]; b <- paste0(chr2, m[, 6])[same]
            extra <- data.frame(id = listed[["Sample ID"]][row][same], pair = band_pair(a, b), a = a, b = b,
                                event = ifelse(m[same, 2] %in% c("r", "der"), "other", m[same, 2]),
                                abnormality = listed$Abnormality[row][same], stringsAsFactors = FALSE)
            out <- rbind(out, extra)
        }
    }
    out <- out[!duplicated(out[, c("id", "pair")]), ]
    out$abnormality <- sub("^\\+", "", out$abnormality)
    rownames(out) <- NULL
    out
}

#' Name the likely gene fusion of each breakpoint pair
#'
#' @param r rearrangements()
#' @param min_reports leave out fusions with fewer publications
#' @param fusions NULL for the shipped table, or a file or data frame with the
#'   same columns (fusion, event, band_a, band_b, reports, diagnoses, source)
#' @return r with fusion, evidence, reports, others and diagnoses (NA when no
#'   published fusion has these breakpoints)
name_fusions <- function(r, min_reports = 3, fusions = NULL) {
    if (is.null(fusions)) fusions <- "Builds/genes/fusion_breakpoints.txt"
    if (is.character(fusions)) fusions <- read_gene_file(fusions)
    fusions$reports <- as.numeric(fusions$reports)
    fusions <- fusions[fusions$reports >= min_reports | fusions$source != "mitelman", ]
    fusions$pair <- band_pair(fusions$band_a, fusions$band_b)
    by_pair <- split(seq_len(nrow(fusions)), fusions$pair)

    # does the sub-band of the karyotype fit the gene? NA when it cannot tell
    sub_band_fits <- function(end, genes) {
        if (is.na(end$sub) || !end$sub) return(NA)
        gene_band <- hgnc_band(genes)
        gene_band <- gene_band[startsWith(gene_band, paste0(end$chr, end$arm, end$major))]
        if (!length(gene_band)) return(NA)
        any(startsWith(gene_band, end$band) | startsWith(end$band, gene_band))
    }

    blank <- list(fusion = NA, evidence = NA, reports = NA, others = NA, diagnoses = NA)
    look_up <- function(ends, event) {
        if (anyNA(ends$chr)) return(blank)
        options <- expand.grid(x = unique(c(ends$major[1], ends$major2[1])), y = unique(c(ends$major[2], ends$major2[2])),
                               stringsAsFactors = FALSE)
        pairs <- unique(band_pair(paste0(ends$chr[1], ends$arm[1], options$x), paste0(ends$chr[2], ends$arm[2], options$y)))
        hit <- fusions[unlist(by_pair[pairs], use.names = FALSE), ]
        # Within one chromosome the kind of change matters: a long deletion does
        # not join the genes an inversion joins. The Mitelman files write t(2;2)
        # for any fusion inside a chromosome, so t also fits an inversion.
        # When both breaks are in one band the kind is often not known, but a
        # deletion such as del(13)(q14q14) is common for other reasons, so only
        # well-reported fusions are named for it.
        if (ends$chr[1] == ends$chr[2]) {
            fits <- event == "t" | hit$event == event | (hit$event == "t" & event %in% c("inv", "ins"))
            one_band <- paste0(ends$arm[1], ends$major[1]) == paste0(ends$arm[2], ends$major[2])
            hit <- hit[fits | (one_band & hit$reports >= STRONG_REPORTS), ]
        }
        if (!nrow(hit)) return(blank)
        weight <- vapply(strsplit(hit$fusion, "::", fixed = TRUE), function(g) {
            fits <- c(sub_band_fits(ends[1, ], g), sub_band_fits(ends[2, ], g))
            if (any(fits %in% FALSE)) 0.25 else 1
        }, 0)
        rank <- order(-hit$reports * weight, -hit$reports, hit$fusion)
        hit <- hit[rank, ]; weight <- weight[rank]; all_names <- hit$fusion
        hit <- hit[!duplicated(hit$fusion), ]
        top <- hit[1, ]
        others <- hit[-1, ]
        score <- weight[match(hit$fusion, all_names)] * hit$reports
        strong <- top$reports >= STRONG_REPORTS || top$source != "mitelman"
        list(fusion = top$fusion,
             evidence = if (!strong) "limited" else if (nrow(hit) > 1 && score[2] >= score[1] / 2) "several" else "strong",
             reports = top$reports,
             others = paste0(others$fusion, " (", others$reports, ")", recycle0 = TRUE, collapse = "; "),
             diagnoses = top$diagnoses)
    }

    # each distinct pair and event once
    key <- paste(r$a, r$b, r$event)
    first <- which(!duplicated(key))
    sa <- split_band(r$a[first]); sb <- split_band(r$b[first])
    # skip the many pairs that no fusion has (a range is always looked up)
    whole <- function(s, major) paste0(s$chr, s$arm, major)
    known <- band_pair(whole(sa, sa$major), whole(sb, sb$major)) %in% names(by_pair) |
        sa$major != sa$major2 | sb$major != sb$major2
    named <- lapply(seq_along(first), function(i)
        if (known[i] %in% TRUE) look_up(rbind(sa[i, ], sb[i, ]), r$event[first[i]]) else blank)
    at <- match(key, key[first])
    for (col in c("fusion", "evidence", "others", "diagnoses"))
        r[[col]] <- vapply(named, function(x) as.character(x[[col]]), "")[at]
    r$reports <- vapply(named, function(x) as.numeric(x$reports), 0)[at]
    r
}

#' Likely fusions of variant translocations
#'
#' In a variant such as t(7;9;13;22)(q36;q34;q14;q11), the exchange of whole arms
#' does not put 9q34 next to 22q11, but these tumours usually do carry the
#' fusion of the two-way translocation. For each translocation of three or more
#' breaks, this names the most published fusion among all pairs of its breaks,
#' when it has at least VARIANT_REPORTS publications and more than any fusion
#' already named from the junctions.
#'
#' @param r name_fusions(rearrangements(result))
#' @param result list returned by CytoConverter(count_fusions = TRUE)
#' @param min_reports,fusions see name_fusions()
#' @return r with the rows of the variants added, evidence "variant"
add_variants <- function(r, result, min_reports = 3, fusions = NULL) {
    d <- result$Derivative_table
    if (!NROW(d)) return(r)
    d <- unique(d[, c("Sample ID", "Abnormality")])
    m <- stringr::str_match(d$Abnormality, "t\\(((?:[0-9XY]+;){2,}[0-9XY]+)\\)\\(([pq0-9.;]+)\\)")
    d <- d[!is.na(m[, 1]), ]; m <- m[!is.na(m[, 1]), , drop = FALSE]
    once <- !duplicated(paste(d[["Sample ID"]], m[, 1]))
    d <- d[once, ]; m <- m[once, , drop = FALSE]
    if (!nrow(d)) return(r)
    pairs <- lapply(seq_len(nrow(d)), function(i) {
        chr <- strsplit(m[i, 2], ";")[[1]]; band <- strsplit(m[i, 3], ";")[[1]]
        if (length(chr) != length(band)) return(NULL)
        two <- utils::combn(paste0(chr, band), 2)
        data.frame(id = d[["Sample ID"]][i], pair = band_pair(two[1, ], two[2, ]), a = two[1, ], b = two[2, ],
                   event = "t", abnormality = m[i, 1], stringsAsFactors = FALSE)
    })
    v <- do.call(rbind, pairs)
    if (is.null(v)) return(r)
    v <- name_fusions(v, min_reports, fusions)
    v <- v[!is.na(v$fusion) & v$reports >= VARIANT_REPORTS, ]
    v <- v[order(-v$reports), ]
    v <- v[!duplicated(v[, c("id", "abnormality")]), ]   # the best pair of each translocation
    named <- r[!is.na(r$fusion), ]
    better <- vapply(seq_len(nrow(v)), function(i) {
        same <- named[named$id == v$id[i] & endsWith(named$abnormality, v$abnormality[i]), ]
        !nrow(same) || v$reports[i] > max(same$reports)
    }, logical(1))
    v <- v[better & !paste(v$id, v$pair) %in% paste(r$id, r$pair), ]
    if (nrow(v)) v$evidence <- "variant"
    rbind(r, v[, names(r)])
}

#' Likely gene fusions of each clone
#'
#' Compares the breakpoint bands of every rebuilt chromosome with fusions
#' published for the same bands. Three-way and longer translocations, insertions
#' and derivative chromosomes are covered, because the bands compared are the
#' ones that end up next to each other.
#'
#' @param result list returned by CytoConverter(count_fusions = TRUE)
#' @param min_reports leave out fusions with fewer publications (the shipped
#'   table starts at 3)
#' @param fusions your own fusion table, see name_fusions()
#' @return data frame with one row per clone and named rearrangement:
#'   \itemize{
#'     \item Sample ID, Abnormality, Breakpoints
#'     \item Likely_fusion: the most published fusion for these bands
#'     \item Evidence: strong (5 or more publications, or a classic fusion under
#'           an older band spelling), several (as strong, but another fusion of the same
#'           bands is published at least half as often), limited (3 or 4
#'           publications) or variant (named from two breaks of a translocation of
#'           three or more chromosomes, see add_variants())
#'     \item Reports: number of publications
#'     \item Other_fusions: other published fusions with the same bands (publications)
#'     \item Reported_in: diagnoses it was most often published in
#'   }
likely_fusions <- function(result, min_reports = 3, fusions = NULL) {
    check_fusions(result)
    r <- add_variants(name_fusions(rearrangements(result), min_reports, fusions), result, min_reports, fusions)
    r <- r[!is.na(r$fusion), ]
    out <- data.frame(r$id, r$abnormality, r$pair, r$fusion, r$evidence, r$reports, r$others, r$diagnoses,
                      stringsAsFactors = FALSE)
    names(out) <- c("Sample ID", "Abnormality", "Breakpoints", "Likely_fusion", "Evidence", "Reports",
                    "Other_fusions", "Reported_in")
    out
}

#' Stop unless the result has the rebuilt chromosomes
#'
#' @param result list returned by CytoConverter()
#' @return called for its side effect
check_fusions <- function(result) {
    if (!is.list(result) || !"Fusion_junctions" %in% names(result))
        stop("run CytoConverter with count_fusions = TRUE (main.R -f) to get fusions")
}

#' Sample of each clone id
#'
#' CytoConverter() names clones <sample>_1, <sample>_2 and the techniques of a
#' mixed result <sample>_arr, <sample>_ish ...
#'
#' @param id clone ids
#' @param samples the sample ids of the input, when known
#' @return sample ids
sample_of <- function(id, samples = NULL) {
    s <- sub("_[0-9]+$", "", id)
    if (is.null(samples)) return(sub(TECHNIQUE_SUFFIX, "", s))
    samples <- as.character(samples)
    ifelse(id %in% samples & !s %in% samples, id, ifelse(s %in% samples, s, sub(TECHNIQUE_SUFFIX, "", s)))
}

#' Most frequent fusions across the samples
#'
#' Counts samples, not clones: a fusion in three clones of one sample counts
#' once. Reciprocal derivatives count as one fusion.
#'
#' @param result list returned by CytoConverter(count_fusions = TRUE)
#' @param by "fusion" (default) collects every breakpoint spelling and variant of a
#'   likely gene fusion in one row; "breakpoint" counts each pair of bands
#' @param samples the sample ids of the input (a vector), so percentages are of all samples,
#'   also those without a fusion. Without it, percentages are of the samples
#'   that appear in the result tables
#' @param min_samples leave out fusions seen in fewer samples
#' @param unnamed which rearrangements without a published fusion to count, under
#'   their bands: "rearrangements" (default: translocations, insertions and
#'   inversions with both breaks known), "all" (also deletions, duplications,
#'   isochromosomes and unknown partners) or "none"
#' @param max_ids most sample ids to list per row
#' @param min_reports,fusions see likely_fusions()
#' @return data frame, most frequent first: Rank (equal counts share a rank),
#'   Fusion, Breakpoints (with the samples of each, when there are several),
#'   Samples, Percent, Clones, Evidence, Other_fusions, Sample_IDs
fusion_frequency <- function(result, by = c("fusion", "breakpoint"), samples = NULL, min_samples = 1,
                             unnamed = c("rearrangements", "all", "none"), max_ids = 20,
                             min_reports = 3, fusions = NULL) {
    check_fusions(result)
    by <- match.arg(by); unnamed <- match.arg(unnamed)
    r <- add_variants(name_fusions(rearrangements(result), min_reports, fusions), result, min_reports, fusions)
    r$sample <- sample_of(r$id, samples)
    total <- if (!is.null(samples)) length(unique(samples)) else {
        ids <- c(as.data.frame(result$Result)[["Sample ID"]], r$id,
                 result$Derivative_table[["Sample ID"]], result$Fusion_notes[["Sample ID"]])
        length(unique(sample_of(ids)))
    }

    # a change with an unknown partner, such as add(1)(p36), has "?" at one end
    known <- !grepl("?", r$pair, fixed = TRUE)
    between <- sub("[pq].*$", "", r$a) != sub("[pq].*$", "", r$b)
    keep <- !is.na(r$fusion) | switch(unnamed, all = TRUE, none = FALSE,
                                      rearrangements = known & (between | r$event %in% c("t", "ins", "inv")))
    r <- r[keep, ]
    # sub-bands are given by some karyotypes only, so 22q11 and 22q11.2 count together
    r$bands <- gsub("\\.[0-9]+", "", r$pair)
    r$name <- if (by == "fusion") ifelse(is.na(r$fusion), r$bands, r$fusion) else r$bands

    empty <- data.frame(Rank = integer(0), Fusion = character(0), Breakpoints = character(0), Samples = integer(0),
                        Percent = numeric(0), Clones = integer(0), Evidence = character(0),
                        Other_fusions = character(0), Sample_IDs = character(0), stringsAsFactors = FALSE)
    if (!nrow(r)) return(empty)

    count_samples <- function(rows, column) {
        u <- unique(rows[, c("sample", column)])
        sort(table(u[[column]]), decreasing = TRUE)
    }
    rows <- lapply(split(r, r$name), function(g) {
        ids <- unique(g$sample)
        if (length(ids) < min_samples) return(NULL)
        bands <- count_samples(g, "bands")
        named <- g[!is.na(g$fusion), ]
        fusion <- if (by == "fusion") g$name[1]
                  else if (nrow(named)) names(count_samples(named, "fusion"))[1] else ""
        named <- named[named$fusion == fusion, ]
        data.frame(
            Fusion = fusion,
            Breakpoints = if (length(bands) == 1) names(bands) else paste0(names(bands), " (", bands, ")", collapse = "; "),
            Samples = length(ids), Percent = round(100 * length(ids) / total, 2),
            Clones = length(unique(g$id)),
            Evidence = if (!nrow(named)) "" else names(sort(table(named$evidence), decreasing = TRUE))[1],
            Other_fusions = if (nrow(named)) names(sort(table(named$others), decreasing = TRUE))[1] else "",
            Sample_IDs = paste0(paste(utils::head(ids, max_ids), collapse = ","),
                                if (length(ids) > max_ids) paste0(" and ", length(ids) - max_ids, " more")),
            stringsAsFactors = FALSE)
    })
    rows <- do.call(rbind, rows)
    if (is.null(rows)) return(empty)
    rows <- rows[order(-rows$Samples, -rows$Clones, rows$Evidence == "", rows$Fusion, rows$Breakpoints), ]
    rows <- cbind(Rank = rank(-rows$Samples, ties.method = "min"), rows)
    rownames(rows) <- NULL
    rows
}

#' Genes, likely fusions and fusion frequencies in one call
#'
#' @param result list returned by CytoConverter(count_fusions = TRUE)
#' @param build build the result was made with
#' @param samples the sample ids of the input, see fusion_frequency()
#' @param min_reports,fusions see likely_fusions()
#' @param ... annotation, gene_list, gene_list_mode and cancer, see genes_by_region()
#' @return list with Genes, Likely_fusions and Fusion_frequency
#' @examples
#' \dontrun{
#' source("modules/cytoconverter.R")
#' data <- read.delim("cyto_fusion_examples.txt", header = FALSE)
#' result <- CytoConverter(data, count_fusions = TRUE)
#' genefusions <- modules::use("modules/genefusions.R")
#' report <- genefusions$gene_report(result, samples = data[, 1])
#' head(report$Fusion_frequency)
#' }
gene_report <- function(result, build = "GRCh38", samples = NULL, min_reports = 3, fusions = NULL, ...) {
    list(Genes = genes_by_region(result, build, ...),
         Likely_fusions = likely_fusions(result, min_reports, fusions),
         Fusion_frequency = fusion_frequency(result, samples = samples, min_reports = min_reports, fusions = fusions))
}
