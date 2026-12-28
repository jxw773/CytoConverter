#' FISH (ish) Nomenclature Decoder
#'
#' @description
#' Decodes the in situ hybridization part of an ISCN karyotype (everything from
#' "ish" or "nuc ish" onward) into one row per probe signal, and resolves each
#' probe name to genomic coordinates in the selected reference build.
#'
#' Probe names are resolved in this order:
#' \enumerate{
#'   \item Curated FISH probe names (Builds/genes/fish_probes_curated.txt), e.g. TEL -> ETV6,
#'         D7S486 -> 7q31.2, DYZ1 -> Yq12
#'   \item Centromere probes (D7Z1, CEP7, CEPX), whole and partial chromosome paints
#'         (wcp7, pcp7q) and subtelomere probes (7qter, tel7q)
#'   \item HGNC approved symbols, then previous symbols, then aliases
#'         (Builds/genes/gene_aliases.txt.gz)
#'   \item Gene coordinates for the build (Builds/genes/genes_<build>.txt.gz, from UCSC
#'         refGene), or curated locus coordinates for IG/TR loci
#'         (Builds/genes/fish_loci_coordinates.txt)
#'   \item When a build has no coordinate for the gene, the gene's HGNC cytoband (or the
#'         band written before the probe, as in 7q31(D7S486x1)) is mapped onto the build's
#'         cytoband table
#' }
#'
#' Supported notation (ISCN 2016/2020):
#' \itemize{
#'   \item Interphase: nuc ish(ABL1,BCR)x3(ABL1 con BCRx2)[150/200],
#'         nuc ish(D7Z1x3,D7S486x1)[45/200], nuc ish(KMT2Ax2)(5'KMT2A sep 3'KMT2Ax1)[80/200],
#'         nuc ish 12p13(ETV6x2),21q22(RUNX1x3)(ETV6 con RUNX1x1)[130/200], nuc ish(ERBB2 amp)
#'   \item Metaphase with a locus: ish 22q11.2(HIRAx1), ish 7cen(D7Z1x2),7q31(D7S486x1)
#'   \item Metaphase with an aberration: ish del(22)(q11.2q11.2)(HIRA-),
#'         ish t(9;22)(q34;q11.2)(ABL1+;BCR+,ABL1+), ish der(22)t(9;22)(q34;q11.2)(BCR+,ABL1+),
#'         ish dup(17)(p11.2p11.2)(RAI1++), ish inv(16)(p13.1q22)(5'CBFB+;3'CBFB+)
#'   \item Several cell populations separated by "/" and several ish blocks in one karyotype
#' }

FISH_DATA_DIR <- "Builds/genes"
CYTOBAND_FILES <- c(
    GRCh38 = "Builds/cytoBand_GRCh38.txt",
    hg19 = "Builds/cytoBand_hg19.txt",
    hg18 = "Builds/cytoBand_hg18.txt",
    hg17 = "Builds/cytoBand_hg17.txt"
)

# Cache so the gene tables are read once per R session
fish_cache <- new.env()

#' Point the FISH decoder at another copy of its data
#'
#' Clears the cache.
#'
#' @param gene_dir folder of the gene tables (genes_<build>.txt.gz,
#'   gene_aliases.txt.gz, fish_probes_curated.txt)
#' @param cytoband_dir folder of the cytoBand_<build>.txt files
#' @return invisibly TRUE
set_fish_data_dir <- function(gene_dir = "Builds/genes", cytoband_dir = "Builds") {
    assign("FISH_DATA_DIR", gene_dir, envir = parent.env(environment()))
    assign("CYTOBAND_FILES", stats::setNames(
        file.path(cytoband_dir, paste0("cytoBand_", c("GRCh38", "hg19", "hg18", "hg17"), ".txt")),
        c("GRCh38", "hg19", "hg18", "hg17")), envir = parent.env(environment()))
    rm(list = ls(fish_cache), envir = fish_cache)
    invisible(TRUE)
}

FISH_COLUMNS <- c(
    "Sample ID", "Population", "Mode", "Aberration", "Probe", "Gene", "Chr",
    "Start", "End", "Resolved By", "Signal", "Copies", "Expected", "Call",
    "Partner", "Cells", "Percent", "Note"
)

ABERRATION_KEYWORDS <- c(
    "del", "dup", "t", "der", "inv", "ins", "i", "r", "idic", "dic", "add",
    "trp", "qdp", "hsr", "dmin", "amp", "tas", "rob", "psu", "ider", "mar",
    "fra", "inc", "neo", "tel", "trc", "rec", "dn", "e", "h", "s", "upd", "+", "-"
)

# User-supplied gene lists, probe lists and builds. Kept apart from fish_cache so
# set_fish_data_dir() does not drop them.
fish_user <- new.env()
fish_user$genes <- list()
fish_user$probes <- NULL
fish_user$cytobands <- list()

GENE_COLUMNS <- c("symbol", "chr", "start", "end", "strand", "band", "n_transcripts", "type")

# Public gene annotations a user can choose, see set_annotation(). refgene is the
# default and its files are genes_<build>.txt.gz; the others are
# genes_<build>_<annotation>.txt.gz.
ANNOTATIONS <- c(
    refgene = "UCSC refGene (NCBI RefSeq aligned by UCSC, August 2020)",
    refseq = "NCBI RefSeq (UCSC ncbiRefSeq, October 2023)",
    gencode = "GENCODE / Ensembl (GRCh38: GENCODE v40, Ensembl 106; hg19: Ensembl 75, the gene set of GENCODE v19)",
    ucsc = "UCSC Genes (knownGene, downloaded July 2015)"
)
fish_user$annotation <- "refgene"

#' File name of a gene annotation
#'
#' @param annotation name in ANNOTATIONS
#' @param build build name
#' @return file name inside the gene data folder
#' @noRd
annotation_file <- function(annotation, build) {
    paste0("genes_", build, if (annotation != "refgene") paste0("_", annotation), ".txt.gz")
}

#' Gene annotations shipped for each build
#'
#' @param build only this build, or NULL for all
#' @return data frame with build, annotation and source
list_annotations <- function(build = NULL) {
    builds <- if (is.null(build)) c("GRCh38", "hg19", "hg18", "hg17") else build
    tab <- expand.grid(annotation = names(ANNOTATIONS), build = builds, stringsAsFactors = FALSE)
    tab <- tab[file.exists(file.path(FISH_DATA_DIR, mapply(annotation_file, tab$annotation, tab$build))), ]
    data.frame(build = tab$build, annotation = tab$annotation, source = unname(ANNOTATIONS[tab$annotation]),
               stringsAsFactors = FALSE)
}

#' Choose the public gene annotation that gives gene coordinates
#'
#' A user gene list (set_gene_list()) is added to it, or used in its place.
#'
#' @param annotation refgene (default), refseq, gencode or ucsc
#' @param build build of the run; stops when the annotation is not shipped for it
#' @return Invisibly, annotation
set_annotation <- function(annotation = "refgene", build = "GRCh38") {
    annotation <- tolower(annotation)
    if (!annotation %in% names(ANNOTATIONS))
        stop("unknown annotation '", annotation, "': use ", paste(names(ANNOTATIONS), collapse = ", "))
    # the default is always allowed: a build without it places genes by their band
    if (annotation != "refgene" && !file.exists(file.path(FISH_DATA_DIR, annotation_file(annotation, basename(build))))) {
        has <- list_annotations(basename(build))$annotation
        stop("no ", annotation, " annotation for ", build, ": ",
             if (length(has)) paste("use", paste(has, collapse = ", "), "or your own gene list")
             else "no public annotation is shipped for this build, so give your own gene list")
    }
    fish_user$annotation <- annotation
    clear_merged_cache()
    invisible(annotation)
}
PROBE_COLUMNS <- c("probe", "kind", "target", "note")

#' Read a user gene or probe list
#'
#' @param x file (tab-delimited, header row, # comments) or data frame
#' @param required column names that must be present (case ignored)
#' @param optional named list of columns added with that default when missing
#' @return data frame of character columns, names lower case; stops when a
#'   required column is missing
#' @keywords internal
read_user_table <- function(x, required, optional) {
    tab <- if (is.data.frame(x)) x else utils::read.delim(x, header = TRUE, sep = "\t", quote = "",
                                                           stringsAsFactors = FALSE,
                                                           colClasses = "character",
                                                           comment.char = "#")
    colnames(tab) <- tolower(trimws(colnames(tab)))
    missing <- setdiff(required, colnames(tab))
    if (length(missing) > 0) {
        stop("list is missing column(s): ", paste(missing, collapse = ", "),
             " (needs ", paste(required, collapse = ", "), ")")
    }
    for (col in names(optional)) {
        if (!(col %in% colnames(tab))) tab[[col]] <- optional[[col]]
    }
    tab[] <- lapply(tab, as.character)
    tab
}

#' Drop the cached merged gene tables and cytobands
#'
#' Called whenever a user list or build changes.
#'
#' @return called for its side effect
#' @noRd
clear_merged_cache <- function() {
    rm(list = grep("^merged_genes:|^cyto:", ls(fish_cache), value = TRUE), envir = fish_cache)
}

#' Use a user gene list, added to the default list or in its place
#'
#' @param x File (tab-delimited with a header) or data.frame with columns symbol, chr, start,
#'   end; optional strand, band (e.g. 7q31.2) and aliases (other names, separated by |).
#'   chr may be written 7 or chr7. Coordinates are in the build named by \code{build}.
#' @param mode "append" adds the rows to the default list, and a row replaces a default gene
#'   of the same symbol; "replace" uses only this list.
#' @param build Build the coordinates belong to, e.g. "GRCh38" or a name registered with
#'   set_cytoband(). "*" (default) applies the list to whichever build is selected.
#' @return Invisibly, the number of genes read
set_gene_list <- function(x, mode = c("append", "replace"), build = "*") {
    mode <- match.arg(mode)
    tab <- read_user_table(x, c("symbol", "chr", "start", "end"),
                           list(strand = ".", band = "", n_transcripts = "", type = "", aliases = ""))
    tab$chr <- paste0("chr", sub("^chr", "", tab$chr, ignore.case = TRUE))
    if (any(is.na(suppressWarnings(as.numeric(tab$start)))) ||
        any(is.na(suppressWarnings(as.numeric(tab$end))))) {
        stop("gene list has start or end values that are not numbers")
    }
    fish_user$genes[[build]] <- list(table = tab, mode = mode)
    clear_merged_cache()
    invisible(nrow(tab))
}

#' Use a user FISH probe list, added to the curated list or in its place
#'
#' @param x File or data.frame with columns probe, kind, target; optional note. kind is
#'   "gene" (target is a gene symbol), "sts" or "band" (target is a band such as 7q31.2) or
#'   "centromere" (target is a chromosome such as 7 or X).
#' @param mode "append" (a row replaces a curated probe of the same name) or "replace".
#' @return Invisibly, the number of probes read
set_probe_list <- function(x, mode = c("append", "replace")) {
    mode <- match.arg(mode)
    tab <- read_user_table(x, c("probe", "kind", "target"), list(note = ""))
    bad <- setdiff(unique(tab$kind), c("gene", "sts", "band", "centromere"))
    if (length(bad) > 0) stop("unknown probe kind(s): ", paste(bad, collapse = ", "))
    fish_user$probes <- list(table = tab, mode = mode)
    invisible(nrow(tab))
}

#' Register a build from a UCSC cytoBand-format file (chr, start, end, band, stain)
#'
#' @param build Name to use for the build, e.g. "T2T-CHM13"
#' @param file Path to the cytoBand file
#' @return Invisibly, build
set_cytoband <- function(build, file) {
    if (!file.exists(file)) stop("cytoband file not found: ", file)
    fish_user$cytobands[[build]] <- file
    clear_merged_cache()
    invisible(build)
}

#' Drop all user gene lists, probe lists and builds, and go back to the default
#' annotation
#'
#' @return Invisibly TRUE
reset_user_lists <- function() {
    fish_user$genes <- list()
    fish_user$probes <- NULL
    fish_user$cytobands <- list()
    fish_user$annotation <- "refgene"
    clear_merged_cache()
    invisible(TRUE)
}

#' Find a user-listed gene by symbol or by one of its aliases
#'
#' @param key symbol or alias, upper case
#' @param build build of the run; lists for that build are searched, then lists
#'   for any build ("*")
#' @return the listed symbol, or NULL
user_gene_match <- function(key, build) {
    for (b in c(build, "*")) {
        user <- fish_user$genes[[b]]
        if (is.null(user)) next
        t <- user$table
        hit <- which(toupper(t$symbol) == key)
        if (length(hit) == 0) {
            hit <- which(sapply(strsplit(toupper(t$aliases), "\\|"), function(a) key %in% trimws(a)))
        }
        if (length(hit) > 0) return(t$symbol[hit[1]])
        return(NULL)
    }
    NULL
}

#' Read a table from the gene data folder (cached)
#'
#' @param name file name inside the gene data folder
#' @return data frame of character columns, or NULL when the file is missing
#' @keywords internal
read_fish_file <- function(name) {
    key <- paste0("file:", name)
    if (!exists(key, envir = fish_cache, inherits = FALSE)) {
        path <- file.path(FISH_DATA_DIR, name)
        tab <- if (file.exists(path)) {
            utils::read.delim(path, header = TRUE, sep = "\t", quote = "",
                              stringsAsFactors = FALSE, colClasses = "character",
                              na.strings = character(0))
        } else {
            NULL
        }
        assign(key, tab, envir = fish_cache)
    }
    get(key, envir = fish_cache, inherits = FALSE)
}

#' Gene coordinates for one build
#'
#' The table of the chosen annotation (set_annotation()) merged with the user gene lists (set_gene_list()) for this
#' build and for any build, cached per build.
#'
#' @param build build name
#' @return data frame with GENE_COLUMNS plus key (upper-case symbol), or NULL
#'   when the build has no genes
load_gene_table <- function(build) {
    key <- paste0("merged_genes:", build)
    if (exists(key, envir = fish_cache, inherits = FALSE)) {
        return(get(key, envir = fish_cache, inherits = FALSE))
    }
    tab <- read_fish_file(annotation_file(fish_user$annotation, build))
    # User gene lists: one registered for this build, then one for any build ("*")
    for (b in c(build, "*")) {
        user <- fish_user$genes[[b]]
        if (is.null(user)) next
        if (user$mode == "replace" || is.null(tab)) {
            tab <- user$table
        } else {
            keep <- !(toupper(tab$symbol) %in% toupper(user$table$symbol))
            tab <- rbind(tab[keep, GENE_COLUMNS], user$table[, GENE_COLUMNS])
        }
        break
    }
    if (!is.null(tab)) {
        tab$key <- toupper(tab$symbol)
    }
    assign(key, tab, envir = fish_cache)
    tab
}

#' HGNC alias table
#'
#' @return data frame of gene aliases with key (upper-case alias), or NULL
#' @keywords internal
load_alias_table <- function() {
    tab <- read_fish_file("gene_aliases.txt.gz")
    if (!is.null(tab)) {
        tab$key <- toupper(tab$alias)
    }
    tab
}

#' Curated FISH probe names, merged with the user probe list
#'
#' @return data frame with PROBE_COLUMNS plus key (upper-case probe), or NULL
#' @keywords internal
load_curated_probes <- function() {
    tab <- read_fish_file("fish_probes_curated.txt")
    user <- fish_user$probes
    if (!is.null(user)) {
        if (user$mode == "replace" || is.null(tab)) {
            tab <- user$table
        } else {
            keep <- !(toupper(tab$probe) %in% toupper(user$table$probe))
            tab <- rbind(tab[keep, PROBE_COLUMNS], user$table[, PROBE_COLUMNS])
        }
    }
    if (!is.null(tab)) {
        tab$key <- toupper(tab$probe)
    }
    tab
}

#' Cytoband table for a build
#'
#' @param build build name: shipped, registered with set_cytoband(), or the
#'   path of a cytoBand-format file
#' @param cyto_ref_table cytoband table already loaded by CytoConverter, used
#'   in place of reading one, or NULL
#' @return data frame (chr, start, end, band, stain), start and end numeric
load_cytobands <- function(build, cyto_ref_table = NULL) {
    if (!is.null(cyto_ref_table)) {
        tab <- as.data.frame(cyto_ref_table, stringsAsFactors = FALSE)
    } else {
        key <- paste0("cyto:", build)
        if (!exists(key, envir = fish_cache, inherits = FALSE)) {
            path <- if (!is.null(fish_user$cytobands[[build]])) fish_user$cytobands[[build]]
                    else if (build %in% names(CYTOBAND_FILES)) CYTOBAND_FILES[[build]]
                    else if (file.exists(build)) build
                    else stop("unknown build '", build, "': register it with set_cytoband()")
            assign(key, utils::read.delim(path, header = FALSE, comment.char = "#",
                                          stringsAsFactors = FALSE,
                                          colClasses = "character"),
                   envir = fish_cache)
        }
        tab <- get(key, envir = fish_cache, inherits = FALSE)
    }
    tab <- tab[, 1:5]
    colnames(tab) <- c("chr", "start", "end", "band", "stain")
    tab$start <- as.numeric(tab$start)
    tab$end <- as.numeric(tab$end)
    tab
}

#' Genomic span of a cytoband on one chromosome
#'
#' @param chrom Chromosome without "chr" ("7", "X")
#' @param band Band such as "q31", "q11.2", "p13q22", "cen", "pter", "qter", "p", "q"
#'   or "" for the whole chromosome
#' @param cyto cytoband table (load_cytobands())
#' @return c(start, end) or NULL
band_to_coords <- function(chrom, band, cyto) {
    rows <- cyto[cyto$chr == paste0("chr", chrom), ]
    if (nrow(rows) == 0) {
        return(NULL)
    }
    band <- gsub("\\s|~.*$", "", band)
    if (band == "") {
        return(c(min(rows$start), max(rows$end)))
    }
    if (band == "cen") {
        sel <- rows[rows$stain == "acen", ]
        if (nrow(sel) == 0) return(NULL)
        return(c(min(sel$start), max(sel$end)))
    }
    if (band %in% c("pter", "qter")) {
        sel <- rows[grepl(paste0("^", substr(band, 1, 1)), rows$band), ]
        if (nrow(sel) == 0) return(NULL)
        sel <- if (band == "pter") sel[which.min(sel$start), ] else sel[which.max(sel$end), ]
        return(c(sel$start, sel$end))
    }
    # Split ranges such as "q11.2q11.2", "p13q22" or "q31-q32" into single bands
    parts <- regmatches(band, gregexpr("(p|q)[0-9.]*", band))[[1]]
    if (length(parts) == 0) {
        return(NULL)
    }
    spans <- lapply(parts, function(b) {
        sel <- rows[startsWith(rows$band, b), ]
        if (nrow(sel) == 0 && grepl("\\.", b)) {
            # 13q14.33 written as 13q14.3: fall back to the parent band
            sel <- rows[startsWith(rows$band, sub("\\.[0-9]*$", "", b)), ]
        }
        if (nrow(sel) == 0) NULL else c(min(sel$start), max(sel$end))
    })
    spans <- spans[!sapply(spans, is.null)]
    if (length(spans) == 0) {
        return(NULL)
    }
    c(min(sapply(spans, `[`, 1)), max(sapply(spans, `[`, 2)))
}

#' Split an HGNC location into chromosome and band
#'
#' @param location e.g. "7q31.2", "Xp22.3 and Yp11.3", "17p13.1-p12" (the
#'   first location and the first band of a range are used)
#' @return list(chr, band), or NULL when it cannot be read
split_location <- function(location) {
    location <- trimws(sub(" and .*$", "", location))
    m <- regmatches(location, regexec("^([0-9]{1,2}|X|Y)(cen|p.*|q.*)?$", location))[[1]]
    if (length(m) == 0) {
        return(NULL)
    }
    band <- m[3]
    band <- sub("-.*$", "", band)
    list(chr = m[2], band = band)
}

#' Parse a locus written before a probe group
#'
#' @param prefix e.g. "7q31", "22q11.2", "7cen", "7qter", "X"
#' @return list(chr, band), or NULL when it is not a locus
parse_locus <- function(prefix) {
    prefix <- gsub("\\s", "", prefix)
    m <- regmatches(prefix, regexec("^([0-9]{1,2}|X|Y)(cen|pter|qter|(?:p|q)[0-9.]*(?:(?:p|q)[0-9.]*)?)?(~.*)?$",
                                    prefix, ignore.case = TRUE, perl = TRUE))[[1]]
    if (length(m) == 0 || prefix == "") {
        return(NULL)
    }
    list(chr = toupper(m[2]), band = tolower(m[3]))
}

#' Build a probe resolution result
#'
#' @param gene gene or probe name
#' @param chr chromosome, with or without "chr" (NA or NULL when unknown)
#' @param coords c(start, end), or NULL
#' @param by how it was resolved, e.g. "gene", "curated", "band", "unresolved"
#' @param note free-text note
#' @return list(gene, chr, start, end, by, note)
#' @keywords internal
resolved <- function(gene, chr, coords, by, note = "") {
    list(gene = gene, chr = if (is.null(chr) || is.na(chr)) NA else paste0("chr", sub("^chr", "", chr)),
         start = if (is.null(coords)) NA else coords[1],
         end = if (is.null(coords)) NA else coords[2], by = by, note = note)
}

#' Coordinates of an HGNC symbol in a build
#'
#' Looks in the gene table, then the curated loci, then places the gene by its
#' band.
#'
#' @param symbol gene symbol
#' @param build build name
#' @param cyto cytoband table
#' @param band_hint band of the gene, used when the build has no coordinates for it
#' @param locus optional list(chr, band) written before the probe group; picks
#'   the copy on that chromosome when the symbol is on several
#' @return a resolved() list, or NULL when not found
gene_coords <- function(symbol, build, cyto, band_hint = "", locus = NULL) {
    genes <- load_gene_table(build)
    if (!is.null(genes)) {
        hit <- genes[genes$key == toupper(symbol), ]
        if (nrow(hit) > 1 && !is.null(locus)) {
            same <- hit[hit$chr == paste0("chr", locus$chr), ]
            if (nrow(same) > 0) hit <- same
        }
        if (nrow(hit) > 0) {
            note <- if (nrow(hit) > 1) paste0("also on ", paste(hit$chr[-1], collapse = ",")) else ""
            return(resolved(hit$symbol[1], hit$chr[1],
                            as.numeric(c(hit$start[1], hit$end[1])), "gene", note))
        }
    }
    loci <- read_fish_file("fish_loci_coordinates.txt")
    if (!is.null(loci)) {
        hit <- loci[toupper(loci$symbol) == toupper(symbol) & loci$build == build, ]
        if (nrow(hit) > 0) {
            return(resolved(hit$symbol[1], hit$chr[1],
                            as.numeric(c(hit$start[1], hit$end[1])), "locus", hit$note[1]))
        }
    }
    loc <- split_location(band_hint)
    if (!is.null(loc)) {
        coords <- band_to_coords(loc$chr, loc$band, cyto)
        if (!is.null(coords)) {
            return(resolved(symbol, loc$chr, coords, "gene band",
                            paste0("no ", build, " coordinates for ", symbol,
                                   "; used its band ", band_hint)))
        }
    }
    NULL
}

#' Resolve one probe name to a gene and genomic coordinates
#'
#' @param probe Probe name as written ("ABL1", "5'KMT2A", "D7Z1", "CEP17", "wcp7", "TEL")
#' @param build build name: "GRCh38", "hg19", "hg18", "hg17" or one registered
#'   with set_cytoband()
#' @param locus Optional list(chr, band) from a locus written before the probe group
#' @param cyto cytoband table; NULL loads the build's
#' @param use_curated look the name up in the curated probe list first (FALSE
#'   when resolving the target of a curated probe)
#' @return list(gene, chr, start, end, by, note); by is "unresolved" when nothing matched
resolve_probe <- function(probe, build = "GRCh38", locus = NULL, cyto = NULL,
                          use_curated = TRUE) {
    if (is.null(cyto)) cyto <- load_cytobands(build)
    name <- trimws(gsub("^(LSI|CEP|TelVysion)\\s+|\\s*(5'|3')\\s*", "", probe))
    name <- gsub("^LSI\\s*", "", name)
    key <- toupper(gsub("\\s", "", name))
    if (grepl("^CEP\\s+", probe, ignore.case = TRUE)) key <- paste0("CEP", key)

    # 1. Curated probe names
    curated <- load_curated_probes()
    if (use_curated && !is.null(curated) && key %in% curated$key) {
        cur <- curated[curated$key == key, ][1, ]
        if (cur$kind == "gene") {
            hit <- resolve_probe(cur$target, build, locus, cyto, use_curated = FALSE)
            hit$note <- trimws(paste(cur$probe, "=", cur$target, hit$note))
            hit$by <- paste("curated", hit$by)
            return(hit)
        }
        if (cur$kind %in% c("sts", "band")) {
            loc <- split_location(cur$target)
            return(resolved(cur$probe, loc$chr, band_to_coords(loc$chr, loc$band, cyto),
                            paste("curated", cur$kind), cur$note))
        }
        if (cur$kind == "centromere") {
            return(resolved(cur$probe, cur$target, band_to_coords(cur$target, "cen", cyto),
                            "centromere", cur$note))
        }
    }

    # 2. Pattern-based probes
    m <- regmatches(key, regexec("^D([0-9]{1,2}|X|Y)Z[0-9]+$", key))[[1]]
    if (length(m) == 0) m <- regmatches(key, regexec("^CEP([0-9]{1,2}|X|Y)$", key))[[1]]
    if (length(m) > 0) {
        return(resolved(name, m[2], band_to_coords(m[2], "cen", cyto), "centromere"))
    }
    m <- regmatches(key, regexec("^WCP([0-9]{1,2}|X|Y)$", key))[[1]]
    if (length(m) > 0) {
        return(resolved(name, m[2], band_to_coords(m[2], "", cyto), "whole chromosome paint"))
    }
    m <- regmatches(key, regexec("^PCP([0-9]{1,2}|X|Y)(P|Q)$", key))[[1]]
    if (length(m) > 0) {
        return(resolved(name, m[2], band_to_coords(m[2], tolower(m[3]), cyto),
                        "partial chromosome paint"))
    }
    m <- regmatches(key, regexec("^(?:TEL)?([0-9]{1,2}|X|Y)(P|Q)(?:TER|TEL)?$", key, perl = TRUE))[[1]]
    if (length(m) > 0 && grepl("TE[LR]", key)) {
        return(resolved(name, m[2], band_to_coords(m[2], paste0(tolower(m[3]), "ter"), cyto),
                        "subtelomere"))
    }

    # 3. Genes from a user gene list, by symbol or alias
    user_sym <- user_gene_match(key, build)
    if (!is.null(user_sym)) {
        hit <- gene_coords(user_sym, build, cyto, "", locus)
        if (!is.null(hit)) {
            hit$by <- "user gene list"
            if (toupper(user_sym) != key) hit$note <- paste0(name, " = ", user_sym, " (user list)")
            return(hit)
        }
    }

    # 4. HGNC symbols: approved, then previous, then alias
    aliases <- load_alias_table()
    if (!is.null(aliases)) {
        hits <- aliases[aliases$key == key, ]
        if (nrow(hits) > 0) {
            hits <- hits[order(match(hits$kind, c("approved", "previous", "alias"))), ]
            best_kind <- hits$kind[1]
            cand <- hits[hits$kind == best_kind, ]
            if (nrow(cand) > 1 && !is.null(locus)) {
                same <- cand[sapply(cand$band, function(b) {
                    l <- split_location(b); !is.null(l) && l$chr == locus$chr
                }), ]
                if (nrow(same) > 0) cand <- same
            }
            hit <- gene_coords(cand$symbol[1], build, cyto, cand$band[1], locus)
            if (!is.null(hit)) {
                notes <- c(
                    if (best_kind != "approved") paste0(name, " is an HGNC ", best_kind,
                                                        " symbol of ", cand$symbol[1]),
                    if (nrow(cand) > 1) paste0("ambiguous: also ",
                                               paste(cand$symbol[-1], collapse = ",")),
                    if (hit$note != "") hit$note
                )
                hit$note <- paste(notes, collapse = "; ")
                if (best_kind != "approved") hit$by <- paste("HGNC", best_kind, "symbol")
                return(hit)
            }
        }
    }

    # 5. Fall back to the band written before the probe group
    if (!is.null(locus) && !identical(locus$fallback, FALSE)) {
        coords <- band_to_coords(locus$chr, locus$band, cyto)
        if (!is.null(coords)) {
            return(resolved(name, locus$chr, coords, "written band",
                            paste0("probe name not recognised; used ", locus$chr, locus$band)))
        }
    }
    resolved(name, NA, NULL, "unresolved", "probe name not recognised")
}

#' Split a string at separators that are outside parentheses and brackets
#'
#' @param s one string
#' @param seps one or more one-character separators
#' @return the pieces
#' @keywords internal
split_top <- function(s, seps = ",") {
    chars <- strsplit(s, "")[[1]]
    out <- character(0)
    depth <- 0
    cur <- ""
    for (ch in chars) {
        if (ch %in% c("(", "[")) depth <- depth + 1
        if (ch %in% c(")", "]")) depth <- depth - 1
        if (depth == 0 && ch %in% seps) {
            out <- c(out, cur)
            cur <- ""
        } else {
            cur <- paste0(cur, ch)
        }
    }
    c(out, cur)
}

#' Split a FISH item into its prefix and probe groups
#'
#' "prefix(g1)x2(g2)" gives the prefix and a list of groups, each with its text
#' before it (lead), its content, its multiplier or state (x2, amp, enh, dim)
#' and the text after it.
#'
#' @param item one FISH item
#' @return list(prefix, groups = list of list(lead, content, mult, tail))
#' @keywords internal
split_groups <- function(item) {
    chars <- strsplit(item, "")[[1]]
    first <- match("(", chars)
    if (is.na(first)) {
        return(list(prefix = item, groups = list()))
    }
    prefix <- if (first > 1) paste(chars[1:(first - 1)], collapse = "") else ""
    groups <- list()
    i <- first
    lead <- ""
    n <- length(chars)
    while (i <= n) {
        if (chars[i] == "(") {
            depth <- 0
            j <- i
            repeat {
                if (chars[j] == "(") depth <- depth + 1
                if (chars[j] == ")") depth <- depth - 1
                if (depth == 0 || j == n) break
                j <- j + 1
            }
            content <- paste(chars[(i + 1):max(i + 1, j - 1)], collapse = "")
            if (j == i + 1) content <- ""
            k <- j + 1
            tail <- ""
            while (k <= n && chars[k] != "(") {
                tail <- paste0(tail, chars[k])
                k <- k + 1
            }
            mult <- regmatches(tail, regexec("^\\s*x\\s*([0-9]+(~[0-9]+)?|>[0-9]+)c?", tail))[[1]]
            if (length(mult) == 0) {
                st <- regmatches(tail, regexec("^\\s*(amp|enh|dim)\\b", tail))[[1]]
                if (length(st) > 0) mult <- c(st[1], st[2])
            }
            groups[[length(groups) + 1]] <- list(
                lead = lead, content = content,
                mult = if (length(mult) > 0) mult[2] else NA,
                tail = if (length(mult) > 0) sub("^\\s*(x\\s*[0-9~>]+c?|amp|enh|dim)", "", tail) else tail
            )
            lead <- groups[[length(groups)]]$tail
            i <- k
        } else {
            i <- i + 1
        }
    }
    list(prefix = prefix, groups = groups)
}

#' Does a group hold chromosomes or bands rather than probes?
#'
#' @param content text inside one pair of parentheses
#' @return TRUE for chromosomes ("9;22") or bands ("q34;q11.2", "p13.1q22", "q10")
#' @keywords internal
is_structure_group <- function(content) {
    c2 <- gsub("\\s", "", sub("\\s+or\\s+.*$", "", content))  # "q13.13q13.3 or q13.3"
    grepl("^[0-9XY;]+$", c2) ||
        grepl("^(([0-9]{1,2}|X|Y)?(cen|pter|qter|ter|p|q)[0-9.?]*[~;\\-]?|::|:|->|\\?)+$", c2)
}

#' Parse one signal token inside a probe group
#'
#' @param tok token, e.g. "ABL1x3", "BCR+", "ABL1 con BCRx2", "RUNX1 amp"
#' @param mult multiplier or state written after the group ("2", "amp", ...), or NA
#' @return list of probe signals, each list(probe, names, signal, copies,
#'   partner, relation); con/sep tokens return the first probe with its partner
#' @keywords internal
parse_token <- function(tok, mult) {
    tok <- trimws(tok)
    if (tok == "") return(list())
    group_state <- if (!is.na(mult) && mult %in% c("amp", "enh", "dim")) mult else NA
    if (!is.na(group_state)) mult <- NA
    tok <- sub("(x\\s*[0-9]+(~[0-9]+)?)c$", "\\1", tok)
    # "RUNX1amp" written without a space, unless the whole token is a gene symbol (e.g. CAMP)
    if (grepl("[^ ]amp$", tok)) {
        al <- load_alias_table()
        if (is.null(al) || !(toupper(tok) %in% al$key)) tok <- sub("amp$", " amp", tok)
    }
    rel <- regmatches(tok, regexec("^(.*?)\\s+(con|sep)\\s+(.*?)\\s*(?:x\\s*([0-9]+(?:~[0-9]+)?))?$",
                                   tok, perl = TRUE))[[1]]
    if (length(rel) > 0) {
        count <- if (rel[5] != "") rel[5] else if (!is.na(mult)) mult else "1"
        return(list(list(probe = trimws(strsplit(rel[2], "/|::")[[1]][1]), signal = paste0(rel[3], " x", count),
                         copies = count, partner = trimws(rel[4]), relation = rel[3])))
    }
    m <- regmatches(tok, regexec(paste0(
        "^(.+?)\\s*(\\+\\+|\\+|-|x\\s*[0-9]+(?:~[0-9]+)?|x\\s*>\\s*[0-9]+|\\s+amp|\\s+dim|\\s+enh)?$"),
        tok, perl = TRUE))[[1]]
    if (length(m) == 0) return(list())
    state <- gsub("\\s", "", m[3])
    if (state == "" && !is.na(mult)) state <- paste0("x", mult)
    if (state == "" && !is.na(group_state)) state <- group_state
    copies <- if (grepl("^x", state)) sub("^x", "", state) else NA
    # Dual-colour names written as one probe, e.g. BCR/ABL1 or BCR::ABL1
    names <- trimws(strsplit(m[2], "/|::")[[1]])
    names <- names[names != ""]
    list(list(probe = trimws(m[2]), names = names, signal = if (state == "") "+" else state,
              copies = copies, partner = "", relation = ""))
}

#' Combine the resolutions of a contig into one span
#'
#' @param res_list resolved() lists of the probes of a contig (A/B/C on one chromosome)
#' @return one resolved() list spanning them all (the first one when none resolved)
#' @keywords internal
merge_resolutions <- function(res_list) {
    ok <- Filter(function(r) !is.na(r$chr), res_list)
    if (length(ok) == 0) return(res_list[[1]])
    list(gene = paste(unique(sapply(ok, `[[`, "gene")), collapse = "/"), chr = ok[[1]]$chr,
         start = min(sapply(ok, `[[`, "start")), end = max(sapply(ok, `[[`, "end")),
         by = paste(unique(sapply(ok, `[[`, "by")), collapse = ", "),
         note = paste(unique(Filter(nzchar, sapply(ok, `[[`, "note"))), collapse = "; "))
}

#' Extra signals that come from fusions are not gains
#'
#' A probe in k fusion (con) signals shows (expected - 1 + k) signals with a balanced
#' dual-fusion probe set, e.g. (ABL1,BCR)x3(ABL1 con BCRx2). Those rows are called
#' "Rearranged (fusion signals)" in place of Gain.
#'
#' @param rows list of FISH table rows (character vectors in FISH_COLUMNS order)
#' @param item_start index of the first row of the current item
#' @param build build name
#' @param cyto cytoband table
#' @return rows, with the Call of those rows changed
#' @keywords internal
adjust_fusion_counts <- function(rows, item_start, build, cyto) {
    if (length(rows) < item_start) return(rows)
    idx <- item_start:length(rows)
    fus <- Filter(function(i) rows[[i]][14] == "Fusion", idx)
    if (length(fus) == 0) return(rows)
    k <- list()
    for (i in fus) {
        n <- suppressWarnings(as.numeric(rows[[i]][12]))
        if (is.na(n)) n <- 1
        partner <- resolve_probe(rows[[i]][15], build, NULL, cyto)$gene
        for (gname in unique(c(rows[[i]][6], partner))) {
            k[[gname]] <- (if (is.null(k[[gname]])) 0 else k[[gname]]) + n
        }
    }
    for (i in idx) {
        r <- rows[[i]]
        if (r[14] == "Gain" && !is.null(k[[r[6]]]) && !is.na(r[12])) {
            vals <- suppressWarnings(as.numeric(strsplit(r[12], "~")[[1]]))
            exp <- suppressWarnings(as.numeric(r[13]))
            if (!any(is.na(vals)) && !is.na(exp) && all(vals <= exp - 1 + k[[r[6]]])) {
                rows[[i]][14] <- "Rearranged (fusion signals)"
            }
        }
    }
    rows
}

#' Sex chromosome complement of a karyotype
#'
#' @param karyotype karyotype string, e.g. "46,XY,..."
#' @return c(X = copies, Y = copies), or NULL when the karyotype gives none
#' @keywords internal
sex_complement <- function(karyotype) {
    m <- regmatches(karyotype, regexec("^\\s*[0-9]+(?:[~-][0-9]+)?(?:<[0-9n~]+>)?,\\s*([XYxy]+)\\b",
                                       karyotype, perl = TRUE))[[1]]
    if (length(m) == 0) return(NULL)
    sx <- toupper(m[2])
    c(X = lengths(regmatches(sx, gregexpr("X", sx))),
      Y = lengths(regmatches(sx, gregexpr("Y", sx))))
}

#' Expected copies of a probe on one chromosome in a normal cell
#'
#' @param chr chromosome, e.g. "chr7" (NA gives NA)
#' @param sex sex_complement() result, or NULL
#' @param ploidy expected autosome copies
#' @return number of copies; NA for X or Y when the sex is unknown
#' @keywords internal
expected_copies <- function(chr, sex, ploidy = 2) {
    if (is.na(chr)) return(NA)
    chrom <- sub("^chr", "", chr)
    if (chrom %in% c("X", "Y")) {
        if (is.null(sex)) return(NA)
        return(unname(sex[chrom]) * ploidy / 2)
    }
    ploidy
}

#' Call one FISH signal
#'
#' @param sig parsed signal (parse_token())
#' @param expected expected copies (expected_copies())
#' @param context "count" (signal counts with no locus), "aberration" (signals on a
#'   rearranged chromosome) or "locus" (signals at a locus written before the group)
#' @param keyword abnormality keyword of the item, e.g. "inv", "del"
#' @return a call such as "Gain", "Loss", "Normal", "Fusion", "Split
#'   (rearranged)", "Amplification", "Absent at band (inversion)"
#' @keywords internal
call_signal <- function(sig, expected, context, keyword = "") {
    if (sig$relation == "con") return("Fusion")
    if (sig$relation == "sep") return("Split (rearranged)")
    s <- sig$signal
    if (s == "amp") return("Amplification")
    if (s == "dim") return("Diminished signal")
    if (s == "enh") return("Enhanced signal")
    if (context == "aberration" && keyword == "inv") {
        # In an inversion a missing signal at one band means the probe moved, not that it was lost
        if (s == "-") return("Absent at band (inversion)")
        if (s == "+") return("Present")
    }
    if (context == "aberration") {
        if (s == "-") return("Loss")
        if (s == "++") return("Gain")
        if (s == "+") return("Present")
    }
    if (s == "-") return("Absent")
    if (s %in% c("+", "++")) return("Present")
    if (!is.na(sig$copies)) {
        if (grepl("^>", sig$copies)) return("Amplification")
        vals <- as.numeric(strsplit(sig$copies, "~")[[1]])
        if (is.na(expected)) return("Count")
        if (all(vals > expected)) return("Gain")
        if (all(vals < expected)) return("Loss")
        if (all(vals == expected)) return("Normal")
        return("Variable")
    }
    "Present"
}

#' Find the ish blocks in a karyotype
#'
#' @param karyotype full result string
#' @return list of list(mode, text); mode is "nuc ish", "ish" or "rev ish"
#' @keywords internal
split_ish_blocks <- function(karyotype) {
    pos <- gregexpr("(nuc|rev|con)?\\s*ish", karyotype, perl = TRUE)[[1]]
    if (pos[1] == -1) return(list())
    starts <- as.integer(pos)
    ends <- c(starts[-1] - 1, nchar(karyotype))
    lapply(seq_along(starts), function(i) {
        txt <- substr(karyotype, starts[i], ends[i])
        mode <- if (grepl("^nuc", txt)) "nuc ish" else if (grepl("^rev", txt)) "rev ish" else "ish"
        body <- sub("^(nuc|rev|con)?\\s*ish\\s*", "", txt)
        # Stop at the next method in a mixed-methods result: ".arr[GRCh38] ...", ".rsa ...", ".sseq ..."
        body <- sub("\\.\\s*(arr|rsa|sseq|seq|cgh|mlpa|ogm|ms)\\b.*$", "", body, perl = TRUE)
        body <- sub("[.,;\\s]+$", "", body, perl = TRUE)
        list(mode = mode, text = body)
    })
}

#' Strip the ish part from a karyotype
#'
#' @param karyotype full result string
#' @return the conventional karyotype before the ish part
strip_ish <- function(karyotype) {
    trimws(sub("[.,]?\\s*(nuc|rev|con)?\\s*ish.*$", "", karyotype, perl = TRUE))
}

#' Decode the FISH part of one karyotype
#'
#' @param karyotype Full karyotype string, e.g. "47,XY,+8[12].nuc ish(D8Z2x3)[180/200]"
#' @param sample Sample identifier used in the output
#' @param build Reference build: "GRCh38", "hg19", "hg18" or "hg17"
#' @param cyto_ref_table Optional cytoband table already loaded by CytoConverter
#' @param ploidy Expected number of autosome copies (default 2)
#' @return list(Fish_table = character matrix with FISH_COLUMNS, Warnings = character vector)
DecodeFISH <- function(karyotype, sample = "sample", build = "GRCh38",
                       cyto_ref_table = NULL, ploidy = 2) {
    cyto <- load_cytobands(build, cyto_ref_table)
    sex <- sex_complement(strip_ish(karyotype))
    rows <- list()
    warns <- character(0)
    pop_index <- 0
    cell_pattern <- "\\[\\s*(cp)?\\s*([0-9]+)\\s*(?:/\\s*([0-9]+))?\\s*\\]\\s*$"

    for (block in split_ish_blocks(karyotype)) {
        if (block$mode == "rev ish") {
            warns <- c(warns, paste0("rev ish (CGH) not decoded: ", block$text))
            next
        }
        for (pop in split_top(block$text, "/")) {
            # chi (chimera) and mos (mosaic) labels before a population
            pop <- trimws(sub("^\\s*(chi|mos)\\s+", "", pop))
            if (pop == "") next
            pop_index <- pop_index + 1
            cells <- regmatches(pop, regexec(cell_pattern, pop, perl = TRUE))[[1]]
            cell_txt <- ""
            pct <- NA
            if (length(cells) > 0) {
                cell_txt <- if (cells[4] != "") paste0(cells[3], "/", cells[4]) else cells[3]
                if (cells[4] != "") pct <- round(100 * as.numeric(cells[3]) / as.numeric(cells[4]), 1)
                pop <- sub("\\[[^]]*\\]\\s*$", "", pop)
            }
            for (item in split_top(pop, ",")) {
                item <- trimws(item)
                if (item == "") next
                # A cell count can also follow each item: (CDKN2Ax2)[200],(IGHx3)[60/200]
                item_cells <- regmatches(item, regexec(cell_pattern, item, perl = TRUE))[[1]]
                item_cell_txt <- cell_txt
                item_pct <- pct
                if (length(item_cells) > 0) {
                    item_cell_txt <- if (item_cells[4] != "") paste0(item_cells[3], "/", item_cells[4]) else item_cells[3]
                    item_pct <- if (item_cells[4] != "") round(100 * as.numeric(item_cells[3]) / as.numeric(item_cells[4]), 1) else NA
                    item <- trimws(sub("\\[[^]]*\\]\\s*$", "", item))
                }
                sg <- split_groups(item)
                prefix <- trimws(sg$prefix)
                locus <- parse_locus(prefix)
                keyword <- tolower(sub("^([a-z+-]+).*$", "\\1", prefix, ignore.case = TRUE))
                context <- if (prefix == "") "count"
                    else if (!is.null(locus)) "locus"
                    else if (keyword %in% ABERRATION_KEYWORDS) "aberration"
                    else "unknown"
                if (context == "unknown" || length(sg$groups) == 0) {
                    warns <- c(warns, paste0("FISH segment not decoded: ", item))
                    next
                }
                probe_groups <- Filter(function(g) !is_structure_group(g$content), sg$groups)
                structure_groups <- Filter(function(g) is_structure_group(g$content), sg$groups)
                aberration <- if (context == "aberration") {
                    paste0(prefix, paste0(sapply(structure_groups, function(g) {
                        paste0(g$lead, "(", g$content, ")")
                    }), collapse = ""))
                } else if (context == "locus") prefix else ""
                # Derivative chromosomes named in the aberration, for location hints
                chroms <- if (length(structure_groups) > 0) {
                    strsplit(gsub("\\s", "", structure_groups[[1]]$content), ";")[[1]]
                } else character(0)
                # Bands written for each chromosome: t(2;17)(q32;q24.3) -> q32, q24.3
                bands <- if (length(structure_groups) > 1) {
                    gsub("\\?", "", strsplit(gsub("\\s", "", structure_groups[[2]]$content), ";")[[1]])
                } else if (length(structure_groups) == 1 && !grepl("^[0-9XY;]+$", structure_groups[[1]]$content)) {
                    character(0)
                } else character(0)
                if (length(probe_groups) == 0) {
                    warns <- c(warns, paste0("FISH segment has no probes: ", item))
                    next
                }
                item_start <- length(rows) + 1
                for (g in probe_groups) {
                    parts <- split_top(g$content, ";")
                    for (pi in seq_along(parts)) {
                        for (tok in split_top(parts[pi], ",")) {
                            for (sig0 in parse_token(tok, g$mult)) {
                              # A contig written A/B/C is one signal when its probes sit together;
                              # dual-colour names on different chromosomes (BCR/ABL) stay separate
                              nms <- if (is.null(sig0$names)) sig0$probe else sig0$names
                              res_list <- lapply(nms, function(nm) resolve_probe(nm, build, locus, cyto))
                              chrs <- unique(sapply(res_list, function(r) r$chr))
                              one <- length(nms) == 1 || (length(chrs) == 1 && !is.na(chrs[1]))
                              sig_list <- if (one) list(sig0) else lapply(nms, function(nm) {
                                  x <- sig0; x$probe <- nm; x$names <- nm; x })
                              for (sig in sig_list) {
                                hint <- locus
                                if (is.null(hint) && length(chroms) >= pi &&
                                    grepl("^([0-9]{1,2}|X|Y)$", chroms[pi])) {
                                    hint <- list(chr = chroms[pi], band = "", fallback = FALSE)
                                    if (length(bands) >= pi && grepl("^(p|q)[0-9.]+$", bands[pi])) {
                                        # Used only to choose between same-named genes; an unknown probe
                                        # is not placed at the breakpoint, since it may come from the partner
                                        hint <- list(chr = chroms[pi], band = bands[pi], fallback = FALSE)
                                    }
                                }
                                nms <- if (is.null(sig$names)) sig$probe else sig$names
                                res <- if (length(nms) == 1) resolve_probe(nms, build, hint, cyto)
                                       else merge_resolutions(lapply(nms, function(nm) resolve_probe(nm, build, hint, cyto)))
                                if (res$by == "unresolved") {
                                    warns <- c(warns, paste0("Unresolved FISH probe ", sig$probe,
                                                             " in ", item))
                                }
                                if (!is.null(locus) && !is.na(res$chr) && sig$relation == "" &&
                                    res$chr != paste0("chr", locus$chr)) {
                                    res$note <- trimws(paste(res$note, "; written locus is",
                                                             prefix))
                                }
                                exp <- if (sig$relation != "") 0
                                       else if (context == "aberration") 1
                                       else expected_copies(res$chr, sex, ploidy)
                                # Chromosome the signal sits on: der(22) -> 22, t(9;22)(..)(A;B) -> 9 / 22
                                host <- if (length(parts) > 1 && length(parts) == length(chroms)) chroms[pi]
                                        else if (length(parts) == 1 && length(chroms) == 1) chroms[1]
                                        else NA
                                where <- if (context == "aberration" && length(parts) > 1 &&
                                             !is.na(host)) paste0(" on ", host) else ""
                                call <- call_signal(sig, exp, context, keyword)
                                if (context == "aberration" && call == "Present" && !is.na(host) &&
                                    !is.na(res$chr) && res$chr != paste0("chr", host) &&
                                    grepl("^(t|der|ins|dic|idic|add|rob)\\b|t\\(", aberration)) {
                                    call <- paste0("Translocated (", sub("^chr", "", res$chr),
                                                   " material on ", host, ")")
                                }
                                rows[[length(rows) + 1]] <- c(
                                    sample, pop_index, block$mode, paste0(aberration, where),
                                    sig$probe, res$gene, res$chr,
                                    format(res$start, scientific = FALSE, trim = TRUE),
                                    format(res$end, scientific = FALSE, trim = TRUE),
                                    res$by, sig$signal,
                                    if (is.na(sig$copies)) NA else sig$copies,
                                    exp, call,
                                    sig$partner, item_cell_txt, item_pct, res$note
                                )
                              }
                            }
                        }
                    }
                }
                rows <- adjust_fusion_counts(rows, item_start, build, cyto)
            }
        }
    }
    tab <- if (length(rows) > 0) do.call(rbind, rows) else matrix(character(0), ncol = length(FISH_COLUMNS))
    tab[tab %in% c("NA")] <- NA
    colnames(tab) <- FISH_COLUMNS
    list(Fish_table = tab, Warnings = unique(warns))
}
