#' Reference builds: the four shipped cytoband files plus builds a user adds
#'
#' A build is named by its cytoband file Builds/cytoBand_<name>.txt (UCSC
#' cytoBand format: chrom, start, end, band, stain; no header). Anywhere a
#' build is asked for (CytoConverter(build = ), main.R --build, the graphs),
#' you can give a shipped name (GRCh38, hg19, hg18, hg17), the name of a build
#' added with add_build(), or the path of a cytoBand-format file.

shipped_builds <- c("GRCh38", "hg19", "hg18", "hg17")

#' Find the cytoband file of a build
#'
#' @param build a build name (GRCh38, hg19, hg18, hg17 or one added with
#'   add_build()) or the path of a cytoBand-format file; NULL or "" means GRCh38
#' @return the file path: the path itself when it is a file, else
#'   Builds/cytoBand_<build>.txt; NA when there is no such file
#' @examples
#' \dontrun{
#' cytoband_file("hg19")   # "Builds/cytoBand_hg19.txt"
#' }
cytoband_file <- function(build = "GRCh38") {
    if (is.null(build) || !nchar(build)) build <- "GRCh38"
    if (file.exists(build) && !dir.exists(build)) return(build)
    f <- file.path("Builds", paste0("cytoBand_", build, ".txt"))
    if (file.exists(f)) f else NA_character_
}

#' List the builds that can be named
#'
#' @return a data frame with columns build (the name to pass as build) and
#'   source ("shipped" for GRCh38, hg19, hg18, hg17; "added" for builds saved
#'   with add_build())
list_builds <- function() {
    f <- list.files("Builds", pattern = "^cytoBand_.*\\.txt$")
    n <- sub("^cytoBand_(.*)\\.txt$", "\\1", f)
    data.frame(build = n, source = ifelse(n %in% shipped_builds, "shipped", "added"), stringsAsFactors = FALSE)
}

#' Check a cytoband file
#'
#' Stops with a message naming the problem unless the file has five
#' tab-separated columns (chrom, start, end, band, stain), numeric start < end
#' on every line and chromosomes named chr1, chr2 ... chrX, chrY.
#'
#' @param file path of a cytoBand-format file (UCSC cytoBand.txt layout, no header)
#' @return invisibly TRUE when the file is valid; otherwise an error
validate_cytoband <- function(file) {
    b <- utils::read.delim(file, header = FALSE, stringsAsFactors = FALSE, colClasses = "character")
    if (ncol(b) < 5) stop("cytoband file ", file, ": needs 5 tab-separated columns (chrom, start, end, band, stain)")
    s <- suppressWarnings(as.numeric(b[, 2])); e <- suppressWarnings(as.numeric(b[, 3]))
    bad <- which(is.na(s) | is.na(e) | e <= s)
    if (length(bad)) stop("cytoband file ", file, ": bad start/end on line(s) ", paste(head(bad, 10), collapse = ", "))
    if (!any(grepl("^chr", b[, 1]))) stop("cytoband file ", file, ": chromosomes must be named chr1, chr2 ... chrX, chrY")
    if (!all(grepl("^[pq]", b[, 4]))) stop("cytoband file ", file, ": band names must start with p or q")
    invisible(b)
}

#' Add a build under a name
#'
#' Copies a cytoband file to Builds/cytoBand_<name>.txt after validate_cytoband(),
#' so that build = "<name>" (and main.R --build <name>) finds it from then on.
#'
#' @param name build name: letters, digits, _ . or -; a shipped build (GRCh38,
#'   hg19, hg18, hg17) cannot be replaced
#' @param file path of the cytoBand-format file
#' @return invisibly, the path of the saved file
#' @examples
#' \dontrun{
#' add_build("T2T", "chm13_cytoBand.txt")
#' CytoConverter(x, build = "T2T")
#' }
add_build <- function(name, file) {
    if (!grepl("^[A-Za-z0-9_.-]+$", name)) stop("build name may use letters, digits and _ . -")
    if (name %in% shipped_builds) stop(name, " is a shipped build and cannot be replaced; add yours under another name")
    validate_cytoband(file)
    dest <- file.path("Builds", paste0("cytoBand_", name, ".txt"))
    file.copy(file, dest, overwrite = TRUE)
    invisible(dest)
}

#' Remove an added build
#'
#' @param name name of a build saved with add_build(); shipped builds cannot be removed
#' @return TRUE when the file was removed, FALSE when there was no such build
remove_build <- function(name) {
    if (name %in% shipped_builds) stop(name, " is a shipped build")
    f <- file.path("Builds", paste0("cytoBand_", name, ".txt"))
    if (file.exists(f)) file.remove(f) else FALSE
}
