# Example helper: look up Mitelman cancer types for the cluster example.
#' Cancer type (and other case data) for Mitelman cases, from the database
#'
#' For the cluster example only: the annotation is taken from the database
#' when the input has none. cluster_cytoconverter() itself needs it as input. Downloads the public export
#' (Mitelman F, Johansson B, Mertens F, eds. Mitelman Database of Chromosome
#' Aberrations and Gene Fusions in Cancer, https://mitelmandatabase.isb-cgc.org)
#' once into db_dir.
#' @param ids sample ids
#' @param id_pattern regular expression with two groups, RefNo and CaseNo
#'   (default "MIT<RefNo>_<CaseNo>", as in tests/cluster_example). A data.frame
#'   with columns id, RefNo, CaseNo can be passed as `cases` instead.
#' @param cases optional data.frame(id, RefNo, CaseNo)
#' @param db_dir where the export is (or is downloaded to)
#' @return data.frame: Sample ID, Cancer type (morphology name), Morphology code,
#'   Topography, Sex, Age; NA where a case is not found
mitelman_annotation <- function(ids, id_pattern = "^MIT([0-9]+)_(.+)$", cases = NULL,
                                db_dir = file.path(tempdir(), "mitelman_db")) {
    if (is.null(cases)) {
        m <- regmatches(ids, regexec(id_pattern, ids))
        cases <- data.frame(id = ids,
                            RefNo = vapply(m, function(x) if (length(x) == 3) x[2] else NA_character_, character(1)),
                            CaseNo = vapply(m, function(x) if (length(x) == 3) x[3] else NA_character_, character(1)),
                            stringsAsFactors = FALSE)
    }
    gen <- file.path(db_dir, "CYTOGEN.TXT.DATA"); kod <- file.path(db_dir, "KODER.TXT.DATA")
    if (!file.exists(gen) || !file.exists(kod)) {
        dir.create(db_dir, showWarnings = FALSE, recursive = TRUE)
        zip <- file.path(db_dir, "mitelman_db.zip")
        utils::download.file("https://storage.googleapis.com/mitelman-data-files/prod/mitelman_db.zip", zip, mode = "wb", quiet = TRUE)
        utils::unzip(zip, files = c("CYTOGEN.TXT.DATA", "KODER.TXT.DATA"), exdir = db_dir)
    }
    rd <- function(f) utils::read.delim(f, quote = "", stringsAsFactors = FALSE, colClasses = "character",
                                        encoding = "UTF-8", check.names = FALSE)
    g <- rd(gen); k <- rd(kod)
    morph <- k[k$KodTyp == "MORPH", ]; topo <- k[k$KodTyp == "TOP", ]
    key <- paste(trimws(g$RefNo), trimws(g$CaseNo))
    w <- match(paste(cases$RefNo, cases$CaseNo), key)
    mc <- trimws(g$Morph[w]); tc <- trimws(g$Topo[w])
    data.frame("Sample ID" = cases$id,
               "Cancer type" = morph$Benamning[match(mc, morph$Kod)],
               "Morphology code" = mc,
               "Topography" = topo$Benamning[match(tc, topo$Kod)],
               "Sex" = trimws(g$Sex[w]), "Age" = suppressWarnings(as.numeric(g$Age[w])),
               check.names = FALSE, stringsAsFactors = FALSE)
}
