# Example helper: every leukemia and lymphoma case in the Mitelman database,
# as CytoConverter input plus a cancer-type annotation, for the cohort
# clustering example (run_leukemia_lymphoma.R).
#
# Uses the database's public export (Mitelman F, Johansson B, Mertens F, eds.
# Mitelman Database of Chromosome Aberrations and Gene Fusions in Cancer,
# https://mitelmandatabase.isb-cgc.org), downloaded once into db_dir.
#
# Morphology groups (first two digits of the morphology code):
#   10 acute undifferentiated / biphenotypic leukemia   11 acute myeloid leukemia
#   12 chronic myeloid leukemia                         16 precursor lymphoblastic leukemia/lymphoma
#   18 mature B-cell neoplasms                          19 mature T/NK-cell neoplasms
#   20 Hodgkin lymphoma
# MDS, MPN, MDS/MPN and plasma cell neoplasms are left out.
# One karyotype per case: the first investigation, long form when given.

leukemia_lymphoma_groups <- c(
    "10" = "Acute undifferentiated/biphenotypic leukemia",
    "11" = "Acute myeloid leukemia",
    "12" = "Chronic myeloid leukemia",
    "16" = "Precursor lymphoblastic leukemia/lymphoma",
    "18" = "Mature B-cell neoplasm",
    "19" = "Mature T/NK-cell neoplasm",
    "20" = "Hodgkin lymphoma")

#' Leukemia and lymphoma cases from the Mitelman database
#'
#' Downloads the public export once into db_dir and takes every case in the
#' morphology groups, one karyotype per case (the first investigation, long
#' form when given).
#'
#' @param db_dir folder for the downloaded export (reused when present)
#' @param groups named vector: morphology group code (first two digits of the
#'   morphology code) -> cancer group name; default leukemia_lymphoma_groups
#' @return list(input = data frame of id and karyotype (CytoConverter input),
#'   annotation = data frame of Sample ID, Cancer group, Cancer type, Morphology code)
mitelman_leukemia_lymphoma <- function(db_dir = file.path(tempdir(), "mitelman_db"),
                                       groups = leukemia_lymphoma_groups) {
    files <- c("CYTINV.TXT.DATA", "CYTOGEN.TXT.DATA", "KODER.TXT.DATA")
    if (!all(file.exists(file.path(db_dir, files)))) {
        dir.create(db_dir, showWarnings = FALSE, recursive = TRUE)
        zip <- file.path(db_dir, "mitelman_db.zip")
        utils::download.file("https://storage.googleapis.com/mitelman-data-files/prod/mitelman_db.zip",
                             zip, mode = "wb", quiet = TRUE)
        utils::unzip(zip, files = files, exdir = db_dir)
    }
    rd <- function(f) utils::read.delim(file.path(db_dir, f), quote = "", stringsAsFactors = FALSE,
                                        colClasses = "character", encoding = "UTF-8", check.names = FALSE)
    inv <- rd("CYTINV.TXT.DATA"); gen <- rd("CYTOGEN.TXT.DATA"); kod <- rd("KODER.TXT.DATA")
    morph <- kod[kod$KodTyp == "MORPH", ]
    gen$key <- paste(trimws(gen$RefNo), trimws(gen$CaseNo))
    gen$group <- groups[substr(trimws(gen$Morph), 1, 2)]
    gen <- gen[!is.na(gen$group), ]
    inv <- inv[trimws(inv$InvNo) == "1", ]
    inv$key <- paste(trimws(inv$RefNo), trimws(inv$CaseNo))
    inv <- inv[inv$key %in% gen$key & !duplicated(inv$key), ]
    kary <- ifelse(nchar(trimws(inv$KaryLong)) > 0, trimws(inv$KaryLong), trimws(inv$KaryShort))
    ok <- nchar(kary) > 0
    inv <- inv[ok, ]; kary <- kary[ok]
    ids <- paste0("MIT", trimws(inv$RefNo), "_", trimws(inv$CaseNo))
    g <- gen[match(inv$key, gen$key), ]
    list(input = data.frame(id = ids, karyotype = kary, stringsAsFactors = FALSE),
         annotation = data.frame("Sample ID" = ids,
                                 "Cancer group" = unname(g$group),
                                 "Cancer type" = morph$Benamning[match(trimws(g$Morph), morph$Kod)],
                                 "Morphology code" = trimws(g$Morph),
                                 check.names = FALSE, stringsAsFactors = FALSE))
}
