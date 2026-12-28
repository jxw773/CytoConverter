mod_rowparser <- modules::use('modules/rowparser.R')
mod_colparser <- modules::use('modules/colparser.R')
mod_fusionpaths <- modules::use('modules/fusionpaths.R')
mod_fusiontags <- modules::use('modules/fusiontags.R')
mod_methods <- modules::use('modules/methods.R')
mod_ploidy <- modules::use('modules/ploidy.R')
mod_status <- modules::use('modules/status.R')


#' Banded-karyotype parser (the original CytoConverter)
#'
#' Parses ISCN karyotypes into gains and losses and, with count_fusions, rebuilds
#' the abnormal chromosomes. CytoConverter() calls it once per technique part
#' and adds mixed-method, segment, FISH and tag handling; call that instead.
#'
#' @inheritParams CytoConverter
#' @return the Result, Error_log, Fusion_table, List_of_samples,
#'   Derivative_table, Fusion_junctions, Fusion_notes, Breakpoint_table and
#'   Fusion_table_legacy entries described in CytoConverter(), or an error
#'   string when the build is not found
#' @keywords internal
CytoConverter_core <- function(
        in_data,
        build = "GRCh38",
        constitutional = T,
        guess = F,
        guess_q = F,
        guess_by_first_val = F,
        forMtn = T,
        orOption = T,
        sexstimate = F,
        allow_Shorthand = F,
        count_fusions=F,
        include_normals_graph=F,
        ploidy_baseline="2n",
        nominal=character(0)   # sample ids whose chromosome count was filled in
) {
    
    # Load the cyto reference table, cyto_ref_table

    # shipped build, a build added with add_build(), or a cytoBand-format file
    cb_file <- if (is.null(build) || !nchar(build)) "Builds/cytoBand_GRCh38.txt" else if (file.exists(build)) build else file.path("Builds", paste0("cytoBand_", build, ".txt"))
    if (!file.exists(cb_file)) return("Error : build incorrectly specified")
    cyto_ref_table <- sapply(
        as.data.frame(utils::read.delim(cb_file, header = FALSE)),
        as.character
    )
   
    # ref_table stores the end coordinate for each chromosome
    # This creates a lookup table with chromosome names and their maximum coordinates
    # by finding the last cytoband entry for each chromosome

    ref_table <- as.data.frame(
        cyto_ref_table[
            sapply(
                unique(cyto_ref_table[, 1]),
                function(x) {
                    grep(x, cyto_ref_table[, 1])[
                        length(grep(paste(x, "$", sep = ""), cyto_ref_table[, 1]))
                    ]
                }
            ), 
        ][, c(1, 3)]
    )
    ref_table <- apply(ref_table, 2, as.character)

    # Table with desired output
    Final_table <- matrix(ncol = 5, nrow = 0)
    colnames(Final_table) <- c("Sample ID", "Chr", "Start", "End", "Type")
    
    #sorted table for fusions 
    sorted_sample_fusion_table<-matrix(ncol=3,nrow=0)
    
    
    # Table with desired output for fusions
    Final_fusion_table <- matrix(ncol = 5, nrow = 0)
    colnames(Final_fusion_table) <- c("Sample ID", "Chr", "Start", "End", "Type")

    # rows of the result tables, collected per sample and bound once after the
    # sample loop (binding onto the growing table each time made the run
    # quadratic in the number of samples). The first rows go in as before, so
    # the one-row type fix below is kept.
    ft_more <- list(); fft_more <- list()
    fix_types <- function(x) {
        x <- as.data.frame(x)
        x[, 1] <- as.character(x[, 1])
        x[, 2] <- as.character(x[, 2])
        x[, 3] <- as.integer(as.numeric(as.character(x[, 3])))
        x[, 4] <- as.integer(as.numeric(as.character(x[, 4])))
        x[, 5] <- as.character(x[, 5])
        x
    }
    add_final <- function(temp2) {
        if (nrow(Final_table) == 0) {
            Final_table <<- rbind(Final_table, temp2)
            if (nrow(Final_table) == 1) Final_table <<- fix_types(Final_table)
        } else ft_more[[length(ft_more) + 1]] <<- temp2
    }
    add_final_fusion <- function(temp2) {
        if (nrow(Final_fusion_table) == 0) {
            Final_fusion_table <<- rbind(Final_fusion_table, temp2)
            if (nrow(Final_fusion_table) == 1) Final_fusion_table <<- fix_types(Final_fusion_table)
        } else fft_more[[length(fft_more) + 1]] <<- temp2
    }
    deriv_parts <- list(); junc_parts <- list(); note_parts <- list()
    tr_table <- list(); tr_prev <- NULL

    # Derivative chromosome paths (fusion nomenclature): one ordered list of
    # segments per abnormal chromosome, its junctions, and anything that could
    # not be rebuilt. Built only when count_fusions is TRUE.
    Derivative_table <- NULL
    Junction_table <- NULL
    Fusion_notes <- NULL
    fp_bidx <- mod_fusionpaths$make_band_index(cyto_ref_table)
    bt_diag <- tryCatch({ x <- as.data.frame(cyto_ref_table, stringsAsFactors = FALSE)[, c(1, 2, 3, 4)];
        colnames(x) <- c("chr", "start", "end", "band"); x$chr <- ifelse(grepl("^chr", x$chr), x$chr, paste0("chr", x$chr)); x },
        error = function(e) NULL)
    fp_translocs <- list()
    fp_prev_base <- NULL
    
    # Convert any single string into a table
    # This ensures consistent input format - single karyotypes are converted
    # to single-row matrices for uniform processing
    if (is.vector(in_data)) {
        in_data <- t(matrix(c("sample", in_data)))
    }
    
    # Dump table of stuff containing unprocessed reads
    # This will collect error messages and warnings during processing
    # Write this later, get all fish recorded
    Dump_table <- matrix(ncol = 3, nrow = 0)

    
    # Double check that this does not delete later data potentially
    # Handle FISH (fluorescence in situ hybridization) data separately
    # FISH results are flagged as warnings since they require different processing
    fish_table <- in_data[grep("ish.*$", in_data[, 2]), ]
    if (is.vector(fish_table) && length(fish_table) > 0) {
        Dump_table <- rbind(Dump_table, c(fish_table, "Warning in fish reading"))
        # Now take out ish readings
        in_data[, 2] <- gsub("\\.?\\s*(nuc\\s*)?ish.*$", "", as.character(in_data[, 2]))
      
    } else {
        Dump_table <- rbind(Dump_table, cbind(fish_table, "Warning in fish reading"))
        # Now take out ish readings
        in_data[, 2] <- gsub("\\.?\\s*(nuc\\s*)?ish.*$", "", as.character(in_data[, 2]))

    }
    
    # Set everything to lowercase, then set x and y to uppercase
    in_data[, 2] <- tolower(in_data[, 2])
    in_data[, 2] <- chartr("x", "X", in_data[, 2])
    in_data[, 2] <- chartr("y", "Y", in_data[, 2])
   
    # Clone and cell line data
    Con_data = matrix(nrow = 0, ncol = 2)

    # rows of Con_data before this one hold no idem/sl/sdl left to resolve, so
    # the idem step below only searches the rows after it (it used to search
    # every row added so far, once per input line)
    idem_clean_upto <- 0

    # Split cell lines
    for (i in 1:nrow(in_data)) {
        # If activated, allow for shorthand outside of clones
        # and outside of translocations. E.g., del(1), or if its a clone

        if (
            !is.na(in_data[i, 2])
            && nchar(as.character(in_data[i, 2])) > 0
            && (allow_Shorthand == T || grepl("/", in_data[i, 2]))
        ) {

            # Split string
            data_split <- unlist(strsplit(in_data[i, 2], ","))
            data_split <- unlist(strsplit(
                gsub("/", "/-;-;opj", data_split), "/"
            ))
            # shorthand items take the full form written elsewhere in the
            # sample (see the same step per clone below). Cell counts ([5]) and
            # the clone separator are kept off the match and put back after.
            mut_index <- grep("\\(.*\\)(?!\\()", data_split, perl = T)
            bare <- sub("\\[.*$", "", sub("^-;-;opj", "", data_split))
            for (mi in mut_index) {
                lead <- if (startsWith(data_split[mi], "-;-;opj")) "-;-;opj" else ""
                rest <- sub("^-;-;opj", "", data_split[mi])
                suffix <- sub("^[^[]*", "", rest)
                core <- sub("^[+]+", "", bare[mi])
                pref <- sub("^([+]*).*$", "\\1", bare[mi])
                mult <- regmatches(core, regexpr("[xX][0-9]+$", core))
                core <- sub("[xX][0-9]+$", "", core)
                if (!grepl("(", core, fixed = TRUE)) next
                hits <- setdiff(which(grepl(core, bare, fixed = TRUE)), mi)
                for (h in hits) {
                    full <- sub("[xX][0-9]+$", "", sub("^[+-]+", "", bare[h]))
                    if (nchar(full) > nchar(core) && startsWith(full, core)
                        && substr(full, nchar(core) + 1, nchar(core) + 1) == "(") {
                        data_split[mi] <- paste0(lead, pref, full, mult, suffix)
                        break
                    }
                }
            }

            in_data[i, 2] <- gsub(
                ",-;-;opj",
                "/",
                paste(data_split, collapse = ",")
            )
        
        } # if
      
        if (
            !is.na(in_data[i, 2])
            & nchar(as.character(in_data[i, 2])) > 0
        ) {
            c2 <- strsplit(in_data[i, 2], split = "/")[[1]]
            c1 <- paste(in_data[i, 1], 1:length(c2), sep = "_")
            Con_data <- rbind(Con_data, cbind(c1, c2))

        } else {
            Con_data <- rbind(
                Con_data, cbind(paste(in_data[i, 1], "_1"), in_data[i, 2])
            )

        }
      
        # Make idems here
        idem_index <- if (nrow(Con_data) > idem_clean_upto)
            idem_clean_upto + grep("idem|sl|sdl", Con_data[(idem_clean_upto + 1):nrow(Con_data), 2]) else integer(0)
        if (length(idem_index) == 0) idem_clean_upto <- nrow(Con_data)
        if (length(idem_index) > 0) {
            ##### !! CHECK THIS !! #####
            temp_data <- Con_data[(idem_index[1] - 1):idem_index[length(idem_index)], ]

            if (!is.vector(temp_data) && nrow(temp_data) > 1) {

                for (j in 2:nrow(temp_data)) {
                    # Make sure temp data has more than 1 row
                    if (grepl("idem|sl", temp_data[j, 2])) {
                        prev <- unlist(strsplit(temp_data[1, 2], "\\["))[1]

                    } else {
                        # Implement this so it can handel two sl1 in sucession and sdl1 sdl2
                        prev <- unlist(strsplit(temp_data[j - 1, 2], "\\["))[1]

                    }
                    prev <- unlist(strsplit(prev, ","))
                    prev <- prev[2:length(prev)]
                    sexchromprev <- prev[grep("^[XY]+", prev)[1]]
                    autochromprev <- prev[grep("^[XY]+", prev, invert = T)]
            
                    clonecount = 1
                    if (grepl("idemx|idemX|slx|slX|sdl*x|sdl*X", temp_data[j, 2])) {
                        # Check if there is a X3 etc value, if there is pick that up, store,
                        # add to addtot, make it process through twice later
              
                        clonecount = unlist(strsplit(temp_data[j, 2], "idemx|idemX|slx|slX"))[2]
                        if (grepl("-|~", clonecount)) {
                            clonecount <- unlist(strsplit(clonecount, "~|-"))[1]
                        }
                        clonecount = as.numeric(
                            unlist(strsplit(as.character(clonecount), "\\[|,"))[1]
                        )
                    }

                    cur <- unlist(strsplit(temp_data[j, 2], ","))
                    if (!is.na(sexchromprev)) {
                        if (grepl("^[XY]+", cur[2])) {
                            cur[2] <- paste(
                                paste(
                                    rep(sexchromprev, clonecount),
                                    collapse = ''
                                ),
                                cur[2],
                                sep = ''
                            )

                        } else if (grepl("idem|sl|sdl", cur[2])) {
                            cur[2] <- paste(rep(sexchromprev, clonecount), collapse = '')

                        } else {
                            cur <- c(
                                cur[1],
                                paste(rep(sexchromprev, clonecount), collapse = ''),
                                cur[2:length(cur)]
                            )
                
                        }

                    }

                    if (!is.null(autochromprev)) {
                        if (length(cur) > 2) {
                            cur <- c(
                                cur[1:2],
                                rep(autochromprev, clonecount),
                                cur[3:length(cur)]
                            )

                        } else {
                            cur <- c(cur[1:2], rep(autochromprev, clonecount))

                        }

                    }

                    cur <- cur[grep("idem|sl|sdl", cur, invert = T)]
                    temp_data[j, 2] <- paste(c(cur, "ids"), sep = '', collapse = ',')

                } # for (j in 2:nrow(temp_data)) {

                Con_data[
                    (idem_index[1] - 1):idem_index[length(idem_index)],
                ] <- temp_data
                if (!any(grepl("idem|sl|sdl", temp_data[, 2]))) idem_clean_upto <- idem_index[length(idem_index)]

            } else {
                # Put it in the error table
                Dump_table <- rbind(
                    Dump_table,
                    c(temp_data, "no proceeding cell line to refer to")
                )

            }

        } # Make idems here
    
    } # for (i in 1:nrow(in_data)) { # Split cell lines

    rownames(Con_data) <- 1:nrow(Con_data)
    
    Con_data[, 2] <- gsub(" ", "", Con_data[, 2])
    Con_data[, 2] <- gsub("crYp", "", Con_data[, 2])
    
    # Taking all reads with ? and ~ as well into dump table
    # Adding marker and add material as well
    unsure_table <- Con_data[grep("\\?|\\~|inc|mar|add", Con_data[, 2]), ]
    Dump_table <- if (is.vector(unsure_table)) {
        rbind(
            Dump_table,
            c(
                unsure_table,
                "Warning in ?,~,marker, unknown additional material or incomplete karyotype detected"
            )
        )

    } else {
        rbind(
            Dump_table,
            cbind(
                unsure_table,
                "Warning in ?,~, marker, unknown additional material or incomplete karyotype detected"
            )
        )

    }
    
    # Main program qdx qd
    # Rewrite for new data per row
    transloctable <- data.frame()

    # reading status of each clone (modules/status.R)
    status_parts <- list()
    st_base <- sub("_[0-9]+$", "", as.character(Con_data[, 1]))
    # abnormalities written with breakpoints anywhere in the sample: a later
    # t(9;22) without them refers back
    st_ops <- regmatches(as.character(Con_data[, 2]), gregexpr("[a-z]+\\([^()]*\\)(?=\\()", as.character(Con_data[, 2]), perl = TRUE))
    st_defined <- lapply(split(st_ops, st_base), function(x) unique(unlist(x)))
    
    for (i in 1:nrow(Con_data)) {
        clone_rows <- NULL; clone_sets <- 0; clone_unclear <- character(0); clone_notes <- character(0)
        n_dump_clone <- nrow(Dump_table)
        cyto_sample <- unlist(strsplit(as.character(Con_data[i, 2]), split = ",|\\["))

        # If X or Y in first col, move it
        if (grepl("X|Y", cyto_sample[1])) {
            cyto_sample[1] <- gsub(
                substr(
                    cyto_sample[1],
                    regexec("X|Y", cyto_sample[1])[[1]][1],
                    nchar(cyto_sample[1])
                ),
                paste(
                    ",",
                    substr(
                        cyto_sample[1],
                        regexec("X|Y", cyto_sample[1])[[1]][1],
                        nchar(cyto_sample[1])
                    ),
                    sep = ""
                ),
                cyto_sample[1]
            )
            cyto_sample <- unlist(
                strsplit(as.character(cyto_sample), split = ",|\\[")
            )

        }

        # Take away extra accidental commas
        if (length(which(stringr::str_length(cyto_sample) == 0)) > 0) {
            cyto_sample <- cyto_sample[-1 * which(stringr::str_length(cyto_sample) == 0)]
        }
      
        # If idem or sl, cancel out any - details, add in any shorthands between code
        if (any(grepl("ids|idem|sl|sd", cyto_sample)) || allow_Shorthand) {
            # index of anything in a clonal evolution step with no )(
            # think about what to do if assymmetric (2 defined, one mystery, one defined, 2 mystery)
            # takes first occurance if more than 2 of the same category -- f
            # fix it to skip
            # shorthand items (e.g. +der(22)t(9;22) in a later clone) take the
            # full form written elsewhere in the clone (der(22)t(9;22)(q34;q11.2)),
            # keeping their own leading "+". An item never matches itself, and is
            # only replaced by a longer form that starts with it, so a full item
            # such as +der(22)t(9;22)(q34;q11.2) is left alone (it used to become
            # "++der", or shift onto the wrong item when a lookup failed).
            mut_index <- grep("\\(.*\\)(?!\\()", cyto_sample, perl = T)
            for (mi in mut_index) {
                item <- cyto_sample[mi]
                core <- sub("^[+]+", "", item)
                pref <- sub("^([+]*).*$", "\\1", item)
                mult <- regmatches(core, regexpr("[xX][0-9]+$", core))
                core <- sub("[xX][0-9]+$", "", core)
                hits <- setdiff(which(grepl(core, cyto_sample, fixed = TRUE)), mi)
                for (h in hits) {
                    full <- sub("[xX][0-9]+$", "", sub("^[+-]+", "", cyto_sample[h]))
                    if (nchar(full) > nchar(core) && startsWith(full, core)
                        && substr(full, nchar(core) + 1, nchar(core) + 1) == "(") {
                        cyto_sample[mi] <- paste0(pref, full, mult)
                        break
                    }
                }
            }

            # Index of anything thats - in a clonal evolution step
            mut_gone_index <- grep("-[[:alpha:]]+\\(", cyto_sample)
            if (length(mut_gone_index) > 0) {
                mut_list <- sapply(
                    cyto_sample[mut_gone_index],
                    function(x) {
                        gsub("\\)", "\\\\)",
                            gsub("\\(", "\\\\(",
                                gsub("\\?", "\\\\?",
                                    substr(x, 2, nchar(x))
                                )
                            )
                        )
                    }
                )

                index_cancel <- sapply(
                    mut_list,
                    function(x) {
                        grep(x, cyto_sample)[1]
                    }
                )

                index_cancel <- index_cancel[
                    intersect(which(!is.na(index_cancel)), which(index_cancel > 0))
                ]

                if (
                    is.numeric(mut_gone_index)
                    && is.numeric(index_cancel)
                    && length(index_cancel) > 0
                ) {
                    cyto_sample <- cyto_sample[-1 * c(mut_gone_index, index_cancel)]

                }

            }

        } # if (any(grepl("ids|idem|sl|sd", cyto_sample)) || allow_Shorthand) {
      
        # Check to make sure the input is roughly a karyotype before processing
        if (
            grepl(
                "[[:digit:]]+((~|-)[[:digit:]]+)*(<[[:digit:]]+n>)*,",
                paste(cyto_sample, collapse = ',', sep = '')
            )
            && grepl("[[:digit:]]", cyto_sample[1])
        ) {
            fp_res <- NULL
            # table of the sample's translocations: der(17)t(15;17) without
            # breakpoints is the partner of the t(15;17) written elsewhere
            tr_base <- sub("_[^_]*$", "", as.character(Con_data[i, 1]))
            if (!identical(tr_base, tr_prev)) tr_table <- list()
            tr_prev <- tr_base
            tr_before <- tr_table
            tr_table <- mod_fusionpaths$remember_bands(cyto_sample[-1], tr_table, replace = TRUE)
            cyto_sample[-1] <- mod_fusionpaths$fill_bands(cyto_sample[-1], tr_table, all = FALSE, before = tr_before)
            # der(4;5)(p10;q10),der(4;5)(q10;p10) replace one pair or two: the count tells
            fp_pair <- mod_fusionpaths$whole_arm_pair(cyto_sample) && {
                said <- suppressWarnings(as.numeric(sub("<.*$", "", cyto_sample[1])))
                fits <- mod_status$implied_count(cyto_sample, max(2, mod_ploidy$stated_level(cyto_sample[1]), na.rm = TRUE))
                !anyNA(c(said, fits)) && said >= fits[1] + 2
            }
            if (count_fusions == T) {
                # shorthand t(9;22) in a later clone of the same sample refers back
                # to the breakpoints given earlier, so keep the lookup per sample
                fp_name <- strsplit(as.character(Con_data[i, 1]), "_")[[1]]
                fp_base <- paste(fp_name[-length(fp_name)], collapse = "_")
                if (!identical(fp_base, fp_prev_base)) fp_translocs <- list()
                fp_prev_base <- fp_base
                fp_res <- tryCatch(
                    mod_fusionpaths$build_sample(
                        cyto_ref_table, cyto_sample, as.character(Con_data[i, 1]),
                        fp_translocs, bidx = fp_bidx, reciprocal = fp_pair
                    ),
                    error = function(e) {
                        Dump_table <<- rbind(
                            Dump_table,
                            c(Con_data[i, ], paste("Error in fusion paths:", conditionMessage(e)))
                        )
                        NULL
                    }
                )
                if (!is.null(fp_res)) {
                    fp_translocs <- fp_res$translocs
                    deriv_parts[[length(deriv_parts) + 1]] <- fp_res$derivatives
                    junc_parts[[length(junc_parts) + 1]] <- fp_res$junctions
                    note_parts[[length(note_parts) + 1]] <- fp_res$notes
                }
            }

            # print(Con_data[i, ])
            # detailed-system chromosomes (der(6)(6pter->6q25::6q21->6qter)):
            # the gain/loss engine misreads retained segments, so take their
            # gains and losses from the rebuilt derivative and leave them out
            # of the engine's pass (a derivative keeps the chromosome count)
            detailed_rows <- list()
            rp_sample <- cyto_sample
            det_idx <- grep("->", cyto_sample, fixed = TRUE)
            # same-chromosome rearrangements (der(1)t(1;1)(p31;q32), dic(20;20),
            # t(11;12;12)): the engine keys breakpoints by chromosome number and
            # the two homologs collide, so take these from the derivative too
            same_chr <- function(x) {
                g <- regmatches(x, gregexpr("[a-z]+\\(([0-9XY]+(;[0-9XY]+)+)\\)", x))[[1]]
                any(vapply(g, function(o) { ch <- strsplit(sub("^[a-z]+\\((.*)\\)$", "\\1", o), ";")[[1]]; anyDuplicated(ch) > 0 }, logical(1)))
            }
            # forms the engine does not know: dicentric rings, pseudodicentrics,
            # recombinants named by an insertion, dicentrics inside der() or
            # named by a following t()
            model_only <- function(x) grepl("(^|[^a-z])(dicr|trcr|psui?dic)\\(|^[+]?rec\\([^)]*\\)(dup|del)\\([^)]*\\)ins\\(|^[+]?der\\([^)]*\\)(.*[)])?i?dic\\(|^[+]?i?dic\\([0-9XY]+\\)t\\(", x)
            # derivatives with more than one step, whole-arm derivatives and
            # one-band duplications: the engine reads each step on its own, so
            # it counts pieces twice or loses the parts that are not named.
            # Constitutional ones ("c") stay with the engine, which leaves them out
            steps <- function(x) !grepl("[?~]|add\\(|hsr|or|\\)\\s*c", x) && (
                grepl("^[+]?(der|dic|ider|idic)\\(", x) && length(gregexpr("[a-z]+\\(", x)[[1]]) > 2 ||
                grepl("^[+]?(ider|idic|dic)\\([^()]*\\)\\([^()]*\\)[a-z]+\\(|^[+]?der\\([0-9XY]+;[0-9XY]+\\)\\(", x) ||
                grepl("^[+]?der\\([0-9XY]+\\)ins\\([0-9XY]+;[0-9XY]+\\)", x) ||
                grepl("^[+]?(dup|trp|qdp)\\([0-9XY]+\\)\\([pq][0-9.]+\\)", x))
            multi_step <- vapply(cyto_sample, steps, logical(1)) & seq_along(cyto_sample) > 1
            # derivatives whose text can be read in more than one way: no gains
            # or losses are guessed, and the clone is reported as partly read
            why_unclear <- vapply(cyto_sample, function(x) if (steps(x)) mod_fusionpaths$unclear_item(x, fp_bidx) else NA_character_, character(1))
            why_unclear[1] <- NA
            clone_unclear <- why_unclear[!is.na(why_unclear)]
            unclear_idx <- which(!is.na(why_unclear))
            det_idx <- setdiff(det_idx, unclear_idx)
            sc_idx <- setdiff(which((vapply(cyto_sample, same_chr, logical(1)) | vapply(cyto_sample, model_only, logical(1)) |
                                     (multi_step & vapply(cyto_sample, mod_fusionpaths$item_bands_valid, logical(1), bidx = fp_bidx))) &
                                    seq_along(cyto_sample) > 1), c(det_idx, unclear_idx))
            det_idx <- sort(c(det_idx, sc_idx))
            if (length(unclear_idx) > 0) rp_sample <- cyto_sample[-unclear_idx]
            if (length(det_idx) > 0) {
                if (is.null(fp_res)) {
                    fp_res <- tryCatch(mod_fusionpaths$build_sample(cyto_ref_table, cyto_sample,
                                                                    as.character(Con_data[i, 1]),
                                                                    fp_translocs, bidx = fp_bidx, reciprocal = fp_pair),
                                       error = function(e) NULL)
                }
                drop <- integer(0)
                for (di in det_idx) {
                    gl <- if (is.null(fp_res)) NULL else tryCatch(
                        mod_fusionpaths$gainloss_from_derivatives(fp_res$derivatives, cyto_sample[di], fp_bidx),
                        error = function(e) NULL)
                    if (is.null(gl) && di %in% sc_idx) next   # left to the engine
                    if (is.null(gl)) {
                        Dump_table <- rbind(Dump_table, c(Con_data[i, ], paste0(
                            "Warning in ", cyto_sample[di], ": detailed-system chromosome could not be rebuilt; ",
                            "the gain/loss engine can report its retained segments as losses")))
                        next
                    }
                    drop <- c(drop, di)
                    Dump_table <- rbind(Dump_table, c(Con_data[i, ], paste0(
                        "Note in ", cyto_sample[di], if (di %in% sc_idx)
                            if (same_chr(cyto_sample[di])) ": same-chromosome rearrangement, gain/loss taken from the rebuilt derivative"
                            else if (model_only(cyto_sample[di])) ": recombinant/dicentric form, gain/loss taken from the rebuilt derivative"
                            else ": gain/loss taken from the rebuilt derivative"
                        else ": detailed-system chromosome, gain/loss taken from the rebuilt derivative")))
                }
                if (length(drop) > 0) {
                    rp_sample <- cyto_sample[-c(drop, unclear_idx)]
                    # net the rebuilt chromosomes together, so an exchange written
                    # as two detailed der()s comes out balanced
                    gl <- tryCatch(mod_fusionpaths$gainloss_from_derivatives(fp_res$derivatives, cyto_sample[drop], fp_bidx),
                                   error = function(e) NULL)
                    if (!is.null(gl)) detailed_rows[[1]] <- gl
                }
            }
            # the engine learns breakpoints only from the fields it is given
            rp_written <- rp_sample
            rp_sample[-1] <- mod_fusionpaths$fill_bands(rp_sample[-1], tr_table)
            rp_sample[2] <- mod_ploidy$listed_sex(cyto_sample, function(x) mod_status$implied_count(x, 2))
            # a derivative X or Y that is not passed on still is one of the sex chromosomes
            held <- setdiff(c(if (length(det_idx) > 0) drop, unclear_idx), 1:2)
            if (length(held) > 0 && grepl("^[XY]*$", rp_sample[2])) {
                heads <- sub("^[a-z]+\\(([^()]*)\\).*$", "\\1", cyto_sample[held][grepl("^[a-z]+\\(", cyto_sample[held])])
                own <- unlist(strsplit(heads, ";"))
                rp_sample[2] <- paste(sort(c(strsplit(rp_sample[2], "")[[1]], own[own %in% c("X", "Y")])), collapse = "")
            }
            n_dump_before <- nrow(Dump_table)
            tottable <- tryCatch({
                mod_rowparser$rowparse(
                    cyto_ref_table,
                    ref_table,
                    rp_sample,
                    Con_data[i, ],
                    transloctable,
                    Dump_table,
                    constitutional,
                    guess,
                    guess_q,
                    guess_by_first_val,
                    forMtn,
                    orOption,
                    sexstimate,
                    count_fusions
                )
            }, error = function(e) {
                return(gsub("\n", " ", paste(e, "in", i, "sample")))
            }, finally = {
                print(paste("Parsed sample: ", Con_data[i, 1], Con_data[i, 2]))
            })

            if (is.character(tottable) & length(tottable) == 1) {
                Dump_table <- rbind(Dump_table, c(Con_data[i,], tottable))
                transloctable <- data.frame()

            } else if (!is.list(tottable)) {
                # the parser returns nothing for a chromosome count it cannot use (5,X,-Y
                # for 45,X,-Y): log it instead of losing the error table and stopping the run
                Dump_table <- if (is.null(tottable)) rbind(Dump_table, c(Con_data[i, ], "Error in chromosome count, karyotype could not be parsed")) else tottable
                transloctable <- data.frame()

            } else {
                sorted_sample_table <- tottable[[1]]
                Dump_table <- tottable[[2]]

                # Fields the gain/loss engine could not parse but the
                # fusion-path model rebuilt (t(1;1), der(21;21), rings ...):
                # take their gains and losses from the rebuilt derivative.
                new_rows <- if (nrow(Dump_table) > n_dump_before) (n_dump_before + 1):nrow(Dump_table) else integer(0)
                for (dr in new_rows) {
                    msg <- as.character(Dump_table[dr, ncol(Dump_table)])
                    fj <- regmatches(msg, regexec("^Error in .* in ([0-9]+) field\\s*$", msg))[[1]]
                    if (length(fj) < 2) {
                        # errors raised outside a field (e.g. "more than one band ..."):
                        # name the first field with an input problem
                        if (grepl("^Error in ", msg) && !is.null(bt_diag)) {
                            for (it in rp_sample) {
                                why <- tryCatch(mod_methods$diagnose_item(it, bt_diag), error = function(e) NA)
                                if (!is.na(why)) {
                                    Dump_table[dr, ncol(Dump_table)] <- paste0("Error: ", why, " (", msg, ")")
                                    break
                                }
                            }
                        }
                        next
                    }
                    item <- rp_written[as.numeric(fj[2])]
                    if (is.na(item)) next
                    why <- if (!is.null(bt_diag)) tryCatch(mod_methods$diagnose_item(item, bt_diag), error = function(e) NA) else NA
                    if (!is.na(why) || !mod_fusionpaths$item_bands_valid(item, fp_bidx)) {
                        if (!is.na(why)) Dump_table[dr, ncol(Dump_table)] <- paste0(
                            "Error: ", why, " (", sub("\\s+in [0-9]+ field\\s*$", "", msg), ")")
                        next
                    }
                    if (is.null(fp_res)) {
                        fp_res <- tryCatch(mod_fusionpaths$build_sample(cyto_ref_table, cyto_sample,
                                                                        as.character(Con_data[i, 1]),
                                                                        fp_translocs, bidx = fp_bidx, reciprocal = fp_pair),
                                           error = function(e) NULL)
                    }
                    if (is.null(fp_res)) next
                    gl <- tryCatch(mod_fusionpaths$gainloss_from_derivatives(fp_res$derivatives, item, fp_bidx),
                                   error = function(e) NULL)
                    if (is.null(gl)) next
                    if (nrow(gl) > 0) {
                        ss <- as.data.frame(sorted_sample_table, stringsAsFactors = FALSE)
                        gl_df <- data.frame(gl[, 1], as.integer(gl[, 2]), as.integer(gl[, 3]), gl[, 4],
                                            stringsAsFactors = FALSE)
                        if (NROW(ss) == 0 || ncol(ss) < 4) {
                            colnames(gl_df) <- c("Chr", "Start", "End", "Type")
                            sorted_sample_table <- gl_df
                        } else {
                            colnames(gl_df) <- colnames(ss)[1:4]
                            sorted_sample_table <- rbind(ss[, 1:4], gl_df)
                        }
                    }
                    Dump_table[dr, ncol(Dump_table)] <- paste0(
                        "Warning in ", item, ": gain/loss taken from the rebuilt derivative chromosome (",
                        sub("\\s+in [0-9]+ field\\s*$", "", msg), ")")
                }
                for (gl in detailed_rows) {
                    if (nrow(gl) == 0) next
                    ss <- as.data.frame(sorted_sample_table, stringsAsFactors = FALSE)
                    gl_df <- data.frame(gl[, 1], as.integer(gl[, 2]), as.integer(gl[, 3]), gl[, 4], stringsAsFactors = FALSE)
                    if (NROW(ss) == 0 || ncol(ss) < 4) {
                        colnames(gl_df) <- c("Chr", "Start", "End", "Type"); sorted_sample_table <- gl_df
                    } else {
                        colnames(gl_df) <- colnames(ss)[1:4]; sorted_sample_table <- rbind(ss[, 1:4], gl_df)
                    }
                }
                # the chromosomes of an unclear derivative cannot be counted
                if (length(unclear_idx) > 0 && NROW(sorted_sample_table) > 0) {
                    named <- regmatches(names(clone_unclear), gregexpr("(?<=[(;])([0-9]+|X|Y)(?=[;)])", names(clone_unclear), perl = TRUE))
                    out_chr <- paste0("chr", unique(unlist(named)))
                    sorted_sample_table <- sorted_sample_table[!as.character(sorted_sample_table[, 1]) %in% out_chr, , drop = FALSE]
                }
                # a gain in one chromosome and a loss in another cancel out
                if (length(detailed_rows) > 0) sorted_sample_table <- mod_ploidy$cancel_rows(sorted_sample_table)
                clone_notes <- mod_fusionpaths$unplaced_pieces(cyto_sample, sorted_sample_table, fp_bidx, tr_table)
                for (m in clone_notes) Dump_table <- rbind(Dump_table, c(Con_data[i, ], paste("Warning:", m)))
                
                clone_sets <- if (length(tottable) >= 5) tottable[[5]] else 0
                # gains and losses against the clone's own ploidy: the result
                # with ploidy_baseline "sample", and what the status looks at
                clone_rows <- if ((NROW(sorted_sample_table) > 0 && NCOL(sorted_sample_table) >= 4) || clone_sets != 0)
                    mod_ploidy$own_ploidy_rows(sorted_sample_table, cyto_sample, clone_sets, ref_table) else NULL
                if (ploidy_baseline == "sample" && !is.null(clone_rows)) sorted_sample_table <- clone_rows

                if(count_fusions==T){
                  sorted_sample_fusion_table <- tottable[[4]]
                  temp2 <- cbind(
                    rep(as.character(Con_data[i, 1]), nrow(sorted_sample_fusion_table)),
                    sorted_sample_fusion_table
                  )
                  colnames(temp2) <- colnames(Final_fusion_table)
                  add_final_fusion(temp2)
                }else{
                  sorted_sample_fusion_table<-NULL
                }
                
                # Master table with names
                temp2 <- cbind(
                    rep(as.character(Con_data[i, 1]), nrow(sorted_sample_table)),
                    sorted_sample_table
                )
          
                # Sort temp2 to remove gains and losses that are cooresponding
                    
                colnames(temp2) <- colnames(Final_table)
                add_final(temp2)
          
                # Make list to store translocations and insertions
                # If clone line, then, carry over transloctable to next one
                if (i < nrow(Con_data)) {
                    curname <- strsplit(Con_data[i, 1], "_")[[1]]
                    nextname <- strsplit(Con_data[i + 1, 1], "_")[[1]]
                    if (
                        identical(curname[-length(curname)], nextname[-length(nextname)])
                        & as.numeric(curname[length(curname)]) + 1
                            == as.numeric(nextname[length(nextname)])
                    ) {
                        # Keep previous transloctable if sample names the same and cell line
                        # is in correct order
                        transloctable <- tottable[[3]]

                    } else {
                        transloctable <- data.frame()

                    }

                }

            }

        } else {
            if (grepl("[[:digit:]]", cyto_sample[1])) {
                Dump_table <- rbind(
                    Dump_table,
                    c(Con_data[i,], "Warning in karyotype number not specified")
                )
            }
             if(grepl("(((\\+|-)[[:digit:]])|(\\(.*\\)\\(.*\\)))", cyto_sample[1])){
                  ##call miniverter if its one single abberation
                  tottable<- tryCatch({ mod_colparser$miniverter(j=1,
                    cyto_ref_table,
                    ref_table,
                    cyto_sample,
                    Con_data[i, ],
                    transloctable,
                    Dump_table,
                    constitutional,
                    guess,
                    guess_q,
                    guess_by_first_val,
                    forMtn,
                    orOption,
                    sexstimate,
                    count_fusions=count_fusions
                  )
                  }, error = function(e) {
                    return(gsub("\n", " ", paste(e, "in", i, "sample")))
                  }, finally = {
                    print(paste("Parsed sample: ", Con_data[i, 1], Con_data[i, 2]))
                  })
                  
                  if (is.character(tottable) & length(tottable) == 1) {
                    Dump_table <- rbind(Dump_table, c(Con_data[i,], tottable))
                    transloctable <- data.frame()
                    
                  } else if (!is.list(tottable)) {
                    # the parser returns nothing for a chromosome count it cannot use (5,X,-Y
                    # for 45,X,-Y): log it instead of losing the error table and stopping the run
                    Dump_table <- if (is.null(tottable)) rbind(Dump_table, c(Con_data[i, ], "Error in chromosome count, karyotype could not be parsed")) else tottable
                    transloctable <- data.frame()
                    
                  } else {
                    sorted_sample_table <- tottable[[1]]
                    Dump_table <- tottable[[4]]
                    clone_rows <- sorted_sample_table
                    
                    
                    # Master table with names
                    temp2 <- cbind(
                      rep(as.character(Con_data[i, 1]), nrow(sorted_sample_table)),
                      sorted_sample_table
                    )
                    
                    # Sort temp2 to remove gains and losses that are cooresponding
                    
                    colnames(temp2) <- colnames(Final_table)
                    add_final(temp2)
                    
                    if(count_fusions==T){
                      sorted_sample_fusion_table<-tottable[[25]]  
                            temp2 <- cbind(
                              rep(as.character(Con_data[i, 1]), nrow(sorted_sample_fusion_table)),
                              sorted_sample_fusion_table
                            )
                            
                            # Sort temp2 to remove gains and losses that are cooresponding
                            
                            colnames(temp2) <- colnames(Final_fusion_table)
                            add_final_fusion(temp2)
                    }else{sorted_sample_fusion_table <- NULL}
                    
                    # Make list to store translocations and insertions
                    # If clone line, then, carry over transloctable to next one
                    if (i < nrow(Con_data)) {
                      curname <- strsplit(Con_data[i, 1], "_")[[1]]
                      nextname <- strsplit(Con_data[i + 1, 1], "_")[[1]]
                      if (
                        identical(curname[-length(curname)], nextname[-length(nextname)])
                        & as.numeric(curname[length(curname)]) + 1
                        == as.numeric(nextname[length(nextname)])
                      ) {
                        # Keep previous transloctable if sample names the same and cell line
                        # is in correct order
                        transloctable <- tottable[[3]]
                        
                      } else {
                        transloctable <- data.frame()
                        
                      }
                      
                    }
                
              }
              
            }else {
                Dump_table <- rbind(
                    Dump_table,
                    c(Con_data[i,], "Warning in karyotype is incorrect")
                )

            }

        }

        said_level <- mod_ploidy$stated_level(cyto_sample[1])
        new_msgs <- if (nrow(Dump_table) > n_dump_clone)
            as.character(Dump_table[(n_dump_clone + 1):nrow(Dump_table), ncol(Dump_table)]) else character(0)
        status_parts[[i]] <- mod_status$clone_status(
            as.character(Con_data[i, 1]), sub(",ids$", "", as.character(Con_data[i, 2])), cyto_sample, clone_rows,
            if (is.na(said_level)) clone_sets + 2 else said_level, new_msgs, bt_diag, st_defined[[st_base[i]]],
            check_count = !st_base[i] %in% nominal, unclear = clone_unclear,
            remarks = clone_notes)

    } # for (i in 1:nrow(Con_data)) {
    Status_table <- do.call(rbind, status_parts)
    # what was not read goes in the error log too
    told <- Status_table[nzchar(Status_table$`Not read`) | grepl("the count is ", Status_table$Message), , drop = FALSE]
    if (nrow(told) > 0) Dump_table <- rbind(Dump_table, cbind(
        told$`Sample ID`, told$Karyotype,
        paste0(ifelse(nzchar(told$`Not read`), "Warning: not read, ", "Warning: "), told$Message)))
    if (length(ft_more) > 0) Final_table <- do.call(rbind, c(list(Final_table), ft_more))
    if (length(fft_more) > 0) Final_fusion_table <- do.call(rbind, c(list(Final_fusion_table), fft_more))
    if (length(deriv_parts) > 0) Derivative_table <- do.call(rbind, deriv_parts)
    if (length(junc_parts) > 0) Junction_table <- do.call(rbind, junc_parts)
    if (length(note_parts) > 0) Fusion_notes <- do.call(rbind, note_parts)
    
    # Remove duplicates and redundancy (same region loss/gain within group do this first,
    # then duplicates)
    
    # counting function for % mutated
    out <- Con_data
    
    col3 <- rep("unknown", nrow(out))
    
    IDs <- as.character(out[, 1])
    
    IDs <- lapply(
        strsplit(IDs, split = "_"),
        function(x) {
            x[-length(x)]
        }
    )
    
    IDs <- unlist(
        lapply(
            IDs,
            function(x) {
                paste(x, collapse = "_")
            }
        )
    )

    IDs <- unique(IDs)

    # rows of each sample: the clone ids that start with "<id>_". Looked up by
    # prefix instead of a regular-expression search of every row per sample;
    # ids with other regular-expression characters keep the search.
    out_ids <- as.character(out[, 1])
    us <- gregexpr("_", out_ids, fixed = TRUE)
    pre_rows <- rep(seq_along(out_ids), vapply(us, function(u) sum(u > 0), integer(1)))
    pre_keys <- unlist(Map(function(x, u) substring(x, 1, u[u > 0] - 1), out_ids, us), use.names = FALSE)
    rows_by_prefix <- split(pre_rows, pre_keys)

    for (i in 1:length(IDs)) {
        # Get all ids with same base name
        # gsub away all regular expressions
        w <- if (!grepl("[.\\\\|()\\[\\]{}^$?]", IDs[i], perl = TRUE)) {
            r <- rows_by_prefix[[IDs[i]]]
            if (is.null(r)) integer(0) else unique(r)
        } else grep(
            gsub("\\+", "\\\\+",
                gsub("\\*", "\\\\*",
                    gsub("\\!", "\\\\!",
                        paste("^", IDs[i], "_", sep = "")
                    )
                )
            ),
            out[, 1]
        )

        nxt <- unlist(
            lapply(
                strsplit(
                    as.character(out[w, 2]),
                    split = "\\["
                ),
                function(x) {
                    x[2]
                }
            )
        )
      
        # Deal with cp more gracefully
        is_cp <- grepl("cp", nxt)
        nxt <- as.numeric(gsub("\\](,ids)*|cp", "", nxt))

        # If its cp just skip it--get more sophisticated processing later, that one unknonwn
        # other stuff can be calculated
        # maybe modifify later to have total, something sometihng etc
        # can make more complicated, so that cp stuff is unknown but added up to second sample,
        # it creates a percentage for that

        if (any(is.na(nxt))) {
            col3[w] <- "unknown"

        } else {
            if (any(is_cp)) {
                col3[w] <- paste("1-", nxt, " of ", sum(nxt), sep = '')

            } else {
                col3[w] <- paste(nxt, "of", sum(nxt))

            }

        }

    }

    # Something is going wrong when its not just a normal cell and theres no more
    # (says unknown instead of 1)
    # turn ids back into over all list
    IDs <- as.character(Con_data[, 1])
    
    # Compare to final table
    if (is.vector(Final_table)) {
        colvect <- vector(length = 1)
      
    } else {
        colvect <- vector(length = length(Final_table[, 1]))

    }
    
    # each row takes the value of the last clone id found in its sample id.
    # Found by looking up the substrings of each row's id instead of searching
    # every row once per clone; ids with regular-expression characters keep
    # the search.
    literal_ids <- length(IDs) > 0 && all(nchar(IDs) > 0) && !any(grepl("[.\\\\|()\\[\\]{}^$*+?]", IDs, perl = TRUE))
    if (!is.vector(Final_table) && literal_ids && nrow(Final_table) > 0) {
        rid <- as.character(Final_table[, 1])
        u <- unique(rid)
        lens <- sort(unique(nchar(IDs)))
        last_of <- length(IDs) + 1L - match(IDs, rev(IDs))  # last position of each id
        sub_u <- integer(0); sub_s <- character(0)
        for (L in lens) {
            nu <- nchar(u); ok <- which(nu >= L)
            if (length(ok) == 0) next
            st <- unlist(lapply(nu[ok], function(n) seq_len(n - L + 1)))
            ui <- rep(ok, nu[ok] - L + 1)
            sub_u <- c(sub_u, ui); sub_s <- c(sub_s, substr(u[ui], st, st + L - 1))
        }
        hit <- last_of[match(sub_s, IDs)]
        keep <- !is.na(hit)
        best <- rep(NA_integer_, length(u))
        if (any(keep)) {
            mx <- tapply(hit[keep], sub_u[keep], max)
            best[as.integer(names(mx))] <- as.integer(mx)
        }
        rb <- best[match(rid, u)]
        colvect[which(!is.na(rb))] <- col3[rb[!is.na(rb)]]
    } else for (i in 1:length(IDs)) {
        if (is.vector(Final_table)) {
            colvect[grep(IDs[i], Final_table[1])] <- col3[i]
        
        } else {
            colvect[grep(IDs[i], Final_table[, 1])] <- col3[i]

        }

    }
    
    Final_Final_table <- cbind(Final_table, colvect)
    colnames(Final_Final_table) <- c(
        "Sample ID", "Chr", "Start", "End", "Type", "Cells Present"
    )

    if (is.vector(Final_Final_table)) {
        Final_Final_table <- Final_Final_table[grep("Loss|Gain", Final_Final_table[5]),]
      
    } else {
      Final_Final_table <- Final_Final_table[grep("Loss|Gain", Final_Final_table[, 5]),]

    }

    Final_Final_table <- stats::na.omit(Final_Final_table)
    
    if (is.vector(Final_Final_table)) {
        Final_Final_table <- t(Final_Final_table)
        colnames(Final_Final_table) <- c(
            "Sample ID", "Chr", "Start", "End", "Type", "Percent Present"
        )

    }

    colnames(Dump_table) <- c("Sample ID", "Karyotype", "Error Message")
    
    if (count_fusions == T) {
        # The fusion table is now built from the derivative paths: every row is
        # tagged and labelled (|chrom_N), nothing is listed twice unless it is
        # present twice on that chromosome. The output of the older per-segment
        # tagging is kept as Fusion_table_legacy for comparison.
        Fusion_table_legacy <- Final_fusion_table
        if (is.null(Derivative_table)) {
            Final_fusion_table <- Final_fusion_table[0, , drop = FALSE]
        } else {
            Final_fusion_table <- mod_fusionpaths$as_fusion_table(Derivative_table)
        }
    } else {
        Fusion_table_legacy <- NULL
    }

    if(count_fusions==F)
      {
        if(include_normals_graph==F)
        {
          result <- list(Final_Final_table, Dump_table,sorted_sample_fusion_table,NULL)
          names(result) <- list("Result", "Error_log","Fusion_table","List_of_samples")
        }else{
          result <- list(Final_Final_table, Dump_table,sorted_sample_fusion_table,Con_data[,1])
          names(result) <- list("Result", "Error_log","Fusion_table","List_of_samples")
        }
    }else{
      if(include_normals_graph==F)
      {
        result <- list(Final_Final_table, Dump_table,Final_fusion_table,NULL)
        names(result) <- list("Result", "Error_log","Fusion_table","List_of_samples")
      }else{
        result <- list(Final_Final_table, Dump_table,Final_fusion_table,Con_data[,1])
        names(result) <- list("Result", "Error_log","Fusion_table","List_of_samples")
      }
    }
    
    result$Status_table <- Status_table
    result$Derivative_table <- Derivative_table
    result$Fusion_junctions <- Junction_table
    result$Fusion_notes <- Fusion_notes
    # every new chromosome breakpoint: both ends of each junction, and new
    # chromosome ends that are breaks rather than telomeres
    result$Breakpoint_table <- tryCatch(
        mod_fusionpaths$breakpoint_table(Derivative_table, Junction_table, fp_bidx),
        error = function(e) NULL)
    result$Fusion_table_legacy <- Fusion_table_legacy

    return(result)

}


##CGC 2023 
##every two years 2024  ACC

#breakpoints important 
##cytogenetics listserv 

##we are soliciting feedback on use of . write up email. 


## long form chromosome conversion of entire chromosomes

#' CytoConverter Main Function
#'
#' @description
#' This function accepts string or matrix input for cytogenetic karyotype analysis. 
#' Strings must be karyotypes and tables must have sample name in the first column 
#' and karyotype in the second column. The function outputs a table with genomic 
#' coordinates for gains, losses, and optionally fusion events. Assumes order of 
#' aberrations is from top to bottom (e.g., no q20p23).
#' 
#' @param in_data Input data containing karyotypes. Can be:
#'   \itemize{
#'     \item Single karyotype string (e.g., "46,XY,t(9;22)(q34;q11.2)")
#'     \item Matrix/data.frame with sample names in column 1, karyotypes in column 2
#'   }
#' @param build Reference genome build for coordinate mapping: "GRCh38"
#'   (default), "hg19", "hg18", "hg17", a build added with add_build()
#'   (modules/builds.R), or the path of a cytoBand-format file
#' @param constitutional Boolean flag for constitutional analysis mode (default: TRUE)
#' @param guess Boolean flag to enable guessing of ambiguous chromosomal regions (default: FALSE)
#' @param guess_q Boolean flag for q-arm specific guessing logic (default: FALSE)
#' @param guess_by_first_val Boolean flag to guess coordinates based on first values (default: FALSE)
#' @param forMtn Boolean flag for Montreal nomenclature compatibility (default: TRUE)
#' @param orOption Boolean flag to enable OR logic in parsing (default: TRUE)
#' @param sexstimate Boolean flag for sex chromosome estimation (default: FALSE)
#' @param allow_Shorthand Boolean flag to allow shorthand cytogenetic notation (default: FALSE)
#' @param count_fusions Boolean flag to enable fusion detection and analysis (default: FALSE).
#'   When TRUE, the function will:
#'   \itemize{
#'     \item Detect and classify chromosomal fusions and structural rearrangements
#'     \item Apply fusion-specific tags to results (marked with # symbols)
#'     \item Provide detailed breakpoint information for structural aberrations
#'     \item Support visualization with cyto_graph_fusion()
#'   }
#' @param include_normals_graph Boolean flag for including normal samples in fusion graphs (default: FALSE).
#'   Used in conjunction with fusion analysis for comparative visualization.
#' @param mixed_methods "auto" (default), TRUE or FALSE. A result string can
#'   hold several techniques separated by periods (ISCN 2024 4.6), e.g.
#'   \code{46,XX,t(9;22)(q34;q11.2)[20].nuc ish (ABL1,BCR)x3(ABL1 con BCR)x2[180/200].arr[GRCh38] ...}.
#'   With TRUE, or "auto" when any input has such a part, each part is run
#'   with its own parser: the banded karyotype by CytoConverter_core,
#'   microarray-format results (arr, sseq, rsa, copy-number ogm/seq) by
#'   methods.R parse_array, and FISH (ish, nuc ish) by the FISH decoder when
#'   it is present (modules/fishparser.R, or the file named in the
#'   CYTOCONVERTER_FISH_DECODER environment variable). Without the decoder,
#'   the banded part of metaphase ish results (\code{ish del(22)(q11.2q11.2)(HIRA-)})
#'   is run as a karyotype segment. Results of each technique are added to
#'   Result under their own sample id: <id>_arr, <id>_ish, <id>_ogm ... next
#'   to the karyotype clones <id>_1, <id>_2, so they can be compared or
#'   graphed side by side. With FALSE the original behaviour is kept (FISH
#'   parts are dropped with a warning).
#' @param segments "auto" (default), TRUE or FALSE. A karyotype-format string
#'   with no chromosome count (\code{del(5)(q13q33)},
#'   \code{t(9;22)(q34;q11.2),del(7)(q22)}) is run as the abnormalities of a
#'   nominal 46,XX (or the sex of the karyotype it came from) complement.
#' @param band_range how to read a band range written with a dash inside an
#'   abnormality, e.g. del(5)(q21-32q34): "first" (default) reads q21-32 as
#'   q21, "second" as q32. Each range read is logged as a warning.
#' @param tag_rules with count_fusions: a TSV of extra fusion tag rules
#'   (columns rule, match, key, value, description) added to the default
#'   rules for this run (see modules/fusiontags.R and FUSION_TAGS.md), or NULL
#' @param gene_list FISH decoder: a file or data frame of gene coordinates
#'   (columns symbol, chr, start, end; optional strand, band, aliases), in
#'   the coordinates of build, or NULL (see set_gene_list() in fishparser.R)
#' @param gene_list_mode "append" (default) adds gene_list to the shipped
#'   list, a row replacing a shipped gene of the same symbol; "replace" uses
#'   gene_list alone
#' @param probe_list FISH decoder: a file or data frame of named probes
#'   (columns probe, kind, target; optional note; kind is gene, sts, band or
#'   centromere), or NULL (see set_probe_list())
#' @param probe_list_mode "append" (default) or "replace", as gene_list_mode
#' @param ploidy_baseline what gains and losses are counted against: "2n"
#'   (default), or "sample" for the clone's own ploidy, as ISCN writes them
#'   (92,XXXX is then normal, and 69<3n>,XXY,-5 is one loss of chromosome 5).
#'   Only banded karyotypes change; arrays and FISH stay against 2n.
#' 
#' @return List containing:
#'   \item{Result}{Data frame with genomic coordinates of gains and losses:
#'     Sample ID, Chr, Start, End, Type ("Gain", "Loss"), Cells Present.
#'     Results of other techniques in a mixed-method string are added under
#'     their own sample id (<id>_arr, <id>_ish, ...).}
#'   \item{Error_log}{Data frame of the errors and warnings for each sample}
#'   \item{Status_table}{One row per clone and per technique: converted,
#'     balanced, unknown material, normal, partly read or failed, with its ploidy level, the
#'     fields that were not read and why, and a chromosome count that does not
#'     add up (modules/status.R)}
#'   \item{Fusion_table}{With count_fusions: one row per reference segment of
#'     each rebuilt chromosome (Sample ID, Chr, Start, End, Type, Tags)}
#'   \item{List_of_samples}{Sample ids when include_normals_graph is TRUE}
#'   \item{Derivative_table, Fusion_junctions, Fusion_notes,
#'     Breakpoint_table}{With count_fusions: each rebuilt chromosome with its
#'     tags, its junctions, notes on what could not be rebuilt, and every new
#'     chromosome breakpoint}
#'   \item{Fusion_table_legacy}{The older per-segment fusion table, for comparison}
#'   \item{Tag_rules}{With count_fusions: the tag rules used}
#'   \item{Method_table}{One row per technique part of each input (Sample ID,
#'     Method, Notation, Rows)}
#'   \item{Fish_table}{When the FISH decoder ran: each decoded probe signal}
#' 
#' @details
#' The function supports comprehensive cytogenetic analysis including:
#' \itemize{
#'   \item Standard gains and losses from numerical aberrations
#'   \item Structural rearrangements (when count_fusions = TRUE):
#'     \itemize{
#'       \item Translocations: t(chr1;chr2)(breakpoint1;breakpoint2)
#'       \item Inversions: inv(chr)(breakpoints)
#'       \item Insertions: ins(chr1;chr2)(insertion_point;breakpoints)
#'       \item Derivative chromosomes: der(chr)
#'       \item Ring chromosomes: r(chr)(breakpoints)  
#'       \item Dicentric chromosomes: dic(chr1;chr2)
#'       \item And many other structural aberrations
#'     }
#'   \item Complex karyotypes with multiple aberrations
#'   \item Constitutional and acquired aberrations
#'   \item Sex chromosome aberrations with specialized handling
#' }
#' 
#' @examples
#' \dontrun{
#' # Basic gain/loss analysis
#' result <- CytoConverter("47,XY,+21")
#' 
#' # Analysis with fusion detection
#' result <- CytoConverter("46,XY,t(9;22)(q34;q11.2)", count_fusions = TRUE)
#' 
#' # Batch analysis of multiple samples
#' data <- data.frame(
#'   Sample = c("Sample1", "Sample2"), 
#'   Karyotype = c("47,XY,+21", "46,XY,del(17p)")
#' )
#' result <- CytoConverter(data, count_fusions = TRUE)
#' 
#' # Access results
#' gains_losses <- result$Results[result$Results$Type %in% c("Gain", "Loss"), ]
#' fusions <- result$Results[grepl("#", result$Results$Type), ]
#' }
#' 
#' @seealso 
#' \code{\link{cyto_graph_fusion}} for fusion-specific visualization
#' \code{\link{plot_cyto_graph}} for standard gain/loss visualization
#' @export
CytoConverter <- function(
        in_data,
        build = "GRCh38",
        constitutional = T,
        guess = F,
        guess_q = F,
        guess_by_first_val = F,
        forMtn = T,
        orOption = T,
        sexstimate = F,
        allow_Shorthand = F,
        count_fusions = F,
        include_normals_graph = F,
        mixed_methods = "auto",
        segments = "auto",
        band_range = "first",
        tag_rules = NULL,
        gene_list = NULL,
        gene_list_mode = c("append", "replace"),
        probe_list = NULL,
        probe_list_mode = c("append", "replace"),
        ploidy_baseline = "2n"
) {
    ploidy_baseline <- mod_ploidy$check_baseline(ploidy_baseline)
    band_range <- match.arg(tolower(band_range), c("first", "second"))
    # faceted tags of the rebuilt chromosomes: default rules plus the user's
    # (checked before the run, so a bad rules file fails fast)
    tag_set <- if (count_fusions) mod_fusiontags$load_tag_rules(tag_rules) else NULL
    core <- function(m, nominal = character(0)) CytoConverter_core(m, build, constitutional, guess, guess_q, guess_by_first_val,
                                           forMtn, orOption, sexstimate, allow_Shorthand, count_fusions,
                                           include_normals_graph, ploidy_baseline, nominal)
    if (is.null(dim(in_data))) {
        in_data <- cbind(if (length(in_data) == 1) "sample" else paste0("sample", seq_along(in_data)), in_data)
    }
    in_data <- as.matrix(in_data)[, 1:2, drop = FALSE]
    ids <- as.character(in_data[, 1]); kary <- as.character(in_data[, 2])
    kary[is.na(kary)] <- ""
    # ISCN typography pasted from documents: arrows, multiplication sign, dashes
    kary <- gsub("\u2192", "->", kary); kary <- gsub("\u00d7", "x", kary)
    kary <- gsub("[\u2013\u2212]", "-", kary); kary <- gsub("\u223c", "~", kary)
    kary <- gsub("\u2032", "'", kary)
    splits <- lapply(kary, mod_methods$split_methods)
    detected <- any(vapply(splits, function(x) any(x$parts$method != "karyotype"), logical(1)))
    use_mixed <- isTRUE(mixed_methods) || (identical(mixed_methods, "auto") && detected)
    seg_on <- isTRUE(segments) || identical(segments, "auto")

    new_k <- if (use_mixed) vapply(splits, function(x) x$karyotype, character(1)) else kary
    notes <- list()
    note <- function(id, k, msg) notes[[length(notes) + 1]] <<- c(id, k, msg)
    sex_of <- vapply(new_k, function(k) { s <- mod_methods$karyotype_sex(k); if (is.na(s)) "" else s }, character(1))
    # band ranges (q21-32) and sub-bands finer than the band table (17p11.3)
    bt_norm <- tryCatch(mod_methods$band_table(build), error = function(e) NULL)
    if (!is.null(bt_norm)) {
        for (i in seq_along(new_k)) {
            new_k[i] <- mod_methods$prefix_detailed(new_k[i])
            nb <- mod_methods$normalize_bands(new_k[i], bt_norm, band_range)
            for (msg in nb$notes) note(ids[i], new_k[i], msg)
            new_k[i] <- nb$k
        }
    }
    for (d in unique(ids[duplicated(ids)]))
        note(d, "", "Warning: this sample id is used on more than one row, so their results cannot be told apart")
    nominal <- character(0)
    if (seg_on) {
        for (i in seq_along(new_k)) {
            if (mod_methods$is_segment(new_k[i])) {
                note(ids[i], new_k[i], "Note: abnormality-only segment, run as the changes of a 46,XX complement")
                new_k[i] <- mod_methods$segment_karyotype(new_k[i], "XX")
                nominal <- c(nominal, ids[i])
            }
        }
    }

    keep <- nchar(new_k) > 0
    if (any(keep)) {
        res <- core(cbind(ids[keep], new_k[keep]), nominal)
    } else {
        empty <- data.frame(character(0), character(0), numeric(0), numeric(0), character(0), character(0))
        colnames(empty) <- c("Sample ID", "Chr", "Start", "End", "Type", "Cells Present")
        el <- matrix(ncol = 3, nrow = 0); colnames(el) <- c("Sample ID", "Karyotype", "Error Message")
        res <- list(Result = empty, Error_log = el, Fusion_table = NULL, List_of_samples = NULL)
    }
    if (!is.list(res)) return(res)

    method_rows <- list()
    if (use_mixed) {
        fish <- NULL
        fish_path <- Sys.getenv("CYTOCONVERTER_FISH_DECODER", "modules/fishparser.R")
        if (file.exists(fish_path)) {
            fish <- tryCatch({
                f <- modules::use(fish_path)
                ddir <- file.path(dirname(fish_path), "Builds")
                if (dirname(fish_path) != "modules" && dir.exists(ddir)) f$set_fish_data_dir(file.path(ddir, "genes"), ddir)
                f
            }, error = function(e) NULL)
        }
        # a user's gene and probe lists: appended to the decoder's (same symbol
        # replaced) or used instead of them
        if (!is.null(fish) && (!is.null(gene_list) || !is.null(probe_list))) {
            gene_list_mode <- match.arg(gene_list_mode, c("append", "replace"))
            probe_list_mode <- match.arg(probe_list_mode, c("append", "replace"))
            if (!is.null(gene_list)) {
                if (is.null(fish$set_gene_list)) stop("this FISH decoder cannot take a gene list (no set_gene_list)")
                # coordinates of the run's build ("*" when the build is a file path)
                fish$set_gene_list(gene_list, mode = gene_list_mode,
                                   build = if (is.null(build) || file.exists(build)) "*" else build)
            }
            if (!is.null(probe_list)) {
                if (is.null(fish$set_probe_list)) stop("this FISH decoder cannot take a probe list (no set_probe_list)")
                fish$set_probe_list(probe_list, mode = probe_list_mode)
            }
        }
        # a build that is not shipped: hand the decoder its cytobands (genes
        # without coordinates in that build fall back to their band)
        fish_cyto <- if (!is.null(build) && !build %in% c("GRCh38", "hg19", "hg18", "hg17"))
            utils::read.delim(if (file.exists(build)) build else file.path("Builds", paste0("cytoBand_", build, ".txt")),
                              header = FALSE, stringsAsFactors = FALSE, colClasses = "character") else NULL
        bt <- mod_methods$band_table(build)
        extra <- list(); seg_in <- list(); fish_tables <- list()
        for (i in seq_along(ids)) {
            p <- splits[[i]]$parts
            sx <- if (nchar(sex_of[i]) > 0) sex_of[i] else {
                rs <- mod_methods$result_sex(paste(p$text[p$method != "karyotype"], collapse = " "))
                if (is.na(rs)) "XX" else rs
            }
            for (j in seq_len(nrow(p))) {
                meth <- p$method[j]; txt <- p$text[j]
                if (meth == "karyotype") {
                    method_rows[[length(method_rows) + 1]] <- c(ids[i], "karyotype", txt, NA)
                    next
                }
                sid <- paste0(ids[i], "_", gsub(" ", "", meth))
                body <- sub("^(nuc ish|ish|arr|sseq|rsa-ms|rsa|ogm|seq)(\\[[^]]+\\])?\\s*", "", txt)
                if (meth %in% c("ish", "nuc ish")) {
                    if (!is.null(fish)) {
                        fr <- tryCatch(fish$DecodeFISH(paste0("46,", sx, ".", txt), sample = sid, build = build,
                                                                cyto_ref_table = fish_cyto),
                                       error = function(e) list(Fish_table = NULL, Warnings = conditionMessage(e)))
                        ft <- fr$Fish_table
                        n <- 0
                        if (!is.null(ft) && nrow(ft) > 0) {
                            fish_tables[[length(fish_tables) + 1]] <- ft
                            g <- ft[ft[, "Call"] %in% c("Gain", "Loss", "Amplification") & !is.na(ft[, "Chr"]) & ft[, "Chr"] != "", , drop = FALSE]
                            if (nrow(g) > 0) {
                                cells <- ifelse(is.na(g[, "Cells"]) | g[, "Cells"] == "", "unknown", sub("/", " of ", g[, "Cells"]))
                                extra[[length(extra) + 1]] <- data.frame(sid, g[, "Chr"], as.numeric(g[, "Start"]), as.numeric(g[, "End"]),
                                    ifelse(g[, "Call"] == "Loss", "Loss", "Gain"), cells, stringsAsFactors = FALSE)
                                n <- nrow(g)
                            }
                        }
                        for (w in fr$Warnings) note(sid, txt, paste("Warning in fish decoder:", w))
                        method_rows[[length(method_rows) + 1]] <- c(sid, meth, txt, n)
                    } else {
                        segs <- if (meth == "ish") mod_methods$ish_segments(txt) else character(0)
                        if (length(segs)) {
                            seg_in[[length(seg_in) + 1]] <- c(sid, mod_methods$segment_karyotype(paste(segs, collapse = ","), sx))
                            method_rows[[length(method_rows) + 1]] <- c(sid, meth, txt, NA)
                        } else {
                            note(sid, txt, "Warning in fish reading: FISH decoder not installed; only banded ish segments can be converted")
                            method_rows[[length(method_rows) + 1]] <- c(sid, meth, txt, 0)
                        }
                    }
                } else if (meth %in% c("ogm", "seq") && grepl("^[+-]?(add|del|der|dic|dup|ins|inv|i|idic|r|t|trp)\\(", body)) {
                    # karyotype-format ogm/seq: drop nucleotide groups and HGVS strings, run the banded part
                    kb <- gsub("\\((?=[^()]*(?:\\d{4}|_))(?:[0-9,_~:;? ]|pter|qter)+\\)", "", body, perl = TRUE)
                    kb <- sub("\\s+N[CGMR]_.*$", "", kb)   # the HGVS string runs to the end, spaces included
                    # ogm detailed form: "_" joins the ends of a segment, as "->" does in
                    # the karyotype detailed system; (9pter_9q34.3)::(5q34_5q35.1) is one
                    # chromosome written group by group
                    kb <- gsub("\\)::\\(", "::", kb)
                    kb <- gsub("((?:[0-9XY]{0,2})(?:pter|qter|cen|[pq][0-9.]+))_((?:[0-9XY]{0,2})(?:pter|qter|cen|[pq][0-9.]+))", "\\1->\\2", kb, perl = TRUE)
                    kb <- trimws(sub("\\[[^]]*\\]$", "", kb))
                    kb <- mod_methods$prefix_detailed(kb)
                    seg_in[[length(seg_in) + 1]] <- c(sid, mod_methods$segment_karyotype(kb, sx))
                    method_rows[[length(method_rows) + 1]] <- c(sid, meth, txt, NA)
                } else if (meth == "rsa" && !is.na(mod_methods$rsa_structural_segment(txt))) {
                    # targeted chromosome analysis listing rearranged chromosomes (ISCN 10.2.1)
                    seg_in[[length(seg_in) + 1]] <- c(sid, mod_methods$segment_karyotype(mod_methods$rsa_structural_segment(txt), sx))
                    method_rows[[length(method_rows) + 1]] <- c(sid, meth, txt, NA)
                } else if (meth == "rsa-ms") {
                    note(sid, txt, "Note: methylation-specific result, no gain/loss rows")
                    method_rows[[length(method_rows) + 1]] <- c(sid, meth, txt, 0)
                } else {
                    pa <- tryCatch(mod_methods$parse_array(txt, sid, build, sx, bt),
                                   error = function(e) list(rows = NULL, notes = paste("Error in array parsing:", conditionMessage(e))))
                    if (!is.null(pa$rows) && nrow(pa$rows) > 0) extra[[length(extra) + 1]] <- pa$rows
                    for (n in pa$notes) note(sid, txt, paste("Note in", meth, "result:", n))
                    method_rows[[length(method_rows) + 1]] <- c(sid, meth, txt, if (is.null(pa$rows)) 0 else nrow(pa$rows))
                }
            }
        }
        if (length(seg_in)) {
            sr <- core(do.call(rbind, seg_in), vapply(seg_in, `[`, character(1), 1))
            if (is.list(sr)) {
                if (!is.null(sr$Result) && NROW(sr$Result) > 0) extra[[length(extra) + 1]] <- as.data.frame(sr$Result, stringsAsFactors = FALSE)
                res$Status_table <- rbind(res$Status_table, sr$Status_table)
                if (!is.null(sr$Error_log) && NROW(sr$Error_log) > 0) res$Error_log <- rbind(res$Error_log, sr$Error_log)
                # chromosomes rebuilt from ogm/seq/ish segments join the fusion tables
                for (nm in c("Derivative_table", "Fusion_junctions", "Breakpoint_table")) {
                    if (!is.null(sr[[nm]]) && NROW(sr[[nm]]) > 0) res[[nm]] <- rbind(res[[nm]], sr[[nm]])
                }
            }
        }
        if (length(extra)) {
            ex <- do.call(rbind, lapply(extra, function(x) { x <- as.data.frame(x, stringsAsFactors = FALSE); colnames(x) <- colnames(res$Result)[1:6]; x }))
            r0 <- as.data.frame(res$Result, stringsAsFactors = FALSE, check.names = FALSE)
            colnames(ex) <- colnames(r0)
            res$Result <- rbind(r0, ex)
            rownames(res$Result) <- NULL
            res$Result$Start <- as.integer(round(as.numeric(res$Result$Start)))
            res$Result$End <- as.integer(round(as.numeric(res$Result$End)))
        }
        if (length(fish_tables)) res$Fish_table <- do.call(rbind, fish_tables)
    }
    if (length(notes)) {
        nt <- do.call(rbind, notes); colnames(nt) <- colnames(res$Error_log)
        res$Error_log <- rbind(res$Error_log, nt)
    }
    if (length(method_rows)) {
        mt <- as.data.frame(do.call(rbind, method_rows), stringsAsFactors = FALSE)
        colnames(mt) <- c("Sample ID", "Method", "Notation", "Rows")
        res$Method_table <- mt
        # techniques run by their own parser (banded parts already have a status)
        said <- if (length(notes)) do.call(rbind, notes) else matrix("", 0, 3)
        for (k in which(!is.na(mt$Rows) & mt$Method != "karyotype"))
            res$Status_table <- rbind(res$Status_table, mod_status$method_status(
                mt[k, 1], mt$Notation[k], as.numeric(mt$Rows[k]), said[said[, 1] == mt[k, 1], 3]))
    }
    # inputs with nothing in them
    for (i in which(!nzchar(trimws(kary))))
        res$Status_table <- rbind(res$Status_table, mod_status$empty_status(ids[i]))
    if (!is.null(res$Status_table)) {
        first <- match(sub("_[0-9]+$", "", sub("_(arr|ish|nucish|sseq|rsa|rsa-ms|ogm|seq)(_[0-9]+)?$", "", res$Status_table[[1]])), ids)
        res$Status_table <- res$Status_table[order(first), , drop = FALSE]
        rownames(res$Status_table) <- NULL
    }
    if (!is.null(tag_set) && !is.null(res$Derivative_table) && NROW(res$Derivative_table) > 0) {
        res$Derivative_table <- mod_fusiontags$tag_derivative_table(res$Derivative_table, tag_set)
        if (!is.null(res$Breakpoint_table) && NROW(res$Breakpoint_table) > 0) {
            dk <- paste(res$Derivative_table[["Sample ID"]], res$Derivative_table$Fusion_ID)
            bk <- paste(res$Breakpoint_table[["Sample ID"]], res$Breakpoint_table$Fusion_ID)
            res$Breakpoint_table$Tags <- res$Derivative_table$Tags[match(bk, dk)]
        }
        if (!is.null(res$Fusion_table) && NROW(res$Fusion_table) > 0)
            res$Fusion_table <- mod_fusiontags$tags_for_fusion_table(as.data.frame(res$Fusion_table, check.names = FALSE,
                                                                                   stringsAsFactors = FALSE), res$Derivative_table)
    }
    # altered parts of each rebuilt chromosome (foreign, inverted, duplicated ...),
    # tagged part=...;part_group=... after the chromosome's own tags
    if (count_fusions && !is.null(res$Derivative_table) && NROW(res$Derivative_table) > 0) {
        bt <- tryCatch(mod_methods$band_table(build), error = function(e) NULL)
        bidx <- if (is.null(bt)) NULL else mod_fusionpaths$make_band_index(bt)
        at <- tryCatch(mod_fusionpaths$alteration_parts(res$Derivative_table, bidx), error = function(e) NULL)
        if (!is.null(at) && NROW(at) > 0) {
            pt <- paste0("part=", at$Part, ";part_group=", at$Part_group)
            if ("Tags" %in% colnames(res$Derivative_table)) {
                dk <- paste(res$Derivative_table[["Sample ID"]], res$Derivative_table$Fusion_ID)
                tg <- res$Derivative_table$Tags[match(paste(at[["Sample ID"]], at$Fusion_ID), dk)]
                at$Tags <- ifelse(is.na(tg) | !nzchar(tg), pt, paste0(tg, ";", pt))
            } else at$Tags <- pt
        }
        res$Alteration_table <- at
    }
    res$Tag_rules <- tag_set
    res
}
