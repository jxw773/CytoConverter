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
#' @param build Reference genome build for coordinate mapping. Options:
#'   "GRCh38" (default), "hg19", "hg18", "hg17"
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
#' 
#' @return List containing:
#'   \item{Results}{Data frame with genomic coordinates of aberrations. Columns include:
#'     \itemize{
#'       \item Sample ID - Sample identifier
#'       \item Chr - Chromosome name  
#'       \item Start - Starting genomic coordinate
#'       \item End - Ending genomic coordinate
#'       \item Type - Aberration type ("Gain", "Loss", or fusion tags like "#translocation_balanced")
#'       \item Percent Present - Percentage of cells with the aberration
#'     }
#'   }
#'   \item{Error_log}{Data frame containing any errors or warnings encountered during processing}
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

mod_rowparser <- modules::use('modules/rowparser.R')
mod_colparser <- modules::use('modules/colparser.R')
mod_fusionpaths <- modules::use('modules/fusionpaths.R')
mod_methods <- modules::use('modules/methods.R')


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
        include_normals_graph=F
) {
    
    # Load the cyto reference table, cyto_ref_table

    if (build == "GRCh38") {
        cyto_ref_table <- sapply(
            as.data.frame(utils::read.delim(
                "Builds/cytoBand_GRCh38.txt", header = FALSE
            )),
            as.character
        )
      
    } else if (build == "hg19") {
        cyto_ref_table <- sapply(
            as.data.frame(utils::read.delim(
                "Builds/cytoBand_hg19.txt", header = FALSE
            )),
            as.character
        )
      
    } else if (build == "hg18") {
        cyto_ref_table <- sapply(
            as.data.frame(utils::read.delim(
                "Builds/cytoBand_hg18.txt", header = FALSE
            )),
            as.character
        )
      
    } else if (build == "hg17") {
        cyto_ref_table <- sapply(
            as.data.frame(utils::read.delim(
                "Builds/cytoBand_hg17.txt", header = FALSE
            )),
            as.character
        )
      
    } else if (is.null(build)) {
        cyto_ref_table <- sapply(
            as.data.frame(utils::read.delim(
                "Builds/cytoBand_GRCh38.txt", header = FALSE
            )),
            as.character
        )
      
    } else {
        return("Error : build incorrectly specified")

    }
   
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

    # Derivative chromosome paths (fusion nomenclature): one ordered list of
    # segments per abnormal chromosome, its junctions, and anything that could
    # not be rebuilt. Built only when count_fusions is TRUE.
    Derivative_table <- NULL
    Junction_table <- NULL
    Fusion_notes <- NULL
    fp_bidx <- mod_fusionpaths$make_band_index(cyto_ref_table)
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
            mut_index <- grep("\\(.*\\)(?!\\()", data_split, perl = T)

            if (length(mut_index) > 0) {
                mut_list <- sapply(
                    data_split[mut_index],
                    function(x) {
                        gsub("\\[|\\]", "",
                            gsub("\\)", "\\\\)",
                                gsub("\\(", "\\\\(",
                                    gsub("\\?", "\\\\?",
                                        gsub("\\+", "",
                                            substr(x, 2, nchar(x))
                                        )
                                    )
                                )
                            )
                        )
                    }
                )

                index_match <- sapply(
                    mut_list,
                    function(x) {
                        grep(x, data_split)[1]
                    }
                )

                index_match <- index_match[
                    intersect(
                        which(!is.na(index_match)),
                        which(index_match > 0)
                    )
                ]

                if (
                    is.numeric(mut_index)
                    && is.numeric(index_match)
                    && length(index_match) > 0
                ) {
                    additional_to_add <- substring(
                        names(index_match), 0, regexpr("\\+", names(index_match))
                    )
                    data_split[mut_index] <- paste(
                        additional_to_add , data_split[index_match], sep = ""
                    )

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
        if (any(grepl("idem|sl|sdl", Con_data[, 2]))) {
            idem_index <- grep("idem|sl|sdl", Con_data[, 2])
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
    
    for (i in 1:nrow(Con_data)) {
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
            mut_index <- grep("\\(.*\\)(?!\\()", cyto_sample, perl = T)
            if (length(mut_index) > 0) {
                mut_list <- sapply(
                    cyto_sample[mut_index],
                    function(x) {
                        gsub("\\)", "\\\\)",
                            gsub("\\(", "\\\\(",
                                gsub("\\?", "\\\\?",
                                    gsub("\\+", "",
                                        substr(x, 2, nchar(x))
                                    )
                                )
                            )
                        )
                    }
                )

                index_match <- sapply(
                    mut_list,
                    function(x) {
                        grep(x, cyto_sample)[1]
                    }
                )

                index_match <- index_match[
                    intersect(which(!is.na(index_match)), which(index_match > 0))
                ]

                if (
                    is.numeric(mut_index)
                    && is.numeric(index_match)
                    && length(index_match) > 0
                ) {
                    additional_to_add <- substring(
                        names(index_match),
                        0,
                        regexpr("\\+", names(index_match))
                    )

                    cyto_sample[mut_index] <- paste(
                        additional_to_add , cyto_sample[index_match], sep = ""
                    )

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
                        fp_translocs, bidx = fp_bidx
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
                    Derivative_table <- rbind(Derivative_table, fp_res$derivatives)
                    Junction_table <- rbind(Junction_table, fp_res$junctions)
                    Fusion_notes <- rbind(Fusion_notes, fp_res$notes)
                }
            }

            # print(Con_data[i, ])
            tottable <- tryCatch({
                mod_rowparser$rowparse(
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
                Dump_table <- tottable
                transloctable <- data.frame()

            } else {
                sorted_sample_table <- tottable[[1]]
                Dump_table <- tottable[[2]]
                
                if(count_fusions==T){
                  sorted_sample_fusion_table <- tottable[[4]]
                  temp2 <- cbind(
                    rep(as.character(Con_data[i, 1]), nrow(sorted_sample_fusion_table)),
                    sorted_sample_fusion_table
                  )
                  colnames(temp2) <- colnames(Final_fusion_table)
                  Final_fusion_table <- rbind(Final_fusion_table, temp2)
                  
                  # Correct data formats from factors into chr int int chr
                  if (nrow(Final_fusion_table) == 1) {
                    Final_fusion_table <- as.data.frame(Final_fusion_table)
                    Final_fusion_table[, 1] <- as.character(Final_fusion_table[, 1])
                    Final_fusion_table[, 2] <- as.character(Final_fusion_table[, 2])
                    Final_fusion_table[, 3] <- as.integer(as.numeric(as.character(Final_fusion_table[, 3])))
                    Final_fusion_table[, 4] <- as.integer(as.numeric(as.character(Final_fusion_table[, 4])))
                    Final_fusion_table[, 5] <- as.character(Final_fusion_table[, 5])
                  }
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
                Final_table <- rbind(Final_table, temp2)

                # Correct data formats from factors into chr int int chr
                if (nrow(Final_table) == 1) {
                    Final_table <- as.data.frame(Final_table)
                    Final_table[, 1] <- as.character(Final_table[, 1])
                    Final_table[, 2] <- as.character(Final_table[, 2])
                    Final_table[, 3] <- as.integer(as.numeric(as.character(Final_table[, 3])))
                    Final_table[, 4] <- as.integer(as.numeric(as.character(Final_table[, 4])))
                    Final_table[, 5] <- as.character(Final_table[, 5])
                }
          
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
                    Dump_table <- tottable
                    transloctable <- data.frame()
                    
                  } else {
                    sorted_sample_table <- tottable[[1]]
                    Dump_table <- tottable[[4]]
                    
                    
                    # Master table with names
                    temp2 <- cbind(
                      rep(as.character(Con_data[i, 1]), nrow(sorted_sample_table)),
                      sorted_sample_table
                    )
                    
                    # Sort temp2 to remove gains and losses that are cooresponding
                    
                    colnames(temp2) <- colnames(Final_table)
                    Final_table <- rbind(Final_table, temp2)
                    
                    # Correct data formats from factors into chr int int chr
                    if (nrow(Final_table) == 1) {
                      Final_table <- as.data.frame(Final_table)
                      Final_table[, 1] <- as.character(Final_table[, 1])
                      Final_table[, 2] <- as.character(Final_table[, 2])
                      Final_table[, 3] <- as.integer(as.numeric(as.character(Final_table[, 3])))
                      Final_table[, 4] <- as.integer(as.numeric(as.character(Final_table[, 4])))
                      Final_table[, 5] <- as.character(Final_table[, 5])
                    }
                    
                    if(count_fusions==T){
                      sorted_sample_fusion_table<-tottable[[25]]  
                            temp2 <- cbind(
                              rep(as.character(Con_data[i, 1]), nrow(sorted_sample_fusion_table)),
                              sorted_sample_fusion_table
                            )
                            
                            # Sort temp2 to remove gains and losses that are cooresponding
                            
                            colnames(temp2) <- colnames(Final_fusion_table)
                            Final_fusion_table <- rbind(Final_fusion_table, temp2)
                            
                            # Correct data formats from factors into chr int int chr
                            if (nrow(Final_fusion_table) == 1) {
                              Final_fusion_table <- as.data.frame(Final_fusion_table)
                              Final_fusion_table[, 1] <- as.character(Final_fusion_table[, 1])
                              Final_fusion_table[, 2] <- as.character(Final_fusion_table[, 2])
                              Final_fusion_table[, 3] <- as.integer(as.numeric(as.character(Final_fusion_table[, 3])))
                              Final_fusion_table[, 4] <- as.integer(as.numeric(as.character(Final_fusion_table[, 4])))
                              Final_fusion_table[, 5] <- as.character(Final_fusion_table[, 5])
                            }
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

    } # for (i in 1:nrow(Con_data)) {
    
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
    
    for (i in 1:length(IDs)) {
        # Get all ids with same base name
        # gsub away all regular expressions
        w <- grep(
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
    
    for (i in 1:length(IDs)) {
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
    
    result$Derivative_table <- Derivative_table
    result$Fusion_junctions <- Junction_table
    result$Fusion_notes <- Fusion_notes
    result$Fusion_table_legacy <- Fusion_table_legacy

    return(result)

}


##CGC 2023 
##every two years 2024  ACC

#breakpoints important 
##cytogenetics listserv 

##we are soliciting feedback on use of . write up email. 


## long form chromosome conversion of entire chromosomes

#' CytoConverter with mixed-method and segment handling
#'
#' @description
#' Same arguments and result as the original CytoConverter (now
#' CytoConverter_core), plus:
#' @param mixed_methods "auto" (default), TRUE or FALSE. A result string can
#'   hold several techniques separated by periods (ISCN 2024 4.6), e.g.
#'   \code{46,XX,t(9;22)(q34;q11.2)[20].nuc ish (ABL1,BCR)x3(ABL1 con BCR)x2[180/200].arr[GRCh38] ...}.
#'   With TRUE, or "auto" when any input has such a part, each part is run
#'   with its own parser: the banded karyotype by CytoConverter_core,
#'   microarray-format results (arr, sseq, rsa, copy-number ogm/seq) by
#'   methods.R parse_array, and FISH (ish, nuc ish) by the FISH decoder when
#'   it is installed (modules/fishparser.R, or the file named in the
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
#' @return the CytoConverter result list, plus Method_table (one row per
#'   technique part: Sample ID, Method, Notation, Rows) and, when the FISH
#'   decoder ran, Fish_table.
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
        segments = "auto"
) {
    core <- function(m) CytoConverter_core(m, build, constitutional, guess, guess_q, guess_by_first_val,
                                           forMtn, orOption, sexstimate, allow_Shorthand, count_fusions,
                                           include_normals_graph)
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
    if (seg_on) {
        for (i in seq_along(new_k)) {
            if (mod_methods$is_segment(new_k[i])) {
                note(ids[i], new_k[i], "Note: abnormality-only segment, run as the changes of a 46,XX complement")
                new_k[i] <- mod_methods$segment_karyotype(new_k[i], "XX")
            }
        }
    }

    for (i in seq_along(new_k)) {
        if (grepl("->", new_k[i])) note(ids[i], new_k[i], paste(
            "Warning: detailed-system (->) description; the gain/loss engine can report the retained",
            "segments of such chromosomes as losses, so check against Derivative_table (count_fusions = TRUE)"))
    }
    keep <- nchar(new_k) > 0
    if (any(keep)) {
        res <- core(cbind(ids[keep], new_k[keep]))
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
                        fr <- tryCatch(fish$DecodeFISH(paste0("46,", sx, ".", txt), sample = sid, build = build),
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
                    kb <- gsub("\\((?=[^()]*(?:\\d{4}|_))(?:[0-9,_~:;?]|pter|qter)+\\)", "", body, perl = TRUE)
                    kb <- gsub("\\s+NC_\\S+", "", kb)
                    kb <- trimws(sub("\\[[^]]*\\]$", "", kb))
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
            sr <- core(do.call(rbind, seg_in))
            if (is.list(sr)) {
                if (!is.null(sr$Result) && NROW(sr$Result) > 0) extra[[length(extra) + 1]] <- as.data.frame(sr$Result, stringsAsFactors = FALSE)
                if (!is.null(sr$Error_log) && NROW(sr$Error_log) > 0) res$Error_log <- rbind(res$Error_log, sr$Error_log)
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
    }
    res
}
