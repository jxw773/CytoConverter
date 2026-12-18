#!/usr/bin/env Rscript

#' CytoConverter Main Entry Point
#' 
#' @description
#' This script provides the main command-line interface for CytoConverter.
#' It handles argument parsing, input/output operations, and calls the core
#' CytoConverter functionality through the modular implementation.
#' 
#' @usage
#' ./main.R --input input.txt --output results.txt [--log errors.txt]
#' 
#' @details
#' The script uses optparse for command-line argument handling and supports:
#' - Input file specification (or stdin if not provided)
#' - Output file specification (required)
#' - Optional log file for errors and warnings
#' 
#' Processing uses constitutional=FALSE and guess=TRUE by default for
#' somatic cytogenetic analysis with ambiguous region guessing enabled.

options(scipen = 999)  # Disable scientific notation for coordinate output


# Load modules
# Use the modular implementation for better maintainability
mod_cytoconverter <- modules::use('modules/cytoconverter.R')


# Parse arguments
# Set up command-line argument parsing with optparse for robust CLI interface

option_list = list(
    optparse::make_option(
        c("-i", "--input"),
        type="character",
        default=NULL,
        help="Input file containing sample names and karyotypes (tab-delimited). If not specified, reads from stdin.",
        metavar="character"
    ),
    optparse::make_option(
        c("-o", "--output"),
        type="character",
        default=NULL,
        help="Output file for CytoConverter results (required). Contains genomic coordinates of aberrations.",
        metavar="character"
    ),
    optparse::make_option(
        c("-b", "--build"),
        type="character",
        default="GRCh38",
        help="Genome build for coordinates: GRCh38 (default), hg19, hg18 or hg17.",
        metavar="character"
    ),
    optparse::make_option(
        c("-f", "--fusions"),
        action="store_true",
        default=FALSE,
        help="Also rebuild abnormal chromosomes and write the fusion tables next to the output: <output>_fusion_table.tsv, _derivatives.tsv, _junctions.tsv and _fusion_notes.tsv."
    ),
    optparse::make_option(
        c("-g", "--graph"),
        action="store_true",
        default=FALSE,
        help="Also draw the gain/loss table with the graph generator (<output>_gainloss.png) and, with --fusions, the fusion table (<output>_fusion.png)."
    ),
    optparse::make_option(
        c("-d", "--ideogram"),
        action="store_true",
        default=FALSE,
        help="Also draw banded ideograms of each clone's normal and derivative chromosomes, coloured by fusion type as in the fusion graph (<output>_ideograms.pdf, one page per clone). Turns on --fusions."
    ),
    optparse::make_option(
        c("-v", "--view"),
        type="character",
        default="involved",
        help="Ideogram view for --ideogram: involved (default: the normal homologs of the chromosomes in the clone's structural changes, then its derivatives), derivatives (derivative chromosomes only) or full (the clone's whole chromosome set, with extra copies for + chromosomes, empty outlines for - chromosomes, derivatives in place of the homologs they replace, and markers). full needs a chromosome count, so a segment such as del(5)(q13q33) falls back to involved. Setting it turns on --ideogram.",
        metavar="involved|derivatives|full"
    ),
    optparse::make_option(
        c("-m", "--mixed"),
        type="character",
        default="auto",
        help="Mixed-method results (karyotype.ish ....arr[GRCh38] ...): auto (default: on when any input has a technique part), yes or no. Each part is run with its own parser and added to the results as <id>_arr, <id>_ish, <id>_nucish, <id>_rsa, <id>_ogm, <id>_seq. Also writes <output>_methods.tsv, and <output>_fish.tsv when the FISH decoder is installed.",
        metavar="auto|yes|no"
    ),
    optparse::make_option(
        c("-s", "--segments"),
        type="character",
        default="auto",
        help="Run abnormality-only input with no chromosome count (e.g. del(5)(q13q33)) as the changes of a 46,XX complement: auto (default), yes or no.",
        metavar="auto|yes|no"
    ),
    optparse::make_option(
        c("-r", "--band-range"),
        type="character",
        default="first",
        dest="band_range",
        help="Band ranges written with a dash inside an abnormality, e.g. del(5)(q21-32q34): first (default) reads q21-32 as q21, second reads it as q32. Each range read is logged as a warning naming the band used.",
        metavar="first|second"
    ),
    optparse::make_option(
        c("-k", "--breakpoints"),
        action="store_true",
        default=FALSE,
        help="Write the new chromosome breakpoints created by each karyotype (<output>_breakpoints.tsv): both ends of every junction in the rebuilt chromosomes, with band, partner band, junction and abnormality, plus new chromosome ends that are breaks rather than telomeres (terminal deletions). Turns on --fusions."
    ),
    optparse::make_option(
        c("-q", "--quiet"),
        action="store_true",
        default=FALSE,
        help="Skip the per-chromosome count dumps printed while parsing (the 'Parsed sample' lines stay). Output files are the same; large runs are about 7% faster."
    ),
    optparse::make_option(
        c("-l", "--log"),
        type="character",
        default=NULL,
        help="Log file for errors and warnings (optional). Captures parsing issues and problematic karyotypes.",
        metavar="character"
    )
)

opt_parser = optparse::OptionParser(option_list=option_list)
opt = optparse::parse_args(opt_parser)
if (opt$quiet) options(cytoconverter.debug = FALSE)
opt$view <- match.arg(tolower(opt$view), c("involved", "derivatives", "full"))
if (opt$view != "involved") opt$ideogram <- TRUE
if (opt$ideogram || opt$breakpoints) opt$fusions <- TRUE

# Validate required arguments
if (is.null(opt$output)) {
    optparse::print_help(opt_parser)
    stop("Missing required argument: --output -> output file name")
}



# Call CytoConverter
yes_no_auto <- function(x) switch(tolower(x), yes = TRUE, true = TRUE, no = FALSE, false = FALSE, "auto")

# Process input data and generate results using core CytoConverter functionality

input_m <- if (is.null(opt$input)) {
    # Read from stdin if no input specified - enables piping from other tools
    # Expected format: sample_name<TAB>karyotype (one per line)
    as.matrix(as.data.frame(read.delim(file=file("stdin"), header=F, sep="\t")))
} else {
    # Read from specified input file with same tab-delimited format
    as.matrix(as.data.frame(read.delim(file=opt$input, header=F, sep="\t")))
}

# Run CytoConverter with default settings optimized for somatic analysis
# constitutional=F: Optimized for somatic (cancer) karyotypes rather than germline
# guess=T: Enable guessing for ambiguous cytogenetic regions (improves parsing success)
# These defaults work well for most cancer cytogenetics datasets
result <- mod_cytoconverter$CytoConverter(
    input_m, build=opt$build, constitutional=F, guess=T, count_fusions=opt$fusions,
    mixed_methods=yes_no_auto(opt$mixed), segments=yes_no_auto(opt$segments),
    band_range=opt$band_range
)

# Write output files
# Results are structured as: [[1]] = main results table, [[2]] = error/warning log

# Main results table (required output)
# Format: Sample, Chr, Start, End, Type, Percentage
write.table(result[[1]], file=opt$output, quote=FALSE, sep='\t', col.names=F, row.names=F)

# Error/warning log (optional output for troubleshooting)
# Contains information about parsing failures, ambiguous karyotypes, etc.
if (!is.null(opt$log)) {
    write.table(result[[2]], file=opt$log, quote=FALSE, sep='\t', col.names=F, row.names=F)
}

# Fusion tables and graphs (optional)
stem <- sub("\\.[^./]*$", "", opt$output)

write_tsv <- function(x, suffix) {
    if (is.null(x)) x <- data.frame()
    write.table(x, file=paste0(stem, suffix), quote=FALSE, sep='\t', row.names=FALSE)
}

if (!is.null(result$Method_table)) write_tsv(result$Method_table, "_methods.tsv")
if (!is.null(result$Fish_table)) write_tsv(result$Fish_table, "_fish.tsv")

if (opt$fusions) {
    write_tsv(result$Fusion_table, "_fusion_table.tsv")
    write_tsv(result$Derivative_table, "_derivatives.tsv")
    write_tsv(result$Fusion_junctions, "_junctions.tsv")
    write_tsv(result$Fusion_notes, "_fusion_notes.tsv")
}
if (opt$breakpoints) write_tsv(result$Breakpoint_table, "_breakpoints.tsv")

if (opt$graph) {
    `%overlaps%` <- DescTools::`%overlaps%`  # used by the graph generators
    source("cyto_graph.R"); source("plot_cyto_graph.R")
    source("cyto_graph_fusion.R"); source("plot_cyto_graph_fusion.R")
    graph_height <- function(tab) {
        n <- if (is.null(tab) || nrow(as.data.frame(tab)) == 0) 1 else length(unique(as.data.frame(tab)[, 1]))
        max(700, 200 + 28 * n)
    }
    if (nrow(as.data.frame(result$Result)) > 0) {
        grDevices::png(paste0(stem, "_gainloss.png"), width=1800, height=graph_height(result$Result), res=110)
        plot_cyto_graph(result$Result, ref_list=opt$build)
        grDevices::dev.off()
    }
    if (opt$fusions && !is.null(result$Fusion_table) && nrow(result$Fusion_table) > 0) {
        grDevices::png(paste0(stem, "_fusion.png"), width=1800, height=graph_height(result$Fusion_table), res=110)
        plot_cyto_graph_fusion(result$Fusion_table, ref_list=opt$build)
        grDevices::dev.off()
    }
}

if (opt$ideogram) {
    source("plot_ideogram_fusion.R")
    # clone id -> karyotype of that clone (idem/sl expanded), for the page
    # titles and the whole-set view
    kary <- clone_karyotypes(input_m[, 1], input_m[, 2])
    grDevices::pdf(paste0(stem, "_ideograms.pdf"), width=11, height=8.5)
    plot_ideogram_fusion(result$Derivative_table, result$Fusion_table, ref_list=opt$build,
                         karyotypes=kary, view=opt$view)
    grDevices::dev.off()
}
