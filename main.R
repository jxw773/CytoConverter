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
        help="Genome build for coordinates: GRCh38 (default), hg19, hg18, hg17, a build added with --add-build, or the path of a cytoBand-format file (chrom, start, end, band, stain).",
        metavar="character"
    ),
    optparse::make_option(
        c("--add-build"),
        type="character",
        dest="add_build",
        default=NULL,
        help="Add a build from a cytoBand-format file, saved as Builds/cytoBand_<name>.txt so --build <name> uses it from then on. Give it as name=file, e.g. --add-build T2T=chm13_cytoBand.txt. Shipped builds cannot be replaced.",
        metavar="name=file"
    ),
    optparse::make_option(
        c("--list-builds"),
        action="store_true",
        dest="list_builds",
        default=FALSE,
        help="List the builds that --build can name and stop."
    ),
    optparse::make_option(
        c("--gene-list"),
        type="character",
        dest="gene_list",
        default=NULL,
        help="Your own gene coordinates for the FISH decoder and --gene-report (tab-separated: symbol, chr, start, end; optional band). Appended to the chosen --annotation by default (your rows replace the same symbol); see --gene-list-mode.",
        metavar="file"
    ),
    optparse::make_option(
        c("--gene-list-mode"),
        type="character",
        dest="gene_list_mode",
        default="append",
        help="append (default): add your genes to the annotation; replace: use only your list.",
        metavar="append|replace"
    ),
    optparse::make_option(
        c("--probe-list"),
        type="character",
        dest="probe_list",
        default=NULL,
        help="Your own FISH probe names (tab-separated, as the decoder's curated probe list), appended by default; see --probe-list-mode.",
        metavar="file"
    ),
    optparse::make_option(
        c("--probe-list-mode"),
        type="character",
        dest="probe_list_mode",
        default="append",
        help="append (default) or replace, for --probe-list.",
        metavar="append|replace"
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
        help="Write the new chromosome breakpoints created by each karyotype (<output>_breakpoints.tsv): both ends of every junction in the rebuilt chromosomes, with band, partner band, junction and abnormality, plus new chromosome ends that are breaks rather than telomeres (terminal deletions). With -g also draws <output>_breakpoint_graph.png. Turns on --fusions."
    ),
    optparse::make_option(
        c("-t", "--tag-rules"),
        type="character",
        dest="tag_rules",
        default=NULL,
        help="Your own fusion tag rules (tab-separated: rule, match, key, value, description), added to modules/fusion_tag_rules.tsv. Tags go in the Tags column of the derivative and breakpoint tables. See --tag-doc.",
        metavar="file"
    ),
    optparse::make_option(
        c("--tag-doc"),
        type="character",
        dest="tag_doc",
        default=NULL,
        help="Write the tag lookup document (Markdown: every key, value, descriptor and pattern rule) for the rules in use. With no --input and --output, writes it and stops.",
        metavar="file"
    ),
    optparse::make_option(
        c("--color-by"),
        type="character",
        dest="color_by",
        default=NULL,
        help="Colour the fusion graph and the ideograms by one tag key (default detail, one value per legacy fusion type in the colour family of its group; group for the five supergroups; e.g. event, copy, balance, centromeres, or a key of your own), or by the full fusion type with --color-by type. Colours come from modules/fusion_tag_colors.tsv (see --colors). The written tables keep their Type.",
        metavar="key"
    ),
    optparse::make_option(
        c("--genome-profile"),
        action="store_true",
        dest="genome_profile",
        default=FALSE,
        help="Draw <output>_genome_profile.png: the share of samples with a gain (up) or a loss (down) along the whole genome, and below it, taller, the share with a fusion, stacked by the --color-by tag (default group). Turns on --breakpoints."
    ),
    optparse::make_option(
        c("--cohort-lanes"),
        type="character",
        dest="cohort_lanes",
        default="loss,gain,fusion",
        help="Which shares the cohort ideogram and genome profile show, comma separated, in this order to the right of each chromosome: loss, gain, fusion, breakpoint (every new breakpoint) [default %default]",
        metavar="lanes"
    ),
    optparse::make_option(
        c("--plain-chromosomes"),
        action="store_true",
        dest="plain_chromosomes",
        default=FALSE,
        help="Draw the chromosomes of the cohort ideogram and genome profile as grey G-bands instead of each in its own colour."
    ),
    optparse::make_option(
        c("--cohort-ideogram"),
        action="store_true",
        dest="cohort_ideogram",
        default=FALSE,
        help="Draw <output>_cohort_ideogram.png: every chromosome as a banded ideogram with the share of samples with a loss (left), a gain (right) and a fusion breakpoint (stacked by the --color-by tag). Turns on --breakpoints."
    ),
    optparse::make_option(
        c("--cohort-fusions"),
        type="character",
        dest="cohort_fusions",
        default="auto",
        help="What the fusion lane of --cohort-ideogram counts: breakpoints (the junction ends), segments (the rebuilt chromosomes: their altered parts with --highlight, every section with --highlight none) or auto (default: segments while highlighting, else breakpoints).",
        metavar="auto|breakpoints|segments"
    ),
    optparse::make_option(
        c("--highlight"),
        type="character",
        dest="highlight",
        default="part",
        help="Highlight the altered parts of the rebuilt chromosomes in the fusion graph, ideograms and cohort ideogram (default part): the parts chosen by --highlight-filter each in their own colour, the rest of the chromosome in grey. part_group colours the supergroups (translocated, inserted, rearranged, multiplied, deleted); none colours whole chromosomes by --color-by instead. The breakpoint lane of the cohort ideogram is never highlighted. Needs -f.",
        metavar="part|part_group|none"
    ),
    optparse::make_option(
        c("--highlight-filter"),
        type="character",
        dest="highlight_filter",
        default="default",
        help="Which altered parts to highlight: default or all (every altered part), a ready-made filter (translocations, balanced, unbalanced, copy_number, deletions, multiplied, foreign, insertions, inversions; for whole chromosomes qualitative, rings, dicentrics, isochromosomes, fragments, neocentromeres), key=value tags (part and part_group pick parts; any other tag such as shape=ring or centromeres=2 picks whole chromosomes), or several of these separated by commas, e.g. translocations,deletions or copy_number,part=inverted. Parts left out are drawn as original material.",
        metavar="default|preset|key=value,..."
    ),
    optparse::make_option(
        c("--chromosome-pictures"),
        action="store_true",
        dest="chromosome_pictures",
        default=FALSE,
        help="Draw banded chromosome pictures along the axis of the gain/loss and fusion graphs (-g)."
    ),
    optparse::make_option(
        c("--colors"),
        type="character",
        dest="colors",
        default=NULL,
        help="Fusion colours for this run (tab-separated: key, value, color; e.g. group exchange #1b9e77, or type translocation_balanced red), over the saved ones.",
        metavar="file"
    ),
    optparse::make_option(
        c("--save-colors"),
        type="character",
        dest="save_colors",
        default=NULL,
        help="Save the fusion colours in this file (key, value, color) into modules/fusion_tag_colors.tsv, so every later run uses them. The original colours stay in modules/fusion_tag_colors_default.tsv.",
        metavar="file"
    ),
    optparse::make_option(
        c("--reset-colors"),
        action="store_true",
        dest="reset_colors",
        default=FALSE,
        help="Reset the fusion colours to the original colours. Saved colours are lost (kept as modules/fusion_tag_colors.tsv.before_reset); needs --confirm."
    ),
    optparse::make_option(
        c("--add-tags"),
        type="character",
        dest="add_tags",
        default=NULL,
        help="Save the tag rules in this file into the active rules (modules/fusion_tag_rules.tsv), so they apply to every later run. The original rules stay in modules/fusion_tag_rules_default.tsv.",
        metavar="file"
    ),
    optparse::make_option(
        c("--reset-tags"),
        action="store_true",
        dest="reset_tags",
        default=FALSE,
        help="Reset the active tag rules to the original rules. All saved user tag rules are lost (the replaced file is kept as modules/fusion_tag_rules.tsv.before_reset); needs --confirm."
    ),
    optparse::make_option(
        c("--confirm"),
        action="store_true",
        default=FALSE,
        help="Confirm --reset-tags or --reset-colors."
    ),
    optparse::make_option(
        c("--gene-report"),
        action="store_true",
        dest="gene_report",
        default=FALSE,
        help="Write <output>_genes.tsv (the cancer genes in each gained or lost region) and <output>_likely_fusions.tsv (the gene fusion published for each rearrangement's breakpoints, e.g. BCR::ABL1 for t(9;22)). Turns on --fusions."
    ),
    optparse::make_option(
        c("--fusion-frequency"),
        action="store_true",
        dest="fusion_frequency",
        default=FALSE,
        help="Write <output>_fusion_frequency.tsv: how many samples have each fusion, most frequent first. Turns on --fusions."
    ),
    optparse::make_option(
        c("--fusion-frequency-by"),
        type="character",
        dest="fusion_frequency_by",
        default="fusion",
        help="fusion (default): one row per likely gene fusion, whatever the breakpoint spelling; breakpoint: one row per pair of bands. Turns on --fusion-frequency when set to breakpoint.",
        metavar="fusion|breakpoint"
    ),
    optparse::make_option(
        c("--cancer-genes"),
        type="character",
        dest="cancer_genes",
        default=NULL,
        help="Your own cancer genes for --gene-report (tab-separated: symbol; optional role: oncogene, tsg, both or fusion; optional chr, start, end). Added to the shipped public list by default; see --cancer-genes-mode. Turns on --gene-report.",
        metavar="file"
    ),
    optparse::make_option(
        c("--cancer-genes-mode"),
        type="character",
        dest="cancer_genes_mode",
        default="append",
        help="append (default): add your cancer genes to the public list, your rows replacing the same symbol; replace: use only your list.",
        metavar="append|replace"
    ),
    optparse::make_option(
        c("--annotation"),
        type="character",
        dest="annotation",
        default="refgene",
        help="Public gene annotation that gives gene coordinates for --gene-report and the FISH decoder: refgene (default; GRCh38, hg19, hg18), refseq (GRCh38, hg19), gencode (GRCh38, hg19) or ucsc (hg19, hg18). See --list-annotations. Your own genes: --gene-list.",
        metavar="refgene|refseq|gencode|ucsc"
    ),
    optparse::make_option(
        c("--list-annotations"),
        action="store_true",
        dest="list_annotations",
        default=FALSE,
        help="List the gene annotations shipped for each build and stop."
    ),
    optparse::make_option(
        c("--all-genes"),
        action="store_true",
        dest="all_genes",
        default=FALSE,
        help="In <output>_genes.tsv, also list every protein-coding gene of the annotation in each gained or lost region, not only the cancer genes. Turns on --gene-report."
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
if (opt$cohort_ideogram || opt$genome_profile) opt$breakpoints <- TRUE
opt$fusion_frequency_by <- match.arg(tolower(opt$fusion_frequency_by), c("fusion", "breakpoint"))
if (opt$fusion_frequency_by == "breakpoint") opt$fusion_frequency <- TRUE
if (!is.null(opt[["cancer_genes", exact = TRUE]]) || opt$all_genes) opt$gene_report <- TRUE
opt$cancer_genes_mode <- match.arg(tolower(opt$cancer_genes_mode), c("append", "replace"))
if (opt$gene_report || opt$fusion_frequency) opt$fusions <- TRUE
if (opt$ideogram || opt$breakpoints || !is.null(opt$tag_rules) || !is.null(opt$tag_doc)) opt$fusions <- TRUE

# Tag rule maintenance: reset, save, lookup document (on their own, these run and stop)
# builds: add one, list them (on their own, these run and stop)
if (!is.null(opt$add_build) || opt$list_builds) {
    source("modules/builds.R")
    if (!is.null(opt$add_build)) {
        if (!grepl("=", opt$add_build, fixed = TRUE)) stop("--add-build takes name=file")
        nm <- sub("=.*$", "", opt$add_build); fl <- sub("^[^=]*=", "", opt$add_build)
        add_build(nm, fl)
        message("Build ", nm, " added (Builds/cytoBand_", nm, ".txt); use it with --build ", nm, ".")
    }
    if (opt$list_builds) print(list_builds(), row.names = FALSE)
    if (is.null(opt$input) && is.null(opt$output)) quit(save = "no")
}
if (!is.null(opt$build) && !file.exists(opt$build) && !file.exists(file.path("Builds", paste0("cytoBand_", opt$build, ".txt"))))
    stop("unknown build ", opt$build, ": use GRCh38, hg19, hg18, hg17, a build added with --add-build (see --list-builds) or a cytoBand file")
if (opt$list_annotations) {
    print(modules::use("modules/fishparser.R")$list_annotations(), row.names = FALSE, right = FALSE)
    if (is.null(opt$input) && is.null(opt$output)) quit(save = "no")
}
# checked before the run, so a wrong choice fails fast
if (tolower(opt$annotation) != "refgene") modules::use("modules/fishparser.R")$set_annotation(opt$annotation, opt$build)
if (opt$reset_colors || !is.null(opt$save_colors) || !is.null(opt$colors)) {
    source("modules/fusion_colors.R")
    if (opt$reset_colors) {
        if (!opt$confirm) {
            message("WARNING: --reset-colors puts back the original fusion colours and all saved colours will be lost.\n",
                    "Nothing was changed. Run again with --reset-colors --confirm to reset.")
            quit(save = "no", status = 1)
        }
        suppressWarnings(reset_fusion_colors(confirm = TRUE))
        message("Fusion colours reset to the original colours (previous colours kept in modules/fusion_tag_colors.tsv.before_reset).")
    }
    if (!is.null(opt$save_colors)) {
        set_fusion_colors(opt$save_colors, save = TRUE)
        message("Fusion colours from ", opt$save_colors, " saved into modules/fusion_tag_colors.tsv.")
    }
    if (!is.null(opt$colors)) set_fusion_colors(opt$colors)
    if (is.null(opt$input) && is.null(opt$output) && !opt$reset_tags && is.null(opt$add_tags) && is.null(opt$tag_doc))
        quit(save = "no")
}
if (opt$reset_tags || !is.null(opt$add_tags) || !is.null(opt$tag_doc)) {
    mod_fusiontags <- modules::use('modules/fusiontags.R')
    if (opt$reset_tags) {
        if (!opt$confirm) {
            message("WARNING: --reset-tags puts back the original tag rules and all saved user tag rules will be lost.\n",
                    "Nothing was changed. Run again with --reset-tags --confirm to reset.")
            quit(save = "no", status = 1)
        }
        mod_fusiontags$reset_tag_rules(confirm = TRUE)
        message("Tag rules reset to the original rules (previous rules kept in modules/fusion_tag_rules.tsv.before_reset).")
    }
    if (!is.null(opt$add_tags)) {
        mod_fusiontags$add_tag_rules(opt$add_tags)
        message("Tag rules from ", opt$add_tags, " saved into modules/fusion_tag_rules.tsv.")
    }
    if (is.null(opt$input) && is.null(opt$output)) {
        if (!is.null(opt$tag_doc))
            mod_fusiontags$tag_lookup_document(mod_fusiontags$load_tag_rules(opt$tag_rules), opt$tag_doc)
        quit(save = "no")
    }
}

# Validate required arguments
if (is.null(opt$output)) {
    optparse::print_help(opt_parser)
    stop("Missing required argument: --output -> output file name")
}



# Call CytoConverter
#' Read a yes/no/auto option
#'
#' @param x option value: yes, true, no, false or anything else
#' @return TRUE, FALSE or "auto"
#' @noRd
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
    band_range=opt$band_range, tag_rules=opt$tag_rules,
    gene_list=opt[["gene_list", exact = TRUE]], gene_list_mode=opt$gene_list_mode,
    probe_list=opt[["probe_list", exact = TRUE]], probe_list_mode=opt$probe_list_mode,
    annotation=tolower(opt$annotation)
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

#' Write a result table next to the output file
#'
#' @param x data frame (NULL writes an empty file)
#' @param suffix appended to the output path without its extension, e.g. "_fusion_table.tsv"
#' @return called for its side effect
#' @noRd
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
    write_tsv(result$Alteration_table, "_alterations.tsv")
}
if (opt$breakpoints) write_tsv(result$Breakpoint_table, "_breakpoints.tsv")

# cancer genes, likely gene fusions and their frequencies (modules/genefusions.R)
if (opt$gene_report || opt$fusion_frequency) {
    mod_genefusions <- modules::use('modules/genefusions.R')
    if (opt$gene_report) {
        write_tsv(mod_genefusions$genes_by_region(
            result, opt$build, genes = opt[["cancer_genes", exact = TRUE]], genes_mode = opt$cancer_genes_mode,
            annotation = opt$annotation, gene_list = opt[["gene_list", exact = TRUE]],
            gene_list_mode = opt$gene_list_mode, all_genes = opt$all_genes), "_genes.tsv")
        write_tsv(mod_genefusions$likely_fusions(result), "_likely_fusions.tsv")
    }
    if (opt$fusion_frequency)
        write_tsv(mod_genefusions$fusion_frequency(result, by = opt$fusion_frequency_by, samples = input_m[, 1]),
                  "_fusion_frequency.tsv")
}
if (!is.null(opt$tag_doc) && !is.null(result$Tag_rules)) {
    mod_fusiontags <- modules::use('modules/fusiontags.R')
    mod_fusiontags$tag_lookup_document(result$Tag_rules, opt$tag_doc)
}

# colour the graphs by one tag key (default detail, the level of the legacy
# fusion types; group for the five supergroups; "type" keeps the fusion types)
plot_fusion_table <- result$Fusion_table; plot_derivatives <- result$Derivative_table
if (is.null(opt$color_by)) opt$color_by <- "detail"
if (opt$color_by != "type") {
    mod_fusiontags <- modules::use('modules/fusiontags.R')
    plot_fusion_table <- mod_fusiontags$retype_by_tag(plot_fusion_table, opt$color_by)
    plot_derivatives <- mod_fusiontags$retype_by_tag(plot_derivatives, opt$color_by)
}
# highlight the altered parts (default): the fusion graph colours each part
opt$highlight <- match.arg(tolower(opt$highlight), c("part", "part_group", "none"))
ideo_fusion_table <- plot_fusion_table   # the ideograms' chromosome colours stay by --color-by
highlighting <- opt$highlight != "none" && !is.null(result$Alteration_table) && NROW(result$Alteration_table) > 0
# which altered parts are highlighted (filter_parts() in modules/fusiontags.R)
# (preset names such as translocations, copy_number ... and key=value tags)
highlight_filter <- modules::use('modules/fusiontags.R')$highlight_filter(opt$highlight_filter)
if (highlighting) {
    mod_fusiontags <- modules::use('modules/fusiontags.R')
    hl <- mod_fusiontags$highlight_table(result$Alteration_table, opt$highlight, filter = highlight_filter)
    if (!is.null(hl)) plot_fusion_table <- hl
}

if (opt$graph) {
    `%overlaps%` <- DescTools::`%overlaps%`  # used by the graph generators
    source("cyto_graph.R"); source("plot_cyto_graph.R")
    source("cyto_graph_fusion.R"); source("plot_cyto_graph_fusion.R")
    graph_height <- function(tab) {
        n <- if (is.null(tab) || nrow(as.data.frame(tab)) == 0) 1 else length(unique(as.data.frame(tab)[, 1]))
        max(820, 320 + 28 * n)   # room for the legend under the plot
    }
    if (nrow(as.data.frame(result$Result)) > 0) {
        grDevices::png(paste0(stem, "_gainloss.png"), width=1800, height=graph_height(result$Result), res=110)
        plot_cyto_graph(result$Result, ref_list=opt$build, chromosome_pictures=opt$chromosome_pictures)
        grDevices::dev.off()
    }
    if (opt$fusions && !is.null(plot_fusion_table) && nrow(plot_fusion_table) > 0) {
        grDevices::png(paste0(stem, "_fusion.png"), width=1800, height=graph_height(plot_fusion_table), res=110)
        plot_cyto_graph_fusion(plot_fusion_table, ref_list=opt$build, chromosome_pictures=opt$chromosome_pictures)
        grDevices::dev.off()
    }
}

# breakpoint graph (with -g and -k): every new breakpoint of each clone,
# coloured by --color-by (never by the highlighted parts)
if (opt$graph && opt$breakpoints && NROW(result$Breakpoint_table) > 0) {
    source("plot_breakpoints.R")
    bp_ids <- length(unique(result$Breakpoint_table[["Sample ID"]]))
    grDevices::png(paste0(stem, "_breakpoint_graph.png"), width=1800, height=max(820, 320 + 28 * bp_ids), res=110)
    plot_breakpoint_graph(result$Breakpoint_table, ref_list = opt$build, color_key = opt$color_by)
    grDevices::dev.off()
}

cohort_lanes <- intersect(trimws(strsplit(opt$cohort_lanes, ",")[[1]]), c("loss", "gain", "fusion", "breakpoint"))
if (!length(cohort_lanes)) cohort_lanes <- c("loss", "gain", "fusion")

# gains, losses and fusions along the whole genome
if (opt$genome_profile && nrow(as.data.frame(result$Result)) > 0) {
    source("plot_genome_profile.R")
    panels <- c(if (any(c("loss", "gain") %in% cohort_lanes)) "gainloss", if ("breakpoint" %in% cohort_lanes) "breakpoint",
                if ("fusion" %in% cohort_lanes) "fusion")
    plot_genome_profile(result$Result, result$Fusion_table, result$Breakpoint_table,
                        color_key = if (is.null(opt$color_by)) "group" else opt$color_by,
                        ref_list = opt$build, n_samples = length(unique(input_m[, 1])),
                        colored_chromosomes = !opt$plain_chromosomes, panels = panels,
                        title = paste0(basename(stem), ": gains, losses and fusions across the genome"),
                        file = paste0(stem, "_genome_profile.png"))
}

if (opt$cohort_ideogram && nrow(as.data.frame(result$Result)) > 0) {
    source("plot_cohort_ideogram.R")
    cohort_mode <- switch(match.arg(opt$cohort_fusions, c("auto", "breakpoints", "segments")),
                          auto = if (highlighting) "segments" else "breakpoints",
                          breakpoints = "breakpoints", segments = "segments")
    plot_cohort_ideogram(result$Result, result$Breakpoint_table, ref_list = opt$build,
                         color_key = opt$color_by, n_samples = length(unique(input_m[, 1])),
                         fusions = cohort_mode,
                         fusion_table = result$Fusion_table,
                         # the breakpoint lane is never highlighted
                         alterations = if (highlighting && cohort_mode == "segments") result$Alteration_table else NULL,
                         highlight = if (cohort_mode == "segments") opt$highlight else "none",
                         highlight_filter = highlight_filter,
                         lanes = cohort_lanes, colored_chromosomes = !opt$plain_chromosomes,
                         title = paste0(basename(stem), ": gains, losses and ",
                                        if (cohort_mode == "breakpoints") "fusion breakpoints"
                                        else if (highlighting) "altered parts of rebuilt chromosomes" else "rebuilt chromosomes"),
                         file = paste0(stem, "_cohort_ideogram.png"))
}

if (opt$ideogram) {
    source("plot_ideogram_fusion.R")
    # clone id -> karyotype of that clone (idem/sl expanded), for the page
    # titles and the whole-set view
    kary <- clone_karyotypes(input_m[, 1], input_m[, 2])
    grDevices::pdf(paste0(stem, "_ideograms.pdf"), width=11, height=8.5)
    plot_ideogram_fusion(plot_derivatives, ideo_fusion_table, ref_list=opt$build,
                         karyotypes=kary, view=opt$view,
                         alterations = if (highlighting) result$Alteration_table else NULL,
                         highlight = opt$highlight, highlight_filter = highlight_filter)
    grDevices::dev.off()
}
