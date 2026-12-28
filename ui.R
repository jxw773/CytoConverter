#' CytoConverter Shiny User Interface
#' 
#' @description
#' This module defines the user interface for the CytoConverter Shiny web application.
#' It provides a responsive web interface for cytogenetic analysis with options for
#' text input, file upload, parameter configuration, and result visualization.
#' 
#' @details
#' The interface includes:
#' \itemize{
#'   \item a sidebar with the basic options, the downloads and a collapsed
#'     "Advanced options" menu; every part of it can be collapsed
#'   \item results (tables and graphs), each in a section that can be collapsed
#'   \item Getting Started, Error Log, FISH and About pages
#' }

# a section that can be collapsed and opened again by clicking its title
# (an HTML details element: its inputs and outputs keep working while closed)
collapsible <- function(title, ..., open = TRUE, level = 1) {
  tags$details(open = if (open) NA else NULL, class = paste0("cc-section cc-level", level),
               tags$summary(title), div(class = "cc-body", ...))
}
repo_url <- "https://github.com/jxw773/CytoConverter"

navbarPage( "CytoConverter : Cytogenetic Nomenclature to Genomic Coordinate Translator",
tabPanel("Main Page",
  fluidPage(
  tags$head(
      # Custom CSS styling for visual elements
      tags$style(HTML("
        hr {border-top: 1px solid #000000;}
        details.cc-section {margin: 6px 0 10px 0;}
        details.cc-section > summary {cursor: pointer; font-weight: 600; padding: 4px 0;}
        details.cc-section > summary {display: block; list-style: none;}
        details.cc-section > summary::-webkit-details-marker {display: none;}
        details.cc-section > summary::before {content: '\\25B8'; display: inline-block; width: 1.1em; color: #555555;}
        details.cc-section[open] > summary::before {content: '\\25BE';}
        details.cc-level1 > summary {font-size: 20px; border-bottom: 1px solid #bbbbbb;}
        details.cc-level2 > summary {font-size: 16px;}
        details.cc-level3 > summary {font-size: 14px; font-weight: normal;}
        details.cc-output > summary {font-size: 24px;}
        details.cc-section > .cc-body {padding: 6px 0 0 6px;}
        .cc-sidebar h3 {font-size: 16px; margin-top: 12px;}
        .cc-sidebar h4 {font-size: 14px;}
      ")),
      # graphs drawn while a section was closed are redrawn when it opens
      tags$script(HTML("
        document.addEventListener('toggle', function (e) {
          if (e.target.tagName === 'DETAILS' && e.target.open && window.jQuery) {
            jQuery(e.target).trigger('shown');
            jQuery(window).trigger('resize');
          }
        }, true);
      "))
    ),
    # Main application layout with sidebar and main content area
    sidebarLayout(
      
      # Sidebar panel for user inputs and parameter configuration
      sidebarPanel(class = "cc-sidebar",
      
      #### ---- basic options --------------------------------------------------
      collapsible("Basics", open = TRUE,
        # Display mode selector - choose what to show in results
        selectInput("dataset", "Display:",
                    choices = c("Both","Text","File")),
  
        # Text input field for direct karyotype entry
        textInput("text", label = h3("Text input"), value = ""),
  
        # File upload widget for batch processing
        # Accepts tab-delimited files with sample names and karyotypes
        fileInput("file", label = h3("File input"),accept=""),
        
        # Reference genome build selection
        radioButtons("radio", label = h3("Reference Build"),
                     choices = list("GRCh38" = "GRCh38", "hg19" = "hg19", "hg18" = "hg18"), 
                     selected = "GRCh38"),
        
        ##buttons for choosing fusions
        radioButtons("radio6", label = h3("Calculate fusions (BETA)"),
                     choices = list("yes" = T, "no" = F), 
                     selected = F),
        
        ##buttons for drawing karyotype ideograms of the derivative chromosomes
        ##(turns on the fusion calculation it needs)
        radioButtons("radio7", label = h3("Display Ideograms (BETA)"),
                     choices = list("yes" = T, "no" = F), 
                     selected = F),
        
        ##what each ideogram page shows; the whole set needs a chromosome
        ##count, so a segment such as del(5)(q13q33) falls back to involved
        conditionalPanel(
          condition = "input.radio7 == 'TRUE'",
          radioButtons("radio9", label = h4("Ideogram view"),
                       choices = list("involved chromosomes and derivatives" = "involved",
                                      "derivative chromosomes only" = "derivatives",
                                      "whole chromosome set per clone (not for segments)" = "full"),
                       selected = "involved")
        ),
        
        ##cohort summaries: cohort ideogram and changes per chromosome
        radioButtons("cohortsummary", label = h3("Display Cohort Summaries (genome profile, cohort ideogram)"),
                     choices = list("yes" = T, "no" = F),
                     selected = F),
        
        ##highlight the altered parts of the rebuilt chromosomes (default)
        radioButtons("highlight", label = h3("Highlight altered parts of rebuilt chromosomes"),
                     choices = list("yes, by part (translocated, foreign, deleted ...)" = "part",
                                    "yes, by part group (translocated, inserted, rearranged, multiplied, deleted)" = "part_group",
                                    "no, colour whole chromosomes" = "none"),
                     selected = "part"),
        fluidRow(column(3, verbatimTextOutput("value")))
      ),
      
      #### ---- advanced options (collapsed) ------------------------------------
      collapsible("Advanced options", open = FALSE,
        
        collapsible("Fusion tags and highlight filter", open = TRUE, level = 2,
          ##fusion tags (rules, colours) and the highlight filter in one place:
          ##the tag rules decide which filter options there are
          p("The tag rules name every alteration; the highlight filter picks which tagged parts and chromosomes the graphs and ideograms highlight (the rest is drawn in grey; breakpoints are never highlighted).",
            style = "color:#666666"),
          collapsible("Tag rules and colours (BETA)", open = FALSE, level = 3,
            fileInput("tagrules", "Add your own tag rules (TSV: rule, match, key, value, description)",
                      accept = c(".tsv", ".txt", "text/tab-separated-values")),
            fileInput("tagcolors", "Graph colours (TSV: key, value, color)",
                      accept = c(".tsv", ".txt", "text/tab-separated-values")),
            actionButton("resettags", "Reset to default rules and colours"),
            br(), br()
          ),
          uiOutput("colorby_ui"),
          conditionalPanel(
            condition = "input.highlight != 'none'",
            selectInput("highlightpreset", label = "Highlight",
                        choices = list("Altered parts" = list(
                                         "every altered part" = "all",
                                         "translocations (balanced and unbalanced)" = "translocations",
                                         "balanced translocations" = "balanced",
                                         "unbalanced changes (material gained or lost)" = "unbalanced",
                                         "copy number changes (deleted and multiplied)" = "copy_number",
                                         "deletions" = "deletions",
                                         "duplications, triplications, isochromosomes" = "multiplied",
                                         "material from other chromosomes" = "foreign",
                                         "insertions" = "insertions",
                                         "inversions" = "inversions"),
                                       "Whole chromosomes (qualitative changes)" = list(
                                         "rings, dicentric, tricentric, isochromosomes, fragments, neocentromeres" = "qualitative",
                                         "ring chromosomes" = "rings",
                                         "dicentric and tricentric chromosomes" = "dicentrics",
                                         "isochromosomes" = "isochromosomes",
                                         "acentric fragments" = "fragments",
                                         "neocentromeres" = "neocentromeres"),
                                       "Other" = list("my own choice (every tag in the rules)" = "custom")),
                        selected = "all"),
            conditionalPanel(
              condition = "input.highlightpreset == 'custom'",
              uiOutput("highlightchoices_ui")
            ),
            h5("Filter in use"),
            uiOutput("filter_summary")
          ),
          br(),
          downloadButton("downloadTagDoc", "Download Tag Lookup Document"),
          br(), br(),
          downloadButton("downloadTagRules", "Download Tag Rules in Use"),
          br(), br(),
          downloadButton("downloadFilteredParts", "Download Highlighted Parts")
        ),
        
        collapsible("Analysis", open = TRUE, level = 2,
          # Constitutional analysis mode toggle
          radioButtons("radio2", label = h3("Include Constitutional Changes"),
                       choices = list("yes" = T, "no" = F), 
                       selected = T),
          # what gains and losses are counted against
          radioButtons("ploidybase", label = h3("Gains and losses against"),
                       choices = list("2n (every extra set is a gain)" = "2n",
                                      "the sample's own ploidy (92,XXXX has none)" = "sample"),
                       selected = "2n"),
          # Ploidy estimation option
          radioButtons("radio3", label = h3("Estimate Ploidy"),
                       choices = list("yes" = T, "no" = F), 
                       selected = T),
          # Uncertainty handling for ambiguous notation
          radioButtons("radio4", label = h3("Estimate ? Uncertainties"),
                       choices = list("yes" = T, "no" = F), 
                       selected = F),
          ##mixed methods (karyotype.ish.arr) and microarray-format input
          radioButtons("radio8", label = h3("Mixed Methods: karyotype, FISH, microarray (BETA)"),
                       choices = list("auto (when detected)" = "auto", "yes" = "yes", "no" = "no"), 
                       selected = "auto"),
          ##which band of a range such as q21-32 to use
          radioButtons("radio10", label = h3("Band ranges (e.g. q21-32)"),
                       choices = list("first band (q21)" = "first", "second band (q32)" = "second"),
                       selected = "first"),
          ##table of the new chromosome breakpoints made by each karyotype
          radioButtons("radio11", label = h3("Breakpoint table (BETA)"),
                       choices = list("yes" = T, "no" = F),
                       selected = F)
        ),
        
        collapsible("Graphs", open = TRUE, level = 2,
          ##buttons for displaying normal values in graphs
          radioButtons("radio5", label = h3("Display Normal Karyotypes in Graph (BETA)"),
                       choices = list("yes" = T, "no" = F), 
                       selected = F),
          ##banded chromosome pictures along the graph axes
          radioButtons("chrompics", label = h3("Chromosome Pictures on Graphs"),
                       choices = list("yes" = T, "no" = F),
                       selected = F),
          radioButtons("cohortfusions", label = h4("Cohort ideogram fusions"),
                       choices = list("altered parts or breakpoints (follows highlighting)" = "auto",
                                      "breakpoints" = "breakpoints", "whole sections (segments)" = "segments"),
                       selected = "auto"),
          checkboxGroupInput("cohortlanes", label = h4("Cohort summaries show"),
                             choices = list("losses" = "loss", "gains" = "gain", "fusions" = "fusion", "breakpoints" = "breakpoint"),
                             selected = c("loss", "gain", "fusion"), inline = TRUE),
          radioButtons("coloredchrs", label = h4("Chromosomes in cohort summaries"),
                       choices = list("each in its own colour" = T, "grey bands" = F),
                       selected = T, inline = TRUE)
        ),
        
        collapsible("Your own build and FISH lists", open = FALSE, level = 2,
          ##your own build, gene list and probe list (this session only)
          fileInput("buildfile", "Your own build (cytoBand file: chrom, start, end, band, stain)"),
          fileInput("genelist", "FISH gene list (symbol, chr, start, end; optional band, aliases)"),
          radioButtons("genelistmode", label = NULL, inline = TRUE,
                       choices = list("append to the default list" = "append", "replace it" = "replace"), selected = "append"),
          fileInput("probelist", "FISH probe list (probe, kind, target, note)"),
          radioButtons("probelistmode", label = NULL, inline = TRUE,
                       choices = list("append to the default list" = "append", "replace it" = "replace"), selected = "append"),
          actionButton("resetlists", "Back to default build and lists")
        ),
        
        collapsible("Clustering (BETA)", open = FALSE, level = 2,
          ##cluster the samples on their gains, losses and rebuilt chromosomes
          p(strong("Warning: clustering may use a lot of memory and time with many samples."),
            "For large cohorts run it on your own machine (run_cluster_example() or cluster_example.R, see GitHub).",
            style = "color:#a33a1a"),
          checkboxGroupInput("clusterfeatures", "Cluster on",
                             choices = list("gains and losses" = "gainloss",
                                            "rebuilt chromosomes (needs fusions)" = "fusion_table",
                                            "breakpoints (every new breakpoint; needs fusions)" = "fusion"),
                             selected = "gainloss"),
          radioButtons("clusteralgo", "Algorithm",
                       choices = list("hierarchical (Ward)" = "hierarchical", "k-means" = "kmeans", "PAM (k-medoids)" = "pam"),
                       selected = "hierarchical"),
          numericInput("clusterk", "Number of clusters", value = 3, min = 2, max = 30, step = 1),
          numericInput("clusterbin", "Bin size (Mb)", value = 5, min = 1, max = 50, step = 1),
          fileInput("clustergroups", "Sample groups (optional TSV with a header: sample id, then one or more group columns, e.g. cancer type)",
                    accept = c(".tsv", ".txt", "text/tab-separated-values")),
          p("Groups are drawn as colour strips beside the heatmap and compared with the clusters (first group column).",
            style = "color:#666666; font-size:12px"),
          actionButton("runcluster", "Run clustering"),
          br(), br(),
          downloadButton("downloadClusters", "Download Cluster Assignments"),
          br(), br(),
          downloadButton("downloadClusterHeatmap", "Download Cluster Heatmap")
        )
      ),
      
      #### ---- downloads ------------------------------------------------------
      collapsible("Downloads", open = TRUE,
        downloadButton("downloadData", "Download Results"),
        br(), br(),
        downloadButton("downloadStatus", "Download Reading Status"),
        br(), br(),
        downloadButton("downloadErrorLog", "Download Error Log"),
        br(), br(),
        downloadButton("downloadFusionData", "Download Fusion Results"),
        br(), br(),
        downloadButton("downloadAlterations", "Download Altered Parts"),
        br(), br(),
        downloadButton("downloadFusionErrorLog", "Download Fusion Error Log"),
        br(), br(),
        downloadButton("downloadIdeograms", "Download Ideograms (PDF)"),
        br(), br(),
        downloadButton("downloadBreakpoints", "Download Breakpoints"),
        br(), br(),
        downloadButton("downloadFishData", "Download FISH Results"),
        br(), br(),
        downloadButton("downloadCohortIdeogram", "Download Cohort Ideogram (gains, losses, fusions)"),
        br(), br(),
        downloadButton("downloadGenomeProfile", "Download Genome Profile (gains, losses, fusions)")
      ),
      
      #### ---- instructions (collapsed) ----------------------------------------
      collapsible("Instructions", open = FALSE,
       "1. Program accepts a single karyotype in the 'Text input' box or a tab-delimited UTF-8 encoded text file with sample name in column 1 and karyotype in column 2 in the 'File input' box. An example of a file input and output, in UTF-8 encoding, is shown below:",
       br(), br(),
       "ABC\t46,XY,der(1;19)(q10;p10)",
       br(),
       "DEF\t47,XX,+der(10)t(10;21)(p13;q21)",
       br(),
       "P10\t47,X,+X[30]/48,XX,+7,+9[50]",
       br(), br(),
       downloadButton("downloadExample", "Download File Input Example"),
       downloadButton("downloadResultExample", "Download File Output Example"),
       br(), br(),
       "2. Program returns a text tab-delimited file that can be downloaded using the 'Download Results' button, and an error log that can be viewed under the tab 'Error Log' and downloaded using the 'Download Error Log' button. The results are presented in a table with the sample name (adding '_n' to the sample name for gains/losses present in the nth clone in the karyotype), beginning coordinate, ending coordinate, whether the region was lost or gained, and number of cells present of a clone out of the total number of cells in a sample with that gain or loss, if that information is provided in the input karyotype. The sample name is given as 'sample' if the sample name is not provided. The error log contains the sample name_n, karyotype, and the issue or warning encountered while parsing the karyotype." ,
       br(), br(),
       "3. Please be patient with results generated from large input files-it may take while after file is uploaded for table to be generated.",
       br(), br(),
       "4. Check error log after table has been generated.",
       br(), br(),
       "5. Application will disconnect if inactive for a period of time.",
       br(), br(),
       "6. To run CytoConverter on your own machine, see the ",
       a("Getting Started guide on GitHub.", href = paste0(repo_url, "#running-cytoconverter"), target = "_blank")
      )
      ),
      
      mainPanel (

        ##text output
        conditionalPanel(
        condition = "(input.dataset == 'Text'||input.dataset == 'Both') && input.text != ''",
        tags$details(open = NA, class = "cc-section cc-output", tags$summary("Text Result"), div(class = "cc-body",
        ##indicates error in text output
        conditionalPanel(
          condition = "output.nonemptyerrorlogstring",
          br(),
          p("Please Check Error Log",style="color:red"),
          br()
        ),
        uiOutput("statussummary"),
        collapsible("Reading status", open = TRUE, level = 2, tableOutput("statustable")),
        collapsible("Table", open = TRUE, level = 2, tableOutput("table")),
        collapsible("Graph", open = TRUE, level = 2,
        plotOutput("singleplot", height="500px",width="1200px",
                               click = "plot_click",  # Equiv, to click=clickOpts(id="plot_click")
                               hover = hoverOpts(id = "plot_hover", delayType = "throttle"),
                               brush = brushOpts(id = "plot_brush")))
        ))
        ),

        ##table output
        conditionalPanel(
        condition = "(input.dataset == 'File'||input.dataset == 'Both') && output.fileUploaded",
        tags$details(open = NA, class = "cc-section cc-output", tags$summary("File Result"), div(class = "cc-body",
        ##indicates error in table output
        conditionalPanel(
          condition = "output.nonemptyerrorlogfile" ,
          br(),
          p("Please Check Error Log",style="color:red"),
          br()
        ),
        uiOutput("statusfilesummary"),
        collapsible("Reading status", open = FALSE, level = 2,
                    p("Clones that need a look come first.", style = "color:#666666"),
                    tableOutput("statusfiletable")),
        collapsible("Table", open = TRUE, level = 2, tableOutput("filetable")),
        collapsible("Graph", open = TRUE, level = 2,
        plotOutput("tableplot", height="800px",width="1200px",
                   click = "plot_click",  # Equiv, to click=clickOpts(id="plot_click")
                   hover = hoverOpts(id = "plot_hover", delayType = "throttle"),
                   brush = brushOpts(id = "plot_brush")))
        )),
        value="File Result"
        ),
        
       ##text output fusions
       conditionalPanel(
         condition = "(input.dataset == 'Text'||input.dataset == 'Both') && input.text != '' && input.radio6 == 'TRUE'",
         tags$details(open = NA, class = "cc-section cc-output", tags$summary("Text Result Fusion"), div(class = "cc-body",
         ##indicates error in text output
         conditionalPanel(
           condition = "output.nonemptyerrorlogstring",
           br(),
           p("Please Check Error Log",style="color:red"),
           br()
         ),
         collapsible("Table", open = TRUE, level = 2, tableOutput("fusiontable")),
         collapsible("Graph", open = TRUE, level = 2,
         plotOutput("singleplot_fus", height="700px",width="1200px",
                    click = "plot_click",  # Equiv, to click=clickOpts(id="plot_click")
                    hover = hoverOpts(id = "plot_hover", delayType = "throttle"),
                    brush = brushOpts(id = "plot_brush")))
         ))
       ),
       
       ##table output fusions
       conditionalPanel(
         condition = "(input.dataset == 'File'||input.dataset == 'Both') && output.fileUploaded && input.radio6 == 'TRUE'",
         tags$details(open = NA, class = "cc-section cc-output", tags$summary("File Result Fusion"), div(class = "cc-body",
         ##indicates error in table output
         conditionalPanel(
           condition = "output.nonemptyerrorlogfile" ,
           br(),
           p("Please Check Error Log",style="color:red"),
           br()
         ),
         collapsible("Table", open = TRUE, level = 2, tableOutput("fusionfiletable")),
         collapsible("Graph", open = TRUE, level = 2,
         plotOutput("tableplot_fus", height="900px",width="1200px",
                    click = "plot_click",  # Equiv, to click=clickOpts(id="plot_click")
                    hover = hoverOpts(id = "plot_hover", delayType = "throttle"),
                    brush = brushOpts(id = "plot_brush")))
         )),
         value="File Result"
       ),
       
       ##breakpoint table
       conditionalPanel(
         condition = "input.radio11 == 'TRUE' && ((input.dataset != 'File' && input.text != '') || ((input.dataset == 'File' || input.dataset == 'Both') && output.fileUploaded))",
         tags$details(open = NA, class = "cc-section cc-output", tags$summary("New Chromosome Breakpoints"),
                      div(class = "cc-body",
                          collapsible("Table", open = TRUE, level = 2, tableOutput("breakpointtable")),
                          collapsible("Breakpoint graph", open = TRUE, level = 2,
                                      plotOutput("breakpointgraph", height = "auto", width = "1200px"))))
       ),
       
       ##cohort summaries: cohort ideogram and changes per chromosome
       conditionalPanel(
         condition = "input.cohortsummary == 'TRUE' && ((input.dataset != 'File' && input.text != '') || ((input.dataset == 'File' || input.dataset == 'Both') && output.fileUploaded))",
         tags$details(open = NA, class = "cc-section cc-output", tags$summary("Cohort Summary"), div(class = "cc-body",
           collapsible("Gains, losses and fusions across the genome", open = TRUE, level = 2,
                       p("Hover over the graph for the band and the percentages of samples altered there.", style = "color:#666666"),
                       div(style = "position:relative",
                           plotOutput("genomeprofile", height = "820px", width = "1300px",
                                      hover = hoverOpts("profile_hover", delay = 60, delayType = "throttle")),
                           uiOutput("profile_tip"))),
           collapsible("Cohort ideogram", open = TRUE, level = 2,
                       p("Hover over a chromosome for the band and the percentages of samples altered there.", style = "color:#666666"),
                       div(style = "position:relative",
                           plotOutput("cohortideogram", height = "920px", width = "1300px",
                                      hover = hoverOpts("cohort_hover", delay = 60, delayType = "throttle")),
                           uiOutput("cohort_tip")))
         ))
       ),
       
       ##clustering (runs only when asked, from Advanced options)
       conditionalPanel(
         condition = "input.runcluster > 0",
         tags$details(open = NA, class = "cc-section cc-output", tags$summary("Clustering"), div(class = "cc-body",
           collapsible("Heatmap", open = TRUE, level = 2, imageOutput("clusterheatmap", height = "auto")),
           collapsible("Clusters by group", open = TRUE, level = 2,
                       uiOutput("clustergroupnote"), tableOutput("clustergrouptable")),
           collapsible("Cluster assignments", open = FALSE, level = 2, tableOutput("clustertable"))
         ))
       ),
       
       ##FISH (ish) results decoded from probe and gene names
       conditionalPanel(
         condition = "(input.dataset == 'Text'||input.dataset == 'Both') && input.text != ''",
         tags$details(open = NA, class = "cc-section cc-output", tags$summary("Text FISH Results"), div(class = "cc-body",
           p("Each FISH probe signal from the ish or nuc ish part of a karyotype, with the probe resolved to a gene and to coordinates in the selected reference build."),
           tableOutput("fishtable")))
       ),
       conditionalPanel(
         condition = "(input.dataset == 'File'||input.dataset == 'Both') && output.fileUploaded",
         tags$details(open = NA, class = "cc-section cc-output", tags$summary("File FISH Results"), div(class = "cc-body",
           tableOutput("fishfiletable")))
       ),
       
       ##text output ideograms
       conditionalPanel(
         condition = "(input.dataset == 'Text'||input.dataset == 'Both') && input.text != '' && input.radio7 == 'TRUE'",
         tags$details(open = NA, class = "cc-section cc-output", tags$summary("Text Result Ideograms"), div(class = "cc-body",
         uiOutput("ideogram_pick_text"),
         plotOutput("ideogram_text", height="760px", width="100%")
         ))
       ),
       
       ##file output ideograms
       conditionalPanel(
         condition = "(input.dataset == 'File'||input.dataset == 'Both') && output.fileUploaded && input.radio7 == 'TRUE'",
         tags$details(open = NA, class = "cc-section cc-output", tags$summary("File Result Ideograms"), div(class = "cc-body",
         uiOutput("ideogram_pick_file"),
         plotOutput("ideogram_file", height="760px", width="100%")
         ))
       )
      
      )
      )
    )
  ),
##error log
tabPanel("Error Log",

           mainPanel(
             conditionalPanel(
               condition = "(input.dataset == 'Text'||input.dataset == 'Both') && input.text != ''",
               collapsible("Text Error Log", open = TRUE, tableOutput("tablelog"))
             ),
             
             conditionalPanel(
               condition = "(input.dataset == 'File'||input.dataset == 'Both') && output.fileUploaded",
               collapsible("File Error Log", open = TRUE, tableOutput("filetablelog"))
             ),
             
             ##for fusions
             conditionalPanel(
               condition = "(input.dataset == 'Text'||input.dataset == 'Both') && input.text != ''",
               collapsible("Text Fusion Error Log", open = TRUE, tableOutput("fusiontablelog"))
             ),
             
             conditionalPanel(
               condition = "(input.dataset == 'File'||input.dataset == 'Both') && output.fileUploaded",
               collapsible("File Fusion Error Log", open = TRUE, tableOutput("fusionfiletablelog"))
             )
           )
),
tabPanel("About",
         mainPanel(
           h3("Description"),
           p("CytoConverter translates cytogenetic nomenclature (ISCN karyotypes) into genomic coordinates. It reports the net gain and loss of material relative to a normal karyotype for each clone, in the reference build you choose (GRCh38 by default, or hg19, hg18 or your own cytoBand file)."),
           p("Beyond gains and losses it can rebuild each abnormal chromosome segment by segment (fusions), tag and highlight what changed in it (translocated, inserted, inverted, duplicated or deleted material), draw karyotype ideograms and cohort summaries, decode FISH (ish) probe results, and read mixed results that combine a karyotype with FISH or microarray findings."),
           p("Read about the method in ",
             a("CytoConverter: a web-based tool to convert karyotypes to genomic coordinates (BMC Bioinformatics, 2019).",
               href = "https://bmcbioinformatics.biomedcentral.com/articles/10.1186/s12859-019-3062-4", target = "_blank")),
           h3("Getting started"),
           tags$ol(
             tags$li("Type one karyotype in 'Text input', or upload a tab-delimited UTF-8 file with the sample name in column 1 and the karyotype in column 2 in 'File input'."),
             tags$li("Choose the reference build. Gains and losses appear on the Main Page, with FISH (ish) results below them when the karyotype has any."),
             tags$li("Turn on fusions, ideograms or cohort summaries under Basics; other settings are under 'Advanced options'. Click any section title to open or close it."),
             tags$li("Check the Error Log tab, then use the download buttons.")
           ),
           p("To run CytoConverter on your own machine, see the ",
             a("Getting Started guide on GitHub", href = paste0(repo_url, "#running-cytoconverter"), target = "_blank"), "."),
           h3("Known issues"),
           tags$ul(
             tags$li("Karyotypes should follow the ISCN. Some deviations are accepted (e.g. 46XX, +7; ~ written as -; any letter case; extra spaces), but results can be wrong when the nomenclature departs far from it."),
             tags$li("Counting of chromosomes, and so ploidy, is less reliable when the karyotype has question marks or does not follow the ISCN; read haploidy or polyploidy with caution."),
             tags$li("Derivative chromosomes from rearrangements between two copies of the same chromosome are marked by underlining in the ISCN, which plain text cannot show; these may give errors."),
             tags$li("An overall count of abnormalities per chromosome is not kept, so write 48,XX,+del(8)(p11),dup(8)(q20)x2 rather than 48,XX,del(8)(p11),dup(8)(q20)x2."),
             tags$li("Fusion analysis, ideograms, tags and mixed methods are in beta. FISH probe names that cannot be resolved are listed in the error log.")
           ),
           h3("Contact Information"),
           "cytoconverter@gmail.com",
           h3("Source code"),
           a("CytoConverter on GitHub", href = repo_url, target = "_blank")
           )
         )

)
