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
#'   \item Input options (text entry and file upload)
#'   \item Parameter configuration (reference genome, analysis options)
#'   \item Results display (tables and visualizations)  
#'   \item Help documentation and examples
#' }

navbarPage( "CytoConverter : Cytogenetic Nomenclature to Genomic Coordinate Translator",
tabPanel("Main Page",
  fluidPage(
  tags$head(
      # Custom CSS styling for visual elements
      tags$style(HTML("hr {border-top: 1px solid #000000;}"))
    ),
    # Main application layout with sidebar and main content area
    sidebarLayout(
      
      # Sidebar panel for user inputs and parameter configuration
      sidebarPanel(
        # Display mode selector - choose what to show in results
        selectInput("dataset", "Display:",
                    choices = c("Both","Text","File")),
  
        # Text input field for direct karyotype entry
        # Users can type karyotypes directly for quick analysis
        textInput("text", label = h3("Text input"), value = ""),
  
        # File upload widget for batch processing
        # Accepts tab-delimited files with sample names and karyotypes
        fileInput("file", label = h3("File input"),accept=""),
       
        
        # Reference genome build selection
        # Different builds have different cytoband coordinates
        radioButtons("radio", label = h3("Reference Build"),
                     choices = list("GRCh38" = "GRCh38", "hg19" = "hg19", "hg18" = "hg18"), 
                     selected = "GRCh38"),
        
        ##your own build, gene list and probe list (this session only)
        fileInput("buildfile", "Or your own build (cytoBand file: chrom, start, end, band, stain)"),
        fileInput("genelist", "FISH gene list (symbol, chr, start, end; optional band, aliases)"),
        radioButtons("genelistmode", label = NULL, inline = TRUE,
                     choices = list("append to the default list" = "append", "replace it" = "replace"), selected = "append"),
        fileInput("probelist", "FISH probe list (probe, kind, target, note)"),
        radioButtons("probelistmode", label = NULL, inline = TRUE,
                     choices = list("append to the default list" = "append", "replace it" = "replace"), selected = "append"),
        actionButton("resetlists", "Back to default build and lists"),
        
        # Constitutional analysis mode toggle
        # Affects how chromosomal aberrations are interpreted
        radioButtons("radio2", label = h3("Include Constitutional Changes"),
                     choices = list("yes" = T, "no" = F), 
                     selected = T),
        
        # Ploidy estimation option
        # Enables automatic detection of ploidy levels from karyotype
        radioButtons("radio3", label = h3("Estimate Ploidy"),
                     choices = list("yes" = T, "no" = F), 
                     selected = T),
        
        # Uncertainty handling for ambiguous notation
        # Determines how to handle ? marks in karyotype descriptions
        radioButtons("radio4", label = h3("Estimate ? Uncertainties"),
                     choices = list("yes" = T, "no" = F), 
                     selected = F),
        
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
        
        ##mixed methods (karyotype.ish.arr) and microarray-format input
        radioButtons("radio8", label = h3("Mixed Methods: karyotype, FISH, microarray (BETA)"),
                     choices = list("auto (when detected)" = "auto", "yes" = "yes", "no" = "no"), 
                     selected = "auto"),
        
        ##table of the new chromosome breakpoints made by each karyotype
        radioButtons("radio11", label = h3("Breakpoint table (BETA)"),
                     choices = list("yes" = T, "no" = F),
                     selected = F),
        
        ##fusion tags: the user's own rules, colour by a tag key, lookup document
        conditionalPanel(
          condition = "input.radio6 == 'TRUE' || input.radio7 == 'TRUE' || input.radio11 == 'TRUE'",
          h3("Fusion tags (BETA)"),
          fileInput("tagrules", "Add your own tag rules (TSV: rule, match, key, value, description)",
                    accept = c(".tsv", ".txt", "text/tab-separated-values")),
          fileInput("tagcolors", "Graph colours (TSV: key, value, color)",
                    accept = c(".tsv", ".txt", "text/tab-separated-values")),
          actionButton("resettags", "Reset to default rules and colours"),
          br(), br(),
          uiOutput("colorby_ui"),
          downloadButton("downloadTagDoc", "Download Tag Lookup Document"),
          br(), br(),
          downloadButton("downloadTagRules", "Download Tag Rules in Use")
        ),
        
        ##which band of a range such as q21-32 to use
        radioButtons("radio10", label = h3("Band ranges (e.g. q21-32)"),
                     choices = list("first band (q21)" = "first", "second band (q32)" = "second"),
                     selected = "first"),
        
        ##buttons for displaying normal values in graphs
        radioButtons("radio5", label = h3("Display Normal Karyotypes in Graph (BETA)"),
                     choices = list("yes" = T, "no" = F), 
                     selected = F),
        
        ##highlight the altered parts of the rebuilt chromosomes (default)
        radioButtons("highlight", label = h3("Highlight altered parts of rebuilt chromosomes"),
                     choices = list("yes, by part (translocated, foreign, deleted ...)" = "part",
                                    "yes, by part group (translocated, inserted, rearranged, multiplied, deleted)" = "part_group",
                                    "no, colour whole chromosomes" = "none"),
                     selected = "part"),
        ##which altered parts to highlight (the others are drawn as original material)
        selectInput("highlightpreset", label = "Highlight filter",
                    choices = list("every altered part" = "all",
                                   "translocations (balanced and unbalanced)" = "translocations",
                                   "balanced translocations" = "balanced",
                                   "unbalanced changes (material gained or lost)" = "unbalanced",
                                   "copy number changes (deleted and multiplied)" = "copy_number",
                                   "deletions" = "deletions",
                                   "duplications, triplications, isochromosomes" = "multiplied",
                                   "material from other chromosomes" = "foreign",
                                   "insertions" = "insertions",
                                   "inversions" = "inversions",
                                   "my own choice (tick boxes below)" = "custom"),
                    selected = "all"),
        checkboxGroupInput("highlightparts", label = "Parts to highlight with my own choice (the rest of the chromosome is drawn in grey; not used for breakpoints)",
                           choices = list("translocated, balanced translocation" = "translocated_balanced",
                                          "translocated, unbalanced translocation" = "translocated_unbalanced",
                                          "other foreign material (insertion, dicentric ...)" = "foreign",
                                          "deleted material" = "deleted",
                                          "unknown material" = "unknown",
                                          "inverted" = "inverted",
                                          "duplicated" = "duplicated", "triplicated" = "triplicated",
                                          "quadruplicated" = "quadruplicated", "amplified (5+ copies)" = "amplified"),
                           selected = c("translocated_balanced", "translocated_unbalanced", "foreign", "deleted", "unknown", "inverted",
                                        "duplicated", "triplicated", "quadruplicated", "amplified")),

        ##banded chromosome pictures along the graph axes
        radioButtons("chrompics", label = h3("Chromosome Pictures on Graphs"),
                     choices = list("yes" = T, "no" = F),
                     selected = F),
        hr(),
        fluidRow(column(3, verbatimTextOutput("value"))),
  
        ##download data button
       
        downloadButton("downloadData", "Download Results"),
       br(),
       br(),
        downloadButton("downloadErrorLog", "Download Error Log"),
       br(),
       br(),
 
       downloadButton("downloadFusionData", "Download Fusion Results"),
       br(),
       br(),
       downloadButton("downloadAlterations", "Download Altered Parts"),
       br(),
       br(),
       downloadButton("downloadFusionErrorLog", "Download Fusion Error Log"),
       br(),
       br(),
       downloadButton("downloadIdeograms", "Download Ideograms (PDF)"),
       br(),
       br(),
       downloadButton("downloadBreakpoints", "Download Breakpoints"),
       br(),
       br(),
       radioButtons("cohortfusions", label = h4("Cohort ideogram fusions"),
                    choices = list("altered parts or breakpoints (follows highlighting)" = "auto",
                                   "breakpoints" = "breakpoints", "whole sections (segments)" = "segments"),
                    selected = "auto"),
       downloadButton("downloadCohortIdeogram", "Download Cohort Ideogram (gains, losses, fusions)"),
       downloadButton("downloadFishData", "Download FISH Results"),
       br(),
       br(),
       
       hr(),
       h3("Instructions"),
       "1. Program accepts a single karyotype in the 'Text input' box or a tab-delimited UTF-8 encoded text file with sample name in column 1 and karyotype in column 2 in the 'File input' box. An example of a file input and output, in UTF-8 encoding, is shown below:",
       
       br(),
       br(),
       "ABC\t46,XY,der(1;19)(q10;p10)",
       br(),
       "DEF\t47,XX,+der(10)t(10;21)(p13;q21)",
       br(),
       "P10\t47,X,+X[30]/48,XX,+7,+9[50]",
       
       br(),
       br(),
       downloadButton("downloadExample", "Download File Input Example"),
       downloadButton("downloadResultExample", "Download File Output Example"),
       br(),
       br(),
       "2. Program returns a text tab-delimited file that can be downloaded using the 'Download Results' button, and an error log that can be viewed under the tab 'Error Log' and downloaded using the 'Download Error Log' button. The results are presented in a table with the sample name (adding '_n' to the sample name for gains/losses present in the nth clone in the karyotype), beginning coordinate, ending coordinate, whether the region was lost or gained, and number of cells present of a clone out of the total number of cells in a sample with that gain or loss, if that information is provided in the input karyotype. The sample name is given as 'sample' if the sample name is not provided. The error log contains the sample name_n, karyotype, and the issue or warning encountered while parsing the karyotype." ,
       
       br(),
       br(),
       "3. Please be patient with results generated from large input files-it may take while after file is uploaded for table to be generated.",
       br(),
       br(),
       "4. Check error log after table has been generated.",
       br(),
       br(),
       "5. Application will disconnect if inactive for a period of time.",
       br(),
       br(),
       "6. If the user wishes to download the script for use on their own machine, the download link for the program is provided",
       a("here.",href="https://github.com/jxw773/CytoConverter")
       

       ),
      
      mainPanel (

        ##text output
        conditionalPanel(
        condition = "(input.dataset == 'Text'||input.dataset == 'Both') && input.text != ''",
        headerPanel("Text Result"),
        br(),
        ##indicates error in text output
        conditionalPanel(
          condition = "output.nonemptyerrorlogstring",
          br(),
          p("Please Check Error Log",style="color:red"),
          br()
        ),
        
        tableOutput("table"),
       
        plotOutput("singleplot", height="500px",width="1200px",
                               click = "plot_click",  # Equiv, to click=clickOpts(id="plot_click")
                               hover = hoverOpts(id = "plot_hover", delayType = "throttle"),
                               brush = brushOpts(id = "plot_brush"))
        
        
        ),
    
        

        ##table output
        conditionalPanel(
        condition = "(input.dataset == 'File'||input.dataset == 'Both') && output.fileUploaded",
        
        headerPanel("File Result"),
        
        ##indicates error in table output
       conditionalPanel(
          condition = "output.nonemptyerrorlogfile" ,
          br(),
          p("Please Check Error Log",style="color:red"),
          br()
        ),
        
        tableOutput("filetable"),
        plotOutput("tableplot", height="800px",width="1200px",
                   click = "plot_click",  # Equiv, to click=clickOpts(id="plot_click")
                   hover = hoverOpts(id = "plot_hover", delayType = "throttle"),
                   brush = brushOpts(id = "plot_brush")),
        value="File Result"
        ),
        
       ##text output fusions
       conditionalPanel(
         condition = "(input.dataset == 'Text'||input.dataset == 'Both') && input.text != '' && input.radio6 == 'TRUE'",
         headerPanel("Text Result Fusion"),
         br(),
         ##indicates error in text output
         conditionalPanel(
           condition = "output.nonemptyerrorlogstring",
           br(),
           p("Please Check Error Log",style="color:red"),
           br()
         ),
         
         tableOutput("fusiontable"),
         
         plotOutput("singleplot_fus", height="500px",width="1200px",
                    click = "plot_click",  # Equiv, to click=clickOpts(id="plot_click")
                    hover = hoverOpts(id = "plot_hover", delayType = "throttle"),
                    brush = brushOpts(id = "plot_brush"))
         
         
       ),
       
       ##table output fusions
       conditionalPanel(
         condition = "(input.dataset == 'File'||input.dataset == 'Both') && output.fileUploaded && input.radio6 == 'TRUE'",
         
         headerPanel("File Result Fusion"),
         
         ##indicates error in table output
         conditionalPanel(
           condition = "output.nonemptyerrorlogfile" ,
           br(),
           p("Please Check Error Log",style="color:red"),
           br()
         ),
         
         tableOutput("fusionfiletable"),
         plotOutput("tableplot_fus", height="800px",width="1200px",
                    click = "plot_click",  # Equiv, to click=clickOpts(id="plot_click")
                    hover = hoverOpts(id = "plot_hover", delayType = "throttle"),
                    brush = brushOpts(id = "plot_brush")),
         value="File Result"
       ),
       
       ##breakpoint table
       conditionalPanel(
         condition = "input.radio11 == 'TRUE' && ((input.dataset != 'File' && input.text != '') || ((input.dataset == 'File' || input.dataset == 'Both') && output.fileUploaded))",
         headerPanel("New Chromosome Breakpoints"),
         br(),
         tableOutput("breakpointtable")
       ),
       
       ##text output ideograms
       conditionalPanel(
         condition = "(input.dataset == 'Text'||input.dataset == 'Both') && input.text != '' && input.radio7 == 'TRUE'",
         headerPanel("Text Result Ideograms"),
         br(),
         uiOutput("ideogram_pick_text"),
         plotOutput("ideogram_text", height="760px", width="100%")
       ),
       
       ##file output ideograms
       conditionalPanel(
         condition = "(input.dataset == 'File'||input.dataset == 'Both') && output.fileUploaded && input.radio7 == 'TRUE'",
         headerPanel("File Result Ideograms"),
         br(),
         uiOutput("ideogram_pick_file"),
         plotOutput("ideogram_file", height="760px", width="100%")
       )
      
      )
      )
    
    
      
    )
  ),
##something about here is messing code up 
##error log
tabPanel("Error Log",

           mainPanel(
             conditionalPanel(
               condition = "(input.dataset == 'Text'||input.dataset == 'Both') && input.text != ''",
               headerPanel("Text Error Log"),
               tableOutput("tablelog")
             ),
             
             conditionalPanel(
               condition = "(input.dataset == 'File'||input.dataset == 'Both') && output.fileUploaded",
               headerPanel("File Error Log"),
               tableOutput("filetablelog")
             ),
             
             ##for fusions
             conditionalPanel(
               condition = "(input.dataset == 'Text'||input.dataset == 'Both') && input.text != ''",
               headerPanel("Text Fusion Error Log"),
               tableOutput("fusiontablelog")
             ),
             
             conditionalPanel(
               condition = "(input.dataset == 'File'||input.dataset == 'Both') && output.fileUploaded",
               headerPanel("File Fusion Error Log"),
               tableOutput("fusionfiletablelog")
             )
             ##,
             
             ## conditionalPanel(
              ## condition ="true",
              ##  textOutput("fileUploaded"),
              ##  textOutput("nonemptyerrorlogfile"),
              ##  textOutput("nonemptyerrorlogstring")
              ##)
             
           )

         
),
##help page
##FISH (ish) results decoded from probe and gene names
tabPanel("FISH",
           mainPanel(
             p("Each FISH probe signal from the ish or nuc ish part of a karyotype, with the probe resolved to a gene and to coordinates in the selected reference build."),
             conditionalPanel(
               condition = "(input.dataset == 'Text'||input.dataset == 'Both') && input.text != ''",
               headerPanel("Text FISH Results"),
               tableOutput("fishtable")
             ),
             conditionalPanel(
               condition = "(input.dataset == 'File'||input.dataset == 'Both') && output.fileUploaded",
               headerPanel("File FISH Results"),
               tableOutput("fishfiletable")
             )
           )
),
tabPanel("About",
         mainPanel(
           h3("Description"),
           "Program extracts net gain and loss of material relative to a normal karyotype from cytogenetic nomenclature into genomic coordinates. Nomenclature must conform to the ISCN 2016. Genomic coordinates output is according to build Gchr38. ",
           h3("Instructions"), 
           "Paste karyotype into text input",
           br(),
           "or",
           br(),
           "Upload a tab delimited table with 2 columns: one with sample name and one with the associated karyotype into file input. If file returns an error, try changing encoding of file to UTF-8",
           br(),
           h3("Known Issues"),
           "Program does not parse chromosome abberations containing question marks. The counting of sex chromosomes is sometimes buggy. FISH (ish) results are decoded on the FISH tab; probe names that cannot be resolved are listed in the error log.	Derivative chromosomes involving translocations of the same chromosome number (or sex chromosome) will generate error. In the ISCN 2016, the relevant chromosome is denoted by underlining; however, underlining is not supported in plain text files or in the R. 
          The counting of chromosomes does not work well when question marks are present in the karyotypes or the karyotypes do not follow the ISCN. Haploidy or polyploidy is to be interpreted with caution under such circumstances.
           CytoConverter will not processes karyotypes such as 48,XX, del(8)(p11),dup(8)(q20)x2 properly because an overall count of aberrations per chromosomes is not kept as of now. Please input the karyotype as 48,XX, +del(8)(p11),dup(8)(q20)x2 instead 
           Program allows for some deviations from the ISCN 2016 to be processed correctly but please don't push it (e.g. 46XX, +7, using - in place of ~, is not case sensitive, errors in spacing are allowed). 
           ",
           h3("Contact Information"),
           "cytoconverter@gmail.com",
           h3("Download Script"),
          a("Script Repository",href="https://github.com/jxw773/CytoConverter")
           )
         )

)
