#' CytoConverter Shiny Server Logic
#' 
#' @description
#' This module implements the server-side logic for the CytoConverter Shiny web application.
#' It handles user input processing, file uploads, parameter configuration, and output 
#' generation for both text input and file-based karyotype analysis.

library(shiny)
library(stringr)
library(stringi)
library(DT)
##library(karyoploteR)

source("init.R")
source("modules/cytoconverter.R")
source("cyto_graph.R")
source("cyto_graph_fusion.R")
source("plot_cyto_graph.R")
source("plot_cyto_graph_fusion.R")
source("chromosome_strip.R")
source("plot_cohort_ideogram.R")
source("plot_breakpoints.R")
source("plot_genome_profile.R")
source("cluster_cytoconverter.R")
source("plot_ideogram_fusion.R")
mod_fusiontags <- modules::use("modules/fusiontags.R")
example_table<-read.delim(file="cyto_example.txt",sep='\t',header=F)
colnames(example_table)<-NULL
example_result_table<-read.delim(file="cyto_result.txt",sep='\t',header=T)

# Define server logic for CytoConverter web interface
# Handles reactive data processing, file I/O, and visualization generation

  function(input, output, session) {
    
    # File Upload Detection
    # Reactive function to check if user has uploaded a file
    getData <- reactive({
      if(is.null(input$file)){return(NULL)}else{return(TRUE)}
    })
    output$fileUploaded <- reactive({
      return(!is.null(getData()))
    })
    outputOptions(output, 'fileUploaded', suspendWhenHidden=FALSE)

    # Fusion tags: a user's rules apply to this session only (the shared
    # rule files on the server are never written from the app)
    tag_state <- reactiveValues(user = NULL, colors = NULL)

    # Build and FISH gene/probe lists: a user's cytoBand file replaces the
    # chosen build for this session; gene and probe lists are appended to the
    # decoder's lists (or replace them), for this session only
    source("modules/builds.R", local = TRUE)
    lists_state <- reactiveValues(build = NULL, genes = NULL, gene_mode = "append", probes = NULL, probe_mode = "append")
    observeEvent(input$buildfile, {
      r <- tryCatch(validate_cytoband(input$buildfile$datapath), error = function(e) e)
      if (inherits(r, "error")) showNotification(paste("Build not used:", conditionMessage(r)), type = "error", duration = NULL)
      else { lists_state$build <- input$buildfile$datapath; showNotification("Your build is used for this session", type = "message") }
    })
    observeEvent(input$genelist, { lists_state$genes <- input$genelist$datapath })
    observeEvent(input$probelist, { lists_state$probes <- input$probelist$datapath })
    observeEvent(input$genelistmode, { lists_state$gene_mode <- input$genelistmode })
    observeEvent(input$probelistmode, { lists_state$probe_mode <- input$probelistmode })
    observeEvent(input$resetlists, {
      lists_state$build <- NULL; lists_state$genes <- NULL; lists_state$probes <- NULL
      showNotification("Back to the chosen build and the default gene and probe lists", type = "warning")
    })
    build_in_use <- function() if (!is.null(lists_state$build)) lists_state$build else input$radio
    observeEvent(input$tagcolors, {
      r <- tryCatch({ source("modules/fusion_colors.R", local = TRUE); .read_color_table(input$tagcolors$datapath) },
                    error = function(e) e)
      if (inherits(r, "error")) {
        showNotification(paste("Colours not used:", conditionMessage(r)), type = "error", duration = NULL)
      } else {
        tag_state$colors <- r
        showNotification(paste(nrow(r), "colours set for this session"), type = "message")
      }
    })
    observeEvent(input$tagrules, {
      r <- tryCatch(mod_fusiontags$load_tag_rules(input$tagrules$datapath), error = function(e) e)
      if (inherits(r, "error")) {
        showNotification(paste("Tag rules not used:", conditionMessage(r)), type = "error", duration = NULL)
      } else {
        tag_state$user <- input$tagrules$datapath
        showNotification(paste(sum(r$source == "user"), "tag rules added for this session"), type = "message")
      }
    })
    observeEvent(input$resettags, {
      showModal(modalDialog(title = "Reset tag rules to the defaults?",
                            "Your uploaded tag rules and colours will be lost and the original CytoConverter rules and colours used. Download the rules first to keep them.",
                            footer = tagList(modalButton("Cancel"), actionButton("resettags_ok", "Reset, my rules will be lost"))))
    })
    observeEvent(input$resettags_ok, {
      tag_state$user <- NULL
      tag_state$colors <- NULL
      removeModal()
      showNotification("Tag rules and colours reset to the defaults", type = "warning")
    })
    tag_rules_in_use <- reactive({ mod_fusiontags$load_tag_rules(tag_state$user) })
    output$colorby_ui <- renderUI({
      r <- tag_rules_in_use()
      keys <- unique(r$key[r$rule == "vocabulary"])
      selectInput("colorby", "Colour fusion graph and ideograms by",
                  choices = c(setNames(as.list(keys), keys), list("fusion type" = "type")),
                  selected = if ("detail" %in% keys) "detail" else "type")
    })
    colour_by <- function(x) {
      key <- if (is.null(input$colorby) || !nzchar(input$colorby)) "detail" else input$colorby
      mod_fusiontags$retype_by_tag(x, key)
    }
    # highlighting of the altered parts (default part); NULL when off
    highlight_key <- function() {
      h <- if (is.null(input$highlight)) "part" else input$highlight
      if (identical(h, "none")) NULL else h
    }
    # fusion graph table: the altered parts when highlighting, else the
    # fusion table coloured by the chosen tag key
    fusion_graph_table <- function(res) {
      h <- highlight_key()
      hl <- if (is.null(h)) NULL else mod_fusiontags$highlight_table(res$Alteration_table, h, filter = highlight_filter())
      if (is.null(hl)) colour_by(res[[3]]) else hl
    }
    # which altered parts to highlight (the others are drawn as original material)
    highlight_filter <- function() {
      p <- if (is.null(input$highlightpreset)) "all" else input$highlightpreset
      if (p != "custom") return(mod_fusiontags$highlight_filter(p))
      out <- if (is.null(input$highlightparts)) character(0) else paste0("part=", input$highlightparts)
      for (k in filter_keys()) {
        v <- input[[paste0("hl_", k)]]
        if (length(v)) out <- c(out, paste0(k, "=", v))
      }
      out
    }
    # the filter options come from the tag rules in use: altered parts, and
    # every other tag of the rebuilt chromosomes (picks whole chromosomes)
    tag_vocabulary <- function() {
      r <- tag_rules_in_use()
      v <- r[r$rule == "vocabulary", , drop = FALSE]
      v$value[is.na(v$value)] <- ""
      v$description[is.na(v$description)] <- ""
      v
    }
    filter_keys <- function() {
      v <- tag_vocabulary()
      setdiff(unique(v$key[nzchar(v$value)]), c("part", "part_group"))
    }
    output$highlightchoices_ui <- renderUI({
      v <- tag_vocabulary()
      parts <- v[v$key == "part" & nzchar(v$value) & v$value != "original" & !grepl("^whole ", v$description), ]
      keydesc <- function(k) { d <- v$description[v$key == k & !nzchar(v$value)]; if (length(d) && nzchar(d[1])) d[1] else k }
      tagList(
        checkboxGroupInput("highlightparts", label = "Altered parts (part)",
                           choices = setNames(parts$value, ifelse(nzchar(parts$description), parts$description, parts$value)),
                           selected = intersect(parts$value, sub("^part=", "", mod_fusiontags$highlight_presets()$all))),
        p("Whole chromosomes: pick tags of the rebuilt chromosome (any one matches). Its parts are highlighted as the kind of chromosome (ring, dicentric ...).",
          style = "color:#666666"),
        lapply(filter_keys(), function(k) {
          w <- v[v$key == k & nzchar(v$value), ]
          selectizeInput(paste0("hl_", k), label = paste0(k, ": ", keydesc(k)), multiple = TRUE,
                         choices = setNames(w$value, paste0(w$value, if (any(nzchar(w$description))) paste0(" (", w$description, ")") else "")),
                         selected = isolate(input[[paste0("hl_", k)]]),
                         options = list(placeholder = "any"))
        })
      )
    })
    # all altered parts of the runs on display, as the filter shows them
    filtered_parts <- function() {
      at <- do.call(rbind, lapply(shown_runs(), function(r) r$Alteration_table))
      if (NROW(at) == 0) return(NULL)
      mod_fusiontags$filter_parts(at, highlight_filter())
    }
    output$filter_summary <- renderUI({
      f <- highlight_filter()
      txt <- if (length(f)) paste(f, collapse = ", ") else "nothing (every part in grey)"
      at <- tryCatch(filtered_parts(), error = function(e) NULL)
      n <- if (is.null(at)) "" else {
        hl <- at[at$Part != "original", , drop = FALSE]
        tab <- sort(table(hl$Part), decreasing = TRUE)
        paste0("<br>Highlighted in these results: ", length(unique(hl$`Sample ID`)), " clones, ",
               if (length(tab)) paste0(names(tab), " (", tab, ")", collapse = ", ") else "no parts")
      }
      div(style = "font-size:12px; color:#444444; background:#f6f6f6; padding:6px 8px; border-radius:4px;",
          HTML(paste0(htmltools::htmlEscape(txt), n)))
    })
    output$downloadFilteredParts <- downloadHandler(
      filename = function() { "CytoConverter_Highlighted_Parts.txt" },
      content = function(file) {
        at <- tryCatch(filtered_parts(), error = function(e) NULL)
        write.table(if (is.null(at)) data.frame() else at, file, quote = F, sep = '\t', row.names = F)
      }
    )
    alterations_for <- function(res) if (is.null(highlight_key())) NULL else res$Alteration_table
    # this session's colours, for one drawing only (other sessions keep theirs)
    session_colors <- function(env = parent.frame()) {
      op <- options(cytoconverter.fusion_colors = tag_state$colors)
      do.call(on.exit, list(substitute(options(op), list(op = op)), add = TRUE, after = FALSE), envir = env)
    }
    # results of the runs on display (text, file or both)
    shown_runs <- function() {
      switch(input$dataset, "Both" = list(CytotableString(), CytotableFile()),
             "Text" = list(CytotableString()), "File" = list(CytotableFile()))
    }
    # draw into a PNG; while the results are not ready (or are empty) the
    # picture says so instead of showing an error
    safe_draw <- function(fun, f) {
      tryCatch(fun(f), error = function(e) {
        grDevices::png(f, width = 1200, height = 200)
        graphics::plot.new(); graphics::text(0.5, 0.5, "No gains, losses or fusions to summarise yet", cex = 1.2, col = "#666666")
        grDevices::dev.off()
      })
    }
    # which shares the cohort summaries show, and their chromosome colours
    cohort_lanes <- function() {
      l <- input$cohortlanes
      if (is.null(l) || !length(l)) c("loss", "gain", "fusion") else intersect(c("loss", "gain", "fusion", "breakpoint"), l)
    }
    colored_chrs <- function() is.null(input$coloredchrs) || as.logical(input$coloredchrs)
    # gains, losses and fusions along the whole genome into a file
    # (NULL draws on screen)
    draw_genome_profile <- function(file, width = 2400, height = 1500) {
      runs <- shown_runs()
      gl <- do.call(rbind, lapply(runs, function(r) as.data.frame(r$Result, check.names = FALSE)))
      bp <- do.call(rbind, lapply(runs, function(r) r$Breakpoint_table))
      ft <- do.call(rbind, lapply(runs, function(r) r$Fusion_table))
      session_colors()
      key <- if (is.null(input$colorby) || !nzchar(input$colorby) || input$colorby == "detail") "group" else input$colorby
      l <- cohort_lanes()
      plot_genome_profile(gl, ft, bp, fusions = if (NROW(ft) > 0) "segments" else "breakpoints",
                          color_key = key, ref_list = build_in_use(), file = file,
                          panels = c(if (any(c("loss", "gain") %in% l)) "gainloss", if ("breakpoint" %in% l) "breakpoint",
                                     if ("fusion" %in% l) "fusion"),
                          colored_chromosomes = colored_chrs(), width = width, height = height,
                          title = "CytoConverter cohort: gains, losses and fusions across the genome")
    }
    output$downloadGenomeProfile <- downloadHandler(
      filename = function() { "CytoConverter_genome_profile.png" },
      content = function(file) draw_genome_profile(file)
    )
    # cohort summaries drawn on screen, with a hover readout: each drawing
    # keeps its hover rectangles (plot coordinates 0 to 1) here
    hover_env <- new.env()
    no_summary <- function() {
      graphics::plot.new(); graphics::text(0.5, 0.5, "No gains, losses or fusions to summarise yet", cex = 1.2, col = "#666666")
      NULL
    }
    output$genomeprofile <- renderPlot({
      x <- tryCatch(draw_genome_profile(NULL), error = function(e) no_summary())
      hover_env$prof <- x$hover
    }, height = 820, width = 1300)
    output$cohortideogram <- renderPlot({
      x <- tryCatch(draw_cohort_ideogram(NULL), error = function(e) no_summary())
      hover_env$coh <- x$hover
    }, height = 920, width = 1300)
    # a small box next to the pointer
    tip_box <- function(h, html) {
      div(style = sprintf(paste0("position:absolute; left:%dpx; top:%dpx; z-index:100; pointer-events:none;",
                                 "background:rgba(255,255,255,0.96); border:1px solid #bbbbbb; border-radius:4px;",
                                 "padding:6px 9px; font-size:13px; line-height:1.35; box-shadow:0 1px 4px rgba(0,0,0,0.15);"),
                          round(h$coords_css$x) + 14, round(h$coords_css$y) + 14), HTML(html))
    }
    hit_of <- function(r, h) {
      if (is.null(r) || is.null(h)) return(NULL)
      w <- which(h$x >= r$x0 & h$x <= r$x1 & h$y >= pmin(r$y0, r$y1) & h$y <= pmax(r$y0, r$y1))
      if (length(w)) r[w[1], , drop = FALSE] else NULL
    }
    output$profile_tip <- renderUI({
      h <- input$profile_hover; r <- hit_of(hover_env$prof, h)
      if (is.null(r)) return(NULL)
      head <- paste0("<b>", r$band, "</b> (chr", r$chr, ": ", round(r$start / 1e6), "-", round(r$end / 1e6), " Mb)<br>")
      tip_box(h, if (r$panel == "gainloss")
        paste0(head, "Gain: ", r$gain_pct, "% (", r$gain_n, " samples)<br>Loss: ", r$loss_pct, "% (", r$loss_n, " samples)")
      else if (r$panel == "breakpoint") paste0(head, "Breakpoints: ", r$gain_pct, "% (", r$gain_n, " samples)")
      else paste0(head, "Fusion: ", r$gain_pct, "% of samples",
                  if (nzchar(r$detail)) paste0("<br><span style='color:#666666'>", r$detail, "</span>") else ""))
    })
    output$cohort_tip <- renderUI({
      h <- input$cohort_hover; r <- hit_of(hover_env$coh, h)
      if (is.null(r)) return(NULL)
      tip_box(h, paste0("<b>", r$band, "</b> (chr", r$chr, ": ", format(r$start / 1e6, nsmall = 0), "-",
                        format(round(r$end / 1e6, 1), nsmall = 0), " Mb)<br>",
                        "Loss: ", r$loss_pct, "% of samples<br>Gain: ", r$gain_pct, "% of samples",
                        if (!is.na(r$fusion_pct)) paste0("<br>Fusion: ", r$fusion_pct, "% of samples",
                                                         if (nzchar(r$fusion_detail)) paste0("<br><span style='color:#666666'>", r$fusion_detail, "</span>") else "")
                        else "",
                        if (!is.null(r$breakpoint_pct) && !is.na(r$breakpoint_pct)) paste0("<br>Breakpoints: ", r$breakpoint_pct, "% of samples") else ""))
    })
    
    # clustering, only when asked (it may use a lot of memory)
    cluster_result <- eventReactive(input$runcluster, {
      runs <- shown_runs()
      gl <- do.call(rbind, lapply(runs, function(r) as.data.frame(r$Result, check.names = FALSE)))
      ft <- do.call(rbind, lapply(runs, function(r) r$Fusion_table))
      bp <- do.call(rbind, lapply(runs, function(r) r$Breakpoint_table))
      feats <- if (length(input$clusterfeatures)) input$clusterfeatures else "gainloss"
      if (NROW(ft) == 0) feats <- setdiff(feats, "fusion_table")
      if (NROW(bp) == 0 && NROW(ft) == 0) feats <- setdiff(feats, "fusion")
      if (!length(feats)) feats <- "gainloss"
      # sample groups (optional): every sample of the results takes part,
      # samples missing from the file are "not given"
      ann <- NULL
      if (!is.null(input$clustergroups)) {
        ann <- tryCatch(utils::read.delim(input$clustergroups$datapath, stringsAsFactors = FALSE, check.names = FALSE,
                                          quote = "", colClasses = "character", encoding = "UTF-8"),
                        error = function(e) { showNotification(paste("Could not read the groups file:", conditionMessage(e)), type = "error"); NULL })
        if (!is.null(ann) && ncol(ann) < 2) { showNotification("The groups file needs a sample id column and at least one group column", type = "error"); ann <- NULL }
        if (!is.null(ann)) {
          ids <- unique(sub("_[0-9]+$", "", c(as.character(gl[[1]]), if (NROW(ft)) as.character(ft[[1]]), if (NROW(bp)) as.character(bp[[1]]))))
          ids <- ids[ids != "Sample ID"]
          ann[[1]] <- sub("_[0-9]+$", "", trimws(ann[[1]]))
          ann <- ann[!duplicated(ann[[1]]), , drop = FALSE]
          full <- data.frame(id = ids, stringsAsFactors = FALSE); colnames(full) <- colnames(ann)[1]
          full <- merge(full, ann, by = 1, all.x = TRUE, sort = FALSE)
          for (j in 2:ncol(full)) full[[j]][is.na(full[[j]]) | !nzchar(full[[j]])] <- "not given"
          if (!any(ids %in% ann[[1]])) showNotification("None of the sample ids in the groups file match the results", type = "warning")
          ann <- full
        }
      }
      f <- tempfile(fileext = ".png")
      res <- withProgress(message = "Clustering the samples", value = 0.3, {
        session_colors()
        tryCatch(cluster_cytoconverter(gl, fusion_table = if (NROW(ft)) ft else NULL, features = feats,
                                       breakpoints = if (NROW(bp)) bp else NULL, annotation = ann,
                                       ref_list = build_in_use(), bin_size = max(1, input$clusterbin) * 1e6,
                                       algorithm = input$clusteralgo, k = max(2, round(input$clusterk)),
                                       file = f, title = "CytoConverter cohort clustering"),
                 error = function(e) { showNotification(paste("Clustering failed:", conditionMessage(e)), type = "error"); NULL })
      })
      list(res = res, png = f, ann = ann)
    })
    # clusters against the first group column
    cluster_groups <- function() {
      cr <- cluster_result(); x <- cr$res; ann <- cr$ann
      if (is.null(x) || is.null(x$all_clusters) || is.null(ann)) return(NULL)
      g <- ann[[2]][match(sub("_[0-9]+$", "", names(x$all_clusters)), ann[[1]])]
      list(table = as.data.frame.matrix(table(Cluster = x$all_clusters, g)), label = colnames(ann)[2],
           ari = round(adjusted_rand_index(x$all_clusters, g), 3))
    }
    output$clustergroupnote <- renderUI({
      cg <- cluster_groups()
      if (is.null(cg)) return(p("Upload a groups file under Advanced options > Clustering to compare the clusters with your groups.", style = "color:#666666"))
      p(paste0("Samples in each cluster by ", cg$label, "; adjusted Rand index ", cg$ari,
               " (1 = clusters match the groups, 0 = no better than chance)."), style = "color:#444444")
    })
    output$clustergrouptable <- renderTable({
      cg <- cluster_groups(); if (is.null(cg)) return(NULL)
      cbind(Cluster = rownames(cg$table), cg$table)
    })
    cluster_table <- function() {
      x <- cluster_result()$res
      if (is.null(x) || is.null(x$all_clusters)) return(data.frame())
      out <- data.frame(Sample = names(x$all_clusters), Cluster = unname(x$all_clusters), stringsAsFactors = FALSE)
      ann <- cluster_result()$ann
      if (!is.null(ann)) out <- cbind(out, ann[match(sub("_[0-9]+$", "", out$Sample), ann[[1]]), -1, drop = FALSE])
      out
    }
    output$clusterheatmap <- renderImage({
      p <- cluster_result()$png
      if (!file.exists(p)) { p <- tempfile(fileext = ".png"); grDevices::png(p, 900, 150); no_summary(); grDevices::dev.off() }
      list(src = p, contentType = "image/png", width = "100%", alt = "Cluster heatmap")
    }, deleteFile = FALSE)
    output$clustertable <- renderTable(cluster_table())
    output$downloadClusters <- downloadHandler(
      filename = function() { "CytoConverter_clusters.txt" },
      content = function(file) write.table(cluster_table(), file, quote = F, sep = '\t', row.names = F)
    )
    output$downloadClusterHeatmap <- downloadHandler(
      filename = function() { "CytoConverter_cluster_heatmap.png" },
      content = function(file) file.copy(cluster_result()$png, file, overwrite = TRUE)
    )
    output$downloadCohortIdeogram <- downloadHandler(
      filename = function() { "CytoConverter_cohort_ideogram.png" },
      content = function(file) draw_cohort_ideogram(file)
    )
    draw_cohort_ideogram <- function(file) {
        runs <- shown_runs()
        gl <- do.call(rbind, lapply(runs, function(r) as.data.frame(r$Result, check.names = FALSE)))
        bp <- do.call(rbind, lapply(runs, function(r) r$Breakpoint_table))
        ft <- do.call(rbind, lapply(runs, function(r) r$Fusion_table))
        at <- do.call(rbind, lapply(runs, function(r) r$Alteration_table))
        hk <- highlight_key()
        hl_on <- !is.null(hk) && NROW(at) > 0
        mode <- switch(if (is.null(input$cohortfusions)) "auto" else input$cohortfusions,
                       auto = if (hl_on) "segments" else "breakpoints",
                       segments = if (NROW(ft) > 0) "segments" else "breakpoints",
                       "breakpoints")
        session_colors()
        key <- if (is.null(input$colorby) || !nzchar(input$colorby)) "detail" else input$colorby
        plot_cohort_ideogram(gl, bp, ref_list = build_in_use(), color_key = key, file = file,
                             fusions = mode, fusion_table = ft,
                             # the breakpoint lane is never highlighted
                             alterations = if (hl_on && mode == "segments") at else NULL,
                             highlight = if (hl_on && mode == "segments") hk else "none",
                             highlight_filter = highlight_filter(),
                             lanes = cohort_lanes(), colored_chromosomes = colored_chrs(),
                             title = paste0("CytoConverter cohort: gains, losses and ",
                                            if (mode == "breakpoints") "fusion breakpoints"
                                            else if (hl_on) "altered parts of rebuilt chromosomes" else "rebuilt chromosomes"))
    }
    output$downloadTagDoc <- downloadHandler(
      filename = function() { "CytoConverter_tag_lookup.md" },
      content = function(file) { mod_fusiontags$tag_lookup_document(tag_rules_in_use(), file) }
    )
    output$downloadTagRules <- downloadHandler(
      filename = function() { "CytoConverter_tag_rules.tsv" },
      content = function(file) {
        r <- tag_rules_in_use()[, c("rule", "match", "key", "value", "description")]
        utils::write.table(r, file, sep = "\t", quote = FALSE, row.names = FALSE)
      }
    )
    
    
    #' Process Text Input Karyotypes
    #' 
    #' @description
    #' Reactive function that processes karyotype data entered directly in the text input field.
    #' Applies user-selected parameters and returns CytoConverter results.
    #' 
    #' @return List containing CytoConverter results and error logs
    CytotableString <- reactive({
      cyto=""
      
      # Get text input from user interface
      if(!is.null(input$text))
      {
        cyto<-input$text
      }
      
      # Process with CytoConverter using selected parameters
      # build_in_use() = build selection, input$radio2 = constitutional mode
      # input$radio3 = guess mode, input$radio4 = guess_q mode  
      # input$radio5 = include normals, input$radio6 = count fusions
      CytoConverter(cyto,build_in_use(),input$radio2,input$radio3,input$radio4,forMtn=F,orOption=T,include_normals_graph = input$radio5,count_fusions=(input$radio6 == "TRUE" || input$radio7 == "TRUE" || input$radio11 == "TRUE"),mixed_methods=switch(input$radio8, yes = TRUE, no = FALSE, "auto"),band_range=input$radio10,tag_rules=tag_state$user,gene_list=lists_state$genes,gene_list_mode=lists_state$gene_mode,probe_list=lists_state$probes,probe_list_mode=lists_state$probe_mode,ploidy_baseline=if (is.null(input$ploidybase)) "2n" else input$ploidybase)
      })
    
    #' Process Uploaded File Karyotypes
    #' 
    #' @description
    #' Reactive function that processes karyotype data from uploaded files.
    #' Handles file reading, encoding, and data formatting before CytoConverter analysis.
    #' 
    #' @return List containing CytoConverter results and error logs
    CytotableFile<- reactive({
      cyto=""

      # Process uploaded file if available
      if(!is.null(input$file))
      {
        req(input$file)  # Ensure file is available before processing
        
        # Read file with UTF-8 encoding to handle special characters
        cyto<-readLines(input$file$datapath,encoding = 'UTF-8')
        cyto<-sapply(as.data.frame(read.delim(input$file$datapath,header=FALSE,sep="\t")),as.character)
        cyto<-({as.matrix(cyto)})  # Convert to matrix format expected by CytoConverter
      }
      
      # Apply same parameter configuration as text input processing
      CytoConverter(cyto,build_in_use(),input$radio2,input$radio3,input$radio4,forMtn=F,orOption=T,include_normals_graph = input$radio5,count_fusions=(input$radio6 == "TRUE" || input$radio7 == "TRUE" || input$radio11 == "TRUE"),mixed_methods=switch(input$radio8, yes = TRUE, no = FALSE, "auto"),band_range=input$radio10,tag_rules=tag_state$user,gene_list=lists_state$genes,gene_list_mode=lists_state$gene_mode,probe_list=lists_state$probes,probe_list_mode=lists_state$probe_mode,ploidy_baseline=if (is.null(input$ploidybase)) "2n" else input$ploidybase)
    })
    
    ##return booleaen on length of error log
    output$nonemptyerrorlogstring<-reactive({if(nrow(CytotableString()[[2]])>0){return(TRUE)}else{return(FALSE)}})
    output$nonemptyerrorlogfile<-reactive({if(nrow(CytotableFile()[[2]])>0){return(TRUE)}else{return(FALSE)}})
    outputOptions(output, 'nonemptyerrorlogstring', suspendWhenHidden=FALSE)
    outputOptions(output, 'nonemptyerrorlogfile', suspendWhenHidden=FALSE)
    
    
    ##select data to download
    datasetInput <- reactive({
      switch(input$dataset,"Both"=list(rbind(CytotableString()[[1]],CytotableFile()[[1]]),rbind(CytotableString()[[2]],CytotableFile()[[2]])),
             "Text"= CytotableString(),
             "File"= CytotableFile())
    })
    
    ##select fusion data to download
    fusionDatasetInput <- reactive({
      switch(input$dataset,"Both"=list(rbind(CytotableString()[[3]],CytotableFile()[[3]]),rbind(CytotableString()[[2]],CytotableFile()[[2]])),
             "Text"= list(CytotableString()[[3]], CytotableString()[[2]]),
             "File"= list(CytotableFile()[[3]], CytotableFile()[[2]]))
    })
    
    
    ##select FISH data to download
    fishDatasetInput <- reactive({
      switch(input$dataset,"Both"=rbind(CytotableString()$Fish_table,CytotableFile()$Fish_table),
             "Text"= CytotableString()$Fish_table,
             "File"= CytotableFile()$Fish_table)
    })
    # reading status of each clone: a line of counts, and the table with the
    # clones to look at first
    status_summary <- function(st) {
      if (NROW(st) == 0) return(NULL)
      n <- table(factor(st$Status, c("converted", "balanced", "unknown material", "normal", "partly read", "failed")))
      n <- n[n > 0]
      counted <- sum(grepl("the count is ", st$Message))
      look <- any(c("partly read", "failed") %in% names(n)) || counted > 0
      p(paste0(paste(n, names(n), collapse = ", "),
               if (counted > 0) paste0("; ", counted, " with a chromosome count that does not add up")),
        style = if (look) "color:#a33a1a" else "color:#444444")
    }
    status_sorted <- function(st) {
      if (NROW(st) == 0) return(NULL)
      st[order(match(st$Status, c("failed", "partly read"), nomatch = 3), !nzchar(st$Message)), , drop = FALSE]
    }
    output$statussummary <- renderUI({ status_summary(CytotableString()$Status_table) })
    output$statusfilesummary <- renderUI({ status_summary(CytotableFile()$Status_table) })
    output$statustable <- renderTable({ status_sorted(CytotableString()$Status_table) }, digits = 0)
    output$statusfiletable <- renderTable({ status_sorted(CytotableFile()$Status_table) }, digits = 0)
    output$downloadStatus <- downloadHandler(
      filename = function() "CytoConverter_Status.txt",
      content = function(file) {
        text <- if (input$dataset != "File" && nzchar(trimws(input$text))) CytotableString()$Status_table
        upload <- if (input$dataset != "Text" && !is.null(input$file)) CytotableFile()$Status_table
        st <- rbind(text, upload)
        write.table(if (is.null(st)) data.frame() else st, file, quote = F, sep = '\t', row.names = F)
      }
    )
    output$fishtable<-renderTable({CytotableString()$Fish_table})
    output$fishfiletable<-renderTable({CytotableFile()$Fish_table})

    output$tableresult<-reactive({table_Result()})
    ##download data   table
      output$downloadData <- downloadHandler(
          filename = function() {
             paste('CytoConverter_Results', '.txt', sep='')
          },
           content = function(file) {
             write.table(datasetInput()[[1]], file,quote=F,sep='\t',row.names = F)
          }
        
      )
       
      output$downloadErrorLog <- downloadHandler(
        filename = function() {
          paste('CytoConverter_Error_Log' ,'.txt', sep='')
        },
        content = function(file) {
          write.table(datasetInput()[[2]], file,quote=F,sep='\t',row.names = F)
        }
        
      )
      
      output$downloadFusionData <- downloadHandler(
        filename = function() {
          paste('CytoConverter_Fusion_Results', '.txt', sep='')
        },
        content = function(file) {
          write.table(fusionDatasetInput()[[1]], file,quote=F,sep='\t',row.names = F)
        }
        
      )
      
      # new chromosome breakpoints (both ends of every junction, terminal breaks)
      breakpointInput <- reactive({
        switch(input$dataset,
               "Both" = rbind(CytotableString()$Breakpoint_table, CytotableFile()$Breakpoint_table),
               "Text" = CytotableString()$Breakpoint_table,
               "File" = CytotableFile()$Breakpoint_table)
      })
      output$breakpointtable <- renderTable({ breakpointInput() })
      # breakpoint graph: every new breakpoint of each clone, coloured by the
      # chosen tag key (never by the highlighted parts)
      output$breakpointgraph <- renderPlot({
        b <- breakpointInput()
        if (NROW(b) > 0) {
          session_colors()
          key <- if (is.null(input$colorby) || !nzchar(input$colorby)) "detail" else input$colorby
          plot_breakpoint_graph(b, ref_list = build_in_use(), color_key = key)
        }
      }, height = function() max(600, 320 + 28 * length(unique(breakpointInput()[["Sample ID"]]))), width = 1200)
      output$downloadBreakpoints <- downloadHandler(
        filename = function() { "CytoConverter_Breakpoints.txt" },
        content = function(file) {
          b <- breakpointInput()
          if (is.null(b)) b <- data.frame()
          write.table(b, file, quote = F, sep = '\t', row.names = F)
        }
      )
      
      # altered parts of the rebuilt chromosomes (foreign, inverted, duplicated ...)
      output$downloadAlterations <- downloadHandler(
        filename = function() { "CytoConverter_Altered_Parts.txt" },
        content = function(file) {
          a <- switch(input$dataset,
                      "Both" = rbind(CytotableString()$Alteration_table, CytotableFile()$Alteration_table),
                      "Text" = CytotableString()$Alteration_table,
                      "File" = CytotableFile()$Alteration_table)
          if (is.null(a)) a <- data.frame()
          write.table(a, file, quote = F, sep = '\t', row.names = F)
        }
      )

      output$downloadFishData <- downloadHandler(
        filename = function() {
          paste('CytoConverter_FISH_Results', '.txt', sep='')
        },
        content = function(file) {
          write.table(fishDatasetInput(), file,quote=F,sep='\t',row.names = F)
        }
      )

      output$downloadFusionErrorLog <- downloadHandler(
        filename = function() {
          paste('CytoConverter_Fusion_Error_Log' ,'.txt', sep='')
        },
        content = function(file) {
          write.table(fusionDatasetInput()[[2]], file,quote=F,sep='\t',row.names = F)
        }
        
      )
      
      output$downloadExample <- downloadHandler(
        filename = function() {
          paste('CytoConverter_Example_File' ,'.txt', sep='')
        },
        content = function(file) {
          write.table(example_table,file=file,quote=F,sep='\t',row.names = F,fileEncoding = "UTF-8")
        }
        
      )
      
      output$downloadResultExample <- downloadHandler(
        filename = function() {
          paste('CytoConverter_Result_Example_File' ,'.txt', sep='')
        },
        content = function(file) {
          write.table(example_result_table,file=file,quote=F,sep='\t',row.names = F,fileEncoding = "UTF-8")
        }
        
        
      )
      
      ##function to plot stuff-strings
      make_plot_string<-reactive({ 
        cyto_graph(CytotableString()[[1]],build_in_use(),input$radio5,CytotableString()[[4]])
        
      })
      
      ##function to plot stuff-table
      make_plot_table<-reactive({ 
        cyto_graph(CytotableFile()[[1]],build_in_use(),input$radio5,CytotableFile()[[4]])
        
      })        
  
      output$func<-reactive({str(make_plot_string())})
      output$table<-renderTable({CytotableString()[[1]]})
      output$filetable<-renderTable({CytotableFile()[[1]]}) 
      
      
      output$fusiontable<-renderTable({CytotableString()[[3]]})
      output$fusionfiletable<-renderTable({CytotableFile()[[3]]}) 
      ##change this to recive stuff from make plot string and make plot table
      output$singleplot<-renderPlot({
          
      
        
        if((!is.null(CytotableString()[[1]]) && (nrow(CytotableString()[[1]]) >= 1 | !is.null(CytotableString()[[4]]))))
        {
          
          list_from_cyto<-cyto_graph(cyto_list=CytotableString()[[1]],build_in_use(),input$radio5,CytotableString()[[4]])
          rect_maker<-list_from_cyto[[1]]
          xbegin<-list_from_cyto[[2]]
          xcoord_master<-list_from_cyto[[3]]
          y_above<-list_from_cyto[[4]]
          y_below<-list_from_cyto[[5]]
          sorted_reflist<-list_from_cyto[[6]]
          cum_length_coords<-list_from_cyto[[7]]
          start_cum_length<-list_from_cyto[[8]]
          uniq_coord_name<-list_from_cyto[[9]]  
        
        
        
        
            if(length(uniq_coord_name)<50){
              ylabel=T
            }else{
              ylabel=F
            }
          

        
        
        plot.new()
        
        plot.window(c(0,1),c(0,1),mar=rep(0,4))
        
        rect(xleft=xcoord_master, xright=1,ybottom=y_below,ytop=y_above,col="gray90")
        
        if(nrow(rect_maker)>0)
        {
          apply(rect_maker,1,
                function(x){ 
                  if(x[5]=="Gain")
                  {
                    rect(xleft=x[1], xright=x[2],ybottom=x[3],ytop=x[4],col="red",border=NA)
                    
                  }else if(x[5]=="Loss"){
                    rect(xleft=x[1], xright=x[2],ybottom=x[3],ytop=x[4],col=rgb(0,0,1,alpha=0.5),border=NA)
                    
                  }else if(x[5]=="Double"){
                    rect(xleft=x[1], xright=x[2],ybottom=x[3],ytop=x[4],col="orange",border=NA)
                    
                  }
                  
                })
          
          
          ##take lines away if number of samples is over 20
          if(length(uniq_coord_name)<20)
          {
            sapply(unique((rect_maker[,3])),function(x){lines(x=c(xcoord_master,1),y=c(x[1],x[1]))})
          }
          
          if(ylabel)
          {
            text(x=xcoord_master,y=c(unique((rect_maker[,3]+rect_maker[,4])/2)),labels=uniq_coord_name,cex=1.2,pos=2)
          }
        }
        
        lines(x=c(xcoord_master,xcoord_master),y=c(y_above+0.02,y_above+0.08))
        sapply(cum_length_coords*(1-xcoord_master)+xcoord_master,function(x){lines(x=c(x,x),y=c(y_above+0.02,y_above+0.08));lines(x=c(x,x),y=c(y_above,y_below),col="white")})
        lines(x=c(xcoord_master,1),y=c(y_above+0.02,y_above+0.02))
        if (isTRUE(input$chrompics == "TRUE")) draw_chromosome_strip(sorted_reflist, start_cum_length, xcoord_master, y_above + 0.003, y_above + 0.017, build_in_use())
        text(x=c(start_cum_length*(1-xcoord_master)+xcoord_master+as.numeric(sorted_reflist[,2])/sum(as.numeric(sorted_reflist[,2]))/2*(1-xcoord_master)),y=(y_above*2+0.1)/2,labels=gsub("chr","",sorted_reflist[,1]),cex=1,offset=0)
        
        
        rect(xleft=xcoord_master, xright=1,ybottom=y_below,ytop=y_above,col=NA)
        
        ##legend(x=0.20,y= 0.2,uniq_coord_name)
        legend(x=1,y= y_below-0.03,legend=c("Gain","Hemizygous Loss","Homozygous Loss"),fill=c("red",rgb(0,0,1,alpha=0.5),"orange"),xjust=1,yjust=1,cex=1.2)
        ##xlab("Chromosome")
        ##ylab("Sample")
        }
        
          },height=700,width=1200)
     
      
      
      output$tableplot<-renderPlot({
        
        
        
        if(!is.null(CytotableFile()[[3]]) && (nrow(CytotableFile()[[1]]) >= 1 | !is.null(CytotableFile()[[4]])))
        {
           
              list_from_cyto<-cyto_graph(cyto_list=CytotableFile()[[1]],build_in_use(),input$radio5,CytotableFile()[[4]])
            
              rect_maker<-list_from_cyto[[1]]
              xbegin<-list_from_cyto[[2]]
              xcoord_master<-list_from_cyto[[3]]
              y_above<-list_from_cyto[[4]]
              y_below<-list_from_cyto[[5]]
              sorted_reflist<-list_from_cyto[[6]]
              cum_length_coords<-list_from_cyto[[7]]
              start_cum_length<-list_from_cyto[[8]]
              uniq_coord_name<-list_from_cyto[[9]]  
            
        
          if(length(uniq_coord_name)<50){
              ylabel=T
          }else{
             ylabel=F
          }
          
          
          
          
          plot.new()
          
          plot.window(c(0,1),c(0,1),mar=rep(0,4))
          
          rect(xleft=xcoord_master, xright=1,ybottom=y_below,ytop=y_above,col="gray90")
          
          if(nrow(rect_maker)>0)
          {
            apply(rect_maker,1,
                  function(x){ 
                    if(x[5]=="Gain")
                    {
                      rect(xleft=x[1], xright=x[2],ybottom=x[3],ytop=x[4],col="red",border=NA)
                      
                    }else if(x[5]=="Loss"){
                      rect(xleft=x[1], xright=x[2],ybottom=x[3],ytop=x[4],col=rgb(0,0,1,alpha=0.5),border=NA)
                      
                    }else if(x[5]=="Double"){
                      rect(xleft=x[1], xright=x[2],ybottom=x[3],ytop=x[4],col="orange",border=NA)
                      
                    }
                    
                  })
            
            
            ##take lines away if number of samples is over 20
            if(length(uniq_coord_name)<20)
            {
              sapply(unique((rect_maker[,3])),function(x){lines(x=c(xcoord_master,1),y=c(x[1],x[1]))})
            }
            
            if(ylabel)
            {
              text(x=xcoord_master,y=c(unique((rect_maker[,3]+rect_maker[,4])/2)),labels=uniq_coord_name,cex=1.2,pos=2)
            }
          }
          
          lines(x=c(xcoord_master,xcoord_master),y=c(y_above+0.02,y_above+0.08))
          sapply(cum_length_coords*(1-xcoord_master)+xcoord_master,function(x){lines(x=c(x,x),y=c(y_above+0.02,y_above+0.08));lines(x=c(x,x),y=c(y_above,y_below),col="white")})
          lines(x=c(xcoord_master,1),y=c(y_above+0.02,y_above+0.02))
          if (isTRUE(input$chrompics == "TRUE")) draw_chromosome_strip(sorted_reflist, start_cum_length, xcoord_master, y_above + 0.003, y_above + 0.017, build_in_use())
          text(x=c(start_cum_length*(1-xcoord_master)+xcoord_master+as.numeric(sorted_reflist[,2])/sum(as.numeric(sorted_reflist[,2]))/2*(1-xcoord_master)),y=(y_above*2+0.1)/2,labels=gsub("chr","",sorted_reflist[,1]),cex=1,offset=0)
          
          
          rect(xleft=xcoord_master, xright=1,ybottom=y_below,ytop=y_above,col=NA)
          
          ##legend(x=0.20,y= 0.2,uniq_coord_name)
          legend(x=1,y= y_below-0.03,legend=c("Gain","Hemizygous Loss","Homozygous Loss"),fill=c("red",rgb(0,0,1,alpha=0.5),"orange"),xjust=1,yjust=1,cex=1.2)
          ##xlab("Chromosome")
          ##ylab("Sample")
        }
      },height=800,width=1200)
      
      output$singleplot_fus<-renderPlot({
        
        
        
        if((!is.null(CytotableString()[[3]]) && (nrow(CytotableString()[[3]]) >= 1 | !is.null(CytotableString()[[4]]))))
        {
          
          # Use the new plot_cyto_graph_fusion function with automatic color assignment
          session_colors()
          plot_cyto_graph_fusion(cyto_list=fusion_graph_table(CytotableString()),
                                 ref_list=build_in_use(),
                                 include_normals_graph=input$radio5,
                                 chromosome_pictures=isTRUE(input$chrompics == "TRUE"),
                                 list_of_samples=CytotableString()[[4]])
        }
        
      },height=700,width=1200)
      
      
      
      output$tableplot_fus<-renderPlot({
        
        
        
        if(!is.null(CytotableFile()[[3]]) && (nrow(CytotableFile()[[3]]) >= 1 | !is.null(CytotableFile()[[4]])))
        {
          
          # Use the new plot_cyto_graph_fusion function with automatic color assignment
          session_colors()
          plot_cyto_graph_fusion(cyto_list=fusion_graph_table(CytotableFile()),
                                 ref_list=build_in_use(),
                                 include_normals_graph=input$radio5,
                                 chromosome_pictures=isTRUE(input$chrompics == "TRUE"),
                                 list_of_samples=CytotableFile()[[4]])
        }
      },height=900,width=1200)
      
      ##ideograms of the derivative chromosomes, one clone at a time
      ##colours follow the fusion graph (same fusion table, same palette)
      ##input$radio9: involved chromosomes, derivatives only, or the whole
      ##chromosome set of each clone (needs the clone karyotypes)
      ideogram_view <- reactive({ if (is.null(input$radio9)) "involved" else input$radio9 })
      text_karyotypes <- reactive({
        if (is.null(input$text) || input$text == "") character(0) else clone_karyotypes("sample", input$text)
      })
      file_karyotypes <- reactive({
        if (is.null(input$file)) return(character(0))
        f <- as.matrix(sapply(as.data.frame(read.delim(input$file$datapath, header = FALSE, sep = "\t")), as.character))
        if (ncol(f) < 2) f <- t(f)
        clone_karyotypes(f[, 1], f[, 2])
      })
      ideogram_clones <- function(res, kary = character(0)) {
        d <- res$Derivative_table
        ids <- if (is.null(d) || nrow(d) == 0) character(0) else unique(as.character(d[["Sample ID"]]))
        if (ideogram_view() == "full") ids <- union(ids, names(kary))
        ids
      }
      
      output$ideogram_pick_text <- renderUI({
        clones <- ideogram_clones(CytotableString(), text_karyotypes())
        if (length(clones) == 0) return(p("No structural changes to draw"))
        selectInput("ideogram_clone_text", "Clone:", choices = clones)
      })
      
      output$ideogram_pick_file <- renderUI({
        clones <- ideogram_clones(CytotableFile(), file_karyotypes())
        if (length(clones) == 0) return(p("No structural changes to draw"))
        selectInput("ideogram_clone_file", "Clone:", choices = clones)
      })
      
      output$ideogram_text <- renderPlot({
        res <- CytotableString()
        kary <- text_karyotypes()
        req(input$ideogram_clone_text %in% ideogram_clones(res, kary))
        session_colors()
        plot_ideogram_fusion(colour_by(res$Derivative_table), colour_by(res[[3]]), ref_list = build_in_use(),
                             samples = input$ideogram_clone_text,
                             karyotypes = kary, view = ideogram_view(),
                             alterations = alterations_for(res), highlight = if (is.null(highlight_key())) "none" else highlight_key(), highlight_filter = highlight_filter())
      }, height = 760, width = "auto")
      
      output$ideogram_file <- renderPlot({
        res <- CytotableFile()
        kary <- file_karyotypes()
        req(input$ideogram_clone_file %in% ideogram_clones(res, kary))
        session_colors()
        plot_ideogram_fusion(colour_by(res$Derivative_table), colour_by(res[[3]]), ref_list = build_in_use(),
                             samples = input$ideogram_clone_file,
                             karyotypes = kary, view = ideogram_view(),
                             alterations = alterations_for(res), highlight = if (is.null(highlight_key())) "none" else highlight_key(), highlight_filter = highlight_filter())
      }, height = 760, width = "auto")
      
      output$downloadIdeograms <- downloadHandler(
        filename = function() { "CytoConverter_Ideograms.pdf" },
        content = function(file) {
          grDevices::pdf(file, width = 11, height = 8.5)
          runs <- switch(input$dataset,
                         "Both" = list(list(CytotableString(), text_karyotypes()), list(CytotableFile(), file_karyotypes())),
                         "Text" = list(list(CytotableString(), text_karyotypes())),
                         "File" = list(list(CytotableFile(), file_karyotypes())))
          for (run in runs) {
            res <- run[[1]]; kary <- run[[2]]
            if (length(ideogram_clones(res, kary)) > 0) {
              session_colors()
              plot_ideogram_fusion(colour_by(res$Derivative_table), colour_by(res[[3]]), ref_list = build_in_use(),
                                   karyotypes = kary, view = ideogram_view(),
                                   alterations = alterations_for(res), highlight = if (is.null(highlight_key())) "none" else highlight_key(), highlight_filter = highlight_filter())
            }
          }
          grDevices::dev.off()
        }
      )
      
      output$tablelog<-renderTable({CytotableString()[[2]]})
      output$filetablelog<-renderTable({CytotableFile()[[2]]})
      
      output$tablelog<-renderTable({CytotableString()[[2]]})
      output$filetablelog<-renderTable({CytotableFile()[[2]]})
      
      output$fusiontablelog<-renderTable({fusionDatasetInput()[[2]]})
      output$fusionfiletablelog<-renderTable({fusionDatasetInput()[[2]]}) 
      ##make download button work
     ## output$downloadData <- downloadHandler(
      ##filename = function() {
      ##  paste("sample", ".txt", sep = "")
      ##},
      ##content = function(file) {
        ##write.table(output$table, file, row.names = FALSE,sep="\t")
      ##}
      ##)
  }



##reactive(
##  if(!is.null(input$text))
##  {
##    cyto<-input$text 
##  }
##  if(!is.null(input$file))
##  {
##    cyto<-input$file
##  }
##)