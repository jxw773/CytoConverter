#' Banded chromosome pictures along the x axis of the cohort graphs
#'
#' Draws each chromosome's G-bands (from the build's cytoband file) in the
#' strip between y0 and y1, in the same coordinates as plot_cyto_graph and
#' plot_cyto_graph_fusion (chromosome c spans start_cum_length[c] to the next
#' start, scaled to xcoord_master..1). Centromeres are red.
#'
#' @param sorted_reflist chromosome table in plotting order: name in column 1,
#'   length in bp in column 2 (as returned by cyto_graph)
#' @param start_cum_length cumulative start of each chromosome on the graph's x axis
#' @param xcoord_master x position where the first chromosome starts (the graph
#'   runs from xcoord_master to 1)
#' @param y0,y1 bottom and top of the strip in plot coordinates
#' @param ref_list build name or cytoband file (see cytoband_file())
#' @return invisibly TRUE when drawn, FALSE when the build has no cytoband file
draw_chromosome_strip <- function(sorted_reflist, start_cum_length, xcoord_master, y0, y1, ref_list = "GRCh38") {
  f <- if (file.exists(ref_list)) ref_list else file.path("Builds", paste0("cytoBand_", ref_list, ".txt"))
  if (!file.exists(f)) return(invisible(FALSE))
  b <- utils::read.delim(f, header = FALSE, stringsAsFactors = FALSE)
  stain <- c(gneg = "#ffffff", gpos25 = "#c8c8c8", gpos50 = "#999999", gpos75 = "#666666",
             gpos100 = "#000000", gvar = "#dcdcdc", stalk = "#b4b4b4", acen = "#c0392b")
  chr <- as.character(sorted_reflist[, 1]); len <- as.numeric(sorted_reflist[, 2]); tot <- sum(len)
  sx <- function(i, pos) xcoord_master + (start_cum_length[i] + pos / tot) * (1 - xcoord_master)
  for (i in seq_along(chr)) {
    bi <- b[b[, 1] == chr[i], , drop = FALSE]
    if (nrow(bi) > 0) {
      col <- stain[as.character(bi[, 5])]; col[is.na(col)] <- "#ffffff"
      rect(sx(i, bi[, 2]), y0, sx(i, bi[, 3]), y1, col = col, border = NA)
    }
    rect(sx(i, 0), y0, sx(i, len[i]), y1, col = NA, border = "#444444", lwd = 0.5)
  }
  invisible(TRUE)
}
