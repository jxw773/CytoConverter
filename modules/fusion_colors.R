#' Fusion Color Assignment Module
#' 
#' @description
#' This module provides functions for automatic color assignment to fusion types
#' in CytoConverter visualizations. It extracts unique fusion types from data,
#' generates colorblind-friendly color palettes, and ensures consistent color
#' mapping across all visualizations.
#' 
#' @details
#' The module implements:
#' \itemize{
#'   \item Fusion type extraction (excluding |chrom portions)
#'   \item Colorblind-friendly palette generation
#'   \item Consistent color mapping for fusion types
#'   \item Legend support for color-coded fusion types
#' }

#' Extract Unique Fusion Types
#' 
#' @description
#' Extracts unique fusion types from a data frame containing fusion information.
#' Removes the |chrom portion from fusion tags to identify distinct fusion types.
#' 
#' @param fusion_data Data frame with fusion information containing a Type column
#' @return Vector of unique fusion types (without |chrom portions)
#' 
#' @details
#' Fusion tags typically follow patterns like:
#' \itemize{
#'   \item "#translocation_balanced|chrom_1" → "translocation_balanced"
#'   \item "#derivative_chrom::translocation" → "derivative_chrom::translocation"
#'   \item "#insertion_chrom::inserted_piece|chrom_1" → "insertion_chrom::inserted_piece"
#' }
#' 
#' @examples
#' \dontrun{
#' fusion_data <- data.frame(
#'   Type = c("#translocation_balanced|chrom_1", 
#'            "#translocation_balanced|chrom_2",
#'            "#derivative_chrom::translocation")
#' )
#' types <- extract_fusion_types(fusion_data)
#' # Returns: c("translocation_balanced", "derivative_chrom::translocation")
#' }
extract_fusion_types <- function(fusion_data) {
  if (is.null(fusion_data) || nrow(fusion_data) == 0) {
    return(character(0))
  }
  
  # Get all fusion tags (those starting with #)
  fusion_tags <- fusion_data[grepl("^#", fusion_data[, 5]), 5]
  
  if (length(fusion_tags) == 0) {
    return(character(0))
  }
  
  # Remove the # prefix and any |chrom_X portion
  cleaned_types <- gsub("^#", "", fusion_tags)
  cleaned_types <- gsub("\\|chrom_.*$", "", cleaned_types)
  
  # Return unique fusion types
  unique(cleaned_types)
}

#' Generate Colorblind-Friendly Color Palette
#' 
#' @description
#' Generates a colorblind-friendly color palette for the specified number of colors.
#' Uses scientifically validated color schemes that are distinguishable for most
#' types of color vision deficiencies.
#' 
#' @param n Number of colors needed
#' @return Vector of color codes (hex format)
#' 
#' @details
#' The function uses multiple strategies:
#' \itemize{
#'   \item For n <= 12: Uses a curated set of colorblind-friendly colors
#'   \item For n > 12: Supplements with additional distinguishable colors
#'   \item Colors are optimized for both normal and colorblind vision
#' }
#' 
#' Color palette based on Paul Tol's schemes and colorbrewer2.org recommendations.
#' 
#' @examples
#' \dontrun{
#' colors <- generate_colorblind_palette(5)
#' # Returns 5 distinct, colorblind-friendly colors
#' }
generate_colorblind_palette <- function(n) {
  if (n <= 0) {
    return(character(0))
  }
  
  # Base colorblind-friendly palette (Paul Tol's bright scheme + additions)
  base_colors <- c(
    "#4477AA", # Blue
    "#EE6677", # Red
    "#228833", # Green
    "#CCBB44", # Yellow
    "#66CCEE", # Cyan
    "#AA3377", # Purple
    "#BBBBBB", # Grey
    "#EE7733", # Orange
    "#009988", # Teal
    "#CC6677", # Pink
    "#DDCC77", # Olive
    "#117733"  # Dark Green
  )
  
  if (n <= length(base_colors)) {
    return(base_colors[1:n])
  }
  
  # For more than base colors, generate additional distinguishable colors
  additional_colors <- c(
    "#882255", # Wine
    "#44AA99", # Turquoise
    "#999933", # Olive drab
    "#332288", # Indigo
    "#88CCEE", # Light blue
    "#DDDDDD", # Light grey
    "#661100", # Dark red
    "#AA4499", # Magenta
    "#44BB99", # Sea green
    "#EEBB77"  # Tan
  )
  
  all_colors <- c(base_colors, additional_colors)
  
  if (n <= length(all_colors)) {
    return(all_colors[1:n])
  }
  
  # If we need even more colors, use interpolation
  # This is a fallback for very large numbers of fusion types
  extra_needed <- n - length(all_colors)
  interpolated <- colorRampPalette(all_colors)(extra_needed)
  
  return(c(all_colors, interpolated))
}

#' Create Fusion Type Color Mapping
#' 
#' @description
#' Creates a consistent mapping between fusion types and colors. This function
#' ensures that the same fusion type always gets the same color across different
#' visualizations and sessions.
#' 
#' @param fusion_types Vector of unique fusion types
#' @return Named vector where names are fusion types and values are color codes
#' 
#' @details
#' The mapping is deterministic - it will always assign the same color to the
#' same fusion type, ensuring consistency across:
#' \itemize{
#'   \item Multiple plots in the same session
#'   \item Different sessions with the same data
#'   \item Text input vs file input processing
#' }
#' 
#' @examples
#' \dontrun{
#' types <- c("translocation_balanced", "derivative_chrom::translocation")
#' mapping <- create_fusion_color_mapping(types)
#' # Returns: named vector with consistent color assignments
#' }
create_fusion_color_mapping <- function(fusion_types) {
  if (length(fusion_types) == 0) {
    return(character(0))
  }
  
  # Sort fusion types for consistent ordering
  sorted_types <- sort(fusion_types)
  
  # colours from the colour table (tag values "key=value", or key "type" for
  # the legacy types); the rest from the palette as before
  tab <- fusion_color_table()
  tagged <- grepl("=", sorted_types, fixed = TRUE)
  key <- ifelse(tagged, sub("=.*$", "", sorted_types), "type")
  val <- ifelse(tagged, sub("^[^=]*=", "", sorted_types), sorted_types)
  colors <- tab$color[match(paste(key, val), paste(tab$key, tab$value))]
  names(colors) <- sorted_types
  colors[is.na(colors) & val == "none"] <- "#CCCCCC"
  for (k in unique(key)) {
    todo <- which(key == k & is.na(colors))
    if (length(todo) == 0) next
    used <- tab$color[tab$key == k]
    # the 22 fixed palette colours, then distinct hues (never a repeat)
    pal <- c(generate_colorblind_palette(22), grDevices::hcl.colors(length(todo) + length(used) + 22, "Dark 3"))
    pal <- pal[!toupper(pal) %in% toupper(used)]
    if (k == "type") {
      colors[todo] <- if (length(used) == 0) generate_colorblind_palette(length(todo)) else pal[seq_along(todo)]
    } else {
      # vocabulary order, so a value keeps its colour in every cohort
      voc <- .vocabulary_values(k)
      voc <- c(voc, sort(setdiff(val[todo], voc)))
      voc <- voc[!voc %in% tab$value[tab$key == k]]
      colors[todo] <- pal[match(val[todo], voc)]
    }
  }
  
  # tag values in the colour table's order, then the vocabulary's (so the
  # legend lists them group by group); legacy types stay sorted
  if (all(tagged)) {
    ord <- match(paste(key, val), paste(tab$key, tab$value))
    voc <- unlist(lapply(unique(key), .vocabulary_values))
    ord2 <- match(val, voc)
    colors <- colors[order(is.na(ord), ord, ord2, val)]
  }
  
  return(colors)
}

#' Assign Colors to Fusion Data
#' 
#' @description
#' Assigns colors to fusion data based on fusion types. This function adds
#' a color column to the fusion data frame for use in plotting functions.
#' 
#' @param fusion_data Data frame with fusion information
#' @param color_mapping Named vector of fusion type to color mappings
#' @return Data frame with added Color column
#' 
#' @details
#' The function:
#' \itemize{
#'   \item Extracts fusion type from each row's Type column
#'   \item Looks up the corresponding color from the mapping
#'   \item Adds a Color column to the data frame
#'   \item Handles non-fusion entries (assigns default color)
#' }
#' 
#' @examples
#' \dontrun{
#' fusion_data <- data.frame(
#'   Chr = c("chr9", "chr22"),
#'   Start = c(1000, 2000),
#'   End = c(1500, 2500),
#'   Type = c("#translocation_balanced|chrom_1", "#translocation_balanced|chrom_2")
#' )
#' color_mapping <- create_fusion_color_mapping(c("translocation_balanced"))
#' colored_data <- assign_fusion_colors(fusion_data, color_mapping)
#' }
assign_fusion_colors <- function(fusion_data, color_mapping) {
  if (is.null(fusion_data) || nrow(fusion_data) == 0) {
    return(fusion_data)
  }
  
  # Initialize color column with default color for non-fusion entries
  fusion_data$Color <- "#CCCCCC"  # Light grey for non-fusion
  
  # Find fusion entries
  fusion_rows <- grepl("^#", fusion_data[, 5])
  
  if (any(fusion_rows)) {
    # Extract fusion types for fusion rows
    fusion_tags <- fusion_data[fusion_rows, 5]
    cleaned_types <- gsub("^#", "", fusion_tags)
    cleaned_types <- gsub("\\|chrom_.*$", "", cleaned_types)
    
    # Assign colors based on mapping
    for (i in which(fusion_rows)) {
      fusion_type <- cleaned_types[sum(fusion_rows[1:i])]
      if (fusion_type %in% names(color_mapping)) {
        fusion_data$Color[i] <- color_mapping[fusion_type]
      }
    }
  }
  
  return(fusion_data)
}

#' Generate Fusion Type Legend Data
#' 
#' @description
#' Generates data for creating a legend that shows fusion types and their
#' corresponding colors. This is used for creating informative legends
#' in fusion visualizations.
#' 
#' @param color_mapping Named vector of fusion type to color mappings
#' @return Data frame with fusion types and colors for legend creation
#' 
#' @details
#' The returned data frame contains:
#' \itemize{
#'   \item fusion_type: Clean, human-readable fusion type names
#'   \item color: Corresponding color codes
#'   \item display_name: Formatted names for display in legend
#' }
#' 
#' @examples
#' \dontrun{
#' color_mapping <- create_fusion_color_mapping(c("translocation_balanced"))
#' legend_data <- generate_fusion_legend_data(color_mapping)
#' }
generate_fusion_legend_data <- function(color_mapping) {
  if (length(color_mapping) == 0) {
    return(data.frame(
      fusion_type = character(0),
      color = character(0),
      display_name = character(0),
      stringsAsFactors = FALSE
    ))
  }
  
  # Create display names (convert underscores to spaces, capitalize)
  display_names <- names(color_mapping)
  display_names <- gsub("_", " ", display_names)
  display_names <- gsub("::", " - ", display_names)
  
  # Capitalize first letter of each word
  display_names <- sapply(strsplit(display_names, " "), function(x) {
    paste(toupper(substring(x, 1, 1)), substring(x, 2), sep = "", collapse = " ")
  })
  # Types retyped by a tag key ("key=value") are shown as "key: value" as written
  tagged <- grepl("=", names(color_mapping), fixed = TRUE)
  if (any(tagged)) {
    kv <- names(color_mapping)[tagged]
    k <- sub("=.*$", "", kv); v <- tag_full_names(k, sub("^[^=]*=", "", kv))
    # one key: the legend title names it, the entries show the values
    display_names[tagged] <- if (length(unique(k)) == 1) v else paste0(k, ": ", v)
  }
  
  return(data.frame(
    fusion_type = names(color_mapping),
    color = as.character(color_mapping),
    display_name = display_names,
    stringsAsFactors = FALSE
  ))
}# ---------------------------------------------------------------------------
# Tag colours
#
# The fusion graph and the ideograms colour each rebuilt chromosome by a tag
# key (default "group", see the tag lookup document). Colours come from, in
# order of precedence:
#   1. this session's colours, set with set_fusion_colors(..., save = FALSE)
#   2. modules/fusion_tag_colors.tsv (columns key, value, color, description),
#      which starts as a copy of modules/fusion_tag_colors_default.tsv (never
#      written to) and takes colours saved with set_fusion_colors(save = TRUE)
#   3. for a value with no colour: the palette above in the order the values
#      are declared in the tag vocabulary, skipping colours already used, so a
#      value keeps its colour whatever else a cohort holds
# Key "type" gives colours to the legacy fusion types (e.g. key type, value
# translocation_balanced) when the graph is coloured by type.
# ---------------------------------------------------------------------------
original_colors_file <- "modules/fusion_tag_colors_default.tsv"
default_colors_file <- "modules/fusion_tag_colors.tsv"
fusion_color_by_default <- "detail"

#' Legend title for a set of fusion types
#'
#' @param types fusion types shown in the legend
#' @param default title when they are not all tag values
#' @return "Tag: <key>" when every type is a value of one tag key ("key=value"),
#'   "Tags" for several keys, else default
fusion_legend_title <- function(types, default = "Fusion Types") {
  if (length(types) == 0 || !all(grepl("=", types, fixed = TRUE))) return(default)
  k <- unique(sub("=.*$", "", types))
  if (length(k) == 1) paste0("Tag: ", k) else "Tags"
}

#' Read and check a fusion colour table
#'
#' @param x TSV file or data frame with columns key, value, color; NULL gives an
#'   empty table
#' @return data frame (key, value, color), rows with an empty key or value
#'   dropped; stops on a missing column or a colour R does not know
#' @noRd
.read_color_table <- function(x) {
    if (is.null(x)) return(data.frame(key = character(0), value = character(0), color = character(0), stringsAsFactors = FALSE))
    t <- if (is.data.frame(x)) x else utils::read.delim(x, colClasses = "character", quote = "", check.names = FALSE)
    miss <- setdiff(c("key", "value", "color"), colnames(t))
    if (length(miss)) stop("fusion colours: missing column(s) ", paste(miss, collapse = ", "))
    t <- data.frame(key = trimws(t$key), value = trimws(t$value), color = trimws(t$color), stringsAsFactors = FALSE)
    t <- t[nchar(t$key) > 0 & nchar(t$value) > 0, , drop = FALSE]
    bad <- !vapply(t$color, function(cl) !inherits(try(grDevices::col2rgb(cl), silent = TRUE), "try-error"), logical(1))
    if (any(bad)) stop("fusion colours: not a colour: ", paste(unique(t$color[bad]), collapse = ", "))
    t
}

#' The fusion colour table in use
#'
#' Colours set for this R session with set_fusion_colors() override the saved
#' table, which overrides nothing else (values with no colour get the fallback
#' palette in create_fusion_color_mapping()). The saved table is created from
#' the default copy when it is missing.
#'
#' @param file saved colour table (default modules/fusion_tag_colors.tsv)
#' @return data frame with columns key, value, color, one row per key and value
fusion_color_table <- function(file = default_colors_file) {
    if (!file.exists(file) && file.exists(original_colors_file)) file.copy(original_colors_file, file)
    saved <- if (file.exists(file)) .read_color_table(file) else .read_color_table(NULL)
    sess <- .read_color_table(getOption("cytoconverter.fusion_colors"))
    t <- rbind(sess, saved)
    t[!duplicated(paste(t$key, t$value)), , drop = FALSE]
}

#' Change fusion colours
#'
#' @param colors a named vector (names "value" with key, or "key=value"),
#'   a data.frame or TSV file with columns key, value, color
#' @param key tag key for unqualified names, e.g. "group"
#' @param save FALSE: this R session only; TRUE: write into
#'   modules/fusion_tag_colors.tsv so every later run uses them
#' @param file saved colour table written when save = TRUE
#' @return invisibly, the colour table now in use (fusion_color_table())
#' @examples
#' set_fusion_colors(c(exchange = "#1b9e77", copy_change = "orange"), key = "group")
#' set_fusion_colors("my_colors.tsv", save = TRUE)
set_fusion_colors <- function(colors, key = NULL, save = FALSE, file = default_colors_file) {
    if (is.character(colors) && length(colors) == 1 && is.null(names(colors)) && file.exists(colors)) {
        t <- .read_color_table(colors)
    } else if (is.data.frame(colors)) {
        t <- .read_color_table(colors)
    } else {
        n <- names(colors)
        if (is.null(n) || any(!nzchar(n))) stop("set_fusion_colors: name every colour by its value")
        k <- ifelse(grepl("=", n, fixed = TRUE), sub("=.*$", "", n), if (is.null(key)) NA_character_ else key)
        if (anyNA(k)) stop("set_fusion_colors: give key, or name colours as key=value")
        t <- .read_color_table(data.frame(key = k, value = sub("^[^=]*=", "", n), color = unname(colors), stringsAsFactors = FALSE))
    }
    if (save) {
        cur <- .read_color_table(if (file.exists(file)) file else NULL)
        out <- rbind(t, cur); out <- out[!duplicated(paste(out$key, out$value)), , drop = FALSE]
        old <- if (file.exists(file)) utils::read.delim(file, colClasses = "character", quote = "", check.names = FALSE) else NULL
        out$description <- if (!is.null(old) && "description" %in% colnames(old))
            old$description[match(paste(out$key, out$value), paste(old$key, old$value))] else ""
        out$description[is.na(out$description)] <- ""
        utils::write.table(out, file, sep = "\t", quote = FALSE, row.names = FALSE)
    } else {
        s <- .read_color_table(getOption("cytoconverter.fusion_colors"))
        s <- rbind(t, s); s <- s[!duplicated(paste(s$key, s$value)), , drop = FALSE]
        options(cytoconverter.fusion_colors = s)
    }
    invisible(fusion_color_table(file))
}

#' Reset the fusion colours to the defaults
#'
#' Copies modules/fusion_tag_colors_default.tsv over the saved table and drops
#' this session's colours. Saved colours are lost, so it only warns unless
#' confirm = TRUE; a copy is kept as <file>.before_reset.
#'
#' @param confirm TRUE to reset; FALSE (default) only warns
#' @param file saved colour table to reset
#' @return invisibly TRUE when reset, FALSE when not confirmed
reset_fusion_colors <- function(confirm = FALSE, file = default_colors_file) {
    if (!confirm) {
        warning("reset_fusion_colors: your saved fusion colours will be lost. Run reset_fusion_colors(confirm = TRUE) to reset.")
        return(invisible(FALSE))
    }
    if (file.exists(file)) file.copy(file, paste0(file, ".before_reset"), overwrite = TRUE)
    file.copy(original_colors_file, file, overwrite = TRUE)
    options(cytoconverter.fusion_colors = NULL)
    warning("Fusion colours reset to the defaults; saved colours were lost (copy in ", file, ".before_reset)")
    invisible(TRUE)
}

#' Full names of tag values
#'
#' The vocabulary description of each value in the tag rules (used as legend
#' labels), or the value with spaces for "_" when the vocabulary has none.
#'
#' @param key tag key, e.g. "group"
#' @param value tag values of that key
#' @param rules_file tag rules file holding the vocabulary
#' @return character vector of names, first letter capital, one per value
#' @examples
#' \dontrun{
#' tag_full_names("group", "copy_change")   # "Copy-number change within one chromosome"
#' }
tag_full_names <- function(key, value, rules_file = "modules/fusion_tag_rules.tsv") {
    out <- gsub("_", " ", value)
    if (file.exists(rules_file)) {
        r <- utils::read.delim(rules_file, colClasses = "character", quote = "", check.names = FALSE)
        r <- r[r$rule == "vocabulary" & nchar(r$value) > 0, ]
        d <- r$description[match(paste(key, value), paste(r$key, r$value))]
        ok <- !is.na(d) & nchar(d) > 0
        out[ok] <- d[ok]
    }
    out[value == "none"] <- "no value"
    paste0(toupper(substring(out, 1, 1)), substring(out, 2))
}

#' Values of a tag key in vocabulary order
#'
#' @param key tag key
#' @param rules_file tag rules file holding the vocabulary
#' @return character vector of values in the order declared (for stable fallback colours)
#' @noRd
.vocabulary_values <- function(key, rules_file = "modules/fusion_tag_rules.tsv") {
    if (!file.exists(rules_file)) return(character(0))
    r <- utils::read.delim(rules_file, colClasses = "character", quote = "", check.names = FALSE)
    v <- r$value[r$rule == "vocabulary" & r$key == key & nchar(r$value) > 0]
    unique(v)
}
