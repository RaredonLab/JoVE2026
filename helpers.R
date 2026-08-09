# =============================================================================
# helpers.R
# =============================================================================
# Utility functions shared across all scripts.
#
# Features:
#   - Seurat v4/v5 compatibility wrappers
#   - File/directory utilities
#   - GEO download helpers
#   - Metadata validation
#
# All scripts should source this file after config.R:
#   source("config.R")
#   source("helpers.R")
# =============================================================================

# -----------------------------------------------------------------------------
# NULL COALESCING OPERATOR
# -----------------------------------------------------------------------------
# Returns y if x is NULL, otherwise x. Used throughout.

`%||%` <- function(x, y) {
  if (is.null(x)) y else x
}

# -----------------------------------------------------------------------------
# FILE AND DIRECTORY UTILITIES
# -----------------------------------------------------------------------------

#' Create directory if it doesn't exist
#' 
#' @param path Directory path to create
#' @return Invisibly returns the path
ensure_dir <- function(path) {
  if (!dir.exists(path)) {
    dir.create(path, recursive = TRUE, showWarnings = FALSE)
  }
  invisible(path)
}

# -----------------------------------------------------------------------------
# GEO DOWNLOAD UTILITIES
# -----------------------------------------------------------------------------

#' Construct GEO supplementary file URL
#' 
#' GEO series supplement FTP uses "nnn" wildcard directories.
#' Example: GSE250346 -> .../GSE250nnn/GSE250346/suppl/<filename>
#' 
#' @param accession GEO accession (e.g., "GSE250346")
#' @param filename Filename to download
#' @return Full URL to the file
geo_suppl_url <- function(accession, filename) {
  prefix <- substr(accession, 1, 6)
  series_dir <- paste0(prefix, "nnn")
  sprintf(
    "https://ftp.ncbi.nlm.nih.gov/geo/series/%s/%s/suppl/%s",
    series_dir,
    accession,
    filename
  )
}

#' Download file if not already present
#' 
#' Handles large file downloads with extended timeout.
#' If download is interrupted, delete partial file and rerun.
#' 
#' @param url Source URL
#' @param destfile Destination file path
#' @param overwrite Force re-download if TRUE
#' @param quiet Suppress progress messages if TRUE
#' @return Destination file path (invisibly)
download_if_missing <- function(url, destfile, overwrite = FALSE, quiet = FALSE) {
  ensure_dir(dirname(destfile))
  
  if (file.exists(destfile) && !overwrite) {
    if (!quiet) cat("File already exists:", destfile, "\n")
    return(invisible(destfile))
  }
  
  # Extend timeout for large files (default 60s is too short)
  old_timeout <- getOption("timeout")
  options(timeout = max(old_timeout %||% 60, 6000))
  on.exit(options(timeout = old_timeout), add = TRUE)
  
  if (!quiet) cat("Downloading:", url, "\n")
  utils::download.file(url = url, destfile = destfile, mode = "wb", quiet = quiet)
  
  if (!file.exists(destfile)) {
    stop("Download failed; file not found: ", destfile)
  }
  
  invisible(destfile)
}

# -----------------------------------------------------------------------------
# SEURAT V4/V5 COMPATIBILITY WRAPPERS
# -----------------------------------------------------------------------------
# These functions work with both Seurat v4 (slots) and v5 (layers).

#' Get assay data from a Seurat object
#' 
#' Tries v5 layer API first, falls back to v4 slot API.
#' 
#' @param obj Seurat object
#' @param assay Assay name
#' @param slot_or_layer One of "counts", "data", or "scale.data"
#' @return Sparse matrix of expression values
get_assay_data_compat <- function(obj, assay, slot_or_layer = c("counts", "data", "scale.data")) {
  slot_or_layer <- match.arg(slot_or_layer)
  
  out <- tryCatch(
    {
      SeuratObject::GetAssayData(obj[[assay]], layer = slot_or_layer)
    },
    error = function(e) {
      SeuratObject::GetAssayData(obj[[assay]], slot = slot_or_layer)
    }
  )
  
  out
}

#' Set assay data in a Seurat object
#' 
#' Tries v5 layer API first, falls back to v4 slot API.
#' 
#' @param obj Seurat object
#' @param assay Assay name
#' @param slot_or_layer One of "counts", "data", or "scale.data"
#' @param new_data Matrix to set
#' @return Modified Seurat object
set_assay_data_compat <- function(obj, assay, slot_or_layer = c("counts", "data", "scale.data"), new_data) {
  slot_or_layer <- match.arg(slot_or_layer)
  
  obj[[assay]] <- tryCatch(
    {
      SeuratObject::SetAssayData(obj[[assay]], layer = slot_or_layer, new.data = new_data)
    },
    error = function(e) {
      SeuratObject::SetAssayData(obj[[assay]], slot = slot_or_layer, new.data = new_data)
    }
  )
  
  obj
}

#' Set data slot equal to counts
#' 
#' Some downstream functions (including NICHES) read from the data slot.
#' This copies counts → data for compatibility.
#' 
#' @param obj Seurat object
#' @param assay Assay name
#' @return Modified Seurat object
set_data_equal_counts <- function(obj, assay) {
  if (!assay %in% SeuratObject::Assays(obj)) {
    stop("Assay not found in object: ", assay)
  }
  counts <- get_assay_data_compat(obj, assay = assay, slot_or_layer = "counts")
  obj <- set_assay_data_compat(obj, assay = assay, slot_or_layer = "data", new_data = counts)
  obj
}

# -----------------------------------------------------------------------------
# CELL IDENTIFIER UTILITIES
# -----------------------------------------------------------------------------

#' Ensure cell identifiers are consistent
#' 
#' Creates/validates cell_id and full_cell_id columns in metadata.
#' - cell_id: barcode without sample prefix
#' - full_cell_id: sample_cellid format
#' 
#' @param obj Seurat object
#' @param cfg Configuration list (uses cfg$meta$sample_col, cfg$meta$cell_id_col)
#' @return Modified Seurat object
ensure_cell_identifiers <- function(obj, cfg) {
  sample_col  <- cfg$meta$sample_col
  cell_id_col <- cfg$meta$cell_id_col
  
  if (!sample_col %in% colnames(obj@meta.data)) {
    stop("Missing required metadata column '", sample_col, "'.")
  }
  
  # Ensure cell_id exists
  if (!cell_id_col %in% colnames(obj@meta.data)) {
    # If rownames encode sample prefix, remove it
    obj@meta.data[[cell_id_col]] <- sub(
      paste0("^", obj@meta.data[[sample_col]], "_"),
      "",
      rownames(obj@meta.data)
    )
  }
  
  # Ensure full_cell_id exists
  if (!"full_cell_id" %in% colnames(obj@meta.data)) {
    obj@meta.data$full_cell_id <- paste0(
      obj@meta.data[[sample_col]], "_", 
      obj@meta.data[[cell_id_col]]
    )
  }
  
  obj
}

# -----------------------------------------------------------------------------
# NICHES UTILITIES
# -----------------------------------------------------------------------------

#' Clean NICHES column names to extract cell IDs
#' 
#' NICHES returns column names like:
#'   - "Neighborhood—SAMPLE_cellid" (N2C)
#'   - "SAMPLE_cellid—Neighborhood" (C2N)
#' This strips the neighborhood token to get the cell ID.
#' 
#' @param x Character vector of column names
#' @return Character vector of cell IDs
clean_neighborhood_cellnames <- function(x) {
  x <- as.character(x)
  
  # Handle unicode em dash and regular dash variants
  x <- sub("^Neighborhood—", "", x)
  x <- sub("^Neighborhood-", "", x)
  x <- sub("—Neighborhood$", "", x)
  x <- sub("-Neighborhood$", "", x)
  
  trimws(x)
}

# -----------------------------------------------------------------------------
# VALIDATION UTILITIES
# -----------------------------------------------------------------------------

#' Assert required columns exist in a data.frame
#' 
#' @param df Data frame to check
#' @param cols Character vector of required column names
#' @param df_name Name to use in error message
#' @return TRUE invisibly (or stops with error)
assert_has_cols <- function(df, cols, df_name = "data.frame") {
  missing <- setdiff(cols, colnames(df))
  if (length(missing) > 0) {
    stop(
      "Missing required columns in ", df_name, ":\n  - ",
      paste(missing, collapse = "\n  - "),
      "\n\nAvailable columns include:\n  - ",
      paste(head(colnames(df), 50), collapse = "\n  - "),
      if (length(colnames(df)) > 50) "\n  ...\n" else "\n",
      call. = FALSE
    )
  }
  invisible(TRUE)
}

# =============================================================================
# PLOTTING UTILITIES
# =============================================================================

#' Sample n rows from a data frame
#' 
#' Reproducible random sampling with seed. Returns all rows if n >= nrow(df).
#' 
#' @param df Data frame to sample from
#' @param n Number of rows to sample
#' @param seed Random seed for reproducibility
#' @return Data frame with at most n rows
sample_to_n <- function(df, n, seed = 777) {
  if (n <= 0 || nrow(df) == 0) return(df[0, , drop = FALSE])
  if (nrow(df) <= n) return(df)
  set.seed(seed)
  df[sample(nrow(df), n), , drop = FALSE]
}

#' Create a spectral/marker bar plot
#' 
#' Creates a horizontal bar plot showing top markers for a cluster,
#' styled for publication with consistent formatting.
#' 
#' @param markers_df Data frame from FindMarkers (needs: gene/feature, avg_log2FC, pct.1, pct.2)
#' @param cluster_num Cluster number being shown
#' @param n_clusters Total number of clusters
#' @param title_prefix Prefix for title (e.g., "C2N", "NeighComp")
#' @param subtitle_text Subtitle explaining the feature space
#' @param top_n Number of top markers to show (default 10)
#' @param clean_feature_names Apply formatting to feature names (default FALSE)
#' @return ggplot object
make_spectral_plot <- function(markers_df, cluster_num, n_clusters, 
                                title_prefix, subtitle_text, top_n = 10,
                                clean_feature_names = FALSE) {
  
  if (nrow(markers_df) == 0) {
    # Return empty plot with message
    p <- ggplot2::ggplot() +
      ggplot2::annotate("text", x = 0.5, y = 0.5, 
                        label = paste0("No markers found for ", title_prefix, " cluster ", cluster_num),
                        size = 4, color = "grey50") +
      ggplot2::theme_void()
    return(p)
  }
  
  # Prepare data
  markers_df <- markers_df %>%
    dplyr::slice_head(n = top_n) %>%
    dplyr::mutate(
      feature = if (clean_feature_names) {
        gsub("\\.", " ", gsub("_", "/", rownames(.)))
      } else {
        rownames(.)
      },
      feature = factor(feature, levels = rev(feature)),
      label = sprintf("%.2f | %.0f%% vs %.0f%%", avg_log2FC, pct.1 * 100, pct.2 * 100)
    )
  
  p <- ggplot2::ggplot(markers_df, ggplot2::aes(x = avg_log2FC, y = feature)) +
    ggplot2::geom_col(fill = "steelblue", alpha = 0.8) +
    ggplot2::geom_text(ggplot2::aes(label = label), 
                       hjust = -0.05, size = 2.8, color = "grey30") +
    ggplot2::labs(
      title = paste0(title_prefix, " Cluster ", cluster_num, ": Top ", nrow(markers_df), " Markers"),
      subtitle = subtitle_text,
      x = "avg_log2FC",
      y = NULL
    ) +
    ggplot2::scale_x_continuous(expand = ggplot2::expansion(mult = c(0, 0.3))) +
    ggplot2::theme_minimal() +
    ggplot2::theme(
      plot.title = ggplot2::element_text(size = 11, face = "bold"),
      plot.subtitle = ggplot2::element_text(size = 9, color = "grey40"),
      axis.text.y = ggplot2::element_text(size = 9),
      panel.grid.major.y = ggplot2::element_blank(),
      panel.grid.minor = ggplot2::element_blank()
    )
  
  p
}

# =============================================================================
# END helpers.R
# =============================================================================


