#!/usr/bin/env Rscript
# =============================================================================
# 04_neighborhood_composition.R
# =============================================================================
# Compute neighborhood composition profiles for each cell.
#
# PURPOSE:
#   Creates a feature space based on the cell type composition of each cell's
#   local neighborhood. This is independent of gene expression or LR signaling.
#
# WHAT THIS SCRIPT DOES:
#   For each cell, we count how many of its spatial neighbors (within 35µm)
#   belong to each cell type. This creates a "neighborhood composition" profile
#   that captures the local cellular microenvironment.
#
# WHY THIS MATTERS:
#   Cells in fibrotic regions may have different neighbor compositions than
#   cells in healthy tissue. Clustering on these profiles can reveal distinct
#   spatial neighborhoods (e.g., "fibrotic niche", "immune infiltrate").
#
# INPUTS:
#   - intermediate/two_puck_node_assays_rad35_*.rds (from Script 03)
#
# OUTPUTS:
#   - Updated node object with NeighComp assay
#   - results/neighcomp_feature_map.csv (cell type → feature name mapping)
#
# KEY PARAMETERS (from config.R):
#   - cfg$radius$final_um = 35                : Neighborhood radius
#   - cfg$meta$celltype_col = "final_CT"      : Cell type annotation column
#   - cfg$neighcomp$exclude_self = TRUE       : Exclude cell from own neighborhood
#
# USAGE:
#   Rscript 04_neighborhood_composition.R
# =============================================================================

cat("=== Script 04: Neighborhood Composition ===\n")
cat("Started:", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "\n\n")

script_start <- Sys.time()

# -----------------------------------------------------------------------------
# STEP 1: Load configuration and helpers
# -----------------------------------------------------------------------------

source("config.R")
source("helpers.R")

set.seed(cfg$seed)

# -----------------------------------------------------------------------------
# STEP 2: Load required packages
# -----------------------------------------------------------------------------

suppressPackageStartupMessages({
  library(Seurat)
  library(SeuratObject)
  library(Matrix)
  library(dbscan)
})

cat("Loaded packages.\n")

# -----------------------------------------------------------------------------
# STEP 3: Load input data
# -----------------------------------------------------------------------------

in_radius <- file.path(cfg$paths$intermediate_dir, "radius_choice.rds")
if (!file.exists(in_radius)) {
  stop("Missing: ", in_radius, "\nRun Script 02 first.")
}

radius_choice <- readRDS(in_radius)
rad_um <- radius_choice$radius_final_um

s_ctrl <- cfg$samples$control
s_fib  <- cfg$samples$fibrosis

in_node <- file.path(
  cfg$paths$intermediate_dir,
  paste0("two_puck_NICHES_rad", rad_um, "_raw_", s_ctrl, "_", s_fib, ".rds")
)
if (!file.exists(in_node)) {
  stop("Missing: ", in_node, "\nRun Script 03 first.")
}

cat("Loading node object:", in_node, "\n")
obj <- readRDS(in_node)
cat("  Cells:", ncol(obj), "\n")
cat("  Radius:", rad_um, "µm\n\n")

# -----------------------------------------------------------------------------
# STEP 4: Prepare metadata
# -----------------------------------------------------------------------------

meta <- obj@meta.data
sample_col <- cfg$meta$sample_col
x_col      <- cfg$meta$x_col
y_col      <- cfg$meta$y_col
ann_col    <- cfg$meta$celltype_col
ann_tag    <- cfg$neighcomp$annotation_tag

# Get all cell types and create safe feature names
celltypes_raw <- sort(unique(as.character(meta[[ann_col]])))

# Sanitize feature names (remove special characters)
sanitize_token <- function(x) {
  x2 <- gsub("[^A-Za-z0-9_.-]", "_", x)
  x2 <- gsub("_+", "_", x2)
  x2
}

features <- paste0(ann_tag, "__", sanitize_token(celltypes_raw))
K <- length(features)

cat("Cell types:", K, "\n")

# Save feature mapping for reference
feature_map <- data.frame(
  feature = features,
  celltype_label = celltypes_raw,
  stringsAsFactors = FALSE
)

map_out <- file.path(cfg$paths$results_dir, 
                     paste0("neighcomp_feature_mapping_", ann_tag, "_rad", rad_um, ".csv"))
ensure_dir(dirname(map_out))
write.csv(feature_map, map_out, row.names = FALSE)
cat("Saved feature mapping:", map_out, "\n\n")

# -----------------------------------------------------------------------------
# STEP 5: Define function to compute neighborhood composition
# -----------------------------------------------------------------------------
# For each cell, we:
#   1. Find all neighbors within the radius
#   2. Count how many belong to each cell type
#   3. Optionally convert to percentages

compute_neighcomp_one_sample <- function(meta_sub, sample_name) {
  
  cat("Computing neighborhood for:", sample_name, "\n")
  
  cells <- rownames(meta_sub)
  n <- length(cells)
  cat("  Cells:", n, "\n")
  
  # Get spatial coordinates
  coords <- as.matrix(meta_sub[, c(x_col, y_col), drop = FALSE])
  storage.mode(coords) <- "double"
  
  # Encode cell types as integers for fast tabulation
  ct_factor <- factor(as.character(meta_sub[[ann_col]]), levels = celltypes_raw)
  ct_int <- as.integer(ct_factor)
  
  # Find neighbors within radius using fast fixed-radius nearest neighbors
  cat("  Finding neighbors (radius =", rad_um, "µm)...\n")
  nn <- dbscan::frNN(coords, eps = rad_um, sort = FALSE)$id
  
  # Initialize output matrices
  counts_mat <- matrix(0L, nrow = K, ncol = n)
  pct_mat    <- matrix(0,  nrow = K, ncol = n)
  
  colnames(counts_mat) <- cells
  rownames(counts_mat) <- features
  colnames(pct_mat) <- cells
  rownames(pct_mat) <- features
  
  # Count neighbors for each cell
  cat("  Counting neighbor cell types...\n")
  for (i in seq_len(n)) {
    nb <- nn[[i]]
    
    # Exclude self if configured
    if (isTRUE(cfg$neighcomp$exclude_self)) {
      nb <- nb[nb != i]
    }
    
    if (length(nb) == 0) next
    
    # Tabulate neighbor cell types
    counts_i <- tabulate(ct_int[nb], nbins = K)
    counts_mat[, i] <- counts_i
    
    # Convert to percentages
    tot <- sum(counts_i)
    if (tot > 0) pct_mat[, i] <- counts_i / tot
  }
  
  list(
    cells  = cells,
    counts = Matrix::Matrix(counts_mat, sparse = TRUE),
    pct    = Matrix::Matrix(pct_mat, sparse = TRUE)
  )
}

# -----------------------------------------------------------------------------
# STEP 6: Compute neighborhood composition for each sample
# -----------------------------------------------------------------------------

meta_ctrl <- meta[meta[[sample_col]] == s_ctrl, , drop = FALSE]
meta_fib  <- meta[meta[[sample_col]] == s_fib, , drop = FALSE]

res_ctrl <- compute_neighcomp_one_sample(meta_ctrl, s_ctrl)
res_fib  <- compute_neighcomp_one_sample(meta_fib, s_fib)

# Combine and reorder to match Seurat object
counts_all <- cbind(res_ctrl$counts, res_fib$counts)
pct_all    <- cbind(res_ctrl$pct, res_fib$pct)

counts_all <- counts_all[, colnames(obj), drop = FALSE]
pct_all    <- pct_all[, colnames(obj), drop = FALSE]

# -----------------------------------------------------------------------------
# STEP 7: Attach assays to the Seurat object
# -----------------------------------------------------------------------------

attach_matrix_as_assay <- function(seurat_obj, assay_name, mat) {
  assay_obj <- SeuratObject::CreateAssayObject(counts = mat)
  seurat_obj[[assay_name]] <- assay_obj
  seurat_obj <- set_assay_data_compat(seurat_obj, assay = assay_name, 
                                       slot_or_layer = "data", new_data = mat)
  seurat_obj
}

assay_counts_name <- paste0("NeighComp_", ann_tag, "_rad", rad_um, "_rawcounts")
assay_pct_name    <- paste0("NeighComp_", ann_tag, "_rad", rad_um, "_pct")

if (isTRUE(cfg$neighcomp$include_rawcounts)) {
  obj <- attach_matrix_as_assay(obj, assay_counts_name, counts_all)
  cat("\nAttached assay:", assay_counts_name, "\n")
}

if (isTRUE(cfg$neighcomp$include_pct)) {
  obj <- attach_matrix_as_assay(obj, assay_pct_name, pct_all)
  cat("Attached assay:", assay_pct_name, "\n")
}

# -----------------------------------------------------------------------------
# STEP 8: Save the updated object
# -----------------------------------------------------------------------------

out_node <- file.path(
  cfg$paths$intermediate_dir,
  paste0("two_puck_NICHES_rad", rad_um, "_raw_withNeighborhoodAssays_", s_ctrl, "_", s_fib, ".rds")
)

saveRDS(obj, out_node)
cat("\nSaved:", out_node, "\n")

# -----------------------------------------------------------------------------
# STEP 9: Summary
# -----------------------------------------------------------------------------

script_end <- Sys.time()
total_time <- round(as.numeric(difftime(script_end, script_start, units = "mins")), 1)

cat("\n")
cat("=============================================================================\n")
cat("Script 04 Complete\n")
cat("=============================================================================\n")
cat("\n")
cat("Neighborhood Composition Summary:\n")
cat("  Radius:", rad_um, "µm\n")
cat("  Cell types:", K, "\n")
cat("  Total cells:", ncol(obj), "\n")
cat("\n")
cat("Runtime:", total_time, "minutes\n")
cat("Completed:", format(script_end, "%Y-%m-%d %H:%M:%S"), "\n")
cat("\n")
cat("Assays in object:\n")
print(Assays(obj))
cat("\nNext: Run 05_clustering.R\n")

