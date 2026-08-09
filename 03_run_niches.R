#!/usr/bin/env Rscript
# =============================================================================
# 03_run_niches.R
# =============================================================================
# Run NICHES to compute cell-cell communication scores.
#
# PURPOSE:
#   Computes ligand-receptor interaction scores between spatial neighbors.
#   This is the core analysis step that produces the communication data.
#
# WHAT THIS SCRIPT DOES:
#   1. Loads the counts-for-NICHES object from Script 01
#   2. Loads the chosen radius from Script 02
#   3. Runs NICHES on each sample (control and fibrosis) separately
#   4. Extracts and attaches node-aligned assays:
#      - C2N (Cell-to-Neighborhood): outgoing ligand expression
#      - N2C (Neighborhood-to-Cell): incoming receptor expression
#   5. Builds an edge-level object for C2C (Cell-to-Cell) analysis
#
# WHAT IS NICHES?
#   NICHES computes ligand-receptor (LR) interaction scores between spatially
#   proximal cells. For each cell pair (sender, receiver) within the radius:
#     - Looks up which ligands the sender expresses
#     - Looks up which receptors the receiver expresses
#     - Computes interaction scores for matching LR pairs
#
# INPUTS:
#   - intermediate/xenium_two_puck_counts_for_NICHES.rds (from Script 01)
#   - intermediate/radius_choice.rds (from Script 02)
#
# OUTPUTS:
#   - intermediate/two_puck_node_assays_rad35_*.rds : Node-level Seurat object
#   - intermediate/two_puck_C2C_rad35_raw_*.rds     : Edge-level Seurat object
#   - intermediate/niches_raw_<sample>_rad35.rds    : Per-sample checkpoints
#
# KEY PARAMETERS (from config.R):
#   - cfg$radius$final_um = 35           : Spatial radius in microns
#   - cfg$niches$lr_database = "fantom5" : Ligand-receptor database
#   - cfg$niches$species = "human"       : Species for LR lookup
#   - cfg$packages$niches$sha = "c0abfbe" : NICHES version (commit)
#
# RUNTIME: ~10-20 minutes depending on cell count and system.
#
# USAGE:
#   Rscript 03_run_niches.R
# =============================================================================

cat("=== Script 03: Run NICHES ===\n")
cat("Started:", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "\n\n")

# Record start time for total runtime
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
  library(NICHES)
})

cat("Loaded packages.\n")
cat("NICHES version:", as.character(packageVersion("NICHES")), "\n\n")

# -----------------------------------------------------------------------------
# STEP 3: Load input data
# -----------------------------------------------------------------------------
# We need:
#   1. The counts-for-NICHES object (RNA@data == RNA@counts)
#   2. The radius choice from Script 02

in_counts <- file.path(cfg$paths$intermediate_dir, "xenium_two_puck_counts_for_NICHES.rds")
in_radius <- file.path(cfg$paths$intermediate_dir, "radius_choice.rds")

if (!file.exists(in_counts)) {
  stop("Missing: ", in_counts, "\nRun Script 01 first.")
}
if (!file.exists(in_radius)) {
  stop("Missing: ", in_radius, "\nRun Script 02 first.")
}

cat("Loading data...\n")
obj_two <- readRDS(in_counts)
radius_choice <- readRDS(in_radius)

rad_um <- radius_choice$radius_final_um
cat("  Cells:", ncol(obj_two), "\n")
cat("  Radius:", rad_um, "µm\n\n")

# -----------------------------------------------------------------------------
# STEP 4: Extract configuration values
# -----------------------------------------------------------------------------

sample_col <- cfg$meta$sample_col
x_col      <- cfg$meta$x_col
y_col      <- cfg$meta$y_col
ct_col     <- cfg$meta$celltype_col

s_ctrl <- cfg$samples$control
s_fib  <- cfg$samples$fibrosis

# Validate required columns exist
meta <- obj_two@meta.data
assert_has_cols(meta, c(sample_col, x_col, y_col, ct_col), "obj_two@meta.data")

# -----------------------------------------------------------------------------
# STEP 5: Define function to run NICHES on one sample
# -----------------------------------------------------------------------------
# We run NICHES separately on each sample, then merge results.
# This is more memory-efficient and avoids cross-sample edges.

run_niches_one_sample <- function(obj, sample_name) {
  
  cat("------------------------------------------------------------\n")
  cat("Running NICHES for sample:", sample_name, "\n")
  
  # Subset to this sample
  cells_s <- rownames(obj@meta.data)[obj@meta.data[[sample_col]] == sample_name]
  cat("  Original cells:", length(cells_s), "\n")
  
  # Downsample if needed (for memory optimization)
  max_cells <- cfg$niches$max_cells_per_sample
  if (!is.null(max_cells) && length(cells_s) > max_cells) {
    cat("  Downsampling to", max_cells, "cells (memory optimization)\n")
    set.seed(cfg$seed)  # Reproducible sampling
    cells_s <- sample(cells_s, max_cells)
  }
  cat("  Cells for NICHES:", length(cells_s), "\n")
  
  puck <- obj[, cells_s]
  
  # Set cell type identities
  Idents(puck) <- puck@meta.data[[ct_col]]
  
  # Ensure RNA@data == RNA@counts (NICHES reads from data slot)
  DefaultAssay(puck) <- cfg$niches$assay
  puck <- set_data_equal_counts(puck, assay = cfg$niches$assay)
  
  # Metadata columns to carry through to NICHES output
  meta_to_map <- cfg$niches$meta_to_map
  meta_to_map <- meta_to_map[meta_to_map %in% colnames(puck@meta.data)]
  
  t0 <- Sys.time()
  
  # Run NICHES
  # Key parameters:
  #   - rad.set: the spatial radius in microns
  #   - k: must be NULL to use rad.set (otherwise uses k nearest neighbors)
  #   - LR.database: which ligand-receptor database to use
  #   - CellToNeighborhood: aggregate outgoing ligand expression
  #   - NeighborhoodToCell: aggregate incoming receptor expression
  #   - CellToCellSpatial: compute pairwise LR scores between cell pairs
  
  out <- NICHES::RunNICHES(
    object              = puck,
    assay               = cfg$niches$assay,
    cell_types          = ct_col,
    meta.data.to.map    = meta_to_map,
    LR.database         = cfg$niches$lr_database,
    species             = cfg$niches$species,
    position.x          = x_col,
    position.y          = y_col,
    k                   = NULL,  # Use radius instead of k-NN
    rad.set             = rad_um,
    blend               = cfg$niches$blend,
    min.cells.per.ident = cfg$niches$min_cells_per_ident,
    min.cells.per.gene  = cfg$niches$min_cells_per_gene,
    CellToCell          = FALSE,
    CellToCellSpatial   = isTRUE(cfg$niches$run_c2c),
    CellToNeighborhood  = isTRUE(cfg$niches$run_c2n),
    NeighborhoodToCell  = isTRUE(cfg$niches$run_n2c),
    CellToSystem        = FALSE,
    SystemToCell        = FALSE,
    output_format       = "seurat"
  )
  
  t1 <- Sys.time()
  cat("  Completed in", round(as.numeric(difftime(t1, t0, units = "mins")), 1), "min\n")
  
  return(out)
}

# -----------------------------------------------------------------------------
# STEP 6: Run NICHES on both samples (memory-optimized)
# -----------------------------------------------------------------------------
# We run each sample, save immediately, and clear memory before the next.
# This prevents memory accumulation on large datasets.

ckpt_ctrl <- file.path(cfg$paths$intermediate_dir, paste0("niches_raw_", s_ctrl, "_rad", rad_um, ".rds"))
ckpt_fib  <- file.path(cfg$paths$intermediate_dir, paste0("niches_raw_", s_fib, "_rad", rad_um, ".rds"))

# --- Run control sample ---
if (file.exists(ckpt_ctrl)) {
  cat("✓ Control checkpoint exists, loading:", ckpt_ctrl, "\n")
  out_ctrl <- readRDS(ckpt_ctrl)
} else {
  out_ctrl <- run_niches_one_sample(obj_two, s_ctrl)
  saveRDS(out_ctrl, ckpt_ctrl)
  cat("Saved checkpoint:", ckpt_ctrl, "\n")
}

# Clear memory before fibrosis sample
gc(verbose = FALSE)

# --- Run fibrosis sample ---
if (file.exists(ckpt_fib)) {
  cat("✓ Fibrosis checkpoint exists, loading:", ckpt_fib, "\n")
  out_fib <- readRDS(ckpt_fib)
} else {
  # Clear the input object to free memory (we already have out_ctrl saved)
  # We'll reload it after if needed
  rm(obj_two)
  gc(verbose = FALSE)
  
  # Reload just for this sample
  obj_two <- readRDS(in_counts)
  
  out_fib <- run_niches_one_sample(obj_two, s_fib)
  saveRDS(out_fib, ckpt_fib)
  cat("Saved checkpoint:", ckpt_fib, "\n")
  
  # Reload for later steps
  obj_two <- readRDS(in_counts)
}

cat("\nCheckpoints saved.\n")

# -----------------------------------------------------------------------------
# STEP 7: Extract node-aligned matrices (C2N and N2C)
# -----------------------------------------------------------------------------
# The NICHES output contains separate Seurat objects for each output type.
# We extract the matrices and attach them as assays to our original object.

extract_node_matrix <- function(niches_output, which_name, target_cells) {
  obj_n <- niches_output[[which_name]]
  if (is.null(obj_n)) return(NULL)
  
  assay_name <- DefaultAssay(obj_n)
  mat <- get_assay_data_compat(obj_n, assay = assay_name, slot_or_layer = "data")
  
  # Clean column names (NICHES adds "Neighborhood—" prefix)
  colnames(mat) <- clean_neighborhood_cellnames(colnames(mat))
  
  # Reorder to match target cell order
  mat <- mat[, target_cells, drop = FALSE]
  
  return(mat)
}

# Get cell lists
cells_ctrl <- rownames(obj_two@meta.data)[obj_two@meta.data[[sample_col]] == s_ctrl]
cells_fib  <- rownames(obj_two@meta.data)[obj_two@meta.data[[sample_col]] == s_fib]

cat("\nExtracting node-aligned matrices...\n")

C2N_ctrl <- C2N_fib <- NULL
N2C_ctrl <- N2C_fib <- NULL

if (isTRUE(cfg$niches$run_c2n)) {
  C2N_ctrl <- extract_node_matrix(out_ctrl, "CellToNeighborhood", cells_ctrl)
  C2N_fib  <- extract_node_matrix(out_fib, "CellToNeighborhood", cells_fib)
  cat("  C2N: extracted\n")
}

if (isTRUE(cfg$niches$run_n2c)) {
  N2C_ctrl <- extract_node_matrix(out_ctrl, "NeighborhoodToCell", cells_ctrl)
  N2C_fib  <- extract_node_matrix(out_fib, "NeighborhoodToCell", cells_fib)
  cat("  N2C: extracted\n")
}

# -----------------------------------------------------------------------------
# STEP 8: Attach node assays to the two-puck object
# -----------------------------------------------------------------------------
# We create a new Seurat object with the NICHES assays attached.

node_obj <- obj_two

# Helper to attach an assay
attach_assay <- function(seurat_obj, assay_name, mat) {
  assay_obj <- SeuratObject::CreateAssayObject(counts = mat)
  seurat_obj[[assay_name]] <- assay_obj
  seurat_obj <- set_assay_data_compat(seurat_obj, assay = assay_name, 
                                       slot_or_layer = "data", new_data = mat)
  return(seurat_obj)
}

# Merge matrices across samples (align by rows/features)
cbind_align_rows <- function(A, B) {
  if (is.null(A) || is.null(B)) return(NULL)
  common <- intersect(rownames(A), rownames(B))
  cbind(A[common, , drop = FALSE], B[common, , drop = FALSE])
}

if (!is.null(C2N_ctrl) && !is.null(C2N_fib)) {
  C2N_all <- cbind_align_rows(C2N_ctrl, C2N_fib)
  assay_name <- paste0("C2N_rad", rad_um, "_raw")
  node_obj <- attach_assay(node_obj, assay_name, C2N_all)
  cat("  Attached assay:", assay_name, "(", nrow(C2N_all), "features )\n")
}

if (!is.null(N2C_ctrl) && !is.null(N2C_fib)) {
  N2C_all <- cbind_align_rows(N2C_ctrl, N2C_fib)
  assay_name <- paste0("N2C_rad", rad_um, "_raw")
  node_obj <- attach_assay(node_obj, assay_name, N2C_all)
  cat("  Attached assay:", assay_name, "(", nrow(N2C_all), "features )\n")
}

# Save node-level object
node_out <- file.path(
  cfg$paths$intermediate_dir,
  paste0("two_puck_NICHES_rad", rad_um, "_raw_", s_ctrl, "_", s_fib, ".rds")
)
saveRDS(node_obj, node_out)
cat("\nSaved node-level object:", node_out, "\n")

# -----------------------------------------------------------------------------
# STEP 9: Build merged C2C edge object
# -----------------------------------------------------------------------------
# The CellToCellSpatial output is an edge-level Seurat object where:
#   - Rows = LR mechanisms (e.g., "VEGFA—KDR")
#   - Columns = cell-cell edges (e.g., "cellA—cellB")
#   - Values = LR interaction scores

if (isTRUE(cfg$niches$run_c2c)) {
  
  cat("\nBuilding edge-level C2C object...\n")
  
  c2c_ctrl <- out_ctrl[["CellToCellSpatial"]]
  c2c_fib  <- out_fib[["CellToCellSpatial"]]
  
  # Extract matrices
  get_c2c_matrix <- function(edge_obj) {
    a <- DefaultAssay(edge_obj)
    m <- tryCatch(
      get_assay_data_compat(edge_obj, assay = a, slot_or_layer = "counts"),
      error = function(e) NULL
    )
    if (is.null(m)) {
      m <- get_assay_data_compat(edge_obj, assay = a, slot_or_layer = "data")
    }
    m
  }
  
  M_ctrl <- get_c2c_matrix(c2c_ctrl)
  M_fib  <- get_c2c_matrix(c2c_fib)
  
  cat("  Control edges:", ncol(M_ctrl), "\n")
  cat("  Fibrosis edges:", ncol(M_fib), "\n")
  
  # Align LR mechanisms (rows)
  common_lr <- intersect(rownames(M_ctrl), rownames(M_fib))
  M_ctrl <- M_ctrl[common_lr, , drop = FALSE]
  M_fib  <- M_fib[common_lr, , drop = FALSE]
  
  cat("  Common LR mechanisms:", length(common_lr), "\n")
  
  # Prefix edge IDs to ensure uniqueness
  colnames(M_ctrl) <- paste0(s_ctrl, "::", colnames(M_ctrl))
  colnames(M_fib)  <- paste0(s_fib, "::", colnames(M_fib))
  
  # Combine
  M_merged <- cbind(M_ctrl, M_fib)
  
  # Create Seurat object
  c2c_name <- paste0("C2C_rad", rad_um, "_raw")
  c2c_merged <- SeuratObject::CreateSeuratObject(counts = M_merged, assay = c2c_name)
  c2c_merged <- set_assay_data_compat(c2c_merged, assay = c2c_name, 
                                       slot_or_layer = "data", new_data = M_merged)
  
  # Parse sender/receiver from edge names
  edge_names <- colnames(c2c_merged)
  edge_names_clean <- sub("^[^:]+::", "", edge_names)  # Remove sample prefix
  
  # NICHES uses "—" (em dash) as delimiter
  delim <- if (any(grepl("—", edge_names_clean, fixed = TRUE))) "—" else "-"
  parts <- strsplit(edge_names_clean, split = delim, fixed = TRUE)
  
  c2c_merged$SenderBarcode   <- vapply(parts, `[`, character(1), 1)
  c2c_merged$ReceiverBarcode <- vapply(parts, `[`, character(1), 2)
  c2c_merged$Sample <- sub("::.*$", "", edge_names)
  
  # Save
  edge_out <- file.path(
    cfg$paths$intermediate_dir,
    paste0("two_puck_C2C_rad", rad_um, "_raw_", s_ctrl, "_", s_fib, ".rds")
  )
  saveRDS(c2c_merged, edge_out)
  cat("\nSaved edge-level object:", edge_out, "\n")
  cat("  Total edges:", ncol(c2c_merged), "\n")
  cat("  LR mechanisms:", nrow(c2c_merged), "\n")
}

# -----------------------------------------------------------------------------
# STEP 10: Summary
# -----------------------------------------------------------------------------

script_end <- Sys.time()
total_time <- round(as.numeric(difftime(script_end, script_start, units = "mins")), 1)

cat("\n")
cat("=============================================================================\n")
cat("Script 03 Complete\n")
cat("=============================================================================\n")
cat("\n")
cat("NICHES Analysis Summary:\n")
cat("  Radius:", rad_um, "µm\n")
cat("  LR Database:", cfg$niches$lr_database, "\n")
cat("  NICHES version:", as.character(packageVersion("NICHES")), "\n")
cat("\n")
cat("Outputs:\n")
cat("  - Node-level object with C2N/N2C assays\n")
cat("  - Edge-level C2C object for differential communication\n")
cat("\n")
cat("Runtime:", total_time, "minutes\n")
cat("Completed:", format(script_end, "%Y-%m-%d %H:%M:%S"), "\n")
cat("\nAssays in node object:\n")
print(Assays(node_obj))
cat("\nNext: Run 04_neighborhood_composition.R\n")

