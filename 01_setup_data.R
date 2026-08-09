#!/usr/bin/env Rscript
# =============================================================================
# 01_setup_data.R
# =============================================================================
# Download public data and prepare Seurat objects for the NICHES workflow.
#
# PURPOSE:
#   Acquires data from GEO and prepares it for downstream analysis.
#   This is the data ingestion step that all other scripts depend on.
#
# WHAT THIS SCRIPT DOES:
#   1. Downloads the Seurat object from GEO (if not already present)
#   2. Subsets to TMA5 (one tissue microarray)
#   3. Subsets further to two example cores: control + fibrosis
#   4. Creates a "counts-for-NICHES" copy (required for NICHES input)
#   5. Optionally builds "plotting cores" with cell segmentations
#
# INPUTS:
#   - GEO accession: GSE250346 (downloaded automatically)
#   - config.R settings for sample selection
#
# OUTPUTS (saved to intermediate/):
#   - xenium_tma5_processed.rds      : All TMA5 samples 
#   - xenium_two_puck_processed.rds  : Just control + fibrosis 
#   - xenium_two_puck_counts_for_NICHES.rds : Same, but with counts in data slot
#   - plotting_cores/core_<sample>_plotting.rds : For spatial figures
#
# DEPENDENCIES:
#   - config.R, helpers.R
#   - Seurat, SeuratObject, data.table, arrow
#
# KEY PARAMETERS (from config.R):
#   - cfg$samples$control  = "VUHD090"     (healthy control)
#   - cfg$samples$fibrosis = "TILD049MA"   (fibrosis case, 11,140 cells)
#   - cfg$samples$tma_keep = "TMA5"        (tissue microarray)
#
# RUNTIME: ~5-10 min (mostly I/O); skips steps if outputs already exist.
#
# USAGE:
#   Rscript 01_setup_data.R
# =============================================================================

# Track start time for logging
start_time <- Sys.time()
cat("=== Script 01: Setup Data ===\n")
cat("Started:", format(start_time, "%Y-%m-%d %H:%M:%S"), "\n\n")

# -----------------------------------------------------------------------------
# STEP 1: Load configuration and helpers
# -----------------------------------------------------------------------------
# Every script starts by loading config.R (user settings) and helpers.R (utilities).
# This ensures all scripts share the same parameters.

source("config.R")
source("helpers.R")

# Set random seed for reproducibility
# (Not strictly needed here, but good practice for consistency)
set.seed(cfg$seed)

# -----------------------------------------------------------------------------
# STEP 2: Load required packages
# -----------------------------------------------------------------------------
# We suppress startup messages to keep output clean.
# Seurat and SeuratObject are the core packages for single-cell/spatial data.

suppressPackageStartupMessages({
  library(Seurat)
  library(SeuratObject)
})

cat("Loaded Seurat version:", as.character(packageVersion("Seurat")), "\n")

# -----------------------------------------------------------------------------
# STEP 3: Create output directories
# -----------------------------------------------------------------------------
# ensure_dir() creates directories if they don't exist.
# This is idempotent — safe to run multiple times.

ensure_dir(cfg$paths$data_dir)
ensure_dir(cfg$paths$intermediate_dir)
ensure_dir(cfg$paths$results_dir)
ensure_dir(cfg$paths$figures_dir)

cat("Output directories ready.\n\n")

# -----------------------------------------------------------------------------
# STEP 4: Define output file paths
# -----------------------------------------------------------------------------
# We define paths upfront so we can check if files already exist (idempotency).

out_tma5   <- file.path(cfg$paths$intermediate_dir, "xenium_tma5_processed.rds")
out_two    <- file.path(cfg$paths$intermediate_dir, "xenium_two_puck_processed.rds")
out_counts <- file.path(cfg$paths$intermediate_dir, "xenium_two_puck_counts_for_NICHES.rds")

# -----------------------------------------------------------------------------
# STEP 5: Load or download TMA5 data
# -----------------------------------------------------------------------------
# If the TMA5 file already exists (from a previous run), we load it.
# Otherwise, we download from GEO. This makes the script idempotent:
# running it multiple times won't re-download data unnecessarily.

if (file.exists(out_tma5)) {
  cat("✓ Found existing:", out_tma5, "\n")
  cat("  (Delete this file to force re-download from GEO)\n\n")
  obj_tma <- readRDS(out_tma5)
  
} else {
  # -------------------------------------------------------------------------
  # Case 2: Download from GEO
  # -------------------------------------------------------------------------
  # This downloads the pre-processed Seurat object from NCBI GEO.
  # File size: ~2 GB (compressed). This is the rate-limiting step.
  # The GEO object contains all TMAs; we subset to TMA5 afterward.
  
  cat("Downloading data from GEO...\n")
  cat("  Accession: ", cfg$geo$accession, "\n")
  cat("  File:      ", cfg$geo$rds_filename, "\n")
  cat("  (This may take 5-10 minutes depending on your connection)\n\n")
  
  # Create directory for GEO downloads
  geo_dir <- file.path(cfg$paths$data_dir, "geo", cfg$geo$accession)
  ensure_dir(geo_dir)
  
  # Download the Seurat RDS file
  geo_rds <- file.path(geo_dir, cfg$geo$rds_filename)
  url_rds <- geo_suppl_url(cfg$geo$accession, cfg$geo$rds_filename)
  
  download_if_missing(url_rds, geo_rds, overwrite = FALSE)
  
  # Read the full object (all TMAs)
  cat("Reading full Seurat object from GEO...\n")
  obj_full <- readRDS(geo_rds)
  cat("  Total cells in GEO object:", ncol(obj_full), "\n")
  
  # Subset to TMA5 only
  cat("Subsetting to", cfg$samples$tma_keep, "...\n")
  tma_col  <- cfg$meta$tma_col
  tma_keep <- cfg$samples$tma_keep
  
  if (!tma_col %in% colnames(obj_full@meta.data)) {
    stop("Metadata column '", tma_col, "' not found. Check cfg$meta$tma_col.")
  }
  
  cells_tma <- rownames(obj_full@meta.data)[obj_full@meta.data[[tma_col]] == tma_keep]
  if (length(cells_tma) == 0) {
    stop("No cells found for ", tma_keep, ". Check cfg$samples$tma_keep.")
  }
  
  obj_tma <- obj_full[, cells_tma]
  cat("  TMA5 cells:", ncol(obj_tma), "\n")
  
  # Clean up memory (the full object is large)
  rm(obj_full)
  gc()
  
  # Save the TMA5 subset (so we don't have to re-download next time)
  saveRDS(obj_tma, out_tma5)
  cat("Saved:", out_tma5, "\n\n")
}

# -----------------------------------------------------------------------------
# STEP 6: Show available samples in TMA5
# -----------------------------------------------------------------------------
# This confirms we have the expected samples before subsetting.

cat("=== Samples in TMA5 ===\n")
sample_table <- table(obj_tma@meta.data[[cfg$meta$sample_col]])
print(sample_table)
cat("\n")

# -----------------------------------------------------------------------------
# STEP 7: Subset to the two demonstration samples
# -----------------------------------------------------------------------------
# We select:
#   - cfg$samples$control  : healthy control (VUHD090)
#   - cfg$samples$fibrosis : fibrosis case (TILD299MA)
#
# This is the "two puck" dataset used throughout the workflow.

s_ctrl <- cfg$samples$control
s_fib  <- cfg$samples$fibrosis

cat("Subsetting to:\n")
cat("  Control:", s_ctrl, "(", sample_table[s_ctrl], "cells )\n")
cat("  Fibrosis:", s_fib, "(", sample_table[s_fib], "cells )\n\n")

if (file.exists(out_two)) {
  cat("✓ Two-puck object already exists:", out_two, "\n")
  obj_two <- readRDS(out_two)
} else {
  sample_col <- cfg$meta$sample_col
  cells_keep <- rownames(obj_tma@meta.data)[
    obj_tma@meta.data[[sample_col]] %in% c(s_ctrl, s_fib)
  ]
  
  obj_two <- obj_tma[, cells_keep]
  
  # Ensure cell identifiers are set correctly
  obj_two <- ensure_cell_identifiers(obj_two, cfg)
  
  saveRDS(obj_two, out_two)
  cat("Saved:", out_two, "\n")
}

cat("Two-puck object:", ncol(obj_two), "cells\n\n")

# -----------------------------------------------------------------------------
# STEP 8: Create counts-for-NICHES copy
# -----------------------------------------------------------------------------
# NICHES expects gene expression values in the "data" slot of the RNA assay.
# By default, Seurat stores normalized values there after NormalizeData().
# 
# For NICHES, we want RAW COUNTS (not normalized). So we copy:
#   RNA@counts → RNA@data
#
# This is a quirk of how NICHES reads input data.

if (file.exists(out_counts)) {
  cat("✓ Counts-for-NICHES object already exists:", out_counts, "\n")
  obj_counts <- readRDS(out_counts)
} else {
  cat("Creating counts-for-NICHES object...\n")
  cat("  (Copying RNA@counts → RNA@data for NICHES input)\n")
  
  obj_counts <- obj_two
  assay_rna <- cfg$niches$assay
  DefaultAssay(obj_counts) <- assay_rna
  
  # Get raw counts
  counts <- get_assay_data_compat(obj_counts, assay = assay_rna, slot_or_layer = "counts")
  
  # Set data slot = counts (this is what NICHES reads)
  obj_counts <- set_assay_data_compat(
    obj_counts, 
    assay = assay_rna, 
    slot_or_layer = "data", 
    new_data = counts
  )
  
  saveRDS(obj_counts, out_counts)
  cat("Saved:", out_counts, "\n")
}

# -----------------------------------------------------------------------------
# STEP 9: Build plotting cores (optional, for spatial figures with segmentations)
# -----------------------------------------------------------------------------
# Plotting cores are Seurat objects that include cell segmentation polygons.
# They enable high-quality spatial figures using ImageDimPlot().
#
# TWO MODES:
#   A) Pre-split mode: If per-sample directories exist in data/raw/TMA5_runs/<sample>/
#      with cell_boundaries.csv.gz, cells.csv.gz, cell_feature_matrix.h5, experiment.xenium
#      → Uses these directly (fast, no download required)
#
#   B) Tarball mode: Downloads the IPFTMA5 tarball (~45GB) from GEO and extracts
#      → Required for HPC/fresh installs
#
# To use pre-split mode, copy from HPC:
#   rsync -avP TMA5_runs/{TILD049MA,VUHD090} user@local:REFACTOR/data/raw/TMA5_runs/

if (isTRUE(cfg$plotting_cores$build_plotting_cores)) {
  
  cat("\n=== Building Plotting Cores ===\n")
  cat("(This enables spatial plots with cell segmentations)\n\n")
  
  suppressPackageStartupMessages({
    library(data.table)
    library(arrow)
  })
  
  # Create plotting cores directory
  out_plot_dir <- cfg$paths$plotting_cores_dir
  ensure_dir(out_plot_dir)
  
  # Determine which samples to build
  samples_to_build <- cfg$plotting_cores$samples_to_build
  if (is.null(samples_to_build)) {
    samples_to_build <- c(s_ctrl, s_fib)
  }
  
  raw_dir <- file.path(cfg$paths$data_dir, "raw")
  ensure_dir(raw_dir)
  run_dir_root <- file.path(raw_dir, "TMA5_runs")
  
  # ---------------------------------------------------------------------------
  # Check for pre-split per-sample directories (fast path)
  # ---------------------------------------------------------------------------
  # Required files per sample for LoadXenium with segmentations:
  required_files <- c("cell_boundaries.csv.gz", "cells.csv.gz", 
                      "cell_feature_matrix.h5", "experiment.xenium")
  
  check_presplit <- function(sample_name) {
    sample_dir <- file.path(run_dir_root, sample_name)
    if (!dir.exists(sample_dir)) return(FALSE)
    all(file.exists(file.path(sample_dir, required_files)))
  }
  
  presplit_available <- all(sapply(samples_to_build, check_presplit))
  
  if (presplit_available) {
    cat("✓ Found pre-split per-sample directories in:\n")
    cat("  ", run_dir_root, "\n")
    cat("  Skipping tarball download (fast path).\n\n")
    use_presplit <- TRUE
    
  } else {
    cat("Pre-split directories not found. Checking for IPFTMA5 tarball...\n")
    use_presplit <- FALSE
    
    # Download and extract tarball
  ipft_tar <- file.path(raw_dir, cfg$geo$ipft_tarball)
  ipft_extract_dir <- file.path(raw_dir, "IPFTMA5_extracted")
  
  if (!file.exists(ipft_tar)) {
      cat("Downloading IPFTMA5 tarball (cell boundaries, ~45GB)...\n")
      cat("NOTE: For faster setup, copy pre-split directories from HPC:\n")
      cat("  rsync -avP TMA5_runs/{TILD049MA,VUHD090} REFACTOR/data/raw/TMA5_runs/\n\n")
    url_ipft <- geo_suppl_url(cfg$geo$accession, cfg$geo$ipft_tarball)
    download_if_missing(url_ipft, ipft_tar, overwrite = FALSE)
  } else {
    cat("✓ IPFTMA5 tarball exists:", ipft_tar, "\n")
  }
  
  # Extract tarball
  marker_file <- file.path(ipft_extract_dir, ".extracted_ok")
  if (!file.exists(marker_file)) {
    cat("Extracting IPFTMA5 tarball...\n")
    ensure_dir(ipft_extract_dir)
    utils::untar(ipft_tar, exdir = ipft_extract_dir)
    file.create(marker_file)
    cat("  Done.\n")
  } else {
    cat("✓ IPFTMA5 already extracted.\n")
  }
  
  # Find the Xenium directory
  exp_files <- list.files(ipft_extract_dir, pattern = "^experiment\\.xenium$", 
                          recursive = TRUE, full.names = TRUE)
  if (length(exp_files) == 0) {
    stop("Could not find experiment.xenium in extracted IPFTMA5")
  }
  ipft_dir <- dirname(exp_files[1])
  cat("IPFTMA5 base dir:", ipft_dir, "\n\n")
  
  # Read slide-level cells and boundaries
  cat("Reading slide-level cells and boundaries...\n")
  cells_all <- data.table::fread(file.path(ipft_dir, "cells.csv.gz"))
  bounds_all <- data.table::fread(file.path(ipft_dir, "cell_boundaries.csv.gz"))
  cat("  Total cells:", nrow(cells_all), "\n")
  cat("  Total boundary points:", nrow(bounds_all), "\n\n")
  }
  
  ensure_dir(run_dir_root)
  
  # ---------------------------------------------------------------------------
  # Build one plotting core per sample
  # ---------------------------------------------------------------------------
  for (sample_name in samples_to_build) {
    
    out_core <- file.path(out_plot_dir, paste0("core_", sample_name, "_plotting.rds"))
    
    if (file.exists(out_core) && !isTRUE(cfg$plotting_cores$force_rebuild)) {
      cat("✓ Plotting core exists:", out_core, "\n")
      next
    }
    
    cat("Building plotting core for:", sample_name, "\n")
    
    cell_id_col <- cfg$meta$cell_id_col
    sample_col <- cfg$meta$sample_col
    
    analysis_ids <- obj_tma@meta.data[obj_tma@meta.data[[sample_col]] == sample_name, cell_id_col]
    analysis_ids <- as.character(analysis_ids)
    cat("  Cells in processed data:", length(analysis_ids), "\n")
    
    run_dir <- file.path(run_dir_root, sample_name)
    
    if (use_presplit) {
      # -----------------------------------------------------------------------
      # PRE-SPLIT MODE: Use existing per-sample directory
      # -----------------------------------------------------------------------
      cat("  Using pre-split directory:", run_dir, "\n")
      
      # Read cells and boundaries from pre-split directory
      cells_file <- file.path(run_dir, "cells.csv.gz")
      bounds_file <- file.path(run_dir, "cell_boundaries.csv.gz")
      
      cells_core <- data.table::fread(cells_file)
      bounds_core <- data.table::fread(bounds_file)
      
      # Subset to cells present in our analysis
      cells_core <- cells_core[cells_core$cell_id %in% analysis_ids, ]
      bounds_core <- bounds_core[bounds_core$cell_id %in% cells_core$cell_id, ]
      cat("  Cells matched:", nrow(cells_core), "\n")
      
      if (nrow(cells_core) == 0) {
        warning("No cells found for sample: ", sample_name, " — skipping")
        next
      }
      
      # Write subset as parquet for LoadXenium (keep originals intact)
      arrow::write_parquet(as.data.frame(cells_core), file.path(run_dir, "cells.parquet"))
      arrow::write_parquet(as.data.frame(bounds_core), file.path(run_dir, "cell_boundaries.parquet"))
      
    } else {
      # -----------------------------------------------------------------------
      # TARBALL MODE: Create per-sample directory from whole-slide data
      # -----------------------------------------------------------------------
    cells_core <- cells_all[cells_all$cell_id %in% analysis_ids, ]
    bounds_core <- bounds_all[bounds_all$cell_id %in% cells_core$cell_id, ]
    cat("  Cells matched in IPFTMA5:", nrow(cells_core), "\n")
    
    if (nrow(cells_core) == 0) {
      warning("No cells found for sample: ", sample_name, " — skipping")
      next
    }
    
    # Create per-sample Xenium directory
    if (dir.exists(run_dir)) unlink(run_dir, recursive = TRUE)
    ensure_dir(run_dir)
    
      # Copy required files from extracted tarball
    file.copy(file.path(ipft_dir, "experiment.xenium"), run_dir, overwrite = TRUE)
    file.copy(file.path(ipft_dir, "morphology.ome.tif"), run_dir, overwrite = TRUE)
    file.copy(file.path(ipft_dir, "cell_feature_matrix.h5"), run_dir, overwrite = TRUE)
    
    # Copy molecules file if requested
    if (isTRUE(cfg$plotting_cores$include_molecules)) {
      mol_files <- list.files(ipft_dir, pattern = "transcripts\\.(parquet|csv\\.gz)", full.names = TRUE)
      if (length(mol_files) > 0) {
        file.copy(mol_files[1], run_dir, overwrite = TRUE)
      }
    }
    
    # Write subset cells/boundaries as parquet
    arrow::write_parquet(as.data.frame(cells_core), file.path(run_dir, "cells.parquet"))
    arrow::write_parquet(as.data.frame(bounds_core), file.path(run_dir, "cell_boundaries.parquet"))
    }
    
    # Load with Seurat
    cat("  Loading Xenium data with segmentations...\n")
    core <- Seurat::LoadXenium(
      data.dir = run_dir,
      fov = "fov",
      assay = "Xenium",
      mols.qv.threshold = 20,
      cell.centroids = TRUE,
      molecule.coordinates = isTRUE(cfg$plotting_cores$include_molecules),
      segmentations = "cell"
    )
    
    # Activate segmentations boundary
    if (length(core@images) > 0) {
      fov <- if ("fov" %in% names(core@images)) "fov" else names(core@images)[1]
      bnames <- tryCatch(names(core[[fov]]@boundaries), error = function(e) character(0))
      if ("segmentation" %in% bnames) {
        tryCatch(DefaultBoundary(core[[fov]]) <- "segmentation", error = function(e) NULL)
      }
    }
    
    # Attach metadata from processed object
    meta_s <- obj_tma@meta.data[obj_tma@meta.data[[sample_col]] == sample_name, , drop = FALSE]
    meta_s$cell_id <- as.character(meta_s[[cell_id_col]])
    rownames(meta_s) <- meta_s$cell_id
    
    core@meta.data$cell_id <- rownames(core@meta.data)
    
    keep <- intersect(core@meta.data$cell_id, rownames(meta_s))
    core <- subset(core, cells = rownames(core@meta.data)[core@meta.data$cell_id %in% keep])
    core@meta.data$cell_id <- rownames(core@meta.data)
    core@meta.data$full_cell_id <- paste0(sample_name, "_", core@meta.data$cell_id)
    
    # Add metadata columns
    drop_cols <- c(cfg$meta$x_col, cfg$meta$y_col)
    add_cols <- setdiff(colnames(meta_s), drop_cols)
    meta_add <- meta_s[core@meta.data$cell_id, add_cols, drop = FALSE]
    rownames(meta_add) <- rownames(core@meta.data)
    core <- AddMetaData(core, metadata = meta_add)
    
    # Save
    saveRDS(core, out_core)
    cat("  Saved:", out_core, "\n\n")
  }
  
  cat("Plotting cores complete.\n")
}

# -----------------------------------------------------------------------------
# STEP 10: Summary
# -----------------------------------------------------------------------------

# Calculate runtime
end_time <- Sys.time()
runtime_mins <- round(as.numeric(difftime(end_time, start_time, units = "mins")), 1)

cat("\n")
cat("=============================================================================\n")
cat("Script 01 Complete\n")
cat("=============================================================================\n")
cat("\n")
cat("Outputs:\n")
cat("  1. xenium_tma5_processed.rds           :", ncol(obj_tma), "cells (all TMA5)\n")
cat("  2. xenium_two_puck_processed.rds       :", ncol(obj_two), "cells\n")
cat("     - Control:", s_ctrl, "\n")
cat("     - Fibrosis:", s_fib, "\n")
cat("  3. xenium_two_puck_counts_for_NICHES.rds : ready for NICHES\n")
if (isTRUE(cfg$plotting_cores$build_plotting_cores)) {
  cat("  4. plotting_cores/                     : for spatial figures with segmentations\n")
}
cat("\n")
cat("Runtime:", runtime_mins, "minutes\n")
cat("Completed:", format(end_time, "%Y-%m-%d %H:%M:%S"), "\n")
cat("\n")
cat("Next: Run 02_radius_selection.R\n")
cat("=============================================================================\n")

