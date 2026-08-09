#!/usr/bin/env Rscript
# =============================================================================
# 02_radius_selection.R
# =============================================================================
# Select the spatial radius for NICHES cell-cell communication analysis.
#
# PURPOSE:
#   Determines the optimal spatial radius for defining cell neighborhoods.
#   This is a critical parameter that affects all downstream analyses.
#
# WHAT THIS SCRIPT DOES:
#   1. Loads the two-puck dataset from Script 01
#   2. Picks a focal cell in the fibrosis sample for visualization
#   3. Sweeps multiple candidate radii (e.g., 10, 25, 35, 60 µm)
#   4. For each radius:
#      - Computes neighbor count statistics
#      - Creates visualization plots (circle overlay + epsilon-graph)
#   5. Saves the chosen radius for downstream scripts
#
# WHY THIS MATTERS:
#   NICHES defines "neighbors" as cells within a spatial radius. Too small 
#   means missing real interactions; too large means including noise.
#   This script helps you visually inspect what each radius captures.
#
# INPUTS:
#   - intermediate/xenium_two_puck_processed.rds (from Script 01)
#
# OUTPUTS:
#   - figures/radius_sweep/*.png          : Individual radius plots
#   - figures/radius_sweep_combined.png   : All radii in one figure
#   - results/radius_sweep_summary.csv    : Neighbor count statistics
#   - intermediate/radius_choice.rds      : Saved radius for Script 03
#
# KEY PARAMETERS (from config.R):
#   - cfg$radius$sweep_um = c(10, 25, 35, 60)  : Radii to evaluate
#   - cfg$radius$final_um = 35                 : Selected radius for analysis
#
# USAGE:
#   Rscript 02_radius_selection.R
# =============================================================================

start_time <- Sys.time()
cat("=== Script 02: Radius Selection ===\n")
cat("Started:", format(start_time, "%Y-%m-%d %H:%M:%S"), "\n\n")

# -----------------------------------------------------------------------------
# STEP 1: Load configuration and helpers
# -----------------------------------------------------------------------------

source("config.R")
source("helpers.R")

set.seed(cfg$seed)

# -----------------------------------------------------------------------------
# STEP 2: Load required packages
# -----------------------------------------------------------------------------
# dbscan provides frNN() for fast fixed-radius nearest neighbor search.
# patchwork combines multiple ggplot panels into one figure.

suppressPackageStartupMessages({
  library(Seurat)
  library(SeuratObject)
  library(ggplot2)
  library(patchwork)
  library(dbscan)
})

cat("Loaded packages.\n")

# -----------------------------------------------------------------------------
# STEP 3: Load the two-puck dataset
# -----------------------------------------------------------------------------
# This was created in Script 01. It contains both control and fibrosis samples.

in_file <- file.path(cfg$paths$intermediate_dir, "xenium_two_puck_processed.rds")

if (!file.exists(in_file)) {
  stop("Missing input file: ", in_file, "\nRun Script 01 first.")
}

cat("Loading:", in_file, "\n")
obj <- readRDS(in_file)

meta <- obj@meta.data
cat("Loaded", nrow(meta), "cells.\n\n")

# Extract column names from config
sample_col <- cfg$meta$sample_col
x_col      <- cfg$meta$x_col
y_col      <- cfg$meta$y_col

# -----------------------------------------------------------------------------
# STEP 4: Select a focal cell for visualization
# -----------------------------------------------------------------------------
# We pick one cell in the fibrosis sample to center our visualizations.
# The focal cell will be highlighted in the radius sweep figures.
#
# If cfg$radius$focal_cell is set, we use that specific cell.
# Otherwise, we pick one randomly (reproducibly, using the seed).

fib_sample <- cfg$samples$fibrosis
fib_cells  <- rownames(meta)[meta[[sample_col]] == fib_sample]

cat("Fibrosis sample:", fib_sample, "(", length(fib_cells), "cells )\n")

if (!is.null(cfg$radius$focal_cell)) {
  # User specified a focal cell in config.R
  focal <- cfg$radius$focal_cell
  
  # Match by rowname or cell_id column
  if (focal %in% rownames(meta)) {
    focal_cell <- focal
  } else if (focal %in% meta[[cfg$meta$cell_id_col]]) {
    focal_cell <- rownames(meta)[meta[[cfg$meta$cell_id_col]] == focal][1]
  } else {
    stop("Focal cell '", focal, "' not found in data.")
  }
  cat("Using specified focal cell:", focal_cell, "\n")
} else {
  # Pick randomly from fibrosis sample
  focal_cell <- sample(fib_cells, size = 1)
  cat("Randomly selected focal cell:", focal_cell, "\n")
}

# Get focal cell coordinates
x0 <- meta[focal_cell, x_col]
y0 <- meta[focal_cell, y_col]
cat("  Coordinates: (", round(x0, 1), ",", round(y0, 1), ") µm\n\n")

# -----------------------------------------------------------------------------
# STEP 5: Define radii to sweep and zoom window
# -----------------------------------------------------------------------------

radii    <- cfg$radius$sweep_um        # e.g., c(10, 25, 35, 60)
rad_final <- cfg$radius$final_um       # e.g., 35
zoom_hw  <- cfg$radius$zoom_halfwidth_um  # Half-width of zoom window

cat("Radii to sweep (µm):", paste(radii, collapse = ", "), "\n")
cat("Final radius (µm):", rad_final, "\n")
cat("Zoom window: ±", zoom_hw, "µm around focal cell\n\n")

# -----------------------------------------------------------------------------
# STEP 6: Compute neighbor count statistics for each radius
# -----------------------------------------------------------------------------
# For each radius, we count how many neighbors each cell in the fibrosis
# sample has within that radius. This helps justify the radius choice.
#
# We use dbscan::frNN() which is optimized for fixed-radius neighbor search.

cat("Computing neighbor statistics on fibrosis sample...\n")

coords_fib <- as.matrix(meta[fib_cells, c(x_col, y_col), drop = FALSE])

radius_summary <- data.frame(
  radius_um        = radii,
  mean_neighbors   = NA_real_,
  median_neighbors = NA_real_,
  pct_isolated     = NA_real_  # Cells with zero neighbors
)

for (i in seq_along(radii)) {
  r <- radii[i]
  
  # frNN finds all points within radius r of each point.
  # NOTE: frNN does NOT return the query point itself, so no self-correction
  # is needed. (A previous version subtracted 1 here, which undercounted every
  # neighborhood by one and misclassified 1-neighbor cells as isolated.)
  nn <- dbscan::frNN(coords_fib, eps = r, sort = FALSE)$id
  
  neighbor_counts <- lengths(nn)
  
  radius_summary$mean_neighbors[i]   <- round(mean(neighbor_counts), 1)
  radius_summary$median_neighbors[i] <- median(neighbor_counts)
  radius_summary$pct_isolated[i]     <- round(mean(neighbor_counts == 0) * 100, 1)
  
  cat("  r =", r, "µm: mean =", radius_summary$mean_neighbors[i], 
      "neighbors, isolated =", radius_summary$pct_isolated[i], "%\n")
}

# Save summary table
ensure_dir(cfg$paths$results_dir)
summary_csv <- file.path(cfg$paths$results_dir, "radius_sweep_summary.csv")
write.csv(radius_summary, summary_csv, row.names = FALSE)
cat("\nSaved:", summary_csv, "\n\n")

# -----------------------------------------------------------------------------
# STEP 7: Create visualization data (zoomed region around focal cell)
# -----------------------------------------------------------------------------
# We extract cells within a zoom window around the focal cell.
# This makes the epsilon-graph visualization tractable.

in_zoom <- rownames(meta)[
  meta[[sample_col]] == fib_sample &
  meta[[x_col]] >= (x0 - zoom_hw) & meta[[x_col]] <= (x0 + zoom_hw) &
  meta[[y_col]] >= (y0 - zoom_hw) & meta[[y_col]] <= (y0 + zoom_hw)
]

df_zoom <- data.frame(
  cell = in_zoom,
  x    = meta[in_zoom, x_col],
  y    = meta[in_zoom, y_col]
)

cat("Cells in zoom window:", nrow(df_zoom), "\n\n")

# -----------------------------------------------------------------------------
# STEP 8: Helper functions for plotting
# -----------------------------------------------------------------------------

# Generate points for a circle (for visualization)
make_circle <- function(x0, y0, r, n = 240) {
  theta <- seq(0, 2 * pi, length.out = n)
  data.frame(x = x0 + r * cos(theta), y = y0 + r * sin(theta))
}

# Build epsilon-graph edges (pairs of cells within radius r)
make_epsilon_edges <- function(df_xy, r) {
  coords <- as.matrix(df_xy[, c("x", "y"), drop = FALSE])
  if (nrow(coords) < 2) return(data.frame())
  
  # Compute pairwise distances
  D <- as.matrix(dist(coords))
  
  # Find pairs within radius (upper triangle only, to avoid duplicates)
  idx <- which(D <= r & D > 0 & upper.tri(D), arr.ind = TRUE)
  
  if (nrow(idx) == 0) return(data.frame())
  
  data.frame(
    x1 = df_xy$x[idx[, 1]], y1 = df_xy$y[idx[, 1]],
    x2 = df_xy$x[idx[, 2]], y2 = df_xy$y[idx[, 2]]
  )
}

# -----------------------------------------------------------------------------
# STEP 9: Generate plots for each radius
# -----------------------------------------------------------------------------
# For each radius, we create two panels:
#   1. Circle overlay: shows the radius as a circle around the focal cell
#   2. Epsilon-graph: shows all cell-cell connections within that radius

ensure_dir(file.path(cfg$paths$figures_dir, "radius_sweep"))

panel_list <- list()

cat("Generating plots for each radius...\n")

for (r in radii) {
  cat("  Radius:", r, "µm... ")
  
  # Circle around focal cell
  circ <- make_circle(x0, y0, r)
  
  # Panel 1: Circle overlay
  p_circle <- ggplot(df_zoom, aes(x = x, y = y)) +
    geom_point(size = 0.6, color = "grey40") +
    geom_point(data = data.frame(x = x0, y = y0), 
               size = 2.5, color = "red") +
    geom_path(data = circ, linewidth = 0.8, color = "red") +
    coord_equal() +
    labs(title = paste0("Circle (r = ", r, " µm)"),
         x = "X (µm)", y = "Y (µm)") +
    theme_classic(base_size = 10)
  
  # Epsilon-graph edges
  edges <- make_epsilon_edges(df_zoom, r)
  
  # Subsample edges if too many (for plotting speed)
  max_edges <- cfg$radius$max_edges_to_plot
  if (nrow(edges) > max_edges) {
    edges <- edges[sample.int(nrow(edges), max_edges), , drop = FALSE]
  }
  
  # Panel 2: Epsilon-graph
  p_graph <- ggplot(df_zoom, aes(x = x, y = y)) +
    geom_segment(data = edges, 
                 aes(x = x1, y = y1, xend = x2, yend = y2),
                 linewidth = 0.2, alpha = 0.5, color = "steelblue") +
    geom_point(size = 0.6, color = "grey40") +
    geom_point(data = data.frame(x = x0, y = y0), 
               size = 2.5, color = "red") +
    coord_equal() +
    labs(title = paste0("ε-graph (r = ", r, " µm)"),
         x = "X (µm)", y = "Y (µm)") +
    theme_classic(base_size = 10)
  
  # Combine panels side by side
  panel <- p_circle + p_graph + plot_layout(ncol = 2)
  panel_list[[paste0("r", r)]] <- panel
  
  # Save individual figure
  out_png <- file.path(cfg$paths$figures_dir, "radius_sweep",
                       paste0("radius_", r, "um.png"))
  ggsave(out_png, panel, width = 10, height = 4, dpi = 300)
  cat("saved.\n")
}

# -----------------------------------------------------------------------------
# STEP 10: Create combined multi-panel figure
# -----------------------------------------------------------------------------

combined <- wrap_plots(panel_list, ncol = 1)

combined_path <- file.path(cfg$paths$figures_dir, "radius_sweep_combined.png")
ggsave(combined_path, combined, 
       width = 10, height = 4 * length(radii), dpi = 300)
cat("\nSaved combined figure:", combined_path, "\n")

# -----------------------------------------------------------------------------
# STEP 11: Save radius choice for downstream scripts
# -----------------------------------------------------------------------------
# This is used by Script 03 (NICHES) to know which radius to use.

radius_choice <- list(
  radius_final_um   = rad_final,
  radius_sweep_um   = radii,
  focal_cell        = focal_cell,
  focal_x           = x0,
  focal_y           = y0,
  zoom_halfwidth_um = zoom_hw,
  fibrosis_sample   = fib_sample
)

out_choice <- file.path(cfg$paths$intermediate_dir, "radius_choice.rds")
saveRDS(radius_choice, out_choice)
cat("Saved radius choice:", out_choice, "\n")

# -----------------------------------------------------------------------------
# STEP 12: Summary
# -----------------------------------------------------------------------------

end_time <- Sys.time()
runtime_mins <- round(as.numeric(difftime(end_time, start_time, units = "mins")), 1)

cat("\n")
cat("=============================================================================\n")
cat("Script 02 Complete\n")
cat("=============================================================================\n")
cat("\n")
cat("Key Results:\n")
cat("  Selected radius:", rad_final, "µm\n")
cat("  Focal cell:", focal_cell, "\n")
cat("  Radii evaluated:", paste(radii, collapse = ", "), "µm\n")
cat("\n")
cat("Outputs:\n")
cat("  - figures/radius_sweep/*.png\n")
cat("  - figures/radius_sweep_combined.png\n")
cat("  - results/radius_sweep_summary.csv\n")
cat("  - intermediate/radius_choice.rds\n")
cat("\n")
cat("Runtime:", runtime_mins, "minutes\n")
cat("Completed:", format(end_time, "%Y-%m-%d %H:%M:%S"), "\n")
cat("\n")
cat("Next: Run 03_run_niches.R\n")
cat("=============================================================================\n")

