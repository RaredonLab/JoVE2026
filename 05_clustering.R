#!/usr/bin/env Rscript
# =============================================================================
# 05_clustering.R
# =============================================================================
# Perform dimensionality reduction and clustering on NICHES-derived assays.
#
# PURPOSE:
#   Groups cells into clusters based on their signaling profiles (C2N, N2C)
#   and neighborhood composition (NeighComp). This reveals distinct cellular
#   states and spatial niches.
#
# WHAT THIS SCRIPT DOES:
#   For each assay (C2N, N2C, NeighComp), we:
#     1. Run PCA for dimensionality reduction
#     2. Run UMAP for 2D visualization
#     3. Perform Louvain clustering to identify cell groupings
#     4. Generate UMAP and spatial plots
#
# WHY THIS MATTERS:
#   Clustering on neighborhood composition (NeighComp) reveals distinct spatial
#   niches — groups of cells with similar local microenvironments. Clustering
#   on C2N/N2C reveals cells with similar signaling patterns.
#
# INPUTS:
#   - intermediate/two_puck_NICHES_rad35_raw_withNeighborhoodAssays_*.rds (from Script 04)
#
# OUTPUTS:
#   - intermediate/two_puck_node_assays_rad35_clustered_*.rds
#   - figures/umap/*.png
#   - figures/spatial/*.png
#   - results/spectra/*.csv
#
# KEY PARAMETERS (from config.R):
#   - cfg$seed = 1234                     : Random seed for UMAP
#   - cfg$clustering$npcs = 30            : Number of principal components
#   - cfg$clustering$resolutions = 0.2    : Louvain resolution (all assays)
#   - cfg$clustering$umap$n_neighbors = 30
#   - cfg$clustering$umap$min_dist = 0.3
#
# USAGE:
#   Rscript 05_clustering.R
# =============================================================================

cat("=== Script 05: Clustering ===\n")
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
  library(ggplot2)
  library(patchwork)
  library(Matrix)
  library(scales)
})

cat("Loaded packages.\n")

# -----------------------------------------------------------------------------
# STEP 3: Load input data
# -----------------------------------------------------------------------------

rad_path <- file.path(cfg$paths$intermediate_dir, "radius_choice.rds")
if (!file.exists(rad_path)) {
  stop("Missing: ", rad_path, "\nRun Script 02 first.")
}

radius_choice <- readRDS(rad_path)
rad_um <- radius_choice$radius_final_um

s_ctrl <- cfg$samples$control
s_fib  <- cfg$samples$fibrosis

in_obj <- file.path(
  cfg$paths$intermediate_dir,
  paste0("two_puck_NICHES_rad", rad_um, "_raw_withNeighborhoodAssays_", s_ctrl, "_", s_fib, ".rds")
)
if (!file.exists(in_obj)) {
  stop("Missing: ", in_obj, "\nRun Script 04 first.")
}

cat("Loading:", in_obj, "\n")
obj <- readRDS(in_obj)
cat("  Cells:", ncol(obj), "\n")
cat("  Assays:", paste(Assays(obj), collapse = ", "), "\n\n")

# -----------------------------------------------------------------------------
# STEP 4: Define assay names
# -----------------------------------------------------------------------------

ann_tag <- cfg$neighcomp$annotation_tag
assay_neigh <- paste0("NeighComp_", ann_tag, "_rad", rad_um, "_rawcounts")
assay_c2n   <- paste0("C2N_rad", rad_um, "_raw")
assay_n2c   <- paste0("N2C_rad", rad_um, "_raw")

# Verify assays exist
for (a in c(assay_neigh, assay_c2n, assay_n2c)) {
  if (!a %in% Assays(obj)) {
    stop("Missing assay: ", a)
  }
}

# -----------------------------------------------------------------------------
# STEP 5: Create output directories
# -----------------------------------------------------------------------------

out_umap    <- file.path(cfg$paths$figures_dir, "umap")
out_spatial <- file.path(cfg$paths$figures_dir, "spatial")
out_spectra <- file.path(cfg$paths$results_dir, "spectra")
ensure_dir(out_umap)
ensure_dir(out_spatial)
ensure_dir(out_spectra)

# -----------------------------------------------------------------------------
# STEP 6: Define processing function for one assay
# -----------------------------------------------------------------------------
# This runs PCA → UMAP → Clustering on a single assay.

process_one_assay <- function(obj_in, assay_name, prefix, resolution) {
  
  cat("Processing assay:", assay_name, "\n")
  
  obj2 <- obj_in
  DefaultAssay(obj2) <- assay_name
  
  # Get counts and set as data
  counts <- get_assay_data_compat(obj2, assay = assay_name, slot_or_layer = "counts")
  obj2 <- set_assay_data_compat(obj2, assay = assay_name, slot_or_layer = "data", new_data = counts)
  
  # Use all features
  feats <- rownames(counts)
  VariableFeatures(obj2) <- feats
  
  # Scale data
  obj2 <- ScaleData(obj2, features = feats, verbose = FALSE)
  
  # PCA
  npcs <- min(cfg$clustering$npcs, length(feats))
  dims_use <- cfg$clustering$dims_use
  dims_use <- dims_use[dims_use <= npcs]
  if (length(dims_use) == 0) dims_use <- seq_len(npcs)
  
  red_pca  <- paste0(prefix, "_PCA")
  red_umap <- paste0(prefix, "_UMAP")
  graph_snn <- paste0(prefix, "_SNN")
  cluster_col <- paste0(prefix, "_clusters")
  
  # Use exact PCA for small feature sets
  approx_flag <- length(feats) > 200
  
  obj2 <- RunPCA(obj2, features = feats, npcs = npcs, 
                 reduction.name = red_pca, approx = approx_flag, verbose = FALSE)
  
  # UMAP
  obj2 <- RunUMAP(obj2, reduction = red_pca, dims = dims_use, 
                  reduction.name = red_umap,
                  n.neighbors = cfg$clustering$umap$n_neighbors, 
                  min.dist = cfg$clustering$umap$min_dist, 
                  verbose = FALSE)
  
  # Clustering
  obj2 <- FindNeighbors(obj2, reduction = red_pca, dims = dims_use, 
                        graph.name = graph_snn, verbose = FALSE)
  obj2 <- FindClusters(obj2, graph.name = graph_snn, 
                       resolution = resolution, verbose = FALSE)
  
  obj2[[cluster_col]] <- as.character(Idents(obj2))
  
  cat("  Clusters found:", length(unique(obj2[[cluster_col]][[1]])), "\n")
  
  list(obj = obj2, red_umap = red_umap, cluster_col = cluster_col)
}

# -----------------------------------------------------------------------------
# STEP 7: Process all three assays
# -----------------------------------------------------------------------------

cat("\n--- Running PCA/UMAP/Clustering ---\n")

res_neigh <- process_one_assay(obj, assay_neigh, "NeighComp", 
                                cfg$clustering$resolutions$NeighComp)
obj <- res_neigh$obj

res_c2n <- process_one_assay(obj, assay_c2n, "C2N", 
                              cfg$clustering$resolutions$C2N)
obj <- res_c2n$obj

res_n2c <- process_one_assay(obj, assay_n2c, "N2C", 
                              cfg$clustering$resolutions$N2C)
obj <- res_n2c$obj

# -----------------------------------------------------------------------------
# STEP 8: Define plotting functions
# -----------------------------------------------------------------------------

make_cluster_palette <- function(cluster_vec) {
  lev <- sort(unique(as.character(cluster_vec)))
  cols <- scales::hue_pal(l = 65, c = 120)(length(lev))
  names(cols) <- lev
  cols
}

plot_umap_clusters <- function(obj, red_umap, cluster_col, palette, title) {
  emb <- Embeddings(obj, red_umap)
  df <- data.frame(
    UMAP_1 = emb[, 1],
    UMAP_2 = emb[, 2],
    cluster = as.character(obj@meta.data[[cluster_col]])
  )
  df$cluster <- factor(df$cluster, levels = names(palette))
  
  p <- ggplot(df, aes(UMAP_1, UMAP_2, color = cluster)) +
    geom_point(size = 0.3, alpha = 0.8) +
    scale_color_manual(values = palette, drop = FALSE) +
    coord_fixed() +
    ggtitle(title) +
    theme_minimal(base_size = 10) +
    theme(
      legend.position = "right",
      plot.title = element_text(hjust = 0.5, size = 11)
    )
  
  # Add cluster labels at centroids
  centers <- aggregate(cbind(UMAP_1, UMAP_2) ~ cluster, data = df, FUN = median)
  p <- p + geom_text(data = centers, aes(label = cluster), 
                     color = "black", size = 3, fontface = "bold")
  p
}

plot_spatial_clusters <- function(obj, sample_name, cluster_col, palette, title) {
  meta <- obj@meta.data
  df <- data.frame(
    x = meta[[cfg$meta$x_col]],
    y = meta[[cfg$meta$y_col]],
    sample = meta[[cfg$meta$sample_col]],
    cluster = as.character(meta[[cluster_col]])
  )
  df <- df[df$sample == sample_name, , drop = FALSE]
  df$cluster <- factor(df$cluster, levels = names(palette))
  
  ggplot(df, aes(x, y, color = cluster)) +
    geom_point(size = 0.2, alpha = 0.8) +
    coord_fixed() +
    scale_color_manual(values = palette, drop = FALSE) +
    ggtitle(title) +
    theme_minimal(base_size = 10) +
    theme(
      legend.position = "right",
      plot.title = element_text(hjust = 0.5, size = 11),
      axis.title = element_blank()
    )
}

# -----------------------------------------------------------------------------
# STEP 9: Generate and save plots
# -----------------------------------------------------------------------------

cat("\n--- Generating plots ---\n")

# NeighComp plots
pal_neigh <- make_cluster_palette(obj@meta.data[[res_neigh$cluster_col]])
p_umap_neigh <- plot_umap_clusters(obj, res_neigh$red_umap, res_neigh$cluster_col, 
                                    pal_neigh, "NeighComp UMAP")
ggsave(file.path(out_umap, "NeighComp_umap.png"), p_umap_neigh, 
       width = 7, height = 5, dpi = 300)

p_spatial_neigh_fib <- plot_spatial_clusters(obj, s_fib, res_neigh$cluster_col,
                                              pal_neigh, paste0("NeighComp — ", s_fib))
ggsave(file.path(out_spatial, paste0("NeighComp_spatial_", s_fib, ".png")), 
       p_spatial_neigh_fib, width = 7, height = 5, dpi = 300)

p_spatial_neigh_ctrl <- plot_spatial_clusters(obj, s_ctrl, res_neigh$cluster_col,
                                               pal_neigh, paste0("NeighComp — ", s_ctrl))
ggsave(file.path(out_spatial, paste0("NeighComp_spatial_", s_ctrl, ".png")), 
       p_spatial_neigh_ctrl, width = 7, height = 5, dpi = 300)

cat("  NeighComp plots saved.\n")

# C2N plots
pal_c2n <- make_cluster_palette(obj@meta.data[[res_c2n$cluster_col]])
p_umap_c2n <- plot_umap_clusters(obj, res_c2n$red_umap, res_c2n$cluster_col, 
                                  pal_c2n, "C2N UMAP")
ggsave(file.path(out_umap, "C2N_umap.png"), p_umap_c2n, 
       width = 7, height = 5, dpi = 300)
cat("  C2N plots saved.\n")

# N2C plots
pal_n2c <- make_cluster_palette(obj@meta.data[[res_n2c$cluster_col]])
p_umap_n2c <- plot_umap_clusters(obj, res_n2c$red_umap, res_n2c$cluster_col, 
                                  pal_n2c, "N2C UMAP")
ggsave(file.path(out_umap, "N2C_umap.png"), p_umap_n2c, 
       width = 7, height = 5, dpi = 300)
cat("  N2C plots saved.\n")

# -----------------------------------------------------------------------------
# STEP 10: Compute cluster spectra (neighborhood composition per cluster)
# -----------------------------------------------------------------------------

cat("\n--- Computing cluster spectra ---\n")

assay_neigh_pct <- paste0("NeighComp_", ann_tag, "_rad", rad_um, "_pct")

if (assay_neigh_pct %in% Assays(obj)) {
  M_pct <- get_assay_data_compat(obj, assay = assay_neigh_pct, slot_or_layer = "counts")
  
  cl <- as.character(obj@meta.data[[res_neigh$cluster_col]])
  names(cl) <- rownames(obj@meta.data)
  
  # Mean composition per cluster
  lev <- sort(unique(cl))
  mean_list <- lapply(lev, function(k) {
    cells_k <- names(cl)[cl == k]
    subm <- M_pct[, cells_k, drop = FALSE]
    as.numeric(Matrix::rowMeans(subm))
  })
  mean_mat <- do.call(cbind, mean_list)
  rownames(mean_mat) <- rownames(M_pct)
  colnames(mean_mat) <- lev
  
  # Save wide format
  wide <- as.data.frame(t(mean_mat))
  wide$cluster <- rownames(wide)
  wide <- wide[, c("cluster", setdiff(colnames(wide), "cluster"))]
  write.csv(wide, file.path(out_spectra, "NeighComp_cluster_means.csv"), row.names = FALSE)
  
  # Cluster counts by sample
  by_sample <- as.data.frame(table(
    sample = obj@meta.data[[cfg$meta$sample_col]],
    cluster = obj@meta.data[[res_neigh$cluster_col]]
  ))
  write.csv(by_sample, file.path(out_spectra, "NeighComp_cluster_by_sample.csv"), row.names = FALSE)
  
  cat("  Spectra saved.\n")
}

# -----------------------------------------------------------------------------
# STEP 11: Save the clustered object
# -----------------------------------------------------------------------------

out_obj <- file.path(
  cfg$paths$intermediate_dir,
  paste0("two_puck_node_assays_rad", rad_um, "_clustered_", s_ctrl, "_", s_fib, ".rds")
)
saveRDS(obj, out_obj)
cat("\nSaved clustered object:", out_obj, "\n")

# -----------------------------------------------------------------------------
# STEP 12: Summary
# -----------------------------------------------------------------------------

script_end <- Sys.time()
total_time <- round(as.numeric(difftime(script_end, script_start, units = "mins")), 1)

cat("\n=== Script 05 Complete ===\n")
cat("Total runtime:", total_time, "minutes\n\n")

cat("Cluster summary:\n")
cat("  NeighComp:", length(unique(obj@meta.data[[res_neigh$cluster_col]])), "clusters\n")
cat("  C2N:", length(unique(obj@meta.data[[res_c2n$cluster_col]])), "clusters\n")
cat("  N2C:", length(unique(obj@meta.data[[res_n2c$cluster_col]])), "clusters\n")

cat("\nReductions added:\n")
print(Reductions(obj))

cat("\nNext: Run 06_differential_communication.R\n")

