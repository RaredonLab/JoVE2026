#!/usr/bin/env Rscript
# =============================================================================
# 07_figures.R
# =============================================================================
# Publication-ready figure generation for JoVE methods paper.
#
# WHAT THIS SCRIPT DOES:
#   Generates all publication figures for the JoVE methods paper.
#   All cell IDs are hardcoded in config.R for reproducibility.
#
# CELL IDs USED (from config.R):
#   - fibrosis_highlight (kjmeppap-1): Fig1, Fig3, Fig8, Fig9, Fig10, Fig12 - Inflammatory Fibroblast
#   - dense_demo (banddohf-1): Fig2 - cell with 11 neighbors
#   - radius_sweep (klppibfn-1): Fig6 - near tissue edge
#   - fig3_sender/receiver: LR wiring demonstration (FN1—ITGB1)
#
# OUTPUTS (saved to figures/publication/):
# Note: Figure naming conventions may have changed since the original script was written,
# and final panel numbering may not match the original script. Please refer 
# to the manuscript for the correct figure numbering. 
# 
#   FIGURE 1 - Gene Expression Space (highlight: kjmeppap-1)
#   - Fig1A_VUHD090_celltype.png       : Control tissue by cell type (with legend)
#   - Fig1AA_VUHD090_celltype_nolegend.png
#   - Fig1B_TILD049MA_celltype.png     : Fibrosis tissue (with legend + highlight)
#   - Fig1BB_TILD049MA_celltype_nolegend.png
#   - Fig1C_zoom_celltype.png          : Zoomed fibrosis with 35µm radius circle
#   - Fig1D_UMAP_celltype.png          : Gene expression UMAP (with legend + highlight)
#   - Fig1DD_UMAP_celltype_nolegend.png
#   - Fig1E_cluster_spectra.png        : Marker genes for highlighted cell type
#   - Fig1PATCH.png                    : Combined panel
#
#   FIGURE 2 - Radius Demonstration (highlight: banddohf-1)
#   - Fig2A_tissue_grey.png            : Full tissue grey with red circle
#   - Fig2B_zoom_grey.png              : Zoom grey with radius circle
#   - Fig2C1-C3_manycircles_r*.png     : Many circles at 10/35/60µm
#   - Fig2D1-D3_epsilon_r*.png         : Epsilon graphs at 10/35/60µm
#   - Fig2PATCH.png                    : Combined panel
#
#   FIGURE 3 - LR Wiring (sender: kjmeppap-1, receiver: kjmfimjl-1)
#   - Fig3A_FN1_ITGB1.png              : LR wiring with transcripts + arrow
#   - Fig3AA_cells_only.png            : Same cells, no transcripts/arrow
#
#   FIGURE 6 - Radius Sweep (highlight: klppibfn-1)
#   - Fig6_radius_sweep.png            : Circle + epsilon at 4 radii (black/white)
#
#   FIGURE 8 - Neighborhood Spaces (highlight: kjmeppap-1)
#   - Fig8A_C2N_tissue.png             : Tissue colored by C2N clusters
#   - Fig8B_C2N_zoom.png               : Zoom by C2N
#   - Fig8C_C2N_umap.png               : C2N UMAP
#   - Fig8D_N2C_tissue.png             : Tissue colored by N2C clusters
#   - Fig8E_N2C_zoom.png               : Zoom by N2C
#   - Fig8F_N2C_umap.png               : N2C UMAP
#   - Fig8G_NeighComp_tissue.png       : Tissue colored by NeighComp clusters
#   - Fig8H_NeighComp_zoom.png         : Zoom by NeighComp
#   - Fig8I_NeighComp_umap.png         : NeighComp UMAP
#   - Fig8J_C2N_spectral.png           : C2N cluster profile
#   - Fig8K_N2C_spectral.png           : N2C cluster profile
#   - Fig8L_NeighComp_spectral.png     : NeighComp cluster profile
#
#   FIGURE 9 - Outgoing C2N Signals (highlight: kjmeppap-1)
#   - Fig9A_connectivity_all.png       : All outgoing edges from central cell
#   - Fig9B_COL1A2_CD44.png            : COL1A2—CD44 outgoing signals
#   - Fig9C_FN1_CD44.png               : FN1—CD44 outgoing signals
#   - Fig9D_COL1A2_ITGB1.png            : COL1A2—ITGB1 outgoing signals
#   - Fig9E_FN1_ITGB1.png               : FN1—ITGB1 outgoing signals
#   - Fig9F_FN1_ITGA3.png               : FN1—ITGA3 outgoing signals
#
#   FIGURE 10 - Fibrotic Focus Highlight (NeighComp Cluster 5)
#   - Fig10A_focus_highlight.png       : Full tissue with Cluster 5 highlighted + circle
#   - Fig10B_focus_zoom.png            : Zoom on highlight cell
#   - Fig10C_edges_zoom.png            : Zoom with intra vs extra cluster edges
#
#   FIGURE 11 - Differential Communication
#   - Fig11_volcano_diffcomm.png       : Volcano plot of differential LR
#
#   FIGURE 12 - Tissue-Wide LR Wiring (Top 5 Differential LRs)
#   - Fig12A_wiring_VIM_CD44.png       : VIM—CD44 wiring (tissue + highlight)
#   - Fig12A_wiring_VIM_CD44_zoom.png  : VIM—CD44 wiring zoom
#   - Fig12B_wiring_FN1_ITGB1.png      : FN1—ITGB1 wiring (tissue + highlight)
#   - Fig12B_wiring_FN1_ITGB1_zoom.png : FN1—ITGB1 wiring zoom
#   - Fig12C_wiring_FN1_CD44.png       : FN1—CD44 wiring (tissue + highlight)
#   - Fig12C_wiring_FN1_CD44_zoom.png  : FN1—CD44 wiring zoom
#   - Fig12D_wiring_COL1A2_ITGB1.png   : COL1A2—ITGB1 wiring (tissue + highlight)
#   - Fig12D_wiring_COL1A2_ITGB1_zoom.png : COL1A2—ITGB1 wiring zoom
#   - Fig12E_wiring_COL1A2_CD44.png    : COL1A2—CD44 wiring (tissue + highlight)
#   - Fig12E_wiring_COL1A2_CD44_zoom.png : COL1A2—CD44 wiring zoom
#
# USAGE:
#   Rscript 07_figures.R
# =============================================================================

cat("=== Script 07: Publication Figures ===\n")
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
  library(dplyr)
  library(patchwork)
  library(scales)
  library(ggrepel)
  library(Matrix)
  library(ggforce)  # For geom_circle
  library(sf)       # For polygon operations in Fig3A
})

cat("Loaded packages.\n")

# -----------------------------------------------------------------------------
# STEP 3: Setup output directory
# -----------------------------------------------------------------------------

out_dir <- file.path(cfg$paths$figures_dir, "publication")
ensure_dir(out_dir)

DPI <- cfg$plots$dpi

# -----------------------------------------------------------------------------
# STEP 4: Load all required data
# -----------------------------------------------------------------------------

cat("\nLoading data...\n")

# Radius choice
rad_path <- file.path(cfg$paths$intermediate_dir, "radius_choice.rds")
if (!file.exists(rad_path)) stop("Missing radius_choice.rds")
radius_choice <- readRDS(rad_path)
rad_um <- radius_choice$radius_final_um

s_ctrl <- cfg$samples$control
s_fib  <- cfg$samples$fibrosis

# Node object (clustered)
node_path <- file.path(
  cfg$paths$intermediate_dir,
  paste0("two_puck_node_assays_rad", rad_um, "_clustered_", s_ctrl, "_", s_fib, ".rds")
)
if (!file.exists(node_path)) stop("Missing clustered node object")
node_obj <- readRDS(node_path)
cat("  Node object:", ncol(node_obj), "cells\n")

# C2C object (for wiring)
c2c_path <- file.path(
  cfg$paths$intermediate_dir,
  paste0("two_puck_C2C_rad", rad_um, "_raw_", s_ctrl, "_", s_fib, ".rds")
)
if (file.exists(c2c_path)) {
  c2c_obj <- readRDS(c2c_path)
  cat("  C2C object:", ncol(c2c_obj), "edges\n")
} else {
  c2c_obj <- NULL
  cat("  C2C object: not found\n")
}

# Differential communication results
perm_path <- file.path(cfg$paths$results_dir, "diffcomm", "permutation_results.csv")
top_lrs_path <- file.path(cfg$paths$results_dir, "diffcomm", "top_selected_LRs.csv")

if (file.exists(perm_path)) {
  perm_results <- read.csv(perm_path, stringsAsFactors = FALSE)
  cat("  Permutation results:", nrow(perm_results), "LRs\n")
} else {
  perm_results <- NULL
  cat("  Permutation results: not found\n")
}

if (file.exists(top_lrs_path)) {
  top_lrs <- read.csv(top_lrs_path, stringsAsFactors = FALSE)
  cat("  Top LRs:", nrow(top_lrs), "selected\n")
} else {
  top_lrs <- NULL
}

# Plotting cores (for segmentation figures)
pc_dir <- cfg$paths$plotting_cores_dir
pc_fib <- file.path(pc_dir, paste0("core_", s_fib, "_plotting.rds"))
pc_ctrl <- file.path(pc_dir, paste0("core_", s_ctrl, "_plotting.rds"))

have_plotting_cores <- file.exists(pc_fib) && file.exists(pc_ctrl)
if (have_plotting_cores) {
  core_fib <- readRDS(pc_fib)
  core_ctrl <- readRDS(pc_ctrl)
  cat("  Plotting cores: loaded\n")
} else {
  core_fib <- NULL
  core_ctrl <- NULL
  cat("  Plotting cores: not found (will use scatter plots)\n")
}

cat("\n")

# =============================================================================
# COLOR PALETTES
# =============================================================================

# NeighComp palette
neighcomp_palette <- c(
  "0" = "#06bdbd", "1" = "#086ec2", "2" = "#780518", "3" = "#5F9EA0",
  "4" = "#ff0080", "5" = "#1eb500", "6" = "#983b9c", "7" = "#fffb03",
  "8" = "#025252", "9" = "#522d2d", "10" = "#00f2ff", "11" = "#2200ff",
  "12" = "#7B68EE", "13" = "#9370DB", "14" = "#DDA0DD", "15" = "#cc6600"
)

# C2N palette (pastels)
c2n_palette <- c(
  "0" = "#FFB3BA", "1" = "#BAFFC9", "2" = "#BAE1FF", "3" = "#f5f562",
  "4" = "#FFDFBA", "5" = "#E0BBE4", "6" = "#D4F0F0", "7" = "#e3bca6",
  "8" = "#D5E8D4", "9" = "#f0d586", "10" = "#F4CCCC", "11" = "#D9EAD3",
  "12" = "#CFE2F3", "13" = "#ffffff", "14" = "#e39aba", "15" = "#D0E0E3"
)

# N2C palette (earthy)
n2c_palette <- c(
  "0" = "#8B7355", "1" = "#bd6822", "2" = "#708090", "3" = "#7d9c1f",
  "4" = "#537357", "5" = "#8B4513", "6" = "#4f4b4b", "7" = "#A0522D",
  "8" = "#4A5D23", "9" = "#8B7765"
)

# Cell type palette (Jove publication style)
Type_Jove_celltypes_palette <- c(
  "Activated Fibrotic FBs"="#AAFFC3","Adventitial FBs"="#808000","Alveolar FBs"="#FFD8B1",
  "Alveolar Macrophages"="#000075","Arteriole"="#9A6324","AT1"="#DCBEFF","AT2"="#FFFAC8",
  "B cells"="#4682B4","Basal"="#E6BEFF","Basophils"="#F58231","Capillary"="#FFDBA4",
  "CD4+ T-cells"="#00FFFF","CD8+ T-cells"="#3CB371","cDCs"="#FFE135","Goblet"="#32CD32",
  "Inflammatory FBs"="#A52A2A","Interstitial Macrophages"="#FA8072","KRT5-/KRT17+"="#F0E68C",
  "Lymphatic"="#00CED1","Macrophages - IFN-activated"="#E6194B","Mast"="#42D4F4",
  "Migratory DCs"="#F032E6","Monocytes/MDMs"="#FABEBE","Multiciliated"="#469990",
  "Myofibroblasts"="#800000","Neutrophils"="#911EB4","NK/NKT"="#9ACD32","pDCs"="#E6E62E",
  "Plasma"="#FF4500","PNEC"="#C71585","Proliferating Airway"="#7B68EE",
  "Proliferating AT2"="#DEB887","Proliferating FBs"="#DAA520","Proliferating Myeloid"="#BC8F8F",
  "Proliferating NK/NKT"="#8FBC8F","Proliferating T-cells"="#B8860B","RASC"="#FF69B4",
  "Secretory"="#20B2AA","SMCs/Pericytes"="#CD5C5C","SPP1+ Macrophages"="#800080",
  "Subpleural FBs"="#008080","Transitional AT2"="#BDB76B","Tregs"="#FFC0CB","Venous"="#DC143C"
)

# =============================================================================
# FIGURE 1: Gene Expression Space (highlight: kjmeppap-1)
# =============================================================================
# Fig1A  : Control tissue (VUHD090) colored by cell type with legend
# Fig1AA : Same without legend
# Fig1B  : Fibrosis tissue (TILD049MA) colored by cell type with legend + highlight
# Fig1BB : Same without legend + highlight
# Fig1C  : Zoomed fibrosis region with 35µm radius circle
# Fig1D  : Gene expression UMAP colored by cell type with legend + highlight
# Fig1DD : Same without legend
# Fig1E  : Marker genes for highlighted cell type
# Fig1PATCH: Combined panel row (BB + C + DD + E)
# =============================================================================

cat("--- Figure 1A-DD: Tissue Views + UMAP ---\n")

if (have_plotting_cores) {
  PLOT_DPI <- 600
  ct_col <- cfg$meta$celltype_col
  fov_name <- "fov"
  CIRCLE_STROKE <- 3
  CIRCLE_LINEWIDTH <- 2.5
  
  # Set default boundary to segmentations
  tryCatch({
    DefaultBoundary(core_fib[[fov_name]]) <- "segmentations"
    DefaultBoundary(core_ctrl[[fov_name]]) <- "segmentations"
  }, error = function(e) NULL)
  
  # --- Fig1A: Control tissue with legend ---
  cat("  Fig1A: Control tissue...\n")
  p1A_list <- ImageDimPlot(core_ctrl, fov = fov_name, group.by = ct_col,
                           cols = Type_Jove_celltypes_palette,
                           border.size = 0, axes = FALSE, dark.background = TRUE)
  p1A <- p1A_list[[1]] +
    theme(
      legend.position = "left",
      legend.text = element_text(size = 7, color = "white"),
      legend.title = element_text(size = 9, color = "white", face = "bold"),
      legend.background = element_rect(fill = "black"),
      legend.key = element_rect(fill = "black"),
      legend.key.size = unit(0.35, "cm"),
      plot.background = element_rect(fill = "black", color = NA),
      panel.background = element_rect(fill = "black", color = NA)
    ) +
    guides(fill = guide_legend(ncol = 4, override.aes = list(size = 3)))
  ggsave(file.path(out_dir, "Fig1A_VUHD090_celltype.png"), p1A, 
         width = 12, height = 5, dpi = PLOT_DPI, bg = "black")
  cat("    Saved: Fig1A_VUHD090_celltype.png\n")
  
  # --- Fig1AA: Control without legend ---
  p1AA <- p1A_list[[1]] +
    theme(legend.position = "none",
          plot.background = element_rect(fill = "black", color = NA),
          panel.background = element_rect(fill = "black", color = NA))
  ggsave(file.path(out_dir, "Fig1AA_VUHD090_celltype_nolegend.png"), p1AA, 
         width = 8, height = 5, dpi = PLOT_DPI, bg = "black")
  cat("    Saved: Fig1AA_VUHD090_celltype_nolegend.png\n")
  
  # --- Use hardcoded highlight cell for Fig1B/C/D (fibrosis focus) ---
  # Cell ID from config.R - selected for being in fibrotic microenvironment
  highlight_cell <- cfg$figure_cells$fibrosis_highlight
  cat("    Using hardcoded fibrosis highlight cell:", highlight_cell, "\n")
  
  p_base_list <- ImageDimPlot(core_fib, fov = fov_name, group.by = ct_col,
                              cols = Type_Jove_celltypes_palette,
                              border.size = 0, axes = FALSE, dark.background = TRUE)
  p_base <- p_base_list[[1]]
  
  # Get polygon centers in PLOT space
  gb <- ggplot_build(p_base)
  d <- gb$data[[1]]
  centers <- as_tibble(d) %>%
    group_by(group) %>%
    summarize(x0 = mean(x, na.rm = TRUE), y0 = mean(y, na.rm = TRUE), .groups = "drop") %>%
    arrange(group)
  cen <- core_fib[[fov_name]]@boundaries[["centroids"]]
  centers$cell_id <- cen@cells
  
  # Look up hardcoded cell coordinates
  zoom_width <- 140
  zoom_height <- 140
  radius_um <- 35
  
  central_row <- centers[centers$cell_id == highlight_cell, , drop = FALSE]
  if (nrow(central_row) == 0) {
    stop("Hardcoded highlight cell '", highlight_cell, "' not found in tissue!")
  }
  cx <- central_row$x0
  cy <- central_row$y0
  cat("    Cell coordinates: (", round(cx, 1), ",", round(cy, 1), ")\n")
  
  # --- Fig1B: Fibrosis with legend + highlight ---
  cat("  Fig1B: Fibrosis tissue...\n")
  p1B <- p_base +
    geom_point(data = central_row, aes(x = x0, y = y0),
               color = "white", size = 5, shape = 21, stroke = CIRCLE_STROKE,
               fill = NA, inherit.aes = FALSE) +
    theme(
      legend.position = "left",
      legend.text = element_text(size = 7, color = "white"),
      legend.title = element_text(size = 9, color = "white", face = "bold"),
      legend.background = element_rect(fill = "black"),
      legend.key = element_rect(fill = "black"),
      legend.key.size = unit(0.35, "cm"),
      plot.background = element_rect(fill = "black", color = NA),
      panel.background = element_rect(fill = "black", color = NA)
    ) +
    guides(fill = guide_legend(ncol = 4, override.aes = list(size = 3)))
  ggsave(file.path(out_dir, "Fig1B_TILD049MA_celltype.png"), p1B, 
         width = 12, height = 5, dpi = PLOT_DPI, bg = "black")
  cat("    Saved: Fig1B_TILD049MA_celltype.png\n")
  
  # --- Fig1BB: Fibrosis without legend + highlight ---
  p1BB <- p_base +
    geom_point(data = central_row, aes(x = x0, y = y0),
               color = "white", size = 5, shape = 21, stroke = CIRCLE_STROKE,
               fill = NA, inherit.aes = FALSE) +
    theme(legend.position = "none",
          plot.background = element_rect(fill = "black", color = NA),
          panel.background = element_rect(fill = "black", color = NA))
  ggsave(file.path(out_dir, "Fig1BB_TILD049MA_celltype_nolegend.png"), p1BB, 
         width = 8, height = 5, dpi = PLOT_DPI, bg = "black")
  cat("    Saved: Fig1BB_TILD049MA_celltype_nolegend.png\n")
  
  # --- Fig1C: Zoomed view with 35µm circle ---
  cat("  Fig1C: Zoomed fibrosis region...\n")
  p1C <- p_base +
    theme(legend.position = "none") +
    geom_point(data = central_row, aes(x = x0, y = y0),
               color = "white", size = 3, inherit.aes = FALSE) +
    ggforce::geom_circle(data = transform(central_row, r = radius_um),
                         aes(x0 = x0, y0 = y0, r = r),
                         colour = "white", linewidth = CIRCLE_LINEWIDTH, inherit.aes = FALSE) +
    coord_cartesian(xlim = c(cx - zoom_width/2, cx + zoom_width/2),
                    ylim = c(cy - zoom_height/2, cy + zoom_height/2), expand = FALSE) +
    theme(plot.background = element_rect(fill = "black", color = NA),
          panel.background = element_rect(fill = "black", color = NA))
  ggsave(file.path(out_dir, "Fig1C_zoom_celltype.png"), p1C, 
         width = 6, height = 6, dpi = PLOT_DPI, bg = "black")
  cat("    Saved: Fig1C_zoom_celltype.png\n")
  
  # --- Fig1D/DD: Gene expression UMAP ---
  cat("  Fig1D: Gene expression UMAP...\n")
  
  # Find matching cell in node object
  highlight_node_cell <- paste0(s_fib, "_", highlight_cell)
  
  # Get UMAP coordinates
  umap_coords <- Embeddings(node_obj, "umap")
  umap_df <- as.data.frame(umap_coords)
  umap_df$cell <- rownames(umap_df)
  umap_df$celltype <- node_obj@meta.data[[ct_col]]
  umap_df$highlight <- umap_df$cell == highlight_node_cell
  
  highlight_umap <- umap_df[umap_df$highlight, ]
  
  # Dark theme for UMAP
  dark_umap_theme <- theme(
    plot.background = element_rect(fill = "black", color = NA),
    panel.background = element_rect(fill = "black", color = NA),
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    axis.text = element_text(size = 10, color = "white"),
    axis.title = element_text(size = 12, color = "white"),
    plot.title = element_text(size = 14, face = "bold", hjust = 0.5, color = "white"),
    legend.background = element_rect(fill = "black"),
    legend.text = element_text(size = 7, color = "white"),
    legend.title = element_text(size = 9, face = "bold", color = "white"),
    legend.key = element_rect(fill = "black"),
    legend.key.size = unit(0.35, "cm")
  )
  
  p1D <- ggplot(umap_df, aes(x = umap_1, y = umap_2, color = celltype)) +
    geom_point(size = 0.3, alpha = 1) +
    scale_color_manual(values = Type_Jove_celltypes_palette, name = "Cell Type") +
    geom_point(data = highlight_umap, aes(x = umap_1, y = umap_2),
               color = "white", size = 6, shape = 21, stroke = CIRCLE_STROKE,
               fill = NA, inherit.aes = FALSE) +
    labs(x = "UMAP 1", y = "UMAP 2", title = "Gene Expression UMAP") +
    theme_minimal() +
    dark_umap_theme +
    guides(color = guide_legend(ncol = 2, override.aes = list(size = 3, alpha = 1)))
  
  ggsave(file.path(out_dir, "Fig1D_UMAP_celltype.png"), p1D, 
         width = 10, height = 6, dpi = PLOT_DPI, bg = "black")
  cat("    Saved: Fig1D_UMAP_celltype.png\n")
  
  # Fig1DD without legend
  p1DD <- p1D + theme(legend.position = "none")
  ggsave(file.path(out_dir, "Fig1DD_UMAP_celltype_nolegend.png"), p1DD, 
         width = 6, height = 6, dpi = PLOT_DPI, bg = "black")
  cat("    Saved: Fig1DD_UMAP_celltype_nolegend.png\n")
  
  # --- Fig1E: Gene expression marker spectrum (4x4) ---
  cat("  Fig1E: Gene expression marker spectrum...\n")
  
  # Get the cell's cell type
  cell_meta <- node_obj@meta.data[highlight_node_cell, ]
  highlight_celltype <- cell_meta[[ct_col]]
  cat("    Cell type:", highlight_celltype, "\n")
  
  # Load the gene expression object to find markers
  gex_path <- file.path(cfg$paths$intermediate_dir, 
                        paste0("xenium_two_puck_processed.rds"))
  if (file.exists(gex_path)) {
    gex_obj <- readRDS(gex_path)
    Idents(gex_obj) <- ct_col
    
    # Find markers for this cell type
    markers <- FindMarkers(
      gex_obj,
      ident.1 = highlight_celltype,
      only.pos = TRUE,
      min.pct = 0.1,
      logfc.threshold = 0.25,
      verbose = FALSE
    )
    
    if (nrow(markers) > 0) {
      # Sort by log2FC descending to get top contributors
      markers <- markers[order(-markers$avg_log2FC), ]
      top_n <- 15
      markers_top <- markers[1:min(top_n, nrow(markers)), ]
      markers_top$gene <- rownames(markers_top)
      
      # Create data frame with log2FC and percentages
      df_spec <- data.frame(
        gene = factor(markers_top$gene, levels = rev(markers_top$gene)),
        log2FC = markers_top$avg_log2FC,
        pct1 = markers_top$pct.1 * 100,
        pct2 = markers_top$pct.2 * 100
      )
      # Label format: "7.9 | 74% vs 1%"
      df_spec$label <- sprintf("%.1f | %.0f%% vs %.0f%%", 
                               df_spec$log2FC, df_spec$pct1, df_spec$pct2)
      
      # Get color for the cell type
      bar_color <- Type_Jove_celltypes_palette[[highlight_celltype]]
      if (is.null(bar_color)) bar_color <- "white"
      
      p1E <- ggplot(df_spec, aes(x = log2FC, y = gene)) +
        geom_col(fill = bar_color, width = 0.7) +
        geom_text(
          aes(label = label),
          hjust = -0.05, color = "white", size = 2.8
        ) +
        labs(
          title = paste0(highlight_celltype, " marker genes"),
          subtitle = paste0("Differential expression (", highlight_celltype, 
                            " vs all other cells)\nBar = avg_log2FC  |  Label = avg_log2FC | pct.1 vs pct.2"),
          x = "avg_log2FC (FindMarkers)", y = NULL
        ) +
        scale_x_continuous(expand = expansion(mult = c(0, 0.35))) +
        theme_void() +
        theme(
          plot.background = element_rect(fill = "black", color = NA),
          panel.background = element_rect(fill = "black", color = NA),
          axis.text.y = element_text(size = 9, color = "white", hjust = 1),
          axis.text.x = element_text(size = 8, color = "white"),
          axis.title.x = element_text(size = 9, color = "white", margin = margin(t = 8)),
          plot.title = element_text(size = 12, face = "bold", hjust = 0.5, color = "white"),
          plot.subtitle = element_text(size = 8, hjust = 0.5, color = "grey70", lineheight = 1.2),
          plot.margin = margin(10, 15, 10, 10)
        )
      
      ggsave(file.path(out_dir, "Fig1E_cluster_spectra.png"), p1E, 
             width = 4, height = 4, dpi = PLOT_DPI, bg = "black")
      cat("    Saved: Fig1E_cluster_spectra.png\n")
      
      # --- Fig1PATCH: Combined row of BB + C + DD + E (each 4x4) ---
      cat("  Fig1PATCH: Combined panel row...\n")
      
      # Recreate compact versions for patchwork with coord_fixed for proper aspect ratios
      p_BB_patch <- p_base +
        geom_point(data = central_row, aes(x = x0, y = y0), color = "white", size = 5,
                   shape = 21, stroke = CIRCLE_STROKE, fill = NA, inherit.aes = FALSE) +
        coord_fixed() +
        theme(legend.position = "none", 
              plot.background = element_rect(fill = "black", color = NA),
              panel.background = element_rect(fill = "black", color = NA))
      
      p_C_patch <- p_base + theme(legend.position = "none") +
        geom_point(data = central_row, aes(x = x0, y = y0), color = "white", size = 3, inherit.aes = FALSE) +
        ggforce::geom_circle(data = transform(central_row, r = radius_um),
                             aes(x0 = x0, y0 = y0, r = r),
                             colour = "white", linewidth = CIRCLE_LINEWIDTH, inherit.aes = FALSE) +
        coord_fixed(xlim = c(cx - zoom_width/2, cx + zoom_width/2),
                    ylim = c(cy - zoom_height/2, cy + zoom_height/2)) +
        theme(plot.background = element_rect(fill = "black", color = NA),
              panel.background = element_rect(fill = "black", color = NA))
      
      p_DD_patch <- ggplot(umap_df, aes(x = umap_1, y = umap_2, color = celltype)) +
        geom_point(size = 0.3, alpha = 1) +
        scale_color_manual(values = Type_Jove_celltypes_palette) +
        geom_point(data = highlight_umap, aes(x = umap_1, y = umap_2), color = "white",
                   size = 6, shape = 21, stroke = CIRCLE_STROKE, fill = NA, inherit.aes = FALSE) +
        coord_fixed() +
        labs(x = "UMAP 1", y = "UMAP 2") + theme_minimal() +
        theme(legend.position = "none",
              plot.background = element_rect(fill = "black", color = NA),
              panel.background = element_rect(fill = "black", color = NA),
              panel.grid = element_blank(),
              axis.text = element_text(size = 8, color = "white"),
              axis.title = element_text(size = 10, color = "white"))
      
      # Compact version of p1E for patch
      p_E_patch <- ggplot(df_spec, aes(x = log2FC, y = gene)) +
        geom_col(fill = bar_color, width = 0.7) +
        geom_text(aes(label = sprintf("%.1f | %.0f%% vs %.0f%%", log2FC, pct1, pct2)),
                  hjust = -0.05, color = "white", size = 2.5) +
        labs(title = paste0(highlight_celltype, " markers"), x = "avg_log2FC", y = NULL) +
        scale_x_continuous(expand = expansion(mult = c(0, 0.4))) + theme_void() +
        theme(plot.background = element_rect(fill = "black", color = NA),
              panel.background = element_rect(fill = "black", color = NA),
              axis.text.y = element_text(size = 7, color = "white", hjust = 1),
              axis.text.x = element_text(size = 7, color = "white"),
              axis.title.x = element_text(size = 8, color = "white", margin = margin(t = 5)),
              plot.title = element_text(size = 10, face = "bold", hjust = 0.5, color = "white"),
              plot.margin = margin(5, 10, 5, 5))
      
      # Equal widths: each panel is 4x4 inches
      p_patch <- p_BB_patch + p_C_patch + p_DD_patch + p_E_patch +
        plot_layout(nrow = 1, widths = c(1, 1, 1, 1)) +
        plot_annotation(theme = theme(plot.background = element_rect(fill = "black", color = NA)))
      
      ggsave(file.path(out_dir, "Fig1PATCH.png"), p_patch,
             width = 16, height = 4, dpi = PLOT_DPI, bg = "black")
      cat("    Saved: Fig1PATCH.png\n")
      
    } else {
      cat("    Skipping: no markers found for", highlight_celltype, "\n")
    }
    rm(gex_obj)  # Free memory
  } else {
    cat("    Skipping: gene expression object not found\n")
  }
  
} else {
  cat("  Skipping Fig1A-E: plotting cores not available.\n")
}

cat("\n")

# =============================================================================
# FIGURE 2: Radius Demonstration (highlight: banddohf-1)
# =============================================================================
# Fig2A  : Full tissue, all cells grey, red circle highlight
# Fig2B  : Zoom grey with red radius circle (35µm)
# Fig2C1-C3: "Many circles" at radii 10/35/60µm
# Fig2D1-D3: Epsilon graphs at radii 10/35/60µm (all edges)
# Fig2PATCH: Combined panel
# =============================================================================

cat("--- Figure 2A-D: Radius Demonstration ---\n")

if (have_plotting_cores) {
  
  # Use hardcoded dense_demo cell from config.R (cell with 11 neighbors)
  # This is a different cell than Fig1's fibrosis highlight
  demo_cell <- cfg$figure_cells$dense_demo
  cat("  Using hardcoded dense demo cell:", demo_cell, "\n")
  
  # Get coords in plot-space
  cen_fib <- core_fib[[fov_name]]@boundaries[["centroids"]]
  coords_fib <- data.frame(x = cen_fib@coords[, "x"], y = cen_fib@coords[, "y"], cell_id = cen_fib@cells)
  demo_coords <- coords_fib[coords_fib$cell_id == demo_cell, ]
  if (nrow(demo_coords) == 0) {
    stop("Hardcoded dense demo cell '", demo_cell, "' not found in tissue!")
  }
  demo_cx <- demo_coords$x
  demo_cy <- demo_coords$y
  cat("    Cell coordinates: (", round(demo_cx, 1), ",", round(demo_cy, 1), ")\n")
  
  # --- Fig2A: Full tissue grey with red circle ---
  cat("  Fig2A: Full tissue grey...\n")
  core_fib$grey_label <- "cell"
  
  p2A_list <- ImageDimPlot(core_fib, fov = fov_name, group.by = "grey_label",
                           cols = c(cell = "grey50"), border.size = 0, axes = FALSE, dark.background = TRUE)
  
  # Get plot-space centers
  gb2A <- ggplot_build(p2A_list[[1]])
  d2A <- gb2A$data[[1]]
  centers2A <- as_tibble(d2A) %>%
    group_by(group) %>%
    summarize(x0 = mean(x, na.rm = TRUE), y0 = mean(y, na.rm = TRUE), .groups = "drop") %>%
    arrange(group)
  centers2A$cell_id <- cen_fib@cells
  demo_plot2A <- centers2A[centers2A$cell_id == demo_cell, ]
  plot_cx2A <- demo_plot2A$x0
  plot_cy2A <- demo_plot2A$y0
  
  # Thinner linewidth for full tissue view
  CIRCLE_LINEWIDTH_FULL <- 1.5
  
  p2A <- p2A_list[[1]] +
    ggforce::geom_circle(data = data.frame(x0 = plot_cx2A, y0 = plot_cy2A, r = radius_um),
                         aes(x0 = x0, y0 = y0, r = r),
                         colour = "red", linewidth = CIRCLE_LINEWIDTH_FULL, alpha = 0.8, inherit.aes = FALSE) +
    theme(legend.position = "none",
          plot.background = element_rect(fill = "black", color = NA),
          panel.background = element_rect(fill = "black", color = NA))
  
  ggsave(file.path(out_dir, "Fig2A_tissue_grey.png"), p2A,
         width = 8, height = 5, dpi = PLOT_DPI, bg = "black")
  cat("    Saved: Fig2A_tissue_grey.png\n")
  
  # --- Fig2B: Zoom grey with radius circle + central dot ---
  cat("  Fig2B: Zoom grey...\n")
  
  # Landscape zoom dimensions (wider than tall)
  zoom_w_landscape <- 180
  zoom_h_landscape <- 100
  
  # Settings for manycircles
  MANYCIRCLES_LWD <- 0.6  # Thicker circles
  MANYCIRCLES_SUBSAMPLE <- 0.3  # Show 30% of cells
  
  p2B <- p2A_list[[1]] +
    # Central dot
    geom_point(data = data.frame(x = plot_cx2A, y = plot_cy2A),
               aes(x = x, y = y), color = "red", size = 3, inherit.aes = FALSE) +
    # Radius circle
    ggforce::geom_circle(data = data.frame(x0 = plot_cx2A, y0 = plot_cy2A, r = radius_um),
                         aes(x0 = x0, y0 = y0, r = r),
                         colour = "red", linewidth = CIRCLE_LINEWIDTH, alpha = 0.8, inherit.aes = FALSE) +
    coord_fixed(xlim = c(plot_cx2A - zoom_w_landscape/2, plot_cx2A + zoom_w_landscape/2),
                ylim = c(plot_cy2A - zoom_h_landscape/2, plot_cy2A + zoom_h_landscape/2)) +
    theme(legend.position = "none",
          plot.background = element_rect(fill = "black", color = NA),
          panel.background = element_rect(fill = "black", color = NA))
  
  ggsave(file.path(out_dir, "Fig2B_zoom_grey.png"), p2B,
         width = 7, height = 4, dpi = PLOT_DPI, bg = "black")
  cat("    Saved: Fig2B_zoom_grey.png\n")
  
  # --- Fig2C1-C3: Many circles at different radii ---
  cat("  Fig2C: Many circles...\n")
  radii_demo <- c(10, 35, 60)
  
  for (i in seq_along(radii_demo)) {
    r_val <- radii_demo[i]
    cat("    Radius", r_val, "µm...\n")
    
    # Get cells in landscape zoom window
    zoom_cells <- centers2A %>%
      filter(x0 >= plot_cx2A - zoom_w_landscape/2 & x0 <= plot_cx2A + zoom_w_landscape/2 &
               y0 >= plot_cy2A - zoom_h_landscape/2 & y0 <= plot_cy2A + zoom_h_landscape/2)
    
    # Subsample cells for cleaner visualization
    set.seed(42)
    zoom_cells_sub <- zoom_cells[sample(1:nrow(zoom_cells), 
                                        size = ceiling(nrow(zoom_cells) * MANYCIRCLES_SUBSAMPLE)), ]
    
    circle_df <- data.frame(x0 = zoom_cells_sub$x0, y0 = zoom_cells_sub$y0, r = r_val)
    
    p_circ <- p2A_list[[1]] +
      ggforce::geom_circle(data = circle_df, aes(x0 = x0, y0 = y0, r = r),
                           colour = "red", linewidth = MANYCIRCLES_LWD, alpha = 0.5, inherit.aes = FALSE) +
      coord_fixed(xlim = c(plot_cx2A - zoom_w_landscape/2, plot_cx2A + zoom_w_landscape/2),
                  ylim = c(plot_cy2A - zoom_h_landscape/2, plot_cy2A + zoom_h_landscape/2)) +
      labs(title = paste0("r = ", r_val, " µm")) +
      theme(legend.position = "none",
            plot.background = element_rect(fill = "black", color = NA),
            panel.background = element_rect(fill = "black", color = NA),
            plot.title = element_text(color = "white", hjust = 0.5, size = 12))
    
    ggsave(file.path(out_dir, paste0("Fig2C", i, "_manycircles_r", r_val, ".png")), p_circ,
           width = 7, height = 4, dpi = PLOT_DPI, bg = "black")
  }
  cat("    Saved: Fig2C1-C3\n")
  
  # --- Fig2D1-D3: Epsilon graphs at different radii ---
  cat("  Fig2D: Epsilon graphs (all edges)...\n")
  
  for (i in seq_along(radii_demo)) {
    r_val <- radii_demo[i]
    cat("    Radius", r_val, "µm...\n")
    
    # Get cells in landscape zoom window
    zoom_cells <- centers2A %>%
      filter(x0 >= plot_cx2A - zoom_w_landscape/2 & x0 <= plot_cx2A + zoom_w_landscape/2 &
               y0 >= plot_cy2A - zoom_h_landscape/2 & y0 <= plot_cy2A + zoom_h_landscape/2)
    
    # Build ALL edges for cells in window
    edge_list <- list()
    for (j in 1:nrow(zoom_cells)) {
      from_x <- zoom_cells$x0[j]
      from_y <- zoom_cells$y0[j]
      
      # Find neighbors within radius
      dists <- sqrt((zoom_cells$x0 - from_x)^2 + (zoom_cells$y0 - from_y)^2)
      neighbors_idx <- which(dists > 0 & dists <= r_val)
      
      if (length(neighbors_idx) > 0) {
        for (k in neighbors_idx) {
          edge_list[[length(edge_list) + 1]] <- data.frame(
            x = from_x, y = from_y,
            xend = zoom_cells$x0[k], yend = zoom_cells$y0[k]
          )
        }
      }
    }
    
    if (length(edge_list) > 0) {
      edges_df <- do.call(rbind, edge_list)
      
      p_eps <- ggplot() +
        geom_segment(data = edges_df, aes(x = x, y = y, xend = xend, yend = yend),
                     color = "red", alpha = 0.4, linewidth = 0.15) +
        geom_point(data = zoom_cells, aes(x = x0, y = y0),
                   color = "grey70", size = 0.8) +
        coord_fixed(xlim = c(plot_cx2A - zoom_w_landscape/2, plot_cx2A + zoom_w_landscape/2),
                    ylim = c(plot_cy2A - zoom_h_landscape/2, plot_cy2A + zoom_h_landscape/2)) +
        labs(title = paste0("ε = ", r_val, " µm (", nrow(edges_df), " edges)")) +
        theme_void() +
        theme(plot.background = element_rect(fill = "black", color = NA),
              panel.background = element_rect(fill = "black", color = NA),
              plot.title = element_text(color = "white", hjust = 0.5, size = 12))
      
      ggsave(file.path(out_dir, paste0("Fig2D", i, "_epsilon_r", r_val, ".png")), p_eps,
             width = 7, height = 4, dpi = PLOT_DPI, bg = "black")
    }
  }
  cat("    Saved: Fig2D1-D3\n")
  
  # --- Fig2PATCH: Combined panel ---
  cat("  Fig2PATCH: Combining panels...\n")
  
  # Re-create compact versions for patchwork
  p2A_patch <- p2A_list[[1]] +
    ggforce::geom_circle(data = data.frame(x0 = plot_cx2A, y0 = plot_cy2A, r = radius_um),
                         aes(x0 = x0, y0 = y0, r = r),
                         colour = "red", linewidth = CIRCLE_LINEWIDTH_FULL, alpha = 0.8, inherit.aes = FALSE) +
    coord_fixed() +
    theme(legend.position = "none",
          plot.background = element_rect(fill = "black", color = NA),
          panel.background = element_rect(fill = "black", color = NA))
  
  p2B_patch <- p2A_list[[1]] +
    geom_point(data = data.frame(x = plot_cx2A, y = plot_cy2A),
               aes(x = x, y = y), color = "red", size = 2, inherit.aes = FALSE) +
    ggforce::geom_circle(data = data.frame(x0 = plot_cx2A, y0 = plot_cy2A, r = radius_um),
                         aes(x0 = x0, y0 = y0, r = r),
                         colour = "red", linewidth = CIRCLE_LINEWIDTH, alpha = 0.8, inherit.aes = FALSE) +
    coord_fixed(xlim = c(plot_cx2A - zoom_w_landscape/2, plot_cx2A + zoom_w_landscape/2),
                ylim = c(plot_cy2A - zoom_h_landscape/2, plot_cy2A + zoom_h_landscape/2)) +
    theme(legend.position = "none",
          plot.background = element_rect(fill = "black", color = NA),
          panel.background = element_rect(fill = "black", color = NA))
  
  # Build C and D patches for each radius
  patch_C <- list()
  patch_D <- list()
  
  for (i in seq_along(radii_demo)) {
    r_val <- radii_demo[i]
    
    # Get cells in landscape zoom window
    zoom_cells <- centers2A %>%
      filter(x0 >= plot_cx2A - zoom_w_landscape/2 & x0 <= plot_cx2A + zoom_w_landscape/2 &
               y0 >= plot_cy2A - zoom_h_landscape/2 & y0 <= plot_cy2A + zoom_h_landscape/2)
    
    # Subsample cells for cleaner visualization
    set.seed(42)
    zoom_cells_sub <- zoom_cells[sample(1:nrow(zoom_cells), 
                                        size = ceiling(nrow(zoom_cells) * MANYCIRCLES_SUBSAMPLE)), ]
    
    # C: Many circles (subsampled, thicker linewidth)
    circle_df <- data.frame(x0 = zoom_cells_sub$x0, y0 = zoom_cells_sub$y0, r = r_val)
    patch_C[[i]] <- p2A_list[[1]] +
      ggforce::geom_circle(data = circle_df, aes(x0 = x0, y0 = y0, r = r),
                           colour = "red", linewidth = MANYCIRCLES_LWD, alpha = 0.5, inherit.aes = FALSE) +
      coord_fixed(xlim = c(plot_cx2A - zoom_w_landscape/2, plot_cx2A + zoom_w_landscape/2),
                  ylim = c(plot_cy2A - zoom_h_landscape/2, plot_cy2A + zoom_h_landscape/2)) +
      labs(title = paste0("r=", r_val, "µm")) +
      theme(legend.position = "none",
            plot.background = element_rect(fill = "black", color = NA),
            panel.background = element_rect(fill = "black", color = NA),
            plot.title = element_text(color = "white", hjust = 0.5, size = 9))
    
    # D: Epsilon graph (all cells, all edges)
    edge_list <- list()
    for (j in 1:nrow(zoom_cells)) {
      from_x <- zoom_cells$x0[j]; from_y <- zoom_cells$y0[j]
      dists <- sqrt((zoom_cells$x0 - from_x)^2 + (zoom_cells$y0 - from_y)^2)
      neighbors_idx <- which(dists > 0 & dists <= r_val)
      if (length(neighbors_idx) > 0) {
        for (k in neighbors_idx) {
          edge_list[[length(edge_list) + 1]] <- data.frame(
            x = from_x, y = from_y, xend = zoom_cells$x0[k], yend = zoom_cells$y0[k])
        }
      }
    }
    edges_df <- if (length(edge_list) > 0) do.call(rbind, edge_list) else data.frame()
    
    patch_D[[i]] <- ggplot() +
      { if (nrow(edges_df) > 0) geom_segment(data = edges_df, aes(x = x, y = y, xend = xend, yend = yend),
                                             color = "red", alpha = 0.4, linewidth = 0.15) } +
      geom_point(data = zoom_cells, aes(x = x0, y = y0), color = "grey70", size = 0.6) +
      coord_fixed(xlim = c(plot_cx2A - zoom_w_landscape/2, plot_cx2A + zoom_w_landscape/2),
                  ylim = c(plot_cy2A - zoom_h_landscape/2, plot_cy2A + zoom_h_landscape/2)) +
      labs(title = paste0("ε=", r_val, "µm")) +
      theme_void() +
      theme(plot.background = element_rect(fill = "black", color = NA),
            panel.background = element_rect(fill = "black", color = NA),
            plot.title = element_text(color = "white", hjust = 0.5, size = 9))
  }
  
  # Layout: Row 1 = A, B; Row 2 = C1, C2, C3; Row 3 = D1, D2, D3
  top_row <- p2A_patch + p2B_patch + plot_layout(widths = c(2, 1))
  mid_row <- patch_C[[1]] + patch_C[[2]] + patch_C[[3]] + plot_layout(nrow = 1)
  bot_row <- patch_D[[1]] + patch_D[[2]] + patch_D[[3]] + plot_layout(nrow = 1)
  
  p2_patch <- top_row / mid_row / bot_row +
    plot_annotation(theme = theme(plot.background = element_rect(fill = "black", color = NA)))
  
  ggsave(file.path(out_dir, "Fig2PATCH.png"), p2_patch,
         width = 14, height = 10, dpi = PLOT_DPI, bg = "black")
  cat("    Saved: Fig2PATCH.png\n")
  
} else {
  cat("  Skipping Fig2A-D: plotting cores not available.\n")
}

cat("\n")

# =============================================================================
# FIGURE 3: LR Wiring (sender: kjmeppap-1, receiver: kjmfimjl-1)
# =============================================================================
# Fig3A_FN1_ITGB1: LR wiring with transcripts + arrow
# Fig3AA: Same cells, no transcripts/arrow
# =============================================================================

cat("--- Figure 3A: LR Wiring Diagrams ---\n")

if (have_plotting_cores) {
  
  # Load NICHES and C2C data for LR scores
  niches_path <- file.path(cfg$paths$intermediate_dir,
                           paste0("two_puck_NICHES_rad", rad_um, "_raw_", s_ctrl, "_", s_fib, ".rds"))
  
  if (file.exists(niches_path) && !is.null(c2c_obj)) {
    niches_raw <- readRDS(niches_path)
    
    # Style settings for LR plots
    L_COLOR <- "#FF3B3B"   # ligand (red)
    R_COLOR <- "#9B59B6"   # receptor (purple)
    L_SIZE <- 1.2
    R_SIZE <- 1.2
    DOT_ALPHA <- 0.95
    LR_ZOOM_W <- 70
    LR_ZOOM_H <- 70
    
    # Helper: get cell polygon coordinates
    get_cell_polygon <- function(seurat_obj, cell_id, fov_name = "fov", boundary_name = "segmentations") {
      b <- seurat_obj[[fov_name]]@boundaries[[boundary_name]]
      poly_obj <- b@polygons[[cell_id]]
      if (is.null(poly_obj)) stop("No polygon for cell_id = ", cell_id)
      if (isS4(poly_obj) && "Polygons" %in% slotNames(poly_obj)) {
        ring <- poly_obj@Polygons[[1]]
        m <- ring@coords
        return(data.frame(x = m[,1], y = m[,2]))
      }
      if (is.matrix(poly_obj) || is.data.frame(poly_obj)) {
        m <- as.matrix(poly_obj)
        return(data.frame(x = m[,1], y = m[,2]))
      }
      stop("Unrecognized polygon structure")
    }
    
    # Helper: close polygon ring for sf
    close_ring <- function(poly_df) {
      m <- as.matrix(poly_df[, c("x","y")])
      storage.mode(m) <- "double"
      if (!all(m[1, ] == m[nrow(m), ])) m <- rbind(m, m[1, ])
      m
    }
    
    # Helper: filter molecules to those inside polygon
    filter_mols_in_polygon <- function(mols_df, poly_df) {
      if (nrow(mols_df) == 0) return(mols_df)
      mols_sf <- sf::st_as_sf(mols_df, coords = c("x","y"), crs = sf::NA_crs_)
      ring <- close_ring(poly_df)
      poly_sf <- sf::st_sfc(sf::st_polygon(list(ring)), crs = sf::NA_crs_)
      inside <- sf::st_within(mols_sf, poly_sf, sparse = FALSE)[,1]
      mols_df[inside, , drop = FALSE]
    }
    
    # Sample to n rows
    sample_to_n <- function(df, n, seed = 777) {
      if (n <= 0 || nrow(df) == 0) return(df[0, , drop = FALSE])
      if (nrow(df) <= n) return(df)
      set.seed(seed)
      df[sample(seq_len(nrow(df)), n), , drop = FALSE]
    }
    
    # Define LR mechanism using hardcoded cells from config.R
    # FN1—ITGB1: Fibronectin to Integrin β1 (classic fibroblast ECM signaling)
    # Sender: Inflammatory Fibroblast (kjmeppap-1)
    # Receiver: SMCs/Pericytes (kjmfimjl-1) - 26.7µm away, score 65
    fig3_sender <- cfg$figure_cells$fig3_sender
    fig3_receiver <- cfg$figure_cells$fig3_receiver
    fig3_lr <- cfg$figure_cells$fig3_lr_mechanism
    
    # Parse LR mechanism name into ligand and receptor
    lr_parts <- strsplit(fig3_lr, "—")[[1]]
    fig3_ligand <- lr_parts[1]
    fig3_receptor <- lr_parts[2]
    
    cat("  Using hardcoded LR mechanism:", fig3_lr, "\n")
    cat("    Sender:", fig3_sender, "-> Receiver:", fig3_receiver, "\n")
    
    lr_mechanisms <- list()
    lr_mechanisms[[fig3_lr]] <- list(sender = fig3_sender, receiver = fig3_receiver,
                                     ligand = fig3_ligand, receptor = fig3_receptor)
    
    # Get coords and plot-space mapping
    cen_fib <- core_fib[[fov_name]]@boundaries[["centroids"]]
    coords_fib <- data.frame(x = cen_fib@coords[, "x"], y = cen_fib@coords[, "y"], cell_id = cen_fib@cells)
    
    # Neighborhood palette
    neigh_pal <- c(central = "#3FA7D6", neighbor = "#F3C623", special = "#4CAF50", background = "grey40")
    
    for (lr_key in names(lr_mechanisms)) {
      lr_info <- lr_mechanisms[[lr_key]]
      sender_bare <- lr_info$sender
      receiver_bare <- lr_info$receiver
      ligand_gene <- lr_info$ligand
      receptor_gene <- lr_info$receptor
      
      cat("  ", lr_key, "...\n")
      
      # Get sender/receiver coords
      sender_coords <- coords_fib[coords_fib$cell_id == sender_bare, ]
      receiver_coords <- coords_fib[coords_fib$cell_id == receiver_bare, ]
      
      if (nrow(sender_coords) == 0 || nrow(receiver_coords) == 0) {
        cat("    Skipping: cells not found\n")
        next
      }
      
      lr_cx <- sender_coords$x
      lr_cy <- sender_coords$y
      
      # Get LR score from C2C
      DefaultAssay(c2c_obj) <- paste0("C2C_rad", rad_um, "_raw")
      c2c_mat <- GetAssayData(c2c_obj, layer = "data")
      
      sender_full <- paste0(s_fib, "_", sender_bare)
      receiver_full <- paste0(s_fib, "_", receiver_bare)
      pair_key <- paste0(s_fib, "::", sender_full, "—", receiver_full)
      
      lr_name_mat <- lr_key
      lr_score <- tryCatch(as.numeric(c2c_mat[lr_name_mat, pair_key]), error = function(e) NA)
      
      # Get expected expression from NICHES
      DefaultAssay(niches_raw) <- "RNA"
      L_expected <- tryCatch(as.numeric(GetAssayData(niches_raw, layer = "data")[ligand_gene, sender_full]), 
                             error = function(e) NA)
      R_expected <- tryCatch(as.numeric(GetAssayData(niches_raw, layer = "data")[receptor_gene, receiver_full]), 
                             error = function(e) NA)
      
      if (is.na(lr_score) || is.na(L_expected) || is.na(R_expected)) {
        cat("    Skipping: LR data not found\n")
        next
      }
      
      cat("    Score:", lr_score, "| L:", L_expected, "× R:", R_expected, "\n")
      
      # Fetch molecule data
      mols <- SeuratObject::FetchData(core_fib[[fov_name]], vars = c(ligand_gene, receptor_gene), simplify = TRUE)
      
      # Get cell polygons and filter transcripts
      poly_sender <- get_cell_polygon(core_fib, sender_bare)
      poly_receiver <- get_cell_polygon(core_fib, receiver_bare)
      
      L_mols_all <- mols %>% filter(molecule == ligand_gene) %>% filter_mols_in_polygon(poly_sender)
      R_mols_all <- mols %>% filter(molecule == receptor_gene) %>% filter_mols_in_polygon(poly_receiver)
      
      L_mols <- sample_to_n(L_mols_all, L_expected, seed = 777)
      R_mols <- sample_to_n(R_mols_all, R_expected, seed = 778)
      
      # Label neighborhood cells
      dist_to_sender <- sqrt((coords_fib$x - lr_cx)^2 + (coords_fib$y - lr_cy)^2)
      coords_fib$neigh_label <- ifelse(dist_to_sender <= radius_um, "neighbor", "background")
      coords_fib$neigh_label[coords_fib$cell_id == sender_bare] <- "central"
      coords_fib$neigh_label[coords_fib$cell_id == receiver_bare] <- "special"
      core_fib$neigh_label <- coords_fib$neigh_label[match(colnames(core_fib), coords_fib$cell_id)]
      
      # Build base plot
      p_list <- ImageDimPlot(core_fib, fov = fov_name, group.by = "neigh_label",
                             cols = neigh_pal, border.size = 0, axes = FALSE, dark.background = TRUE)
      p_base <- p_list[[1]] + theme(legend.position = "none")
      
      # Get plot-space coordinates
      gb <- ggplot_build(p_base)
      d <- gb$data[[1]]
      centers_plot <- as_tibble(d) %>%
        group_by(group) %>%
        summarize(x0 = mean(x, na.rm = TRUE), y0 = mean(y, na.rm = TRUE), .groups = "drop") %>%
        arrange(group)
      centers_plot$cell_id <- cen_fib@cells
      
      sender_plot <- centers_plot[centers_plot$cell_id == sender_bare, ]
      receiver_plot <- centers_plot[centers_plot$cell_id == receiver_bare, ]
      plot_cx <- sender_plot$x0
      plot_cy <- sender_plot$y0
      
      # Map transcript coords to plot space
      L_plot <- L_mols %>%
        mutate(xp = plot_cx + (x - lr_cx), yp = plot_cy + (y - lr_cy))
      R_plot <- R_mols %>%
        mutate(xp = receiver_plot$x0 + (x - receiver_coords$x), yp = receiver_plot$y0 + (y - receiver_coords$y))
      
      # Create title
      title <- sprintf("%s  |  %s: %d × %s: %d = %.0f",
                       lr_key, ligand_gene, nrow(L_mols), receptor_gene, nrow(R_mols), lr_score)
      
      # Final plot
      p3A <- p_base +
        ggforce::geom_circle(data = data.frame(x0 = plot_cx, y0 = plot_cy, r = radius_um),
                             aes(x0 = x0, y0 = y0, r = r),
                             colour = "white", linewidth = CIRCLE_LINEWIDTH, alpha = 0.5, inherit.aes = FALSE) +
        geom_point(data = L_plot, aes(x = xp, y = yp), 
                   color = L_COLOR, size = L_SIZE, alpha = DOT_ALPHA, inherit.aes = FALSE) +
        geom_point(data = R_plot, aes(x = xp, y = yp),
                   color = R_COLOR, size = R_SIZE, alpha = DOT_ALPHA, inherit.aes = FALSE) +
        geom_segment(data = data.frame(x = sender_plot$x0, y = sender_plot$y0,
                                       xend = receiver_plot$x0, yend = receiver_plot$y0),
                     aes(x = x, y = y, xend = xend, yend = yend),
                     arrow = arrow(length = unit(0.1, "inches"), type = "closed"),
                     color = "white", linewidth = 0.7, inherit.aes = FALSE) +
        coord_fixed(xlim = c(plot_cx - LR_ZOOM_W, plot_cx + LR_ZOOM_W),
                    ylim = c(plot_cy - LR_ZOOM_H, plot_cy + LR_ZOOM_H)) +
        labs(title = title) +
        theme_void() +
        theme(plot.background = element_rect(fill = "black", color = NA),
              panel.background = element_rect(fill = "black", color = NA),
              legend.position = "none",
              plot.title = element_text(color = "white", size = 9, hjust = 0.5, margin = margin(b = 5)))
      
      lr_filename <- gsub("—", "_", lr_key)
      ggsave(file.path(out_dir, paste0("Fig3A_", lr_filename, ".png")), p3A,
             width = 5, height = 5, dpi = PLOT_DPI, bg = "black")
      cat("    Saved: Fig3A_", lr_filename, ".png\n")
      
      # --- Fig3AA: Same cells, no transcripts, no arrow (for the hardcoded LR) ---
      if (lr_key == fig3_lr) {
        cat("  Fig3AA: Cells only (no transcripts, no arrow)...\n")
        
        p3AA <- p_base +
          ggforce::geom_circle(data = data.frame(x0 = plot_cx, y0 = plot_cy, r = radius_um),
                               aes(x0 = x0, y0 = y0, r = r),
                               colour = "white", linewidth = CIRCLE_LINEWIDTH, alpha = 0.5, inherit.aes = FALSE) +
          coord_fixed(xlim = c(plot_cx - LR_ZOOM_W, plot_cx + LR_ZOOM_W),
                      ylim = c(plot_cy - LR_ZOOM_H, plot_cy + LR_ZOOM_H)) +
          theme_void() +
          theme(plot.background = element_rect(fill = "black", color = NA),
                panel.background = element_rect(fill = "black", color = NA),
                legend.position = "none")
        
        ggsave(file.path(out_dir, "Fig3AA_cells_only.png"), p3AA,
               width = 5, height = 5, dpi = PLOT_DPI, bg = "black")
        cat("    Saved: Fig3AA_cells_only.png\n")
      }
    }
    
    rm(niches_raw)  # Free memory
    
  } else {
    cat("  Skipping Fig3A: NICHES or C2C data not available.\n")
  }
  
} else {
  cat("  Skipping Fig3A: plotting cores not available.\n")
}

cat("\n")

# =============================================================================
# FIGURE 6: Radius Sweep (highlight: klppibfn-1)
# =============================================================================
# Fig6: Circle + epsilon at 4 radii (black/white)
# =============================================================================

cat("--- Figure 6: Radius Sweep (Circle + Epsilon-graph) ---\n")

obj_path <- file.path(cfg$paths$intermediate_dir, "xenium_two_puck_processed.rds")

if (file.exists(obj_path)) {
  cat("  Loading data for radius sweep...\n")
  obj <- readRDS(obj_path)
  meta <- obj@meta.data
  
  # Use top region cell for clear tissue structure visualization
  fib_sample <- cfg$samples$fibrosis
  sample_col <- cfg$meta$sample_col
  x_col <- cfg$meta$x_col
  y_col <- cfg$meta$y_col
  
  # Top region cell - shows tissue edge and large acellular void
  focal_cell <- paste0(fib_sample, "_klppibfn-1")
  x0 <- meta[focal_cell, x_col]
  y0 <- meta[focal_cell, y_col]
  
  radii <- c(10, 25, 35, 60)
  zoom_hw <- 300  # Zoom half-width
  
  cat("  Focal cell:", focal_cell, "at (", round(x0, 1), ",", round(y0, 1), ")\n")
  cat("  Radii:", paste(radii, collapse = ", "), "µm\n")
  
  # Get cells in zoom window
  in_zoom <- rownames(meta)[
    meta[[sample_col]] == fib_sample &
      meta[[x_col]] >= (x0 - zoom_hw) & meta[[x_col]] <= (x0 + zoom_hw) &
      meta[[y_col]] >= (y0 - zoom_hw) & meta[[y_col]] <= (y0 + zoom_hw)
  ]
  
  df_zoom <- data.frame(
    cell = in_zoom,
    x = meta[in_zoom, x_col],
    y = meta[in_zoom, y_col]
  )
  cat("  Cells in zoom window:", nrow(df_zoom), "\n")
  
  # Helper: generate circle points
  make_circle <- function(x0, y0, r, n = 240) {
    theta <- seq(0, 2 * pi, length.out = n)
    data.frame(x = x0 + r * cos(theta), y = y0 + r * sin(theta))
  }
  
  # Helper: build epsilon-graph edges (all edges, no subsampling)
  make_epsilon_edges <- function(df_xy, r) {
    coords <- as.matrix(df_xy[, c("x", "y"), drop = FALSE])
    if (nrow(coords) < 2) return(data.frame())
    D <- as.matrix(dist(coords))
    idx <- which(D <= r & D > 0 & upper.tri(D), arr.ind = TRUE)
    if (nrow(idx) == 0) return(data.frame())
    data.frame(
      x1 = df_xy$x[idx[, 1]], y1 = df_xy$y[idx[, 1]],
      x2 = df_xy$x[idx[, 2]], y2 = df_xy$y[idx[, 2]]
    )
  }
  
  # Generate plots for each radius (white bg, all black elements)
  panel_list <- list()
  
  for (r in radii) {
    cat("  Radius:", r, "µm...\n")
    
    circ <- make_circle(x0, y0, r)
    
    # Panel 1: Circle overlay (white bg, black elements)
    p_circle <- ggplot(df_zoom, aes(x = x, y = y)) +
      geom_point(size = 0.6, color = "black") +
      geom_point(data = data.frame(x = x0, y = y0), size = 2.5, color = "black") +
      geom_path(data = circ, linewidth = 0.8, color = "black") +
      coord_equal() +
      labs(title = paste0("Circle (r = ", r, " µm)"), x = "X (µm)", y = "Y (µm)") +
      theme_classic(base_size = 10)
    
    # Epsilon-graph edges (all edges, no subsampling)
    edges <- make_epsilon_edges(df_zoom, r)
    cat("    Edges:", nrow(edges), "\n")
    
    # Panel 2: Epsilon-graph (white bg, black elements)
    p_graph <- ggplot(df_zoom, aes(x = x, y = y)) +
      geom_segment(data = edges, aes(x = x1, y = y1, xend = x2, yend = y2),
                   linewidth = 0.2, alpha = 0.5, color = "black") +
      geom_point(size = 0.6, color = "black") +
      geom_point(data = data.frame(x = x0, y = y0), size = 2.5, color = "black") +
      coord_equal() +
      labs(title = paste0("ε-graph (r = ", r, " µm)"), x = "X (µm)", y = "Y (µm)") +
      theme_classic(base_size = 10)
    
    # Combine panels
    panel <- p_circle + p_graph + plot_layout(ncol = 2)
    panel_list[[paste0("r", r)]] <- panel
  }
  
  # Combine all radii into one figure
  combined <- wrap_plots(panel_list, ncol = 1)
  
  ggsave(file.path(out_dir, "Fig6_radius_sweep.png"), combined,
         width = 10, height = 4 * length(radii), dpi = DPI, bg = "white")
  cat("  Saved: Fig6_radius_sweep.png\n")
  
  rm(obj)  # Free memory
  
} else {
  cat("  Skipping Fig6: two-puck dataset not found.\n")
}

cat("\n")

# =============================================================================
# FIGURE 8: Neighborhood Spaces (highlight: kjmeppap-1)
# =============================================================================
# Fig8A  : Tissue colored by C2N clusters
# Fig8B  : Zoom by C2N
# Fig8C  : C2N UMAP
# Fig8D  : Tissue colored by N2C clusters
# Fig8E  : Zoom by N2C
# Fig8F  : N2C UMAP
# Fig8G  : Tissue colored by NeighComp clusters
# Fig8H  : Zoom by NeighComp
# Fig8I  : NeighComp UMAP
# Fig8J  : C2N cluster profile
# Fig8K  : N2C cluster profile
# Fig8L  : NeighComp cluster profile
# =============================================================================

cat("--- Figure 8: Cluster Views with Fibrosis Highlight ---\n")

if (have_plotting_cores) {
  node_clust_path <- file.path(cfg$paths$intermediate_dir, 
                               "two_puck_node_assays_rad35_clustered_VUHD090_TILD049MA.rds")
  
  if (file.exists(node_clust_path)) {
    node_obj <- readRDS(node_clust_path)
    fib_sample <- cfg$samples$fibrosis
    fib_node <- subset(node_obj, sample == fib_sample)
    
    cat("  Fibrosis cells in node_obj:", ncol(fib_node), "\n")
    
    # Use hardcoded fibrosis highlight cell from config.R
    # This is the same cell as Fig1 (Inflammatory Fibroblast in NeighComp Cluster 5)
    highlight_cell_fig8 <- cfg$figure_cells$fibrosis_highlight
    cat("  Using hardcoded fibrosis highlight cell:", highlight_cell_fig8, "\n")
    radius_um <- 35
    ZOOM_W_8 <- 70
    ZOOM_H_8 <- 70
    HIGHLIGHT_SIZE <- 4
    
    # Transfer all cluster types to plotting core
    core_cells <- colnames(core_fib)
    for (clust_type in c("C2N_clusters", "N2C_clusters", "NeighComp_clusters")) {
      node_clust <- fib_node@meta.data[[clust_type]]
      names(node_clust) <- fib_node$cell_id
      matched <- node_clust[core_cells]
      core_fib@meta.data[[clust_type]] <- as.character(matched)
      core_fib@meta.data[[clust_type]][is.na(core_fib@meta.data[[clust_type]])] <- "NA"
    }
    
    cen <- core_fib[[fov_name]]@boundaries[["centroids"]]
    
    # Helper for cluster colors (uses custom palettes)
    get_cluster_colors_fig8 <- function(clusters, palette_type = NULL) {
      base_pal <- switch(palette_type,
                         "C2N" = c2n_palette,
                         "N2C" = n2c_palette,
                         "NeighComp" = neighcomp_palette,
                         NULL
      )
      
      valid <- clusters[clusters != "NA"]
      levels <- sort(as.numeric(unique(valid)))
      levels <- as.character(levels)
      
      if (!is.null(base_pal)) {
        cols <- base_pal[levels]
        missing <- is.na(cols)
        if (any(missing)) {
          cols[missing] <- scales::hue_pal()(sum(missing))
        }
      } else {
        cols <- scales::hue_pal()(length(levels))
      }
      names(cols) <- levels
      if ("NA" %in% clusters) cols["NA"] <- "grey30"
      list(levels = c(levels, if("NA" %in% clusters) "NA" else NULL), colors = cols)
    }
    
    # Helper to get color for specific cluster
    get_cluster_color_fig8 <- function(cluster_num, n_total, palette_type = NULL) {
      base_pal <- switch(palette_type,
                         "C2N" = c2n_palette,
                         "N2C" = n2c_palette,
                         "NeighComp" = neighcomp_palette,
                         NULL
      )
      if (!is.null(base_pal) && as.character(cluster_num) %in% names(base_pal)) {
        return(base_pal[[as.character(cluster_num)]])
      }
      cols <- scales::hue_pal()(n_total)
      cols[as.numeric(cluster_num) + 1]
    }
    
    # -------------------------------------------------------------------------
    # HELPER: Make tissue + zoom for any cluster type
    # Panel letters: A/B for C2N, D/E for N2C, G/H for NeighComp
    # -------------------------------------------------------------------------
    make_cluster_panels <- function(cluster_col, title_prefix, tissue_letter, zoom_letter) {
      cat("  Creating Fig8", tissue_letter, "/", zoom_letter, ":", title_prefix, "...\n")
      
      cc <- get_cluster_colors_fig8(core_fib@meta.data[[cluster_col]], title_prefix)
      core_fib@meta.data[[cluster_col]] <- factor(core_fib@meta.data[[cluster_col]], levels = cc$levels)
      
      p_base <- ImageDimPlot(core_fib, fov = fov_name, group.by = cluster_col,
                             cols = cc$colors, border.size = 0, axes = FALSE, 
                             dark.background = TRUE)
      
      # Get plot coordinates
      gb <- ggplot_build(p_base[[1]])
      d <- gb$data[[1]]
      centers <- as_tibble(d) %>%
        group_by(group) %>%
        summarize(x0 = mean(x, na.rm = TRUE), y0 = mean(y, na.rm = TRUE), .groups = "drop") %>%
        arrange(group)
      centers$cell_id <- cen@cells
      hl <- centers[centers$cell_id == highlight_cell_fig8, ]
      px <- hl$x0; py <- hl$y0
      
      # --- Tissue plot (A, D, G) ---
      p_tissue <- p_base[[1]] +
        ggforce::geom_circle(data = data.frame(x0 = px, y0 = py, r = radius_um),
                             aes(x0 = x0, y0 = y0, r = r),
                             colour = "white", linewidth = 1.5, alpha = 0.9, inherit.aes = FALSE) +
        labs(title = paste(title_prefix, "Clusters")) +
        guides(fill = guide_legend(ncol = 2, override.aes = list(size = 3))) +
        theme(plot.background = element_rect(fill = "black", color = NA),
              panel.background = element_rect(fill = "black", color = NA),
              legend.background = element_rect(fill = "black", color = NA),
              legend.text = element_text(color = "white", size = 7),
              legend.title = element_text(color = "white", size = 9),
              legend.key.size = unit(0.4, "cm"),
              plot.title = element_text(color = "white", hjust = 0.5, size = 14),
              plot.margin = margin(10, 10, 10, 10))
      
      tissue_file <- paste0("Fig8", tissue_letter, "_", gsub("_clusters", "", cluster_col), "_tissue.png")
      ggsave(file.path(out_dir, tissue_file), p_tissue,
             width = 10, height = 6, dpi = PLOT_DPI, bg = "black")
      cat("    Saved:", tissue_file, "\n")
      
      # --- Zoom plot ---
      p_zoom <- p_base[[1]] +
        ggforce::geom_circle(data = data.frame(x0 = px, y0 = py, r = radius_um),
                             aes(x0 = x0, y0 = y0, r = r),
                             colour = "white", linewidth = CIRCLE_LINEWIDTH, alpha = 0.9, inherit.aes = FALSE) +
        geom_point(data = data.frame(x = px, y = py),
                   aes(x = x, y = y), color = "white", size = 2, inherit.aes = FALSE) +
        coord_fixed(xlim = c(px - ZOOM_W_8, px + ZOOM_W_8), ylim = c(py - ZOOM_H_8, py + ZOOM_H_8)) +
        theme_void() +
        theme(plot.background = element_rect(fill = "black", color = NA),
              panel.background = element_rect(fill = "black", color = NA),
              legend.position = "none")
      
      zoom_file <- paste0("Fig8", zoom_letter, "_", gsub("_clusters", "", cluster_col), "_zoom.png")
      ggsave(file.path(out_dir, zoom_file), p_zoom,
             width = 4, height = 4, dpi = PLOT_DPI, bg = "black")
      cat("    Saved:", zoom_file, "\n")
    }
    
    # -------------------------------------------------------------------------
    # HELPER: Make UMAP for any cluster type
    # -------------------------------------------------------------------------
    make_umap_panel <- function(reduction, cluster_col, title, fig_name) {
      cat("  Creating", fig_name, "...\n")
      
      umap_coords <- Embeddings(node_obj, reduction)
      highlight_idx <- which(node_obj$cell_id == highlight_cell_fig8 & node_obj$sample == fib_sample)
      highlight_umap <- umap_coords[highlight_idx, ]
      
      cluster_levels <- sort(as.numeric(unique(as.character(node_obj@meta.data[[cluster_col]]))))
      cluster_levels <- as.character(cluster_levels)
      n_clust <- length(cluster_levels)
      
      # Use custom palette based on title
      base_pal <- if (grepl("C2N", title)) c2n_palette 
      else if (grepl("N2C", title)) n2c_palette 
      else if (grepl("NeighComp", title)) neighcomp_palette 
      else NULL
      
      if (!is.null(base_pal)) {
        clust_colors <- base_pal[cluster_levels]
        missing <- is.na(clust_colors)
        if (any(missing)) clust_colors[missing] <- scales::hue_pal()(sum(missing))
      } else {
        clust_colors <- scales::hue_pal()(n_clust)
      }
      names(clust_colors) <- cluster_levels
      
      umap_df <- data.frame(
        UMAP1 = umap_coords[, 1],
        UMAP2 = umap_coords[, 2],
        cluster = factor(node_obj@meta.data[[cluster_col]], levels = cluster_levels)
      )
      
      p <- ggplot(umap_df, aes(x = UMAP1, y = UMAP2, color = cluster)) +
        geom_point(size = 0.3, alpha = 1) +
        geom_point(data = data.frame(x = highlight_umap[1], y = highlight_umap[2]),
                   aes(x = x, y = y), color = "white", size = HIGHLIGHT_SIZE + 1, 
                   shape = 21, stroke = 2, fill = NA, inherit.aes = FALSE) +
        scale_color_manual(values = clust_colors, name = gsub("_clusters", " Cluster", cluster_col)) +
        guides(color = guide_legend(ncol = 2, override.aes = list(size = 3, alpha = 1))) +
        labs(title = title, x = "UMAP 1", y = "UMAP 2") +
        coord_fixed() +
        theme_void() +
        theme(
          plot.background = element_rect(fill = "black", color = NA),
          panel.background = element_rect(fill = "black", color = NA),
          legend.background = element_rect(fill = "black", color = NA),
          legend.text = element_text(color = "white", size = 7),
          legend.title = element_text(color = "white", size = 9),
          legend.key.size = unit(0.4, "cm"),
          plot.title = element_text(color = "white", hjust = 0.5, size = 14),
          axis.title = element_text(color = "white", size = 10),
          plot.margin = margin(10, 10, 10, 10)
        )
      
      ggsave(file.path(out_dir, paste0(fig_name, ".png")), p,
             width = 6, height = 5, dpi = PLOT_DPI, bg = "black")
      cat("    Saved:", fig_name, ".png\n")
    }
    
    # --- Generate C2N panels (Fig8A tissue, 8B zoom, 8C umap) ---
    make_cluster_panels("C2N_clusters", "C2N", "A", "B")
    make_umap_panel("C2N_UMAP", "C2N_clusters", "C2N UMAP", "Fig8C_C2N_umap")
    
    # --- Generate N2C panels (Fig8D tissue, 8E zoom, 8F umap) ---
    make_cluster_panels("N2C_clusters", "N2C", "D", "E")
    make_umap_panel("N2C_UMAP", "N2C_clusters", "N2C UMAP", "Fig8F_N2C_umap")
    
    # --- Generate NeighComp panels (Fig8G tissue, 8H zoom, 8I umap) ---
    make_cluster_panels("NeighComp_clusters", "NeighComp", "G", "H")
    make_umap_panel("NeighComp_UMAP", "NeighComp_clusters", "NeighComp UMAP", "Fig8I_NeighComp_umap")
    
    # -------------------------------------------------------------------------
    # FIGURE 8J-L: Spectral Plots for highlight cell's clusters
    # -------------------------------------------------------------------------
    # All spectral plots use FindMarkers to identify cluster-defining features.
    # Format matches Fig1E: avg_log2FC on X-axis, label = "log2FC | pct.1 vs pct.2"
    # Shows TOP 10 markers (highest avg_log2FC) for each cluster.
    # -------------------------------------------------------------------------
    cat("  Creating spectral plots (Fig8J-L)...\n")
    
    cell_idx <- which(node_obj$cell_id == highlight_cell_fig8 & node_obj$sample == fib_sample)
    c2n_cluster <- as.character(node_obj$C2N_clusters[cell_idx])
    n2c_cluster <- as.character(node_obj$N2C_clusters[cell_idx])
    neighcomp_cluster <- as.character(node_obj$NeighComp_clusters[cell_idx])
    
    cat("    Highlight cell clusters: C2N=", c2n_cluster, ", N2C=", n2c_cluster, 
        ", NeighComp=", neighcomp_cluster, "\n")
    
    # Helper function for consistent spectral plots
    make_spectral_plot <- function(markers_df, cluster_num, n_clusters, title_prefix, 
                                   subtitle_text, output_file, clean_feature_names = FALSE) {
      if (nrow(markers_df) == 0) {
        stop("No markers found for ", title_prefix, " cluster ", cluster_num, 
             ". FindMarkers returned 0 rows - check thresholds or cluster size.")
      }
      
      markers_df$feature <- rownames(markers_df)
      if (clean_feature_names) {
        markers_df$feature <- gsub("finalCT--", "", markers_df$feature)
      }
      markers_df <- markers_df %>% arrange(desc(avg_log2FC)) %>% head(10)
      markers_df$feature <- factor(markers_df$feature, levels = rev(markers_df$feature))
      markers_df$label <- sprintf("%.2f | %.0f%% vs %.0f%%", 
                                  markers_df$avg_log2FC, 
                                  markers_df$pct.1 * 100, 
                                  markers_df$pct.2 * 100)
      cluster_color <- get_cluster_color_fig8(cluster_num, n_clusters, title_prefix)
      
      p <- ggplot(markers_df, aes(x = avg_log2FC, y = feature)) +
        geom_col(fill = cluster_color, alpha = 0.9) +
        geom_text(aes(label = label), hjust = -0.05, color = "white", size = 2.5) +
        scale_x_continuous(expand = expansion(mult = c(0, 0.5))) +
        labs(title = paste0(title_prefix, " Cluster ", cluster_num, ": Top 10 Markers"),
             subtitle = paste0(subtitle_text, "\nBar = avg_log2FC | Label = log2FC | pct.cluster vs pct.others"),
             x = "avg_log2FC", y = NULL) +
        theme_minimal() +
        theme(plot.background = element_rect(fill = "black", color = NA),
              panel.background = element_rect(fill = "black", color = NA),
              panel.grid.major.y = element_blank(), panel.grid.minor = element_blank(),
              panel.grid.major.x = element_line(color = "grey30", linewidth = 0.3),
              text = element_text(color = "white"),
              axis.text = element_text(color = "white", size = 8),
              axis.title = element_text(color = "white", size = 9),
              plot.title = element_text(color = cluster_color, size = 12, face = "bold"),
              plot.subtitle = element_text(color = "grey70", size = 7),
              plot.margin = margin(15, 15, 15, 15))
      
      ggsave(file.path(out_dir, output_file), p, 
             width = 5, height = 5, dpi = PLOT_DPI, bg = "black")
      cat("    Saved:", output_file, "\n")
    }
    
    # --- Fig8J: C2N Cluster Markers (LR signals this cluster SENDS - outgoing) ---
    cat("    Fig8J: C2N cluster", c2n_cluster, "markers...\n")
    DefaultAssay(node_obj) <- "C2N_rad35_raw"
    Idents(node_obj) <- "C2N_clusters"
    
    c2n_markers <- FindMarkers(node_obj, ident.1 = c2n_cluster, only.pos = TRUE, 
                               min.pct = 0.05, logfc.threshold = 0.1, verbose = FALSE)
    
    if (nrow(c2n_markers) == 0) {
      cat("    WARNING: No C2N markers found! Trying with lower thresholds...\n")
      c2n_markers <- FindMarkers(node_obj, ident.1 = c2n_cluster, only.pos = TRUE, 
                                 min.pct = 0.01, logfc.threshold = 0.01, verbose = FALSE)
    }
    
    if (nrow(c2n_markers) == 0) {
      stop("Fig8J FAILED: No C2N markers found for cluster ", c2n_cluster, 
           " even with min.pct=0.01 and logfc.threshold=0.01. ",
           "This cluster may not have distinguishing outgoing signals.")
    }
    
    make_spectral_plot(c2n_markers, c2n_cluster, length(unique(node_obj$C2N_clusters)),
                       "C2N", "LR signals this cluster sends (outgoing)", 
                       "Fig8J_C2N_spectral.png")
    
    # --- Fig8K: N2C Cluster Markers (LR signals this cluster RECEIVES - incoming) ---
    # BIDIRECTIONAL: Shows both enriched (positive) and depleted (negative) markers
    cat("    Fig8K: N2C cluster", n2c_cluster, "markers (bidirectional)...\n")
    DefaultAssay(node_obj) <- "N2C_rad35_raw"
    Idents(node_obj) <- "N2C_clusters"
    
    # Get ALL markers (both positive and negative)
    n2c_markers <- FindMarkers(node_obj, ident.1 = n2c_cluster, only.pos = FALSE, 
                               min.pct = 0.05, logfc.threshold = 0.1, verbose = FALSE)
    
    if (nrow(n2c_markers) == 0) {
      cat("    WARNING: No N2C markers at standard thresholds. Trying with no filters...\n")
      n2c_markers <- FindMarkers(node_obj, ident.1 = n2c_cluster, only.pos = FALSE, 
                                 min.pct = 0, logfc.threshold = 0, verbose = FALSE)
      cat("    Found", nrow(n2c_markers), "markers with no filters\n")
    }
    
    if (nrow(n2c_markers) == 0) {
      stop("Fig8K FAILED: No N2C markers found for cluster ", n2c_cluster, 
           " even with min.pct=0 and logfc.threshold=0. ",
           "This cluster receives no distinguishing incoming signals.")
    }
    
    # Separate positive and negative markers
    n2c_markers$feature <- rownames(n2c_markers)
    n2c_pos <- n2c_markers[n2c_markers$avg_log2FC > 0, ] %>% arrange(desc(avg_log2FC)) %>% head(5)
    n2c_neg <- n2c_markers[n2c_markers$avg_log2FC < 0, ] %>% arrange(avg_log2FC) %>% head(5)
    
    cat("    Found", nrow(n2c_pos), "positive,", nrow(n2c_neg), "negative markers\n")
    
    # Combine: positive on top, negative on bottom
    n2c_bidirectional <- rbind(n2c_pos, n2c_neg)
    n2c_bidirectional$feature <- factor(n2c_bidirectional$feature, 
                                        levels = rev(n2c_bidirectional$feature))
    n2c_bidirectional$label <- sprintf("%.2f | %.0f%% vs %.0f%%", 
                                       n2c_bidirectional$avg_log2FC, 
                                       n2c_bidirectional$pct.1 * 100, 
                                       n2c_bidirectional$pct.2 * 100)
    # Get cluster color
    n_clust_n2c <- length(unique(node_obj$N2C_clusters))
    cluster_color_n2c <- if (!is.null(n2c_palette[[as.character(n2c_cluster)]])) {
      n2c_palette[[as.character(n2c_cluster)]]
    } else {
      scales::hue_pal()(n_clust_n2c)[as.numeric(n2c_cluster) + 1]
    }
    
    p8K <- ggplot(n2c_bidirectional, aes(x = avg_log2FC, y = feature)) +
      geom_col(fill = cluster_color_n2c, alpha = 0.9) +
      # Zero line
      geom_vline(xintercept = 0, linetype = "solid", color = "white", linewidth = 0.8) +
      # ALL labels extend RIGHT (inside negative bars, outside positive bar)
      geom_text(aes(label = label), hjust = -0.05, color = "white", size = 2.2) +
      # Linear scale: minimal left expansion, generous right for positive label
      scale_x_continuous(expand = expansion(mult = c(0.05, 0.5))) +
      labs(title = paste0("N2C Cluster ", n2c_cluster, ": Enriched vs Depleted"),
           subtitle = "Incoming LR signals | Left = depleted, Right = enriched",
           x = "avg_log2FC", y = NULL) +
      theme_minimal() +
      theme(plot.background = element_rect(fill = "black", color = NA),
            panel.background = element_rect(fill = "black", color = NA),
            panel.grid.major.y = element_blank(), panel.grid.minor = element_blank(),
            panel.grid.major.x = element_line(color = "grey30", linewidth = 0.3),
            text = element_text(color = "white"),
            axis.text = element_text(color = "white", size = 8),
            axis.title = element_text(color = "white", size = 9),
            plot.title = element_text(color = cluster_color_n2c, size = 11, face = "bold"),
            plot.subtitle = element_text(color = "grey70", size = 7),
            legend.position = "none",
            plot.margin = margin(15, 15, 15, 15))
    
    ggsave(file.path(out_dir, "Fig8K_N2C_spectral.png"), p8K, 
           width = 5, height = 5, dpi = PLOT_DPI, bg = "black")
    cat("    Saved: Fig8K_N2C_spectral.png\n")
    
    # --- Fig8L: NeighComp Cluster Markers (cell types in neighborhood) ---
    cat("    Fig8L: NeighComp cluster", neighcomp_cluster, "markers...\n")
    DefaultAssay(node_obj) <- "NeighComp_finalCT_rad35_pct"
    Idents(node_obj) <- "NeighComp_clusters"
    
    neighcomp_markers <- FindMarkers(node_obj, ident.1 = neighcomp_cluster, only.pos = TRUE, 
                                     min.pct = 0.1, logfc.threshold = 0.25, verbose = FALSE)
    
    if (nrow(neighcomp_markers) == 0) {
      cat("    WARNING: No NeighComp markers found! Trying with lower thresholds...\n")
      neighcomp_markers <- FindMarkers(node_obj, ident.1 = neighcomp_cluster, only.pos = TRUE, 
                                       min.pct = 0.05, logfc.threshold = 0.1, verbose = FALSE)
    }
    
    if (nrow(neighcomp_markers) == 0) {
      stop("Fig8L FAILED: No NeighComp markers found for cluster ", neighcomp_cluster, 
           " even with lower thresholds. ",
           "This cluster may not have distinguishing neighborhood composition.")
    }
    
    make_spectral_plot(neighcomp_markers, neighcomp_cluster, length(unique(node_obj$NeighComp_clusters)),
                       "NeighComp", "Cell types enriched in this cluster's neighborhood", 
                       "Fig8L_NeighComp_spectral.png", clean_feature_names = TRUE)
    
    rm(node_obj, fib_node)
    cat("  Figure 8 complete!\n")
    
  } else {
    cat("  Skipping: clustered node object not found.\n")
  }
} else {
  cat("  Skipping: plotting cores not available.\n")
}

cat("\n")

# =============================================================================
# FIGURE 9: Outgoing C2N Signals (highlight: kjmeppap-1)
# =============================================================================
# Fig9A: All outgoing edges from central cell
# Fig9B: COL1A2—CD44 outgoing signals
# Fig9C: FN1—CD44 outgoing signals
# Fig9D: COL1A2—ITGB1 outgoing signals
# Fig9E: FN1—ITGB1 outgoing signals
# Fig9F: FN1—ITGA3 outgoing signals
# =============================================================================

cat("--- Figure 9: Outgoing C2N Signals ---\n")

if (have_plotting_cores && !is.null(c2c_obj)) {
  
  # Central cell from config
  central_cell_9 <- cfg$figure_cells$fibrosis_highlight
  cat("  Central cell:", central_cell_9, "\n")
  
  # Get raw centroid coordinates (for distance calculations)
  cen_9 <- core_fib[[fov_name]]@boundaries[["centroids"]]
  coords_raw <- data.frame(
    cell_id = cen_9@cells,
    x = cen_9@coords[, "x"],
    y = cen_9@coords[, "y"],
    stringsAsFactors = FALSE
  )
  
  central_raw <- coords_raw[coords_raw$cell_id == central_cell_9, ]
  cx_raw <- central_raw$x
  cy_raw <- central_raw$y
  cat("  Central coords (raw):", round(cx_raw, 1), ",", round(cy_raw, 1), "\n")
  
  # Get all outgoing edges from C2C object (sender = central cell)
  fib_edges_9 <- c2c_obj@meta.data[c2c_obj$Sample == s_fib, ]
  fib_edges_9$edge_id <- rownames(fib_edges_9)
  sender_pattern_9 <- paste0("_", central_cell_9, "$")
  outgoing_9 <- fib_edges_9[grepl(sender_pattern_9, fib_edges_9$SenderBarcode), ]
  cat("  Outgoing edges found:", nrow(outgoing_9), "\n")
  
  if (nrow(outgoing_9) > 0) {
    
    # Extract receiver cell IDs
    outgoing_9$receiver_bare <- sub("^[^_]+_", "", outgoing_9$ReceiverBarcode)
    
    # Remove autocrine edges (receiver = sender)
    outgoing_9 <- outgoing_9[outgoing_9$receiver_bare != central_cell_9, ]
    cat("  Edges after removing autocrine:", nrow(outgoing_9), "\n")
    
    # Create neighbor labels based on distance in raw coord space
    dist_to_central <- sqrt((coords_raw$x - cx_raw)^2 + (coords_raw$y - cy_raw)^2)
    coords_raw$neigh_label <- ifelse(dist_to_central <= radius_um, "neighbor", "background")
    coords_raw$neigh_label[coords_raw$cell_id == central_cell_9] <- "central"
    core_fib$neigh_label <- coords_raw$neigh_label[match(colnames(core_fib), coords_raw$cell_id)]
    
    # All cells grey
    grey_pal <- c(central = "grey50", neighbor = "grey40", background = "grey40")
    
    # Build base plot with cell segmentations (use boundaries = "segmentations")
    p9_base_list <- ImageDimPlot(core_fib, fov = fov_name, group.by = "neigh_label",
                                 boundaries = "segmentations",
                                 cols = grey_pal, border.size = 0, axes = FALSE,
                                 dark.background = TRUE)
    p9_base <- p9_base_list[[1]] + theme(legend.position = "none")
    
    # Get plot-space coordinates using ggplot_build
    gb_9 <- ggplot_build(p9_base)
    d_9 <- gb_9$data[[1]]
    centers_9 <- d_9 %>%
      group_by(group) %>%
      summarize(x0 = mean(x, na.rm = TRUE), y0 = mean(y, na.rm = TRUE), .groups = "drop") %>%
      arrange(group)
    centers_9$cell_id <- cen_9@cells
    
    # Central cell in plot space
    central_plot_9 <- centers_9[centers_9$cell_id == central_cell_9, ]
    plot_cx_9 <- central_plot_9$x0
    plot_cy_9 <- central_plot_9$y0
    cat("  Central coords (plot space):", round(plot_cx_9, 1), ",", round(plot_cy_9, 1), "\n")
    
    # Receiver coords in plot space
    outgoing_9$rx_plot <- centers_9$x0[match(outgoing_9$receiver_bare, centers_9$cell_id)]
    outgoing_9$ry_plot <- centers_9$y0[match(outgoing_9$receiver_bare, centers_9$cell_id)]
    outgoing_9 <- outgoing_9[!is.na(outgoing_9$rx_plot), ]
    cat("  Edges with valid plot coords:", nrow(outgoing_9), "\n")
    
    # Arrow settings
    ZOOM_HW_9 <- 70
    ARROW_SIZE <- unit(0.06, "inches")
    ARROW_LW <- 0.5  # Slightly thicker for visibility
    
    # -------------------------------------------------------------------------
    # FIG 9A: All outgoing edges (white arrows)
    # -------------------------------------------------------------------------
    cat("  Fig9A: All outgoing edges...\n")
    
    arrows_9a <- data.frame(
      x = rep(plot_cx_9, nrow(outgoing_9)),
      y = rep(plot_cy_9, nrow(outgoing_9)),
      xend = outgoing_9$rx_plot,
      yend = outgoing_9$ry_plot
    )
    
    p9A <- p9_base +
      geom_segment(data = arrows_9a, 
                   aes(x = x, y = y, xend = xend, yend = yend),
                   arrow = arrow(length = ARROW_SIZE, type = "closed"),
                   color = "white", linewidth = ARROW_LW,
                   inherit.aes = FALSE) +
      ggforce::geom_circle(data = data.frame(x0 = plot_cx_9, y0 = plot_cy_9, r = radius_um),
                           aes(x0 = x0, y0 = y0, r = r),
                           colour = "white", linewidth = CIRCLE_LINEWIDTH, fill = NA,
                           inherit.aes = FALSE) +
      geom_point(data = data.frame(x = plot_cx_9, y = plot_cy_9),
                 aes(x = x, y = y), color = "white", size = 2, inherit.aes = FALSE) +
      coord_fixed(xlim = c(plot_cx_9 - ZOOM_HW_9, plot_cx_9 + ZOOM_HW_9),
                  ylim = c(plot_cy_9 - ZOOM_HW_9, plot_cy_9 + ZOOM_HW_9)) +
      labs(title = paste0("Outgoing edges (", nrow(outgoing_9), " neighbors)")) +
      theme_void() +
      theme(plot.background = element_rect(fill = "black", color = NA),
            panel.background = element_rect(fill = "black", color = NA),
            legend.position = "none",
            plot.title = element_text(color = "white", size = 10, hjust = 0.5))
    
    ggsave(file.path(out_dir, "Fig9A_connectivity_all.png"), p9A,
           width = 5, height = 5, dpi = PLOT_DPI, bg = "black")
    cat("    Saved: Fig9A_connectivity_all.png\n")
    
    # -------------------------------------------------------------------------
    # FIG 9B-F: LR-specific outgoing signals
    # -------------------------------------------------------------------------
    # Selected C2N markers for Cluster 0 (curated for ligand/receptor diversity, not strict ACTUAL top 5 ranking, but in top from spectral) )
    top5_c2n_lrs <- c("COL1A2—CD44", "FN1—CD44", "COL1A2—ITGB1", "FN1—ITGB1", "FN1—ITGA3")
    panel_letters <- c("B", "C", "D", "E", "F")
    
    # Get LR score matrix
    assay_name_9 <- paste0("C2C_rad", rad_um, "_raw")
    lr_mat_9 <- GetAssayData(c2c_obj, assay = assay_name_9, layer = "data")
    
    for (i in seq_along(top5_c2n_lrs)) {
      lr_name <- top5_c2n_lrs[i]
      panel_letter <- panel_letters[i]
      lr_clean <- gsub("—", "_", lr_name)
      
      cat("  Fig9", panel_letter, ":", lr_name, "...\n")
      
      # Get LR scores for outgoing edges
      lr_scores <- as.numeric(lr_mat_9[lr_name, outgoing_9$edge_id])
      outgoing_9$lr_score <- lr_scores
      
      # Filter to edges with score > 0
      active_edges <- outgoing_9[outgoing_9$lr_score > 0, ]
      n_active <- nrow(active_edges)
      n_total <- nrow(outgoing_9)
      
      cat("    Active edges:", n_active, "/", n_total, "\n")
      
      if (n_active > 0) {
        # Build arrow data for active edges
        arrows_lr <- data.frame(
          x = rep(plot_cx_9, n_active),
          y = rep(plot_cy_9, n_active),
          xend = active_edges$rx_plot,
          yend = active_edges$ry_plot,
          score = active_edges$lr_score
        )
        
        # Sort by score so higher scores are drawn on top
        arrows_lr <- arrows_lr[order(arrows_lr$score), ]
        
        # Cap score at 95th percentile for color scale
        score_cap <- quantile(arrows_lr$score, 0.95, na.rm = TRUE)
        arrows_lr$score_capped <- pmin(arrows_lr$score, score_cap)
        
        p9_lr <- p9_base +
          geom_segment(data = arrows_lr, 
                       aes(x = x, y = y, xend = xend, yend = yend, color = score_capped),
                       arrow = arrow(length = ARROW_SIZE, type = "closed"),
                       linewidth = ARROW_LW,
                       inherit.aes = FALSE) +
          scale_color_gradient(low = "blue", high = "red", name = "LR Score") +
          ggforce::geom_circle(data = data.frame(x0 = plot_cx_9, y0 = plot_cy_9, r = radius_um),
                               aes(x0 = x0, y0 = y0, r = r),
                               colour = "white", linewidth = CIRCLE_LINEWIDTH, fill = NA,
                               inherit.aes = FALSE) +
          geom_point(data = data.frame(x = plot_cx_9, y = plot_cy_9),
                     aes(x = x, y = y), color = "white", size = 2, inherit.aes = FALSE) +
          coord_fixed(xlim = c(plot_cx_9 - ZOOM_HW_9, plot_cx_9 + ZOOM_HW_9),
                      ylim = c(plot_cy_9 - ZOOM_HW_9, plot_cy_9 + ZOOM_HW_9)) +
          labs(title = paste0(lr_name, " (", n_active, "/", n_total, " edges with LR score > 0)")) +
          theme_void() +
          theme(plot.background = element_rect(fill = "black", color = NA),
                panel.background = element_rect(fill = "black", color = NA),
                legend.position = "right",
                legend.background = element_rect(fill = "black", color = NA),
                legend.text = element_text(color = "white", size = 7),
                legend.title = element_text(color = "white", size = 8),
                plot.title = element_text(color = "white", size = 9, hjust = 0.5)) +
          guides(fill = "none")  # Hide neigh_label legend, keep color legend
        
      } else {
        # No active edges - show empty plot with message
        p9_lr <- p9_base +
          ggforce::geom_circle(data = data.frame(x0 = plot_cx_9, y0 = plot_cy_9, r = radius_um),
                               aes(x0 = x0, y0 = y0, r = r),
                               colour = "white", linewidth = CIRCLE_LINEWIDTH, fill = NA,
                               inherit.aes = FALSE) +
          geom_point(data = data.frame(x = plot_cx_9, y = plot_cy_9),
                     aes(x = x, y = y), color = "white", size = 2, inherit.aes = FALSE) +
          coord_fixed(xlim = c(plot_cx_9 - ZOOM_HW_9, plot_cx_9 + ZOOM_HW_9),
                      ylim = c(plot_cy_9 - ZOOM_HW_9, plot_cy_9 + ZOOM_HW_9)) +
          labs(title = paste0(lr_name, " (0/", n_total, " edges with LR score > 0)")) +
          theme_void() +
          theme(plot.background = element_rect(fill = "black", color = NA),
                panel.background = element_rect(fill = "black", color = NA),
                legend.position = "none",
                plot.title = element_text(color = "white", size = 10, hjust = 0.5))
      }
      
      ggsave(file.path(out_dir, paste0("Fig9", panel_letter, "_", lr_clean, ".png")), p9_lr,
             width = 5, height = 5, dpi = PLOT_DPI, bg = "black")
      cat("    Saved: Fig9", panel_letter, "_", lr_clean, ".png\n")
    }
    
    cat("  Figure 9 complete!\n")
    
  } else {
    cat("  Skipping Figure 9: No outgoing edges found for central cell.\n")
  }
  
} else {
  cat("  Skipping Figure 9: plotting cores or C2C data not available.\n")
}

cat("\n")

# =============================================================================
# FIGURE 10: Fibrotic Focus Highlight (NeighComp Cluster 5)
# =============================================================================
# Fig10A: Full tissue with Cluster 5 highlighted + circle
# Fig10B: Zoom on highlight cell
# Fig10C: Zoom with intra vs extra cluster edges
# =============================================================================

cat("--- Figure 10A: Focus Highlight (Segmented) ---\n")

if (have_plotting_cores) {
  # Get the highlight cell's NeighComp cluster
  highlight_cell_10a <- cfg$figure_cells$fibrosis_highlight
  
  # Load node object to get cluster info
  node_path_10a <- file.path(
    cfg$paths$intermediate_dir,
    paste0("two_puck_node_assays_rad", rad_um, "_clustered_", s_ctrl, "_", s_fib, ".rds")
  )
  
  if (file.exists(node_path_10a)) {
    node_obj_10a <- readRDS(node_path_10a)
    
    # Find the highlight cell's NeighComp cluster
    cell_idx_10a <- which(node_obj_10a$cell_id == highlight_cell_10a & node_obj_10a$sample == s_fib)
    focus_cluster <- as.character(node_obj_10a$NeighComp_clusters[cell_idx_10a])
    cat("  Highlight cell:", highlight_cell_10a, "is in NeighComp cluster:", focus_cluster, "\n")
    
    # Get NeighComp cluster for all cells in plotting core
    core_cells <- colnames(core_fib)
    fib_node <- node_obj_10a@meta.data[node_obj_10a$sample == s_fib, ]
    fib_node$cell_id_bare <- sub("^[^_]+_", "", rownames(fib_node))
    
    # Match clusters to plotting core cells
    matched_clusters_10a <- fib_node$NeighComp_clusters[match(core_cells, fib_node$cell_id_bare)]
    focus_label <- paste0("Cluster ", focus_cluster)
    other_label <- "Other clusters"
    core_fib$focus_region <- ifelse(matched_clusters_10a == focus_cluster, focus_label, other_label)
    core_fib$focus_region[is.na(core_fib$focus_region)] <- other_label
    # Set factor levels so focus cluster appears first in legend
    core_fib$focus_region <- factor(core_fib$focus_region, levels = c(focus_label, other_label))
    
    # Get the cluster color (using same scheme as Fig8)
    n_neighcomp_clusters <- length(unique(node_obj_10a$NeighComp_clusters))
    cluster_color <- neighcomp_palette[[as.character(focus_cluster)]]
    if (is.null(cluster_color)) cluster_color <- scales::hue_pal()(n_neighcomp_clusters)[as.numeric(focus_cluster) + 1]
    focus_palette <- setNames(c(cluster_color, "grey40"), c(focus_label, other_label))
    
    cat("  Focus cluster color:", cluster_color, "\n")
    
    # Create segmented plot
    tryCatch({
      DefaultBoundary(core_fib[[fov_name]]) <- "segmentations"
    }, error = function(e) NULL)
    
    p10A_list <- ImageDimPlot(core_fib, fov = fov_name, group.by = "focus_region",
                              cols = focus_palette, border.size = 0, axes = FALSE, 
                              dark.background = TRUE)
    
    # Get plot coordinates using ggplot_build (same approach as Fig8)
    gb <- ggplot_build(p10A_list[[1]])
    d <- gb$data[[1]]
    centers_10a <- as_tibble(d) %>%
      group_by(group) %>%
      summarize(x0 = mean(x, na.rm = TRUE), y0 = mean(y, na.rm = TRUE), .groups = "drop") %>%
      arrange(group)
    cen_10a <- core_fib[[fov_name]]@boundaries[["centroids"]]
    centers_10a$cell_id <- cen_10a@cells
    hl <- centers_10a[centers_10a$cell_id == highlight_cell_10a, ]
    px <- hl$x0; py <- hl$y0
    cat("  Highlight cell plot coords:", px, py, "\n")
    
    # Fig10A: Full tissue with highlight circle
    p10A <- p10A_list[[1]] +
      ggforce::geom_circle(data = data.frame(x0 = px, y0 = py, r = radius_um),
                           aes(x0 = x0, y0 = y0, r = r),
                           colour = "white", linewidth = 1.2, fill = NA, inherit.aes = FALSE) +
      labs(title = paste0(s_fib, " — NeighComp Cluster ", focus_cluster, " Highlighted"),
           subtitle = paste0("White circle: highlight cell (", highlight_cell_10a, ")")) +
      theme(
        legend.position = "right",
        legend.text = element_text(color = "white", size = 9),
        legend.title = element_blank(),
        legend.background = element_rect(fill = "black", color = NA),
        legend.key = element_rect(fill = "black"),
        plot.background = element_rect(fill = "black", color = NA),
        panel.background = element_rect(fill = "black", color = NA),
        plot.title = element_text(color = "white", hjust = 0.5, face = "bold", size = 12),
        plot.subtitle = element_text(color = "grey70", hjust = 0.5, size = 9)
      ) +
      guides(fill = guide_legend(override.aes = list(size = 4)))
    
    ggsave(file.path(out_dir, "Fig10A_focus_highlight.png"), p10A,
           width = 10, height = 6, dpi = DPI, bg = "black")
    cat("  Saved: Fig10A_focus_highlight.png\n")
    
    # Fig10B: Zoom on highlight cell (same approach as Fig8 zooms - no title)
    ZOOM_HW_10B <- 70  # Half-width for zoom window (same as Fig8)
    p10B <- p10A_list[[1]] +
      ggforce::geom_circle(data = data.frame(x0 = px, y0 = py, r = radius_um),
                           aes(x0 = x0, y0 = y0, r = r),
                           colour = "white", linewidth = 1.5, fill = NA, inherit.aes = FALSE) +
      geom_point(data = data.frame(x = px, y = py),
                 aes(x = x, y = y), color = "white", size = 2, inherit.aes = FALSE) +
      coord_fixed(xlim = c(px - ZOOM_HW_10B, px + ZOOM_HW_10B),
                  ylim = c(py - ZOOM_HW_10B, py + ZOOM_HW_10B)) +
      theme_void() +
      theme(
        legend.position = "none",
        plot.background = element_rect(fill = "black", color = NA),
        panel.background = element_rect(fill = "black", color = NA)
      )
    
    ggsave(file.path(out_dir, "Fig10B_focus_zoom.png"), p10B,
           width = 4, height = 4, dpi = DPI, bg = "black")
    cat("  Saved: Fig10B_focus_zoom.png\n")
    
    # -------------------------------------------------------------------------
    # Fig10C: Zoom with intra-cluster vs extra-cluster edges
    # -------------------------------------------------------------------------
    # Shows C2C edges: forest green for intra-cluster (both cells in Cluster 5),
    # light grey for extra-cluster (both cells outside Cluster 5).
    # -------------------------------------------------------------------------
    cat("--- Figure 10C: Edges Zoom ---\n")
    
    # Load C2C object for edges
    c2c_path_10c <- file.path(
      cfg$paths$intermediate_dir,
      paste0("two_puck_C2C_rad", rad_um, "_raw_", s_ctrl, "_", s_fib, ".rds")
    )
    
    if (file.exists(c2c_path_10c)) {
      c2c_obj_10c <- readRDS(c2c_path_10c)
      
      # Get edges from C2C for fibrosis sample
      fib_edges <- c2c_obj_10c@meta.data[c2c_obj_10c$Sample == s_fib, ]
      fib_edges$sender_bare <- sub("^[^_]+_", "", fib_edges$SenderBarcode)
      fib_edges$receiver_bare <- sub("^[^_]+_", "", fib_edges$ReceiverBarcode)
      
      # Build cell coordinate and cluster lookup
      cell_coords_10c <- data.frame(
        cell_id = centers_10a$cell_id,
        x = centers_10a$x0,
        y = centers_10a$y0,
        stringsAsFactors = FALSE
      )
      
      core_cells_10c <- colnames(core_fib)
      cluster_lookup_10c <- setNames(as.character(matched_clusters_10a), core_cells_10c)
      cell_coords_10c$cluster <- cluster_lookup_10c[cell_coords_10c$cell_id]
      cell_coords_10c$in_focus <- cell_coords_10c$cluster == focus_cluster
      
      # Match edges to coordinates and cluster membership
      fib_edges$sx <- cell_coords_10c$x[match(fib_edges$sender_bare, cell_coords_10c$cell_id)]
      fib_edges$sy <- cell_coords_10c$y[match(fib_edges$sender_bare, cell_coords_10c$cell_id)]
      fib_edges$rx <- cell_coords_10c$x[match(fib_edges$receiver_bare, cell_coords_10c$cell_id)]
      fib_edges$ry <- cell_coords_10c$y[match(fib_edges$receiver_bare, cell_coords_10c$cell_id)]
      fib_edges$sender_in_focus <- cell_coords_10c$in_focus[match(fib_edges$sender_bare, cell_coords_10c$cell_id)]
      fib_edges$receiver_in_focus <- cell_coords_10c$in_focus[match(fib_edges$receiver_bare, cell_coords_10c$cell_id)]
      
      # Remove edges with missing coordinates
      fib_edges <- fib_edges[!is.na(fib_edges$sx) & !is.na(fib_edges$rx), ]
      
      # Classify edges
      fib_edges$edge_type <- dplyr::case_when(
        fib_edges$sender_in_focus & fib_edges$receiver_in_focus ~ "intra",
        !fib_edges$sender_in_focus & !fib_edges$receiver_in_focus ~ "extra",
        TRUE ~ "mixed"
      )
      
      # Define zoom window bounds
      x_min_10c <- px - ZOOM_HW_10B
      x_max_10c <- px + ZOOM_HW_10B
      y_min_10c <- py - ZOOM_HW_10B
      y_max_10c <- py + ZOOM_HW_10B
      
      # Filter edges that cross into zoom window
      in_zoom_10c <- function(sx, sy, rx, ry) {
        s_in <- sx >= x_min_10c & sx <= x_max_10c & sy >= y_min_10c & sy <= y_max_10c
        r_in <- rx >= x_min_10c & rx <= x_max_10c & ry >= y_min_10c & ry <= y_max_10c
        x_overlap <- !(pmax(sx, rx) < x_min_10c | pmin(sx, rx) > x_max_10c)
        y_overlap <- !(pmax(sy, ry) < y_min_10c | pmin(sy, ry) > y_max_10c)
        s_in | r_in | (x_overlap & y_overlap)
      }
      
      fib_edges$in_zoom <- in_zoom_10c(fib_edges$sx, fib_edges$sy, fib_edges$rx, fib_edges$ry)
      zoom_edges_10c <- fib_edges[fib_edges$in_zoom & fib_edges$edge_type %in% c("intra", "extra"), ]
      
      cat("  Edges in zoom: intra =", sum(zoom_edges_10c$edge_type == "intra"),
          ", extra =", sum(zoom_edges_10c$edge_type == "extra"), "\n")
      
      # Edge colors
      edge_colors_10c <- c("intra" = "forestgreen", "extra" = "grey70")
      
      # Create Fig10C
      p10C <- p10A_list[[1]] +
        # Extra edges first (behind)
        geom_segment(data = zoom_edges_10c[zoom_edges_10c$edge_type == "extra", ],
                     aes(x = sx, y = sy, xend = rx, yend = ry),
                     color = edge_colors_10c["extra"], linewidth = 0.3, alpha = 0.5, inherit.aes = FALSE) +
        # Intra edges on top
        geom_segment(data = zoom_edges_10c[zoom_edges_10c$edge_type == "intra", ],
                     aes(x = sx, y = sy, xend = rx, yend = ry),
                     color = edge_colors_10c["intra"], linewidth = 0.4, alpha = 0.7, inherit.aes = FALSE) +
        # Circle and point
        ggforce::geom_circle(data = data.frame(x0 = px, y0 = py, r = radius_um),
                             aes(x0 = x0, y0 = y0, r = r),
                             colour = "white", linewidth = 1.5, fill = NA, inherit.aes = FALSE) +
        geom_point(data = data.frame(x = px, y = py),
                   aes(x = x, y = y), color = "white", size = 2, inherit.aes = FALSE) +
        coord_fixed(xlim = c(x_min_10c, x_max_10c), ylim = c(y_min_10c, y_max_10c)) +
        theme_void() +
        theme(
          legend.position = "none",
          plot.background = element_rect(fill = "black", color = NA),
          panel.background = element_rect(fill = "black", color = NA)
        )
      
      ggsave(file.path(out_dir, "Fig10C_edges_zoom.png"), p10C,
             width = 4, height = 4, dpi = DPI, bg = "black")
      cat("  Saved: Fig10C_edges_zoom.png\n")
      
      rm(c2c_obj_10c)
    } else {
      cat("  Skipping Fig10C: C2C object not found.\n")
    }
    
    rm(node_obj_10a)
  } else {
    cat("  Skipping: node object not found.\n")
  }
} else {
  cat("  Skipping: plotting cores not available.\n")
}

# =============================================================================
# FIGURE 11: Differential Communication
# =============================================================================
# Fig11: Volcano plot of differential LR
# =============================================================================

cat("--- Figure 11: Volcano Plot ---\n")

if (!is.null(perm_results)) {
  # Configuration
  FDR_THR <- cfg$diffcomm$fdr_threshold
  N_PERM <- cfg$diffcomm$n_permutations
  TOP_N <- cfg$diffcomm$top_n_lrs
  focus_cluster <- paste(cfg$diffcomm$fibrotic_neighborhood_clusters, collapse = ", ")
  
  # Compute -log10(FDR)
  perm_results$neglog10_fdr <- -log10(pmax(perm_results$FDR_perm, 1e-300))
  
  # Dynamic effect size threshold: ~1 SD of observed effect sizes
  # This represents "practical significance" — effects large enough to matter
  EFFECT_THR <- round(sd(perm_results$delta_mean_obs, na.rm = TRUE), 2)
  cat("  Effect size threshold (1 SD):", EFFECT_THR, "\n")
  
  # Y-axis cap based on actual data
  Y_CAP <- max(2.5, ceiling(max(perm_results$neglog10_fdr) * 1.2))
  
  # Classify points: significant AND effect size threshold
  perm_results$class <- "Not Sig"
  perm_results$class[perm_results$FDR_perm < FDR_THR & 
                       perm_results$delta_mean_obs > EFFECT_THR] <- "Up"
  perm_results$class[perm_results$FDR_perm < FDR_THR & 
                       perm_results$delta_mean_obs < -EFFECT_THR] <- "Down"
  perm_results$class <- factor(perm_results$class, levels = c("Down", "Not Sig", "Up"))
  
  sig_up <- sum(perm_results$class == "Up")
  sig_dn <- sum(perm_results$class == "Down")
  cat("  Significant (FDR <", FDR_THR, ", |effect| >", EFFECT_THR, "):", 
      sig_up, "up,", sig_dn, "down\n")
  
  # Labels for top hits
  lab_up <- perm_results[perm_results$class == "Up", ]
  lab_dn <- perm_results[perm_results$class == "Down", ]
  lab_up <- lab_up[order(-abs(lab_up$delta_mean_obs)), ]
  lab_dn <- lab_dn[order(lab_dn$delta_mean_obs), ]
  lab_df <- rbind(head(lab_up, TOP_N), head(lab_dn, TOP_N))
  
  # Caption with actual calculation steps (not interpretive)
  caption_text <- paste0(
    "Y-axis calculation: (1) Shuffle cluster labels ", N_PERM, 
    "\u00d7, recompute \u0394 each time. ",
    "(2) p = (1 + count where |shuffled \u0394| \u2265 |observed \u0394|) / ", (N_PERM + 1), ". ",
    "(3) FDR = Benjamini-Hochberg corrected p."
  )
  
  # Build volcano plot
  p_volcano <- ggplot(perm_results, aes(x = delta_mean_obs, y = neglog10_fdr)) +
    # Shaded significance regions (FDR threshold + effect size threshold)
    annotate("rect", 
             xmin = EFFECT_THR, xmax = Inf, ymin = -log10(FDR_THR), ymax = Inf,
             fill = "#DC2626", alpha = 0.08) +
    annotate("rect", 
             xmin = -Inf, xmax = -EFFECT_THR, ymin = -log10(FDR_THR), ymax = Inf,
             fill = "#2563EB", alpha = 0.08) +
    # FDR threshold line (horizontal)
    geom_hline(yintercept = -log10(FDR_THR), linetype = "dashed", 
               linewidth = 0.5, color = "#B91C1C") +
    # Effect size threshold lines (vertical)
    geom_vline(xintercept = c(-EFFECT_THR, EFFECT_THR), linetype = "dashed",
               linewidth = 0.4, color = "grey50") +
    # Zero line (vertical)
    geom_vline(xintercept = 0, linetype = "solid", linewidth = 0.3, color = "grey50") +
    # Points - solid, no transparency
    geom_point(aes(color = class, size = abs(delta_mean_obs)), 
               alpha = 1, stroke = 0, shape = 16) +
    scale_color_manual(values = c("Down" = "#2563EB", "Not Sig" = "grey50", "Up" = "#DC2626")) +
    scale_size_continuous(range = c(2, 6), guide = "none") +
    # Labels for significant LRs
    geom_text_repel(
      data = lab_df, aes(label = LR),
      size = 3, max.overlaps = 20, segment.size = 0.3, 
      fontface = "bold", color = "grey20"
    ) +
    scale_y_continuous(limits = c(0, Y_CAP), expand = expansion(mult = c(0, 0.05))) +
    scale_x_continuous(expand = expansion(mult = 0.1)) +
    labs(
      title = paste0("Differential LR Communication: NeighComp Cluster ", focus_cluster, " vs Other Clusters"),
      subtitle = paste0("Permutation test (n=", N_PERM, ") | FDR < ", FDR_THR, 
                        ", |Δ effect| > ", EFFECT_THR, " (~1 SD) | ", 
                        sig_up, " up, ", sig_dn, " down"),
      x = paste0("Mean LR Score in Cluster ", focus_cluster, " cell-cell edges\n− Mean LR Score in other cell-cell edges"),
      y = expression(-log[10]~"(FDR)"),
      caption = caption_text
    ) +
    theme_classic(base_size = 12) +
    theme(
      legend.title = element_blank(),
      legend.position = "right",
      plot.title = element_text(face = "bold", size = 13),
      plot.subtitle = element_text(size = 10, color = "grey40"),
      plot.caption = element_text(size = 7.5, color = "grey50", hjust = 0),
      plot.margin = margin(10, 15, 10, 10),
      axis.title = element_text(size = 10),
      panel.grid.major = element_line(color = "grey90", linewidth = 0.2)
    )
  
  ggsave(file.path(out_dir, "Fig11_volcano_diffcomm.png"), p_volcano,
         width = 10, height = 6.5, dpi = DPI, bg = "white")
  cat("  Saved: Fig11_volcano_diffcomm.png\n")
} else {
  cat("  Skipping: permutation results not found.\n")
}

# =============================================================================
# FIGURE 12: Tissue-Wide LR Wiring (Top 5 Differential LRs)
# =============================================================================
# Fig12A: VIM—CD44 wiring (tissue + highlight)
# Fig12A_zoom: VIM—CD44 wiring zoom
# Fig12B: FN1—ITGB1 wiring (tissue + highlight)
# Fig12B_zoom: FN1—ITGB1 wiring zoom
# Fig12C: FN1—CD44 wiring (tissue + highlight)
# Fig12C_zoom: FN1—CD44 wiring zoom
# Fig12D: COL1A2—ITGB1 wiring (tissue + highlight)
# Fig12D_zoom: COL1A2—ITGB1 wiring zoom
# Fig12E: COL1A2—CD44 wiring (tissue + highlight)
# Fig12E_zoom: COL1A2—CD44 wiring zoom
# =============================================================================

cat("--- Figure 12: Tissue-Wide LR Wiring ---\n")

DPI_FIG12 <- 1200  # High DPI for fine edge details

if (have_plotting_cores && !is.null(c2c_obj)) {
  # Build centroid lookup with X/Y swapped to match ImageDimPlot orientation
  cen_12 <- core_fib[[fov_name]]@boundaries[["centroids"]]
  
  centroid_df_12 <- data.frame(
    cell_id = cen_12@cells,
    x = cen_12@coords[, 2],  # Y becomes X (to match ImageDimPlot)
    y = cen_12@coords[, 1],  # X becomes Y
    stringsAsFactors = FALSE
  )
  
  # Get highlight cell coordinates (after swap to match ImageDimPlot orientation)
  highlight_cell_12 <- cfg$figure_cells$fibrosis_highlight
  hl_coords_12 <- centroid_df_12[centroid_df_12$cell_id == highlight_cell_12, ]
  px_12 <- hl_coords_12$x
  py_12 <- hl_coords_12$y
  ZOOM_HW_12 <- 70  # Same zoom half-width as other figures
  
  # Get LR score matrix
  assay_name_12 <- paste0("C2C_rad", rad_um, "_raw")
  lr_mat_12 <- GetAssayData(c2c_obj, assay = assay_name_12, layer = "data")
  
  # Get fibrosis edges and their coordinates
  fib_meta_12 <- c2c_obj@meta.data[c2c_obj$Sample == s_fib, ]
  fib_meta_12$edge_id <- rownames(fib_meta_12)
  fib_meta_12$sender_bare <- sub("^[^_]+_", "", fib_meta_12$SenderBarcode)
  fib_meta_12$receiver_bare <- sub("^[^_]+_", "", fib_meta_12$ReceiverBarcode)
  
  # Match coordinates
  fib_meta_12$sx <- centroid_df_12$x[match(fib_meta_12$sender_bare, centroid_df_12$cell_id)]
  fib_meta_12$sy <- centroid_df_12$y[match(fib_meta_12$sender_bare, centroid_df_12$cell_id)]
  fib_meta_12$rx <- centroid_df_12$x[match(fib_meta_12$receiver_bare, centroid_df_12$cell_id)]
  fib_meta_12$ry <- centroid_df_12$y[match(fib_meta_12$receiver_bare, centroid_df_12$cell_id)]
  
  # Filter to edges with valid coordinates
  fib_edges_12 <- fib_meta_12[!is.na(fib_meta_12$sx) & !is.na(fib_meta_12$rx), ]
  
  # Create unique edge key (order-independent to avoid A-B and B-A duplicates)
  fib_edges_12$edge_key <- paste0(
    pmin(fib_edges_12$sender_bare, fib_edges_12$receiver_bare), "_",
    pmax(fib_edges_12$sender_bare, fib_edges_12$receiver_bare)
  )
  
  # Get unique edges (first occurrence of each cell pair)
  unique_edges_12 <- fib_edges_12[!duplicated(fib_edges_12$edge_key), ]
  cat("  Unique cell-cell pairs:", nrow(unique_edges_12), "\n")
  
  # Top 5 LRs from volcano (hardcoded from differential communication results)
  top5_lrs <- c("VIM—CD44", "FN1—ITGB1", "FN1—CD44", "COL1A2—ITGB1", "COL1A2—CD44")
  
  # Helper function to check if edge crosses into zoom window
  in_zoom_12 <- function(sx, sy, rx, ry) {
    x_min <- px_12 - ZOOM_HW_12
    x_max <- px_12 + ZOOM_HW_12
    y_min <- py_12 - ZOOM_HW_12
    y_max <- py_12 + ZOOM_HW_12
    s_in <- sx >= x_min & sx <= x_max & sy >= y_min & sy <= y_max
    r_in <- rx >= x_min & rx <= x_max & ry >= y_min & ry <= y_max
    x_overlap <- !(pmax(sx, rx) < x_min | pmin(sx, rx) > x_max)
    y_overlap <- !(pmax(sy, ry) < y_min | pmin(sy, ry) > y_max)
    s_in | r_in | (x_overlap & y_overlap)
  }
  
  # Plot each LR
  for (i in seq_along(top5_lrs)) {
    lr <- top5_lrs[i]
    cat("  Plotting", LETTERS[i], ":", lr, "\n")
    
    # Get scores for this LR
    lr_scores <- lr_mat_12[lr, unique_edges_12$edge_id]
    unique_edges_12$score <- as.numeric(lr_scores)
    
    # Base edges (score = 0) - grey background
    base_edges <- unique_edges_12[unique_edges_12$score == 0, ]
    
    # Active edges (score > 0), sorted by score ascending (high scores plot last = on top)
    active_edges <- unique_edges_12[unique_edges_12$score > 0, ]
    active_edges <- active_edges[order(active_edges$score), ]
    
    # Cap scores at 99th percentile for visualization
    score_cap <- quantile(active_edges$score, 0.99, na.rm = TRUE)
    active_edges$score_capped <- pmin(active_edges$score, score_cap)
    
    cat("    Base:", nrow(base_edges), "| Active:", nrow(active_edges), "\n")
    
    lr_clean <- gsub("—", "_", lr)
    
    # ----- Full Tissue Plot with Highlight -----
    p12_tissue <- ggplot() +
      geom_segment(data = base_edges,
                   aes(x = sx, y = sy, xend = rx, yend = ry),
                   color = "grey30", linewidth = 0.08, alpha = 0.3) +
      geom_segment(data = active_edges,
                   aes(x = sx, y = sy, xend = rx, yend = ry, color = score_capped),
                   linewidth = 0.2, alpha = 0.8) +
      ggforce::geom_circle(data = data.frame(x0 = px_12, y0 = py_12, r = radius_um),
                           aes(x0 = x0, y0 = y0, r = r),
                           colour = "white", linewidth = 1.2, fill = NA, inherit.aes = FALSE) +
      scale_color_gradient(low = "blue", high = "red", name = "LR Score") +
      coord_fixed() +
      labs(title = lr,
           subtitle = paste0(nrow(active_edges), " edges with score > 0")) +
      theme_void() +
      theme(
        plot.background = element_rect(fill = "black", color = NA),
        panel.background = element_rect(fill = "black", color = NA),
        plot.title = element_text(color = "white", hjust = 0.5, size = 14, face = "bold"),
        plot.subtitle = element_text(color = "grey70", hjust = 0.5, size = 10),
        legend.position = "right",
        legend.background = element_rect(fill = "black", color = NA),
        legend.text = element_text(color = "white", size = 8),
        legend.title = element_text(color = "white", size = 9),
        legend.key.height = unit(0.8, "cm")
      )
    
    fname_tissue <- paste0("Fig12", LETTERS[i], "_wiring_", lr_clean, ".png")
    ggsave(file.path(out_dir, fname_tissue), p12_tissue, width = 10, height = 8, dpi = DPI_FIG12, bg = "black")
    cat("    Saved:", fname_tissue, "\n")
    
    # ----- Zoom Plot -----
    base_zoom <- base_edges[in_zoom_12(base_edges$sx, base_edges$sy, base_edges$rx, base_edges$ry), ]
    active_zoom <- active_edges[in_zoom_12(active_edges$sx, active_edges$sy, active_edges$rx, active_edges$ry), ]
    
    p12_zoom <- ggplot() +
      geom_segment(data = base_zoom,
                   aes(x = sx, y = sy, xend = rx, yend = ry),
                   color = "grey30", linewidth = 0.3, alpha = 0.4) +
      geom_segment(data = active_zoom,
                   aes(x = sx, y = sy, xend = rx, yend = ry, color = score_capped),
                   linewidth = 0.6, alpha = 0.9) +
      ggforce::geom_circle(data = data.frame(x0 = px_12, y0 = py_12, r = radius_um),
                           aes(x0 = x0, y0 = y0, r = r),
                           colour = "white", linewidth = 1.5, fill = NA, inherit.aes = FALSE) +
      geom_point(data = data.frame(x = px_12, y = py_12),
                 aes(x = x, y = y), color = "white", size = 2, inherit.aes = FALSE) +
      scale_color_gradient(low = "blue", high = "red", name = "LR Score") +
      coord_fixed(xlim = c(px_12 - ZOOM_HW_12, px_12 + ZOOM_HW_12),
                  ylim = c(py_12 - ZOOM_HW_12, py_12 + ZOOM_HW_12)) +
      theme_void() +
      theme(
        plot.background = element_rect(fill = "black", color = NA),
        panel.background = element_rect(fill = "black", color = NA),
        legend.position = "none"
      )
    
    fname_zoom <- paste0("Fig12", LETTERS[i], "_wiring_", lr_clean, "_zoom.png")
    ggsave(file.path(out_dir, fname_zoom), p12_zoom, width = 4, height = 4, dpi = DPI_FIG12, bg = "black")
    cat("    Saved:", fname_zoom, "\n")
  }
} else {
  cat("  Skipping: plotting cores or C2C object not available.\n")
}

# =============================================================================
# SUMMARY
# =============================================================================

script_end <- Sys.time()
total_time <- round(as.numeric(difftime(script_end, script_start, units = "mins")), 1)

cat("\n")
cat("╔════════════════════════════════════════════════════════════════╗\n")
cat("║           Script 07 Complete: Publication Figures             ║\n")
cat("╠════════════════════════════════════════════════════════════════╣\n")
cat("║ Runtime:", sprintf("%-54s", paste0(total_time, " minutes")), "║\n")
cat("║                                                                ║\n")
cat("║ Output directory:", sprintf("%-44s", out_dir), "║\n")
cat("║                                                                ║\n")
cat("║ Generated figures:                                             ║\n")

fig_files <- list.files(out_dir, pattern = "\\.png$")
for (f in fig_files) {
  cat("║   •", sprintf("%-56s", f), "║\n")
}

cat("╚════════════════════════════════════════════════════════════════╝\n")

