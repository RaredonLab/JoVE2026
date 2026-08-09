#!/usr/bin/env Rscript
# =============================================================================
# 06_differential_communication.R
# =============================================================================
# Cell-label permutation test for differential ligand-receptor communication.
#
# WHAT THIS SCRIPT DOES:
#   1. Identifies focus cells (based on NeighComp cluster, e.g., cluster 5)
#   2. Defines edge sets:
#        - Intra-cluster edges: sender AND receiver both in focus cluster
#        - Extra-cluster edges: sender AND receiver both NOT in focus cluster
#        - Mixed edges: excluded (would confound the comparison)
#   3. Computes observed effect sizes (delta mean LR scores) for each LR pair
#   4. Runs cell-label permutation test to generate null distribution
#   5. Computes empirical p-values and BH FDR correction
#   6. Selects top differentially-enriched LR mechanisms
#
# WHY PERMUTATION? (Statistical Rationale)
#   Cell-cell edges are not independent — cells share neighbors, creating
#   correlation structure. A simple t-test or Wilcoxon test would inflate 
#   false positives by treating correlated observations as independent.
#
#   The permutation test addresses this by shuffling cell labels (focus vs 
#   non-focus) while preserving:
#     - The spatial graph structure (who is connected to whom)
#     - The LR expression values on each edge
#     - The number of focus vs non-focus cells
#
#   This gives us a proper null distribution that respects edge dependence.
#
# WHAT WE LEARN:
#   The NeighComp clustering was based on neighbor cell type composition.
#   This test asks: do those compositionally-defined neighborhoods have 
#   distinct MOLECULAR communication signatures (LR scores)?
#   
#   These are different feature spaces (cell type composition vs LR expression),
#   so the question is meaningful and non-circular. The result tells us WHICH
#   specific LR mechanisms characterize communication within the focus cluster.
#
# OUTPUTS:
#   - results/diffcomm/effect_sizes_observed.csv
#   - results/diffcomm/permutation_results.csv
#   - results/diffcomm/top_selected_LRs.csv
#   - results/diffcomm/edge_class_counts.csv
#
# FIGURES:
#   Figure generation is handled by 07_figures.R (Fig11 volcano plot)
#
# USAGE:
#   Rscript 06_differential_communication.R
# =============================================================================

cat("=== Script 06: Differential Communication (Permutation Test) ===\n")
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
})

cat("Loaded packages.\n")

# -----------------------------------------------------------------------------
# STEP 3: Create output directory
# -----------------------------------------------------------------------------

out_results <- file.path(cfg$paths$results_dir, "diffcomm")
ensure_dir(out_results)

# -----------------------------------------------------------------------------
# STEP 4: Load input data
# -----------------------------------------------------------------------------

rad_path <- file.path(cfg$paths$intermediate_dir, "radius_choice.rds")
if (!file.exists(rad_path)) {
  stop("Missing: ", rad_path, "\nRun Script 02 first.")
}

radius_choice <- readRDS(rad_path)
rad_um <- radius_choice$radius_final_um

s_ctrl <- cfg$samples$control
s_fib  <- cfg$samples$fibrosis

# Load clustered node object (from Script 05)
node_path <- file.path(
  cfg$paths$intermediate_dir,
  paste0("two_puck_node_assays_rad", rad_um, "_clustered_", s_ctrl, "_", s_fib, ".rds")
)
if (!file.exists(node_path)) {
  stop("Missing: ", node_path, "\nRun Script 05 first.")
}

# Load C2C edge object (from Script 03)
c2c_path <- file.path(
  cfg$paths$intermediate_dir,
  paste0("two_puck_C2C_rad", rad_um, "_raw_", s_ctrl, "_", s_fib, ".rds")
)
if (!file.exists(c2c_path)) {
  stop("Missing: ", c2c_path, "\nRun Script 03 first.")
}

cat("Loading node object:", node_path, "\n")
node_obj <- readRDS(node_path)

cat("Loading C2C edge object:", c2c_path, "\n")
c2c_obj <- readRDS(c2c_path)

cat("  Node cells:", ncol(node_obj), "\n")
cat("  C2C edges:", ncol(c2c_obj), "\n\n")

# -----------------------------------------------------------------------------
# STEP 5: Validate barcode alignment
# -----------------------------------------------------------------------------

cat("=== Barcode Alignment Check ===\n")

sender_overlap <- sum(c2c_obj$SenderBarcode %in% rownames(node_obj@meta.data))
receiver_overlap <- sum(c2c_obj$ReceiverBarcode %in% rownames(node_obj@meta.data))

cat("Sender overlap:", sender_overlap, "/", ncol(c2c_obj), 
    "(", round(100 * sender_overlap / ncol(c2c_obj), 2), "%)\n")
cat("Receiver overlap:", receiver_overlap, "/", ncol(c2c_obj),
    "(", round(100 * receiver_overlap / ncol(c2c_obj), 2), "%)\n")

if (sender_overlap < ncol(c2c_obj) * 0.95 || receiver_overlap < ncol(c2c_obj) * 0.95) {
  warning("Barcode mismatch between node and C2C objects!")
}
cat("\n")

# -----------------------------------------------------------------------------
# STEP 6: Define Focus vs Non-Focus cells
# -----------------------------------------------------------------------------

cat("=== Defining Focus vs Non-Focus Cells ===\n")

# Get configuration
focus_clusters <- as.character(cfg$diffcomm$fibrotic_neighborhood_clusters)
sample_col <- cfg$meta$sample_col

# Find the NeighComp cluster column
cluster_col <- "NeighComp_clusters"
if (!cluster_col %in% colnames(node_obj@meta.data)) {
  hits <- grep("^NeighComp.*_clusters$", colnames(node_obj@meta.data), value = TRUE)
  if (length(hits) == 0) stop("Could not find NeighComp cluster column.")
  cluster_col <- hits[1]
}

cat("Using cluster column:", cluster_col, "\n")
cat("Focus clusters:", paste(focus_clusters, collapse = ", "), "\n")

# Get all cells from fibrosis sample
fib_sample_cells <- rownames(node_obj@meta.data)[node_obj@meta.data[[sample_col]] == s_fib]
cat("Total cells in", s_fib, ":", length(fib_sample_cells), "\n")

# Show NeighComp cluster distribution in fibrosis sample
cat("\nNeighComp cluster distribution in", s_fib, ":\n")
fib_clusters <- table(node_obj@meta.data[fib_sample_cells, cluster_col])
print(fib_clusters)

# Define focus and non-focus cells
focus_cells <- rownames(node_obj@meta.data)[
  node_obj@meta.data[[sample_col]] == s_fib &
  as.character(node_obj@meta.data[[cluster_col]]) %in% focus_clusters
]
nonfocus_cells <- setdiff(fib_sample_cells, focus_cells)

cat("\nFocus cells (clusters ", paste(focus_clusters, collapse = ","), "):", 
    length(focus_cells), "\n")
cat("Non-focus cells:", length(nonfocus_cells), "\n")

if (length(focus_cells) < 50) {
  warning("Focus cell count is small (<50). Results may be unstable.")
}

# -----------------------------------------------------------------------------
# STEP 7: Define edge sets
# -----------------------------------------------------------------------------

cat("\n=== Defining Edge Sets ===\n")

# Get edges within fibrosis sample only
sample_edge_col <- "Sample"
if (!sample_edge_col %in% colnames(c2c_obj@meta.data)) {
  sample_edge_col <- "sample"
}

fib_edges_idx <- which(c2c_obj@meta.data[[sample_edge_col]] == s_fib)
cat("Total edges in", s_fib, ":", length(fib_edges_idx), "\n")

# Get sender/receiver barcodes for fibrosis edges
sender_bc <- c2c_obj$SenderBarcode[fib_edges_idx]
receiver_bc <- c2c_obj$ReceiverBarcode[fib_edges_idx]

# Classify edges
sender_in_focus <- sender_bc %in% focus_cells
receiver_in_focus <- receiver_bc %in% focus_cells
sender_in_nonfocus <- sender_bc %in% nonfocus_cells
receiver_in_nonfocus <- receiver_bc %in% nonfocus_cells

# E_fib: both endpoints in focus
E_fib_mask <- sender_in_focus & receiver_in_focus
E_fib_idx <- fib_edges_idx[E_fib_mask]
cat("E_fib (focus-focus edges):", length(E_fib_idx), "\n")

# E_out: both endpoints in non-focus
E_out_mask <- sender_in_nonfocus & receiver_in_nonfocus
E_out_idx <- fib_edges_idx[E_out_mask]
cat("E_out (nonfocus-nonfocus edges):", length(E_out_idx), "\n")

# Mixed edges (excluded from analysis)
n_mixed <- length(fib_edges_idx) - length(E_fib_idx) - length(E_out_idx)
cat("Mixed edges (excluded):", n_mixed, "\n")

# Save edge counts
edge_counts <- data.frame(
  class = c("FocusFocus", "NonFocusNonFocus", "Mixed"),
  n_edges = c(length(E_fib_idx), length(E_out_idx), n_mixed),
  stringsAsFactors = FALSE
)
write.csv(edge_counts, file.path(out_results, "edge_class_counts.csv"), row.names = FALSE)

if (length(E_fib_idx) < 100 || length(E_out_idx) < 100) {
  warning("Very few edges in one group. Consider broadening focus cluster definition.")
}

# -----------------------------------------------------------------------------
# STEP 8: Compute observed effect sizes
# -----------------------------------------------------------------------------

cat("\n=== Computing Observed Effect Sizes ===\n")

# Extract LR matrix (sparse)
lr_mat <- get_assay_data_compat(c2c_obj, assay = DefaultAssay(c2c_obj), slot_or_layer = "counts")
lr_features <- rownames(lr_mat)
cat("LR features:", length(lr_features), "\n")

# Initialize results
results_obs <- data.frame(
  LR = lr_features,
  mean_fib = NA_real_,
  mean_out = NA_real_,
  delta_mean = NA_real_,
  frac_nonzero_fib = NA_real_,
  frac_nonzero_out = NA_real_,
  delta_nonzero = NA_real_,
  stringsAsFactors = FALSE
)

cat("Computing effect sizes...\n")
pb_step <- max(1, length(lr_features) %/% 10)

for (i in seq_along(lr_features)) {
  lr <- lr_features[i]
  
  v_fib <- as.numeric(lr_mat[lr, E_fib_idx])
  v_out <- as.numeric(lr_mat[lr, E_out_idx])
  
  results_obs$mean_fib[i] <- mean(v_fib)
  results_obs$mean_out[i] <- mean(v_out)
  results_obs$delta_mean[i] <- results_obs$mean_fib[i] - results_obs$mean_out[i]
  results_obs$frac_nonzero_fib[i] <- mean(v_fib > 0)
  results_obs$frac_nonzero_out[i] <- mean(v_out > 0)
  results_obs$delta_nonzero[i] <- results_obs$frac_nonzero_fib[i] - results_obs$frac_nonzero_out[i]
  
  if (i %% pb_step == 0) cat("  ", i, "/", length(lr_features), "\n")
}

write.csv(results_obs, file.path(out_results, "effect_sizes_observed.csv"), row.names = FALSE)
cat("Saved: effect_sizes_observed.csv\n")

# Preview
cat("\nTop 5 by delta_mean (focus-enriched):\n")
top_up <- results_obs[order(-results_obs$delta_mean), ][1:5, 
  c("LR", "delta_mean", "frac_nonzero_fib", "frac_nonzero_out")]
print(top_up, row.names = FALSE)

cat("\nTop 5 by -delta_mean (nonfocus-enriched):\n")
top_dn <- results_obs[order(results_obs$delta_mean), ][1:5, 
  c("LR", "delta_mean", "frac_nonzero_fib", "frac_nonzero_out")]
print(top_dn, row.names = FALSE)

# -----------------------------------------------------------------------------
# STEP 9: Cell-label permutation test
# -----------------------------------------------------------------------------

cat("\n=== Cell-Label Permutation Test ===\n")

NPERM <- cfg$diffcomm$n_permutations
cat("Permutations:", NPERM, "\n\n")

# Pre-allocate null distribution matrix
null_delta <- matrix(NA_real_, nrow = length(lr_features), ncol = NPERM)
rownames(null_delta) <- lr_features

cat("Running permutation test...\n")
pb_step_perm <- max(1, NPERM %/% 10)
valid_perms <- 0
min_edges_per_perm <- 50

for (b in seq_len(NPERM)) {
  if (b %% pb_step_perm == 0) cat("  Permutation", b, "/", NPERM, "\n")
  
  # Shuffle focus/nonfocus labels among fibrosis sample cells
  n_focus <- length(focus_cells)
  perm_idx <- sample(length(fib_sample_cells), n_focus, replace = FALSE)
  perm_focus <- fib_sample_cells[perm_idx]
  perm_nonfocus <- fib_sample_cells[-perm_idx]
  
  # Rebuild edge sets under permutation
  sender_in_focus_perm <- sender_bc %in% perm_focus
  receiver_in_focus_perm <- receiver_bc %in% perm_focus
  sender_in_nonfocus_perm <- sender_bc %in% perm_nonfocus
  receiver_in_nonfocus_perm <- receiver_bc %in% perm_nonfocus
  
  E_fib_perm <- fib_edges_idx[sender_in_focus_perm & receiver_in_focus_perm]
  E_out_perm <- fib_edges_idx[sender_in_nonfocus_perm & receiver_in_nonfocus_perm]
  
  # Skip if too few edges
  if (length(E_fib_perm) < min_edges_per_perm || length(E_out_perm) < min_edges_per_perm) {
    null_delta[, b] <- NA
    next
  }
  
  valid_perms <- valid_perms + 1
  
  # Compute delta_mean for each LR
  for (i in seq_along(lr_features)) {
    lr <- lr_features[i]
    v_fib_perm <- as.numeric(lr_mat[lr, E_fib_perm])
    v_out_perm <- as.numeric(lr_mat[lr, E_out_perm])
    null_delta[i, b] <- mean(v_fib_perm) - mean(v_out_perm)
  }
}

cat("\nValid permutations:", valid_perms, "/", NPERM, "\n")

# Compute empirical p-values (two-sided)
obs_delta <- results_obs$delta_mean
p_values <- numeric(length(lr_features))

for (i in seq_along(lr_features)) {
  null_vec <- null_delta[i, !is.na(null_delta[i, ])]
  n_valid <- length(null_vec)
  
  # Two-sided: count how many |null| >= |obs|
  n_extreme <- sum(abs(null_vec) >= abs(obs_delta[i]))
  p_values[i] <- (1 + n_extreme) / (1 + n_valid)
}

# BH FDR correction
fdr_perm <- p.adjust(p_values, method = "BH")

# Build results table
perm_results <- data.frame(
  LR = lr_features,
  delta_mean_obs = obs_delta,
  mean_fib = results_obs$mean_fib,
  mean_out = results_obs$mean_out,
  frac_nonzero_fib = results_obs$frac_nonzero_fib,
  frac_nonzero_out = results_obs$frac_nonzero_out,
  delta_nonzero = results_obs$delta_nonzero,
  pval_perm = p_values,
  FDR_perm = fdr_perm,
  stringsAsFactors = FALSE
)

# Parse ligand/receptor from LR name
delim <- if (any(grepl("—", perm_results$LR, fixed = TRUE))) "—" else "-"
parts <- strsplit(perm_results$LR, split = delim, fixed = TRUE)
perm_results$ligand <- vapply(parts, function(x) if (length(x) >= 1) x[1] else NA_character_, character(1))
perm_results$receptor <- vapply(parts, function(x) if (length(x) >= 2) x[2] else NA_character_, character(1))

write.csv(perm_results, file.path(out_results, "permutation_results.csv"), row.names = FALSE)
cat("Saved: permutation_results.csv\n")

# Summary
FDR_THRESHOLD <- cfg$diffcomm$fdr_threshold
sig_up <- sum(perm_results$FDR_perm < FDR_THRESHOLD & perm_results$delta_mean_obs > 0, na.rm = TRUE)
sig_dn <- sum(perm_results$FDR_perm < FDR_THRESHOLD & perm_results$delta_mean_obs < 0, na.rm = TRUE)

cat("\n=== Permutation Test Summary ===\n")
cat("Valid permutations:", valid_perms, "/", NPERM, "\n")
cat("Significant (FDR <", FDR_THRESHOLD, "):", sig_up, "up,", sig_dn, "down\n")

# -----------------------------------------------------------------------------
# STEP 10: Select top LRs
# -----------------------------------------------------------------------------

cat("\n=== Selecting Top LRs ===\n")

PREVALENCE_GUARD <- cfg$diffcomm$prevalence_guard
TOP_N <- cfg$diffcomm$top_n_lrs

# Filter significant with prevalence guardrail
sig_results <- perm_results[perm_results$FDR_perm < FDR_THRESHOLD, ]
sig_results$max_prevalence <- pmax(sig_results$frac_nonzero_fib, sig_results$frac_nonzero_out)
sig_results <- sig_results[sig_results$max_prevalence >= PREVALENCE_GUARD, ]

cat("Significant LRs passing prevalence guardrail (>=", PREVALENCE_GUARD, "):", nrow(sig_results), "\n")

# Top Up (enriched in intra-cluster edges)
top_up_final <- sig_results[sig_results$delta_mean_obs > 0, ]
top_up_final <- top_up_final[order(-top_up_final$delta_mean_obs), ]
top_up_final <- head(top_up_final, TOP_N)

# Top Down (enriched in extra-cluster edges)
top_dn_final <- sig_results[sig_results$delta_mean_obs < 0, ]
top_dn_final <- top_dn_final[order(top_dn_final$delta_mean_obs), ]
top_dn_final <- head(top_dn_final, TOP_N)

# Combine
top_selected <- rbind(top_up_final, top_dn_final)
top_selected$direction <- ifelse(top_selected$delta_mean_obs > 0, "Up", "Down")

cat("\nSelected LRs for downstream visualization:\n")
print(top_selected[, c("LR", "delta_mean_obs", "FDR_perm", "frac_nonzero_fib", 
                        "frac_nonzero_out", "direction")], row.names = FALSE)

write.csv(top_selected, file.path(out_results, "top_selected_LRs.csv"), row.names = FALSE)
cat("\nSaved: top_selected_LRs.csv\n")

# -----------------------------------------------------------------------------
# STEP 11: Summary
# -----------------------------------------------------------------------------

script_end <- Sys.time()
total_time <- round(as.numeric(difftime(script_end, script_start, units = "mins")), 1)

focus_cluster <- paste(cfg$diffcomm$fibrotic_neighborhood_clusters, collapse = ", ")

cat("\n")
cat("╔════════════════════════════════════════════════════════════════╗\n")
cat("║           Script 06 Complete: Differential Communication      ║\n")
cat("╠════════════════════════════════════════════════════════════════╣\n")
cat("║ Runtime:", sprintf("%-54s", paste0(total_time, " minutes")), "║\n")
cat("║                                                                ║\n")
cat("║ Focus cluster(s):", sprintf("%-44s", focus_cluster), "║\n")
cat("║   Intra-cluster edges (both cells in focus):", sprintf("%-17s", length(E_fib_idx)), "║\n")
cat("║   Extra-cluster edges (both cells outside):", sprintf("%-18s", length(E_out_idx)), "║\n")
cat("║                                                                ║\n")
cat("║ Results saved to results/diffcomm/:                           ║\n")
cat("║   • effect_sizes_observed.csv                                  ║\n")
cat("║   • permutation_results.csv                                    ║\n")
cat("║   • top_selected_LRs.csv                                       ║\n")
cat("║   • edge_class_counts.csv                                      ║\n")
cat("║                                                                ║\n")
cat("║ Summary:                                                       ║\n")
cat("║   •", sprintf("%-56s", paste0(sig_up, " LRs enriched in intra-cluster edges")), "║\n")
cat("║   •", sprintf("%-56s", paste0(sig_dn, " LRs enriched in extra-cluster edges")), "║\n")
cat("╚════════════════════════════════════════════════════════════════╝\n")

cat("\nNext: Generate volcano plot with 07_figures.R (Figure 11)\n")

