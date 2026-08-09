#!/usr/bin/env Rscript
# =============================================================================
# 00_install_packages.R
# =============================================================================
# Install all R packages required for the JoVE NICHES workflow.
#
# PURPOSE:
#   Sets up the R environment with all required dependencies.
#   This script should be run ONCE before the analysis pipeline.
#
# WHAT IT DOES:
#   1. Installs CRAN packages (Seurat, ggplot2, etc.)
#   2. Installs NICHES from GitHub (the core cell-cell communication package)
#   3. Skips packages that are already installed
#
# INPUTS:
#   None (downloads from CRAN and GitHub)
#
# OUTPUTS:
#   Installed packages in R library path
#
# DEPENDENCIES:
#   - Internet connection
#   - R >= 4.0.0 recommended
#
# PACKAGE VERSIONS TESTED:
#   - R:             4.3.x or 4.4.x
#   - Seurat:        5.x.x
#   - SeuratObject:  5.x.x
#   - NICHES:        1.2.1 (commit c0abfbe)
#   - ggplot2:       3.4.x or 3.5.x
#   - dplyr:         1.1.x
#
# Safe to rerun — won't reinstall existing packages.
#
# USAGE:
#   Rscript 00_install_packages.R
#   # or source in R:
#   source("00_install_packages.R")
# =============================================================================

cat("=== Script 00: Install Required Packages ===\n\n")

# -----------------------------------------------------------------------------
# CRAN PACKAGES
# -----------------------------------------------------------------------------
# Core workflow dependencies

required_cran <- c(
  # Seurat ecosystem
  "Seurat",
  "SeuratObject",
  
  # Data manipulation
  "dplyr",
  "tibble",
  "data.table",
  "Matrix",
  
  # Plotting
  "ggplot2",
  "patchwork",
  "ggrepel",
  "scales",
  "ggforce",       # For geom_circle
  
  # Spatial operations
  "sf",            # Simple features for polygon operations
  "dbscan",        # Fixed-radius nearest neighbor search (frNN)
  
  # File I/O
  "arrow"          # Parquet/feather support (optional but useful)
)

# -----------------------------------------------------------------------------
# HELPER: Install CRAN package if missing
# -----------------------------------------------------------------------------
ensure_cran <- function(pkgs) {
  for (p in pkgs) {
    if (!requireNamespace(p, quietly = TRUE)) {
      cat("Installing CRAN package:", p, "\n")
      install.packages(p, repos = "https://cloud.r-project.org", quiet = TRUE)
    } else {
      cat("✓ Already installed:", p, "\n")
    }
  }
}

# -----------------------------------------------------------------------------
# INSTALL CRAN PACKAGES
# -----------------------------------------------------------------------------
cat("Checking CRAN packages...\n")
ensure_cran(required_cran)

# -----------------------------------------------------------------------------
# INSTALL REMOTES (for GitHub packages)
# -----------------------------------------------------------------------------
if (!requireNamespace("remotes", quietly = TRUE)) {
  cat("Installing 'remotes' package for GitHub installs...\n")
  install.packages("remotes", repos = "https://cloud.r-project.org", quiet = TRUE)
}

# -----------------------------------------------------------------------------
# INSTALL NICHES FROM GITHUB
# -----------------------------------------------------------------------------
# NICHES is the core package for spatial cell-cell communication analysis.
# It computes ligand-receptor interaction scores between spatially proximal cells.
#
# Repository: https://github.com/msraredon/NICHES
# Citation: Raredon MSB et al., Bioinformatics, 2023
#
# IMPORTANT: We pin to a specific COMMIT SHA for reproducibility.
# This is more stable than version tags
# The SHA corresponds to version 1.2.1.

niches_repo <- "msraredon/NICHES"
niches_sha  <- "c0abfbe07797e88c16047fcb4a889b285ba6ec42"  # Version 1.2.1

if (!requireNamespace("NICHES", quietly = TRUE)) {
  cat("\nInstalling NICHES from GitHub:", niches_repo, "\n")
  cat("  Pinned commit:", niches_sha, "(version 1.2.1)\n")
  remotes::install_github(niches_repo, ref = niches_sha, upgrade = "never", quiet = FALSE)
} else {
  installed_version <- as.character(packageVersion("NICHES"))
  cat("✓ NICHES already installed (version:", installed_version, ")\n")
}

# -----------------------------------------------------------------------------
# VERIFY INSTALLATION
# -----------------------------------------------------------------------------
cat("\n=== Verification ===\n")

all_packages <- c(required_cran, "NICHES", "remotes")
missing <- c()

for (p in all_packages) {
  if (requireNamespace(p, quietly = TRUE)) {
    cat("✓", p, "\n")
  } else {
    cat("✗", p, "(MISSING)\n")
    missing <- c(missing, p)
  }
}

if (length(missing) == 0) {
  cat("\n✔ All packages installed successfully!\n")
} else {
  cat("\n⚠ Some packages failed to install:\n")
  cat("  ", paste(missing, collapse = ", "), "\n")
  cat("  Try installing manually or check error messages above.\n")
}

# -----------------------------------------------------------------------------
# PRINT VERSION SUMMARY (for reproducibility)
# -----------------------------------------------------------------------------
cat("\n=== Installed Versions ===\n")
key_packages <- c("Seurat", "SeuratObject", "NICHES", "ggplot2", "dplyr", "sf")
for (p in key_packages) {
  if (requireNamespace(p, quietly = TRUE)) {
    v <- as.character(packageVersion(p))
    cat(sprintf("  %-15s %s\n", paste0(p, ":"), v))
  }
}
cat(sprintf("  %-15s %s\n", "R:", paste(R.version$major, R.version$minor, sep = ".")))

cat("\n=== Script 00 Complete ===\n")

