# NICHES JoVE Publication Pipeline

Spatial cell-cell communication analysis using NICHES for JoVE methods paper.

## Quick Start

```bash
# 1. Install R packages (run once)
Rscript 00_install_packages.R

# 2. Run the full pipeline
Rscript 01_setup_data.R           # Download/prepare data
Rscript 02_radius_selection.R     # Select spatial radius
Rscript 03_run_niches.R           # Run NICHES analysis
Rscript 04_neighborhood_composition.R  # Compute neighborhood profiles
Rscript 05_clustering.R           # Cluster and visualize
Rscript 06_differential_communication.R  # Permutation test
Rscript 07_figures.R              # Generate publication figures
```

## Directory Structure

```
NICHES_JoVE_Publication/
├── 00_install_packages.R    # Install dependencies
├── 01_setup_data.R          # Data acquisition from GEO
├── 02_radius_selection.R    # Radius sweep and selection
├── 03_run_niches.R          # NICHES cell-cell communication
├── 04_neighborhood_composition.R  # Neighborhood profiles
├── 05_clustering.R          # PCA/UMAP/clustering
├── 06_differential_communication.R  # Permutation test
├── 07_figures.R             # Publication figures
├── config.R                 # All parameters (edit this)
├── helpers.R                # Utility functions
├── data/                    # Downloaded/raw data
├── intermediate/            # Intermediate RDS files
├── results/                 # CSV outputs
├── figures/                 # Generated figures
└── logs/                    # Script run logs
```

## Key Parameters (config.R)

| Parameter | Value | Description |
|-----------|-------|-------------|
| `cfg$seed` | 1234 | Global random seed |
| `cfg$radius$final_um` | 35 | Spatial radius (microns) |
| `cfg$samples$control` | VUHD090 | Healthy control sample |
| `cfg$samples$fibrosis` | TILD049MA | Fibrosis sample |
| `cfg$diffcomm$n_permutations` | 500 | Permutation test iterations |
| `cfg$diffcomm$fibrotic_neighborhood_clusters` | "5" | Focus cluster |

## Hardcoded Cell IDs (for figure reproducibility)

| ID | Cell Barcode | Use |
|----|--------------|-----|
| fibrosis_highlight | kjmeppap-1 | Main highlight cell 
| dense_demo | banddohf-1 | Radius demo cell (Fig2) |
| radius_sweep | klppibfn-1 | Radius sweep cell (Fig6) |

## Package Versions

- R: 4.3.x or 4.4.x
- Seurat: 5.x.x
- NICHES: 1.2.1 (commit c0abfbe07797e88c16047fcb4a889b285ba6ec42)
- ggplot2: 3.4.x or 3.5.x

## Data Source

- GEO Accession: GSE250346
- Downloads automatically on first run of 01_setup_data.R

## Runtime Estimates

| Script | Approximate Time |
|--------|-----------------|
| 00_install_packages.R | 2-5 min |
| 01_setup_data.R | 5-10 min (data download) |
| 02_radius_selection.R | 1-2 min |
| 03_run_niches.R | 10-20 min |
| 04_neighborhood_composition.R | 2-5 min |
| 05_clustering.R | 5-10 min |
| 06_differential_communication.R | 15-30 min (500 permutations) |
| 07_figures.R | 10-20 min |

## Citation

Raredon MSB et al., Comprehensive visualization of cell-cell interactions 
in single-cell and spatial transcriptomics with NICHES. Bioinformatics. 2023.


