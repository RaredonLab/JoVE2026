# =============================================================================
# config.R
# =============================================================================
# Central configuration for the JoVE NICHES workflow.
# 
# All user-editable parameters are defined here. Each script sources this file
# and reads values from the `cfg` list. This ensures:
#   1. Reproducibility — all settings documented in one place
#   2. Flexibility — users can customize without editing scripts
#   3. Clarity — parameters are grouped by workflow stage
#
# USAGE:
#   source("config.R")
#   cfg$samples$fibrosis  # returns "TILD049MA"
# =============================================================================

cfg <- list(
  
  # ---------------------------------------------------------------------------
  # REPRODUCIBILITY: RANDOM SEEDS
  # ---------------------------------------------------------------------------
  # All random seeds used throughout the pipeline. These ensure deterministic
  # results across runs and machines.
  seed = 1234,  # Global seed for general use
  
  seeds = list(
    global       = 1234,   # General operations (clustering, UMAP)
    umap         = 42,     # UMAP embedding
    sampling     = 777,    # Molecule sampling in figures
    permutation  = 12345   # Permutation test in differential communication
  ),
  
  # ---------------------------------------------------------------------------
  # PACKAGE VERSIONS
  # ---------------------------------------------------------------------------
  # 
  # For NICHES, we pin to a specific commit SHA. This is more stable than
  # version tags, which may have build issues.
  #
  packages = list(
    niches = list(
      repo     = "msraredon/NICHES",
      version  = "1.2.1",
      sha      = "c0abfbe07797e88c16047fcb4a889b285ba6ec42",  # Pinned commit
      citation = "Raredon MSB et al., Comprehensive visualization of cell-cell interactions in single-cell and spatial transcriptomics with NICHES. Bioinformatics. 2023."
    )
  ),
  
  # ---------------------------------------------------------------------------
  # PUBLIC DATA SOURCE (GEO)
  # ---------------------------------------------------------------------------
  # The workflow downloads data from NCBI GEO. These fields specify the

  # accession and expected file names.
  geo = list(
    accession       = "GSE250346",
    rds_filename    = "GSE250346_Seurat_GSE250346_CORRECTED_SEE_RDS_README_082024.rds",
    readme_filename = "GSE250346_RDS_README.txt",
    # Supplementary tarball containing Xenium cell boundaries for TMA5
    ipft_tarball    = "GSE250346_IPFTMA5.tar.gz"
  ),
  
  # ---------------------------------------------------------------------------
  # SAMPLE SELECTION
  # ---------------------------------------------------------------------------
  # The dataset contains multiple tissue cores grouped by TMA (tissue microarray). We select:
  #   - One TMA (TMA5) - TMA constructed with newest processing protocol for this dataset
  #   - Two cores: one control (healthy donor) and one fibrosis case
  #
  # For the JoVE demonstration, we compare:
  #   - VUHD090: Healthy control 
  #   - TILD299MA: Fibrosis case 
  samples = list(
    tma_keep = "TMA5",           # Which TMA to use (colum defined below as: cfg$meta$tma_col)
    control  = "VUHD090",        # Healthy control sample ID ( 16, 110 cells )
    fibrosis = "TILD049MA"       # Fibrosis sample ID (11,140 cells)
  ),
  
  # ---------------------------------------------------------------------------
  # METADATA COLUMN NAMES
  # ---------------------------------------------------------------------------
  # These specify which columns in the Seurat object's metadata contain
  # key annotations.
  meta = list(
    sample_col       = "sample",        # Sample/core identifier
    tma_col          = "tma",           # TMA identifier
    disease_col      = "disease_status",# Disease status annotation
    celltype_col     = "final_CT",      # Cell type annotation
    x_col            = "x_centroid",    # Spatial X coordinate (microns)
    y_col            = "y_centroid",    # Spatial Y coordinate (microns)
    cell_id_col      = "cell_id",       # Cell barcode (without sample prefix)
    full_cell_id_col = "full_cell_id"   # Full cell ID (sample_barcode)
  ),
  
  # ---------------------------------------------------------------------------
  # RADIUS SELECTION (Script 02)
  # ---------------------------------------------------------------------------
  # NICHES defines cell-cell communication within a spatial radius.
  # We sweep multiple radii and select one that adequately captures local neighborhoods
  # without excessive distant connections.
  radius = list(
    sweep_um = c(10, 25, 35, 60),  # Radii to evaluate (in microns)
    final_um = 35,                 # Chosen radius for analysis
    
    # For visualization: zoom window half-width (microns)
    zoom_halfwidth_um = 250,
    
    # Optional: specific cell to focus on (NULL = random selection)
    focal_cell = NULL,
    
    # Safety limit: don't plot graphs with > this many edges (slow to render)
    max_edges_to_plot = 20000
  ),
  
  # ---------------------------------------------------------------------------
  # NICHES SETTINGS (Script 03)
  # ---------------------------------------------------------------------------
  # NICHES computes ligand-receptor communication scores between spatial
  # neighbors. These settings control the analysis.
  niches = list(
    assay       = "RNA",          # Seurat assay to use
    lr_database = "fantom5",      # LR database: e.g. "fantom5" or "omnipath"
    species     = "human",        # Species for LR database
    blend       = "mean",         # How to combine expression: "mean" or "sum"
    
    # Which NICHES outputs to compute:
    run_c2c = TRUE,   # Cell-to-Cell: edge-level LR scores
    run_c2n = TRUE,   # Cell-to-Neighborhood: cell's outgoing signaling to neighbors
    run_n2c = TRUE,   # Neighborhood-to-Cell: cell's incoming signaling from neighbors
    
    # Memory optimization: max cells per sample for NICHES
    # The C2C computation scales ~O(n²), so large samples need lots of RAM.
    # Set to NULL for no limit, or a number (e.g., 25000) to downsample.
    max_cells_per_sample = NULL,  # No downsampling needed for TILD049MA
    
    # Metadata columns to carry into NICHES outputs
    meta_to_map = c("sample", "final_CT", "disease_status", "tma", 
                    "cell_id", "full_cell_id"),
    
    # Optional filters (NULL = no filtering)
    min_cells_per_ident = NULL,
    min_cells_per_gene  = NULL
  ),
  
  # ---------------------------------------------------------------------------
  # NEIGHBORHOOD COMPOSITION (Script 04)
  # ---------------------------------------------------------------------------
  # For each cell, we compute what fraction of its spatial neighbors belong
  # to each cell type. This creates a "neighborhood composition" profile.
  neighcomp = list(
    annotation_tag    = "finalCT",  # Prefix for assay names
    include_rawcounts = TRUE,       # Include raw neighbor counts
    include_pct       = TRUE,       # Include percentage-based composition
    exclude_self      = TRUE        # Exclude the cell itself from its neighborhood
  ),
  
  # ---------------------------------------------------------------------------
  # CLUSTERING SETTINGS (Script 05)
  # ---------------------------------------------------------------------------
  # We perform PCA, UMAP, and clustering on the NICHES-derived assays to
  # identify distinct communication patterns or neighborhood types.
  clustering = list(
    npcs     = 30,       # Number of principal components to compute
    dims_use = 1:30,     # PCs to use for UMAP and clustering
    
    # clustering resolution (higher = more clusters)
    resolutions = list(
      NeighComp = 0.2,   # For neighborhood composition
      C2N       = 0.2,   # For cell-to-niche signaling
      N2C       = 0.2    # For niche-to-cell signaling
    ),
    
    # UMAP parameters
    umap = list(
      n_neighbors = 30,
      min_dist    = 0.3
    )
  ),
  
  # ---------------------------------------------------------------------------
  # DIFFERENTIAL COMMUNICATION (Script 06)
  # ---------------------------------------------------------------------------
  # We identify LR mechanisms enriched in intra-cluster edges vs extra-cluster
  # edges using a cell-label permutation test.
  #
  # WHY PERMUTATION?
  #   Standard tests assume independence, but cell-cell edges share endpoints—
  #   a cell's edges are correlated. The permutation test shuffles cluster labels
  #   while preserving spatial graph structure.
  #
  # WHAT WE LEARN:
  #   The NeighComp clustering was based on neighbor cell type composition.
  # 
  #   This test asks: do those compositionally-defined neighborhoods have distinct
  #   molecular communication signatures (LR scores)? These are different feature
  #   spaces, so the question is meaningful and non-circular.
  #
  diffcomm = list(
    # Which NeighComp cluster(s) define the "fibrotic focus"?
    # Determined and hardcoded after running Script 05 and inspecting spatial distribution:
    #   - Cluster 5: Contains inflammatory fibroblasts and fibrotic microenvironment
    #   - This cluster includes the highlight cell (kjmeppap-1) used in Figures 1/3/8/9/10/12
    #   - Composition: enriched in Inflammatory FBs, Adventitial FBs, Alveolar FBs
    # The comparison: intra-cluster edges (both cells in cluster 5) vs
    #                 extra-cluster edges (both cells NOT in cluster 5)
    fibrotic_neighborhood_clusters = c("5"),
    
    # Permutation test settings
    n_permutations = 500,        # Number of permutations 
    fdr_threshold  = 0.05,       # FDR significance threshold
    prevalence_guard = 0.05,     # Min fraction of edges expressing LR to consider
    
    # For visualization
    top_n_lrs = 5                # Top N LRs to highlight (up and down)
  ),
  
  # ---------------------------------------------------------------------------
  # PLOT SETTINGS
  # ---------------------------------------------------------------------------
  # Default parameters for figure generation.
  plots = list(
    dpi = 400,                   # Resolution for saved figures
    
    # Default figure sizes (inches)
    umap_width     = 7,
    umap_height    = 5,
    spatial_width  = 7,
    spatial_height = 5,
    
    # Point sizes for scatter plots
    point_size_umap    = 0.15,
    point_size_spatial = 0.20,
    
    # Rasterize points to reduce file size
    raster = TRUE
  ),
  
  # ---------------------------------------------------------------------------
  # FIGURE CELL IDS (Script 07)
  # ---------------------------------------------------------------------------
  # Hardcoded cell IDs for reproducible figure generation.
  # These were selected through exploratory analysis and represent:
  #   - fibrosis_highlight: Inflammatory FB in fibrotic microenvironment (NeighComp Cluster 5)
  #   - dense_demo: Cell with 11 neighbors for radius demonstration
  #   - radius_sweep: Cell near tissue edge for radius sweep visualization
  #   - fig3_lr: LR wiring demonstration (FN1—ITGB1, fibroblast→SMC/pericyte signaling)
  figure_cells = list(
    fibrosis_highlight = "kjmeppap-1",   # Fig1, Fig3, Fig8, Fig9, Fig10, Fig12 - Inflammatory FB
    dense_demo         = "banddohf-1",   # Fig2 - cell with 11 neighbors
    radius_sweep       = "klppibfn-1",   # Fig6 - near tissue edge
    fig3_sender        = "kjmeppap-1",   # Fig3A sender (same as fibrosis_highlight)
    fig3_receiver      = "kjmfimjl-1",   # Fig3A receiver
    fig3_lr_mechanism  = "FN1—ITGB1"     # Fig3A LR mechanism (Fibronectin→Integrin β1)
  ),
  
  # ---------------------------------------------------------------------------
  # PLOTTING CORES (Script 01)
  # ---------------------------------------------------------------------------
  # For high-quality spatial figures with cell segmentations, we build
  # "plotting cores" that include polygon boundaries and molecule coordinates.
  plotting_cores = list(
    build_plotting_cores = TRUE,    # Whether to build them
    samples_to_build     = NULL,    # NULL = build for control + fibrosis samples
    include_molecules    = TRUE,    # Include transcript coordinates (for overlays)
    force_rebuild        = FALSE    # Rebuild even if output exists
  ),
  
  # ---------------------------------------------------------------------------
  # FOLDER STRUCTURE
  # ---------------------------------------------------------------------------
  # All paths are relative to the REFACTOR directory.
  paths = list(
    data_dir           = "data",
    geo_dir            = file.path("data", "geo"),
    intermediate_dir   = "intermediate",
    plotting_cores_dir = file.path("intermediate", "plotting_cores"),
    results_dir        = "results",
    figures_dir        = "figures",
    logs_dir           = "logs"
  ),

  # ---------------------------------------------------------------------------
  # TOP LR MECHANISMS (from differential communication analysis)
  # (Hard coded in scripts, here as documentation)
  # ---------------------------------------------------------------------------
  # These are the top 5 LR mechanisms from the volcano plot (Fig11) that show

  # significant enrichment in NeighComp Cluster 5 edges vs other edges.
  # Used in Figure 12 (tissue-wide wiring) and referenced throughout.
  top_lrs_volcano = c(
    "VIM—CD44",          # Vimentin → CD44
    "FN1—ITGB1",         # Fibronectin → Integrin β1
    "FN1—CD44",          # Fibronectin → CD44
    "COL1A2—ITGB1",      # Collagen I α2 → Integrin β1
    "COL1A2—CD44"        # Collagen I α2 → CD44
  ),
  
  # Selected C2N markers for Figure 9 (curated for ligand/receptor diversity,
  # not strict top-5 ranking). Covers FN1 + COL1A2 ligands × ITGB1/CD44/ITGA3 receptors.
  top_lrs_c2n = c(
    "COL1A2—CD44",
    "FN1—CD44",
    "COL1A2—ITGB1",
    "FN1—ITGB1",
    "FN1—ITGA3"
  )
)

# =============================================================================
# CONVENIENCE FUNCTION: Print configuration summary
# =============================================================================
print_config <- function() {
  cat("=== JoVE NICHES Workflow Configuration ===\n\n")
  cat("Samples:\n")
  cat("  Control:  ", cfg$samples$control, "\n")
  cat("  Fibrosis: ", cfg$samples$fibrosis, "\n")
  cat("\nRadius: ", cfg$radius$final_um, " µm\n")
  cat("Seed:   ", cfg$seed, "\n")
  cat("\nPaths:\n")
  cat("  Intermediate: ", cfg$paths$intermediate_dir, "\n")
  cat("  Figures:      ", cfg$paths$figures_dir, "\n")
  cat("  Results:      ", cfg$paths$results_dir, "\n")
}

# Print summary when sourced interactively
if (interactive()) {
  print_config()
}

