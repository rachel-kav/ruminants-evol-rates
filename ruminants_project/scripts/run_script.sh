#!/bin/bash

# Ruminants Phylogenomics Pipeline
# Run from repository root directory
# Usage: bash ruminants_project/scripts/run_script.sh

SCRIPT_DIR="$( cd "$( dirname "${BASH_SOURCE[0]}" )" && pwd )"
REPO_ROOT="$( cd "$SCRIPT_DIR/../.." && pwd )"

echo "Repository root: $REPO_ROOT"
cd "$REPO_ROOT"

# =============================================================================
# STEP 1: Extract dN/dS using codeml (PAML)
# =============================================================================
# bash ruminants_project/scripts/dnds_pml/run_paml.sh

# =============================================================================
# STEP 2: Create distance matrices from dN/dS values
# =============================================================================
# cd ruminants_project/scripts/dnds_pml
# bash dn_dist_mat_script.sh
# bash ds_dist_mat_script.sh

# =============================================================================
# STEP 3: Build gene trees from distance matrices (ERABLE)
# =============================================================================
# cd ruminants_project/scripts/dnds_pml
# bash run_erable_script.sh
# bash run_ds_erable_script.sh

# =============================================================================
# STEP 4: Organise ERABLE output files
# =============================================================================
# cd ruminants_project/scripts/dnds_pml
# bash erable_folder_dn.sh
# bash erable_folder.sh

# =============================================================================
# STEP 5: Convert Newick trees to R objects and filter
# Outputs: data/trs.Rdata
# =============================================================================
# Rscript ruminants_project/scripts/nwk_to_rdata.R
# Rscript ruminants_project/scripts/dnds_filter.R

# =============================================================================
# STEP 6: ClockstaRX rate analysis
# Outputs: data/clockstarx_results/dndsclock_6.10.RData
#          data/clockstarx_results/crxig_25.11.RData
# NOTE: Run on server - long runtime
# =============================================================================
# Rscript ruminants_project/scripts/clockstarx_dnds.R

# =============================================================================
# STEP 7: Impute trait data
# Outputs: data/dnds_traits_imp.csv, data/ig_traits_imp.csv
#          PC imputed datasets in outputs/
# =============================================================================
# Rscript ruminants_project/scripts/impute_traits.R

# =============================================================================
# STEP 8: Bayesian regression models (brms)
# Includes domestication as covariate
# Outputs: rate-level model fits and coefficient tables
# =============================================================================
# quarto render ruminants_project/scripts/bayes_regres.qmd

# =============================================================================
# STEP 9: Bayesian regression for PC loadings
# Outputs: PC-level model fits for dN/dS (6 PCs) and IG (4 PCs)
# =============================================================================
# Rscript ruminants_project/scripts/run_bayes_pcs.R

# =============================================================================
# STEP 10: LOO sensitivity analysis for domestication effect
# =============================================================================
# Rscript ruminants_project/scripts/loo_domestication_ig.R

# =============================================================================
# STEP 11: Bayesian analysis figures
# =============================================================================
# Rscript ruminants_project/scripts/bayes_fig.R

# =============================================================================
# STEP 12: Phylogenetic tree figures with trait mapping
# =============================================================================
# quarto render ruminants_project/scripts/tree_figs.qmd

# =============================================================================
# STEP 13: GC content analysis
# =============================================================================
# Rscript ruminants_project/scripts/gc_content.R

# =============================================================================
# STEP 14: Chromosome-level figures
# =============================================================================
# Rscript ruminants_project/scripts/fig_script.R

# =============================================================================
# STEP 15: Chromosome frequency in PCs (heatmaps)
# =============================================================================
# Rscript ruminants_project/scripts/chrom_freq_pc.R

# =============================================================================
# STEP 16: Gene enrichment analysis (KEGG ORA)
# Outputs: enrichment results for dN/dS PCs 1-6
# =============================================================================
# quarto render ruminants_project/scripts/gene_enrich.qmd

# =============================================================================
# STEP 17: Gene-length distribution across loci
# Outputs: outputs/gene_lengths.csv, outputs/gene_length_summary.csv,
#          outputs/fig/gene_length_distribution.{svg,png}
# =============================================================================
# Rscript ruminants_project/scripts/gene_length_dist.R

# =============================================================================
# STEP 18: dN/dS (omega) trees on INFERRED gene-tree topologies (revision)
# Robustness check for forced-topology concern (Reviewer #2): refit dN/dS onto
# each gene's ML topology (6406-phy-tree/*.tre) via nnls.tree instead of ERaBLE
# on the fixed species tree. Feeds a ClockstaRX rerun.
# Outputs: data/dnds_inferred_topology_trees.Rdata,
#          outputs/revision/dnds_inferred_topology_summary.csv
# =============================================================================
# Rscript ruminants_project/scripts/dnds_inferred_topology_trees.R

# =============================================================================
# STEP 19: ClockstaRX rerun on inferred-topology omega trees (revision)
# Compare PC/rate decomposition vs published (forced-topology) result.
# NOTE: Run on server - long runtime. rsync the trees .Rdata first (gitignored).
# Outputs: outputs/revision/dnds_inferred_clock_analysis.RData
# =============================================================================
# Rscript ruminants_project/scripts/clockstarx_inferred.R

echo "Pipeline complete. Check outputs/ directory for results."
