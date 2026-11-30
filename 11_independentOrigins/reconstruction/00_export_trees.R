# ============================================================================
# Export the pruned, rooted tree of each clade as Newick for PastML
# ============================================================================
# Exports the pruned, rooted tree of each clade (Phylogeny/phylo_filtered_rooted_treedata_{A,B}.RDS from
# 10_phylogenyAndDepth/01_prepare_tree_data.R) as Newick for PastML, together with the list of tip labels.
#
# Inputs (under 00_data/):
#   Phylogeny/phylo_filtered_rooted_treedata_{A,B}.RDS
# Outputs (under 00_data/Independent_Origins/Clade{A,B}/inputs/):
#   tree_{A,B}.nwk, tips_{A,B}.txt
# Requires: R packages ape, treeio; ENV_ATTRIBUTION_DATA set (see 00_R_configs/config.R).
# Run from the repository root:
#   Rscript 11_independentOrigins/reconstruction/00_export_trees.R
# ============================================================================

# ============================================================================
# Load Libraries
# ============================================================================

suppressPackageStartupMessages({
  library(ape)
  library(treeio)
})

source(here::here("00_R_configs", "config.R"))

# ============================================================================
# Write the Tree and Tip List of Each Clade
# ============================================================================

for (c in c("A", "B")) {
  # ---- Output folder of this clade ----
  out_dir <- data_here("00_data", "Independent_Origins", paste0("Clade", c), "inputs")
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

  # ---- Read the tree data and write the Newick tree and the tip labels ----
  td <- readRDS(data_here("00_data", "Phylogeny", sprintf("phylo_filtered_rooted_treedata_%s.RDS", c)))
  ape::write.tree(td@phylo, file.path(out_dir, sprintf("tree_%s.nwk", c)))
  writeLines(td@phylo$tip.label, file.path(out_dir, sprintf("tips_%s.txt", c)))
}
