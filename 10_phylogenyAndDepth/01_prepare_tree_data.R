# ============================================================================
# Build pruned, rooted trees with environment-class labels for Clade A and Clade B
# ============================================================================
# Step 1 of the phylogeny / consenTRAIT analysis: build a pruned, rooted tree with the nine environment-class labels,
# separately for Clade A and Clade B.
# The whole-collection core-genome tree is pruned to the labelled genomes of each clade (all train/monitor/test splits),
# rooted on the outgroup PA7 genome, and joined to the class label of each genome.
# Tree: parsnp_branchUpdate.tree (the parsnp tree of Phylogeny/parsnp_output/ with branch lengths updated by
# `harvesttools -u 1`, an external step; the plain parsnp.tree has branch lengths about 4x larger and is not used).
# Labels: Niche column of testTrainMetadata.csv of each clade, remapped to the nine class names below.
#
# Inputs (under 00_data/):
#   Phylogeny/parsnp_branchUpdate.tree
#   Model_Input/Clade{A,B}/testTrainMetadata.csv   columns Genome, Niche
# Outputs (under 00_data/Phylogeny/):
#   phylo_filtered_rooted_treedata_{A,B}.RDS   treedata object with a Niche column
#   tree_preparation_summary.txt
# Requires: R packages ape, dplyr, tidytree, treeio; ENV_ATTRIBUTION_DATA set (see 00_R_configs/config.R).
# Run from the repository root:
#   Rscript 10_phylogenyAndDepth/01_prepare_tree_data.R
# ============================================================================

# ============================================================================
# Load Libraries and Set Paths
# ============================================================================

suppressPackageStartupMessages({
  library(ape)
  library(dplyr)
  library(tidytree)
  library(treeio)
})

source(here::here("00_R_configs", "config.R"))

TREE_PATH <- data_here("00_data", "Phylogeny", "parsnp_branchUpdate.tree")
META <- c(
  A = data_here("00_data", "Model_Input", "CladeA", "testTrainMetadata.csv"),
  B = data_here("00_data", "Model_Input", "CladeB", "testTrainMetadata.csv")
)
OUT <- data_here("00_data", "Phylogeny")
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)

# ---- Log buffer ----
# say() prints a message and appends it to `log`, which is written to tree_preparation_summary.txt at the end.
log <- character()

say <- function(...) {
  s <- paste0(...)
  message(s)
  log <<- c(log, s)
}

# ---- Class names ----
# Maps the Niche labels of the metadata to the nine class names; labels not listed become NA.
niche_map <- c(
  "Bronchiectasis" = "Bronchiectasis",
  "CF" = "Adult CF",
  "early.CF" = "Pediatric CF",
  "Early CF" = "Pediatric CF",
  "Early.CF" = "Pediatric CF",
  "Urinary" = "Urinary",
  "Gastrointestinal" = "Gastrointestinal",
  "Wound" = "Wound",
  "Blood" = "Blood",
  "Aquatic" = "Aquatic",
  "Ocean" = "Aquatic",
  "Hospital Environment" = "Hospital",
  "Hospital.Environment" = "Hospital",
  "Rectal/Feces" = "Fecal",
  "Rectal-Feces" = "Fecal",
  "Rectal.Feces" = "Fecal"
)

remap_niches <- function(v) recode(v, !!!niche_map, .default = NA_character_)

# ============================================================================
# Load the Whole-Collection Tree
# ============================================================================

# Tip names are cleaned of surrounding quotes and of the .fna / .ref suffixes
tree_full <- read.tree(TREE_PATH)
tree_full$tip.label <- gsub("^'|'$", "", tree_full$tip.label)
tree_full$tip.label <- gsub("\\.fna$", "", tree_full$tip.label)
tree_full$tip.label <- gsub("\\.ref$", "", tree_full$tip.label)

outgroup_tip <- "PA7_GCA_000017205.1_ASM1720v1_genomic"
stopifnot(outgroup_tip %in% tree_full$tip.label, !anyDuplicated(tree_full$tip.label))

say(
  "tree: ", TREE_PATH,
  " | tips ", Ntip(tree_full),
  " | edges ", nrow(tree_full$edge),
  " | negative branch lengths ", sum(tree_full$edge.length < 0),
  " | root-to-tip median ", signif(median(node.depth.edgelength(tree_full)[seq_len(Ntip(tree_full))]), 3)
)

# ============================================================================
# Prune, Root and Label the Tree for Each Clade
# ============================================================================

for (cl in c("A", "B")) {

  # ---- Labelled genomes of this clade ----
  m <- read.csv(META[[cl]], stringsAsFactors = FALSE)
  m$Genome <- gsub("\\.", "_", m$Genome)
  m$Niche9 <- remap_niches(m$Niche)

  lab <- m[!is.na(m$Niche9), c("Genome", "Niche9")]
  names(lab) <- c("Genome_ID", "Niche")
  say("\n== Clade ", cl, ": labelled genomes (nine classes, all splits) ", nrow(lab), " | duplicated ids ", sum(duplicated(lab$Genome_ID)))

  # The outgroup is added so that it stays on the pruned tree
  lab <- rbind(lab, data.frame(Genome_ID = outgroup_tip, Niche = "Outgroup"))

  # ---- Prune the tree to the labelled genomes and root it on the outgroup ----
  keep <- intersect(lab$Genome_ID, tree_full$tip.label)
  dropped <- setdiff(lab$Genome_ID, tree_full$tip.label)
  say(
    "on the tree ", length(keep) - 1,
    " | not on the tree ", length(dropped),
    if (length(dropped)) paste0(" (", paste(dropped, collapse = ", "), ")") else ""
  )

  pruned <- root(keep.tip(tree_full, keep), outgroup = outgroup_tip, resolve.root = TRUE)

  # Labels in tip order
  lab <- lab[match(pruned$tip.label, lab$Genome_ID), ]
  stopifnot(all(lab$Genome_ID == pruned$tip.label), !any(is.na(lab$Niche)))

  # ---- Join the class labels and save the treedata object ----
  td <- full_join(
    as.treedata(pruned),
    data.frame(label = lab$Genome_ID, Niche = lab$Niche, stringsAsFactors = FALSE),
    by = "label"
  )
  saveRDS(td, file.path(OUT, paste0("phylo_filtered_rooted_treedata_", cl, ".RDS")))

  # ---- Summary of the pruned tree ----
  d <- node.depth.edgelength(pruned)[seq_len(Ntip(pruned))]
  names(d) <- pruned$tip.label
  dn <- d[names(d) != outgroup_tip]

  say(
    "pruned tree: tips ", Ntip(pruned), " (incl. outgroup) | rooted ", is.rooted(pruned),
    " | negative lengths ", sum(pruned$edge.length < 0),
    " | root-to-tip excluding PA7: min ", signif(min(dn), 3),
    " median ", signif(median(dn), 3),
    " max ", signif(max(dn), 3),
    " | PA7 root-to-tip ", signif(d[outgroup_tip], 3)
  )
  say("genomes per class on the tree: ", paste(names(table(lab$Niche)), table(lab$Niche), sep = " = ", collapse = "; "))
}

# ============================================================================
# Write the Summary
# ============================================================================

writeLines(log, file.path(OUT, "tree_preparation_summary.txt"))
