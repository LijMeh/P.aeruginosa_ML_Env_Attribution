# ============================================================================
# Phylogenetic depth (consenTRAIT) of each environment class on the pruned tree of one clade
# ============================================================================
# Step 2 of the phylogeny / consenTRAIT analysis: phylogenetic depth of each of the nine environment classes on the
# pruned tree of one clade.
# For each class, castor::consentrait_depth is run on the presence/absence of that class across tips
# (min_fraction 0.9, count_singletons = TRUE, 10,000 permutations); P values are adjusted by Benjamini-Hochberg across
# classes, and Seq_similarity_pct = 100 * (1 - 2 * Mean_depth) converts the mean depth to a sequence-similarity scale.
# calculate_consentrait_depth below is the function of 00_R_configs/00_functions.R. The random-number generator is
# seeded (L'Ecuyer streams, seed 42) so that the permutation P values reproduce.
# One process per class (9 classes); castor::consentrait_depth is single-threaded. run_consentrait.sh runs both clades.
#
# Input:
#   treedata RDS from step 1   Phylogeny/phylo_filtered_rooted_treedata_<clade>.RDS (Niche column)
# Output:
#   <output prefix>.RDS and <output prefix>.csv   columns Niche, Mean_depth, Var_depth, Min_depth, Max_depth,
#                                                 Npositives, P_value, Mean_random_depth, P_adj, Seq_similarity_pct,
#                                                 Seq_similarity_pct_Max, Npresent, ...
# Requires: R packages ape, dplyr, tibble, tidytree, treeio, parallel, castor.
# Run from the repository root:
#   Rscript 10_phylogenyAndDepth/02_consentrait.R <treedata RDS from step 1> <output prefix> [cores = 9]
# ============================================================================

# ============================================================================
# Load Libraries and Read Arguments
# ============================================================================

suppressPackageStartupMessages({
  library(ape)
  library(dplyr)
  library(tibble)
  library(tidytree)
  library(treeio)
  library(parallel)
  library(castor)
})

args <- commandArgs(trailingOnly = TRUE)
td_path <- args[1]
out_prefix <- args[2]
cores <- if (length(args) >= 3) as.integer(args[3]) else 9L
dir.create(dirname(out_prefix), recursive = TRUE, showWarnings = FALSE)

# ============================================================================
# Function: Constraint Depth of One Class
# ============================================================================

calculate_consentrait_depth <- function(niche_value, tree, metadata) {
  
  # Create binary vector: 1 = present, 0 = absent
  # CRITICAL: Must be in exact tree tip order by index
  tip_states <- as.numeric(metadata$Niche == niche_value)
  
  cat(sprintf('\n--- Constraint Depth: %s ---\n', niche_value))
  cat(sprintf('n_present: %d, n_absent: %d\n', sum(tip_states), length(tip_states) - sum(tip_states)))
  
  # Validate: need at least 1 present and 1 absent
  if(sum(tip_states) < 1 || sum(tip_states) == length(tip_states)) {
    warning(sprintf("No variation in trait for %s (all present or all absent)", niche_value))
    return(NULL)
  }
  
  tryCatch({
    # Call consentrait_depth with correct parameters
    result <- castor::consentrait_depth(
      tree = tree,
      tip_states = tip_states,
      min_fraction = 0.9,
      count_singletons = TRUE,
      singleton_resolution = 0,
      weighted = FALSE,
      Npermutations = 10000
    )
    
    cat(sprintf('Mean depth: %.4f\n', result$mean_depth))
    cat(sprintf('Var depth: %.4f\n', result$var_depth))
    cat(sprintf('N positives: %d\n', result$Npositives))
    if(!is.na(result$P)) {
      cat(sprintf('P-value: %.4f\n', result$P))
    }
    
    return(tibble(
      Niche = niche_value,
      Mean_depth = result$mean_depth,
      Var_depth = result$var_depth,
      Min_depth = result$min_depth,
      Max_depth = result$max_depth,
      Npositives = result$Npositives,
      P_value = ifelse(is.null(result$P), NA, result$P),
      Mean_random_depth = result$mean_random_depth
    ))
  }, error = function(e) {
    cat(sprintf('ERROR: %s\n', e$message))
    return(NULL)
  })
}

# ============================================================================
# Load the Tree and Class Labels
# ============================================================================

phylo_filtered_rooted_treedata <- readRDS(td_path)
tree <- phylo_filtered_rooted_treedata@phylo
metadata <- as_tibble(phylo_filtered_rooted_treedata) %>% filter(!is.na(label))

# Labels in tree tip order
metadata <- metadata[match(tree$tip.label, metadata$label), ]
stopifnot(all(metadata$label == tree$tip.label), !any(is.na(metadata$Niche)))

niche_order <- c("Adult CF", "Pediatric CF", "Bronchiectasis", "Blood", "Urinary", "Fecal", "Wound", "Hospital", "Aquatic")
message("tips ", Ntip(tree), " | niches ", paste(niche_order, collapse = ", "), " | cores ", cores)

# ============================================================================
# Run the Analysis for Each Class
# ============================================================================

# One process per class; reproducible random streams
RNGkind("L'Ecuyer-CMRG")
set.seed(42)
t0 <- Sys.time()
consentrait_results <- mclapply(
  niche_order,
  calculate_consentrait_depth,
  tree = tree,
  metadata = metadata,
  mc.cores = cores,
  mc.set.seed = TRUE
)
message("elapsed (minutes): ", round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 2))

# ---- Adjust P values and convert depth to sequence similarity ----
consenTrait_data <- bind_rows(consentrait_results) %>%
  filter(!is.na(Mean_depth)) %>%
  mutate(
    P_adj = p.adjust(P_value, method = "BH"),
    Seq_dissimilarity = 2 * Mean_depth,
    Seq_similarity = 1 - Seq_dissimilarity,
    Seq_similarity_pct = 100 * Seq_similarity,
    Seq_similarity_pct_Max = (1 - (2 * Max_depth)) * 100,
    Npresent = as.integer(table(metadata$Niche)[Niche])
  )

print(as.data.frame(consenTrait_data %>% select(Niche, Npresent, Mean_depth, Max_depth, P_value, P_adj, Seq_similarity_pct)))

# ============================================================================
# Write Outputs
# ============================================================================

saveRDS(consenTrait_data, paste0(out_prefix, ".RDS"))
write.csv(consenTrait_data, paste0(out_prefix, ".csv"), row.names = FALSE)
