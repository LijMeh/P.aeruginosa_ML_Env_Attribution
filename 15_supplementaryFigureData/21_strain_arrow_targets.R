# ============================================================================
# Arrow targets for the placement of the 47 analysed strains on the Clade A tree
# (input of Supplementary Figure S7)
# ============================================================================
# For each strain, the tree tip that its arrow points to, chosen in this order of
# priority:
#   (1) the strain's nearest dataset genome by fastANI (best_dataset_genome of
#       placement_all_strains.csv), if it is a tip of the Clade A tree;
#   (2) otherwise the closest of its five best-matching dataset genomes
#       (followup_nearest_members.csv, strains that went through the member-level
#       comparison) that is a tip;
#   (3) otherwise the best-quality tip of the genomovar the strain joins (same
#       quality ranking as 15_pick_representatives.py).
# The source group of each strain is its environment group in the strain table.
#
# Inputs (under 00_data/):
#   Phylogeny/phylo_filtered_rooted_treedata_A.RDS         Clade A treedata object
#   Phenotypes/ani_placement/results/placement_all_strains.csv   (20_assign_followup.py)
#   Phenotypes/ani_placement/results/followup_nearest_members.csv   (20_assign_followup.py)
#   Phenotypes/ani_placement/results/placement.csv         (17_assign_genomovar.py)
#   Phenotypes/experimental_metadata.csv                   strain table (columns Original.ID, Env)
#   Model_Input/comprehensive_split_metadata.csv           columns Genome_ID, Genomovar_Cluster
#   Text_Numbers/assembly_level/assembly_parsed.csv        assembly level, contigs, N50, CheckM values
# Output:
#   Figure_Processed_Data/Supplement/strain_placement/strain_arrow_targets.csv
#       strain, source, group, status, genomovar, best_ANI, best_dataset_genome,
#       arrow_tip (tree tip label), arrow_target_how
# Packages: here, treeio, dplyr, readr
# Run from anywhere inside the repository: Rscript 15_supplementaryFigureData/21_strain_arrow_targets.R
# ============================================================================

# ============================================================================
# Load Libraries and Set Paths
# ============================================================================

# ---- Load Required Packages ----
suppressPackageStartupMessages({
  library(here)
  library(treeio)
  library(dplyr)
  library(readr)
})

# ---- Load configuration ----
source(here("00_R_configs", "config.R"))

# ---- Input and Output Paths ----
A <- data_here("00_data", "Phenotypes", "ani_placement", "results")
out_dir <- data_here("00_data", "Figure_Processed_Data", "Supplement", "strain_placement")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# ============================================================================
# Load Data
# ============================================================================

# ---- Tree and strain table ----
# Clade A tree (tr = ape phylo); F = placement table with one row per strain.
# lib maps each strain to its environment group; 'Non-CF Human Infection' is shown as 'Acute Human Infection'.
td <- readRDS(data_here("00_data", "Phylogeny", "phylo_filtered_rooted_treedata_A.RDS"))
tr <- td@phylo
F <- read_csv(file.path(A, "placement_all_strains.csv"), show_col_types = FALSE)

lib <- read_csv(data_here("00_data", "Phenotypes", "experimental_metadata.csv"), show_col_types = FALSE) %>%
  mutate(Env = recode(Env, "Non-CF Human Infection" = "Acute Human Infection")) %>%
  transmute(Strain = Original.ID, `Environment group` = Env) %>%
  mutate(key = toupper(gsub("[ =]+", "_", sub(" grande colonie$", "", Strain))))

# Attach the environment group to each strain via the cleaned name key.
F$group <- lib$`Environment group`[match(toupper(F$strain), lib$key)]
stopifnot(!anyNA(F$group))

# ============================================================================
# Choose the Arrow Tip of Every Strain
# ============================================================================

# ---- (1) nearest dataset genome if it is a tip; (2) next-nearest of the five best-matching genomes if one is a tip; (3) best-quality tip of the genomovar ----
# Priority (2): per strain, the highest-ANI member comparison whose genome is a tip of the tree (tip2).
nm <- read_csv(file.path(A, "followup_nearest_members.csv"), show_col_types = FALSE) %>%
  arrange(strain, desc(ANI)) %>%
  filter(other %in% tr$tip.label) %>%
  group_by(strain) %>%
  slice(1) %>%
  ungroup() %>%
  select(strain, tip2 = other)

# Priority (3): per genomovar, the best-quality tree tip (tip3). Quality order: complete genome or chromosome first,
# then fewer contigs, larger N50, higher CheckM completeness, lower contamination; Genome_ID breaks ties.
meta <- read_csv(
  data_here("00_data", "Model_Input", "comprehensive_split_metadata.csv"),
  show_col_types = FALSE,
  col_select = c(Genome_ID, Genomovar_Cluster)
)
q <- read_csv(data_here("00_data", "Text_Numbers", "assembly_level", "assembly_parsed.csv"), show_col_types = FALSE) %>%
  mutate(Genome_ID = gsub("\\.", "_", accession), complete = assembly_level %in% c("Complete Genome", "Chromosome"))
gtip <- meta %>%
  left_join(q, by = "Genome_ID") %>%
  filter(Genome_ID %in% tr$tip.label) %>%
  arrange(Genomovar_Cluster, desc(complete), contigs, desc(n50), desc(checkm_completeness), checkm_contamination, Genome_ID) %>%
  group_by(Genomovar_Cluster) %>%
  slice(1) %>%
  ungroup() %>%
  select(Genomovar_Cluster, tip3 = Genome_ID)

# bn: genomovar of the best representative (step 1); nmn: genomovar of the nearest member (follow-up strains).
# Strains with no single genomovar (none, or several joined by ';') use the nearest member's genomovar; otherwise the recorded one;
# strains missing both fall back to the best representative's genomovar (gv).
bn <- read_csv(file.path(A, "placement.csv"), show_col_types = FALSE) %>%
  select(strain, best_genomovar)
nmn <- read_csv(file.path(A, "followup_nearest_members.csv"), show_col_types = FALSE) %>%
  group_by(strain) %>%
  slice(1) %>%
  ungroup() %>%
  select(strain, nn_genomovar = genomovar)
F <- F %>%
  left_join(nm, by = "strain") %>%
  left_join(bn, by = "strain") %>%
  left_join(nmn, by = "strain") %>%
  mutate(
    gv = ifelse(genomovar == "none" | grepl(";", genomovar), nn_genomovar, genomovar),
    gv = ifelse(is.na(gv), best_genomovar, gv)
  ) %>%
  left_join(gtip, by = c("gv" = "Genomovar_Cluster"))

# Choose the arrow tip by priority 1 > 2 > 3 and record which rule applied (how).
F <- F %>%
  mutate(
    tip = case_when(
      best_dataset_genome %in% tr$tip.label ~ best_dataset_genome,
      !is.na(tip2) ~ tip2,
      TRUE ~ tip3
    ),
    how = case_when(
      best_dataset_genome %in% tr$tip.label ~ "nearest dataset genome",
      !is.na(tip2) ~ "closest of its 5 best-matching genomes that is in the tree",
      TRUE ~ "best-quality tip of its genomovar"
    )
  )

# ============================================================================
# Write Output
# ============================================================================

# Every strain must have a tip; print how many strains used each rule, then write the table.
stopifnot(!anyNA(F$tip))
cat("arrow target:", paste(names(table(F$how)), table(F$how), collapse = " | "), "\n")
write_csv(
  F %>% select(strain, source, group, status, genomovar, best_ANI, best_dataset_genome, arrow_tip = tip, arrow_target_how = how),
  file.path(out_dir, "strain_arrow_targets.csv")
)
