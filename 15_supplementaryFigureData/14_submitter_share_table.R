# ============================================================================
# Submitter shares per environment (input of Supplementary Figure S4B)
# ============================================================================
# For each clade and environment, the genomes of the training pool are ranked by
# submitter; the five largest submitters (top1 to top5) and all remaining
# submitters ("all others") each give a share of the environment's genomes.
#
# Inputs (in 00_data/Figure_Processed_Data/Supplement/submitter_composition/,
# written by 13_pool_class_submitter_tables.py):
#   pool_class_submitter_A.csv, pool_class_submitter_B.csv   cls, submitter, n
# Output (same folder):
#   submitter_shares.csv   clade, cls (environment), who, n, tot, share
# Packages: here, dplyr, readr
# Run from anywhere inside the repository: Rscript 15_supplementaryFigureData/14_submitter_share_table.R
# ============================================================================

# ---- Load Required Packages ----
suppressPackageStartupMessages({
  library(here)
  library(dplyr)
  library(readr)
})

# ---- Load configuration ----
source(here("00_R_configs", "config.R"))

# ---- Input and Output Paths ----
data_dir <- data_here("00_data", "Figure_Processed_Data", "Supplement", "submitter_composition")

# ---- Share of the five largest submitters and of all others ----
P <- bind_rows(lapply(c("A", "B"), function(c) {
  read_csv(file.path(data_dir, paste0("pool_class_submitter_", c, ".csv")), show_col_types = FALSE) %>%
    mutate(clade = paste("Clade", c))
}))
P <- P %>%
  group_by(clade, cls) %>%
  arrange(desc(n), .by_group = TRUE) %>%
  mutate(rk = row_number(), tot = sum(n), who = ifelse(rk <= 5, paste0("top", rk), "all others")) %>%
  group_by(clade, cls, who) %>%
  summarise(n = sum(n), tot = first(tot), .groups = "drop") %>%
  mutate(share = n / tot)
write_csv(P, file.path(data_dir, "submitter_shares.csv"))
