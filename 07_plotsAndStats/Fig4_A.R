# ============================================================================
# Figure 4A: Phylogeny of the 47-strain experimental library
# ============================================================================
# Maximum-likelihood phylogeny of the experimental strains. Tips are colored by
# the environment the strain was isolated from (cystic fibrosis, acute non-CF
# human infection, environmental).
#
# Inputs (in 00_data/Figure_Processed_Data/Experimental_Phenotypes/):
#   experimental_metadata.csv   one row per strain (treeNames, Env, phenotypes)
#   experimental_tree.rds       phylogeny of the strains (ape "phylo" object)
# Outputs (in the figure directory):
#   Fig4A_tree.png              4.4 x 7 in
# ============================================================================

# ---- Load Required Packages ----
suppressPackageStartupMessages({
  library(here)
  library(dplyr)
  library(readr)
  library(ggplot2)
  library(ggtree)
})

# ---- Load configuration ----
source(here("00_R_configs", "config.R"))
source(here("00_R_configs", "00_color_palette.R"))

# ---- Input and Output Paths ----
input_dir <- data_here("00_data", "Figure_Processed_Data", "Experimental_Phenotypes")
metadata_file <- file.path(input_dir, "experimental_metadata.csv")
tree_file <- file.path(input_dir, "experimental_tree.rds")
output_file <- fig_here("Fig4A_tree.png")

# ---- Load Data ----
tree <- readRDS(tree_file)
strains <- read_csv(metadata_file, show_col_types = FALSE) %>%
  mutate(Env = recode(Env, "Non-CF Human Infection" = "Acute Human Infection")) %>%
  filter(treeNames %in% tree$tip.label) %>%
  select(treeNames, Env) %>%
  mutate(Env = factor(Env, names(experimental_colors)))
stopifnot(nrow(strains) == 47)

# ---- Plot ----
p.tree <- ggtree(tree, layout = "rectangular") %<+% as.data.frame(strains) +
  geom_tippoint(aes(color = Env), size = 2) +
  scale_color_manual(values = experimental_colors, breaks = names(experimental_colors), name = NULL) +
  geom_treescale(x = 0, y = -2, width = 0.001, linesize = .75, offset = 1, fontsize = 3) +
  theme(
    legend.position = "bottom",
    legend.text = element_text(size = 8),
    legend.margin = margin(0, 0, 0, 0),
    legend.box.margin = margin(-10, 0, 0, 0)
  ) +
  guides(color = guide_legend(nrow = 1, byrow = TRUE))

ggsave(output_file, p.tree, width = 4.4, height = 7, dpi = 300, bg = "white")
