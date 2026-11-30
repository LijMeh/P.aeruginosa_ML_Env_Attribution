# ============================================================================
# Figure 4C: Principal component analysis of the strain phenotypes
# ============================================================================
# Principal component analysis (PCA) of the three standardized phenotypes
# (elastase production, biofilm formation, growth rate) of the 47 strains. Points
# are strains colored by environment; arrows show the loading of each phenotype
# on the first two components (longer arrows = stronger influence). Axis labels
# give the share of the variation captured by each component.
#
# Inputs (in 00_data/Figure_Processed_Data/Experimental_Phenotypes/):
#   experimental_metadata.csv   one row per strain (treeNames, Env, phenotypes)
#   experimental_tree.rds       phylogeny of the strains (used to select the 47 strains)
# Outputs (in the figure directory):
#   Fig4C_pca.png               6.6 x 3.9 in
# ============================================================================

# ---- Load Required Packages ----
suppressPackageStartupMessages({
  library(here)
  library(dplyr)
  library(readr)
  library(ggplot2)
})

# ---- Load configuration ----
source(here("00_R_configs", "config.R"))
source(here("00_R_configs", "00_color_palette.R"))

# ---- Input and Output Paths ----
input_dir <- data_here("00_data", "Figure_Processed_Data", "Experimental_Phenotypes")
metadata_file <- file.path(input_dir, "experimental_metadata.csv")
tree_file <- file.path(input_dir, "experimental_tree.rds")
output_file <- fig_here("Fig4C_pca.png")

# ---- Parameters ----
phenotypes <- c("Elastase Production", "Biofilm Fraction", "Growth Rate")
arrow_labels <- c("Elastase\nproduction", "Biofilm\nfraction", "Growth\nrate")
arrow_scale <- 3       # loadings are multiplied by this for display

# ---- Load Data ----
tree <- readRDS(tree_file)
strains <- read_csv(metadata_file, show_col_types = FALSE) %>%
  mutate(Env = recode(Env, "Non-CF Human Infection" = "Acute Human Infection")) %>%
  filter(treeNames %in% tree$tip.label) %>%
  select(treeNames, Env, all_of(phenotypes)) %>%
  mutate(Env = factor(Env, names(experimental_colors)))
stopifnot(nrow(strains) == 47, !anyNA(strains[phenotypes]))

# ---- PCA ----
pca <- prcomp(strains[, phenotypes], scale. = TRUE)
variance_explained <- 100 * pca$sdev^2 / sum(pca$sdev^2)
scores <- data.frame(pca$x, Env = strains$Env)
loadings <- data.frame(Feature = arrow_labels, PC1 = pca$rotation[, 1], PC2 = pca$rotation[, 2])

# ---- Plot ----
p.pca <- ggplot(scores, aes(PC1, PC2, color = Env)) +
  geom_point(size = 2.6) +
  scale_color_manual(values = experimental_colors, guide = "none") +
  geom_segment(
    data = loadings,
    aes(x = 0, y = 0, xend = PC1 * arrow_scale, yend = PC2 * arrow_scale),
    arrow = arrow(length = unit(.2, "cm")), color = "black", inherit.aes = FALSE
  ) +
  geom_text(
    data = loadings,
    aes(x = PC1 * arrow_scale * 1.15, y = PC2 * arrow_scale * 1.15, label = Feature),
    color = "black", size = 3, inherit.aes = FALSE
  ) +
  xlim(-3, 4) +
  ylim(-3, 4) +
  labs(
    x = sprintf("PC1 (%.1f%%)", variance_explained[1]),
    y = sprintf("PC2 (%.1f%%)", variance_explained[2])
  ) +
  theme_minimal(base_size = 9)

ggsave(output_file, p.pca, width = 6.6, height = 7 - 7 / 2.25, dpi = 300, bg = "white")
