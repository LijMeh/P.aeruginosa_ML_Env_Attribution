# ============================================================================
# Figure 4B: Phenotypes of the experimental strains by environment
# ============================================================================
# Elastase production, biofilm formation and growth rate of the 47 strains, one
# panel per phenotype. Boxes show the median and interquartile range and dots
# show individual strains. The p-value above each panel is from a phylogenetic
# generalized least-squares test of environment (Benjamini-Hochberg adjusted
# value in parentheses). Brackets mark pairwise differences between environments
# with a Tukey-adjusted p < 0.05.
#
# Inputs (in 00_data/Figure_Processed_Data/Experimental_Phenotypes/):
#   experimental_metadata.csv   one row per strain (treeNames, Env, phenotypes)
#   experimental_tree.rds       phylogeny of the strains (used to select the 47 strains)
#   pgls_env_tests.csv          phylogenetic test of environment per phenotype
#   pgls_pairwise.csv           Tukey-adjusted pairwise contrasts per phenotype
# Outputs (in the figure directory):
#   Fig4B_phenotype_boxplots.png   6.6 x 3.1 in
# ============================================================================

# ---- Load Required Packages ----
suppressPackageStartupMessages({
  library(here)
  library(dplyr)
  library(readr)
  library(ggplot2)
  library(patchwork)
})

# ---- Load configuration ----
source(here("00_R_configs", "config.R"))
source(here("00_R_configs", "00_color_palette.R"))

# ---- Input and Output Paths ----
input_dir <- data_here("00_data", "Figure_Processed_Data", "Experimental_Phenotypes")
metadata_file <- file.path(input_dir, "experimental_metadata.csv")
tree_file <- file.path(input_dir, "experimental_tree.rds")
tests_file <- file.path(input_dir, "pgls_env_tests.csv")
pairwise_file <- file.path(input_dir, "pgls_pairwise.csv")
output_file <- fig_here("Fig4B_phenotype_boxplots.png")

# ---- Parameters ----
phenotypes <- c("Elastase Production", "Biofilm Fraction", "Growth Rate")
axis_labels <- c("Elastase production (A495/OD600)", "Biofilm fraction", "Growth rate (1/h)")
group_labels <- c("CF", "Acute", "Environ.")

# ---- Load Data ----
tree <- readRDS(tree_file)
strains <- read_csv(metadata_file, show_col_types = FALSE) %>%
  mutate(Env = recode(Env, "Non-CF Human Infection" = "Acute Human Infection")) %>%
  filter(treeNames %in% tree$tip.label) %>%
  select(treeNames, Env, all_of(phenotypes)) %>%
  mutate(Env = factor(Env, names(experimental_colors)))
stopifnot(nrow(strains) == 47, !anyNA(strains[phenotypes]))

tests <- read_csv(tests_file, show_col_types = FALSE) %>%
  filter(model == "lambda", !grepl("sqrt", phenotype))
pairwise <- read_csv(pairwise_file, show_col_types = FALSE)

environments <- names(experimental_colors)
panel_titles <- setNames(sprintf("PGLS p = %.3f (BH %.3f)", tests$p, tests$p_BH_primary), tests$phenotype)
counts <- table(strains$Env)
x_labels <- setNames(sprintf("%s\n(n=%d)", group_labels, as.integer(counts[environments])), environments)

# ---- One Panel per Phenotype ----
make_panel <- function(i) {
  phenotype <- phenotypes[i]
  top <- max(strains[[phenotype]])
  value_range <- diff(range(strains[[phenotype]]))

  # Brackets for pairwise contrasts with Tukey-adjusted p < 0.05
  brackets <- pairwise %>%
    filter(phenotype == !!phenotype, p.value < 0.05) %>%
    mutate(
      a = match(sub(" - .*", "", contrast), environments),
      b = match(sub(".* - ", "", contrast), environments),
      y = top + value_range * (.07 + .1 * row_number()),
      label = sprintf("p = %.3f", p.value)
    )

  bracket_layers <- if (nrow(brackets)) {
    list(
      geom_segment(data = brackets, aes(x = a, xend = b, y = y, yend = y), inherit.aes = FALSE, linewidth = .4),
      geom_segment(data = brackets, aes(x = a, xend = a, y = y, yend = y - value_range * .03), inherit.aes = FALSE, linewidth = .4),
      geom_segment(data = brackets, aes(x = b, xend = b, y = y, yend = y - value_range * .03), inherit.aes = FALSE, linewidth = .4),
      geom_text(data = brackets, aes(x = (a + b) / 2, y = y, label = label), inherit.aes = FALSE, vjust = -.4, size = 2.6)
    )
  } else {
    NULL
  }

  ggplot(strains, aes(x = Env, y = .data[[phenotype]], fill = Env)) +
    bracket_layers +
    geom_boxplot(aes(color = Env), alpha = .1, width = .6, outlier.shape = NA, linewidth = .6) +
    geom_point(aes(color = Env), position = position_jitter(width = .12, height = 0, seed = 1), size = 1.4, alpha = .9) +
    scale_fill_manual(values = experimental_colors, guide = "none") +
    scale_color_manual(values = experimental_colors, guide = "none") +
    scale_x_discrete(labels = x_labels) +
    scale_y_continuous(expand = expansion(mult = c(.05, .14))) +
    labs(x = NULL, y = axis_labels[i], title = panel_titles[[phenotype]]) +
    theme_minimal(base_size = 8.5) +
    theme(
      plot.title = element_text(size = 7.5, hjust = 0),
      panel.grid.minor = element_blank(),
      panel.grid.major.x = element_blank()
    )
}

# ---- Combine and Save ----
p.boxplots <- make_panel(1) | make_panel(2) | make_panel(3)

ggsave(output_file, p.boxplots, width = 6.6, height = 7 / 2.25, dpi = 300, bg = "white")
