# ============================================================================
# Supplementary figure: Observed share of genomes with a loss-of-function gene
# ============================================================================
# For the 15 most important features of each clade (the features named in
# Figure 3A), bars show the observed share of genomes in each environment whose
# gene carries a loss-of-function change (no function: premature stop, frameshift,
# deletion, insertion or disruption). No model is used. Bold panel titles are
# features that differ from the PAO1 reference; regular titles are identical to it.
#
# Inputs (per clade, in 00_data/Figure_Processed_Data/Clade<A|B>/):
#   mutation_models.RDS         mutation models and the per-genome calls they were fitted to
#   shap_genes_annotated.csv, gene_names.csv, feature_label_class.csv
#                               used to select and style the 15 genes
# Outputs (in the figure directory):
#   SupFig_mutation_loss_of_function_observed_Clade<A|B>.png
# ============================================================================

# ---- Load Required Packages ----
suppressPackageStartupMessages({
  library(here)
  library(dplyr)
  library(tidyr)
  library(tibble)
  library(ggplot2)
  library(ggh4x)
})

# ---- Load configuration ----
source(here("00_R_configs", "config.R"))
source(here("00_R_configs", "00_color_palette.R"))
source(here("00_R_configs", "00_figure_helpers.R"))
source(here("00_R_configs", "00_mutation_panel_helpers.R"))

# ---- Input and Output Paths ----
models_file <- function(clade) data_here("00_data", "Figure_Processed_Data", paste0("Clade", clade), "mutation_models.RDS")
output_png <- function(clade) fig_here(paste0("SupFig_mutation_loss_of_function_observed_Clade", clade, ".png"))

# ---- Parameters ----
n_genes <- 15          # features shown per clade
n_columns <- 5         # panels per row

# ---- Plot Each Clade ----
for (clade in clades) {

  models <- readRDS(models_file(clade))
  panel_units <- top_feature_units(clade, n_genes)
  panel_labels <- mutation_panel_labels(models, panel_units)

  # Share of genomes with no function per gene and environment
  observed <- models$input_any %>%
    mutate(Gene_Label = Gene.Name) %>%
    filter(Gene_Label %in% panel_labels$all | gene %in% panel_units$unit) %>%
    group_by(Gene_Label, Niche) %>%
    summarise(
      Total = n(),
      Mutated = sum(Mut_Status == "No function", na.rm = TRUE),
      Mutation_Rate = Mutated / Total,
      .groups = "drop"
    ) %>%
    mutate(
      Gene_Label = factor(Gene_Label, levels = intersect(panel_labels$all, unique(Gene_Label))),
      Niche = factor(Niche, levels = niche_order)
    )

  p.observed_lof <- ggplot(observed, aes(x = Niche, y = Mutation_Rate, fill = Niche)) +
    geom_col(width = 0.75, color = "white", linewidth = 0.2) +
    facet_wrap(~ Gene_Label, ncol = n_columns) +
    scale_fill_manual(values = niche_colors, drop = FALSE) +
    scale_y_continuous(labels = scales::percent_format(accuracy = 1), limits = c(0, 1), expand = expansion(mult = c(0, 0.05))) +
    labs(x = "Environment", y = "Observed loss-of-function rate") +
    theme_bw(base_size = 11) +
    theme(
      axis.text.x = element_text(angle = 35, hjust = 1),
      legend.position = "none",
      panel.grid.minor = element_blank(),
      strip.text = element_text(face = "bold")
    )

  n_panels <- n_distinct(observed$Gene_Label)
  ggsave(
    filename = output_png(clade),
    plot = p.observed_lof,
    width = max(4, 2.35 * min(n_columns, n_panels) + 0.4),
    height = max(3, 2.3 * ceiling(n_panels / n_columns) + 0.6),
    dpi = 300, limitsize = FALSE
  )
}
