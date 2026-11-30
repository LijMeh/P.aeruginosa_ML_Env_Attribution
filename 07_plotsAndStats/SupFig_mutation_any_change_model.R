# ============================================================================
# Supplementary figure: Probability of any gene change per environment (mixed model)
# ============================================================================
# Estimated probability that a genome in each environment carries any change in the gene (amino-acid change, premature stop, frameshift, insertion, deletion or whole-gene deletion; contig splits count as a change).
# For the 15 most important features of each clade (the features named in
# Figure 3A), dots show the estimated probability per environment from a binomial
# mixed model (Mutated ~ Environment + (1 | Genomovar cluster)) with 95% confidence
# intervals; letters are compact letters of Tukey-adjusted pairwise comparisons
# (environments that share a letter do not differ, alpha = 0.05). Bold panel
# titles are features that differ from the PAO1 reference; regular titles are
# identical to it. Genes whose model could not be fitted are not drawn.
#
# Inputs (per clade, in 00_data/Figure_Processed_Data/Clade<A|B>/):
#   mutation_models.RDS         fitted mutation models (output of the mutation analysis)
#   shap_genes_annotated.csv, gene_names.csv, feature_label_class.csv
#                               used to select and style the 15 genes
# Outputs (in the figure directory):
#   SupFig_mutation_any_change_model_Clade<A|B>.png
# ============================================================================

# ---- Load Required Packages ----
suppressPackageStartupMessages({
  library(here)
  library(dplyr)
  library(tidyr)
  library(tibble)
  library(purrr)
  library(ggplot2)
  library(lme4)
  library(emmeans)
  library(multcompView)
  library(ggh4x)
})

# ---- Load configuration ----
source(here("00_R_configs", "config.R"))
source(here("00_R_configs", "00_color_palette.R"))
source(here("00_R_configs", "00_figure_helpers.R"))
source(here("00_R_configs", "00_mutation_panel_helpers.R"))
source(here("09_mutationCalling", "glmm_functions.R"))

# ---- Input and Output Paths ----
models_file <- function(clade) data_here("00_data", "Figure_Processed_Data", paste0("Clade", clade), "mutation_models.RDS")
output_png <- function(clade) fig_here(paste0("SupFig_mutation_any_change_model_Clade", clade, ".png"))

# ---- Parameters ----
analysis <- "any"       # which mutation analysis of the models to draw
n_genes <- 15          # features shown per clade
n_columns <- 5         # panels per row

# ---- Plot Each Clade ----
for (clade in clades) {

  models <- readRDS(models_file(clade))
  panel_units <- top_feature_units(clade, n_genes)
  panel_labels <- mutation_panel_labels(models, panel_units)
  results <- models$results[[analysis]]

  model_plot <- plot_mutation_probabilities_cld(
    glmer_results = results,
    genes = panel_units$unit,
    niche_colors = niche_colors,
    ncol = n_columns
  )
  p.mutation_model <- style_mutation_strips(model_plot$plot, panel_labels$bold, n_columns)

  n_panels <- n_distinct(model_plot$data$Gene_Label)
  ggsave(
    filename = output_png(clade),
    plot = p.mutation_model,
    width = max(4, 2.35 * min(n_columns, n_panels) + 0.4),
    height = max(3, 2.3 * ceiling(n_panels / n_columns) + 0.6),
    dpi = 300, limitsize = FALSE
  )
}
