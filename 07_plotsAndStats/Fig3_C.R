# ============================================================================
# Figure 3C: Share of genomes with a changed gene, per environment
# ============================================================================
# For the 15 most important features of each clade (the features named in
# Figure 3A), bars show the observed share of genomes in each environment whose
# gene differs from the reference (any change in function, including loss of
# function; contig splits count as changed), with Wilson 95% intervals. The
# letters are the compact letters of a binomial mixed model
# (Mutated ~ Environment + (1 | Genomovar cluster)) with Tukey-adjusted pairwise
# comparisons: environments that share a letter do not differ (alpha = 0.05).
# Bold panel titles are features that differ from the PAO1 reference; regular
# titles are identical to it.
#
# Inputs (per clade, in 00_data/Figure_Processed_Data/Clade<A|B>/):
#   mutation_models.RDS         fitted mutation models (output of the mutation analysis)
#   shap_genes_annotated.csv, gene_names.csv, feature_label_class.csv
#                               used to select and style the 15 genes
# Outputs (in the figure directory):
#   Fig3C_observed_change_Clade<A|B>.png            12 x 6 in
#   Fig3C_observed_change_Clade<A|B>_counts.csv     counts, shares, intervals and letters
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
output_png <- function(clade) fig_here(paste0("Fig3C_observed_change_Clade", clade, ".png"))
output_counts <- function(clade) fig_here(paste0("Fig3C_observed_change_Clade", clade, "_counts.csv"))

# ---- Parameters ----
n_genes <- 15          # features shown per clade
n_columns <- 5         # panels per row
fig_width <- 12        # inches
fig_height <- 6        # inches

# Wilson score interval for a proportion
wilson_interval <- function(k, n, z = 1.96) {
  p <- k / n
  denominator <- 1 + z^2 / n
  center <- (p + z^2 / (2 * n)) / denominator
  half_width <- z * sqrt(p * (1 - p) / n + z^2 / (4 * n^2)) / denominator
  tibble(lo = pmax(0, center - half_width), hi = pmin(1, center + half_width))
}

# ---- Plot Each Clade ----
for (clade in clades) {

  models <- readRDS(models_file(clade))
  panel_units <- top_feature_units(clade, n_genes)
  panel_labels <- mutation_panel_labels(models, panel_units)

  # Compact letters of the mixed model (any change, contig splits counted as changed)
  model_plot <- plot_mutation_probabilities_cld(
    glmer_results = models$results[["any"]],
    genes = panel_units$unit,
    niche_colors = niche_colors,
    ncol = n_columns
  )
  letters_table <- model_plot$data %>%
    transmute(gene = as.character(Gene), Gene_Label = as.character(Gene_Label), Niche = as.character(Niche), letter = CLD)

  # Observed share of genomes with a changed gene (any status other than functional)
  observed <- models$input_any %>%
    filter(gene %in% panel_units$unit) %>%
    group_by(gene, Niche) %>%
    summarise(genomes = n(), changed = sum(Mut_Status != "Functional"), .groups = "drop") %>%
    mutate(share = changed / genomes) %>%
    bind_cols(wilson_interval(.$changed, .$genomes))

  bar_data <- observed %>%
    mutate(Niche = as.character(Niche)) %>%
    inner_join(letters_table, by = c("gene", "Niche")) %>%
    mutate(
      Niche = factor(Niche, niche_order),
      Gene_Label = factor(Gene_Label, levels = unique(letters_table$Gene_Label[match(panel_units$unit, letters_table$gene)]))
    )

  # ---- Plot ----
  p.mutation_bars <- ggplot(bar_data, aes(Niche, share, fill = Niche)) +
    geom_col(width = 0.78) +
    geom_errorbar(aes(ymin = lo, ymax = hi), width = 0.25, linewidth = 0.35, color = "gray20") +
    geom_text(aes(y = pmin(1, hi + 0.02), label = letter), color = "black", size = 3.6, vjust = 0) +
    scale_y_continuous(
      limits = c(0, 1), breaks = c(0, 0.5, 1),
      labels = scales::percent_format(accuracy = 1),
      expand = expansion(mult = c(0, 0.13))
    ) +
    scale_fill_manual(values = niche_colors, drop = FALSE, name = NULL) +
    labs(x = NULL, y = "Mutations per environment") +
    theme_bw(base_size = 13) +
    guides(fill = guide_legend(nrow = 1, override.aes = list(size = 3))) +
    theme(
      axis.text.x = element_blank(),
      axis.ticks.x = element_blank(),
      panel.grid.minor = element_blank(),
      panel.grid.major.x = element_blank(),
      panel.spacing = unit(0.5, "lines"),
      strip.text = element_text(size = 12, margin = margin(2, 0, 2, 0)),
      legend.position = "bottom",
      legend.text = element_text(size = 11),
      legend.key.size = unit(0.45, "cm"),
      legend.margin = margin(0, 0, 0, 0),
      legend.box.margin = margin(-4, 0, 0, 0),
      axis.title.y = element_text(size = 13),
      plot.margin = margin(4, 6, 2, 4)
    )
  p.mutation_bars <- style_mutation_strips(p.mutation_bars, panel_labels$bold, n_columns)

  ggsave(output_png(clade), p.mutation_bars, width = fig_width, height = fig_height, dpi = 300, limitsize = FALSE)

  # Source data of the panel
  write.csv(
    bar_data %>% transmute(
      gene, label = as.character(Gene_Label), environment = as.character(Niche),
      genomes, changed, share = round(share, 4),
      wilson_low = round(lo, 4), wilson_high = round(hi, 4), model_letter = letter
    ),
    output_counts(clade), row.names = FALSE
  )
}
