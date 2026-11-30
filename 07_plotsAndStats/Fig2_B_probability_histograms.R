# ============================================================================
# Figure 2B: Distribution of predicted probabilities, by true environment
# ============================================================================
# One panel per true environment. Each histogram shows how the probabilities the
# final model assigned to one environment are distributed among the test genomes
# of that true environment.
#
# Inputs (per clade, in 00_data/Figure_Processed_Data/Clade<A|B>/):
#   final_model/final_model_raw_probs.csv   predicted probability per genome and environment
#   testTrainMetadata.csv                   true environment of every genome (columns Genome, Niche)
# Outputs (in the figure directory):
#   Fig2B_probability_histograms_CladeA.png, ..._CladeB.png   12 x 10 in
# ============================================================================

# ---- Load Required Packages ----
suppressPackageStartupMessages({
  library(here)
  library(dplyr)
  library(tidyr)
  library(stringr)
  library(ggplot2)
})

# ---- Load configuration ----
source(here("00_R_configs", "config.R"))
source(here("00_R_configs", "00_color_palette.R"))
source(here("00_R_configs", "00_figure_helpers.R"))

# ---- Input and Output Paths ----
clade_dir <- function(clade) data_here("00_data", "Figure_Processed_Data", paste0("Clade", clade))
probabilities_file <- function(clade) file.path(clade_dir(clade), "final_model", "final_model_raw_probs.csv")
metadata_file <- function(clade) file.path(clade_dir(clade), "testTrainMetadata.csv")
output_file <- function(clade) fig_here(paste0("Fig2B_probability_histograms_Clade", clade, ".png"))

# ---- Plot Each Clade ----
for (clade in clades) {

  # Predicted probability for every test genome and environment
  probs_long <- read.csv(probabilities_file(clade), check.names = FALSE) %>%
    pivot_longer(cols = -Genome_IDs, names_to = "Env", values_to = "Probability") %>%
    mutate(Env = remap_niches(Env))

  # True environment of every genome
  metadata <- read.csv(metadata_file(clade)) %>%
    mutate(Genome_IDs = str_replace_all(Genome, "\\.", "_"), Focal_Env = remap_niches(Niche)) %>%
    filter(!is.na(Focal_Env)) %>%
    select(Genome_IDs, Focal_Env)

  probs_summary <- probs_long %>%
    left_join(metadata, by = "Genome_IDs") %>%
    mutate(
      Env = factor(Env, levels = niche_order),
      Focal_Env = factor(Focal_Env, levels = niche_order)
    )

  p.prob_dist <- ggplot(probs_summary, aes(x = Probability, fill = Env)) +
    geom_histogram(position = "dodge", bins = 10, alpha = 1) +
    facet_wrap(~Focal_Env, ncol = 3, scales = "free_y") +
    scale_fill_manual(values = niche_colors) +
    labs(
      x = "Probability",
      y = "Frequency",
      fill = "Environment",
      title = "Probability Distributions by Focal Environment"
    ) +
    theme_minimal() +
    theme(
      axis.text = element_text(size = 9),
      axis.title = element_text(size = 10),
      strip.text = element_text(size = 10, face = "bold")
    )

  ggsave(
    filename = output_file(clade),
    plot = p.prob_dist,
    width = 12,
    height = 10,
    dpi = 300
  )
}
