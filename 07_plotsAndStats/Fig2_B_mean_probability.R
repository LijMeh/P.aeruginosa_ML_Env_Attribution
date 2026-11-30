# ============================================================================
# Figure 2B: Mean predicted probability of each environment, by true environment
# ============================================================================
# For the test genomes of each true environment, the bars show the mean
# probability the final model assigned to every environment.
#
# Inputs (per clade, in 00_data/Figure_Processed_Data/Clade<A|B>/):
#   final_model/final_model_raw_probs.csv   predicted probability per genome and environment
#   testTrainMetadata.csv                   true environment of every genome (columns Genome, Niche)
# Outputs (in the figure directory):
#   Fig2B_mean_probability_CladeA.png, ..._CladeB.png   8 x 4 in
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
output_file <- function(clade) fig_here(paste0("Fig2B_mean_probability_Clade", clade, ".png"))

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

  # Mean probability of each environment among the genomes of each true environment
  plot_data <- probs_long %>%
    left_join(metadata, by = "Genome_IDs") %>%
    group_by(Focal_Env, Env) %>%
    summarise(Mean_Prob = mean(Probability), .groups = "drop") %>%
    mutate(
      Env = factor(Env, levels = niche_order),
      Focal_Env = factor(Focal_Env, levels = niche_order)
    )

  p.mean_probability <- ggplot(plot_data, aes(x = Focal_Env, y = Mean_Prob, fill = Env)) +
    geom_col(position = "dodge") +
    scale_fill_manual(values = niche_colors) +
    labs(x = "Actual Environment", y = "Mean Probability", fill = "Evaluated Environment") +
    theme_minimal() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
    theme(
      legend.position = "right",
      axis.text = element_text(size = 10),
      axis.title = element_text(size = 10)
    )

  ggsave(
    filename = output_file(clade),
    plot = p.mean_probability,
    width = 8,
    height = 4,
    dpi = 300
  )
}
