# ============================================================================
# Figure 1C: Number of environments represented in groups of near-identical
# genomes
# ============================================================================
# Genomes are grouped by average nucleotide identity (ANI) at five thresholds.
# For each group with at least nine labeled genomes, the number of different
# environments among its genomes is plotted (one dot per group, colored by the
# number of genomes in the group). The asterisk marks the group-size-weighted
# mean number of environments at each threshold.
#
# Inputs:
#   00_data/Figure_Processed_Data/ANI_Clusters/ANI_cluster_<threshold>_output.csv
#       genome-to-ANI-group assignments, one file per threshold
#   00_data/Figure_Processed_Data/Clade<A|B>/testTrainMetadata.csv
#       genome environment labels (columns Genome and Niche)
# Outputs (in the figure directory):
#   Fig1C_ani_environment_diversity_CladeA.png, ..._CladeB.png   4 x 3 in
# ============================================================================

# ---- Load Required Packages ----
suppressPackageStartupMessages({
  library(here)
  library(dplyr)
  library(tidyr)
  library(stringr)
  library(ggplot2)
  library(purrr)
})

# ---- Load configuration ----
source(here("00_R_configs", "config.R"))
source(here("00_R_configs", "00_figure_helpers.R"))

# ---- Input and Output Paths ----
input_dir <- data_here("00_data", "Figure_Processed_Data")
ani_dir <- file.path(input_dir, "ANI_Clusters")
metadata_file <- function(clade) file.path(input_dir, paste0("Clade", clade), "testTrainMetadata.csv")
output_file <- function(clade) fig_here(paste0("Fig1C_ani_environment_diversity_Clade", clade, ".png"))

# ---- Parameters ----
ani_thresholds <- c(99.33, 99.5, 99.75, 99.96, 99.99)
min_group_size <- 9

# ---- Load ANI Group Assignments (all thresholds) ----
ani_data <- ani_thresholds %>%
  map(~ {
    df <- read.csv(file.path(ani_dir, paste0("ANI_cluster_", .x, "_output.csv")), stringsAsFactors = FALSE)
    colnames(df)[2] <- as.character(.x)
    df
  }) %>%
  reduce(full_join, by = "Genome")

# ---- Plot Each Clade ----
for (clade in clades) {

  # Genomes of the clade with their environment (nine classes)
  metadata <- read.csv(metadata_file(clade), stringsAsFactors = FALSE) %>%
    mutate(Genome_ID = str_replace_all(Genome, "\\.", "_"), Niche = remap_niches(Niche)) %>%
    filter(!is.na(Niche)) %>%
    select(Genome_ID, Niche)

  # Long table: one row per genome and ANI threshold, keeping groups of >= 9 genomes
  ani_long <- left_join(metadata, ani_data, by = c("Genome_ID" = "Genome")) %>%
    pivot_longer(
      cols = matches("^\\d+\\.\\d+$"),
      names_to = "ANI_Cluster",
      values_to = "ANI_Value"
    ) %>%
    filter(!is.na(ANI_Value)) %>%
    add_count(ANI_Cluster, ANI_Value, name = "value_count") %>%
    filter(value_count >= min_group_size) %>%
    select(-value_count)

  # Number of environments and number of genomes per ANI group
  ani_summary <- ani_long %>%
    group_by(ANI_Cluster, ANI_Value) %>%
    summarise(
      num_unique_niches = pmin(n_distinct(Niche), 9),
      group_size = n(),
      .groups = "drop"
    )

  # Group-size-weighted mean per threshold
  ani_mean_points <- ani_summary %>%
    group_by(ANI_Cluster) %>%
    summarise(
      mean_niches = weighted.mean(num_unique_niches, group_size),
      .groups = "drop"
    )

  # ---- Plot ----
  set.seed(42)  # fixed seed for the horizontal jitter
  p.ani_env <- ggplot(ani_summary, aes(x = ANI_Cluster, y = num_unique_niches)) +
    geom_jitter(aes(color = group_size), width = 0.2, alpha = 0.8) +
    scale_color_gradientn(
      colors = c("#F3E8F0", "#CFA3C2", "#9A4F7F", "#914174", "#883268"),
      trans = "log10",
      limits = c(10, 1000),
      oob = scales::squish,
      breaks = c(10, 25, 50, 100, 500),
      labels = c("10", "25", "50", "100", "500"),
      name = "Samples in group"
    ) +
    guides(color = guide_colorbar(barwidth = 0.8, barheight = 4)) +
    geom_point(
      data = ani_mean_points,
      aes(x = ANI_Cluster, y = mean_niches),
      color = "black",
      shape = 8,
      size = 2,
      stroke = 1,
      inherit.aes = FALSE
    ) +
    scale_y_continuous(breaks = 1:9, limits = c(1, 9)) +
    labs(x = "ANI Cluster", y = "Number of Environments") +
    theme_minimal() +
    theme(
      axis.text.x = element_text(angle = 30, vjust = 1, hjust = 1, size = 8),
      axis.title.x = element_text(margin = margin(t = 15))
    )

  ggsave(
    filename = output_file(clade),
    plot = p.ani_env,
    width = 4,
    height = 3,
    dpi = 300
  )
}
