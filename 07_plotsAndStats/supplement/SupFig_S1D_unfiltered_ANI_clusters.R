# ============================================================================
# Supplementary Figure S1D: environment diversity across all ANI clusters
# (Clade A and Clade B)
# ============================================================================
# Same analysis as Fig1_C.R, but every ANI group is shown regardless of its
# size (no minimum number of genomes per group). Genomes are grouped by average
# nucleotide identity (ANI) at five thresholds (99.33 to 99.99%). For each
# group, the number of different environments among its genomes is plotted (one
# dot per group, colored by the number of genomes in the group). The asterisk
# marks the group-size-weighted mean number of environments at each threshold.
#
# Inputs:
#   00_data/Figure_Processed_Data/ANI_Clusters/ANI_cluster_<threshold>_output.csv
#       genome-to-ANI-group assignments, one file per threshold
#   00_data/Figure_Processed_Data/Clade<A|B>/testTrainMetadata.csv
#       genome environment labels (columns Genome and Niche)
# Outputs (in the figure directory):
#   SupFig_S1D_unfiltered_ANI_clusters_CladeA.png/.pdf, ..._CladeB.png/.pdf   5 x 3.6 in
#   SupFig_S1D_unfiltered_ANI_clusters_Clade<A|B>_summary.csv   number of groups and
#       weighted mean number of environments per threshold
# Packages: dplyr, tidyr, stringr, ggplot2, purrr, here
# Run from the repository root:
#   Rscript 07_plotsAndStats/supplement/SupFig_S1D_unfiltered_ANI_clusters.R
# ============================================================================

# ============================================================================
# Packages and Paths
# ============================================================================
suppressPackageStartupMessages({
  library(here)
  library(dplyr)
  library(tidyr)
  library(stringr)
  library(ggplot2)
  library(purrr)
})
source(here("00_R_configs", "config.R"))

# ============================================================================
# Inputs: ANI Group Assignments and Genome Environment Labels
# ============================================================================
input_dir <- data_here("00_data", "Figure_Processed_Data")
ani_dir <- file.path(input_dir, "ANI_Clusters")
meta <- c(A = file.path(input_dir, "CladeA", "testTrainMetadata.csv"),
          B = file.path(input_dir, "CladeB", "testTrainMetadata.csv"))

# Metadata Niche label -> environment name shown in the figure (several spellings of the same niche are accepted;
# niches not listed become NA and those genomes are dropped).
niche_map <- c("Bronchiectasis" = "Bronchiectasis", "CF" = "Adult CF",
               "early.CF" = "Pediatric CF", "Early CF" = "Pediatric CF", "Early.CF" = "Pediatric CF",
               "Urinary" = "Urinary", "Gastrointestinal" = "Gastrointestinal", "Wound" = "Wound", "Blood" = "Blood",
               "Aquatic" = "Aquatic", "Ocean" = "Aquatic",
               "Hospital Environment" = "Hospital", "Hospital.Environment" = "Hospital",
               "Rectal/Feces" = "Fecal", "Rectal-Feces" = "Fecal", "Rectal.Feces" = "Fecal")

# ANI thresholds (percent) that are plotted; each has one ANI_cluster_<threshold>_output.csv file.
ani_keep <- c(99.33, 99.5, 99.75, 99.96, 99.99)

# Read one assignment file per threshold, name its group column after the threshold, and join all thresholds
# into one table with one row per genome.
ani_data <- ani_keep %>%
  map(~ {
    df <- read.csv(file.path(ani_dir, paste0("ANI_cluster_", .x, "_output.csv")), stringsAsFactors = FALSE)
    colnames(df)[2] <- as.character(.x)
    df
  }) %>%
  reduce(full_join, by = "Genome")

# ============================================================================
# Per Clade: Count Environments per ANI Group
# ============================================================================
for (cl in c("A", "B")) {

  # ---- Metadata for the clade, with genome IDs written with '_' to match the ANI tables ----
  md <- read.csv(meta[[cl]], stringsAsFactors = FALSE) %>%
    mutate(Genome_ID = str_replace_all(Genome, "\\.", "_"),
           Niche = recode(Niche, !!!niche_map, .default = NA_character_)) %>%
    filter(!is.na(Niche)) %>%
    select(Genome_ID, Niche)

  # ---- Long table: one row per genome and threshold, giving the ANI group of the genome at that threshold ----
  long <- left_join(md, ani_data, by = c("Genome_ID" = "Genome")) %>%
    pivot_longer(cols = matches("^\\d+\\.\\d+$"), names_to = "ANI_Cluster", values_to = "ANI_Value") %>%
    filter(!is.na(ANI_Value))   # no size filter

  # ---- S: one row per ANI group ----
  # num_unique_niches = number of distinct environments among its genomes
  # (capped at 9, the number of environment classes shown); group_size = number of genomes in the group.
  S <- long %>%
    group_by(ANI_Cluster, ANI_Value) %>%
    summarise(num_unique_niches = pmin(n_distinct(Niche), 9), group_size = n(), .groups = "drop")

  # ---- M: mean number of environments per threshold, weighted by group size ----
  M <- S %>%
    group_by(ANI_Cluster) %>%
    summarise(mean_niches = weighted.mean(num_unique_niches, group_size), .groups = "drop")

  # ---- Summary table: number of groups and weighted mean number of environments per threshold ----
  write.csv(
    S %>%
      count(ANI_Cluster, name = "clusters") %>%
      left_join(M, by = "ANI_Cluster"),
    fig_here(sprintf("SupFig_S1D_unfiltered_ANI_clusters_Clade%s_summary.csv", cl)),
    row.names = FALSE
  )

  # Fixed seed so the jitter of the dots is reproducible.
  set.seed(42)

  # ---- Plot ----
  # One jittered dot per group, coloured by group size on a log scale (values above 1000 are shown in the darkest colour);
  # black asterisks mark the weighted mean per threshold.
  p <- ggplot(S, aes(ANI_Cluster, num_unique_niches)) +
    geom_jitter(aes(color = group_size), width = 0.2, alpha = 0.8) +
    scale_color_gradientn(colors = c("#F3E8F0", "#CFA3C2", "#9A4F7F", "#914174", "#883268"),
                          trans = "log10", limits = c(1, 1000), oob = scales::squish,
                          breaks = c(1, 10, 100, 1000), labels = c("1", "10", "100", "1000"),
                          name = "Samples in group") +
    guides(color = guide_colorbar(barwidth = 0.8, barheight = 4)) +
    geom_point(data = M, aes(ANI_Cluster, mean_niches), color = "black", shape = 8, size = 2, stroke = 1,
               inherit.aes = FALSE) +
    scale_y_continuous(breaks = 1:9) +
    coord_cartesian(ylim = c(0.7, 9.3)) +
    labs(x = "ANI Cluster", y = "Number of Environments") +
    theme_minimal() +
    theme(axis.text.x = element_text(angle = 30, vjust = 1, hjust = 1, size = 8),
          axis.title.x = element_text(margin = margin(t = 15)))

  # ---- Save (PNG and PDF) ----
  ggsave(fig_here(sprintf("SupFig_S1D_unfiltered_ANI_clusters_Clade%s.png", cl)), p, width = 5, height = 3.6, dpi = 300, bg = "white")
  ggsave(fig_here(sprintf("SupFig_S1D_unfiltered_ANI_clusters_Clade%s.pdf", cl)), p, width = 5, height = 3.6, bg = "white")
}
