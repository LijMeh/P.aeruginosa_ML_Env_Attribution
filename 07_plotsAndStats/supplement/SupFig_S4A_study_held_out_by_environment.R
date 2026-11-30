# ============================================================================
# Supplementary Figure S4A: genomes of every environment from one study held
# out, and the part of the study effect that is explained by relatedness
# ============================================================================
# One row per environment (Clade A, final 674-gene model), pooled over all tested
# study folds of that environment.
#   Dark grey diamond = share of the held-out genomes called correctly when the
#     whole study (all its genomes) is withheld from training.
#   Dark purple dot (and bar) = random genomes withheld: 5 control folds of random
#     genomes (close relatives stay in training; bar = range of the 5 draws).
#   Light purple dot (and bar) = phylogenetically matched withholding: 5 control
#     folds that withhold whole clone clusters (near-identical genomes) with the
#     same number of genomes per environment as the study fold (no near-identical
#     relatives of the held-out genomes remain in training).
# Dark purple to light purple = effect of removing relatives from training; light
# purple to diamond = what remains for the study. The label at right gives the
# share of the gap (random genomes minus study withheld) due to relatedness.
# Bronchiectasis and Fecal, with fewer than three study folds of 10 or more
# genomes, are not plotted (their values are in the data file). Per-study values
# are in Supplementary Dataset S1, Sheets 3f and 3g.
#
# Input:
#   00_data/Figure_Processed_Data/Supplement/study_holdout/study_holdout_by_environment.csv
#       made by 15_supplementaryFigureData/12_study_holdout_by_environment_table.py
#       (columns are described in that script). The pooled rows (pooled == TRUE)
#       are drawn; the study rows give the number of folds and genomes.
# Outputs (in the figure directory):
#   SupFig_S4A_study_held_out_by_environment.png (300 dpi) and .pdf, 8.6 x 3.3 in
# Packages: here, dplyr, readr, ggplot2, tidyr, scales
# Run from anywhere inside the repository:
#   Rscript 07_plotsAndStats/supplement/SupFig_S4A_study_held_out_by_environment.R
# Optional arguments: data file, output file stem, output folder, label of the
#   study marker, label of the phylogenetically matched control.
# ============================================================================

# ============================================================================
# Load Packages and Configuration
# ============================================================================

# ---- Load Required Packages ----
suppressPackageStartupMessages({
  library(here)
  library(dplyr)
  library(readr)
  library(ggplot2)
  library(tidyr)
})

# ---- Load configuration ----
source(here("00_R_configs", "config.R"))

# ============================================================================
# Arguments and Load Data
# ============================================================================

# ---- Optional command-line arguments (defaults used when omitted) ----
args <- commandArgs(TRUE)
data_file <- if (length(args) >= 1) args[1] else
  data_here("00_data", "Figure_Processed_Data", "Supplement", "study_holdout", "study_holdout_by_environment.csv")
out_stem <- if (length(args) >= 2) args[2] else "SupFig_S4A_study_held_out_by_environment"
out_dir <- if (length(args) >= 3) args[3] else NULL
out_file <- function(ext) {
  if (is.null(out_dir)) return(fig_here(paste0(out_stem, ext)))
  dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
  file.path(out_dir, paste0(out_stem, ext))
}
lab_study <- if (length(args) >= 4) args[4] else "Study withheld"
lab_phylo <- if (length(args) >= 5) args[5] else "Phylogenetically matched withholding"
lab_random <- "Random genomes withheld"

# ---- Marker colours ----
col_random <- "#883268"
col_phylo <- "#cfa3c2"
col_study <- "#2B2B2B"

# ---- Load the table and set the environment order ----
d <- read_csv(data_file, show_col_types = FALSE)
env_order <- c("Adult CF", "Urinary", "Wound", "Blood", "Aquatic", "Hospital",
               "Pediatric CF", "Bronchiectasis", "Fecal")

# ============================================================================
# Prepare the Plot Data
# ============================================================================

# ---- Folds and genomes per environment (study rows) and pooled rows ----
cnt <- d %>%
  filter(!pooled) %>%
  group_by(environment) %>%
  summarise(k = n(), N = sum(genomes_held_out), k10 = sum(genomes_held_out >= 10), .groups = "drop")
p <- d %>%
  filter(pooled) %>%
  left_join(cnt, by = "environment") %>%
  mutate(share = (random_genomes_mean - phylo_matched_mean) / (random_genomes_mean - recall_study_withheld),
         thin = k10 < 3,
         ylab = sprintf("%s\n%d folds, %s genomes", environment, k, format(N, big.mark = ",")),
         note = ifelse(share >= 1, "all of the gap\ndue to relatedness",
                       sprintf("%d%% of the gap\ndue to relatedness", round(100 * share))))
p <- p[match(env_order, p$environment), ]
# Bronchiectasis and Fecal (fewer than 3 folds with 10 or more genomes) are not plotted
p <- p[!p$thin, ]
p$ylab <- factor(p$ylab, levels = rev(p$ylab))

# ---- Long format for the three markers ----
lv <- c(lab_random, lab_phylo, lab_study)
pts <- p %>%
  transmute(ylab, rnd = random_genomes_mean, phy = phylo_matched_mean, stu = recall_study_withheld) %>%
  pivot_longer(c(rnd, phy, stu), names_to = "series", values_to = "x") %>%
  mutate(series = factor(recode(series, rnd = lab_random, phy = lab_phylo, stu = lab_study), lv))

# ============================================================================
# Plot and Save
# ============================================================================

# ---- Plot ----
g <- ggplot(p, aes(y = ylab)) +
  geom_linerange(aes(xmin = random_genomes_min, xmax = random_genomes_max),
                 colour = "#D5B7CA", linewidth = 4) +
  geom_linerange(aes(xmin = phylo_matched_min, xmax = phylo_matched_max),
                 colour = "#E7D1E0", linewidth = 4) +
  geom_segment(aes(x = recall_study_withheld, xend = random_genomes_mean, yend = ylab),
               colour = "grey55", linewidth = .4) +
  geom_point(data = pts, aes(x = x, colour = series, shape = series, size = series)) +
  geom_text(aes(x = 1.03, label = note), hjust = 0, size = 2.9, fontface = "bold", lineheight = .9) +
  scale_colour_manual(values = setNames(c(col_random, col_phylo, col_study), lv), name = NULL) +
  scale_shape_manual(values = setNames(c(16, 16, 18), lv), name = NULL) +
  scale_size_manual(values = setNames(c(3.4, 3.4, 5), lv), name = NULL) +
  scale_x_continuous(breaks = seq(0, 1, .25), labels = scales::percent, expand = expansion(mult = c(.01, 0))) +
  coord_cartesian(xlim = c(0, 1), clip = "off") +
  guides(colour = guide_legend(nrow = 2, byrow = TRUE)) +
  labs(x = "Share of the held-out genomes of the environment called correctly (recall)", y = NULL) +
  theme_minimal(base_size = 9) +
  theme(panel.grid.major.y = element_blank(), panel.grid.minor = element_blank(),
        legend.position = "bottom", legend.justification = "left", legend.text = element_text(size = 8),
        plot.margin = margin(5, 120, 5, 5))

# ---- Save ----
ggsave(out_file(".png"), g, width = 8.6, height = 3.3, dpi = 300, bg = "white")
ggsave(out_file(".pdf"), g, width = 8.6, height = 3.3, bg = "white")
