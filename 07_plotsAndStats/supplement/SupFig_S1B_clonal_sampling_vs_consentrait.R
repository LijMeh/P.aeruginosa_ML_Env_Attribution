# ============================================================================
# Supplementary Figure S1B: clonal sampling versus ConsenTRAIT clustering, per
# environment
# ============================================================================
# Two rows (Clade A, Clade B), two panels each. Left: ConsenTRAIT sequence
# similarity within each environment's clades (triangle = significant after
# Benjamini-Hochberg adjustment, circle = not significant). Right: share of the
# environment's genomes that sit in clone clusters of five or more genomes; the
# number at the right edge is the mean number of genomes per clone cluster.
# Dot fill = environment colour, dot size = genomes in the environment.
# Environments are ordered by ConsenTRAIT similarity (lowest at the bottom) in
# both panels of a row.
#
# Inputs (one row per environment; written by
# 15_supplementaryFigureData/01_clone_concentration.py):
#   00_data/Figure_Processed_Data/Supplement/clone_sampling/clone_concentration_A.csv
#   00_data/Figure_Processed_Data/Supplement/clone_sampling/clone_concentration_B.csv
#     columns used: environment, genomes, genomes_per_clone_mean,
#     pct_genomes_in_clone_of_5_or_more, consentrait_similarity_pct,
#     consentrait_P_adj
# Outputs (in the figure directory):
#   SupFig_S1B_clonal_sampling_vs_consentrait.png (300 dpi), .pdf   11 x 6.4 in
# Packages: ggplot2, dplyr, readr, patchwork, here
# Run from the repository root:
#   Rscript 07_plotsAndStats/supplement/SupFig_S1B_clonal_sampling_vs_consentrait.R
# ============================================================================

# ---- Load Required Packages ----
suppressPackageStartupMessages({
  library(here)
  library(ggplot2)
  library(dplyr)
  library(readr)
  library(patchwork)
})

# ---- Load configuration ----
source(here("00_R_configs", "config.R"))

# ---- Environment palette ----
col <- c("Adult CF" = "#F3BA36", "Pediatric CF" = "#F7D074", "Bronchiectasis" = "#E36B2E",
         "Hospital" = "#727272", "Aquatic" = "#9CBED2", "Blood" = "#7F4348",
         "Urinary" = "#A8441B", "Wound" = "#C57066", "Fecal" = "#B89C8D")

# ---- Load data ----
input_dir <- data_here("00_data", "Figure_Processed_Data", "Supplement", "clone_sampling")
sig_lv <- c("Significant (BH-adjusted P < 0.05)", "Not significant")
d <- bind_rows(
  read_csv(file.path(input_dir, "clone_concentration_A.csv"), show_col_types = FALSE) %>% mutate(clade = "Clade A"),
  read_csv(file.path(input_dir, "clone_concentration_B.csv"), show_col_types = FALSE) %>% mutate(clade = "Clade B")
) %>%
  mutate(sig = factor(ifelse(consentrait_P_adj < 0.05, sig_lv[1], sig_lv[2]), sig_lv),
         fill = unname(col[environment]))

# ---- Theme and scales ----
th <- theme_minimal(base_size = 10) +
  theme(panel.grid.major.y = element_blank(), panel.grid.minor = element_blank(),
        plot.title = element_text(face = "bold", size = 10), legend.position = "right",
        axis.title.x = element_text(size = 8.5))
shape_sc <- scale_shape_manual(
  values = c(24, 21), limits = sig_lv,
  name = "ConsenTRAIT clustering\n(triangle = significant,\ncircle = not significant)",
  drop = FALSE,
  guide = guide_legend(order = 1, override.aes = list(fill = "grey60", size = 3.5)))
size_sc <- scale_size_continuous(
  range = c(2, 7), limits = c(60, 2100), name = "Genomes in the\nenvironment",
  guide = guide_legend(order = 2, override.aes = list(shape = 21, fill = "grey60")))

# ---- Panel builder: "ct" = ConsenTRAIT similarity, otherwise clonal sampling ----
panel <- function(cl, what) {
  x <- d %>%
    filter(clade == cl) %>%
    mutate(environment = factor(environment, environment[order(consentrait_similarity_pct)]))
  if (what == "ct") {
    ggplot(x, aes(consentrait_similarity_pct, environment)) +
      geom_segment(aes(x = min(consentrait_similarity_pct) - .02, xend = consentrait_similarity_pct,
                       yend = environment), colour = "grey82") +
      geom_point(aes(fill = fill, size = genomes, shape = sig), colour = "black") +
      scale_fill_identity() + shape_sc + size_sc +
      scale_y_discrete(expand = expansion(add = c(.6, 1.5))) +
      labs(x = "Sequence similarity within clades (%)", y = NULL,
           title = paste0(cl, ": ConsenTRAIT clustering")) +
      th
  } else {
    ggplot(x, aes(pct_genomes_in_clone_of_5_or_more, environment)) +
      geom_segment(aes(x = 0, xend = pct_genomes_in_clone_of_5_or_more, yend = environment),
                   colour = "grey82") +
      geom_point(aes(fill = fill, size = genomes, shape = sig), colour = "black") +
      geom_text(aes(x = 122, label = sprintf("%.1f", genomes_per_clone_mean)),
                hjust = 1, size = 3, colour = "grey20") +
      scale_fill_identity() + shape_sc + size_sc +
      scale_x_continuous(limits = c(0, 124), breaks = seq(0, 100, 25)) +
      annotate("text", x = 122, y = nlevels(x$environment) + 0.95,
               label = "genomes per\nclone cluster", hjust = 1, size = 2.6,
               lineheight = .85, colour = "grey20") +
      scale_y_discrete(expand = expansion(add = c(.6, 1.5))) +
      labs(x = "Genomes in clone clusters of 5+ (%)", y = NULL,
           title = paste0(cl, ": clonal sampling")) +
      th + theme(axis.text.y = element_blank())
  }
}

# ---- Assemble panels ----
g <- (panel("Clade A", "ct") | panel("Clade A", "cl")) /
  (panel("Clade B", "ct") + theme(legend.position = "none") |
     panel("Clade B", "cl") + theme(legend.position = "none")) +
  plot_layout(guides = "collect")

# ---- Save ----
ggsave(fig_here("SupFig_S1B_clonal_sampling_vs_consentrait.png"), g, width = 11, height = 6.4, dpi = 300, bg = "white")
ggsave(fig_here("SupFig_S1B_clonal_sampling_vs_consentrait.pdf"), g, width = 11, height = 6.4)
