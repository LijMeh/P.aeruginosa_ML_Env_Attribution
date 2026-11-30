# ============================================================================
# Figure 5A: ANI between genomovar representatives within and between clades
# ============================================================================
# Two stacked panels, one per clade. Each panel shows the distribution of pairwise average nucleotide
# identity (ANI) between genomovar representatives (fastANI, mean of the two directions) within the
# clade and between the two clades. Labels give the accuracy of the clade's model on the Test genomes
# of its own clade and of the other clade (read into `acc` below from
# 00_data/Cross_Clade_Tests/figure_data/summary_metrics.csv, written by
# 12_studyTestsAndTransfer/crossClade/02_confusion_data.py: panels A_to_A, A_model_on_B, B_to_B,
# B_model_on_A). The dashed bracket spans the difference between the within-clade mean and the
# between-clade mean. Pairs involving the divergent Clade A subgroup (26 genomovars) are not plotted.
# The curved arrows from the "Accuracy of the Clade X model" text to the two peaks are not drawn by
# this script; they are added when the figure is assembled.
#
# Inputs:
#   00_data/Cross_Clade_Tests/figure_data/summary_metrics.csv   (panel, accuracy)
#   00_data/Figure_Processed_Data/Fig5/ani_pairwise_genomovars.csv
#       one row per pair of genomovar representatives: group, ANI, divergent_subgroup_involved
#       (pairwise fastANI table from 15_supplementaryFigureData/22_run_pairwise_representatives_ani.sh and
#       23_summarise_pairwise_ani.py)
# Output (in the figure directory): Fig5A_ani_gap.png and Fig5A_ani_gap.pdf, 4.8 x 6.4 in
# Packages: ggplot2, dplyr, readr, patchwork, here
# Run: Rscript 07_plotsAndStats/Fig5_A.R
# ============================================================================

# ============================================================================
# Load Configuration and Packages
# ============================================================================
suppressPackageStartupMessages(library(here))
source(here("00_R_configs", "config.R"))

suppressPackageStartupMessages({
  library(ggplot2)
  library(dplyr)
  library(readr)
  library(patchwork)
})

# ============================================================================
# Load Data
# ============================================================================

# ---- Clade colours ----
cA <- "#6F9DB8"
cB <- "#A8441B"

# ---- Test-set accuracy of each clade's model on its own and on the other clade ----
sm <- read_csv(
  data_here("00_data", "Cross_Clade_Tests", "figure_data", "summary_metrics.csv"),
  show_col_types = FALSE
)

# Test-set accuracy (%)
pct <- function(p) 100 * sm$accuracy[sm$panel == p]

acc <- list(
  A = c(own = pct("A_to_A"), other = pct("A_model_on_B")),
  B = c(own = pct("B_to_B"), other = pct("B_model_on_A"))
)

# ---- Pairwise ANI between genomovar representatives (divergent subgroup excluded) ----
d <- read_csv(
  data_here("00_data", "Figure_Processed_Data", "Fig5", "ani_pairwise_genomovars.csv"),
  show_col_types = FALSE
) %>%
  filter(!divergent_subgroup_involved)

# Density bandwidth and x-axis range
bw <- 0.03
xlim <- c(98.0, 99.5)

# ============================================================================
# Define the Panel Function
# ============================================================================

# Draws one clade's panel: densities of within-clade and between-clade ANI, accuracy labels at the peaks
# and the bracket for the difference between the two means.
panel <- function(own_group, own_col, other_col, clade, a, tag) {
  # ---- Within-clade and between-clade ANI values and their densities ----
  w <- d$ANI[d$group == own_group]
  b <- d$ANI[d$group == "Between Clade A and B"]
  dw <- density(w, bw = bw, from = xlim[1], to = xlim[2])
  db <- density(b, bw = bw, from = xlim[1], to = xlim[2])

  # ---- Peak position and height of each density ----
  pk <- function(dn) c(x = dn$x[which.max(dn$y)], y = max(dn$y))
  pw <- pk(dw)
  pb <- pk(db)
  ymax <- max(pw["y"], pb["y"])

  # ---- Plot data, accuracy labels and the gap between the means ----
  df <- bind_rows(
    tibble(x = dw$x, y = dw$y, g = "own"),
    tibble(x = db$x, y = db$y, g = "other")
  )
  lab_own <- sprintf("%.1f%%", a["own"])
  lab_oth <- sprintf("%.1f%%", a["other"])
  gap <- mean(w) - mean(b)
  ybr <- -0.12 * ymax

  # ---- Build the panel ----
  ggplot(df, aes(x, y, colour = g, fill = g)) +
    geom_area(alpha = 0.2, position = "identity", linewidth = 0) +
    geom_line(linewidth = 0.9) +
    annotate("text", x = mean(c(pw["x"], pb["x"])), y = ymax * 1.78,
             label = sprintf("Accuracy of the Clade %s model", clade), size = 3.1, colour = "grey20") +
    annotate("text", x = pb["x"], y = pb["y"] + ymax * 0.12,
             label = lab_oth, colour = other_col, fontface = "bold", size = 3.4) +
    annotate("text", x = pw["x"], y = pw["y"] + ymax * 0.12,
             label = lab_own, colour = own_col, fontface = "bold", size = 3.4) +
    annotate("segment", x = c(mean(b), mean(w)), xend = c(mean(b), mean(w)),
             y = ybr * 0.6, yend = ybr * 1.4, colour = "grey30", linewidth = 0.4) +
    annotate("segment", x = mean(b), xend = mean(w), y = ybr, yend = ybr,
             linetype = "dashed", colour = "grey30", linewidth = 0.5) +
    annotate("text", x = mean(c(mean(b), mean(w))), y = ybr * 1.9,
             label = sprintf("ANI gap %.2f", gap), size = 3, colour = "grey30") +
    scale_colour_manual(values = c(own = own_col, other = other_col)) +
    scale_fill_manual(values = c(own = own_col, other = other_col)) +
    scale_x_continuous(limits = xlim, breaks = seq(98, 99.5, 0.5), expand = c(0, 0)) +
    coord_cartesian(ylim = c(ybr * 2.4, ymax * 1.9), clip = "off") +
    labs(x = NULL, y = NULL, tag = tag, title = sprintf("Clade %s", clade)) +
    theme_minimal(base_size = 10) +
    theme(legend.position = "none",
          panel.grid = element_blank(),
          axis.text.y = element_blank(),
          axis.ticks.y = element_blank(),
          plot.title = element_text(face = "bold", colour = own_col, size = 11),
          axis.line.x = element_line(colour = "grey40", linewidth = 0.4),
          axis.ticks.x = element_line(colour = "grey40"))
}

# ============================================================================
# Build and Save the Figure
# ============================================================================

# ---- Panels, stacked ----
pA <- panel("Within Clade A", cA, cB, "A", acc$A, NULL)
pB <- panel("Within Clade B", cB, cA, "B", acc$B, NULL) +
  labs(x = "Pairwise ANI between genomovar representatives (%)")
fig <- pA / pB

# ---- Save (PNG and PDF) ----
ggsave(fig_here("Fig5A_ani_gap.png"), fig, width = 4.8, height = 6.4, dpi = 300, bg = "white")
ggsave(fig_here("Fig5A_ani_gap.pdf"), fig, width = 4.8, height = 6.4, bg = "white")
