# ============================================================================
# Supplementary Figure S3A: performance per environment, Clade A and Clade B
# ============================================================================
# Bars: share of the genomes of each environment that are called correctly, in
# genomovar-blocked cross-validation (light shade) and on the held-out test set
# of the final model (full shade). Diamonds: null level (share of all predictions
# of that evaluation that fall in the environment). Clade A and Clade B are drawn
# side by side with a shared legend below.
#
# Input (00_data/Figure_Processed_Data/Supplement/performance_by_environment/):
#   performance_by_environment.csv   one row per clade and environment; columns
#       clade, env, final_n, final_correct, final_recall, final_null,
#       blocked_n, blocked_correct, blocked_recall, blocked_null
#   (written by 15_supplementaryFigureData/04_performanceByEnvironment.py)
# Outputs (in the figure directory):
#   SupFig_S3A_performance_per_environment.png (300 dpi) and .pdf   14 x 5.4 in
# Packages: here, ggplot2, dplyr, tidyr, readr, patchwork
# Run (from anywhere inside the repository): Rscript 07_plotsAndStats/supplement/SupFig_S3A_performance_per_environment.R
# ============================================================================
suppressPackageStartupMessages({
  library(here)
  library(ggplot2)
  library(dplyr)
  library(tidyr)
  library(readr)
  library(patchwork)
})

# ---- Load configuration ----
source(here("00_R_configs", "config.R"))

# ---- Input path ----
input_file <- data_here("00_data", "Figure_Processed_Data", "Supplement", "performance_by_environment", "performance_by_environment.csv")

# ---- Data and palette ----
D <- read_csv(input_file, show_col_types = FALSE)
col <- c("Adult CF" = "#F3BA36", "Pediatric CF" = "#F7D074", "Bronchiectasis" = "#E36B2E",
         "Hospital" = "#727272", "Aquatic" = "#9CBED2", "Blood" = "#7F4348",
         "Urinary" = "#A8441B", "Wound" = "#C57066", "Fecal" = "#B89C8D")
lighten <- function(h, f = 0.55) {
  sapply(h, function(x) {
    r <- as.vector(col2rgb(x)) / 255
    rgb(r[1] + (1 - r[1]) * f, r[2] + (1 - r[2]) * f, r[3] + (1 - r[3]) * f)
  }, USE.NAMES = FALSE)
}
mk <- list(shape = 23, size = 3.4, stroke = 0.8, fill = "white", colour = "black")

# ---- Per-clade panel ----
make_panel <- function(cl, tag) {
  d <- D %>% filter(clade == cl) %>% mutate(env = factor(env, names(col)))
  off <- c(-0.2, 0.2)
  bw <- 0.36
  xi <- as.numeric(d$env)
  R <- bind_rows(
    tibble(x = xi + off[1], value = d$blocked_recall, fillc = lighten(col[as.character(d$env)])),
    tibble(x = xi + off[2], value = d$final_recall, fillc = unname(col[as.character(d$env)]))
  )
  N <- bind_rows(
    tibble(x = xi + off[1], value = d$blocked_null),
    tibble(x = xi + off[2], value = d$final_null)
  )
  ggplot() +
    geom_rect(data = R, aes(xmin = x - bw / 2, xmax = x + bw / 2, ymin = 0, ymax = value, fill = fillc)) +
    geom_point(data = N, aes(x, value), shape = mk$shape, size = mk$size, stroke = mk$stroke,
               fill = mk$fill, colour = mk$colour) +
    scale_fill_identity() +
    scale_x_continuous(breaks = xi, labels = as.character(d$env), expand = expansion(add = 0.5)) +
    scale_y_continuous(labels = scales::percent, limits = c(0, 1), expand = expansion(mult = c(0, 0.03))) +
    labs(x = NULL, y = "Genomes of the environment called correctly",
         title = paste0("Clade ", cl)) +
    theme_minimal(base_size = 10) +
    theme(panel.grid.major.x = element_blank(), panel.grid.minor = element_blank(),
          axis.text.x = element_text(angle = 30, hjust = 1),
          plot.title = element_text(face = "bold", size = 11))
}

# ---- Legend panel ----
legend <- ggplot() +
  annotate("rect", xmin = 0, xmax = 0.4, ymin = 1.05, ymax = 1.55, fill = lighten("#727272"), colour = NA) +
  annotate("text", x = 0.55, y = 1.3, hjust = 0, size = 3,
           label = "blocked cross-validation (light shade of the environment colour)") +
  annotate("rect", xmin = 0, xmax = 0.4, ymin = 0.05, ymax = 0.55, fill = "#727272", colour = NA) +
  annotate("text", x = 0.55, y = 0.3, hjust = 0, size = 3, label = "final test (full shade)") +
  annotate("point", x = 5.6, y = 0.8, shape = mk$shape, size = mk$size, stroke = mk$stroke,
           fill = mk$fill, colour = mk$colour) +
  annotate("text", x = 5.9, y = 0.8, hjust = 0, size = 3,
           label = "null (share of predictions that fall in the environment)") +
  coord_cartesian(xlim = c(0, 11), ylim = c(-0.1, 1.7)) +
  theme_void()

# ---- Assemble and save ----
fig <- (make_panel("A", "A") | make_panel("B", "B")) / legend + plot_layout(heights = c(1, 0.16))
ggsave(fig_here("SupFig_S3A_performance_per_environment.png"), fig, width = 14, height = 5.4, dpi = 300, bg = "white")
ggsave(fig_here("SupFig_S3A_performance_per_environment.pdf"), fig, width = 14, height = 5.4, bg = "white")
