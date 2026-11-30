# ============================================================================
# Figure 2B: ROC curves of the final model on the held-out test genomes
# ============================================================================
# One receiver operating characteristic (ROC) curve per environment, from the
# false- and true-positive rates of the final model evaluated once on the test
# set. The dashed line marks random classification.
#
# Inputs (per clade, in 00_data/Figure_Processed_Data/Clade<A|B>/final_model/):
#   final_model_fpr.csv, final_model_tpr.csv   rates per environment (one column each)
# Outputs (in the figure directory):
#   Fig2B_ROC_curve_CladeA.png, ..._CladeB.png   7 x 5 in
# ============================================================================

# ---- Load Required Packages ----
suppressPackageStartupMessages({
  library(here)
  library(dplyr)
  library(tidyr)
  library(ggplot2)
})

# ---- Load configuration ----
source(here("00_R_configs", "config.R"))
source(here("00_R_configs", "00_color_palette.R"))
source(here("00_R_configs", "00_figure_helpers.R"))

# ---- Input and Output Paths ----
model_dir <- function(clade) data_here("00_data", "Figure_Processed_Data", paste0("Clade", clade), "final_model")
output_file <- function(clade) fig_here(paste0("Fig2B_ROC_curve_Clade", clade, ".png"))

# ---- Plot Each Clade ----
for (clade in clades) {

  fpr_data <- read.csv(file.path(model_dir(clade), "final_model_fpr.csv"), check.names = FALSE)
  tpr_data <- read.csv(file.path(model_dir(clade), "final_model_tpr.csv"), check.names = FALSE)
  colnames(fpr_data)[1] <- "X"
  colnames(tpr_data)[1] <- "X"

  # One row per curve point and environment
  roc_data <- pivot_longer(fpr_data, cols = -X, names_to = "Env", values_to = "FPR") %>%
    left_join(pivot_longer(tpr_data, cols = -X, names_to = "Env", values_to = "TPR"), by = c("X", "Env")) %>%
    mutate(Env = factor(remap_niches(Env), levels = niche_order))

  p.roc_curve <- ggplot(roc_data, aes(x = FPR, y = TPR, color = Env)) +
    geom_line(size = 1.2) +
    geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "gray") +
    scale_color_manual(values = niche_colors, name = "Environment") +
    labs(x = "False Positive Rate", y = "True Positive Rate") +
    theme_minimal(base_size = 15) +
    theme(
      legend.position = "right",
      axis.text = element_text(size = 10),
      axis.title = element_text(size = 10)
    )

  ggsave(
    filename = output_file(clade),
    plot = p.roc_curve,
    width = 7,
    height = 5,
    dpi = 300
  )
}
