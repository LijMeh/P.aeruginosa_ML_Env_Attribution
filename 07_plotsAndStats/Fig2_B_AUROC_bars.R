# ============================================================================
# Figure 2B: Area under the ROC curve (AUROC) for each environment
# ============================================================================
# The AUROC of each environment is computed by trapezoidal integration of the
# final model's ROC curve on the held-out test genomes.
#
# Inputs (per clade, in 00_data/Figure_Processed_Data/Clade<A|B>/final_model/):
#   final_model_fpr.csv, final_model_tpr.csv   rates per environment (one column each)
# Outputs (in the figure directory):
#   Fig2B_AUROC_bars_CladeA.png, ..._CladeB.png   2.5 x 3 in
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
output_file <- function(clade) fig_here(paste0("Fig2B_AUROC_bars_Clade", clade, ".png"))

# ---- Plot Each Clade ----
for (clade in clades) {

  fpr_data <- read.csv(file.path(model_dir(clade), "final_model_fpr.csv"), check.names = FALSE)
  tpr_data <- read.csv(file.path(model_dir(clade), "final_model_tpr.csv"), check.names = FALSE)
  colnames(fpr_data)[1] <- "X"
  colnames(tpr_data)[1] <- "X"

  # One row per curve point and environment (padding rows are dropped)
  roc_data <- pivot_longer(fpr_data, cols = -X, names_to = "Env", values_to = "FPR") %>%
    left_join(pivot_longer(tpr_data, cols = -X, names_to = "Env", values_to = "TPR"), by = c("X", "Env")) %>%
    mutate(Env = remap_niches(Env))

  # Trapezoidal area under each curve
  auc_data <- roc_data %>%
    filter(!is.na(FPR), !is.na(TPR)) %>%
    group_by(Env) %>%
    arrange(FPR) %>%
    summarise(
      AUC = sum(diff(FPR) * (head(TPR, -1) + tail(TPR, -1)) / 2),
      .groups = "drop"
    ) %>%
    mutate(Env = factor(Env, levels = niche_order))

  p.auc_bar <- ggplot(auc_data, aes(x = Env, y = AUC, fill = Env)) +
    geom_col() +
    scale_fill_manual(values = niche_colors) +
    labs(x = "Environment", y = "AUROC", title = "AUROC by Environment") +
    theme_bw(base_size = 10) +
    theme(plot.background = element_rect(fill = NA, color = NA)) +
    theme(plot.title = element_text(size = 9)) +
    theme(
      axis.text.x = element_text(angle = 45, hjust = 1),
      legend.position = "none"
    )

  ggsave(
    filename = output_file(clade),
    plot = p.auc_bar,
    width = 2.5,
    height = 3,
    dpi = 300
  )
}
