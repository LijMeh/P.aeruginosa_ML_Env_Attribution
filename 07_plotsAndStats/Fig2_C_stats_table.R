# ============================================================================
# Figure 2C: Performance metrics of the final model
# ============================================================================
# Weighted F1, macro F1, accuracy and balanced accuracy of the final model on the
# held-out test genomes, shown as a small text table.
#
# Inputs (per clade, in 00_data/Figure_Processed_Data/Clade<A|B>/final_model/):
#   final_model_test_metrics.csv   one row of test-set metrics (columns Micro.F1,
#                                  Macro.F1, Accuracy, Balanced.Accuracy)
# Outputs (in the figure directory):
#   Fig2C_stats_table_CladeA.png, ..._CladeB.png   4 x 3 in
# ============================================================================

# ---- Load Required Packages ----
suppressPackageStartupMessages({
  library(here)
  library(ggplot2)
})

# ---- Load configuration ----
source(here("00_R_configs", "config.R"))
source(here("00_R_configs", "00_figure_helpers.R"))

# ---- Input and Output Paths ----
metrics_file <- function(clade) data_here("00_data", "Figure_Processed_Data", paste0("Clade", clade), "final_model", "final_model_test_metrics.csv")
output_file <- function(clade) fig_here(paste0("Fig2C_stats_table_Clade", clade, ".png"))

# ---- Plot Each Clade ----
for (clade in clades) {

  metrics <- read.csv(metrics_file(clade))

  stats_table <- data.frame(
    Metric = c("Weighted F1", "Macro F1", "Accuracy", "Balanced Accuracy"),
    Value = c(
      sprintf("%.3f", metrics$Micro.F1[1]),
      sprintf("%.3f", metrics$Macro.F1[1]),
      sprintf("%.3f", metrics$Accuracy[1]),
      sprintf("%.3f", metrics$Balanced.Accuracy[1])
    )
  )

  p.stats_table <- ggplot(stats_table, aes(x = 1, y = 1)) +
    geom_blank() +
    annotate(
      "text",
      x = 0.5, y = 0.7,
      label = "Model Performance Metrics",
      size = 6, fontface = "bold",
      hjust = 0.5
    ) +
    annotate(
      "text",
      x = 0.75, y = 0.6,
      label = paste(stats_table$Metric, stats_table$Value, sep = ": ", collapse = "\n"),
      size = 5,
      hjust = 1,
      vjust = 1
    ) +
    xlim(0, 1) +
    ylim(0, 1) +
    theme_void()

  ggsave(
    filename = output_file(clade),
    plot = p.stats_table,
    width = 4,
    height = 3,
    dpi = 300
  )
}
