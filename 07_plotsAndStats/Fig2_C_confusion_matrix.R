# ============================================================================
# Figure 2C: Confusion matrix of the final model with actual and null accuracy
# ============================================================================
# Left: confusion matrix of the final model on the held-out test genomes (cell
# labels are genome counts; shading is the proportion of each true environment).
# Right: for each environment, the accuracy (share of its genomes called
# correctly) and the null accuracy (the environment's share of all predictions,
# i.e. the accuracy expected from assigning labels at random in proportion to how
# often each environment is predicted).
#
# Inputs (per clade, in 00_data/Figure_Processed_Data/Clade<A|B>/final_model/):
#   final_model_test_metrics.csv   one row with the test-set metrics and the true
#                                  and predicted label of every test genome
#                                  (columns True.Labels and Predicted.Labels)
# Outputs (in the figure directory):
#   Fig2C_confusion_matrix_CladeA.png, ..._CladeB.png   9.7 x 5 in
# ============================================================================

# ---- Load Required Packages ----
suppressPackageStartupMessages({
  library(here)
  library(dplyr)
  library(tidyr)
  library(tibble)
  library(stringr)
  library(ggplot2)
  library(patchwork)
})

# ---- Load configuration ----
source(here("00_R_configs", "config.R"))
source(here("00_R_configs", "00_color_palette.R"))
source(here("00_R_configs", "00_figure_helpers.R"))

# ---- Input and Output Paths ----
metrics_file <- function(clade) data_here("00_data", "Figure_Processed_Data", paste0("Clade", clade), "final_model", "final_model_test_metrics.csv")
output_file <- function(clade) fig_here(paste0("Fig2C_confusion_matrix_Clade", clade, ".png"))

# ---- Functions ----

# Count true/predicted pairs and complete the matrix with zero-count cells
build_confusion_matrix <- function(pairs_df) {
  counts <- pairs_df %>%
    count(True, Pred, name = "n")

  all_levels <- sort(unique(c(pairs_df$True, pairs_df$Pred)))

  # Row proportions, with zeros for combinations that do not occur
  row_proportions <- counts %>%
    group_by(True) %>%
    mutate(row_total = sum(n), row_pct = n / row_total) %>%
    ungroup() %>%
    mutate(True = factor(True, levels = all_levels), Pred = factor(Pred, levels = all_levels)) %>%
    complete(True, Pred, fill = list(n = 0, row_total = 0, row_pct = 0))

  counts_long <- counts %>%
    mutate(True = factor(True, levels = all_levels), Pred = factor(Pred, levels = all_levels)) %>%
    complete(True, Pred, fill = list(n = 0))

  list(counts_long = counts_long, row_proportions = row_proportions)
}

# Accuracy per environment and null accuracy (share of all predictions)
accuracy_by_environment <- function(confusion, env_labels) {
  confusion_matrix <- confusion$counts_long %>%
    filter(True %in% env_labels, Pred %in% env_labels) %>%
    mutate(True = factor(True, levels = env_labels), Pred = factor(Pred, levels = env_labels)) %>%
    pivot_wider(names_from = Pred, values_from = n, values_fill = 0) %>%
    column_to_rownames("True") %>%
    as.matrix()

  actual_accuracy <- (diag(confusion_matrix) / rowSums(confusion_matrix) * 100)[env_labels]
  prediction_totals <- colSums(confusion_matrix)
  null_accuracy <- (prediction_totals / sum(prediction_totals) * 100)[env_labels]

  data.frame(
    category = factor(env_labels, levels = env_labels),
    actual = actual_accuracy,
    null = null_accuracy
  ) %>%
    pivot_longer(cols = c(actual, null), names_to = "type", values_to = "accuracy")
}

# ---- Plot Each Clade ----
for (clade in clades) {

  test_results <- read.csv(metrics_file(clade)) %>%
    mutate(
      True.Labels = remap_labels(True.Labels),
      Predicted.Labels = remap_labels(Predicted.Labels)
    )
  stopifnot(nrow(test_results) == 1)

  # True and predicted environment of every test genome
  true_labels <- gsub("'", "", str_extract_all(test_results$True.Labels[1], "'([^']+)'")[[1]])
  predicted_labels <- gsub("'", "", str_extract_all(test_results$Predicted.Labels[1], "'([^']+)'")[[1]])
  stopifnot(length(true_labels) == length(predicted_labels))

  confusion <- build_confusion_matrix(tibble(True = true_labels, Pred = predicted_labels))
  accuracy_df <- accuracy_by_environment(confusion, niche_order)

  # ---- Confusion Matrix Heatmap ----
  heatmap_data <- confusion$row_proportions %>%
    filter(True %in% niche_order, Pred %in% niche_order) %>%
    mutate(True = factor(True, levels = niche_order), Pred = factor(Pred, levels = niche_order))

  p.confusion_matrix <- ggplot(heatmap_data, aes(x = Pred, y = True, fill = row_pct)) +
    geom_tile(color = "white", linewidth = 0.8) +
    geom_text(aes(label = n), size = 3.5, color = "black") +
    scale_fill_gradient(
      low = "white",
      high = "#883268",
      limits = c(0, 1),
      breaks = seq(0, 0.8, 0.1)
    ) +
    labs(x = "Predicted labels", y = "True labels", fill = "Proportion of\nRow Total") +
    theme_minimal(base_size = 15) +
    theme(
      axis.text.x = element_text(angle = 45, hjust = 1, size = 10),
      axis.text.y = element_text(size = 10),
      axis.title.x = element_text(size = 10, margin = margin(t = 20)),
      axis.title.y = element_text(size = 10, margin = margin(r = 20)),
      legend.position = "none",
      panel.grid = element_blank()
    )

  # ---- Accuracy and Null Accuracy Bars ----
  accuracy_colors <- c(actual = "#cfa3c2", null = "#883268")

  p.accuracy <- ggplot(accuracy_df, aes(x = category, y = accuracy, fill = type, alpha = type)) +
    geom_col(position = "identity", width = 0.7) +
    geom_text(
      data = accuracy_df %>% mutate(
        y_pos = if_else(category == "Wound" & type == "actual", accuracy + 10, accuracy)
      ),
      aes(label = sprintf("%.1f%%", accuracy), y = y_pos),
      hjust = -0.1, size = 4
    ) +
    scale_fill_manual(
      values = accuracy_colors,
      labels = c(actual = "Actual Accuracy", null = "Null Accuracy"),
      name = "Accuracy Type"
    ) +
    scale_alpha_manual(values = c(actual = 0.5, null = 1), guide = "none") +
    coord_flip() +
    scale_y_continuous(expand = expansion(mult = c(0, 0.4))) +
    labs(x = NULL, y = "Accuracy (%)") +
    theme_void(base_size = 18) +
    theme(
      axis.text.y = element_blank(),
      axis.ticks.y = element_blank(),
      axis.text.x = element_blank(),
      axis.title.x = element_blank()
    )

  # ---- Combine and Save ----
  p.confusion_combined <- (p.confusion_matrix | p.accuracy) +
    plot_layout(widths = c(2, 1))

  ggsave(
    filename = output_file(clade),
    plot = p.confusion_combined,
    width = 9.7,
    height = 5,
    dpi = 300
  )
}
