# ============================================================================
# Figure 3A: Importance and direction of every feature in the final gene set
# ============================================================================
# Each feature is placed on the x axis by its global mean absolute SHAP value
# (mean over the nine environments, square-root scale). Dots show the feature's
# net predictive value in each environment (log-like y scale; positive = presence
# of the feature points to the environment, negative = its absence does), colored
# by environment and sized by global importance. A vertical line joins the highest
# and lowest value of each feature; grey boxes summarize the sum of positive and
# negative values in 80 bins along the x axis. The 15 most important features are
# named above their bars; bold names are features that differ from the PAO1
# reference (full-length with an amino-acid change, or covering < 90% of the
# PAO1 protein), regular names are identical to the reference.
#
# Inputs (per clade, in 00_data/Figure_Processed_Data/Clade<A|B>/):
#   shap_genes_annotated.csv    SHAP summary per feature and environment
#   gene_names.csv              display name of every feature
#   feature_label_class.csv     label class of every feature (WT / Variant / Fragment)
# Outputs (in the figure directory):
#   Fig3A_Clade<A|B>.png and .pdf   6.86 x 3.2 in
# ============================================================================

# ---- Load Required Packages ----
suppressPackageStartupMessages({
  library(here)
  library(dplyr)
  library(tibble)
  library(ggplot2)
  library(scales)
  library(readr)
})

# ---- Load configuration ----
source(here("00_R_configs", "config.R"))
source(here("00_R_configs", "00_color_palette.R"))
source(here("00_R_configs", "00_figure_helpers.R"))

# ---- Input and Output Paths ----
clade_dir <- function(clade) data_here("00_data", "Figure_Processed_Data", paste0("Clade", clade))
shap_file <- function(clade) file.path(clade_dir(clade), "shap_genes_annotated.csv")
names_file <- function(clade) file.path(clade_dir(clade), "gene_names.csv")
label_class_file <- function(clade) file.path(clade_dir(clade), "feature_label_class.csv")
output_png <- function(clade) fig_here(paste0("Fig3A_Clade", clade, ".png"))
output_pdf <- function(clade) fig_here(paste0("Fig3A_Clade", clade, ".pdf"))

# ---- Parameters ----
n_labeled <- 15                    # number of named features
fig_width <- 10 * 4 / 7 * 1.2      # inches
fig_height <- 4 * 0.8              # inches
n_bins <- 80                       # bins of the grey boxes
y_transform <- pseudo_log_trans(base = 20, sigma = 0.05)

# ---- Functions ----

# Sum of positive and of negative values in equal-width bins along the x axis
summarize_bins <- function(x, y, bins = n_bins) {
  keep <- is.finite(x) & is.finite(y)
  x <- pmax(x[keep], 0)
  y <- y[keep]
  edges <- seq(0, max(x), length.out = bins + 1)
  bin_id <- cut(x, edges, include.lowest = TRUE, labels = FALSE)

  sums <- tibble(bin = bin_id, y = y) %>%
    group_by(bin) %>%
    summarise(pos = sum(pmax(y, 0)), neg = sum(pmin(y, 0)), .groups = "drop")
  boxes <- tibble(bin = seq_len(bins), xmin = edges[-length(edges)], xmax = edges[-1]) %>%
    left_join(sums, by = "bin") %>%
    mutate(pos = coalesce(pos, 0), neg = coalesce(neg, 0))

  bind_rows(
    tibble(xmin = boxes$xmin, xmax = boxes$xmax, y = boxes$pos),
    tibble(xmin = boxes$xmin, xmax = boxes$xmax, y = boxes$neg)
  )
}

# ---- Plot Each Clade ----
for (clade in clades) {

  shap_table <- read_csv(shap_file(clade), show_col_types = FALSE)
  display_names <- read_csv(names_file(clade), show_col_types = FALSE) %>%
    transmute(gene, gene_display_name = short_label) %>%
    distinct(gene, .keep_all = TRUE)
  label_classes <- read_csv(label_class_file(clade), show_col_types = FALSE) %>%
    transmute(gene, bold = label_class %in% c("Variant", "Fragment"))

  # Global importance of every feature and the values to plot
  global_importance <- shap_table %>%
    group_by(gene) %>%
    summarise(global_mean_abs_shap = mean(mean_abs_shap, na.rm = TRUE), .groups = "drop")

  plot_data <- shap_table %>%
    left_join(global_importance, by = "gene") %>%
    left_join(display_names, by = "gene") %>%
    left_join(label_classes, by = "gene") %>%
    group_by(gene) %>%
    mutate(is_max = Net_Predictive_Value == max(Net_Predictive_Value, na.rm = TRUE)) %>%
    ungroup()

  top_genes <- global_importance %>%
    arrange(desc(global_mean_abs_shap)) %>%
    slice_head(n = n_labeled) %>%
    pull(gene)

  plot_data <- plot_data %>%
    mutate(
      label = ifelse(gene %in% top_genes & is_max, gene_display_name, NA_character_),
      fontface = ifelse(!is.na(bold) & bold, "bold", "plain")
    )

  # Line from the lowest to the highest value of each feature, and the grey boxes
  feature_ranges <- plot_data %>%
    group_by(gene) %>%
    arrange(Net_Predictive_Value) %>%
    slice(c(1, n())) %>%
    ungroup()
  bin_boxes <- summarize_bins(plot_data$global_mean_abs_shap, plot_data$Net_Predictive_Value)

  # ---- Label Positions ----
  # Each name is written vertically on top of its feature's bar. Names that would
  # overlap a neighbor are moved sideways by the smallest possible distance (a
  # line joins them to their bar), and names are kept below the top of the plot.
  # Constants are sized for the 6.86 x 3.2 in figure.
  x_max <- max(plot_data$global_mean_abs_shap, na.rm = TRUE)
  x_to_plot <- function(x) sqrt(pmax(x, 0))
  x_from_plot <- function(x) x^2
  y_to_plot <- function(y) y_transform$transform(y)
  y_from_plot <- function(y) y_transform$inverse(y)

  labels <- plot_data %>%
    filter(!is.na(label), is_max) %>%
    arrange(global_mean_abs_shap, Net_Predictive_Value) %>%
    mutate(
      label_x = x_to_plot(global_mean_abs_shap),
      label_bottom = y_to_plot(Net_Predictive_Value) + 0.2,
      label_height = (0.07 * nchar(label) + 0.07) * 1.25
    )

  label_width <- 0.05 * x_to_plot(x_max) / 1.2
  for (iteration in 1:2000) {
    moved <- FALSE
    for (i in seq_len(nrow(labels))[-1]) {
      gap <- labels$label_x[i] - labels$label_x[i - 1]
      if (gap < label_width - 1e-9) {
        shift <- (label_width - gap) / 2
        labels$label_x[i] <- labels$label_x[i] + shift
        labels$label_x[i - 1] <- labels$label_x[i - 1] - shift
        moved <- TRUE
      }
    }
    labels$label_x <- pmax(labels$label_x, 0.004 * x_to_plot(x_max))
    if (!moved) break
  }

  plot_top <- y_to_plot(max(bin_boxes$y)) - 0.01
  labels <- labels %>%
    mutate(
      label_bottom = pmin(label_bottom, plot_top - label_height),
      label_x_data = x_from_plot(label_x),
      label_y_data = y_from_plot(label_bottom),
      moved = abs(label_x - x_to_plot(global_mean_abs_shap)) > 0.15 * label_width
    )
  label_top <- max(labels$label_bottom + labels$label_height)

  # ---- Plot ----
  p.shap_variability <- ggplot(plot_data, aes(global_mean_abs_shap, Net_Predictive_Value, color = Env, size = global_mean_abs_shap)) +
    geom_rect(
      data = bin_boxes,
      aes(xmin = xmin, xmax = xmax, ymin = 0, ymax = y),
      inherit.aes = FALSE, fill = "gray20", alpha = 0.25, color = "gray40", linewidth = 0.2
    ) +
    geom_hline(yintercept = 0, color = "gray70", linewidth = 0.3) +
    geom_line(
      data = feature_ranges,
      aes(x = global_mean_abs_shap, y = Net_Predictive_Value, group = gene),
      color = "gray5", alpha = 0.7, linewidth = 0.5, inherit.aes = FALSE
    ) +
    geom_point(alpha = 0.9, stroke = 0) +
    expand_limits(y = c(-2.5, 2.9)) +
    scale_color_manual(values = niche_colors) +
    scale_size_continuous(range = c(0.4, 4), guide = "none") +
    scale_x_continuous(
      trans = "sqrt",
      breaks = function(limits) {
        candidates <- c(0, 0.01, 0.025, 0.05, 0.1, 0.15, 0.2)
        candidates[candidates <= limits[2]]
      },
      labels = label_number(accuracy = 0.01)
    ) +
    scale_y_continuous(
      trans = y_transform,
      breaks = c(-2, -1, -0.5, -0.25, -0.1, 0, 0.1, 0.25, 0.5, 1, 2),
      labels = label_number(accuracy = 0.01)
    ) +
    expand_limits(y = y_from_plot(label_top + 0.05)) +
    geom_segment(
      data = filter(labels, moved),
      aes(x = global_mean_abs_shap, y = Net_Predictive_Value, xend = label_x_data, yend = label_y_data),
      inherit.aes = FALSE, color = "gray30", linewidth = 0.3
    ) +
    geom_label(
      data = labels,
      aes(x = label_x_data, y = label_y_data, label = label, fontface = fontface),
      inherit.aes = FALSE, angle = 90, hjust = 0, vjust = 0.5, family = "sans", size = 2.5,
      color = "black", fill = "white", label.r = unit(0.25, "lines"), label.size = 0.3,
      label.padding = unit(0.2, "lines")
    ) +
    labs(x = "Global Mean Absolute SHAP", y = "Δ SHAP (per ENV)") +
    theme_minimal(base_size = 10) +
    theme(legend.position = "none", axis.text.y = element_text(size = 7))

  ggsave(output_png(clade), p.shap_variability, width = fig_width, height = fig_height, dpi = 300, bg = "white")
  ggsave(output_pdf(clade), p.shap_variability, width = fig_width, height = fig_height, bg = "white", device = cairo_pdf)
}
