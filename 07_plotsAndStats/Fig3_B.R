# ============================================================================
# Figure 3B: The 15 most important features in each environment
# ============================================================================
# Dot matrix of the 15 features with the highest global mean absolute SHAP value
# (rows, most important at the top) in each environment (columns). Dot size shows
# the feature's importance (mean absolute SHAP) in that environment and fill
# shows the environment. An upward triangle means the presence of the feature
# points to the environment; a downward triangle means its absence does. Bold
# names are features that differ from the PAO1 reference (full-length with an
# amino-acid change, or covering < 90% of the PAO1 protein), regular names are
# identical to the reference.
#
# Inputs (per clade, in 00_data/Figure_Processed_Data/Clade<A|B>/):
#   shap_genes_annotated.csv    SHAP summary per feature and environment
#   gene_names.csv              display name of every feature
#   feature_label_class.csv     label class of every feature (WT / Variant / Fragment)
# Outputs (in the figure directory):
#   Fig3B_Clade<A|B>.png and .pdf   4.29 x 3.2 in
# ============================================================================

# ---- Load Required Packages ----
suppressPackageStartupMessages({
  library(here)
  library(dplyr)
  library(tibble)
  library(ggplot2)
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
output_png <- function(clade) fig_here(paste0("Fig3B_Clade", clade, ".png"))
output_pdf <- function(clade) fig_here(paste0("Fig3B_Clade", clade, ".pdf"))

# ---- Parameters ----
n_features <- 15                 # rows of the dot matrix
fig_width <- 10 * 3 / 7          # inches
fig_height <- 4 * 0.8            # inches

# ---- Plot Each Clade ----
for (clade in clades) {

  shap_table <- read_csv(shap_file(clade), show_col_types = FALSE)
  display_names <- read_csv(names_file(clade), show_col_types = FALSE) %>%
    transmute(gene, gene_display_name = short_label) %>%
    distinct(gene, .keep_all = TRUE)
  label_classes <- read_csv(label_class_file(clade), show_col_types = FALSE) %>%
    transmute(gene, bold = label_class %in% c("Variant", "Fragment"))

  # The features with the highest global mean absolute SHAP value, in order
  top_features <- shap_table %>%
    group_by(gene) %>%
    summarise(global_mean_abs_shap = mean(mean_abs_shap, na.rm = TRUE), .groups = "drop") %>%
    arrange(desc(global_mean_abs_shap)) %>%
    slice_head(n = n_features) %>%
    left_join(display_names, by = "gene") %>%
    left_join(label_classes, by = "gene") %>%
    mutate(
      # Features that share a name are numbered
      row_label = ifelse(
        duplicated(gene_display_name) | duplicated(gene_display_name, fromLast = TRUE),
        paste0(gene_display_name, " #", ave(seq_along(gene_display_name), gene_display_name, FUN = seq_along)),
        gene_display_name
      )
    )

  dot_data <- shap_table %>%
    inner_join(select(top_features, gene, row_label), by = "gene") %>%
    mutate(
      Env = factor(Env, niche_order),
      row_label = factor(row_label, rev(top_features$row_label)),
      direction = ifelse(Net_Predictive_Value >= 0, "Presence predicts", "Absence predicts")
    )

  # Bold row names for features that differ from the reference
  row_faces <- ifelse(top_features$bold, "bold", "plain")[match(levels(dot_data$row_label), top_features$row_label)]

  # ---- Plot ----
  p.top_features <- ggplot(dot_data, aes(Env, row_label)) +
    geom_point(aes(size = mean_abs_shap, fill = Env, shape = direction), color = "black", stroke = 0.3) +
    scale_shape_manual(values = c("Presence predicts" = 24, "Absence predicts" = 25), name = NULL) +
    scale_fill_manual(values = niche_colors, guide = "none") +
    scale_size_area(max_size = 5, breaks = c(0.05, 0.2, 0.5), name = "Importance in\nthe environment") +
    scale_x_discrete(position = "top") +
    scale_y_discrete(expand = expansion(add = c(0.6, 0.05))) +
    geom_text(
      data = tibble(x = seq_along(niche_order), y = n_features + 0.6, lab = niche_order),
      aes(x = x, y = y, label = lab),
      inherit.aes = FALSE, angle = 40, hjust = 0, vjust = 0, size = 2.5, color = "black"
    ) +
    labs(x = NULL, y = NULL) +
    theme_minimal(base_size = 10) +
    theme(
      panel.grid.minor = element_blank(),
      panel.grid.major.x = element_blank(),
      axis.text.y = element_text(size = 8, face = row_faces),
      axis.text.x.top = element_blank(),
      legend.position = "none",
      plot.margin = margin(46, 34, 4, 2)
    ) +
    coord_cartesian(clip = "off")

  ggsave(output_png(clade), p.top_features, width = fig_width, height = fig_height, dpi = 300, bg = "white")
  ggsave(output_pdf(clade), p.top_features, width = fig_width, height = fig_height, bg = "white", device = cairo_pdf)
}
