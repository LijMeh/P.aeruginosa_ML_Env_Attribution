# ============================================================================
# Supplementary Figure S2B: class selection across rounds of the blocked
# cross-validation, Clade B
# ============================================================================
# Each round groups the original environment categories into a set of classes
# (18, 14, 13, 10, 10 and 9 classes in rounds 1-6) and a model predicts the
# class of genomes withheld one genomovar at a time (round 6 = the final
# nine-environment grouping).
# Heatmap: normalised accuracy of each class in each round,
# (accuracy - 1/K) / (1 - 1/K), with K the number of classes in the round
# (0 = chance, 1 = perfect); grey = class not in the round; values below 0 are
# coloured as 0 and printed. Top bars: mean normalised accuracy over the classes
# of the round (every class weighted equally). Right bars: genomes per class
# (log scale).
#
# Input (columns class, round, accuracy, genomes; one row per class and round;
# written by 15_supplementaryFigureData/02_class_accuracy_long_tables.py):
#   00_data/Figure_Processed_Data/Supplement/class_selection_rounds/class_accuracy_by_round_CladeB.csv
# Outputs (in the figure directory):
#   SupFig_S2B_class_selection_rounds_CladeB.png (300 dpi), .pdf   8.6 x 8.4 in
# Packages: ggplot2, dplyr, readr, patchwork, here
# Run from the repository root: Rscript 07_plotsAndStats/supplement/SupFig_S2B_class_selection_rounds_CladeB.R
# ============================================================================

# ---- Load packages ----
suppressPackageStartupMessages({library(here); library(ggplot2); library(dplyr); library(readr); library(patchwork)})

# ---- Load configuration ----
source(here("00_R_configs", "config.R"))

# ---- Load data and normalise accuracy ----
d <- read_csv(data_here("00_data", "Figure_Processed_Data", "Supplement", "class_selection_rounds", "class_accuracy_by_round_CladeB.csv"), show_col_types = FALSE) %>%
  group_by(round) %>% mutate(K = n(), norm = (accuracy - 1 / K) / (1 - 1 / K)) %>% ungroup()
rounds <- sort(unique(d$round))
cls <- d %>% group_by(`class`) %>% summarise(n_max = max(genomes), .groups = "drop") %>% arrange(desc(n_max))
grid <- expand.grid(`class` = cls$`class`, round = rounds, stringsAsFactors = FALSE) %>%
  left_join(d, by = c("class", "round")) %>%
  mutate(`class` = factor(`class`, rev(cls$`class`)), round_lab = factor(paste("Round", round), paste("Round", rounds)))
cls <- cls %>% mutate(`class` = factor(`class`, rev(cls$`class`)))
purple <- "#883268"; light <- "#cfa3c2"

# ---- Heatmap ----
p_heat <- ggplot(grid, aes(round_lab, `class`)) +
  geom_tile(aes(fill = pmin(pmax(norm, 0), 1)), colour = "white", linewidth = 0.3) +
  geom_text(aes(label = ifelse(is.na(norm), "", sprintf("%.2f", norm)), colour = !is.na(norm) & norm > 0.55), size = 2.7) +
  scale_colour_manual(values = c("TRUE" = "white", "FALSE" = "black"), guide = "none") +
  scale_fill_gradient(low = "white", high = purple, limits = c(0, 1), na.value = "#ebebeb", name = "Normalised accuracy (0 = chance for the round)") +
  labs(x = NULL, y = NULL) +
  theme_minimal(base_size = 10) +
  theme(panel.grid = element_blank(), axis.text.x = element_text(angle = 40, hjust = 1), legend.position = "bottom", legend.title.position = "top", legend.key.width = unit(1.6, "cm"))

# ---- Top bars: mean normalised accuracy per round ----
top <- d %>% group_by(round) %>% summarise(m = mean(norm), .groups = "drop") %>% mutate(round_lab = factor(paste("Round", round), paste("Round", rounds)))
p_top <- ggplot(top, aes(round_lab, m)) + geom_col(fill = purple, width = 0.72) +
  geom_text(aes(label = sprintf("%.2f", m)), vjust = -0.5, size = 2.8) +
  scale_y_continuous(limits = c(0, max(0.62, max(top$m) + 0.12)), expand = c(0, 0)) +
  labs(x = NULL, y = "Mean normalised\naccuracy per class") +
  theme_minimal(base_size = 9) + theme(panel.grid = element_blank(), axis.text.x = element_blank(), axis.title.y = element_text(size = 7), axis.line.y = element_line(colour = "black", linewidth = 0.3))

# ---- Right bars: genomes per class ----
p_n <- ggplot(cls) + geom_rect(aes(xmin = 1, xmax = n_max, ymin = as.numeric(`class`) - 0.4, ymax = as.numeric(`class`) + 0.4), fill = light) +
  geom_text(aes(x = n_max * 1.15, y = as.numeric(`class`), label = n_max), hjust = 0, size = 2.5) +
  scale_x_log10(limits = c(1, 30000), breaks = c(1, 10, 100, 1000)) + scale_y_continuous(limits = c(0.5, nrow(cls) + 0.5), expand = c(0, 0)) +
  labs(x = "Genomes in class (log)", y = NULL) +
  theme_minimal(base_size = 9) + theme(panel.grid = element_blank(), axis.text.y = element_blank())

# ---- Assemble and save ----
fig <- p_top + plot_spacer() + p_heat + p_n + plot_layout(ncol = 2, widths = c(6, 1.5), heights = c(1.2, 8.8))
ggsave(fig_here("SupFig_S2B_class_selection_rounds_CladeB.png"), fig, width = 8.6, height = 8.4, dpi = 300, bg = "white")
ggsave(fig_here("SupFig_S2B_class_selection_rounds_CladeB.pdf"), fig, width = 8.6, height = 8.4, bg = "white")
