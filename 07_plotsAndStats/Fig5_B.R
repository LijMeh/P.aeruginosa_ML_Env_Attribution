# ============================================================================
# Figure 5B: importance of protein families in Clade A and Clade B
# ============================================================================
# Each point is a protein family (final genes of both clades clustered at 70% protein identity); a
# family's importance in a clade is the summed global mean |SHAP| of its final genes in that clade
# (log10 scale). A family selected in only one clade has importance 0 (not selected) in the other and
# sits on that axis's "Not Selected" line. The eight shared families with the highest geometric mean
# importance are labelled; the dashed line is equal importance in the two clades. The Spearman
# correlation of the shared families and the one-sided Mann-Whitney tests (shared against clade-only
# families) are computed by 15_supplementaryFigureData/26_panel_B_statistics.R.
#
# Input:
#   00_data/Figure_Processed_Data/Fig5/family_importance_table.csv
#       one row per protein family: family, imp_A, imp_B, label, group (shared, Clade A only, Clade B only)
# Output (in the figure directory): Fig5B_family_importance.png (300 dpi) and Fig5B_family_importance.pdf,
#   8.6 x 6.2 in
# Packages: ggplot2, dplyr, readr, ggrepel, here
# Run: Rscript 07_plotsAndStats/Fig5_B.R
# ============================================================================

# ---- Load configuration ----
suppressPackageStartupMessages(library(here))
source(here("00_R_configs", "config.R"))

suppressPackageStartupMessages({library(ggplot2); library(dplyr); library(readr); library(ggrepel)})
d <- read_csv(data_here("00_data", "Figure_Processed_Data", "Fig5", "family_importance_table.csv"), show_col_types = FALSE)
cols <- c("shared" = "#883268", "Clade A only" = "#6F9DB8", "Clade B only" = "#A8441B")

# ---- Axis position: log10 importance, 0 placed on a "not selected" line left of the data ----
lo <- floor(min(log10(c(d$imp_A[d$imp_A > 0], d$imp_B[d$imp_B > 0]))) * 2) / 2
zero <- lo - 0.7
pos <- function(x) ifelse(x > 0, log10(x), zero)
d <- d %>% mutate(x = pos(imp_A), y = pos(imp_B))
brk <- c(zero, -3, -2, -1); lab <- c("Not\nSelected", "0.001", "0.01", "0.1")
lim <- c(zero - 0.25, 0)

# ---- Labels ----
sh <- d %>% filter(group == "shared") %>% mutate(geo = sqrt(imp_A * imp_B)) %>% arrange(desc(geo))
top_lab <- sh %>% slice_head(n = 8)
ct <- cor(log10(sh$imp_A), log10(sh$imp_B), method = "spearman")
n_of <- function(g) sum(d$group == g)
leg <- c(sprintf("Shared (n = %d)", n_of("shared")), sprintf("Clade A Only (n = %d)", n_of("Clade A only")), sprintf("Clade B Only (n = %d)", n_of("Clade B only")))

# ---- Scatter ----
p <- ggplot(d, aes(x, y, colour = group)) +
  geom_abline(linetype = 2, colour = "grey60") +
  geom_point(data = d %>% filter(group != "shared"), size = 2.5, alpha = 0.55, position = position_jitter(width = 0.04, height = 0.04, seed = 1)) +
  geom_point(data = d %>% filter(group == "shared"), size = 3.3, alpha = 0.9) +
  geom_text_repel(data = top_lab, aes(label = label, fontface = ifelse(grepl("^PA[0-9]+|^group_|PA14_", label), "plain", "italic")), colour = "black", size = 4.7, box.padding = 0.45, min.segment.length = 0, max.overlaps = Inf, seed = 1) +
  scale_colour_manual(values = cols, breaks = names(cols), labels = leg, name = NULL) +
  scale_x_continuous(breaks = brk, labels = lab, limits = lim, expand = c(0, 0)) + scale_y_continuous(breaks = brk, labels = lab, limits = lim, expand = c(0, 0)) +
  labs(x = "Clade A importance\n(summed mean |SHAP| per gene family)", y = "Clade B importance\n(summed mean |SHAP| per gene family)") +
  theme_minimal(base_size = 14) + theme(legend.position = "bottom", legend.text = element_text(size = 10.5), legend.key.spacing.x = unit(0.15, "cm"), legend.margin = margin(0, 0, 0, 0), panel.grid.minor = element_blank())

# ---- Save ----
ggsave(fig_here("Fig5B_family_importance.png"), p, width = 8.6, height = 6.2, dpi = 300, bg = "white")
ggsave(fig_here("Fig5B_family_importance.pdf"), p, width = 8.6, height = 6.2, bg = "white")
