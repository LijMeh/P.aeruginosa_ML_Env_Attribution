# ============================================================================
# Supplementary Figure S9B: Clade B genomovar-blocked cross-validation with the
# Clade A genes, compared with the Clade B all-gene model
# ============================================================================
# Left:  per-environment recall (share of each environment's genomes called
#        correctly) with 95% genomovar-bootstrap intervals (1,000 resamples of the
#        withheld genomovars, seed 42; the same resample is used for both gene sets).
# Right: overall accuracy, macro F1 and chance-adjusted balanced accuracy with their
#        bootstrap intervals. Diamonds mark the accuracy of always predicting the
#        largest class and the chance level of the adjusted balanced accuracy.
#
# Inputs (00_data/Figure_Processed_Data/Supplement/clade_B_with_clade_A_genes/):
#   predictions_cladeA_genes.csv     out-of-fold predictions of the Clade B genomes with the
#                                    Clade A final genes; columns genomovar, true, pred
#   predictions_cladeB_all_genes.csv same genomes and columns, Clade B all-gene models
#   overall_metrics_bootstrap.csv    columns metric, A674, A674_lo, A674_hi, B_all, B_all_lo, B_all_hi
#   (written by 15_supplementaryFigureData/08_summarizeBlockedWithCladeAGenes.py and
#    09_bootstrapBlockedMetrics.py, copied by 10_stageSupplementFigureInputs.sh)
# Outputs (in the figure directory):
#   SupFig_S9B_cladeB_blocked_with_cladeA_genes.png (300 dpi) and .pdf   14 x 3.9 in
# Packages: here, dplyr, readr, tidyr, ggplot2, patchwork
# Run from anywhere inside the repository:
#   Rscript 07_plotsAndStats/supplement/SupFig_S9B_cladeB_blocked_with_cladeA_genes.R
# ============================================================================

# ============================================================================
# Load Packages and Configuration
# ============================================================================
suppressPackageStartupMessages({
  library(here)
  library(dplyr)
  library(readr)
  library(tidyr)
  library(ggplot2)
  library(patchwork)
})

# ---- Load configuration ----
source(here("00_R_configs", "config.R"))


# ============================================================================
# Load Data
# ============================================================================

# ---- Input path ----
input_file <- function(file) data_here("00_data", "Figure_Processed_Data", "Supplement", "clade_B_with_clade_A_genes", file)

# ---- Predictions and label names ----
map <- c("CF" = "Adult CF", "Early CF" = "Pediatric CF", "Hospital Environment" = "Hospital", "Rectal-Feces" = "Fecal")
nm <- function(x) ifelse(x %in% names(map), map[x], x)
rd <- function(f, s) read_csv(f, show_col_types = FALSE) %>% mutate(true = nm(true), set = s, ok = true == nm(pred))
D <- bind_rows(rd(input_file("predictions_cladeA_genes.csv"), "Clade A genes (674)"),
               rd(input_file("predictions_cladeB_all_genes.csv"), "Clade B own model (all genes)"))


# ============================================================================
# Per-Environment Recall with Genomovar Bootstrap
# ============================================================================

# ---- Genomovar bootstrap of per-environment recall ----
agg <- D %>% group_by(set, genomovar, true) %>% summarise(n = n(), k = sum(ok), .groups = "drop")
gv <- sort(unique(D$genomovar))
cls <- sort(unique(D$true))
set.seed(42)
boot <- lapply(1:1000, function(b) {
  s <- sample(gv, length(gv), replace = TRUE)
  w <- as.data.frame(table(genomovar = s))
  agg %>%
    inner_join(w, by = "genomovar") %>%
    group_by(set, true) %>%
    summarise(recall = sum(k * Freq) / sum(n * Freq), .groups = "drop")
})
B <- bind_rows(boot) %>%
  group_by(set, true) %>%
  summarise(lo = quantile(recall, 0.025, na.rm = TRUE), hi = quantile(recall, 0.975, na.rm = TRUE), .groups = "drop")
P <- D %>%
  group_by(set, true) %>%
  summarise(recall = mean(ok), n = n(), .groups = "drop") %>%
  left_join(B, by = c("set", "true"))
nn <- P %>% filter(set == "Clade A genes (674)") %>% select(true, n)
ord <- P %>% filter(set == "Clade B own model (all genes)") %>% arrange(desc(recall)) %>% pull(true)
lab <- setNames(sprintf("%s\n(n=%d)", nn$true, nn$n), nn$true)
P <- P %>% mutate(true = factor(true, ord), set = factor(set, c("Clade A genes (674)", "Clade B own model (all genes)")))
cols <- c("Clade A genes (674)" = "#cfa3c2", "Clade B own model (all genes)" = "#883268")


# ============================================================================
# Build the Panels
# ============================================================================

# ---- Panel A: per-environment recall ----
pa <- ggplot(P, aes(true, recall, fill = set)) +
  geom_col(position = position_dodge(0.8), width = 0.72) +
  geom_errorbar(aes(ymin = lo, ymax = hi), position = position_dodge(0.8), width = 0.25, linewidth = 0.4) +
  scale_fill_manual(values = cols, name = NULL) +
  scale_x_discrete(labels = lab) +
  scale_y_continuous(limits = c(0, 1), labels = scales::percent) +
  labs(x = NULL, y = "Share of the class called correctly", title = "Per-environment recall") +
  theme_minimal(base_size = 11) +
  theme(panel.grid.major.x = element_blank(), legend.position = "top",
        plot.title = element_text(face = "bold", size = 10.5), axis.text.x = element_text(size = 9))

# ---- Panel B: overall metrics ----
mlev <- c("Accuracy", "Macro F1", "Balanced accuracy\n(chance-adjusted)")
S <- read_csv(input_file("overall_metrics_bootstrap.csv"), show_col_types = FALSE) %>%
  filter(metric %in% c("accuracy", "macro_f1", "balanced_accuracy_adjusted")) %>%
  mutate(metric = factor(mlev, mlev))
Sl <- bind_rows(
  S %>% transmute(metric, set = "Clade A genes (674)", v = A674, lo = A674_lo, hi = A674_hi),
  S %>% transmute(metric, set = "Clade B own model (all genes)", v = B_all, lo = B_all_lo, hi = B_all_hi)
) %>% mutate(set = factor(set, names(cols)))
ref <- data.frame(metric = factor(c("Accuracy", "Balanced accuracy\n(chance-adjusted)"), levels(Sl$metric)), y = c(0.201, 0))
pb <- ggplot(Sl, aes(metric, v, fill = set)) +
  geom_col(position = position_dodge(0.8), width = 0.72) +
  geom_errorbar(aes(ymin = lo, ymax = hi), position = position_dodge(0.8), width = 0.25, linewidth = 0.4) +
  geom_point(data = ref, aes(x = metric, y = y,
             shape = "Reference level: always predicting the largest class\n(accuracy 0.20); chance (adjusted balanced accuracy 0)"),
             inherit.aes = FALSE, size = 3.2, fill = "white", colour = "black", stroke = 1) +
  scale_fill_manual(values = cols, guide = "none") +
  scale_shape_manual(values = 23, name = NULL) +
  scale_y_continuous(limits = c(0, 0.6)) +
  labs(x = NULL, y = NULL, title = "Overall (1,415 genomes)") +
  theme_minimal(base_size = 11) +
  theme(panel.grid.major.x = element_blank(), legend.position = "bottom", legend.text = element_text(size = 7.5),
        plot.title = element_text(face = "bold", size = 10.5), axis.text.x = element_text(size = 9))


# ============================================================================
# Assemble and Save
# ============================================================================

# ---- Assemble and save ----
fig <- (pa | pb) + plot_layout(widths = c(2.4, 1))
ggsave(fig_here("SupFig_S9B_cladeB_blocked_with_cladeA_genes.png"), fig, width = 14, height = 3.9, dpi = 300, bg = "white")
ggsave(fig_here("SupFig_S9B_cladeB_blocked_with_cladeA_genes.pdf"), fig, width = 14, height = 3.9, bg = "white")
