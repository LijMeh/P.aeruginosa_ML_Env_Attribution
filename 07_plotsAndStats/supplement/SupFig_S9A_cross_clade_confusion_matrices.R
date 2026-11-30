# ============================================================================
# Supplementary Figure S9A: transfer of the models between clades, confusion matrices
# ============================================================================
# Three panels in a row. Each shows a confusion matrix (genome counts; tile shade =
# proportion of the true environment's genomes) beside bars of the actual accuracy
# (recall of each true environment) and the null accuracy (share of all
# predictions that fall in the environment).
#   Left:   final Clade A model applied to the Clade B test set
#   Middle: final Clade B model applied to the Clade A test set
#   Right:  Clade B genomes classified with the Clade A final genes, genomovar-blocked
#           cross-validation (out-of-fold predictions)
#
# Inputs (00_data/Figure_Processed_Data/Supplement/; one row per genome, columns
# true and pred = true and predicted environment):
#   cross_clade_transfer/predictions_modelA_on_TestB.csv
#   cross_clade_transfer/predictions_modelB_on_TestA.csv
#       predicted environment = highest-probability class of the cross-applied final
#       model (Cross_Clade_Tests/apply_model{A,B}_on_Test{B,A}/raw_probs.csv)
#   clade_B_with_clade_A_genes/predictions_cladeA_genes.csv
#       out-of-fold predictions (columns genomovar, true, pred) written by
#       15_supplementaryFigureData/08_summarizeBlockedWithCladeAGenes.py
# Outputs (in the figure directory):
#   SupFig_S9A_cross_clade_confusion_matrices.png (300 dpi) and .pdf   14 x 5.6 in
# Packages: here, dplyr, tidyr, ggplot2, patchwork
# Run from anywhere inside the repository:
#   Rscript 07_plotsAndStats/supplement/SupFig_S9A_cross_clade_confusion_matrices.R
# ============================================================================

# ============================================================================
# Load Packages and Configuration
# ============================================================================
suppressPackageStartupMessages({
  library(here)
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(patchwork)
})

# ---- Load configuration ----
source(here("00_R_configs", "config.R"))


# ============================================================================
# Inputs and Labels
# ============================================================================

# ---- Input path ----
pairs_file <- function(folder, file) data_here("00_data", "Figure_Processed_Data", "Supplement", folder, file)

# ---- Labels ----
env_labels <- c("Aquatic", "Hospital", "Adult CF", "Pediatric CF", "Bronchiectasis",
                "Blood", "Urinary", "Fecal", "Wound")
niche_map <- c("Bronchiectasis" = "Bronchiectasis", "CF" = "Adult CF", "Early CF" = "Pediatric CF",
               "Urinary" = "Urinary", "Wound" = "Wound", "Blood" = "Blood", "Aquatic" = "Aquatic",
               "Hospital Environment" = "Hospital", "Rectal-Feces" = "Fecal", "Adult CF" = "Adult CF",
               "Pediatric CF" = "Pediatric CF", "Hospital" = "Hospital", "Fecal" = "Fecal")


# ============================================================================
# Define the Functions
# ============================================================================

# ---- Confusion matrix from per-genome labels (rows true, columns predicted) ----
cm_from_pairs <- function(f) {
  d <- read.csv(f)
  d$true <- niche_map[d$true]
  d$pred <- niche_map[d$pred]
  stopifnot(!anyNA(d$true), !anyNA(d$pred))
  table(factor(d$true, env_labels), factor(d$pred, env_labels)) %>% unclass() %>% as.matrix()
}

# ---- Panel: heat tiles plus actual/null bars ----
panel <- function(m, title, tag) {
  long <- as.data.frame(as.table(m))
  names(long) <- c("True", "Pred", "n")
  long <- long %>%
    group_by(True) %>%
    mutate(row_pct = ifelse(sum(n) > 0, n / sum(n), 0)) %>%
    ungroup() %>%
    mutate(True = factor(True, env_labels), Pred = factor(Pred, env_labels))
  actual <- diag(m) / rowSums(m) * 100
  null <- colSums(m) / sum(m) * 100
  acc <- data.frame(category = factor(env_labels, env_labels), actual = actual[env_labels], null = null[env_labels]) %>%
    pivot_longer(c(actual, null), names_to = "type", values_to = "accuracy")
  pc <- ggplot(long, aes(Pred, True, fill = row_pct)) +
    geom_tile(color = "white", linewidth = 0.8) +
    geom_text(aes(label = n), size = 2.6, color = "black") +
    scale_fill_gradient(low = "white", high = "#883268", limits = c(0, 1), breaks = seq(0, 0.8, 0.1), guide = "none") +
    labs(x = "Predicted labels", y = "True labels", title = title) +
    theme_minimal(base_size = 12) +
    theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 8.5), axis.text.y = element_text(size = 9),
          axis.title.x = element_text(size = 10, margin = margin(t = 10)),
          axis.title.y = element_text(size = 10, margin = margin(r = 20)),
          legend.position = "none", panel.grid = element_blank(),
          plot.title = element_text(size = 10, face = "bold", hjust = 0))
  lab_df <- acc %>%
    group_by(category) %>%
    mutate(y_pos = ifelse(type == "actual", pmax(accuracy, max(accuracy[type == "null"]) + 70), accuracy),
           col = ifelse(type == "actual", "grey50", "black")) %>%
    ungroup()
  pa <- ggplot(acc, aes(category, accuracy, fill = type, alpha = type)) +
    geom_col(position = "identity", width = 0.7) +
    geom_text(data = lab_df, aes(label = sprintf("%.1f%%", accuracy), y = y_pos, colour = col),
              hjust = -0.1, size = 2.6, alpha = 1, show.legend = FALSE) +
    scale_colour_identity() +
    scale_fill_manual(values = c(actual = "#cfa3c2", null = "#883268"),
                      labels = c(actual = "Actual Accuracy", null = "Null Accuracy"), name = "Accuracy Type") +
    scale_alpha_manual(values = c(actual = 0.5, null = 1), guide = "none") +
    coord_flip() +
    scale_y_continuous(expand = expansion(mult = c(0, 1.7))) +
    theme_void(base_size = 11) +
    theme(legend.title = element_text(size = 11), legend.text = element_text(size = 10))
  (pc | pa) + plot_layout(widths = c(1.15, 1))
}

# ============================================================================
# Build and Save the Figure
# ============================================================================

# ---- Build the three panels ----
M <- list(A = cm_from_pairs(pairs_file("cross_clade_transfer", "predictions_modelA_on_TestB.csv")),
          B = cm_from_pairs(pairs_file("cross_clade_transfer", "predictions_modelB_on_TestA.csv")),
          C = cm_from_pairs(pairs_file("clade_B_with_clade_A_genes", "predictions_cladeA_genes.csv")))
tit <- c(A = "Clade A model on Test B", B = "Clade B model on Test A",
         C = "Clade B, Clade A genes (blocked CV)")
ps <- lapply(names(M), function(k) panel(M[[k]], tit[[k]], k))

# ---- Assemble and save (accuracy legend shown once) ----
fig <- wrap_plots(ps, ncol = 3) + plot_layout(guides = "collect") & theme(legend.position = "bottom")
ggsave(fig_here("SupFig_S9A_cross_clade_confusion_matrices.png"), fig, width = 14, height = 5.6, dpi = 300, bg = "white")
ggsave(fig_here("SupFig_S9A_cross_clade_confusion_matrices.pdf"), fig, width = 14, height = 5.6, bg = "white")
