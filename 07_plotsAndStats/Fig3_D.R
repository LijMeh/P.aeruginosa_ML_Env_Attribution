# ============================================================================
# Figure 3D: Network of environments linked by shared predictive genes
# ============================================================================
# Each node is an environment. Two environments are joined by an edge whose
# weight is the summed mean absolute SHAP value of the genes that point the same
# way in both environments (presence of the gene predicts both, or absence of the
# gene predicts both). Thicker, darker edges mean more shared predictive gene
# content. Two versions are drawn: all genes of the final gene set, and only the
# gene-environment combinations at or above the importance threshold.
#
# Inputs (per clade, in 00_data/Figure_Processed_Data/Clade<A|B>/):
#   final_genes_by_env.csv   one row per gene and environment with Consensus_Pres_Summary,
#                            mean_shap_pres, mean_shap_abs and above_threshold
# Outputs (in the figure directory):
#   Fig3D_env_network_all_CladeA.png, Fig3D_env_network_important_CladeA.png (and Clade B)   6 x 5 in
# ============================================================================

# ---- Load Required Packages ----
suppressPackageStartupMessages({
  library(here)
  library(dplyr)
  library(stringr)
  library(igraph)
  library(tidygraph)
  library(ggraph)
  library(ggplot2)
})

# ---- Load configuration ----
source(here("00_R_configs", "config.R"))
source(here("00_R_configs", "00_color_palette.R"))
source(here("00_R_configs", "00_figure_helpers.R"))

# ---- Input and Output Paths ----
genes_file <- function(clade) data_here("00_data", "Figure_Processed_Data", paste0("Clade", clade), "final_genes_by_env.csv")
output_file <- function(clade, version) fig_here(paste0("Fig3D_env_network_", version, "_Clade", clade, ".png"))

# ---- Functions ----

# Edge weights: summed mean |SHAP| of genes shared by an environment pair that
# point the same way (both presence-expected or both absence-expected)
build_edges <- function(gene_table) {
  envs <- unique(gene_table$Env)
  pairs <- combn(envs, 2, simplify = FALSE)

  edge_list <- lapply(pairs, function(pair) {
    env1 <- gene_table %>% filter(Env == pair[1])
    env2 <- gene_table %>% filter(Env == pair[2])
    columns <- c("gene", "Consensus_Pres_Summary", "mean_shap_pres", "mean_shap_abs")
    shared <- merge(env1[, columns], env2[, columns], by = "gene", suffixes = c("_1", "_2"))

    # Genes whose presence points to both environments
    presence <- shared$Consensus_Pres_Summary_1 == "Presence_Expected" &
      shared$Consensus_Pres_Summary_2 == "Presence_Expected"
    presence_weight <- sum(
      rowMeans(cbind(abs(shared$mean_shap_pres_1[presence]), abs(shared$mean_shap_pres_2[presence])), na.rm = TRUE),
      na.rm = TRUE
    )

    # Genes whose absence points to both environments
    absence <- shared$Consensus_Pres_Summary_1 == "Absence_Expected" &
      shared$Consensus_Pres_Summary_2 == "Absence_Expected"
    absence_weight <- sum(
      rowMeans(cbind(abs(shared$mean_shap_abs_1[absence]), abs(shared$mean_shap_abs_2[absence])), na.rm = TRUE),
      na.rm = TRUE
    )

    data.frame(from = pair[1], to = pair[2], weight = presence_weight + absence_weight)
  })

  do.call(rbind, edge_list) %>% filter(weight > 0)
}

# Draw the network (fixed seed for the layout)
plot_network <- function(edges) {
  set.seed(44)
  node_label <- function(name) str_replace_all(str_replace(name, "Bronchiectasis", "Bronch-\nectasis"), " ", "\n")

  as_tbl_graph(edges, directed = FALSE) %>%
    ggraph(layout = "stress", weights = weight) +
    geom_edge_link(aes(width = weight, color = weight), alpha = 0.7) +
    scale_edge_width_continuous(range = c(1, 6), guide = "none") +
    scale_edge_color_gradient(name = "Shared SHAP", low = "white", high = "#883268") +
    geom_node_point(aes(color = name), size = 15) +
    scale_color_manual(values = niche_colors, name = NULL, guide = "none") +
    geom_node_text(aes(label = node_label(name)), color = NA, size = 2.2) +
    geom_node_text(
      aes(label = node_label(name)),
      data = function(x) filter(x, name %in% c("Adult CF", "Pediatric CF")),
      color = "black", size = 2.2
    ) +
    geom_node_text(
      aes(label = node_label(name)),
      data = function(x) filter(x, !name %in% c("Adult CF", "Pediatric CF")),
      color = "white", size = 2.2
    ) +
    theme_graph(base_family = "sans") +
    theme(legend.position = "right") +
    scale_x_continuous(expand = expansion(mult = c(.15, .15))) +
    scale_y_continuous(expand = expansion(mult = c(.15, .15)))
}

# ---- Plot Each Clade ----
for (clade in clades) {

  gene_table <- read.csv(genes_file(clade), check.names = FALSE, stringsAsFactors = FALSE)

  # All genes of the final gene set
  ggsave(
    filename = output_file(clade, "all"),
    plot = plot_network(build_edges(gene_table)),
    width = 6, height = 5, dpi = 300
  )

  # Only gene-environment combinations at or above the importance threshold
  ggsave(
    filename = output_file(clade, "important"),
    plot = plot_network(build_edges(gene_table %>% filter(above_threshold %in% c(TRUE, "TRUE")))),
    width = 6, height = 5, dpi = 300
  )
}
