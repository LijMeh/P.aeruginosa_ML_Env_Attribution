# ============================================================================
# Figure 1B: Phylogeny of each clade with the environment of every genome and
# the phylogenetic depth of each environment
# ============================================================================
# For each clade the core-genome tree (outgroup removed) is drawn next to a strip
# that colors every genome by its environment. Below each environment, the
# consenTRAIT depth of that environment is given as percent sequence similarity
# (100 * (1 - 2 * mean depth)); values in bold with an asterisk are significantly
# clustered on the tree (Benjamini-Hochberg adjusted P < 0.05).
#
# Inputs  (per clade, in 00_data/Figure_Processed_Data/Clade<A|B>/):
#   phylo_filtered_rooted_treedata.RDS   rooted tree with a Niche annotation per tip
#   consenTrait_data.RDS                 consenTRAIT results per environment
# Outputs (in the figure directory):
#   Fig1B_phylo_tree_CladeA.png          12 x 7 in
#   Fig1B_phylo_tree_CladeB.png          12 x 8 in
# ============================================================================

# ---- Load Required Packages ----
suppressPackageStartupMessages({
  library(here)
  library(dplyr)
  library(tibble)
  library(ggplot2)
  library(ggtree)
  library(patchwork)
  library(ape)
  library(tidytree)
  library(treeio)
})

# ---- Load configuration ----
source(here("00_R_configs", "config.R"))
source(here("00_R_configs", "00_color_palette.R"))
source(here("00_R_configs", "00_figure_helpers.R"))

# ---- Input and Output Paths ----
input_dir  <- data_here("00_data", "Figure_Processed_Data")
treedata_file    <- function(clade) file.path(input_dir, paste0("Clade", clade), "phylo_filtered_rooted_treedata.RDS")
consentrait_file <- function(clade) file.path(input_dir, paste0("Clade", clade), "consenTrait_data.RDS")
output_file      <- function(clade) fig_here(paste0("Fig1B_phylo_tree_Clade", clade, ".png"))

# ---- Figure Size (inches) ----
fig_width <- 12
fig_height <- c(A = 7, B = 8)

# ---- Plot Each Clade ----
for (clade in clades) {

  tree_data <- readRDS(treedata_file(clade))
  consentrait_data <- readRDS(consentrait_file(clade))

  # Remove the outgroup from the tree
  outgroup_tips <- as_tibble(tree_data) %>%
    filter(Niche == "Outgroup") %>%
    pull(label)
  pruned_tree <- ape::drop.tip(tree_data@phylo, outgroup_tips)
  tree_tips <- pruned_tree$tip.label
  n_tips <- length(tree_tips)

  # Environment of every genome (outgroup and unlabeled genomes excluded)
  tip_niches <- as_tibble(tree_data) %>%
    select(label, Niche) %>%
    filter(!is.na(Niche), Niche != "Outgroup")
  all_niches <- unique(tip_niches$Niche)

  # Long table with one row per genome and environment it belongs to
  heatmap_long <- expand.grid(
    label = tree_tips,
    Niche = all_niches,
    stringsAsFactors = FALSE
  ) %>%
    mutate(
      value = as.integer(paste(label, Niche) %in% paste(tip_niches$label, tip_niches$Niche)),
      Niche = factor(Niche, levels = niche_order)
    ) %>%
    filter(value == 1)

  # ---- Positions that scale with the number of tips and the tree depth ----
  root_to_tip <- ape::node.depth.edgelength(pruned_tree)[seq_len(n_tips)]
  bar_options <- c(0.0005, 0.001, 0.002, 0.005, 0.01, 0.02, 0.05, 0.1)
  bar_width <- max(bar_options[bar_options <= max(root_to_tip) / 3], bar_options[1])
  y_scalebar <- -0.021 * n_tips
  y_depth_label <- -0.014 * n_tips
  y_lower <- -0.0035 * n_tips

  # ---- Tree Panel ----
  p.tree <- ggtree(pruned_tree, color = "darkgrey", size = .5) +
    geom_treescale(
      x = 0,
      y = y_scalebar,
      width = bar_width,
      offset = 0.5,
      fontsize = 3
    ) +
    coord_cartesian(ylim = c(y_lower, n_tips + 0.5), clip = "off") +
    theme(plot.margin = margin(0, 5, 45, 5))

  # ---- Environment Strip with Phylogenetic Depth ----
  depth_labels <- consentrait_data %>%
    filter(!is.na(Niche), Niche != "Outgroup") %>%
    mutate(
      Niche = factor(Niche, levels = niche_order),
      depth_label = paste0(sprintf("%.2f", 100 * (1 - 2 * Mean_depth)), "%", ifelse(P_adj < 0.05, "*", "")),
      fontface = ifelse(P_adj < 0.05, "bold", "plain")
    )

  p.heatmap <- ggplot(
    heatmap_long,
    aes(
      x = Niche,
      y = factor(label, levels = rev(tree_tips)),
      fill = Niche,
      color = Niche
    )
  ) +
    geom_tile(width = 0.9, height = 1, size = 0.3) +
    scale_fill_manual(values = niche_colors, na.value = "white") +
    scale_color_manual(values = niche_colors) +
    scale_x_discrete(position = "top") +
    theme_void() +
    theme(
      legend.position = "none",
      axis.text.x.top = element_text(angle = 45, hjust = 0, vjust = 0.1),
      axis.ticks.x.top = element_blank(),
      axis.text.y = element_blank(),
      axis.ticks.y = element_blank()
    ) +
    labs(x = NULL, y = NULL) +
    geom_text(
      data = depth_labels,
      aes(x = Niche, y = y_depth_label, label = depth_label, fontface = fontface),
      inherit.aes = FALSE,
      vjust = 1,
      hjust = .9,
      size = 3.5,
      angle = 45
    ) +
    coord_cartesian(clip = "off", ylim = c(0.5, n_tips + 0.5)) +
    theme(plot.margin = margin(0, 25, 50, 0)) +
    scale_y_discrete(limits = rev(tree_tips))

  # ---- Combine and Save ----
  p.tree_figure <- p.tree + p.heatmap + plot_layout(widths = c(2, 3))

  ggsave(
    filename = output_file(clade),
    plot = p.tree_figure,
    width = fig_width,
    height = fig_height[[clade]],
    dpi = 300
  )
}
