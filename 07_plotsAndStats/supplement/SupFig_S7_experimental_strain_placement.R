# ============================================================================
# Supplementary Figure S7: placement of the 47 analysed experimental strains on
# the Clade A phylogeny
# ============================================================================
# The Clade A tree is drawn as a phylogram with branch lengths (outgroup tips
# excluded), grey tree, scale bar at the bottom left. The 47 analysed strains are
# named in one column to the right of the tree, coloured by source group; an
# arrow points from each name to the tree tip of the closest dataset genome by
# average nucleotide identity (or, where that genome is not in the tree, to a
# close relative). Figure size 7.2 x 7 in; the tree itself is 4.8 in wide.
#
# Inputs:
#   00_data/Phylogeny/phylo_filtered_rooted_treedata_A.RDS
#       treedata object of the Clade A tree (made by
#       10_phylogenyAndDepth/01_prepare_tree_data.R); tip annotation column
#       Niche, outgroup tips have Niche == "Outgroup"
#   00_data/Figure_Processed_Data/Supplement/strain_placement/strain_arrow_targets.csv
#       strain, group, arrow_tip (tree tip label the arrow points to); made by
#       15_supplementaryFigureData/21_strain_arrow_targets.R from the fastANI
#       placement (scripts 15 to 20 in the same folder)
# Outputs (in the figure directory):
#   SupFig_S7_experimental_strain_placement.png (300 dpi) and .pdf
# Packages: here, ape, treeio, ggtree, ggplot2, dplyr, readr
# Run from anywhere inside the repository:
#   Rscript 07_plotsAndStats/supplement/SupFig_S7_experimental_strain_placement.R
# ============================================================================

# ============================================================================
# Load Packages and Data
# ============================================================================
suppressPackageStartupMessages({
  library(here)
  library(ape)
  library(treeio)
  library(ggtree)
  library(ggplot2)
  library(dplyr)
  library(readr)
})
source(here("00_R_configs", "config.R"))

# ---- Clade A tree and the arrow target of each strain ----
td <- readRDS(data_here("00_data", "Phylogeny", "phylo_filtered_rooted_treedata_A.RDS"))
F <- read_csv(
  data_here("00_data", "Figure_Processed_Data", "Supplement", "strain_placement", "strain_arrow_targets.csv"),
  show_col_types = FALSE
) %>%
  rename(tip = arrow_tip)

# ============================================================================
# Drop Outgroup Tips and Set the Scale Bar
# ============================================================================
outgroup_tips <- as_tibble(td) %>%
  filter(Niche == "Outgroup") %>%
  pull(label)
pruned_tree <- ape::drop.tip(td@phylo, outgroup_tips)
n_tips <- Ntip(pruned_tree)
root_to_tip <- ape::node.depth.edgelength(pruned_tree)[seq_len(n_tips)]

# Scale bar: the largest listed width that is at most a third of the longest root-to-tip distance
bar_options <- c(0.0005, 0.001, 0.002, 0.005, 0.01, 0.02, 0.05, 0.1)
bar_width <- max(bar_options[bar_options <= max(root_to_tip) / 3], bar_options[1])
y_scalebar <- -0.021 * n_tips
y_lower <- -0.0035 * n_tips

# ============================================================================
# Tree and Arrow Targets
# ============================================================================
p <- ggtree(pruned_tree, color = "darkgrey", size = .5)

# ---- Tip coordinates ----
dd <- p$data %>%
  filter(isTip) %>%
  select(tip = label, x, y)
xmax <- max(dd$x)
ymax <- max(dd$y)

# ---- Strains with their group colour and arrow-target tip, in tree order ----
cols <- c("Cystic Fibrosis" = "#F3BA36", "Acute Human Infection" = "#B6502B", "Environmental" = "#9CA780")
S <- F %>%
  left_join(dd, by = "tip") %>%
  mutate(group = factor(group, names(cols))) %>%
  arrange(desc(y))
stopifnot(!anyNA(S$x))

# ============================================================================
# Layout of the Names Column
# ============================================================================
# names evenly spaced in one column, in tree order (arrows do not cross)
ytop <- n_tips * 1.06
S$ly <- seq(n_tips * 1.025, ymax * 0.012, length.out = nrow(S))
xl <- xmax * 1.075
fig_w <- 7.2
xup <- xmax * (fig_w - 0.14) / 4.8

# ============================================================================
# Plot and Save
# ============================================================================
g <- p +
  geom_treescale(x = 0, y = y_scalebar, width = bar_width, offset = 0.5, fontsize = 3) +
  geom_segment(data = S, aes(x = xl - xmax * .006, xend = x + xmax * .005, y = ly, yend = y),
               colour = "grey30", linewidth = .2,
               arrow = arrow(length = unit(1.1, "mm"), type = "closed", angle = 20)) +
  geom_text(data = S, aes(x = xl, y = ly, label = strain, colour = group), hjust = 0, size = 2.3, fontface = "bold") +
  geom_text(data = tibble(label = names(cols), y = ytop * c(0.975, 0.945, 0.915)),
            aes(x = xup * 0.02, y = y, label = label, colour = label),
            hjust = 0, size = 3.2, fontface = "bold", inherit.aes = FALSE) +
  scale_colour_manual(values = cols, guide = "none") +
  scale_x_continuous(limits = c(0, xup), expand = c(0, 0)) +
  coord_cartesian(ylim = c(y_lower, ytop), clip = "off") +
  theme(plot.margin = margin(0, 5, 45, 5), legend.position = "none")

ggsave(fig_here("SupFig_S7_experimental_strain_placement.png"), g, width = fig_w, height = 7, dpi = 300, bg = "white")
ggsave(fig_here("SupFig_S7_experimental_strain_placement.pdf"), g, width = fig_w, height = 7)
