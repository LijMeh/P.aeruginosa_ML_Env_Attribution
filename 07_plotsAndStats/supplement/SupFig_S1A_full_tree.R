# ============================================================================
# Supplementary Figure S1A: full Pseudomonas aeruginosa phylogeny with clades
# and divergent Clade A subgroups
# ============================================================================
# Core-genome tree of all genomes (Clades A, B and C) rooted on the PA7
# outgroup. Tip colour = clade. Two divergent Clade A subgroups (Subgroup 2 and
# Subgroup 3, which are treated as part of Clade A) are coloured separately and
# labelled beside their tips. Four genomes whose clade label places them inside
# the other clade's part of the tree are not drawn.
#
# Inputs:
#   00_data/Phylogeny/parsnp_output/parsnp.tree
#       Parsnp core-genome tree of all genomes (Newick; tip labels are genome
#       file names; written by 03_pangenomics/09_parsnp.sh)
#   00_data/Figure_Processed_Data/Supplement/full_tree/genome_groups.csv
#       one row per genome: genome, clade, genomovar, group
#       (group = Clade A, Clade B, Clade C, Subgroup 2 or Subgroup 3)
# Outputs (in the figure directory):
#   SupFig_S1A_full_tree.png (300 dpi), SupFig_S1A_full_tree.pdf   10 x 12 in
# Packages: ape, ggtree, ggplot2, dplyr, readr, here
# Run from the repository root: Rscript 07_plotsAndStats/supplement/SupFig_S1A_full_tree.R
# ============================================================================

# ---- Load packages ----
suppressPackageStartupMessages({library(here); library(ape); library(ggtree); library(ggplot2); library(dplyr); library(readr)})

# ---- Load configuration ----
source(here("00_R_configs", "config.R"))

# ---- Load tree and genome groups ----
tr <- read.tree(data_here("00_data", "Phylogeny", "parsnp_output", "parsnp.tree"))
tr$tip.label <- gsub("\\.fna$", "", tr$tip.label)
grp <- read_csv(data_here("00_data", "Figure_Processed_Data", "Supplement", "full_tree", "genome_groups.csv"), show_col_types = FALSE) %>%
  filter(!genome %in% c("GCA_028683235_1", "GCA_003976125_1", "GCA_039570425_1", "GCA_003055425_1"))

# ---- Root on the outgroup ----
outgroup <- grep("^PA7_", tr$tip.label, value = TRUE)
tr <- root(tr, outgroup = outgroup, resolve.root = TRUE)
tr <- keep.tip(tr, union(outgroup, intersect(tr$tip.label, grp$genome)))

# ---- Tip groups and colours ----
d <- data.frame(label = tr$tip.label) %>%
  left_join(grp %>% select(label = genome, group), by = "label") %>%
  mutate(group = ifelse(label %in% outgroup, "Outgroup", group))
cols <- c("Clade A" = "#6F9DB8", "Clade B" = "#A8441B", "Clade C" = "#883268", "Outgroup" = "black",
          "Subgroup 2" = "#2E8B57", "Subgroup 3" = "#C2185B")
lev <- c("Clade A", "Clade B", "Clade C", "Subgroup 2", "Subgroup 3", "Outgroup")
leg <- c("Clade A" = "Clade A", "Clade B" = "Clade B", "Clade C" = "Clade C",
         "Subgroup 2" = "Clade A subgroup 2 (25 genomovars, 109 genomes)",
         "Subgroup 3" = "Clade A subgroup 3 (Cluster_48, 35 genomes)", "Outgroup" = "Outgroup")
d$group <- factor(d$group, lev)

# ---- Plot ----
p <- ggtree(tr, layout = "rectangular", linewidth = 0.3, colour = "grey65") %<+% d +
  geom_tippoint(aes(colour = group, size = group), alpha = 0.9, na.rm = TRUE) +
  scale_colour_manual(values = cols, breaks = lev, labels = leg[lev], name = NULL, na.translate = FALSE) +
  scale_size_manual(values = c("Clade A" = 0.7, "Clade B" = 0.7, "Clade C" = 0.7, "Subgroup 2" = 1.4, "Subgroup 3" = 1.4, "Outgroup" = 0.7), guide = "none") +
  guides(colour = guide_legend(override.aes = list(size = 2.5))) +
  theme(legend.position = "right")

# ---- Subgroup labels beside the subgroup tips ----
pd <- p$data %>% filter(isTip, group %in% c("Subgroup 2", "Subgroup 3"))
lab <- pd %>% group_by(group) %>% summarise(x = max(x), y = mean(y), .groups = "drop") %>%
  mutate(text = c("Subgroup 2" = "subgroup 2", "Subgroup 3" = "subgroup 3")[as.character(group)])
p <- p + geom_text(data = lab, aes(x = x, y = y, label = text, colour = group), hjust = -0.15, size = 3, inherit.aes = FALSE, show.legend = FALSE) +
  coord_cartesian(clip = "off")

# ---- Save ----
ggsave(fig_here("SupFig_S1A_full_tree.png"), p, width = 10, height = 12, dpi = 300, bg = "white")
ggsave(fig_here("SupFig_S1A_full_tree.pdf"), p, width = 10, height = 12, bg = "white")
