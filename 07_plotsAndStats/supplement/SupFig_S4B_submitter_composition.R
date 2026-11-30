# ============================================================================
# Supplementary Figure S4B: submitter composition of each environment
# ============================================================================
# Stacked bars, one panel per clade. Each bar is one environment; segments are
# the share of the environment's genomes contributed by its largest, 2nd, ...,
# 5th submitter and by all other submitters. Text above each bar gives the
# environment's genome count and number of submitters.
#
# Inputs (in 00_data/Figure_Processed_Data/Supplement/submitter_composition/,
# made by 15_supplementaryFigureData/13_pool_class_submitter_tables.py and
# 14_submitter_share_table.R):
#   submitter_shares.csv           clade, cls (environment), who (rank group),
#                                  n, tot, share
#   pool_class_submitter_A.csv     cls, submitter, n (Clade A genomes)
#   pool_class_submitter_B.csv     same columns for Clade B
# Outputs (in the figure directory):
#   SupFig_S4B_submitter_composition.png (300 dpi) and .pdf, 9.5 x 7 in
# Packages: here, ggplot2, dplyr, readr, scales
# Run from anywhere inside the repository: Rscript 07_plotsAndStats/supplement/SupFig_S4B_submitter_composition.R
# ============================================================================

# ---- Load Required Packages ----
suppressPackageStartupMessages({
  library(here)
  library(ggplot2)
  library(dplyr)
  library(readr)
})

# ---- Load configuration ----
source(here("00_R_configs", "config.R"))

# ---- Input and Output Paths ----
input_dir <- data_here("00_data", "Figure_Processed_Data", "Supplement", "submitter_composition")

# ---- Palette and environment order ----
cls_lv <- c("Adult CF", "Pediatric CF", "Bronchiectasis", "Hospital", "Aquatic",
            "Blood", "Urinary", "Wound", "Fecal")
pal <- c(top1 = "#883268", top2 = "#9d4f80", top3 = "#b27099", top4 = "#cfa3c2",
         top5 = "#e0c4d8", "all others" = "#f1e3ec")

# ---- Load data ----
P <- read_csv(file.path(input_dir, "submitter_shares.csv"), show_col_types = FALSE)

# ---- Genome and submitter counts per environment ----
nsub <- bind_rows(lapply(c("A", "B"), function(cl) {
  read_csv(file.path(input_dir, paste0("pool_class_submitter_", cl, ".csv")), show_col_types = FALSE) %>%
    group_by(cls) %>%
    summarise(tot = sum(n), nsub = n_distinct(submitter), .groups = "drop") %>%
    mutate(clade = paste("Clade", cl))
}))

P <- P %>%
  mutate(who = factor(who, c("all others", paste0("top", 5:1))),
         cls = factor(cls, cls_lv))
lab <- nsub %>%
  mutate(cls = factor(cls, cls_lv),
         l = sprintf("%s genomes,\n%d submitters", format(tot, big.mark = ","), nsub))

# ---- Plot ----
p <- ggplot(P, aes(cls, share, fill = who)) +
  geom_col(width = .75, colour = "white", linewidth = .25) +
  geom_text(data = lab, aes(cls, 1.02, label = l), inherit.aes = FALSE,
            size = 2.4, vjust = 0, lineheight = .9) +
  facet_wrap(~clade, ncol = 1) +
  scale_fill_manual(values = pal,
                    labels = c("all other submitters", "5th", "4th", "3rd", "2nd", "largest submitter"),
                    breaks = c("all others", paste0("top", 5:1)),
                    name = "Submitter rank\nwithin environment") +
  scale_y_continuous(labels = scales::percent, expand = expansion(mult = c(0, .12))) +
  labs(x = NULL, y = "Share of the environment's genomes") +
  theme_minimal(base_size = 10) +
  theme(panel.grid.major.x = element_blank(), panel.grid.minor = element_blank(),
        strip.text = element_text(face = "bold"),
        axis.text.x = element_text(angle = 30, hjust = 1))

# ---- Save ----
ggsave(fig_here("SupFig_S4B_submitter_composition.png"), p, width = 9.5, height = 7, dpi = 300, bg = "white")
ggsave(fig_here("SupFig_S4B_submitter_composition.pdf"), p, width = 9.5, height = 7, bg = "white")
