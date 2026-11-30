# ============================================================================
# Supplementary Figure S1C: environments across the 50 largest Clade A
# genomovars
# ============================================================================
# Counts the analysed Clade A genomes (the nine final environment classes) per
# genomovar and environment and shows the 50 largest genomovars, ordered by
# size. Top: stacked bars of genomes per environment. Bottom: which of the nine
# environments each genomovar contains.
#
# Input:
#   00_data/Figure_Processed_Data/CladeA/testTrainMetadata.csv
#       one row per genome (columns Niche and Genomovar_Cluster used)
# Outputs (in the figure directory):
#   SupFig_S1C_top50_genomovars_CladeA.png (300 dpi), .pdf   13 x 7.5 in
#   SupFig_S1C_top50_genomovar_counts.csv   genomes per genomovar and environment
# Packages: dplyr, tidyr, stringr, forcats, ggplot2, patchwork, here
# Run from the repository root:
#   Rscript 07_plotsAndStats/supplement/SupFig_S1C_top50_genomovars_CladeA.R
# ============================================================================

# ============================================================================
# Load Packages and Configuration
# ============================================================================
suppressPackageStartupMessages({
  library(here)
  library(dplyr)
  library(tidyr)
  library(stringr)
  library(forcats)
  library(ggplot2)
  library(patchwork)
})
source(here("00_R_configs", "config.R"))

# ============================================================================
# Palette and Environment Labels
# ============================================================================

# ---- Environment colours ----
col <- c("Adult CF" = "#F3BA36", "Pediatric CF" = "#F7D074", "Bronchiectasis" = "#E36B2E",
         "Hospital" = "#727272", "Aquatic" = "#9CBED2", "Blood" = "#7F4348",
         "Urinary" = "#A8441B", "Wound" = "#C57066", "Fecal" = "#B89C8D")

# ---- Metadata Niche label -> environment name (several spellings are accepted) ----
niche_map <- c("Bronchiectasis" = "Bronchiectasis", "CF" = "Adult CF",
               "early.CF" = "Pediatric CF", "Early CF" = "Pediatric CF", "Early.CF" = "Pediatric CF",
               "Urinary" = "Urinary", "Wound" = "Wound", "Blood" = "Blood",
               "Aquatic" = "Aquatic", "Ocean" = "Aquatic",
               "Hospital Environment" = "Hospital", "Hospital.Environment" = "Hospital",
               "Rectal/Feces" = "Fecal", "Rectal-Feces" = "Fecal", "Rectal.Feces" = "Fecal",
               "Gastrointestinal" = "Fecal")

# ============================================================================
# Count Genomes per Genomovar and Environment
# ============================================================================

# ---- Read the metadata and keep genomes with a recognised environment ----
md <- read.csv(data_here("00_data", "Figure_Processed_Data", "CladeA", "testTrainMetadata.csv"), stringsAsFactors = FALSE) %>%
  mutate(Niche = recode(Niche, !!!niche_map, .default = NA_character_)) %>%
  filter(!is.na(Niche))

# ---- The 50 largest genomovars ----
top <- md %>%
  count(Genomovar_Cluster, name = "n") %>%
  slice_max(n, n = 50, with_ties = FALSE) %>%
  pull(Genomovar_Cluster)

# ---- Genomes per genomovar and environment, genomovars ordered by size ----
cnt <- md %>%
  filter(Genomovar_Cluster %in% top) %>%
  count(Genomovar_Cluster, Niche, name = "count")
ord <- cnt %>%
  group_by(Genomovar_Cluster) %>%
  summarise(t = sum(count)) %>%
  arrange(desc(t)) %>%
  pull(Genomovar_Cluster)
cnt <- cnt %>%
  mutate(Genomovar_Cluster = factor(Genomovar_Cluster, ord), Niche = factor(Niche, names(col)))

# ---- Write the count table ----
write.csv(cnt %>% arrange(Genomovar_Cluster, Niche), fig_here("SupFig_S1C_top50_genomovar_counts.csv"), row.names = FALSE)

# ============================================================================
# Build the Figure
# ============================================================================

# ---- Top: stacked bars of genomes per environment ----
pb <- ggplot(cnt, aes(Genomovar_Cluster, count, fill = Niche)) +
  geom_col() +
  scale_fill_manual(values = col, name = "Environment") +
  scale_y_continuous(expand = expansion(mult = c(0, .03))) +
  labs(x = NULL, y = "Genomes") +
  theme_bw(base_size = 12) +
  theme(axis.text.x = element_blank(), axis.ticks.x = element_blank(), panel.grid.major.x = element_blank())

# ---- Bottom: which environments each genomovar contains ----
comp <- cnt %>%
  complete(Genomovar_Cluster, Niche, fill = list(count = 0)) %>%
  mutate(fill_var = ifelse(count > 0, as.character(Niche), NA), Niche = factor(Niche, rev(names(col))))
pt <- ggplot(comp, aes(Genomovar_Cluster, Niche)) +
  geom_tile(aes(fill = fill_var), colour = "white", width = .95, height = .95) +
  scale_fill_manual(values = col, na.value = "grey95", guide = "none") +
  labs(x = "Genomovar (ordered by size)", y = "Present") +
  theme_bw(base_size = 12) +
  theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = .5, size = 7), panel.grid = element_blank())

# ---- Combine the two panels ----
g <- pb / pt + plot_layout(heights = c(3, 2), guides = "collect")

# ============================================================================
# Save and Report
# ============================================================================
ggsave(fig_here("SupFig_S1C_top50_genomovars_CladeA.png"), g, width = 13, height = 7.5, dpi = 300, bg = "white")
ggsave(fig_here("SupFig_S1C_top50_genomovars_CladeA.pdf"), g, width = 13, height = 7.5, bg = "white")
cat(sprintf("top-50 genomovars: %d genomes of %d labelled\n", sum(cnt$count), nrow(md)))
