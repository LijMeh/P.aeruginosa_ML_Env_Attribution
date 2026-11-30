# ============================================================================
# Fig 4 statistics: variance partitioning of the three phenotypes
# ============================================================================
# Fig 4 statistics: variance partitioning of the three phenotypes (Elastase Production, Biofilm Fraction, Growth Rate)
# between Environment and phylogeny, on the table built by 01_build_experimental_data.R.
# Analysis: varpart (Environment vs phylogeny; phylogenetic eigenvectors = PCoA axes of cophenetic distances covering
# 80% of the positive-eigenvalue variance, capped at 10), partial-RDA unique fractions (9,999 permutations), adonis2
# marginal tests, PERMDISP checks.
# The random seed is fixed (set.seed(42)) so that the permutation tests reproduce.
#
# Inputs (under 00_data/Phenotypes/):
#   experimental_metadata.csv, experimental_tree.rds
# Output (same folder):
#   fig4_stats_output.txt
# Usage (from the repository root): ENV_ATTRIBUTION_DATA set; packages dplyr, readr, ape, vegan
#   Rscript 13_phenotypes/02_fig4_stats.R
# ============================================================================

# ============================================================================
# Load Libraries and Data
# ============================================================================

suppressPackageStartupMessages({
  library(dplyr)
  library(readr)
  library(ape)
  library(vegan)
})

source(here::here("00_R_configs", "config.R"))

set.seed(42)
OUT <- paste0(data_here("00_data", "Phenotypes"), "/")

meta <- read_csv(paste0(OUT, "experimental_metadata.csv"), show_col_types = FALSE)
tree <- readRDS(paste0(OUT, "experimental_tree.rds"))

# ============================================================================
# Prepare the Phenotype Matrix and Phylogenetic Axes
# ============================================================================

# ---- Strains with complete data ----
cols <- c("Elastase Production", "Biofilm Fraction", "Growth Rate")
keep <- complete.cases(meta[, cols], meta$Env, meta$treeNames)
df <- as.data.frame(meta[keep, ])
df$Env <- recode(df$Env, "Non-CF Human Infection" = "Acute Human Infection")

# ---- Scaled phenotype matrix (phenotypes without variation are dropped) ----
Y <- as.matrix(df[, cols, drop = FALSE])
sdv <- apply(Y, 2, sd, na.rm = TRUE)
Y <- scale(Y[, sdv > 0, drop = FALSE])
rownames(Y) <- df$treeNames

# ---- Match strains to the tree distances ----
phylo_dist <- cophenetic(tree)
ids <- intersect(df$treeNames, rownames(phylo_dist))
df <- df[match(ids, df$treeNames), ]
Y <- Y[match(ids, rownames(Y)), , drop = FALSE]
D <- phylo_dist[ids, ids]

# ---- Phylogenetic eigenvectors (PCoA axes of the cophenetic distances) ----
pcoa <- cmdscale(as.dist(D), eig = TRUE, add = TRUE, k = nrow(D) - 1)
pos <- which(pcoa$eig > 0)
phy_axes_all <- as.data.frame(pcoa$points[, pos, drop = FALSE])
phy_prop <- pcoa$eig[pos] / sum(pcoa$eig[pos])

# Keep the axes covering 80% of the positive-eigenvalue variance, at most 10
k_phy <- min(10, which(cumsum(phy_prop) >= 0.80)[1])
phy_axes <- phy_axes_all[, seq_len(k_phy), drop = FALSE]
colnames(phy_axes) <- paste0("Phy", seq_len(k_phy))

# ---- Environment design matrix ----
env_mm <- model.matrix(~ Env, data = df)[, -1, drop = FALSE]

# ============================================================================
# Variance Partitioning and Tests (Written to fig4_stats_output.txt)
# ============================================================================

sink(paste0(OUT, "fig4_stats_output.txt"), split = TRUE)

cat("Strains:", nrow(df), "| per environment:", paste(names(table(df$Env)), table(df$Env), collapse = "; "), "| phylogenetic axes kept:", k_phy, "\n\n")

# ---- Variance partitioning: Environment vs phylogeny ----
vp <- varpart(Y, env_mm, phy_axes)
print(vp)

# ---- Partial-RDA unique fractions ----
cat("\nUnique Environment fraction (controlling for phylogeny):\n")
print(anova.cca(rda(Y, env_mm, phy_axes), permutations = 9999))

cat("\nUnique Phylogeny fraction (controlling for environment):\n")
print(anova.cca(rda(Y, phy_axes, env_mm), permutations = 9999))

# ---- adonis2 marginal tests ----
adon_df <- cbind(data.frame(Env = factor(df$Env)), phy_axes)
print(adonis2(
  as.formula(paste("Y ~ Env +", paste(colnames(phy_axes), collapse = " + "))),
  data = adon_df,
  method = "euclidean",
  by = "margin"
))

# ---- PERMDISP checks ----
dY <- dist(Y, method = "euclidean")

cat("\nPERMDISP, Environment groups:\n")
print(permutest(betadisper(dY, factor(df$Env)), permutations = 9999))

cat("\nPERMDISP, phylogenetic clusters (k = 5):\n")
print(permutest(betadisper(dY, factor(df$cluster)), permutations = 9999))

cat("\nPERMDISP, Environment groups after removing phylogeny (residuals):\n")
print(permutest(
  betadisper(dist(residuals(rda(Y, phy_axes)), method = "euclidean"), factor(df$Env)),
  permutations = 9999
))

sink()
