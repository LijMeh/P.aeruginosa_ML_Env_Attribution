# ============================================================================
# Figure 5B statistics: correlation and group tests for the protein-family importance
# ============================================================================
# Computes the statistics that accompany the scatter plot of Fig5_B.R: the Spearman correlation of the
# shared families' log10 importance between the clades, and one-sided Mann-Whitney tests of shared
# families against families selected in only one clade (per clade, families with importance > 0 in that
# clade). Importance = summed global mean |SHAP| of a family's final genes in the clade. There is no
# multiple-testing correction (three tests, each reported separately).
#
# Input:
#   00_data/Figure_Processed_Data/Fig5/family_importance_table.csv   (family, imp_A, imp_B, label, group)
# Outputs (00_data/Figure_Processed_Data/Fig5/):
#   panel_B_statistics.csv     the tests (Spearman correlation; two one-sided Mann-Whitney tests)
#   panel_B_group_summary.csv  per clade and group (shared, clade only): n, median, quartiles, range,
#                              whiskers and outliers (1.5 x IQR rule on the log10 scale)
# Packages: dplyr, readr, here
# Run: Rscript 15_supplementaryFigureData/26_panel_B_statistics.R
# ============================================================================

# ============================================================================
# Load Libraries and Data
# ============================================================================
suppressPackageStartupMessages({
  library(here)
  library(dplyr)
  library(readr)
})

source(here("00_R_configs", "config.R"))

fig5_dir <- data_here("00_data", "Figure_Processed_Data", "Fig5")
d <- read_csv(file.path(fig5_dir, "family_importance_table.csv"), show_col_types = FALSE)

# ============================================================================
# Compute Statistics
# ============================================================================

# ---- Spearman correlation of the shared families' importance between the clades ----
sh <- d %>% filter(group == "shared")
ct <- cor.test(log10(sh$imp_A), log10(sh$imp_B), method = "spearman", exact = FALSE)

# ---- One-sided Mann-Whitney test and group summary for one clade ----
# imp = importance in the clade, own = clade name; only families with importance > 0 in the clade are used.
one <- function(imp, own) {
  b <- d %>%
    mutate(v = imp) %>%
    filter(v > 0) %>%
    mutate(g = ifelse(group == "shared", "Shared", paste(own, "only")))
  s <- b$v[b$g == "Shared"]
  o <- b$v[b$g != "Shared"]
  w <- wilcox.test(s, o, alternative = "greater")
  list(
    test = tibble(
      Test = "Mann-Whitney U (one-sided: shared greater than clade only)",
      Comparison = sprintf("%s importance: shared families vs families selected only in %s", own, own),
      n_group_1 = length(s),
      n_group_2 = length(o),
      estimate = NA_real_,
      statistic = unname(w$statistic),
      p_value = w$p.value
    ),
    summ = bind_rows(
      lapply(split(b$v, b$g), function(v) {
        bs <- boxplot.stats(log10(v))
        tibble(
          n = length(v),
          median = median(v),
          q25 = unname(quantile(v, .25)),
          q75 = unname(quantile(v, .75)),
          minimum = min(v),
          maximum = max(v),
          lower_whisker = 10^bs$stats[1],
          upper_whisker = 10^bs$stats[5],
          n_outliers = length(bs$out)
        )
      }),
      .id = "Group"
    ) %>%
      mutate(Clade = own, .before = 1)
  )
}

A <- one(d$imp_A, "Clade A")
B <- one(d$imp_B, "Clade B")

tests <- bind_rows(
  tibble(
    Test = "Spearman rank correlation (two-sided)",
    Comparison = "Shared families: log10 importance in Clade A against Clade B",
    n_group_1 = nrow(sh),
    n_group_2 = NA_integer_,
    estimate = unname(ct$estimate),
    statistic = unname(ct$statistic),
    p_value = ct$p.value
  ),
  A$test,
  B$test
)

# ============================================================================
# Write Outputs
# ============================================================================
write_csv(tests, file.path(fig5_dir, "panel_B_statistics.csv"))
write_csv(bind_rows(A$summ, B$summ), file.path(fig5_dir, "panel_B_group_summary.csv"))

print(as.data.frame(tests %>% mutate(across(where(is.numeric), ~ signif(., 4)))))
print(as.data.frame(bind_rows(A$summ, B$summ) %>% mutate(across(where(is.numeric), ~ signif(., 3)))))
