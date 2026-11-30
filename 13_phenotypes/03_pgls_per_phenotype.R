# ============================================================================
# Per-phenotype Environment effect with phylogenetic GLS
# ============================================================================
# Per-phenotype test of an Environment effect with phylogenetic correlation (phylogenetic GLS).
# Primary model: gls(phenotype ~ Env) with Pagel's lambda correlation on the pruned strain tree (lambda = 1 is Brownian
# motion, 0 = no phylogenetic signal); lambda is chosen by profile ML on a grid from 0 to 1 in steps of 0.05 (the free
# optimiser of nlme can leave the valid range, as it did for biofilm), and the F test treats it as fixed;
# F test of Env (marginal, ML); Benjamini-Hochberg across the three phenotypes; pairwise contrasts by emmeans with Tukey
# adjustment.
# Sensitivity: Brownian (lambda fixed at 1), no phylogeny (lambda fixed at 0, ordinary least squares), and a
# square-root transform for elastase (right-skewed with zeros).
#
# Inputs (under 00_data/Phenotypes/):
#   experimental_metadata.csv, experimental_tree.rds   (from 01_build_experimental_data.R)
# Outputs (same folder):
#   pgls_env_tests.csv, pgls_pairwise.csv, pgls_group_summary.csv, pgls_output.txt
# Usage (from the repository root): ENV_ATTRIBUTION_DATA set; packages dplyr, readr, ape, nlme, emmeans
#   Rscript 13_phenotypes/03_pgls_per_phenotype.R
# ============================================================================

# ============================================================================
# Load Libraries and Data
# ============================================================================

suppressPackageStartupMessages({
  library(dplyr)
  library(readr)
  library(ape)
  library(nlme)
  library(emmeans)
})

source(here::here("00_R_configs", "config.R"))

OUT <- paste0(data_here("00_data", "Phenotypes"), "/")
meta <- read_csv(paste0(OUT, "experimental_metadata.csv"), show_col_types = FALSE)
tree <- readRDS(paste0(OUT, "experimental_tree.rds"))

# ---- Environment factor and strain order of the tree ----
meta$Env <- factor(
  recode(meta$Env, "Non-CF Human Infection" = "Acute Human Infection"),
  c("Cystic Fibrosis", "Acute Human Infection", "Environmental")
)
df <- as.data.frame(meta)
rownames(df) <- df$treeNames
df <- df[tree$tip.label, ]

# ============================================================================
# Model Functions
# ============================================================================

phen <- c("Elastase Production", "Biofilm Fraction", "Growth Rate")

# fit(y, how, data): gls of y ~ Env with Pagel's lambda correlation on the tree.
#   how = "brownian": lambda fixed at 1; "none": lambda fixed at 0 (ordinary least squares);
#   otherwise lambda is chosen by profile ML on a grid from 0 to 1 in steps of 0.05.
# The chosen lambda is stored as attribute "lam" of the returned model.
fit <- function(y, how, data) {
  d <- data
  d$y <- y

  # One model with lambda fixed at l (l = 0 is an ordinary least-squares fit)
  one <- function(l) if (l == 0) gls(y ~ Env, data = d, method = "ML") else gls(y ~ Env, data = d, correlation = corPagel(l, tree, form = ~treeNames, fixed = TRUE), method = "ML")

  if (how == "brownian") return(structure(one(1), lam = 1))
  if (how == "none") return(structure(one(0), lam = 0))

  # Profile ML over the lambda grid; grid values whose fit fails get a log-likelihood of -Inf
  g <- seq(0, 1, 0.05)
  ll <- sapply(g, function(l) {
    m <- try(one(l), silent = TRUE)
    if (inherits(m, "try-error")) -Inf else as.numeric(logLik(m))
  })
  l <- g[which.max(ll)]
  structure(one(l), lam = l)
}

getlam <- function(m) attr(m, "lam")

# ============================================================================
# Fit the Models for Each Phenotype (Written to pgls_output.txt)
# ============================================================================

# R collects the Env tests of every phenotype and model; P collects the pairwise contrasts of the primary models
R <- list()
P <- list()
sink(paste0(OUT, "pgls_output.txt"), split = TRUE)

for (ph in c(phen, "Elastase Production (sqrt)")) {
  y <- if (ph == "Elastase Production (sqrt)") sqrt(df[["Elastase Production"]]) else df[[ph]]

  for (how in c("lambda", "brownian", "none")) {

    # ---- Fit the model ----
    m <- try(fit(y, how, df), silent = TRUE)
    if (inherits(m, "try-error")) {
      cat(ph, how, "FAILED:", as.character(m), "\n")
      next
    }

    # ---- F test of Env (marginal) ----
    a <- anova(m, type = "marginal")
    R[[length(R) + 1]] <- tibble(
      phenotype = ph,
      model = how,
      lambda = getlam(m),
      F = a$`F-value`[2],
      df1 = a$numDF[2],
      df2 = m$dims$N - m$dims$p,
      p = a$`p-value`[2],
      logLik = as.numeric(logLik(m))
    )

    # ---- Primary model: print the results and compute pairwise contrasts (Tukey) ----
    if (how == "lambda" && !grepl("sqrt", ph)) {
      cat("\n====", ph, "(primary: Pagel's lambda) ====\n")
      print(summary(m)$tTable)
      cat("lambda =", round(getlam(m), 3), "\n")
      print(a)

      dd <- df
      dd$y <- y
      pw <- as.data.frame(pairs(emmeans(m, ~ Env, data = dd, mode = "df.error"), adjust = "tukey"))
      P[[length(P) + 1]] <- cbind(phenotype = ph, pw)
      print(pw)
    }
  }
}

sink()

# ============================================================================
# Write Outputs
# ============================================================================

# ---- Env tests with Benjamini-Hochberg across the three phenotypes (primary model) ----
T <- bind_rows(R)
T$p_BH_primary <- NA
i <- T$model == "lambda" & !grepl("sqrt", T$phenotype)
T$p_BH_primary[i] <- p.adjust(T$p[i], "BH")
write_csv(T, paste0(OUT, "pgls_env_tests.csv"))

# ---- Pairwise contrasts ----
write_csv(bind_rows(P), paste0(OUT, "pgls_pairwise.csv"))

# ---- Group summary ----
write_csv(
  df %>%
    group_by(Env) %>%
    summarise(n = n(), across(all_of(phen), list(mean = mean, sd = sd, median = median), .names = "{.col} | {.fn}")),
  paste0(OUT, "pgls_group_summary.csv")
)

print(as.data.frame(T %>% mutate(across(where(is.numeric), ~ signif(., 3)))))
