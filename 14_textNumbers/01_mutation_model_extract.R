# ============================================================================
# Extract mutation model estimates for the genes named in the text
# ============================================================================
# Extracts the estimated mutation probability (+/- SE, 95% CI) per environment, Tukey contrasts between environments and
# model coefficients for the genes named in the text (Clade A mutation models; analyses any / nosplit / lof).
#
# Requires: packages dplyr, lme4, emmeans, tibble, purrr; ENV_ATTRIBUTION_DATA set.
# Input (under 00_data/):
#   Mutation_Calling/models/CladeA/mutation_models_CladeA.RDS   fitted by 09_mutationCalling/07_fit_mutation_models.R
# Outputs (under 00_data/Text_Numbers/):
#   mutation_estimates_by_environment.csv
#   mutation_tukey_contrasts.csv
#   mutation_coefficients_vs_AdultCF.csv
# Run from the repository root:
#   Rscript 14_textNumbers/01_mutation_model_extract.R
# ============================================================================

# ============================================================================
# Load Libraries and Configuration
# ============================================================================

suppressPackageStartupMessages({
  library(dplyr)
  library(lme4)
  library(emmeans)
  library(tibble)
  library(purrr)
})
source(here::here("00_R_configs", "config.R"))

# ============================================================================
# Load Data
# ============================================================================

m <- readRDS(data_here("00_data", "Mutation_Calling", "models", "CladeA", "mutation_models_CladeA.RDS"))

# Genes named in the text (label = reference locus tag)
genes <- c(
  mucA = "PA0763",
  PA3110 = "PA3110",
  tonB2 = "PA0197",
  mexB = "PA0426",
  mexZ = "PA2020",
  fha1 = "PA0081",
  lasR = "PA1430",
  phzD1 = "PA4213",
  mexA = "PA0425"
)

# Mutation analyses to extract
an <- c(any = "any", nosplit = "nosplit", lof = "lof")

# Result lists: estimates (est), Tukey contrasts (con), coefficients (orr)
est <- list()
con <- list()
orr <- list()

# ============================================================================
# Extract Estimates, Contrasts and Coefficients
# ============================================================================

for (a in names(an)) for (lab in names(genes)) {
  u <- genes[[lab]]
  r <- m$results[[a]]$results_list[[u]]

  # ---- Skip genes without a fitted model ----
  if (is.null(r) || is.null(r$status) || r$status != "success") {
    est[[length(est) + 1]] <- tibble(analysis = a, gene = lab, unit = u, status = "not fitted")
    next
  }

  # ---- Estimated mutation probability per environment ----
  e <- tryCatch(
    as.data.frame(summary(emmeans(r$model, ~ Niche, type = "response"))),
    error = function(x) NULL
  )
  if (!is.null(e))
    est[[length(est) + 1]] <- tibble(
      analysis = a,
      gene = lab,
      unit = u,
      environment = as.character(e$Niche),
      probability = e$prob,
      SE = e$SE,
      ci_low = e$asymp.LCL,
      ci_high = e$asymp.UCL,
      n = r$niche_counts$n_niche[match(as.character(e$Niche), r$niche_counts$Niche)],
      changed = r$niche_counts$n_mutated_niche[match(as.character(e$Niche), r$niche_counts$Niche)],
      status = "ok"
    )

  # ---- Tukey contrasts between environments ----
  p <- tryCatch(
    as.data.frame(summary(
      contrast(emmeans(r$model, ~ Niche), method = "pairwise", adjust = "tukey"),
      infer = c(TRUE, TRUE)
    )),
    error = function(x) NULL
  )
  if (!is.null(p))
    con[[length(con) + 1]] <- tibble(
      analysis = a,
      gene = lab,
      contrast = as.character(p$contrast),
      odds_ratio = exp(p$estimate),
      or_low = exp(p$asymp.LCL),
      or_high = exp(p$asymp.UCL),
      p_tukey = p$p.value
    )

  # ---- Model coefficients as odds ratios ----
  cf <- as.data.frame(r$coef_summary)
  cf$term <- rownames(cf)
  orr[[length(orr) + 1]] <- tibble(
    analysis = a,
    gene = lab,
    term = cf$term,
    estimate = cf$Estimate,
    se = cf$`Std. Error`,
    p = cf$`Pr(>|z|)`,
    odds_ratio_vs_AdultCF = exp(cf$Estimate)
  )
}

# ============================================================================
# Write Outputs
# ============================================================================

bind_rows(est) %>%
  write.csv(data_here("00_data", "Text_Numbers", "mutation_estimates_by_environment.csv"), row.names = FALSE)
bind_rows(con) %>%
  write.csv(data_here("00_data", "Text_Numbers", "mutation_tukey_contrasts.csv"), row.names = FALSE)
bind_rows(orr) %>%
  write.csv(data_here("00_data", "Text_Numbers", "mutation_coefficients_vs_AdultCF.csv"), row.names = FALSE)
cat("done\n")
