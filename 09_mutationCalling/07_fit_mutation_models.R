# ============================================================================
# Mixed-effects models of mutation probability per gene and environment (one clade)
# ============================================================================
# For each gene unit of one clade, fits  Mutated ~ Niche + (1 | Genomovar_Cluster)  (binomial, logit link),
# with Adult CF as the reference environment (model functions: glmm_functions.R; same model as 07_plotsAndStats/Fig3_C.R).
# Three analyses are run per clade:
#   any     = Mutated if the status is anything other than Functional (contig splits count as alternative function)
#   nosplit = as "any", with the contig-split genomes removed
#   lof     = loss of function ("No function") against everything else
#
# Input :
#   analysis_input_Clade<A|B>.csv.gz    from 06_prepare_analysis_tables.py; columns gene, Gene.Name, Genome, Niche,
#                                       Clade, Genomovar_Cluster, Mutation, Mut_Status, Mut_Type
# Output (in the output directory):
#   ExactNPerGroup_*, PublicationStats_*, PairwiseComparisons_*, ModelStatus_* (CSV) for the three analyses
#                                       (suffixes AnyMutation, NoContigSplits, LossOfFunction)
#   mutation_models_Clade<A|B>.RDS      all fitted models and the three input tables
# Environment variable: MUT_MAX_GENES (optional, integer): analyse only the first N genes (quick test).
#         ENV_ATTRIBUTION_DATA is used only to build the example paths below.
# Requires: dplyr, tidyr, tibble, purrr, ggplot2, lme4, emmeans, multcompView.
# Usage (repository root):
#   Rscript 09_mutationCalling/07_fit_mutation_models.R \
#     $ENV_ATTRIBUTION_DATA/00_data/Mutation_Calling/analysis_input_CladeA.csv.gz A \
#     $ENV_ATTRIBUTION_DATA/00_data/Mutation_Calling/models/CladeA
# ============================================================================

# ============================================================================
# Load Libraries
# ============================================================================
suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(tibble)
  library(purrr)
  library(ggplot2)
  library(lme4)
  library(emmeans)
  library(multcompView)
})

# ============================================================================
# Arguments and Model Functions
# ============================================================================
args <- commandArgs(trailingOnly = TRUE)
in_csv <- args[1]
clade <- args[2]
out_dir <- args[3]
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
source("09_mutationCalling/glmm_functions.R")

# ============================================================================
# Load Data and Prepare the Three Input Tables
# ============================================================================
df <- read.csv(in_csv, stringsAsFactors = FALSE) %>% as_tibble()

# ---- Genes to analyse ----
genes <- unique(as.character(df$gene))
# optional: limit to the first N genes for a quick test
if (as.integer(Sys.getenv("MUT_MAX_GENES", "0")) > 0) genes <- head(genes, as.integer(Sys.getenv("MUT_MAX_GENES")))
message("Clade ", clade, ": ", nrow(df), " rows, ", length(genes), " genes, ", n_distinct(df$Genome), " genomes")

# ---- Table without contig splits, and table for the loss-of-function analysis ----
df_nosplit <- df %>% filter(Mutation != "Contig split")
df_lof <- df %>%
  mutate(
    Mut_Status = case_when(
      Mut_Status == "No function" ~ "No function",
      Mut_Status != "No function" ~ "Functional",
      TRUE ~ NA_character_
    )
  )

# ============================================================================
# Fit the Models of One Analysis and Write Its Tables
# ============================================================================
run <- function(d, wt, case, name) {
  # ---- Fit one model per gene ----
  res <- run_glmer_analysis(
    df_input = d,
    reference_name = paste0("PAO1 whole gene, Clade ", clade),
    random_effect_var = c("Genomovar_Cluster"),
    niche_ref = "Adult CF",
    mut_wt_values = wt,
    mut_case_values = case,
    genes_to_analyze = genes
  )

  # ---- Write the summary tables ----
  generate_statistical_methods_summary(
    res,
    d,
    exact_n_export_path = file.path(out_dir, paste0("ExactNPerGroup_", name, ".csv"))
  )
  format_publication_stats(res$coef_flat, export_path = file.path(out_dir, paste0("PublicationStats_", name, ".csv")))
  format_pairwise_comparison_table(
    res$interpretation_summary,
    export_path = file.path(out_dir, paste0("PairwiseComparisons_", name, ".csv"))
  )

  # ---- Model status of every gene ----
  status <- tibble(
    gene = names(res$results_list),
    status = map_chr(res$results_list, ~ .x$status),
    reason = map_chr(
      res$results_list,
      ~ if (!is.null(.x$reason)) .x$reason else if (!is.null(.x$error_message)) .x$error_message else NA_character_
    )
  )
  write.csv(status, file.path(out_dir, paste0("ModelStatus_", name, ".csv")), row.names = FALSE)
  message(name, ": models ", paste(names(table(status$status)), table(status$status), collapse = ", "))
  res
}

# ============================================================================
# Run the Three Analyses and Save the Models
# ============================================================================
results <- list(
  any = run(df, "Functional", NULL, "AnyMutation"),
  nosplit = run(df_nosplit, "Functional", NULL, "NoContigSplits"),
  lof = run(df_lof, "Functional", "No function", "LossOfFunction")
)
saveRDS(
  list(clade = clade, results = results, input_any = df, input_nosplit = df_nosplit, input_lof = df_lof),
  file.path(out_dir, paste0("mutation_models_Clade", clade, ".RDS"))
)
message("done")
