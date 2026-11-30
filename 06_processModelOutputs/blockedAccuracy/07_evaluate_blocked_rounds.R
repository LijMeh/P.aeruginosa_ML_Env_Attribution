# ==============================================================================
# Blocked cross-validation (Clade A or Clade B): per-round, per-environment normalized
# accuracy for rounds 1-6 and, for Clade B, the round 7 / round 8 variants.
#
# Same calculation as 06_processModelOutputs/01_evaluateBlockedModels.R.
# calc_env_accuracy() and calc_normalized_accuracy() are defined below with the
# model-name filter "_holdout$": the
# rows of holdout_stats.csv written by trainBlocks.py for a model trained blind
# to a genomovar and evaluated on that genomovar.
#
# Input:  <ROUNDS_DIR>/<round name>/holdout_stats.csv for every round
#         (default: 00_data/Blocked_Models/Clade<CLADE>)
# Output: OUT_CSV, one table with all rounds
#         (default: 00_data/Blocked_Cross_Results/Clade<CLADE>/clade<CLADE>_round_env_accuracy.csv)
# Environment variables: ENV_ATTRIBUTION_DATA (directory that contains 00_data), CLADE (A or B; default B), ROUNDS_DIR, OUT_CSV.
# Usage (from the repository root): CLADE=A Rscript 06_processModelOutputs/blockedAccuracy/07_evaluate_blocked_rounds.R
#
# The script does not choose a round; it lays out each round's per-environment
# normalized accuracy for review.
# ==============================================================================

library(dplyr)
library(stringr)
library(tidyr)

CLADE <- Sys.getenv("CLADE", "B")
DATA_ROOT <- file.path(Sys.getenv("ENV_ATTRIBUTION_DATA", "."), "00_data")
DATA_DIR <- file.path(DATA_ROOT, "Blocked_Cross_Results", paste0("Clade", CLADE))
ROUNDS_DIR <- Sys.getenv("ROUNDS_DIR", file.path(DATA_ROOT, "Blocked_Models", paste0("Clade", CLADE)))
OUT_CSV <- Sys.getenv("OUT_CSV", file.path(DATA_DIR, paste0("clade", CLADE, "_round_env_accuracy.csv")))
dir.create(dirname(OUT_CSV), showWarnings = FALSE, recursive = TRUE)
stopifnot(nzchar(ROUNDS_DIR), nzchar(OUT_CSV))

# ---- calc_env_accuracy: per-environment accuracy of the "_holdout" rows ----
calc_env_accuracy <- function(df, blocked = TRUE) {
  if (blocked == TRUE) {
    df <- df %>% filter(str_detect(model, "_holdout$"))
  } else {
    df <- df %>% filter(str_detect(model, "_baseline$"))
  }

  env_results <- lapply(seq_len(nrow(df)), function(i) {
    true_envs <- str_extract_all(df$True.Labels[i], "'([^']+)'")[[1]]
    pred_envs <- str_extract_all(df$Predicted.Labels[i], "'([^']+)'")[[1]]
    true_envs <- gsub("'", "", true_envs)
    pred_envs <- gsub("'", "", pred_envs)
    data.frame(ENV = true_envs, Correct = true_envs == pred_envs, stringsAsFactors = FALSE)
  })

  env_results_df <- bind_rows(env_results)

  env_results_df %>%
    group_by(ENV) %>%
    summarise(n = n(), correct = sum(Correct), wrong = n - correct, accuracy = correct / n) %>%
    arrange(desc(accuracy))
}

# ---- calc_normalized_accuracy: accuracy rescaled so that 0 = chance ----
calc_normalized_accuracy <- function(env_df) {
  num_unique_envs <- env_df %>% distinct(ENV) %>% nrow()
  prob_random <- 100 / num_unique_envs
  env_df %>%
    mutate(normalized_accuracy = ((accuracy * 100 - prob_random) / (100 - prob_random)))
}

# ---- Load + parse each round ----
round_names <- paste0("round", 1:6)
round_results <- list()
for (round_name in round_names) {
  path <- file.path(ROUNDS_DIR, round_name, "holdout_stats.csv")
  if (!file.exists(path)) {
    message("Missing: ", path, " -- skipping ", round_name)
    next
  }
  df <- read.csv(path)
  # trainBlocks.py's holdout_stats.csv saves its row-name index (the
  # genomovar model id, e.g. "Cluster_55_holdout") as an unnamed first
  # column; read.csv() names it "X", but calc_env_accuracy() expects "model".
  names(df)[1] <- "model"
  round_results[[round_name]] <- df %>%
    calc_env_accuracy() %>%
    calc_normalized_accuracy() %>%
    arrange(desc(normalized_accuracy))
}

for (name in names(round_results)) {
  cat("\n=== ", name, " (genomovar-holdout accuracy per environment) ===\n")
  print(as.data.frame(round_results[[name]]), row.names = FALSE)
}

# ---- Combined table for side-by-side review ----
combined <- bind_rows(round_results, .id = "round")
write.csv(combined, OUT_CSV, row.names = FALSE)
cat("\nSaved combined table to", OUT_CSV, "\n")
