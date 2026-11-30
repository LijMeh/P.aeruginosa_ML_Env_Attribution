# ============================================================================
# Process Model Performance from Blocked Models
# ============================================================================
# Computes the per-environment accuracy and normalized accuracy of the blocked
# models for each of the six environment-grouping rounds, to select which
# environments are used for the blocked model that supplies the feature (SHAP)
# importances.
#
# Input:  00_data/Blocked_Models/CladeA/round<k>/holdout_stats.csv, k = 1..6
#         (written by 05_blockedXGboostModels/cladeA_drivers/03_merge_and_checks.py)
# Output: tables printed to the console (one per round).
# Usage (from the repository root): Rscript 06_processModelOutputs/01_evaluateBlockedModels.R
# ============================================================================

# ---- Load Required Packages ----
library(here)

# ---- Load configuration and setup ----
source(here("00_R_configs", "config.R"))
source(here("00_R_configs", "00_setup.R"))
source(here("00_R_configs", "00_color_palette.R"))
source(here("00_R_configs", "00_functions.R"))

# ---- Load Blocked Data ----
localPath <- file.path("00_data", "Blocked_Models", "CladeA")

firstRound <- read.csv(data_here(localPath, "round1", "holdout_stats.csv"))
secondRound <- read.csv(data_here(localPath, "round2", "holdout_stats.csv"))
thirdRound <- read.csv(data_here(localPath, "round3", "holdout_stats.csv"))
fourthRound <- read.csv(data_here(localPath, "round4", "holdout_stats.csv"))
fifthRound <- read.csv(data_here(localPath, "round5", "holdout_stats.csv"))
sixthRound <- read.csv(data_here(localPath, "round6", "holdout_stats.csv"))


# ---- Parse Accuracies Per Round ----
parsed_firstRound_Envs <- firstRound %>% 
  calc_env_accuracy() %>% 
  calc_normalized_accuracy() %>%
  mutate(
    ENV = ifelse(ENV == "Gastrointestinal", "Rectal-Feces", ENV)
  )

parsed_firstRound_Envs %>% filter(normalized_accuracy > 0)

parsed_secondRound_Envs <- secondRound %>% 
  calc_env_accuracy() %>% 
  calc_normalized_accuracy()

parsed_secondRound_Envs %>% filter(normalized_accuracy > 0)

parsed_thirdRound_Envs <- thirdRound %>% 
  calc_env_accuracy() %>% 
  calc_normalized_accuracy()

parsed_thirdRound_Envs %>% filter(normalized_accuracy > 0)

parsed_fourthRound_Envs <- fourthRound %>% 
  calc_env_accuracy() %>% 
  calc_normalized_accuracy()

parsed_fourthRound_Envs %>% filter(normalized_accuracy > 0)

parsed_fifthRound_Envs <- fifthRound %>% 
  calc_env_accuracy() %>% 
  calc_normalized_accuracy()

parsed_fifthRound_Envs %>% filter(normalized_accuracy > 0)

parsed_sixthRound_Envs <- sixthRound %>% 
  calc_env_accuracy() %>% 
  calc_normalized_accuracy()

parsed_sixthRound_Envs %>% filter(normalized_accuracy > 0)

# ============================================================================
# Reading the rounds
# ============================================================================
# Normalized accuracy is 0 at chance and 1 for perfect prediction of the
# withheld genomovars. The six rounds differ in how environments are grouped.
#
# Round 1: many environments have negative normalized accuracy.
#
# Rounds 2-4:
# - Pneumonia is predicted better when combined into Other Lung than as its
#   own category or as Other Clinical.
#   - Round 2: Pneumonia: -0.0275, Other Lung: 0.0815
#   - Round 3: Other Clinical (with Pneumonia): -0.000858, Other Lung: 0.116
#   - Round 4: Other Lung (with Pneumonia): 0.209
# - Aquatic is about as accurate with or without Ocean; merging Ocean into
#   Aquatic removes the Ocean category, which is predicted poorly on its own.
#   - Round 2: Aquatic: 0.0741, Ocean: -0.0449
#   - Round 3: Aquatic: 0.0533, Other Environmental: -0.0692
#   - Round 4: Aquatic (with Ocean): 0.0470
# - Hospital is predicted worse when combined with the broader Human Environment.
#   - Round 2: Hospital: 0.338, Built Environment: -0.0588, Waste Water: -0.0588
#   - Round 3: Hospital: 0.279, Human Environment (Built + Waste Water): -0.0769
#   - Round 4: Human Environment (with Hospital + Built + Waste Water): 0.207
# - Other Clinical, Animal and Other Environmental are predicted poorly or only
#   at the cutoff in every grouping tried and are not used as classes.
#
# Rounds 5-6: round 6 (the final nine-environment grouping) performs best;
# Pneumonia is not a class in it.
# ============================================================================
