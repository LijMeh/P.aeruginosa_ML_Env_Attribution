#!/usr/bin/env python3
# ============================================================================
# Share of the study-withholding recall gap reproduced by clone-matched withholding
# ============================================================================
# Share of the study-withholding recall gap that is reproduced by phylogenetically matched (clone-matched) withholding,
# per environment, Clade A (Dataset S1, sheet 3g; Fig. S4A). Needs 15_supplementaryFigureData/12_study_holdout_by_environment_table.py.
# Per environment, from the pooled recall (all tested study folds):
#   gap = random-genome recall minus study-withheld recall;
#   part due to relatedness = random-genome recall minus clone-matched recall;
#   remaining study effect = clone-matched recall minus study-withheld recall;
#   share of the gap due to relatedness = (random minus clone-matched) / (random minus study withheld).
# Also counted: the study folds tested for the environment (rows with a recall), and those with >= 10 genomes of the
# environment. An environment is marked as plotted when it has >= 3 study folds of >= 10 genomes.
#
# Input (under 00_data/):
#   Figure_Processed_Data/Supplement/study_holdout/study_holdout_by_environment.csv
#       columns environment, study, genomes_held_out, recall_study_withheld, phylo_matched_mean/_min/_max,
#       random_genomes_mean/_min/_max, pooled
# Output:
#   Study_Tests/Tables/study_holdout_pooled.csv     one row per environment, ordered by study-withheld recall
#                                                   (highest first) with the plotted environments first
# Environment variable: ENV_ATTRIBUTION_DATA (directory containing 00_data). Requires pandas.
# Run from the repository root:
#   python 12_studyTestsAndTransfer/studyHeldOut/09_relatedness_share.py
# ============================================================================

# ============================================================================
# Import Libraries
# ============================================================================
import os
from pathlib import Path
import pandas as pd

# ============================================================================
# Load the Per-Environment Recall Table
# ============================================================================
DATA_ROOT = Path(os.environ.get("ENV_ATTRIBUTION_DATA", ".")) / "00_data"
D = pd.read_csv(DATA_ROOT / "Figure_Processed_Data" / "Supplement" / "study_holdout" / "study_holdout_by_environment.csv")
# per-fold rows and the pooled row of each environment
per, pooled = D[~D.pooled], D[D.pooled].set_index("environment")

# ============================================================================
# One Row per Environment
# ============================================================================
rows = []
for env, p in pooled.iterrows():
    f = per[per.environment == env]
    rows.append(dict(
        environment=env,
        study_folds_tested=len(f),
        genomes_held_out=int(p.genomes_held_out),
        folds_with_10_or_more_genomes=int((f.genomes_held_out >= 10).sum()),
        random_mean=p.random_genomes_mean,
        random_min=p.random_genomes_min,
        random_max=p.random_genomes_max,
        clone_matched_mean=p.phylo_matched_mean,
        clone_matched_min=p.phylo_matched_min,
        clone_matched_max=p.phylo_matched_max,
        study_withheld=p.recall_study_withheld,
    ))
R = pd.DataFrame(rows)

# ============================================================================
# Gap Decomposition and Output
# ============================================================================
R["gap_random_minus_study"] = R.random_mean - R.study_withheld
R["part_due_to_relatedness"] = R.random_mean - R.clone_matched_mean
R["remaining_study_effect"] = R.clone_matched_mean - R.study_withheld
R["share_of_gap_due_to_relatedness"] = R.part_due_to_relatedness / R.gap_random_minus_study
R["plotted"] = (R.folds_with_10_or_more_genomes >= 3).astype(int)
R = R.sort_values(["plotted", "study_withheld"], ascending=[False, False], kind="stable")

out = DATA_ROOT / "Study_Tests" / "Tables"
out.mkdir(parents=True, exist_ok=True)
R.to_csv(out / "study_holdout_pooled.csv", index=False)
print(R.round(4).to_string(index=False))
