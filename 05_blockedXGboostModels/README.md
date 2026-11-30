# 05_blockedXGboostModels

Blocked (leave-one-genomovar-out) XGBoost models. For each genomovar, a model is trained on the training genomes of all other genomovars (per-model ANOVA selection of the top 20,000 features) and evaluated on the training-split genomes of the withheld genomovar only. SHAP values are computed for the same genomes.

A **round** is one environment grouping of the blocked cross-validation; it is defined by a `round<N>.yaml` file that maps each niche label to a class (round 6 = the final nine-environment grouping).

Run from the repository root with `ENV_ATTRIBUTION_DATA` set to the directory that contains `00_data/`.

| Path | Purpose |
|---|---|
| `trainBlocks.py` | Training, evaluation and SHAP functions (`holdout_loop`). Imported by the drivers; driver scripts set `FEATURES`, `LABELS`, `SPLITS`, `HYPOTHESIS`, `NUM_CLASSES`, `DROP`. |
| `round1.yaml` ... `round6.yaml` | Clade A round definitions. |
| `cladeA_drivers/` | Clade A drivers, in running order: `01_run_one.py` (one model), `02_run_all.py` (all models of the chosen rounds in parallel), `03_merge_and_checks.py` (per-round `holdout_stats.csv` and checks). `clade_a_common.py` holds shared paths. Same structure and settings as the Clade B drivers. |
| `rounds_cladeB/` | Clade B round definitions (`round1`-`round6`). |
| `cladeB_drivers/` | Clade B drivers, in running order: `01_run_one.py` (one model), `02_run_all.py` (all models of the chosen rounds in parallel), `03_merge_and_checks.py` (per-round `holdout_stats.csv` and checks), `04_after_run.sh` (waits, resumes, merges, per-class accuracy). `clade_b_common.py` holds shared paths. |

## Clade A

Input: `00_data/Model_Input/CladeA/Blocked/` (from `04_modelInputPrep/15_buildBlockedInputsCladeA.py`; Train_A genomes only).
Output: `00_data/Blocked_Models/CladeA/<round>/` (models, hyperparameters, SHAP tables, `holdout_stats.csv`); logs and checks in `00_data/Blocked_Cross_Results/CladeA/`.

```bash
export ENV_ATTRIBUTION_DATA=/path/to/data_directory
python 04_modelInputPrep/15_buildBlockedInputsCladeA.py
python 05_blockedXGboostModels/cladeA_drivers/02_run_all.py --processes 10 --threads 15
python 05_blockedXGboostModels/cladeA_drivers/03_merge_and_checks.py
```

Models are trained on CPU, and each evaluation and SHAP computation uses a plain DMatrix containing only the withheld genomovar's Train genomes. A model counts as finished when `holdout_stats_<genomovar>.csv` exists, so an interrupted run can be restarted with the same command. Use `--rounds round6` to run only the final nine-environment grouping.

## Clade B

Input: `00_data/Model_Input/CladeB/Blocked/` (from `04_modelInputPrep/11_buildBlockedInputsCladeB.py`).
Output: `00_data/Blocked_Models/CladeB/<round>/` (models, hyperparameters, SHAP tables, `holdout_stats.csv`); logs and checks in `00_data/Blocked_Cross_Results/CladeB/`.

```bash
export ENV_ATTRIBUTION_DATA=/path/to/data_directory
python 05_blockedXGboostModels/cladeB_drivers/02_run_all.py --processes 10 --threads 15
python 05_blockedXGboostModels/cladeB_drivers/03_merge_and_checks.py
```

A model counts as finished when `holdout_stats_<genomovar>.csv` exists, so an interrupted run can be restarted with the same command.

## Next step

`06_processModelOutputs/00_collectFinalRoundShap.sh <A|B>` links the SHAP files of round 6 (the final nine-environment grouping) into `Blocked_Models/Clade<X>/SHAP_Values/`, where the gene-filtering steps read them.

Requirements: `environment/ENVIRONMENT.txt` (xgboost, scikit-learn, optuna, shap, pandas, pyarrow, pyyaml, tqdm).
