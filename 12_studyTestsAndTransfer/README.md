# 12_studyTestsAndTransfer: study-held-out tests and cross-clade transfer

Tests how the final classifiers behave when the evaluation data come from studies, genomovars or clades that were not used for training. All commands are run from the repository root with `ENV_ATTRIBUTION_DATA` set to the directory that contains `00_data/`. The gene sets are fixed to the final lists (`Final_Genes/Clade{A,B}/`); the model is refit with the recipe of the final classifier (balanced class weights, 100 boosting rounds, seed 42, hyperparameters from `Final_Classifier/Clade{A,B}/final_model_training_record.json`) on Train and Monitor genomes only; the Test sets are used only in the cross-clade tests.

## studyHeldOut/
Leave-one-study-out (study = Assembly Submitter, studies with at least 20 genomes in the nine classes), compared with two baselines that hold out the same number of genomes per class: random genomes and whole clone clusters.
1. `01_study_folds.py A|B [min_genomes] [workers] [threads] [draws]`: study folds and matched random-genome folds. (`run_folds.sh` runs both clades.)
2. `02_summarize.py A|B`: accuracy per fold, pooled recall and AUROC per class, study folds versus random folds.
3. `04_within_fold_auroc.py A|B`: one-vs-rest AUROC within each fold and paired differences.
4. `05_clone_matched_folds.py A|B`: clone-matched baseline; summarise with `02_summarize.py A_clone` / `04_within_fold_auroc.py A_clone`. (`run_clone.sh`.)
`run_all_studyHeldOut.sh` runs steps 1 and 4 for both clades, one after the other.

### Statistics behind Dataset S1 sheet 3
Run after steps 1 to 4 (study folds, clone-matched folds, `02_summarize.py` and `04_within_fold_auroc.py` for `A`, `B`, `A_clone`, `B_clone`) and after `15_supplementaryFigureData/12_study_holdout_by_environment_table.py` and `13_pool_class_submitter_tables.py`.
5 `06_per_study_gaps.py A|B`: per study, accuracy with the study withheld, the two baselines (five random-genome folds; five clone-matched folds) and the gap to each (gap = study accuracy minus baseline mean on the same genomes, testable genomes only), plus the share of withheld genomes with a clone relative in training (study fold and its clone-matched folds). Sheets 3a and 3b.
6 `07_study_gap_tests.py`: per clade, two-sided Wilcoxon signed-rank tests of each gap against 0 and of the paired clone-matched minus random gap; Benjamini-Hochberg adjustment over the 6 tests. Sheet 3c.
7 `08_per_class_tables.py A|B`: per class, genomes, submitters, share from the largest submitter, recall with the study withheld against the clone-matched folds, within-fold AUROC. Sheets 3d and 3e and the submitter numbers of Fig. S4B.
8 `09_relatedness_share.py`: per environment (Clade A), the share of the random-genome versus study-withheld recall gap reproduced by clone-matched withholding. Sheet 3g.
Outputs are written to `00_data/Study_Tests/Tables/`. The clone-matched baseline withholds whole clone clusters (genomes at >= 99.99% ANI) per class until the study fold's count is reached; it does not draw single random genomes. Sheet 3 has no genomovar-resampling intervals: the ranges are the minimum and maximum over the five baseline draws.

## crossClade/
1. `01_cross_apply.py <A|B> <outdir>`: final classifier of one clade applied to the Test set of the other clade.
2. `02_random_gene_sets.py`: three random gene sets per clade, each the size of the other clade's final list (genes present in 1-99% of the clade's Train and Monitor genomes).
3. `run_cross_tests.sh`: step 1 for both directions and retraining of each clade with the other clade's final gene set (evaluated once on its own Test set). `run_random_baseline.sh`: retraining with the random gene sets.
4. `02_confusion_data.py`: six confusion matrices (own Test set, other clade's model, other clade's gene list) from the raw probabilities.
5. `03_summarize_retrain_random.py`: Test-set accuracy, macro F1 and chance-adjusted balanced accuracy of each clade's final model, of the clade retrained with the other clade's final gene set, and of the three random gene sets of that size; writes `Cross_Clade_Tests/figure_data/retrain_and_random_summary.csv` and `retrain_and_random_range.csv`.

## Inputs (under `00_data/`)
`Model_Input/` (`full_labelled.parquet`, `full_labelled_ids.csv`, `comprehensive_split_metadata.csv`, `Clade{A,B}/testTrainMetadata.csv`); `Final_Genes/Clade{A,B}/shap_genes_of_interest_blocked_model.csv`; `Final_Classifier/Clade{A,B}/` (record, model, `final_model_raw_probs.csv`).

## Outputs
- `Study_Tests/Clade{A,B}/`: `folds.csv`, `predictions.csv`, `fold_summary.csv`, `per_class*.csv`, `within_fold_auroc_*.csv`, `folds_clone.csv`, `clone_matched/`
- `Cross_Clade_Tests/`: `apply_model*_on_Test*/`, `retrain_*_with_*_genes/`, `random_sets/`, `random_*_draw*/`, `figure_data/`

## Requirements
Python packages `numpy`, `pandas`, `pyarrow`, `xgboost`, `scikit-learn`, `scipy`; the modules of `06_processModelOutputs/finalClassifier/` are imported.
