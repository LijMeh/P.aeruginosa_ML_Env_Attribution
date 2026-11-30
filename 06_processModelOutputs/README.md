# 06_processModelOutputs: from blocked-model outputs to the final gene set and classifier

This stage evaluates the blocked cross-validation models of `05_blockedXGboostModels`, turns their SHAP values into a filtered gene set per clade (breadth, study-bias, importance threshold, study-confinement filter), and fits and evaluates the final classifier on that gene set.

## Set-up
- Run every command from the repository root.
- Set `ENV_ATTRIBUTION_DATA` to the directory that contains `00_data/`. All inputs and outputs below are under `00_data/`.
- `CLADE` (`A` or `B`) selects the clade for the R scripts `03_processShapBestModel.R` and `05_addGeneDataToSHAP.R`; `IMPORTANCE_T` (default `0.001`) is the importance threshold on mean |SHAP|.
- Python: pandas, numpy, pyarrow, scipy, xgboost, scikit-learn, optuna, biopython, pyyaml. R: the packages loaded by `00_R_configs/00_setup.R`. External tool: CD-HIT (`cd-hit` on PATH).

## Running order
| Step | Script | Reads | Writes |
|---|---|---|---|
| 1 | `01_evaluateBlockedModels.R` | `Blocked_Models/CladeA/round<k>/holdout_stats.csv` (k = 1-6) | per-round accuracy tables (console) |
| 1b | `blockedAccuracy/07_evaluate_blocked_rounds.R` (`CLADE=A` or `B`) | `Blocked_Models/Clade<X>/<round>/holdout_stats.csv` | `Blocked_Cross_Results/Clade<X>/clade<X>_round_env_accuracy.csv` (accuracy table) |
| 2 | `00_collectFinalRoundShap.sh <A\|B>` | `Blocked_Models/Clade<X>/round6/shap_features_*.csv` | `Blocked_Models/Clade<X>/SHAP_Values/` (links) |
| 3a | `featureClusters/00_build_blocked_metadata.py <A\|B>` | `Model_Input/comprehensive_split_metadata.csv`, round-6 class definition | `Model_Input/Clade<X>/blockedModelInputMetadata.csv` (Train genomes of the nine round-6 classes) |
| 3 | `featureClusters/01_build_protein_reference.py` (Clade A), `featureClusters/cladeB_01_build_protein_reference.py` (Clade B) | SHAP files, `Genome_Data/pan_genome_reference.fa`, `Model_Input/grouped_gene_info.csv` | `feature_clusters/Clade<X>/genes_protein_reference.fasta` |
| 4 | `02_clusterFeatures.py` | protein reference, SHAP files | `feature_clusters/Clade<X>/clusters.fasta(.clstr)` |
| 5 | `03_processShapBestModel.R` (or `filters/01_run_importance_thresholds.sh` for both clades and both thresholds) | metadata, SHAP files, CD-HIT clusters, `Model_Input/ModelInput_NoDuplicates.csv` | `Gene_Filter_Results/Clade<X>/importance_<T>/*.rds` |
| 6 | `filters/02_export.R` (and `featureClusters/cladeB_02_export_rds.R` for Clade B) | the `.rds` files | `final_genes_by_env.csv`, `all_genes_failed_flag.csv` in the same folder |
| 7 | `05_addGeneDataToSHAP.R` | `niche_results.rds`, `Model_Input/gene_presence_absence_summary.csv` | `shap_genes_annotated_blocked_model.csv`, `shap_genes_of_interest_blocked_model.csv`, `shap_genes_avg_across_envs_blocked_model.csv` |
| 7b | Clade B only: `04_modelInputPrep/12_buildFinalInputsCladeB.py <genes.csv>` with `Gene_Filter_Results/CladeB/importance_0.001/shap_genes_of_interest_blocked_model.csv` (the gene set before the study-confinement filter) | `Model_Input/CladeB/Blocked/`, `Model_Input/CladeB/Test/` | `Model_Input/CladeB/{testTrainMetadata.csv,matrix.parquet,ids.csv}`, read by steps 8 and 10 for Clade B (for Clade A, steps 8 and 10 read the outputs of `04_modelInputPrep/10_buildTestTrainMetadataCladeA.py`) |
| 8 | `filters/04_apply_study_confinement_filter.py <A\|B>` | steps 6-7, `Model_Input/` | `Final_Genes/Clade<X>/` (final gene list, `shap_genes_annotated.csv`, `final_genes_by_env.csv`, `study_confinement_*.csv`) |
| 9 | `08_referenceGeneNames/` (reference gene names, see its README) | `Final_Genes/Clade<X>/` | `Reference_Genes/Clade<X>/gene_names.csv`, `feature_label_class.csv` |
| 10 | `finalClassifier/run_final_classifier.sh <A\|B>` | `Final_Genes/Clade<X>/`, `Model_Input/` | `Final_Classifier/Clade<X>/` (`final_model.ubj`, `final_model_test_metrics.csv`, `final_model_fpr.csv`, `final_model_tpr.csv`, `final_model_raw_probs.csv`) |

## Supporting analyses
- `filters/03_check_gene_sets.py`: checks the sizes of the gene sets at T = 0.001 (before the study-confinement filter) and that they are contained in the unthresholded set.
- `filters/05_print_filter_counts.py`: prints, per clade, the number of genes after each filter step (tested, importance >= 0.001 in one environment, breadth, study step 1, study step 2) from `filters/02_export.R` and `filters/04_apply_study_confinement_filter.py` outputs; writes `Text_Numbers/filter_step_counts.csv`. `03_processShapBestModel.R` removes study-biased genes (and their cluster mates) first and applies breadth and importance to the remaining genes; the reported counts attribute a gene that is both biased and breadth-failing to study step 1. Rows whose second-highest study has prevalence above 10% are labelled "Potential" and are removed only as cluster mates of a biased gene.
- `finalClassifier/final_classifier_compare.py`: nested cross-validation comparing default and Optuna-tuned XGBoost parameters on the Train and Monitor genomes (never the Test genomes).

## Methods in brief
- **Importance threshold**: a gene-by-environment row counts for the bias and breadth calls, and for inclusion, only if its mean |SHAP| is at least `IMPORTANCE_T`.
- **Study-confinement filter**: a gene is removed, with its CD-HIT cluster mates, when the state that its SHAP value points to is confined to one study (see the header of `filters/04_apply_study_confinement_filter.py`).
- **Final classifier**: XGBoost on the final gene set with default parameters, balanced sample weights, 100 rounds, seed 42; the Test genomes are evaluated once.

## Files used by the figure scripts
`07_plotsAndStats` reads copies of these files from `00_data/Figure_Processed_Data/Clade<A|B>/` (see `07_plotsAndStats/README.md`): `Final_Classifier/Clade<X>/final_model_{fpr,tpr,raw_probs,test_metrics}.csv` (in a `final_model/` sub-folder), `Final_Genes/Clade<X>/shap_genes_annotated.csv` and `final_genes_by_env.csv`, `Reference_Genes/Clade<X>/gene_names.csv` and `feature_label_class.csv`.
