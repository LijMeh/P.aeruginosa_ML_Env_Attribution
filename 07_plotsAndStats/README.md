# 07_plotsAndStats: figure scripts

One R script per figure panel. Each script reads its inputs from `00_data/Figure_Processed_Data/` (through `data_here()` in `00_R_configs/config.R`) and writes its figure(s) to the figure directory (`fig_here()`). Run any script on its own with `Rscript <script>.R` from anywhere inside the repository; no arguments are needed. Scripts that show both clades write one file per clade (`..._CladeA`, `..._CladeB`).

## Set-up
1. Set `ENV_ATTRIBUTION_DATA` to the directory that contains `00_data/`, and optionally `ENV_ATTRIBUTION_FIGURES` for the output directory (default `<data directory>/figures`).
2. Install the R packages listed at the top of each script.

## Panels

| Script | Panel | Output (per clade unless noted) | Size (in) |
|---|---|---|---|
| `Fig1_A.MD` | 1A | BioRender schematic (made outside R) | |
| `Fig1_B.R` | 1B | `Fig1B_phylo_tree_Clade<A\|B>.png` | 12 x 7 (A), 12 x 8 (B) |
| `Fig1_C.R` | 1C | `Fig1C_ani_environment_diversity_Clade<A\|B>.png` | 4 x 3 |
| `Fig2_A.MD` | 2A | BioRender schematic (made outside R) | |
| `Fig2_B_ROC_curve.R` | 2B | `Fig2B_ROC_curve_Clade<A\|B>.png` | 7 x 5 |
| `Fig2_B_AUROC_bars.R` | 2B | `Fig2B_AUROC_bars_Clade<A\|B>.png` | 2.5 x 3 |
| `Fig2_B_mean_probability.R` | 2B | `Fig2B_mean_probability_Clade<A\|B>.png` | 8 x 4 |
| `Fig2_B_probability_histograms.R` | 2B | `Fig2B_probability_histograms_Clade<A\|B>.png` | 12 x 10 |
| `Fig2_C_confusion_matrix.R` | 2C | `Fig2C_confusion_matrix_Clade<A\|B>.png` | 9.7 x 5 |
| `Fig2_C_stats_table.R` | 2C | `Fig2C_stats_table_Clade<A\|B>.png` | 4 x 3 |
| `Fig3_A.R` | 3A | `Fig3A_Clade<A\|B>.png/.pdf` | 6.86 x 3.2 |
| `Fig3_B.R` | 3B | `Fig3B_Clade<A\|B>.png/.pdf` | 4.29 x 3.2 |
| `Fig3_C.R` | 3C | `Fig3C_observed_change_Clade<A\|B>.png` and `_counts.csv` | 12 x 6 |
| `Fig3_D.R` | 3D | `Fig3D_env_network_all_Clade<A\|B>.png`, `Fig3D_env_network_important_Clade<A\|B>.png` | 6 x 5 |
| `Fig4_A.R` | 4A | `Fig4A_tree.png` | 4.4 x 7 |
| `Fig4_B.R` | 4B | `Fig4B_phenotype_boxplots.png` | 6.6 x 3.1 |
| `Fig4_C.R` | 4C | `Fig4C_pca.png` | 6.6 x 3.9 |
| `SupFig_mutation_any_change_model.R` | supplement | `SupFig_mutation_any_change_model_Clade<A\|B>.png` | by panel count |
| `SupFig_mutation_no_contig_split_model.R` | supplement | `SupFig_mutation_no_contig_split_model_Clade<A\|B>.png` | by panel count |
| `SupFig_mutation_loss_of_function_model.R` | supplement | `SupFig_mutation_loss_of_function_model_Clade<A\|B>.png` | by panel count |
| `SupFig_mutation_loss_of_function_observed.R` | supplement | `SupFig_mutation_loss_of_function_observed_Clade<A\|B>.png` | by panel count |

Panels 4A, 4B and 4C are drawn at the sizes they occupy in the assembled Figure 4 (A beside B above C, widths 1 : 1.5); panel letters are added when the figure is assembled. Panels 3A and 3B are drawn as two parts of one figure and are joined side by side.

## Input files (`00_data/Figure_Processed_Data/`)

`00_stageFigureInputs.sh` copies every input below into this folder from the stage outputs. The model, gene and reference-name files are produced by `06_processModelOutputs` (`Final_Classifier/`, `Final_Genes/`) and `08_referenceGeneNames` (`Reference_Genes/`) and are copied here under the names listed below.

| File | Used by | Content |
|---|---|---|
| `Clade<A\|B>/phylo_filtered_rooted_treedata.RDS` | Fig1_B | rooted tree with a `Niche` annotation per tip |
| `Clade<A\|B>/consenTrait_data.RDS` | Fig1_B | consenTRAIT depth and adjusted P per environment |
| `ANI_Clusters/ANI_cluster_<threshold>_output.csv` | Fig1_C | genome-to-ANI-group assignments for each threshold |
| `Clade<A\|B>/testTrainMetadata.csv` | Fig1_C, Fig2_B | one row per genome (`Genome`, `Niche`, split) |
| `Clade<A\|B>/final_model/final_model_fpr.csv`, `final_model_tpr.csv` | Fig2_B ROC, AUROC | false/true positive rates per environment |
| `Clade<A\|B>/final_model/final_model_raw_probs.csv` | Fig2_B | predicted probability per test genome and environment |
| `Clade<A\|B>/final_model/final_model_test_metrics.csv` | Fig2_C | test-set metrics and true/predicted labels |
| `Clade<A\|B>/shap_genes_annotated.csv` | Fig3_A, Fig3_B and supplementary mutation figures | SHAP summary per feature and environment |
| `Clade<A\|B>/gene_names.csv` | Fig3_A, mutation figures | reference name of each feature |
| `Clade<A\|B>/feature_label_class.csv` | Fig3_A, mutation figures | label class of each feature (WT / Variant / Fragment) |
| `Clade<A\|B>/final_genes_by_env.csv` | Fig3_D | gene-by-environment table of the final gene set |
| `Clade<A\|B>/mutation_models.RDS` | Fig3_C, supplementary mutation figures | fitted mutation models and per-genome calls |
| `Experimental_Phenotypes/experimental_metadata.csv`, `experimental_tree.rds`, `pgls_env_tests.csv`, `pgls_pairwise.csv` | Fig4 | strain phenotypes, strain phylogeny and phylogenetic tests |

## Shared code
- `00_R_configs/config.R`: data and figure paths.
- `00_R_configs/00_color_palette.R`: environment colors and order.
- `00_R_configs/00_figure_helpers.R`: environment-name mapping and the list of clades.
- `00_R_configs/00_mutation_panel_helpers.R`: selection and styling of the genes in the mutation panels.
- `09_mutationCalling/glmm_functions.R`: mixed-model functions used by the mutation panels.

## Figure 5 and supplementary figures

Figure 5 and the supplementary figure scripts follow the same conventions (one script per panel; inputs from `00_data/Figure_Processed_Data/`; outputs in the figure directory). The tables they read are prepared by `15_supplementaryFigureData/`.

| Script | Panel | Output | Size (in) |
|---|---|---|---|
| `Fig5_A.R` | 5A | `Fig5A_ani_gap.png/.pdf` | 4.8 x 6.4 |
| `Fig5_B.R` | 5B | `Fig5B_family_importance.png/.pdf` | 8.6 x 6.2 |
| `supplement/SupFig_S1A_full_tree.R` | S1A | `SupFig_S1A_full_tree.png/.pdf` | 10 x 12 |
| `supplement/SupFig_S1B_clonal_sampling_vs_consentrait.R` | S1B | `SupFig_S1B_clonal_sampling_vs_consentrait.png/.pdf` | 11 x 6.4 |
| `supplement/SupFig_S1C_top50_genomovars_CladeA.R` | S1C | `SupFig_S1C_top50_genomovars_CladeA.png/.pdf` | 13 x 7.5 |
| `supplement/SupFig_S1D_unfiltered_ANI_clusters.R` | S1D | `SupFig_S1D_unfiltered_ANI_clusters_Clade<A\|B>.png/.pdf` | 5 x 3.6 each |
| `supplement/SupFig_S2A_class_selection_rounds_CladeA.R` | S2A | `SupFig_S2A_class_selection_rounds_CladeA.png/.pdf` | 8.6 x 8.4 |
| `supplement/SupFig_S2B_class_selection_rounds_CladeB.R` | S2B | `SupFig_S2B_class_selection_rounds_CladeB.png/.pdf` | 8.6 x 8.4 |
| `supplement/SupFig_S3A_performance_per_environment.R` | S3A | `SupFig_S3A_performance_per_environment.png/.pdf` | 14 x 5.4 |
| `supplement/SupFig_S3B_probability_distributions.R` | S3B | `SupFig_S3B_probability_distributions_Clade<A\|B>.png` | 7 x 6.2 |
| `supplement/SupFig_S4A_study_held_out_by_environment.R` | S4A | `SupFig_S4A_study_held_out_by_environment.png/.pdf` | 8.6 x 3.3 |
| `supplement/SupFig_S4B_submitter_composition.R` | S4B | `SupFig_S4B_submitter_composition.png/.pdf` | 9.5 x 7 |
| `SupFig_mutation_*.R` (above) | S5 | see the table above | by panel count |
| `supplement/SupFig_S6_origins_predictive_vs_anti.R` | S6A, S6B | `SupFig_S6A_origins_CladeA.png/.pdf`, `SupFig_S6B_origins_CladeB.png/.pdf` | 6.6 x 5.6 |
| `supplement/SupFig_S7_experimental_strain_placement.R` | S7 | `SupFig_S7_experimental_strain_placement.png/.pdf` | 7.2 x 7 |
| `Fig1_*.R`, `Fig2_*.R`, `Fig3_*.R` run for Clade B | S8 | the Clade B outputs listed in the first table | |
| `supplement/SupFig_S9A_cross_clade_confusion_matrices.R` | S9A | `SupFig_S9A_cross_clade_confusion_matrices.png/.pdf` | 14 x 5.6 |
| `supplement/SupFig_S9B_cladeB_blocked_with_cladeA_genes.R` | S9B | `SupFig_S9B_cladeB_blocked_with_cladeA_genes.png/.pdf` | 14 x 3.9 |

Inputs of these scripts (all under `00_data/Figure_Processed_Data/` unless noted; each script's header lists its files):

| Input | Used by | Produced by |
|---|---|---|
| `Fig5/ani_pairwise_genomovars.csv` | Fig5_A | `15_supplementaryFigureData/22` to `24` |
| `Fig5/family_importance_table.csv`, `Fig5/panel_B_statistics.csv`, `Fig5/panel_B_group_summary.csv` | Fig5_B | `15_supplementaryFigureData/25`, `26` |
| `Supplement/full_tree/genome_groups.csv`; `Phylogeny/parsnp_output/parsnp.tree` | S1A | `15_supplementaryFigureData/03`; `03_pangenomics/09_parsnp.sh` |
| `Supplement/clone_sampling/clone_concentration_<A\|B>.csv` | S1B | `15_supplementaryFigureData/01` |
| `Clade<A\|B>/testTrainMetadata.csv`, `ANI_Clusters/ANI_cluster_<threshold>_output.csv` | S1C, S1D | `04_modelInputPrep`, `03_pangenomics` (copied by `00_stageFigureInputs.sh`) |
| `Supplement/class_selection_rounds/class_accuracy_by_round_Clade<A\|B>.csv` | S2A, S2B | `15_supplementaryFigureData/02` |
| `Supplement/performance_by_environment/performance_by_environment.csv`; `Clade<A\|B>/final_model/final_model_raw_probs.csv` | S3A; S3B | `15_supplementaryFigureData/04`; `06_processModelOutputs/finalClassifier` |
| `Supplement/study_holdout/study_holdout_by_environment.csv` | S4A | `15_supplementaryFigureData/12` |
| `Supplement/submitter_composition/` | S4B | `15_supplementaryFigureData/13`, `14` |
| `Independent_Origins/Clade<A\|B>/origins/control_niches_long.csv` (under `00_data/`) | S6 | `11_independentOrigins/10_control_niches.py` |
| `Phylogeny/phylo_filtered_rooted_treedata_A.RDS`; `Supplement/strain_placement/strain_arrow_targets.csv` | S7 | `10_phylogenyAndDepth/01_prepare_tree_data.R`; `15_supplementaryFigureData/15` to `21` |
| `Supplement/cross_clade_transfer/`, `Supplement/clade_B_with_clade_A_genes/` | S9A, S9B | `15_supplementaryFigureData/05` to `11` |
