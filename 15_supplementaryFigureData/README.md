# 15_supplementaryFigureData: tables and analyses behind the supplementary figures and Figure 5

These scripts prepare the input tables of the supplementary figure scripts (`07_plotsAndStats/supplement/`) and of Figure 5 (`07_plotsAndStats/Fig5_A.R`, `Fig5_B.R`), and compute the clade-comparison numbers quoted in the text (gene content, protein-family overlap).
Run every script from the repository root with `ENV_ATTRIBUTION_DATA` set to the directory that contains `00_data/`. Figure inputs are written under `00_data/Figure_Processed_Data/` (`Supplement/<figure>/` and `Fig5/`); the other outputs are under the stage they belong to (`ANI_Clusters/`, `Phenotypes/ani_placement/`, `Text_Numbers/`).
The scripts are numbered in running order; where a script needs the output of another one it says so in its header.

## Scripts
| # | Script | What it does | Used by |
|---|---|---|---|
| 01 | `01_clone_concentration.py` | clone-cluster sampling per environment and clade, with the ConsenTRAIT result | S1B |
| 02 | `02_class_accuracy_long_tables.py` | per-class accuracy by round of the blocked cross-validation, as long tables (reads the output of `06_processModelOutputs/blockedAccuracy/07_evaluate_blocked_rounds.R`, run with `CLADE=A` and `CLADE=B`) | S2A, S2B |
| 03 | `03_divergent_clade_a_subgroups.py` | group of every genome (Clade A, Clade B, Clade C, divergent Clade A subgroups 2 and 3) from the ANI to the reference strains; list of the divergent genomovars | S1A, Fig. 5A |
| 04 | `04_performanceByEnvironment.py` | per-environment performance of the final models and of the blocked cross-validation, with null levels | S3A |
| 05-09 | `05_buildCladeAGeneFeatureTable.py`, `06_runBlockedModelOneCladeAGenes.py`, `07_runBlockedModelsAllCladeAGenes.py`, `08_summarizeBlockedWithCladeAGenes.py`, `09_bootstrapBlockedMetrics.py` | Clade B genomes classified with the Clade A final genes under genomovar-blocked cross-validation: feature table restricted to the Clade A genes, one blocked model per withheld Clade B genomovar (07 runs 06 in parallel), out-of-fold predictions and metrics, genomovar bootstrap intervals | S9A, S9B |
| 10 | `10_stageSupplementFigureInputs.sh` | copies the outputs of 08 and 09 into `Figure_Processed_Data/Supplement/clade_B_with_clade_A_genes/` | S9A, S9B |
| 11 | `11_crossCladePredictions.py` | predicted environment of every test genome when the final model of one clade is applied to the other clade's test set | S9A |
| 12 | `12_study_holdout_by_environment_table.py` | recall per environment when whole studies are held out, with random-genome and clone-matched controls (reads `12_studyTestsAndTransfer/studyHeldOut` outputs) | S4A |
| 13-14 | `13_pool_class_submitter_tables.py`, `14_submitter_share_table.R` | genomes per environment and submitter; share of the largest submitters | S4B |
| 15-21 | `15_pick_representatives.py`, `16_run_fastani_representatives.sh`, `17_assign_genomovar.py`, `18_followup_lists.py`, `19_run_followup_fastani.sh`, `20_assign_followup.py`, `21_strain_arrow_targets.R` | fastANI placement of the 47 analysed strains among the genomovars of the dataset (one representative genome per genomovar, then a member-level comparison for strains without a representative at 99.5% ANI) and the tree tip each strain is placed next to | S7 |
| 22-24 | `22_run_pairwise_representatives_ani.sh`, `23_summarise_pairwise_ani.py`, `24_ani_pairwise_genomovars_table.py` | pairwise ANI between genomovar representatives (fastANI), one value per pair, labelled within or between clades and for pairs involving the divergent subgroups | Fig. 5A |
| 25-27 | `25_family_importance_table.py`, `26_panel_B_statistics.R`, `27_protein_family_overlap.py` | protein families of the final genes of both clades (CD-HIT, 70% identity), family importance per clade, Spearman and Mann-Whitney tests, overlap of the two gene sets | Fig. 5B, text |
| 28 | `28_gene_content.py` | core and accessory gene content of Clade A against Clade B from a default-parameter Panaroo run | text |
| 29 | `29_shared_family_importance_share.py` | share of each clade's total protein-family importance carried by the 117 shared families (Figure 5 legend) | Fig. 5 |
| 30 | `30_clade_transfer_tables.py` | summary metrics, per-environment accuracy and null accuracy, and confusion counts of the two transfer panels (Dataset S1 sheet 8a) | S9 |

`07_plotsAndStats/Fig5_A.R` reads its accuracy labels from `Cross_Clade_Tests/figure_data/summary_metrics.csv` (written by `12_studyTestsAndTransfer/crossClade/02_confusion_data.py`).

## Requirements
Python with pandas, numpy, scipy, pyarrow, biopython, scikit-learn, xgboost; R with dplyr, tidyr, readr, ape, vegan; fastANI 1.34 and CD-HIT (4.8 or later) on PATH. The versions the analysis was run with are in `environment/ENVIRONMENT.txt`.

## Inputs from earlier stages
`Final_Genes/`, `Final_Classifier/`, `Cross_Clade_Tests/`, `Study_Tests/`, `Independent_Origins/`, `Blocked_Models/`, `Blocked_Cross_Results/`, `ANI_Clusters/`, `Phylogeny/`, `Phenotypes/`, `Model_Input/` (including `comprehensive_split_metadata.csv`), `Genome_Data/` (genome FASTA files) and `Reference_Genes/`; see the headers of the individual scripts for the exact files.
