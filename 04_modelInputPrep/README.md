# 04_modelInputPrep

Builds the metadata, the feature matrix and the model input files used by the blocked models and the final classifier.

Run from the repository root with `ENV_ATTRIBUTION_DATA` set to the directory that contains `00_data/`. All files are under `00_data/Model_Input/` unless noted.

## Order

| Step | Script | Input | Output |
|---|---|---|---|
| 1 | `01_metadataPrep.sh` | `rawMetadata.csv`, ANI cluster tables | `aniMetadata.csv` (adds Clade, Clone, Genomovar) |
| 2 | `02_splitTestTrain.sh` | `aniMetadata.csv` | `cladeA_metadata_TestTrain.csv`, `cladeB_metadata_TestTrain.csv`, `testTrainMetadata.csv` (80/20 split within each niche) |
| 3 | `03_packageGenomes.sh` (optional) | the two clade tables, filtered genomes | `Genome_Data/genomes/fna_files/Train_Test_Splits/` |
| 4 | `04_processPanarooOutput.sh` | `panarooOutput/gene_presence_absence.Rtab` | `ModelInput.csv`, `ModelInput_NoDuplicates.csv`, grouped-gene tables (calls `00_processPanarooOutput.py`, `00_removeDuplicates.py`) |
| 5 | `05_blockedModelMetadataInput.sh` | `testTrainMetadata.csv` | `envBlockedMetadata.csv`, `blockedModelInputMetadata.csv` (calls `00_addEnvClusters.py`) |

`00_filterLowAbundPanarooOutput.py <input_rtab> <cutoff_fraction> <threads> <output_path>` is a stand-alone filter that removes genes below a prevalence cutoff from a Panaroo presence/absence table.

Steps 1-5 build the first metadata tables of the pipeline. The stages from 05 on read the final tables described next (`comprehensive_split_metadata.csv`, `genome_labels.csv`), which are supplied with the data (see `DATA_LAYOUT.md`).

## Inputs for the final analyses

These scripts need `comprehensive_split_metadata.csv` (one row per genome: `Genome_ID`, `Genome_ID_original`, `Clade`, `Niche`, `Genomovar_Cluster`, `Niche_BronchMapped`, `split_final` with values `Train_A`/`Test_A`/`Train_B`/`Test_B`, `in_feature_matrix`) in `Model_Input/`.

| Script | Output |
|---|---|
| `13_cacheFullFeatureMatrix.py` (needs `genome_labels.csv`: `strain_id`, `environment`, `clade`, `genomovar`) | `full_labelled.parquet`, `full_labelled_ids.csv`, `labels_labelled.csv` |
| `10_buildTestTrainMetadataCladeA.py` | `CladeA/testTrainMetadata.csv`, `CladeA/FinalClassifier/{testTrainMetadata,split_counts_by_niche,monitor_genomovars}.csv` |
| `11_buildBlockedInputsCladeB.py` | `CladeB/Blocked/{features,labels,splits}.parquet`, `CladeB/Test/{features_testB,labels_testB}.parquet` |
| `12_buildFinalInputsCladeB.py <genes.csv>` | `CladeB/{testTrainMetadata.csv,matrix.parquet,ids.csv}`; run before the study-confinement filter and the final classifier of Clade B (`06_processModelOutputs/README.md`) |
| `15_buildBlockedInputsCladeA.py` | `CladeA/Blocked/{features,labels,splits}.parquet` (Train_A genomes only) |

```bash
export ENV_ATTRIBUTION_DATA=/path/to/data_directory
bash 04_modelInputPrep/01_metadataPrep.sh
bash 04_modelInputPrep/02_splitTestTrain.sh
bash 04_modelInputPrep/04_processPanarooOutput.sh
bash 04_modelInputPrep/05_blockedModelMetadataInput.sh
python 04_modelInputPrep/13_cacheFullFeatureMatrix.py
python 04_modelInputPrep/10_buildTestTrainMetadataCladeA.py
python 04_modelInputPrep/11_buildBlockedInputsCladeB.py
python 04_modelInputPrep/15_buildBlockedInputsCladeA.py
# after the gene filters of 06_processModelOutputs (steps 5-7), for Clade B:
python 04_modelInputPrep/12_buildFinalInputsCladeB.py 00_data/Gene_Filter_Results/CladeB/importance_0.001/shap_genes_of_interest_blocked_model.csv
```

Set `MAMBA_ENV` to a micromamba environment name to have `04_processPanarooOutput.sh` activate it.
