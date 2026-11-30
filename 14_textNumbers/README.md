# 14_textNumbers: counts and statistics quoted in the text and supplementary tables

Run from the repository root with `ENV_ATTRIBUTION_DATA` set to the directory that contains `00_data/`. Outputs go to `00_data/Text_Numbers/`.

## Genome counts and assembly quality
1. `01_fetch_assembly_level.sh`: NCBI assembly summaries (`datasets summary genome accession`) for all genomes; needs `Text_Numbers/assembly_level/all_accessions.txt` (one accession per line).
2. `02_summaries.py`: genomovar totals, genome counts per raw category and per final class by clade, assembly levels (all genomes).
3. `03_counts_analysed_set.py`: the same counts restricted to the genomes that are in the gene presence/absence matrix (overwrites the corresponding tables of step 2).
4. `04_supplemental_category_table.py`: genomes per original niche category and final class (CSV and `SupTable_genome_counts.xlsx`).

5. `05_genome_count_flow.py`: genome count flow from quality control to the analysed set per clade: not annotated, removed as duplicates, analysed, and the nine-class genomes (11,617; 19 not annotated; 161 duplicates; 11,437 analysed; 8,358 in the nine classes in Clades A and B). Inputs `Model_Input/comprehensive_split_metadata.csv` and `Model_Input/Unique_Feature_Duplicates.csv` (written by `04_modelInputPrep/00_removeDuplicates.py`); outputs `Text_Numbers/genome_count_flow.{csv,txt}`.

## Statistics quoted in the text
- `01_mutation_model_extract.R`: estimated mutation probability per environment, Tukey contrasts and coefficients for named genes (Clade A mutation models from `Mutation_Calling/models/CladeA/`).

## Inputs (under `00_data/`)
`Model_Input/comprehensive_split_metadata.csv`, `Model_Input/allGenomesAllNichesMetadata.csv`, `Model_Input/Niche_Mapping/NicheMapping_Bronch_Round{1..12}.py`, `Mutation_Calling/models/CladeA/mutation_models_CladeA.RDS`, `Phenotypes/experimental_metadata.csv`, `Phenotypes/experimental_tree.rds`.

## Requirements
Python `pandas`, `numpy`, `openpyxl`; R `dplyr`, `lme4`, `emmeans`, `vegan`, `ape`, `readr`; NCBI Datasets command-line tool (`datasets`) on PATH for step 1.
