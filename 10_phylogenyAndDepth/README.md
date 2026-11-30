# 10_phylogenyAndDepth: pruned trees and phylogenetic depth of the environment classes

Builds the pruned, rooted tree of each clade with the nine environment-class labels and measures the phylogenetic depth of each class with consenTRAIT (`castor::consentrait_depth`).

All scripts are run from the repository root. `ENV_ATTRIBUTION_DATA` must point to the directory that contains `00_data/`.

## Order
1. `01_prepare_tree_data.R`: prunes `Phylogeny/parsnp_branchUpdate.tree` to the labelled genomes of Clade A and Clade B, roots on the PA7 outgroup, attaches the class label (Niche column of `Model_Input/Clade{A,B}/testTrainMetadata.csv`). `Rscript 10_phylogenyAndDepth/01_prepare_tree_data.R`
2. `02_consentrait.R` (one clade): consenTRAIT depth per class (min_fraction 0.9, 10,000 permutations, seed 42), Benjamini-Hochberg adjustment, `Seq_similarity_pct = 100 * (1 - 2 * Mean_depth)`. `Rscript 10_phylogenyAndDepth/02_consentrait.R <treedata RDS> <output prefix> [cores = 9]`
3. `run_consentrait.sh`: runs step 2 for both clades in parallel (18 cores). `bash 10_phylogenyAndDepth/run_consentrait.sh`

## Inputs (under `00_data/`)
- `Phylogeny/parsnp_branchUpdate.tree` (core-genome tree of the whole collection; branch lengths updated with `harvesttools -u 1`)
- `Model_Input/Clade{A,B}/testTrainMetadata.csv`

## Outputs (under `00_data/Phylogeny/`)
- `phylo_filtered_rooted_treedata_{A,B}.RDS`, `tree_preparation_summary.txt`
- `consenTrait_data_{A,B}.{RDS,csv}`, `consentrait_{A,B}.log`, `consentrait_status.txt`, `CONSENTRAIT_DONE`

The treedata files are also the input of `11_independentOrigins/reconstruction/00_export_trees.R`.

## Requirements
R packages `ape`, `dplyr`, `tibble`, `tidytree`, `treeio`, `parallel`, `castor`, `here`.
