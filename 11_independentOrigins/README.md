# 11_independentOrigins: independent origins of environment-linked gene states

Tests whether the gene states that the classifier links to an environment arose repeatedly and independently in that environment.

**Method.** The presence/absence of each gene, and the loss of function of each mutation unit, is reconstructed on the pruned tree of the clade with PastML (marginal posterior probability approximation, F81 model; `reconstruction/`). An *origin* is a reconstructed gain of the environment-linked ("adaptive") state on a branch whose descendant lineage consists of at least 80% genomes from that environment (unambiguous states only); events inside one clone cluster are counted once.
Origin counts are rarefied to a fixed number of genomes (the size of the smallest environment of the clade: 180 for Clade A, 76 for Clade B; 100 random subsamples, a carrier genome in the subsample is needed to reveal an event). *Maintenance* is the share of the genomes below origins with at least 5 genomes that carry the state (calculable with at least 20 carrier genomes in the environment and at least 3 such origins). The same state is also evaluated in control environments in which it is not linked by SHAP (`10_control_niches.py`), and a shuffle test re-labels environments among clone clusters of equal size (`11_permutation_null.py`).

All commands are run from the repository root with `ENV_ATTRIBUTION_DATA` set to the directory that contains `00_data/`. All steps use the final gene set (`Final_Genes/`).

## Order
`reconstruction/` (once, both clades):
1. `reconstruction/00_export_trees.R`: exports the pruned rooted trees (`10_phylogenyAndDepth`) as Newick plus tip lists.
2. `reconstruction/01_prepare_inputs.py`: tip metadata, character states (presence/absence, loss of function) and the direction table (adaptive state per gene and environment).
3. `reconstruction/run_pastml.sh`: PastML for every character, one process per character (`reconstruction/run_pastml_parallel.py`; every column of the character-state tables is reconstructed).

Per clade (`run_clade.sh <A|B> [N]` runs 05, 05b, 06, 10 and 09 in order):
4. `05_top_derived_genes_table.py`: origins and maintenance of the top 10 derived-state genes per environment.
5. `05b_postprocess_best_measure.py`: measure per row (loss of function or presence/absence), origins per 100 niche genomes and per carrier, enrichment.
6. `06_rarefied_origins.py <clade> [N]`: rarefied origin counts.
7. `10_control_niches.py <clade> [N]`: same state evaluated in all nine environments; paired comparison linked versus control environments.
8. `09_summary_table.py`: short markdown summary.
9. `11_permutation_null.py <A|B> [N] [B=1000] [workers] [reps]`: shuffle test, one-sided empirical P and Benjamini-Hochberg FDR per row.

10. `12_origins_predictive_vs_opposite.py [focal state]`: independent origins per 100 genomes of every gene state in the environments where the state is predictive versus the environments where the opposite state is predictive (needs `10_control_niches.py` for both clades). Gives the per-state tables, the means over the states with summed importance of at least 0.10 (predictive versus anti-predictive; number of states higher in predictive environments) and the fold change of the focal state (default `mucA (loss)`: Adult CF, Pediatric CF and Bronchiectasis against the other six environments).
11. `13_rate_test_restricted_clades.py [workers] [min share]`: for every gene-environment row, the rate of changes into the adaptive state inside environment-restricted clades (at least 80% of the labelled tips from the environment) against the rate elsewhere on the tree, from the PastML reconstructions; one-sided binomial test, Benjamini-Hochberg q within clade and kind; a row is called at 3 or more changes inside, rate ratio above 1 and q < 0.05. Both clades, both kinds.
12. `14_reversal_control.py [workers] [min share]`: the same rate ratio for changes in the opposite direction (reversal) in the same clades, for genes linked to Adult CF or Bronchiectasis, and the paired test (log2 ratio of adaptive to reversal rate ratio, Wilcoxon signed-rank). Both clades, both kinds.

## Inputs (under `00_data/`)
`Phylogeny/phylo_filtered_rooted_treedata_{A,B}.RDS`; `Mutation_Calling/` (`calling_output/` per-unit calls, `recalled_units.csv`, `references/gene_refs/` start codons); `Model_Input/` (`full_labelled.parquet`, `full_labelled_ids.csv`, `comprehensive_split_metadata.csv`); `Reference_Genes/Clade{A,B}/gene_names.csv`; `Gene_Filter_Results/Clade{A,B}/importance_0.001/shap_genes_annotated_blocked_model.csv`; `Final_Genes/Clade{A,B}/study_confinement_genes.csv`.

## Outputs (under `00_data/Independent_Origins/Clade{A,B}/`)
- `inputs/`: `tree_*.nwk`, `tips_*.txt`, `tip_metadata_*.csv`, `character_states_{pa,lof}_*.csv`, `directions_{pa,lof}_*.csv`, `dropped_constant_*.txt`
- `pastml_work/<clade>_{pa,lof}/<character>/named.tree_tree_<clade>.nwk`
- `origins/`: `top_derived_genes_origins_maintenance[_best_measure].csv`, `rarefied_origins[_raw].csv`, `control_niches_*.csv`, `CONTROL_NICHES_SUMMARY.md`, `SUMMARY.md`, `permutation_null.csv`, `origins_by_state.csv`, `origins_state_summary.csv`, `rate_test_{pa,lof}.csv`, `reversal_control_{pa,lof}.csv`
- `Independent_Origins/`: `origins_predictive_vs_opposite_headline.csv`, `rate_test_summary.csv`, `reversal_control_summary.csv`

## Requirements
Python packages `dendropy`, `numpy`, `pandas`, `pyarrow`, `scipy`, `statsmodels`; PastML 1.9.51 (`pastml` on PATH); R for step 00.
