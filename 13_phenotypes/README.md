# 13_phenotypes: Environment effect on experimental phenotypes

Rebuilds the processed phenotype table of the experimental strain library (Clade A strains) and tests whether Environment explains phenotype (Elastase Production, Biofilm Fraction, Growth Rate) beyond phylogeny. Run from the repository root with `ENV_ATTRIBUTION_DATA` set to the directory that contains `00_data/`.

## Order
0. `00_build_tree.sh`: Parsnp core-genome alignment of the strain-library genomes (with the PAO1 reference and the PA7 outgroup), Parsnp's default RAxML tree (GTRCAT, no bootstrap), branch lengths rescaled with harvesttools (`-u 1`); Parsnp 2.1.3, RAxML 8.2.13, harvesttools 1.2.
1. `01_build_experimental_data.R`: applies the strain filters step by step, assigns Environment from the isolation source, prunes the Parsnp tree of the strains (built by `00_build_tree.sh`).
2. `02_fig4_stats.R`: variance partitioning (Environment versus phylogeny), partial-RDA unique fractions (9,999 permutations for the partial RDA and PERMDISP tests; adonis2 keeps its default of 999), adonis2 marginal tests, PERMDISP checks; seed 42.
3. `03_pgls_per_phenotype.R`: phylogenetic GLS per phenotype with Pagel's lambda (profile ML on a grid 0 to 1), F test of Environment, Benjamini-Hochberg across phenotypes, Tukey pairwise contrasts; Brownian, no-phylogeny and square-root-elastase sensitivity analyses.

## Inputs (under `00_data/Phenotypes/`)
`parsnp_out/parsnp_branchUpdate.tree` (made by `00_build_tree.sh` from the strain genomes in `genomes/`), `strain_library_metadata.csv`, `strain_library_clades.csv`, `Long_Growth_Curves_gc_fits.rds` (growth-curve fits from the growth-curve processing of the strain library; not part of this repository).

## Outputs (under `00_data/Phenotypes/`)
`strain_flow.csv`, `experimental_metadata.csv`, `experimental_tree.rds`, `environment_counts.csv`, `phenotype_coverage.csv`, `source_to_environment_counts.csv`, `fig4_stats_output.txt`, `pgls_env_tests.csv`, `pgls_pairwise.csv`, `pgls_group_summary.csv`, `pgls_output.txt`.

## Requirements
Parsnp, RAxML and harvesttools (on PATH, for `00_build_tree.sh`); R packages `dplyr`, `stringr`, `readr`, `ape`, `vegan`, `nlme`, `emmeans`, `here`.
