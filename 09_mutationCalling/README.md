# 09_mutationCalling: mutation-level analysis of the SHAP genes

This stage asks, for the genes that the final classifier relies on, whether the genomes of each environment carry mutations in them (loss of function, any change), and how well the observed pattern agrees with the SHAP direction.
It contains the scripts that **prepare the inputs** of an external mutation-calling pipeline (the Nextflow workflow at <https://github.com/GaTechBrownLab/Mutant-Calling>, which is not part of this repository), **merge and re-join its outputs** with the environment labels,
**build the analysis tables**, **fit the per-gene mixed-effects models** and **summarise observed support**.

The external pipeline takes one reference sequence per gene unit (nucleotide and protein FASTA) and returns, for every genome, a call table `<unit>_funct_no_funct_alt.csv`
with the columns `Genome`, `Mutation`, `Mut_Status` (`Functional`, `Alternative function`, `No function`) and `Mut_Type`. Its working files (`cd_hit_output/<unit>_muts.faa`, `<unit>_bed.bed`, `<unit>_complete_combined_blast.txt`, `<unit>_protein_seq.faa`)
are read by `03_build_recall_references.py`.

The calling pipeline is first run on an initial panel of gene units (`calling_output/initial_panel/`, with `validation_report.csv` listing the units it covers); `01`, `02`, `03`, `04`, `05`, `08` and `09` read that output. The scripts below add the units of the SHAP genes that the panel does not cover.

## Terms
- **Gene unit**: the reference sequence a gene is called against. It is the whole PAO1 gene (locus `PA####`) when the pan-genome gene has a PAO1 match, otherwise the pan-genome (Panaroo) sequence of the feature.
- **Category** (`target_genes.csv`): `full` = the gene covers at least 70% of the PAO1 protein; `fragment` = strong PAO1 match but the gene covers less than 70% of the PAO1 protein; `other` = no usable PAO1 match.
- **Commonest-allele re-call**: the first call uses the PAO1 gene (or the Panaroo sequence) as the reference. Where that reference allele is a minority variant within a clade, most genomes of the clade look mutated merely because they differ from it.
  For such units the commonest allele of the clade becomes the reference and the pipeline is run again (second call). A unit is selected, separately for each clade, when the commonest allele is a full-length sequence variant (not a truncation),
  the reference allele is less than half as common as it, and the two differ in frequency by at least 10 percentage points. Re-called units are listed in `Mutation_Calling/recalled_units.csv`.
- **Start-residue correction**: the reference protein writes an alternative start codon as M while the pipeline translates the genomes' own nucleotides (V, L, I); the spurious `M1V`-type call is removed in `05`.
- **Mutated** (models): any status other than `Functional` (contig splits count as alternative function); the loss-of-function analysis uses `No function` against everything else.

## Scripts, in order
| script | role |
|---|---|
| `01_target_genes.py` | select the genes (global mean abs SHAP > 0.01 in either clade) and assign the reference category -> `target_genes.csv` |
| `02_build_reference_fastas.py` | build reference FASTAs and the unit table for these genes (`references/batch01/{nucl,prot}`, `references/unit_plan.csv`) |
| *external calling pipeline, first call* | run on `references/batch01/{nucl,prot}`; output goes to `calling_output/batch01/results/` |
| `03_build_recall_references.py <A\|B>` | for each clade: select the units whose reference allele is a minority variant (rule above) and build the commonest-allele references -> `references/recall_<A\|B>/`, `recall_scan_clade_<a\|b>.csv`, `recall_references_clade_<a\|b>.csv` |
| *external calling pipeline, second call* | run on `references/recall_A` and `references/recall_B`; output goes to `calling_output/recall_A/` and `calling_output/recall_B/` |
| `04_merge_recalls.py` | replace each clade's calls of the re-called units by the second call -> `calling_output/merged_recalls/`, `recalled_units.csv`, `recall_comparison.csv` |
| `05_rejoin_and_compare.py` | join calls with environment labels, correct the start-residue artefact, compare whole-gene with fragment references -> `per_gene_mutation_status.csv.gz`, `fragment_vs_wholegene.csv`, `unit_sources.csv` |
| `06_prepare_analysis_tables.py` | one model input table per clade -> `analysis_input_Clade{A,B}.csv.gz`, `gene_units_{A,B}.csv` |
| `07_fit_mutation_models.R` | per-gene binomial mixed models (`Mutated ~ Niche + (1 \| Genomovar_Cluster)`), three analyses per clade; uses `glmm_functions.R` |
| `08_build_importance_batches.py` | optional: reference batches (`batch02`, ...) for all genes above a lower importance threshold (0.002), ordered by importance; run after `02` |
| `09_observed_support.py` | observed loss-of-function rate, any-mutation rate and mutation count per gene and environment versus SHAP importance and direction; concordance with permutation and bootstrap controls |
| `glmm_functions.R` | model functions (fit, marginal means, Tukey comparisons, compact letters, tables); also used by the figure scripts in `07_plotsAndStats/` |

## How to run
Run every script from the repository root. Set `ENV_ATTRIBUTION_DATA` to the directory that contains `00_data/`.
```
export ENV_ATTRIBUTION_DATA=/path/to/data_directory
python 09_mutationCalling/01_target_genes.py
python 09_mutationCalling/02_build_reference_fastas.py
# external calling pipeline on references/batch01 (first call)
python 09_mutationCalling/03_build_recall_references.py A
python 09_mutationCalling/03_build_recall_references.py B
# external calling pipeline on references/recall_A and references/recall_B (second call)
python 09_mutationCalling/04_merge_recalls.py
python 09_mutationCalling/05_rejoin_and_compare.py
python 09_mutationCalling/06_prepare_analysis_tables.py
Rscript 09_mutationCalling/07_fit_mutation_models.R $ENV_ATTRIBUTION_DATA/00_data/Mutation_Calling/analysis_input_CladeA.csv.gz A $ENV_ATTRIBUTION_DATA/00_data/Mutation_Calling/models/CladeA
python 09_mutationCalling/09_observed_support.py
```
Requirements: Python with pandas, numpy, pyarrow, biopython, matplotlib; R with dplyr, tidyr, tibble, purrr, ggplot2, lme4, emmeans, multcompView.
`05` and `09` import `final_classifier_compare` (environment-name map) from `06_processModelOutputs/finalClassifier/`.

## Inputs (under `00_data/`)
- `Reference_Genes/`: `results/blast/PAO1_hits.tsv`, `gene_names_union.csv`, `reference/PAO1/GCF_000006765.1_ASM676v1_genomic.gbff`
- `Final_Genes/Clade{A,B}/shap_genes_annotated.csv` (target-gene selection and observed-support comparison)
- `Genome_Data/PAO1/Pseudomonas_aeruginosa_PAO1_107_cleaned.{ffn,faa}`, `Genome_Data/pan_genome_reference.fa`, `Genome_Data/fna/<Genome>.fna`
- `Model_Input/`: `comprehensive_split_metadata.csv`, `Clade{A,B}/testTrainMetadata.csv`, `matrix_cache/full_labelled.{parquet,_ids.csv}`
- `feature_clusters/`: `panaroo_proteins/*.fasta`, `Clade{A,B}/genes_protein_reference.fasta`
- `Mutation_Calling/calling_output/`: output of the external calling pipeline, one folder per reference batch (`initial_panel/`, `batch01/`, ... for the first call; `recall_A/`, `recall_B/` for the second call), each with `results/final_outputs/` and `results/mutant_calling_output/`;
  `initial_panel/` also holds `validation_report.csv` (units covered) and `gene_refs/`

## Outputs (under `00_data/Mutation_Calling/`)
`target_genes.csv`, `references/` (reference FASTAs, batch folders, `recall_A/`, `recall_B/`, `unit_plan.csv`, `batch_plan.csv`), `recall_scan_clade_{a,b}.csv`, `recall_references_clade_{a,b}.csv` (and `_skipped.csv`), `recalled_units.csv`, `recall_comparison.csv`,
`per_gene_mutation_status.csv.gz`, `fragment_vs_wholegene.csv`, `unit_sources.csv`, `analysis_input_Clade{A,B}.csv.gz`, `gene_units_{A,B}.csv`, `models/Clade{A,B}/` (model tables and `mutation_models_Clade{A,B}.RDS`),
`observed_by_gene_environment_Clade{A,B}.csv`, `concordance_summary.csv`, `support_overview_figures/`.
The figure scripts in `07_plotsAndStats/` read the fitted models as `Figure_Processed_Data/Clade{A,B}/mutation_models.RDS`.
