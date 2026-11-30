# 08_referenceGeneNames: reference gene names for the model features

Assigns a PAO1 (or, if PAO1 has no accepted hit, PA14) reference gene to every feature of the final gene sets of Clade A (674 genes) and Clade B (1,029 genes), using BLASTP against the RefSeq proteins, and labels each feature as WT, Variant or Fragment relative to its reference protein.

## Set-up
- Run every command from the repository root; set `ENV_ATTRIBUTION_DATA` to the directory that contains `00_data/`. Everything below is under `00_data/Reference_Genes/`.
- Needs BLAST+ (`blastp`, `makeblastdb`) on PATH, Biopython, pandas, curl, md5sum, sha256sum, gunzip and internet access for step 0.
- Annotation files from the Pseudomonas Genome Database (`Pseudomonas_aeruginosa_PAO1_107.gff.gz`, `Pseudomonas_aeruginosa_UCBPP-PA14_109.gff.gz`) are expected in `Reference_Genes/pseudomonas_genome_db/`. Independent copies of the reference sequences for the check in step 1 are expected in `Reference_Genes/reference_copies/`.
- Inputs from other stages: `Final_Genes/Clade<X>/` (`shap_genes_of_interest_blocked_model.csv`, `shap_genes_annotated.csv`; `06_processModelOutputs/filters/04_apply_study_confinement_filter.py`) and `feature_clusters/Clade<X>/genes_protein_reference.fasta`.

## Running order
| Step | Command | Output |
|---|---|---|
| 0 | `bash 08_referenceGeneNames/00_download_references.sh` | `reference/{PAO1,PA14}/` (RefSeq GenBank, protein, genome; md5 verified), `reference/download_log.txt` |
| 1 | `python 08_referenceGeneNames/01_verify_references.py` | `results/reference_verification.txt` |
| 2 | `python 08_referenceGeneNames/02_build_queries.py` | `results/queries.faa`, `results/query_genes.csv` |
| 3 | `bash 08_referenceGeneNames/03_run_blast.sh [threads]` | `results/blast/{PAO1,PA14}_hits.tsv` |
| 4 | `python 08_referenceGeneNames/04_assign_names.py` | `results/gene_names_union.csv`, `results/cluster_consistency_{A,B}.csv`, `results/name_check_{A,B}.csv`, `results/assignment_summary.txt`, `Clade{A,B}/gene_names.csv` |
| 5 | `python 08_referenceGeneNames/05_check_paralog_clusters.py` | `results/paralog_check.csv` |
| 6 | `python 08_referenceGeneNames/06_feature_label_classes.py` | `Clade{A,B}/feature_label_class.csv` |

## Match rule
A BLAST hit is accepted at E <= 1e-5 and query coverage >= 50%. It is "strong" at identity >= 80% and coverage >= 80%, otherwise "moderate"; names from moderate hits are shown as "putative". Symbol and description come from the Pseudomonas Genome Database annotation first, then RefSeq, then Panaroo.

## Feature labels (step 6)
WT: the feature covers at least 90% of the reference protein and is 100% identical over the alignment. Variant: at least 90% coverage with amino-acid changes. Fragment: covers less than 90% of the reference protein. Features without an accepted hit are labelled "no reference". Variant and Fragment features are shown in bold in Figure 3.
