# Data layout

Every input and output of the pipeline lives under one directory, `00_data/`, inside the directory named by `ENV_ATTRIBUTION_DATA`. This page lists its folders, the stage that writes each, and the files that are **supplied from outside the pipeline** (downloaded, curated by hand, or produced by external software).

## Folders of `00_data/`

| Folder | Contents | Written by |
|---|---|---|
| `Genome_Data/` | assemblies, Bakta annotations, CheckM output, filtered metadata, accession lists | `01_metadataPrep`, `02_genomeQC`, `03_pangenomics`, `04_modelInputPrep` |
| `ANI_Clusters/` | fastANI results, clade assignment, clone and genomovar groups, ANI between genomovar representatives | `03_pangenomics`, `15_supplementaryFigureData` |
| `Phylogeny/` | core-genome tree, pruned rooted trees, consenTRAIT results | `03_pangenomics`, `10_phylogenyAndDepth` |
| `Model_Input/` | genome metadata, feature matrices and split files of the models | `01_metadataPrep`, `03_pangenomics`, `04_modelInputPrep` |
| `Blocked_Models/` | genomovar-blocked XGBoost models, hyperparameters, SHAP files per genomovar and environment | `05_blockedXGboostModels` |
| `Blocked_Cross_Results/` | per-round accuracy tables and run checks of the blocked models | `05_blockedXGboostModels`, `06_processModelOutputs` |
| `feature_clusters/` | protein sequences of the model features and their CD-HIT clusters | `06_processModelOutputs` |
| `Gene_Filter_Results/` | SHAP processing and the gene filters up to the study-confinement filter | `06_processModelOutputs` |
| `Final_Genes/` | final gene sets of Clade A (674 genes) and Clade B (1,029 genes) with importance and direction | `06_processModelOutputs` |
| `Final_Classifier/` | final classifiers, ROC tables and test-set predictions | `06_processModelOutputs` |
| `Reference_Genes/` | PAO1 and PA14 reference names and BLAST hits of the model features | `08_referenceGeneNames` |
| `Mutation_Calling/` | reference sequences, per-genome mutation calls, mutation models | `09_mutationCalling` |
| `Independent_Origins/` | ancestral-state reconstructions, origins and the shuffle test | `11_independentOrigins` |
| `Study_Tests/` | study-held-out folds and predictions | `12_studyTestsAndTransfer` |
| `Cross_Clade_Tests/` | each clade's model applied to the other clade, retraining with the other clade's genes | `12_studyTestsAndTransfer` |
| `Phenotypes/` | experimental-strain tree, processed phenotype table and statistics, fastANI placement of the strains | `13_phenotypes`, `15_supplementaryFigureData` |
| `Text_Numbers/` | counts and statistics quoted in the text | `14_textNumbers`, `15_supplementaryFigureData` |
| `Figure_Processed_Data/` | input tables of the figure scripts | `07_plotsAndStats/00_stageFigureInputs.sh`, `15_supplementaryFigureData` |

The exact files each script reads and writes are in its header.

## Inputs supplied from outside the pipeline

### 1. Public downloads and databases
| File or folder (under `00_data/`) | What it is | Read by |
|---|---|---|
| `Genome_Data/bakta_db/db` | Bakta annotation database (downloaded with Bakta's database tool) | `03_pangenomics/01_bakta.sh` |
| `Genome_Data/checkM/`, `Genome_Data/pAeruginosa.ms` | CheckM reference data and the *P. aeruginosa* marker set | `02_genomeQC/02_checkM.sh` |
| `Genome_Data/referenceGenomes/` | PAO1 (GCA_000006765.1) and PA7 (GCA_000017205.1) reference genomes; PA14 (GCA_000014625.1) for the clade assignment | `03_pangenomics/09_parsnp.sh`, `04_assignClades.sh` |
| `Genome_Data/PAO1/Pseudomonas_aeruginosa_PAO1_107_cleaned.{ffn,faa}` | PAO1 gene and protein sequences from the Pseudomonas Genome Database annotation (version 107) | `09_mutationCalling/02_build_reference_fastas.py` |
| `Reference_Genes/pseudomonas_genome_db/` | Pseudomonas Genome Database annotation (GFF) of PAO1 (version 107) and UCBPP-PA14 (version 109) | `08_referenceGeneNames/04_assign_names.py` |
| `Reference_Genes/reference_copies/` | independent copies of the PAO1 and PA14 reference sequences, used only to cross-check the downloaded RefSeq records | `08_referenceGeneNames/01_verify_references.py` |
| `Text_Numbers/assembly_level/assembly_summary.jsonl` | NCBI assembly summaries of the analysed genomes (fetched with `14_textNumbers/01_fetch_assembly_level.sh`) | `14_textNumbers/02_summaries.py` |

### 2. Curated and master tables
| File (under `00_data/`) | Content | Read by |
|---|---|---|
| `Genome_Data/curated_metadata.csv` | curated metadata of early-CF and bronchiectasis genomes: `Nucc_Acc` (assembly accession) and `Acute/non-acute` (stage label; early-CF labels set the environment to `early.CF`) | `01_metadataPrep/02_filterGenomeMetadata.py` |
| `Genome_Data/genomesToDownload.txt` | optional subset of `assemblyAccessions.txt` (written by `01_metadataPrep/02_filterGenomeMetadata.py`) to download; when absent, all of `assemblyAccessions.txt` is downloaded | `02_genomeQC/01_downloadGenomes.sh` |
| `Text_Numbers/assembly_level/all_accessions.txt` | assembly accession of every genome in the study, one per line | `14_textNumbers/01_fetch_assembly_level.sh` |
| `Model_Input/comprehensive_split_metadata.csv` | one row per analysed genome: `Genome_ID`, `Clade`, `Niche` (environment label), `Genomovar_Cluster`, `Clone_Cluster`, `Assembly Submitter`, `Genome_ID_original` (accession with dots), `Niche_BronchMapped` (environment label with the bronchiectasis mapping), `split_final` (`Train_A`, `Test_A`, `Train_B`, `Test_B`), `in_feature_matrix` | most stages after `04_modelInputPrep`; the metadata tables written inside `04_modelInputPrep` (steps 1-5) are not read by later stages |
| `Model_Input/genome_labels.csv` | labelled genomes: `strain_id`, `environment`, `clade`, `genomovar` | `04_modelInputPrep/13_cacheFullFeatureMatrix.py` |
| `Model_Input/allGenomesAllNichesMetadata.csv`, `Model_Input/Niche_Mapping/` | original environment labels of every genome and the label-to-class mapping of each blocked-model round | `14_textNumbers/04_supplemental_category_table.py` |

### 3. External software steps
| Output (under `00_data/`) | How it is made | Read by |
|---|---|---|
| `ANI_Clusters/fastANI_output/reference_Output.txt` | fastANI (version 1.34, default parameters) of every genome against the PAO1, PA14 and PA7 reference genomes | `03_pangenomics/04_assignClades.sh` |
| `Model_Input/panarooDefault/gene_presence_absence.Rtab` | Panaroo 1.5.2 on the Bakta annotations in five batches (`panaroo --clean-mode sensitive --remove-invalid-genes --no_clean_edges`; sequence identity 0.98 and protein-family threshold 0.7 at their defaults), merged with `panaroo-merge --alignment core -t 100` (merge identity 0.95, the default) | `15_supplementaryFigureData/28_gene_content.py` |
| `Model_Input/panarooOutput/` | Panaroo run used for the model features (`03_pangenomics/08_panaroo_custom.sh`; strict clustering options); contains `gene_presence_absence.Rtab`, `gene_presence_absence.csv` and `pan_genome_reference.fa` | `04_modelInputPrep/04_processPanarooOutput.sh` |
| `Genome_Data/pan_genome_reference.fa` | copy of `Model_Input/panarooOutput/pan_genome_reference.fa` (representative nucleotide sequence of each Panaroo gene) | `06_processModelOutputs/featureClusters/`, `09_mutationCalling/02_build_reference_fastas.py`, `08_build_importance_batches.py` |
| `Model_Input/gene_presence_absence_summary.csv` | gene annotation table, one row per gene, with the columns `Gene`, `Non.unique.Gene.name` and `Annotation` | `06_processModelOutputs/05_addGeneDataToSHAP.R` |
| `feature_clusters/panaroo_proteins/*.fasta` | protein FASTA files of the pan-genome genes (`top_protein_seqs_PanarooUCF100.fasta`, `shap_genes_of_interest_blocked_model_prot.fasta`) | `09_mutationCalling/02_build_reference_fastas.py`, `08_build_importance_batches.py` |
| `Genome_Data/fna/<Genome>.fna` | the quality-filtered genome FASTA files (a copy or link of `Genome_Data/genomes/fna_files/filt_genomes/`; names with `_` instead of `.`) | `09_mutationCalling/03_build_recall_references.py` |
| `Mutation_Calling/calling_output/` | the mutation calling and categorisation pipeline (Nextflow, <https://github.com/GaTechBrownLab/Mutant-Calling>) cited in the paper: for each gene unit it takes a reference nucleotide and protein FASTA (`Mutation_Calling/references/`) and writes one call table per unit with the columns `Genome`, `Mutation`, `Mut_Status`, `Mut_Type`; see `09_mutationCalling/README.md` | `09_mutationCalling` |

### 4. Experimental strain library
| File (under `00_data/Phenotypes/`) | Content | Read by |
|---|---|---|
| `strain_library_metadata.csv` | metadata of the strain library (semicolon separated), including isolation source | `13_phenotypes/01_build_experimental_data.R` |
| `strain_library_clades.csv` | `Library_ID` and `Clade` of each library strain | `13_phenotypes/01_build_experimental_data.R` |
| `Long_Growth_Curves_gc_fits.rds` | growth-curve fits (growthcurver), one well per strain | `13_phenotypes/01_build_experimental_data.R` |
| `genomes/<strain>.fasta` | genome sequence of each strain (including the PAO1, PA7 and UCBPP-PA14 reference genomes used for the tree) | `13_phenotypes/00_build_tree.sh`, `15_supplementaryFigureData/15_pick_representatives.py` |