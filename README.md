# Environment attribution of *Pseudomonas aeruginosa* genomes

Code for the analyses of the manuscript "Apparent generalism in *Pseudomonas aeruginosa* is underpinned by Convergent, Cryptic Specialization". The scripts take public *P. aeruginosa* genome assemblies and their isolation metadata through quality filtering, pan-genome and phylogeny construction, genomovar-blocked machine-learning models that predict the environment of isolation, interpretation of the models (SHAP), mutation and ancestral-state analyses, and the phenotype analysis of an experimental strain library. They also build every figure and the numbers quoted in the text.

## How the code is organised

Folders are numbered in running order. Each folder has a README with its inputs, outputs, the order of its scripts and the command to run them. All scripts are run **from the repository root** and find their data through one environment variable:

```bash
export ENV_ATTRIBUTION_DATA=/path/to/directory/that/contains/00_data
```

`00_data/` holds every input and output of the pipeline; its folders and the files supplied from outside the pipeline are described in [`DATA_LAYOUT.md`](DATA_LAYOUT.md). R scripts read the same location through `00_R_configs/config.R`; figures are written to `ENV_ATTRIBUTION_FIGURES` (default `<data directory>/figures`).

| Folder | What it does |
|---|---|
| `00_R_configs` | shared R configuration, colour palette and helper functions |
| `01_metadataPrep` | downloads NCBI metadata and filters it by assembly quality and isolation source |
| `02_genomeQC` | downloads the assemblies, runs CheckM and keeps the genomes that pass quality filtering |
| `03_pangenomics` | annotates genomes, computes ANI, assigns clades, clones and genomovars, builds the pan-genome and the core-genome tree |
| `04_modelInputPrep` | builds the metadata, feature matrices and model inputs |
| `05_blockedXGboostModels` | genomovar-blocked XGBoost models (leave one genomovar out) for Clade A and Clade B |
| `06_processModelOutputs` | accuracy by round, SHAP processing and gene filters, final gene sets and final classifiers |
| `07_plotsAndStats` | figure scripts for the main figures (Figures 1 to 5) and the supplementary figures |
| `08_referenceGeneNames` | reference gene names (PAO1 or PA14) for the model features |
| `09_mutationCalling` | mutation-level analysis of the SHAP genes: reference choice, mixed models, observed support |
| `10_phylogenyAndDepth` | pruned rooted trees and phylogenetic depth of the environment classes (consenTRAIT) |
| `11_independentOrigins` | ancestral-state reconstruction and independent origins of environment-linked gene states |
| `12_studyTestsAndTransfer` | study-held-out tests and transfer of the models between clades |
| `13_phenotypes` | growth, biofilm and elastase phenotypes of the experimental strains against environment and phylogeny |
| `14_textNumbers` | counts and statistics quoted in the text and supplementary tables |
| `15_supplementaryFigureData` | tables and analyses behind the supplementary figures and Figure 5 |
| `environment` | software versions the analysis was run with |

## From the paper to the code

| Paper item | Code |
|---|---|
| Figures 1 to 4 | `07_plotsAndStats/Fig1_*.R` to `Fig4_*.R` (inputs from the stages above, copied by `07_plotsAndStats/00_stageFigureInputs.sh`) |
| Figure 5 | `07_plotsAndStats/Fig5_A.R`, `Fig5_B.R`; tables from `15_supplementaryFigureData/22` to `27` and `29` (share of importance carried by shared families); accuracy labels from `12_studyTestsAndTransfer/crossClade/02_confusion_data.py` |
| Supplementary figures S1 to S9 | `07_plotsAndStats/supplement/` and `07_plotsAndStats/SupFig_mutation_*.R`; tables from `15_supplementaryFigureData/` (the table in `07_plotsAndStats/README.md` maps every panel to its script and inputs) |
| Numbers in the text and supplementary tables | `14_textNumbers/`, `15_supplementaryFigureData/27`, `28`, `29`, `30`; genome-count flow `14_textNumbers/05_genome_count_flow.py` |

## Requirements

Python 3, R, and the command-line tools named in the stage READMEs (Bakta, CheckM, fastANI, Panaroo, Parsnp, harvesttools, CD-HIT, BLAST+, PastML and others). The mutation-calling stage also uses the Nextflow pipeline at <https://github.com/GaTechBrownLab/Mutant-Calling>. The software and package versions the analysis was run with are listed in [`environment/ENVIRONMENT.txt`](environment/ENVIRONMENT.txt).

## License

Free to use, modify and share for academic, non-profit purposes with attribution (cite the associated publication). No commercial use. See `LICENSE`.

The software is released for academic, non-profit use under the terms of `LICENSE`; no patent rights are granted. For commercial licensing enquiries, contact the corresponding author.
