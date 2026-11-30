# 01_metadataPrep

Downloads the NCBI metadata of *P. aeruginosa* assemblies and filters it by assembly quality and isolation source.

Run from the repository root with `ENV_ATTRIBUTION_DATA` set to the directory that contains `00_data/`.

| Step | Script | Input | Output |
|---|---|---|---|
| 1 | `01_downloadGenomeMetadata.sh` | NCBI (`datasets`, `dataformat` on PATH) | `00_data/Genome_Data/PA_30K_GenomeMetadata.tsv` |
| 2 | `02_filterGenomeMetadata.py` | `Genome_Data/PA_30K_GenomeMetadata.tsv`, `Genome_Data/curated_metadata.csv` | `Model_Input/rawMetadata.csv`, `Genome_Data/assemblyAccessions.txt` |

```bash
export ENV_ATTRIBUTION_DATA=/path/to/data_directory
bash 01_metadataPrep/01_downloadGenomeMetadata.sh
python 01_metadataPrep/02_filterGenomeMetadata.py
```

Step 2 keeps assemblies with at most 300 contigs and a contig N50 of at least 100,000, assigns each assembly a `Niche` from keywords in the isolation-source and host-disease fields, and adds the curated early-CF and bronchiectasis table.
