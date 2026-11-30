# 02_genomeQC

Downloads the assemblies, runs CheckM and keeps the genomes that pass the quality criteria.

Run from the repository root with `ENV_ATTRIBUTION_DATA` set to the directory that contains `00_data/`. Tools on PATH: NCBI `datasets`, `unzip`, CheckM, `bc`.

| Step | Script | Input | Output |
|---|---|---|---|
| 1 | `01_downloadGenomes.sh` | `Genome_Data/assemblyAccessions.txt` (or the subset `genomesToDownload.txt`) | `Genome_Data/genomes/` |
| 2 | `02_checkM.sh` | `Genome_Data/genomes/ncbi_dataset/data/`, `Genome_Data/pAeruginosa.ms` | `Genome_Data/genomes/fna_files/unfilt_genomes/`, `.../CheckM_Output/output.tsv` |
| 3 | `03_filterQuality.sh` | the CheckM output | `Genome_Data/genomes/fna_files/filt_genomes/` |

```bash
export ENV_ATTRIBUTION_DATA=/path/to/data_directory
bash 02_genomeQC/01_downloadGenomes.sh
bash 02_genomeQC/02_checkM.sh
bash 02_genomeQC/03_filterQuality.sh
```

Quality criteria (step 3): completeness >= 98, contamination <= 2, contig N50 >= 100,000, at most 300 contigs. For very large genome sets, run CheckM in batches (each batch in its own sub-folder of `fna_files/` with its own `output.tsv`); step 3 merges them.
Set `CHECKM_DATA_PATH` to the CheckM reference data (default `00_data/Genome_Data/checkM`).
