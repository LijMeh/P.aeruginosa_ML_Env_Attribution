# 03_pangenomics

Annotates the filtered genomes, computes pairwise average nucleotide identity (ANI), assigns clades, clones and genomovars, builds the pan-genome and a core-genome tree.

Run from the repository root with `ENV_ATTRIBUTION_DATA` set to the directory that contains `00_data/`. Optional: `THREADS` (thread count of each step, defaults are given in the script headers).

| Step | Script | Main output (under `00_data/`) |
|---|---|---|
| 1 | `01_bakta.sh` | `Genome_Data/bakta_annotations/<genome>/` |
| 2 | `02_fastANI.sh` | `ANI_Clusters/fastANI_output/output_fastani.txt` |
| 3 | `03_mergeANIoutputs.sh` | `ANI_Clusters/fastANI_output/processed_merged_fastANI_output.csv` |
| 4 | `04_assignClades.sh` | `ANI_Clusters/fastANI_output/cladeAssignment.csv` (clade = closest of PAO1, PA14, PA7) |
| 5 | `05_assignClones.sh` | `ANI_Clusters/fastANI_output/ANI_cluster_99.99_output.csv` |
| 6 | `06_assignGenomovar.sh` | `ANI_Clusters/fastANI_output/ANI_cluster_99.5_output.csv` |
| 7 | `07_ANIcluster.sh` | `ANI_Clusters/fastANI_output/ANI_clusters/ANI_<threshold>/` (16 thresholds: 15 evenly spaced from 99.5 to 99.99, plus 99.33; Fig. 1C reads 99.33, 99.5, 99.75, 99.96, 99.99) |
| 8 | `08_panaroo_custom.sh` | `Model_Input/panarooOutput/` (strict 100% identity clustering) |
| 9 | `09_parsnp.sh` | `Phylogeny/parsnp_output/` (Parsnp tree), `Phylogeny/parsnp_branchUpdate.tree` (branch lengths rescaled with `harvesttools -u 1`) |

`00_clusterANI.py` is the clustering program called by steps 5 to 7 (connected components of genome pairs with ANI at or above a threshold).
Step 4 expects `ANI_Clusters/fastANI_output/reference_Output.txt`: the fastANI output of each genome against the three reference genomes in `Genome_Data/referenceGenomes/`.

```bash
export ENV_ATTRIBUTION_DATA=/path/to/data_directory
bash 03_pangenomics/01_bakta.sh
bash 03_pangenomics/02_fastANI.sh
bash 03_pangenomics/03_mergeANIoutputs.sh
bash 03_pangenomics/04_assignClades.sh
bash 03_pangenomics/05_assignClones.sh
bash 03_pangenomics/06_assignGenomovar.sh
bash 03_pangenomics/07_ANIcluster.sh
bash 03_pangenomics/08_panaroo_custom.sh
bash 03_pangenomics/09_parsnp.sh
```

Tools: Bakta, GNU parallel, fastANI, Panaroo, Parsnp, harvesttools (see `environment/ENVIRONMENT.txt`). Set `PANAROO_ENV` to a micromamba environment name if Panaroo is installed in one.
