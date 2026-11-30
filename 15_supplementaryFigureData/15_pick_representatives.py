#!/usr/bin/env python3
# ============================================================================
# Reference lists for the fastANI placement of the 47 analysed experimental strains
# ============================================================================
# One representative genome per genomovar. A genomovar is a connected component of the fastANI graph at ANI >= 99.5%
# (03_pangenomics/06_assignGenomovar.sh; column Genomovar_Cluster of comprehensive_split_metadata.csv).
# Representative rule: prefer Complete Genome / Chromosome assemblies, then fewest contigs, then highest contig N50,
# then highest CheckM completeness, then lowest CheckM contamination, then accession (deterministic).
#
# Inputs (under 00_data/):
#   Model_Input/comprehensive_split_metadata.csv                columns Genome_ID, Clade, Genomovar_Cluster, Clone_Cluster
#   Text_Numbers/assembly_level/assembly_parsed.csv             assembly level, contigs, N50, CheckM values
#                                                               (14_textNumbers/02_summaries.py)
#   Genome_Data/genomes/fna_files/filt_genomes/<Genome_ID>.fna  dataset genomes
#   Phenotypes/experimental_metadata.csv                        strain table (13_phenotypes/01_build_experimental_data.R)
#   Phenotypes/genomes/<strain>.fasta                           strain genomes (as used by 13_phenotypes/00_build_tree.sh)
# Outputs (under 00_data/Phenotypes/ani_placement/lists/):
#   representatives.csv   one row per genomovar: representative genome, quality fields, genomovar size, clade
#   ref_reps.txt          FASTA paths of the representatives
#   query_strains.txt     FASTA paths of the strains
#   strain_map.csv        strain -> file
# Run from the repository root:
#   ENV_ATTRIBUTION_DATA=<directory containing 00_data> python 15_supplementaryFigureData/15_pick_representatives.py
# ============================================================================

# ============================================================================
# Import Libraries
# ============================================================================

import os
import re
import pandas as pd
from pathlib import Path

# ============================================================================
# Set Paths
# ============================================================================

DATA_ROOT = Path(os.environ.get("ENV_ATTRIBUTION_DATA", ".")) / "00_data"
R = str(DATA_ROOT / "Phenotypes" / "ani_placement" / "lists") + "/"
os.makedirs(R, exist_ok=True)
FNA = str(DATA_ROOT / "Genome_Data" / "genomes" / "fna_files" / "filt_genomes") + "/"
PER = str(DATA_ROOT / "Phenotypes" / "genomes") + "/"

# ============================================================================
# Load Genome Metadata and Assembly Quality
# ============================================================================

m = pd.read_csv(
    DATA_ROOT / "Model_Input" / "comprehensive_split_metadata.csv",
    low_memory=False,
    usecols=["Genome_ID", "Clade", "Genomovar_Cluster", "Clone_Cluster"],
)
a = pd.read_csv(DATA_ROOT / "Text_Numbers" / "assembly_level" / "assembly_parsed.csv")
a["Genome_ID"] = a.accession.str.replace(".", "_", regex=False)

d = m.merge(a, on="Genome_ID", how="left")
print("genomes", len(d), "with assembly-level info", int(d.assembly_level.notna().sum()))

# ============================================================================
# Pick One Representative Genome per Genomovar
# ============================================================================

# Complete Genome / Chromosome first, then fewest contigs, highest N50, highest completeness, lowest contamination, accession
d["complete"] = d.assembly_level.isin(["Complete Genome", "Chromosome"]).astype(int)
d = d.sort_values(
    ["Genomovar_Cluster", "complete", "contigs", "n50", "checkm_completeness", "checkm_contamination", "Genome_ID"],
    ascending=[True, False, True, False, False, True, True],
)

# The first genome of each genomovar is its representative
rep = d.groupby("Genomovar_Cluster").head(1).copy()
size = d.groupby("Genomovar_Cluster").size().rename("genomovar_size")
rep = rep.merge(size, on="Genomovar_Cluster")

rep["fna"] = FNA + rep.Genome_ID + ".fna"
missing = [f for f in rep.fna if not os.path.exists(f)]
print("genomovars", len(rep), "| representative files missing:", len(missing))

# ============================================================================
# Write the Representative Table and Reference List
# ============================================================================

rep[[
    "Genomovar_Cluster", "Genome_ID", "Clade", "Clone_Cluster", "assembly_level", "contigs", "n50",
    "checkm_completeness", "checkm_contamination", "genomovar_size", "fna",
]].to_csv(R + "representatives.csv", index=False)
open(R + "ref_reps.txt", "w").write("\n".join(rep.fna) + "\n")

# ============================================================================
# Map the Experimental Strains to Their Genome Files
# ============================================================================

e = pd.read_csv(DATA_ROOT / "Phenotypes" / "experimental_metadata.csv")
files = {re.sub(r"\.(fasta|fa|fna)$", "", f): f for f in os.listdir(PER)}

# The genome file of a strain is found under its tree name, genome name or original ID
rows = []
for _, r in e.iterrows():
    k = next((x for x in (str(r.treeNames), str(r.Genome), str(r["Original.ID"])) if x in files), None)
    rows.append(dict(strain=r.Genome, tree_name=r.treeNames, source=r.Source, file=PER + files[k]))

P = pd.DataFrame(rows)
assert len(P) == 47 and P.file.map(os.path.exists).all()

# ============================================================================
# Write the Strain Map and Query List
# ============================================================================

P.to_csv(R + "strain_map.csv", index=False)
open(R + "query_strains.txt", "w").write("\n".join(P.file) + "\n")
print(rep.groupby("Clade").size().to_dict(), "| representative assembly levels:", rep.assembly_level.value_counts(dropna=False).to_dict())
