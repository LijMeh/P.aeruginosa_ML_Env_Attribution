#!/usr/bin/env python3
# ============================================================================
# Protein-family importance table of Figure 5B
# ============================================================================
# The final gene sets of Clade A and Clade B are clustered together into protein families (CD-HIT, 70% protein
# identity, cd-hit -c 0.7 -n 4, on the protein sequence of each final gene). The importance of a family in a clade is
# the sum of the global mean |SHAP| of its final genes in that clade (the mean over the nine environments of the
# gene's mean |SHAP|), 0 if the clade selected no gene of the family. A family is 'shared' when both clades selected a
# gene of it, otherwise it belongs to the clade that did.
# For a family selected in one clade only, the highest share of the other clade's nine-class genomes that carry one of
# its genes is given (other_prev_max) with an availability class: absent (< 1%), rare (1-5%) or present (>= 5%) in the
# other clade.
# The label of a family is the reference gene name (short_label) of its most important member.
#
# Inputs (under 00_data/):
#   Final_Genes/Clade{A,B}/shap_genes_annotated.csv
#       gene, Env, mean_abs_shap (final genes; 06_processModelOutputs/filters/04_apply_study_confinement_filter.py)
#   feature_clusters/Clade{A,B}/genes_protein_reference.fasta
#       protein sequence of each gene (06_processModelOutputs/featureClusters)
#   Reference_Genes/Clade{A,B}/gene_names.csv
#       gene, short_label (08_referenceGeneNames/04_assign_names.py)
#   Model_Input/comprehensive_split_metadata.csv
#       Genome_ID, Clade, Niche, in_feature_matrix
#   Model_Input/full_labelled.parquet, full_labelled_ids.csv
#       presence/absence matrix of all genomes (04_modelInputPrep/13_cacheFullFeatureMatrix.py)
# Outputs (under 00_data/Figure_Processed_Data/Fig5/):
#   final_genes_protein.fasta, final_genes_clusters70(.clstr)   CD-HIT input and output
#   family_importance_table.csv   one row per family: family, imp_A, imp_B, n_genes_A, n_genes_B, label, group,
#                                 other_prev_max, availability
# External tool: cd-hit (version 4.8 or later) on PATH. Requires pandas, pyarrow, biopython.
# Environment variable: ENV_ATTRIBUTION_DATA = directory that contains 00_data.
# Run from the repository root:
#   python 15_supplementaryFigureData/25_family_importance_table.py
# ============================================================================

# ============================================================================
# Import Libraries
# ============================================================================
import os
import re
import subprocess
from pathlib import Path
import numpy as np
import pandas as pd
import pyarrow.parquet as pq
from Bio import SeqIO

# ============================================================================
# Set Paths
# ============================================================================
DATA_ROOT = Path(os.environ.get("ENV_ATTRIBUTION_DATA", ".")) / "00_data"
MI = DATA_ROOT / "Model_Input"
OUT = DATA_ROOT / "Figure_Processed_Data" / "Fig5"
OUT.mkdir(parents=True, exist_ok=True)

NINE_CLASS_LABELS = {"Bronchiectasis", "CF", "early.CF", "Urinary", "Wound", "Blood", "Aquatic", "Ocean", "Hospital.Environment", "Rectal/Feces"}

# ============================================================================
# Final Genes of Each Clade
# ============================================================================

# ---- Importance, short labels and protein sequences of the final genes ----
imp, names, prot = {}, {}, {}
for c in "AB":
    ann = pd.read_csv(DATA_ROOT / "Final_Genes" / f"Clade{c}" / "shap_genes_annotated.csv", usecols=["gene", "Env", "mean_abs_shap"])
    imp[c] = ann.groupby("gene").mean_abs_shap.mean()
    names[c] = pd.read_csv(
        DATA_ROOT / "Reference_Genes" / f"Clade{c}" / "gene_names.csv", usecols=["gene", "short_label"]
    ).drop_duplicates("gene").set_index("gene").short_label
    prot[c] = {
        r.id: str(r.seq)
        for r in SeqIO.parse(DATA_ROOT / "feature_clusters" / f"Clade{c}" / "genes_protein_reference.fasta", "fasta")
    }

# ---- All final genes of both clades (Clade A first) ----
genes = list(imp["A"].index) + [g for g in imp["B"].index if g not in set(imp["A"].index)]

# ============================================================================
# Cluster the Final Genes (CD-HIT)
# ============================================================================

# ---- Protein FASTA of the final genes ----
with open(OUT / "final_genes_protein.fasta", "w") as fh:
    for g in genes:
        fh.write(f">{g}\n{prot['A'].get(g) or prot['B'][g]}\n")

# ---- Cluster at 70% protein identity ----
subprocess.run(
    ["cd-hit", "-i", str(OUT / "final_genes_protein.fasta"), "-o", str(OUT / "final_genes_clusters70"),
     "-c", "0.7", "-n", "4", "-d", "0"],
    check=True,
    stdout=subprocess.DEVNULL,
)

# ---- Read the cluster file: gene -> family number ----
fam, k = {}, -1
for l in open(OUT / "final_genes_clusters70.clstr"):
    if l.startswith(">Cluster"):
        k = int(l.split()[1])
    else:
        m = re.search(r">([^\.\s]+)\.\.\.", l)
        if m:
            fam[m.group(1)] = k
assert set(fam) == set(genes), "every final gene must be in a cluster"

# ============================================================================
# Presence of the Final Genes in the Nine-Class Genomes
# ============================================================================

# ---- Presence of the final genes in the nine-class genomes of each clade ----
meta = pd.read_csv(
    MI / "comprehensive_split_metadata.csv", usecols=["Genome_ID", "Clade", "Niche", "in_feature_matrix"], low_memory=False
)
meta["g"] = meta.Genome_ID.astype(str).str.replace(".", "_", regex=False)
ids = [x.strip().replace(".", "_") for x in pd.read_csv(MI / "full_labelled_ids.csv").strain_id.astype(str)]
pos = {g: i for i, g in enumerate(ids)}
X = pq.read_table(MI / "full_labelled.parquet", columns=genes).to_pandas().to_numpy()

prev = {}
for c in "AB":
    sel = meta[
        (meta.Clade == f"Clade{c}") & meta.in_feature_matrix & meta.Niche.isin(NINE_CLASS_LABELS) & meta.g.isin(pos)
    ].g
    prev[c] = pd.Series(X[[pos[g] for g in sel]].mean(axis=0), index=genes)
    print(f"Clade {c}: {len(sel)} nine-class genomes")

# ============================================================================
# Family Table
# ============================================================================

# ---- One row per family: importance and gene count per clade, label, group and availability ----
rows = []
for f in sorted(set(fam.values())):
    mem = [g for g in genes if fam[g] == f]
    row = {"family": f}
    for c in "AB":
        m = [g for g in mem if g in imp[c].index]
        row[f"imp_{c}"] = float(imp[c][m].sum())
        row[f"n_genes_{c}"] = len(m)
    # Label of the family: reference gene name of its most important member
    best = max(mem, key=lambda g: max(imp[c].get(g, 0.0) for c in "AB"))
    row["label"] = names["A"].get(best) if best in names["A"].index else names["B"].get(best)
    if row["n_genes_A"] and row["n_genes_B"]:
        row.update(group="shared", other_prev_max=np.nan, availability="shared")
    else:
        # Family selected in one clade only: its highest prevalence in the other clade sets the availability class
        sel_c, oth = ("A", "B") if row["n_genes_A"] else ("B", "A")
        p = float(prev[oth][mem].max())
        row.update(
            group=f"Clade {sel_c} only",
            other_prev_max=p,
            availability=(
                f"restricted to Clade {sel_c} (absent from Clade {oth})" if p < 0.01
                else f"rare in Clade {oth} (1-5%)" if p < 0.05
                else f"present in Clade {oth} (>=5%), not selected there"
            ),
        )
    rows.append(row)

# ============================================================================
# Write Output
# ============================================================================
T = pd.DataFrame(rows)[["family", "imp_A", "imp_B", "n_genes_A", "n_genes_B", "label", "group", "other_prev_max", "availability"]]
T.to_csv(OUT / "family_importance_table.csv", index=False)
print(
    f"{len(T)} families; shared {int((T.group == 'shared').sum())}; "
    f"Clade A only {int((T.group == 'Clade A only').sum())}; Clade B only {int((T.group == 'Clade B only').sum())}"
)
