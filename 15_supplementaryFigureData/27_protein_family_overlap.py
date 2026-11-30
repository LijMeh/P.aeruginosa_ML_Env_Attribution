#!/usr/bin/env python3
# ============================================================================
# Protein-family overlap of the two clades' final genes
# ============================================================================
# The final genes of both clades are clustered together at 70% protein identity (CD-HIT:
# cd-hit -c 0.7 -n 4, on the protein sequences of the final genes, 1,651 genes). Two levels of overlap are
# reported: identical feature (same Panaroo gene id) and protein family (same 70% cluster).
#
# Inputs (under 00_data/):
#   Figure_Processed_Data/Fig5/final_genes_clusters70.clstr
#       CD-HIT cluster file of the final genes of both clades (25_family_importance_table.py)
#   Final_Genes/Clade{A,B}/shap_genes_annotated.csv
#       final genes of each clade (column gene)
# Output (00_data/Figure_Processed_Data/Fig5/):
#   family_overlap_genes.csv       one row per final gene: clade, gene, protein family, family size, and whether the
#                                  same feature / the same family is also final in the other clade
# The counts are printed. Requires pandas and scipy.
# Environment variable: ENV_ATTRIBUTION_DATA (directory that contains 00_data).
# Run from the repository root:
#   python 15_supplementaryFigureData/27_protein_family_overlap.py
# ============================================================================

# ============================================================================
# Import Libraries
# ============================================================================
import os
import re
import pandas as pd
from scipy.stats import hypergeom

# ============================================================================
# Set Paths
# ============================================================================
DATA_ROOT = os.path.join(os.environ.get("ENV_ATTRIBUTION_DATA", "."), "00_data")
D = os.path.join(DATA_ROOT, "Figure_Processed_Data", "Fig5") + "/"

# ============================================================================
# Read Clusters and Final Genes
# ============================================================================

# ---- CD-HIT cluster file: gene -> family number ----
gc = {}
k = -1
for l in open(D + "final_genes_clusters70.clstr"):
    if l.startswith(">Cluster"):
        k = int(l.split()[1])
    else:
        m = re.search(r">([^\.\s]+)\.\.\.", l)
        if m:
            gc[m.group(1)] = k

# ---- Final genes of each clade, and the families they fall in ----
f = {
    f"Clade {c}": set(
        pd.read_csv(os.path.join(DATA_ROOT, "Final_Genes", f"Clade{c}", "shap_genes_annotated.csv"), usecols=["gene"]).gene
    )
    for c in "AB"
}
fam = {c: {gc[g] for g in f[c]} for c in f}
sizes = pd.Series(gc).value_counts()

# ============================================================================
# Overlap Counts
# ============================================================================
print("genes", {c: len(f[c]) for c in f}, "| identical feature shared:", len(f["Clade A"] & f["Clade B"]))
print(
    "families (70% protein clusters of the 1,651 final genes):", len(set(gc.values())),
    "| in A:", len(fam["Clade A"]), "in B:", len(fam["Clade B"]),
    "| shared:", len(fam["Clade A"] & fam["Clade B"]), "| union:", len(fam["Clade A"] | fam["Clade B"]),
)

# ---- One row per final gene: is the same feature / the same family also final in the other clade? ----
rows = []
for me, ot in (("Clade A", "Clade B"), ("Clade B", "Clade A")):
    for g in f[me]:
        same_feature = g in f[ot]
        same_family = gc[g] in fam[ot]
        rows.append(dict(
            clade_of_final_gene=me,
            gene=g,
            family=gc[g],
            family_size_in_final_genes=int(sizes[gc[g]]),
            same_feature_in_other_clade=same_feature,
            same_family_in_other_clade=same_family,
        ))
R = pd.DataFrame(rows)
R.to_csv(D + "family_overlap_genes.csv", index=False)

# ---- Per-clade counts ----
for me in ("Clade A", "Clade B"):
    d = R[R.clade_of_final_gene == me]
    n = len(d)
    a = d.same_feature_in_other_clade.sum()
    b = d.same_family_in_other_clade.sum()
    print(f"{me}: {n} genes | identical feature in the other clade {a} ({100*a/n:.1f}%) | protein family shared with the other clade {b} ({100*b/n:.1f}%) | same family but a different feature {b-a} ({100*(b-a)/n:.1f}%) | family not used by the other clade {n-b} ({100*(n-b)/n:.1f}%)")

# ---- Family overlap expected if the clades chose families independently (hypergeometric test) ----
N = len(set(gc.values()))
o = len(fam["Clade A"] & fam["Clade B"])
print("expected family overlap if independent over %d families: %.1f, observed %d, P(>=obs) %.2g"
      % (N, len(fam["Clade A"]) * len(fam["Clade B"]) / N, o, hypergeom.sf(o - 1, N, len(fam["Clade A"]), len(fam["Clade B"]))))
print("singleton families:", int((sizes == 1).sum()), "of", N, "| genes in singleton families:", int((R.family_size_in_final_genes == 1).sum()), "of", len(R))
