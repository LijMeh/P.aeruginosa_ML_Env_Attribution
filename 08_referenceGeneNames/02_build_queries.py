#!/usr/bin/env python3
# ============================================================================
# Build the BLAST query set
# ============================================================================
# Builds the BLAST query set: the union of the final gene lists of Clade A (674 genes) and Clade B (1,029 genes), with
# the protein sequence of each gene from the clade's genes_protein_reference.fasta. Genes in both lists must have
# identical protein sequences.
#
# Inputs (under $ENV_ATTRIBUTION_DATA/00_data/):
#   Final_Genes/Clade{A,B}/shap_genes_of_interest_blocked_model.csv
#   feature_clusters/Clade{A,B}/genes_protein_reference.fasta
# Outputs:
#   Reference_Genes/results/queries.faa
#   Reference_Genes/results/query_genes.csv   columns gene, in_A, in_B, protein_length
# Run from the repository root:
#   python 08_referenceGeneNames/02_build_queries.py
# ============================================================================

# ============================================================================
# Import Libraries
# ============================================================================

import os
from pathlib import Path
import pandas as pd
from Bio import SeqIO

# ============================================================================
# Set Paths
# ============================================================================

DATA_ROOT = Path(os.environ.get("ENV_ATTRIBUTION_DATA", ".")) / "00_data"
H = DATA_ROOT / "Reference_Genes"
lists = {c: DATA_ROOT / f"Final_Genes/Clade{c}/shap_genes_of_interest_blocked_model.csv" for c in "AB"}
refs = {c: DATA_ROOT / f"feature_clusters/Clade{c}/genes_protein_reference.fasta" for c in "AB"}

# ============================================================================
# Collect the Genes and Protein Sequences of Both Clades
# ============================================================================

genes = {c: list(pd.read_csv(p).gene.unique()) for c, p in lists.items()}
seqs = {}
for c in "AB":
    # Protein sequence of every gene of the clade (a trailing stop symbol is removed)
    prot = {r.id: str(r.seq).rstrip("*") for r in SeqIO.parse(refs[c], "fasta")}

    # Every listed gene needs a protein sequence
    miss = [g for g in genes[c] if g not in prot]
    assert not miss, f"clade {c}: {len(miss)} genes without a protein: {miss[:5]}"

    # A gene listed in both clades must have the same protein in both
    for g in genes[c]:
        if g in seqs:
            assert seqs[g] == prot[g], f"{g}: protein differs between clades"
        seqs[g] = prot[g]

# Union of the genes of both clades
allg = sorted(seqs)
print("A", len(genes["A"]), "B", len(genes["B"]), "union", len(allg), "shared", len(set(genes["A"]) & set(genes["B"])))
assert all(set(s) <= set("ACDEFGHIKLMNPQRSTVWYXBZUJO") and len(s) > 0 for s in seqs.values()), "unexpected characters or empty protein"

# ============================================================================
# Write Outputs
# ============================================================================

out = H / "results"
out.mkdir(parents=True, exist_ok=True)

# Query proteins in FASTA format
with open(out / "queries.faa", "w") as f:
    for g in allg:
        f.write(f">{g}\n{seqs[g]}\n")

# One row per query gene with its clade membership and protein length
pd.DataFrame(
    {
        "gene": allg,
        "in_A": [g in genes["A"] for g in allg],
        "in_B": [g in genes["B"] for g in allg],
        "protein_length": [len(seqs[g]) for g in allg],
    }
).to_csv(out / "query_genes.csv", index=False)
print(
    "lengths: min",
    min(map(len, seqs.values())),
    "median",
    sorted(map(len, seqs.values()))[len(seqs) // 2],
    "max",
    max(map(len, seqs.values())),
)
