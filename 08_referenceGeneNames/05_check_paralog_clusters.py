#!/usr/bin/env python3
# ============================================================================
# Check whether CD-HIT clusters with different reference loci are paralog families
# ============================================================================
# For every CD-HIT cluster whose listed genes map to different reference loci
# (Reference_Genes/results/cluster_consistency_{A,B}.csv, status different_loci), reports the pairwise protein identity
# of the genes and of the reference proteins they map to (global alignment, BLOSUM62, gap open -10, extend -0.5;
# identity = matches / alignment columns; also matches / length of the shorter protein).
# If the reference proteins of two loci are as similar as the genes are to each other, the cluster is a paralog family
# and the different loci are expected.
#
# Inputs (under $ENV_ATTRIBUTION_DATA/00_data/):
#   Reference_Genes/results/cluster_consistency_{A,B}.csv, queries.faa, gene_names_union.csv   (04_assign_names.py,
#                                                                                              02_build_queries.py)
#   Reference_Genes/reference/
# Outputs:
#   Reference_Genes/results/paralog_check.csv   (the table is also printed)
# Run from the repository root:
#   python 08_referenceGeneNames/05_check_paralog_clusters.py
# ============================================================================

# ============================================================================
# Import Libraries
# ============================================================================

import os
from itertools import combinations
from pathlib import Path
import pandas as pd
from Bio import SeqIO, Align
from Bio.Align import substitution_matrices

# ============================================================================
# Set Paths and Aligner
# ============================================================================

H = Path(os.environ.get("ENV_ATTRIBUTION_DATA", ".")) / "00_data" / "Reference_Genes"
R = H / "results"

# Global protein alignment: BLOSUM62, gap open -10, gap extend -0.5
al = Align.PairwiseAligner()
al.substitution_matrix = substitution_matrices.load("BLOSUM62")
al.open_gap_score = -10
al.extend_gap_score = -0.5
al.mode = "global"


# ident(): percent identity of the global alignment of a and b, over alignment columns and over the shorter protein.
def ident(a, b):
    aln = al.align(a, b)[0]
    m = cols = 0
    for (s1, e1), (s2, e2) in zip(*aln.aligned):
        m += sum(x == y for x, y in zip(a[s1:e1], b[s2:e2]))
    cols = aln.length
    return 100 * m / cols, 100 * m / min(len(a), len(b))


# ============================================================================
# Load Query and Reference Proteins
# ============================================================================

# Query proteins (the final genes)
q = {r.id: str(r.seq) for r in SeqIO.parse(R / "queries.faa", "fasta")}

# Reference protein translation of every CDS, by locus tag, for PAO1 and PA14
ref = {}
for name, acc in (("PAO1", "GCF_000006765.1_ASM676v1"), ("PA14", "GCF_000014625.1_ASM1462v1")):
    for rec in SeqIO.parse(H / f"reference/{name}/{acc}_genomic.gbff", "genbank"):
        for f in rec.features:
            if f.type == "CDS" and "translation" in f.qualifiers and "locus_tag" in f.qualifiers:
                ref[f.qualifiers["locus_tag"][0]] = f.qualifiers["translation"][0]

# Reference locus and gene name assigned to every gene
gn = pd.read_csv(R / "gene_names_union.csv").set_index("gene")

# ============================================================================
# Pairwise Identity for Clusters with Different Loci
# ============================================================================

rows = []
for c in "AB":
    # Keep the clusters whose genes map to different reference loci
    cc = pd.read_csv(R / f"cluster_consistency_{c}.csv")
    cc = cc[cc.status == "different_loci"]
    for _, r in cc.iterrows():
        for g1, g2 in combinations(r.genes.split(";"), 2):
            l1, l2 = gn.loc[g1, "locus_tag"], gn.loc[g2, "locus_tag"]
            # Identity of the two genes, and of the two reference proteins when both loci exist and differ
            gi = ident(q[g1], q[g2])
            ri = ident(ref[l1], ref[l2]) if l1 != l2 and isinstance(l1, str) and isinstance(l2, str) else (None, None)
            rows.append(
                {
                    "clade": c,
                    "aa_cluster": r.aa_cluster,
                    "gene_1": g1,
                    "gene_2": g2,
                    "locus_1": l1,
                    "name_1": gn.loc[g1, "gene_name"],
                    "locus_2": l2,
                    "name_2": gn.loc[g2, "gene_name"],
                    "gene_pair_identity_aligned": round(gi[0], 1),
                    "gene_pair_identity_of_shorter": round(gi[1], 1),
                    "reference_pair_identity_aligned": None if ri[0] is None else round(ri[0], 1),
                    "reference_pair_identity_of_shorter": None if ri[1] is None else round(ri[1], 1),
                }
            )

# ============================================================================
# Write and Print the Table
# ============================================================================

out = pd.DataFrame(rows)
out.to_csv(R / "paralog_check.csv", index=False)
pd.set_option("display.width", 250)
print(out.drop(columns=["gene_1", "gene_2"]).to_string(index=False))
