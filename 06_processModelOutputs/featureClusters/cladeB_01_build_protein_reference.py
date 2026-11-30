#!/usr/bin/env python3
# ============================================================================
# Build the Protein Reference FASTA for the Clade B SHAP Features
# ============================================================================
# Protein FASTA for the features that have SHAP values in Clade B, used as --reference-fasta of 02_clusterFeatures.py.
# Genes = union of the column names of all SHAP files in Blocked_Models/CladeB/SHAP_Values/. Sequences come from the
# nucleotide pan_genome_reference.fa (Panaroo), translated with the bacterial table 11 from the first reading frame,
# stopping at the first stop codon.
# Gene_Group_N features (genes merged because they have identical presence/absence patterns) take the protein of their
# FIRST constituent gene (mapping Gene_Group -> Genes in grouped_gene_info.csv, consistent with ModelInput_NoDuplicates.csv),
# written under the Gene_Group_N name.
#
# Inputs ($ENV_ATTRIBUTION_DATA/00_data/):
#   Blocked_Models/CladeB/SHAP_Values/shap_features_*.csv
#   Genome_Data/pan_genome_reference.fa
#   Model_Input/grouped_gene_info.csv      columns Gene_Group, Genes
# Outputs:
#   feature_clusters/CladeB/genes_protein_reference.fasta
#   feature_clusters/CladeB/protein_reference_report.tsv      one row per feature
# Requires Biopython.
# Run from the repository root:
#   python 06_processModelOutputs/featureClusters/cladeB_01_build_protein_reference.py
# ============================================================================

# ============================================================================
# Import Libraries
# ============================================================================
import glob
import os
import sys
import time
from pathlib import Path
import pandas as pd
from Bio import SeqIO
from Bio.Seq import Seq

# ============================================================================
# Set Paths
# ============================================================================
DATA_ROOT = Path(os.environ.get("ENV_ATTRIBUTION_DATA", ".")) / "00_data"
SHAP_DIR = DATA_ROOT / "Blocked_Models" / "CladeB" / "SHAP_Values"
OUT = DATA_ROOT / "feature_clusters" / "CladeB"
OUT.mkdir(parents=True, exist_ok=True)
REF = DATA_ROOT / "Genome_Data" / "pan_genome_reference.fa"
MAP = DATA_ROOT / "Model_Input" / "grouped_gene_info.csv"
t0 = time.time()

# ============================================================================
# Collect the Feature Names That Have SHAP Values
# ============================================================================

# The header line of each SHAP file lists one genome-ID column followed by the feature names.
genes = set()
for f in glob.glob(str(SHAP_DIR / "shap_features_*.csv")):
    genes.update(open(f).readline().strip().split(",")[1:])

gg = sorted(g for g in genes if g.startswith("Gene_Group_"))
plain = genes - set(gg)
print(f"genes {len(genes)}: {len(plain)} plain, {len(gg)} Gene_Group_N", flush=True)

# ============================================================================
# Resolve Gene_Group_N Features to a Representative Gene
# ============================================================================

# The Genes column of the mapping holds the constituent genes separated by ', '; the first one is used.
m = pd.read_csv(MAP, usecols=["Gene_Group", "Genes"]).set_index("Gene_Group")["Genes"]
rep = {g: m.loc[g].split(", ")[0] for g in gg if g in m.index}
unresolved = [g for g in gg if g not in rep]

# names_for: reference sequence ID -> list of feature names that receive that sequence
# (a plain gene maps to itself; a Gene_Group_N maps to its representative gene's sequence).
names_for = {}
for g in plain:
    names_for.setdefault(g, []).append(g)
for g, r in rep.items():
    names_for.setdefault(r, []).append(g)

# ============================================================================
# Translate the Reference Nucleotide Sequences
# ============================================================================

# Table 11 = bacterial genetic code. The sequence is trimmed to a multiple of 3 and translated from the first
# base; translation stops at the first stop codon (to_stop=True), so a gene with an internal stop gives a
# truncated protein, flagged by stopped_before_end in the report.
rows = []
found = set()
written = 0
with open(OUT / "genes_protein_reference.fasta", "w") as fh:
    for rec in SeqIO.parse(REF, "fasta"):
        if rec.id in names_for:
            nt = len(rec.seq) - (len(rec.seq) % 3)
            prot = str(Seq(str(rec.seq[:nt])).translate(table=11, to_stop=True))
            found.add(rec.id)
            for name in names_for[rec.id]:
                fh.write(f">{name}\n{prot}\n")
                written += 1
                rows.append({
                    "feature": name,
                    "source_gene": rec.id,
                    "is_gene_group": name.startswith("Gene_Group_"),
                    "nt_length": len(rec.seq),
                    "aa_length": len(prot),
                    "stopped_before_end": len(prot) < nt // 3 - 1,
                })

# ============================================================================
# Write the Report
# ============================================================================

# One row per written feature; features without any sequence in the reference are listed in the printed summary.
rep_df = pd.DataFrame(rows).sort_values("feature")
rep_df.to_csv(OUT / "protein_reference_report.tsv", sep="\t", index=False)
missing = sorted(genes - set(rep_df.feature))

print(
    f"written {written} sequences in {time.time()-t0:.0f}s | source ids found {len(found)}/{len(names_for)} | "
    f"features without a sequence: {len(missing)} {missing[:10]} | Gene_Group labels not in the mapping: {len(unresolved)}"
)
print(
    f"proteins that stop before the end of the CDS (internal stop): {int(rep_df.stopped_before_end.sum())} | "
    f"aa length: min {rep_df.aa_length.min()}, median {int(rep_df.aa_length.median())}, max {rep_df.aa_length.max()} | "
    f"zero-length proteins: {int((rep_df.aa_length==0).sum())}"
)
