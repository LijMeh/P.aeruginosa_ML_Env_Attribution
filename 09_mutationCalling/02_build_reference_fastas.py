#!/usr/bin/env python3
# ============================================================================
# Build the reference FASTA files for the target genes (batch01 of the calling pipeline's reference input)
# ============================================================================
# Builds the reference FASTA files for the target genes of 01_target_genes.py.
#
# Reference units (from Mutation_Calling/target_genes.csv):
#   - whole-gene PAO1 references (category full and fragment) take the PA#### nucleotide and protein sequence from the
#     cleaned PAO1 annotation (falling back to the NCBI RefSeq record for loci absent from it);
#   - Panaroo-native references (category fragment and other) take the nucleotide sequence from pan_genome_reference.fa
#     (streamed) and the protein from the Panaroo protein FASTA files, falling back to the clade's translated protein
#     reference (first residue written as M for alternative start codons, as in the Panaroo protein files).
# Units already covered by the initial calling panel are not extracted.
# Sanity checks: the protein of every unit is compared with the translation of its nucleotide sequence.
#
# Inputs (under $ENV_ATTRIBUTION_DATA/00_data/...):
#   Mutation_Calling/target_genes.csv
#   Mutation_Calling/calling_output/initial_panel/validation_report.csv
#   Genome_Data/PAO1/Pseudomonas_aeruginosa_PAO1_107_cleaned.{ffn,faa}
#   Reference_Genes/reference/PAO1/GCF_000006765.1_ASM676v1_genomic.gbff
#   Genome_Data/pan_genome_reference.fa
#   feature_clusters/panaroo_proteins/{top_protein_seqs_PanarooUCF100.fasta,shap_genes_of_interest_blocked_model_prot.fasta}
#   feature_clusters/Clade{A,B}/genes_protein_reference.fasta
# Outputs (under 00_data/Mutation_Calling/references/):
#   gene_refs/{PAO1_nucleotide,PAO1_protein,Accessory_nucleotide,Accessory_protein}/<unit>_{nucl.fna,prot.faa}
#   batch01/{nucl,prot}/   symbolic links to the files above: the input folders of the external calling pipeline
#   unit_plan.csv          every unit with its type (PAO1 whole gene / Panaroo-native) and whether the initial panel
#                          already has it
# Environment variable: ENV_ATTRIBUTION_DATA = directory that contains 00_data/.
# The mutation calls themselves are made by the external calling pipeline on batch01/{nucl,prot}; that pipeline is not
# part of this repository.
# Requires: pandas, biopython.
# Run from the repository root:
#   python 09_mutationCalling/02_build_reference_fastas.py
# ============================================================================

# ============================================================================
# Import Libraries
# ============================================================================
import csv
import os
import pandas as pd
from pathlib import Path

# ============================================================================
# Set Paths
# ============================================================================
DATA_ROOT = Path(os.environ.get("ENV_ATTRIBUTION_DATA", ".")) / "00_data"
MC = DATA_ROOT / "Mutation_Calling"
REFS = MC / "references"
INIT = MC / "calling_output" / "initial_panel"
PAO1_FFN = DATA_ROOT / "Genome_Data" / "PAO1" / "Pseudomonas_aeruginosa_PAO1_107_cleaned.ffn"
PAO1_FAA = DATA_ROOT / "Genome_Data" / "PAO1" / "Pseudomonas_aeruginosa_PAO1_107_cleaned.faa"
PAO1_GBFF = DATA_ROOT / "Reference_Genes" / "reference" / "PAO1" / "GCF_000006765.1_ASM676v1_genomic.gbff"
PAN_REF = DATA_ROOT / "Genome_Data" / "pan_genome_reference.fa"
PAN_PROT = [
    DATA_ROOT / "feature_clusters" / "panaroo_proteins" / "top_protein_seqs_PanarooUCF100.fasta",
    DATA_ROOT / "feature_clusters" / "panaroo_proteins" / "shap_genes_of_interest_blocked_model_prot.fasta",
]
os.makedirs(REFS, exist_ok=True)

# ============================================================================
# FASTA Helper Functions
# ============================================================================
# read_fasta: return {header: sequence}; if `wanted` is given, only those headers are kept (the file is streamed).
def read_fasta(p, wanted=None):
    d = {}
    h = None
    ch = []
    keep = wanted is None
    for l in open(p):
        if l.startswith(">"):
            if h is not None and keep:
                d[h] = "".join(ch)
            h = l[1:].split()[0]
            keep = wanted is None or h in wanted
            ch = []
        elif keep:
            ch.append(l.strip())
    if h is not None and keep:
        d[h] = "".join(ch)
    return d


# write_fasta: write one record with the sequence wrapped at 60 characters per line.
def write_fasta(p, h, s):
    with open(p, "w") as o:
        o.write(f">{h}\n")
        [o.write(s[i:i + 60] + "\n") for i in range(0, len(s), 60)]


# ============================================================================
# Plan the Reference Units
# ============================================================================
t = pd.read_csv(MC / "target_genes.csv").drop_duplicates("gene")
run1 = set(pd.read_csv(INIT / "validation_report.csv").locus_tag_or_feature_id.dropna())

# PAO1 whole-gene units (full and fragment genes) and Panaroo-native units (fragment and other genes)
loci = sorted(set(t[t.category.isin(["full", "fragment"])].fullgene_unit.dropna()))
pan = sorted(set(t[t.category.isin(["fragment", "other"])].gene))

plan = (
    [dict(unit=u, type="PAO1 whole gene", already_in_initial_panel=u in run1) for u in loci]
    + [dict(unit=u, type="Panaroo-native", already_in_initial_panel=u in run1) for u in pan]
)
pd.DataFrame(plan).to_csv(f"{REFS}/unit_plan.csv", index=False)

# units not yet covered by the initial calling panel are the ones extracted below
new_loci = [u for u in loci if u not in run1]
new_pan = [u for u in pan if u not in run1]
print(
    f"PAO1 whole-gene references: {len(loci)} ({len(loci) - len(new_loci)} reused, {len(new_loci)} new)"
    f" | Panaroo-native: {len(pan)} ({len(pan) - len(new_pan)} reused, {len(new_pan)} new)"
)

# ============================================================================
# PAO1 Whole-gene References
# ============================================================================
nuc = read_fasta(PAO1_FFN, set(new_loci))
prot = read_fasta(PAO1_FAA, set(new_loci))
for d in ("PAO1_nucleotide", "PAO1_protein", "Accessory_nucleotide", "Accessory_protein"):
    os.makedirs(f"{REFS}/gene_refs/{d}", exist_ok=True)
miss = []

# ---- Loci absent from the cleaned PAO1 annotation: take them from the NCBI RefSeq record ----
REFSEQ = [u for u in new_loci if u not in nuc]
if REFSEQ:
    from Bio import SeqIO

    for rec in SeqIO.parse(str(PAO1_GBFF), "genbank"):
        for f in rec.features:
            if f.type == "CDS" and f.qualifiers.get("locus_tag", [""])[0] in REFSEQ and "translation" in f.qualifiers:
                lt = f.qualifiers["locus_tag"][0]
                nuc[lt] = str(f.extract(rec.seq))
                prot[lt] = f.qualifiers["translation"][0]
    print("PAO1 units taken from the NCBI RefSeq record (not in PAO1_107_cleaned):", [u for u in REFSEQ if u in nuc])

# ---- Write the PAO1 reference files ----
for u in new_loci:
    if u in nuc and u in prot:
        write_fasta(f"{REFS}/gene_refs/PAO1_nucleotide/{u}_nucl.fna", u, nuc[u])
        write_fasta(f"{REFS}/gene_refs/PAO1_protein/{u}_prot.faa", u, prot[u])
    else:
        miss.append(u)

# ============================================================================
# Panaroo-native References
# ============================================================================
print("streaming pan_genome_reference.fa ...")
an = read_fasta(PAN_REF, set(new_pan))
ap = {}
for p in PAN_PROT:
    ap.update({k: v for k, v in read_fasta(p, set(new_pan)).items() if k not in ap})

# Fallback for features missing from the Panaroo protein files (Clade B features): the translated protein reference of
# the clade; first residue M for alternative start codons (as in the Panaroo protein files).
OURS = [
    DATA_ROOT / "feature_clusters" / "CladeA" / "genes_protein_reference.fasta",
    DATA_ROOT / "feature_clusters" / "CladeB" / "genes_protein_reference.fasta",
]
fallback = []
for f in OURS:
    for k, v in read_fasta(f, {u for u in new_pan if u not in ap}).items():
        if k not in ap and k in an:
            v = v.rstrip("*")
            ap[k] = ("M" + v[1:]) if an[k][:3].upper() in ("GTG", "TTG", "CTG", "ATT", "ATC") else v
            fallback.append(k)
print("protein from the translated protein reference (not in the Panaroo protein files):", sorted(set(fallback)))

# ---- Write the Panaroo-native reference files ----
for u in new_pan:
    if u in an and u in ap:
        write_fasta(f"{REFS}/gene_refs/Accessory_nucleotide/{u}_nucl.fna", u, an[u])
        write_fasta(f"{REFS}/gene_refs/Accessory_protein/{u}_prot.faa", u, ap[u])
    else:
        miss.append(u)
print("missing sequences:", miss if miss else "none")

# ============================================================================
# Sanity Checks
# ============================================================================
# checks: the protein is the translation of the nucleotide for Panaroo-native units (sanity), lengths
import itertools

codon = {
    a + b + c: aa
    for (a, b, c), aa in zip(
        itertools.product("TCAG", repeat=3),
        "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG",
    )
}
tr = lambda s: "".join(codon.get(s[i:i + 3].upper(), "X") for i in range(0, len(s) - 2, 3))
bad = []
for u in new_pan:
    if u in an and u in ap:
        t_ = tr(an[u]).rstrip("*")
        p_ = ap[u].rstrip("*")
        if t_ != p_:
            bad.append((u, len(t_), len(p_)))
print("Panaroo-native units whose protein differs from the translation of the nucleotide:", bad if bad else "none")

bad2 = [u for u in new_loci if u in nuc and u in prot and tr(nuc[u]).rstrip("*") != prot[u].rstrip("*")]
print("PAO1 units whose protein differs from the translation of the nucleotide:", bad2 if bad2 else "none")

# ============================================================================
# Link the Reference Files into the Input Folders of the Calling Pipeline
# ============================================================================
for d_, e in (("nucl", "PAO1_nucleotide"), ("prot", "PAO1_protein"), ("nucl", "Accessory_nucleotide"), ("prot", "Accessory_protein")):
    os.makedirs(f"{REFS}/batch01/{d_}", exist_ok=True)
    for f in os.listdir(f"{REFS}/gene_refs/{e}"):
        dst = f"{REFS}/batch01/{d_}/{f}"
        if not os.path.islink(dst):
            os.symlink(f"{REFS}/gene_refs/{e}/{f}", dst)
print("batch01 nucl files:", len(os.listdir(f"{REFS}/batch01/nucl")), "| prot files:", len(os.listdir(f"{REFS}/batch01/prot")))
