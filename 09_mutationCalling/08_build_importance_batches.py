#!/usr/bin/env python3
# ============================================================================
# Build further reference batches for the external calling pipeline (genes above the importance threshold)
# ============================================================================
# Builds further reference batches for every gene with global mean |SHAP| above THRESHOLD in either clade.
#
# Reference unit per gene = the whole PAO1 gene (PA locus) when the gene has a PAO1 match in the BLAST step
# (Reference_Genes/results/gene_names_union.csv), otherwise the Panaroo-native sequence of the feature. PAO1 loci without
# a protein-coding record in the cleaned PAO1 annotation or the RefSeq record (for example a pseudogene) cannot be built;
# those genes use their Panaroo-native sequence instead.
# Units already present in the initial calling panel or in batch01 (references/unit_plan.csv,
# 02_build_reference_fastas.py) are skipped. The remaining units are ordered by their largest global importance over the
# two clades and cut into batches of at most BATCH_SIZE (batch02, batch03, ...).
# References are built as in 02_build_reference_fastas.py: PAO1 genes from the cleaned PAO1 annotation (RefSeq record for
# loci absent from it), Panaroo-native nucleotides from pan_genome_reference.fa, proteins from the Panaroo protein files,
# else the clade's translated protein reference (alternative start codons written as M).
# Check: the nucleotide length of every reference must equal 3 x protein length (+ 3 for a stop codon).
#
# THRESHOLD = 0.002 and BATCH_SIZE = 55 are set at the top of the script.
#
# Inputs (under $ENV_ATTRIBUTION_DATA/00_data/...):
#   Reference_Genes/results/gene_names_union.csv
#   Reference_Genes/reference/PAO1/GCF_000006765.1_ASM676v1_genomic.gbff
#   Final_Genes/Clade{A,B}/shap_genes_annotated.csv
#   Mutation_Calling/calling_output/initial_panel/validation_report.csv
#   Mutation_Calling/references/unit_plan.csv
#   Genome_Data/PAO1/Pseudomonas_aeruginosa_PAO1_107_cleaned.{ffn,faa}
#   Genome_Data/pan_genome_reference.fa
#   feature_clusters/panaroo_proteins/*.fasta
#   feature_clusters/Clade{A,B}/genes_protein_reference.fasta
# Outputs (under 00_data/Mutation_Calling/references/):
#   gene_refs/{PAO1_nucleotide,PAO1_protein,Accessory_nucleotide,Accessory_protein}/
#   batchNN/{nucl,prot}/   symbolic links; input folders of the external calling pipeline
#   batch_plan.csv         units, type, importance, batch
# Environment variable: ENV_ATTRIBUTION_DATA = directory that contains 00_data/.
# Requires: pandas, numpy, biopython.
# Run from the repository root:
#   python 09_mutationCalling/08_build_importance_batches.py
# ============================================================================

# ============================================================================
# Import Libraries
# ============================================================================
import os
import itertools
import pandas as pd
import numpy as np
from pathlib import Path
from Bio import SeqIO

# ============================================================================
# Settings and Paths
# ============================================================================
# THRESHOLD: minimum global mean |SHAP| (maximum over the two clades) for a gene to get a reference; BATCH_SIZE: units per batch.
THRESHOLD, BATCH_SIZE = 0.002, 55
DATA_ROOT = Path(os.environ.get("ENV_ATTRIBUTION_DATA", ".")) / "00_data"
MC = DATA_ROOT / "Mutation_Calling"
PROJECT = MC / "references"
INIT = MC / "calling_output" / "initial_panel"
REF = DATA_ROOT / "Reference_Genes"
PAO1_GBFF = REF / "reference" / "PAO1" / "GCF_000006765.1_ASM676v1_genomic.gbff"

# PAO1 gene nucleotide sequences
PAO1_FFN = DATA_ROOT / "Genome_Data" / "PAO1" / "Pseudomonas_aeruginosa_PAO1_107_cleaned.ffn"
# PAO1 protein sequences
PAO1_FAA = DATA_ROOT / "Genome_Data" / "PAO1" / "Pseudomonas_aeruginosa_PAO1_107_cleaned.faa"
# Panaroo-native nucleotide sequences
PAN_REF = DATA_ROOT / "Genome_Data" / "pan_genome_reference.fa"

# Panaroo protein files, tried in this order; OURS = the clades' translated protein references, used when a protein is in neither.
PAN_PROT = [
    DATA_ROOT / "feature_clusters" / "panaroo_proteins" / "top_protein_seqs_PanarooUCF100.fasta",
    DATA_ROOT / "feature_clusters" / "panaroo_proteins" / "shap_genes_of_interest_blocked_model_prot.fasta",
]
OURS = [
    DATA_ROOT / "feature_clusters" / "CladeA" / "genes_protein_reference.fasta",
    DATA_ROOT / "feature_clusters" / "CladeB" / "genes_protein_reference.fasta",
]
os.makedirs(PROJECT, exist_ok=True)


# ============================================================================
# FASTA Helper Functions
# ============================================================================
def read_fasta(p, wanted):
    """Read only the records whose id (first word of the header) is in `wanted`; returns {id: sequence}."""
    d = {}
    h = None
    ch = []
    keep = False
    for l in open(p):
        if l.startswith(">"):
            if h is not None and keep:
                d[h] = "".join(ch)
            h = l[1:].split()[0]
            keep = h in wanted
            ch = []
        elif keep:
            ch.append(l.strip())
    if h is not None and keep:
        d[h] = "".join(ch)
    return d


def write_fasta(p, h, s):
    """Write one record with the sequence wrapped at 60 characters per line."""
    with open(p, "w") as o:
        o.write(f">{h}\n")
        [o.write(s[i:i + 60] + "\n") for i in range(0, len(s), 60)]


# ============================================================================
# Units That Already Have a Reference
# ============================================================================
done = set(pd.read_csv(INIT / "validation_report.csv").locus_tag_or_feature_id.dropna())

# units of the target genes (batch01 and those already in the initial panel)
done |= set(pd.read_csv(f"{PROJECT}/unit_plan.csv").unit)

# ============================================================================
# Assign Each Gene to a Reference Unit
# ============================================================================
# unit = PAO1 locus tag when the gene has a PAO1 match (ref_used == "PAO1"), otherwise the Panaroo gene id.
t = pd.read_csv(REF / "results" / "gene_names_union.csv").set_index("gene")
t["unit"] = np.where((t.ref_used == "PAO1") & t.locus_tag.notna(), t.locus_tag, t.index)
t["unit_type"] = np.where((t.ref_used == "PAO1") & t.locus_tag.notna(), "PAO1", "Panaroo")

# PAO1 loci without a protein-coding record in PAO1_107_cleaned or the RefSeq record (for example a pseudogene) cannot be built: those genes use their Panaroo-native sequence as the reference instead
# avail = PAO1 loci that have both a nucleotide and a protein sequence in the cleaned annotation, plus CDS with a translation in the RefSeq record
avail = {l[1:].split()[0] for l in open(PAO1_FFN) if l.startswith(">")} & {l[1:].split()[0] for l in open(PAO1_FAA) if l.startswith(">")}
for rec in SeqIO.parse(str(PAO1_GBFF), "genbank"):
    avail |= {f.qualifiers["locus_tag"][0] for f in rec.features if f.type == "CDS" and "translation" in f.qualifiers and "locus_tag" in f.qualifiers}
fallback_units = sorted({u for u, ty in zip(t.unit, t.unit_type) if ty == "PAO1" and u not in avail})
print("PAO1 units without a usable sequence (their genes fall back to the Panaroo sequence):", fallback_units)
fb_mask = (t.unit_type == "PAO1") & ~t.unit.isin(avail)
t.loc[fb_mask, "unit"] = t.index[fb_mask]
t.loc[fb_mask, "unit_type"] = "Panaroo"

# ============================================================================
# Global Importance per Gene and Selection of New Units
# ============================================================================
# importance = largest global mean |SHAP| of the gene over the two clades.
imp = {}
for c in "AB":
    na = pd.read_csv(DATA_ROOT / "Final_Genes" / f"Clade{c}" / "shap_genes_annotated.csv")
    imp[c] = na.groupby("gene").mean_abs_shap.mean()
t["importance"] = pd.concat([imp["A"], imp["B"]], axis=1).max(axis=1).reindex(t.index)

# One row per unit (several genes can share a unit); the unit takes the largest importance of its genes.
sel = t[t.importance > THRESHOLD].copy()
units = (
    sel.groupby("unit")
    .agg(
        unit_type=("unit_type", "first"),
        importance=("importance", "max"),
        n_genes=("importance", "size"),
        example_gene=("importance", "idxmax"),
    )
    .sort_values("importance", ascending=False)
)

# Units not yet covered are cut into consecutive batches of BATCH_SIZE in order of importance; numbering starts at batch02.
units["already_run"] = units.index.isin(done)
new = units[~units.already_run].copy()
new["batch"] = ["batch%02d" % (2 + i // BATCH_SIZE) for i in range(len(new))]
print(
    f"genes above {THRESHOLD}: {len(sel)} | reference units {len(units)} | already covered {int(units.already_run.sum())}"
    f" | new {len(new)} | batches: {new.batch.value_counts().sort_index().to_dict()}"
)
new.reset_index().to_csv(f"{PROJECT}/batch_plan.csv", index=False)

# ============================================================================
# Collect Reference Sequences
# ============================================================================
# pa = PAO1 units, pn = Panaroo-native units. PAO1 sequences come from the cleaned annotation; loci missing there are taken from the RefSeq record.
pa = list(new[new.unit_type == "PAO1"].index)
pn = list(new[new.unit_type == "Panaroo"].index)
nuc = read_fasta(PAO1_FFN, set(pa))
prot = read_fasta(PAO1_FAA, set(pa))
rs = [u for u in pa if u not in nuc or u not in prot]
if rs:
    for rec in SeqIO.parse(str(PAO1_GBFF), "genbank"):
        for f in rec.features:
            if f.type == "CDS" and f.qualifiers.get("locus_tag", [""])[0] in rs and "translation" in f.qualifiers:
                lt = f.qualifiers["locus_tag"][0]
                nuc[lt] = str(f.extract(rec.seq))
                prot[lt] = f.qualifiers["translation"][0]
    print("PAO1 units completed from the NCBI RefSeq record (nucleotide and/or protein missing in PAO1_107_cleaned):", [u for u in rs if u in nuc and u in prot])

# Panaroo-native units: nucleotides from pan_genome_reference.fa; proteins from the Panaroo protein files (first file wins), else the clade's translated reference.
an = read_fasta(PAN_REF, set(pn))
ap = {}
for p in PAN_PROT:
    ap.update({k: v for k, v in read_fasta(p, set(pn)).items() if k not in ap})
fb = []
for f in OURS:
    for k, v in read_fasta(f, {u for u in pn if u not in ap}).items():
        if k not in ap and k in an:
            v = v.rstrip("*")

            # An alternative start codon (GTG, TTG, CTG, ATT, ATC) is translated as V/L/I; write it as M so the protein matches the nucleotide reference.
            ap[k] = ("M" + v[1:]) if an[k][:3].upper() in ("GTG", "TTG", "CTG", "ATT", "ATC") else v
            fb.append(k)
print("Panaroo units with the protein from the translated reference:", len(set(fb)))

# ============================================================================
# Write the Reference FASTA Files (gene_refs/)
# ============================================================================
for d in ("PAO1_nucleotide", "PAO1_protein", "Accessory_nucleotide", "Accessory_protein"):
    os.makedirs(f"{PROJECT}/gene_refs/{d}", exist_ok=True)
miss = []
for u in pa:
    if u in nuc and u in prot:
        write_fasta(f"{PROJECT}/gene_refs/PAO1_nucleotide/{u}_nucl.fna", u, nuc[u])
        write_fasta(f"{PROJECT}/gene_refs/PAO1_protein/{u}_prot.faa", u, prot[u])
    else:
        miss.append(u)
for u in pn:
    if u in an and u in ap:
        write_fasta(f"{PROJECT}/gene_refs/Accessory_nucleotide/{u}_nucl.fna", u, an[u])
        write_fasta(f"{PROJECT}/gene_refs/Accessory_protein/{u}_prot.faa", u, ap[u])
    else:
        miss.append(u)
print("missing sequences:", miss if miss else "none")
assert not miss

# ============================================================================
# Check: Nucleotide Length Must Be 3 x Protein Length (+3 for a Stop Codon)
# ============================================================================
# (the codon table below is defined but not used by the checks that follow)
codon = {
    a + b + c: aa
    for (a, b, c), aa in zip(
        itertools.product("TCAG", repeat=3),
        "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG",
    )
}


def L(f):
    """Total sequence length (characters outside header lines) of a FASTA file."""
    return sum(len(l.strip()) for l in open(f) if not l.startswith(">"))


bad = []
for u, r in new.iterrows():
    d1, d2 = ("PAO1_nucleotide", "PAO1_protein") if r.unit_type == "PAO1" else ("Accessory_nucleotide", "Accessory_protein")
    nl = L(f"{PROJECT}/gene_refs/{d1}/{u}_nucl.fna")
    pl = L(f"{PROJECT}/gene_refs/{d2}/{u}_prot.faa")
    if nl not in (3 * pl, 3 * pl + 3):
        bad.append((u, nl, pl))
print("references whose nucleotide length is not 3 x protein (+stop):", bad if bad else "none")

# ============================================================================
# Link the References into One Input Folder per Batch (Symbolic Links)
# ============================================================================
for b in sorted(new.batch.unique()):
    for k in ("nucl", "prot"):
        os.makedirs(f"{PROJECT}/{b}/{k}", exist_ok=True)
    for u, r in new[new.batch == b].iterrows():
        for k, (dn, ext) in {
            "nucl": ("PAO1_nucleotide" if r.unit_type == "PAO1" else "Accessory_nucleotide", "nucl.fna"),
            "prot": ("PAO1_protein" if r.unit_type == "PAO1" else "Accessory_protein", "prot.faa"),
        }.items():
            dst = f"{PROJECT}/{b}/{k}/{u}_{ext}"
            if not os.path.islink(dst):
                os.symlink(f"{PROJECT}/gene_refs/{dn}/{u}_{ext}", dst)
    print(
        b, "references:", len(os.listdir(f"{PROJECT}/{b}/nucl")),
        "| importance range %.4f-%.4f" % (new[new.batch == b].importance.min(), new[new.batch == b].importance.max()),
    )
