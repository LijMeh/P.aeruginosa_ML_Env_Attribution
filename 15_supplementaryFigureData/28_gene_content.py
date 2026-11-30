#!/usr/bin/env python3
# ============================================================================
# Core and accessory gene content of Clade A against Clade B
# ============================================================================
# Core and accessory gene content of Clade A against Clade B, for the 11,437 analysed genomes.
#
# Inputs (under 00_data/):
#   Model_Input/panarooDefault/gene_presence_absence.Rtab
#       Panaroo presence/absence table of a default-parameter run (5 batches with panaroo 1.5.2,
#       --clean-mode sensitive --remove-invalid-genes --no_clean_edges, identity -c 0.98 (default), merged with
#       panaroo-merge --alignment core -t 100 (merge identity -c left at its default 0.95);
#       72,701 gene clusters x 11,598 genomes)
#   Model_Input/comprehensive_split_metadata.csv
#       columns Genome_ID, Clade, in_feature_matrix (the 11,437 analysed genomes)
# Definitions: prevalence of a gene cluster in a clade = share of that clade's analysed genomes carrying it.
# Core = prevalence of at least 95% in the clade; accessory = present in the clade (prevalence above 0) but
# below 95%; absent = prevalence 0. Clade C (38 genomes) is not used.
# Outputs (00_data/Text_Numbers/gene_content/):
#   gene_content_gene_prevalence_by_clade.csv   per gene cluster: genomes carrying it, prevalence and state in each clade
#   gene_content_genome_counts.csv              analysed genomes per clade and how many are in the Panaroo table
#   gene_content_state_crosstab.csv             gene clusters by state in Clade A (rows) and Clade B (columns)
#   gene_content_overlap.csv                    core, accessory and present gene sets: sizes, shared, Jaccard index
#   gene_content_summary.json                   number of gene clusters, genomes per clade, genomes in the table
# Environment variable: ENV_ATTRIBUTION_DATA (directory that contains 00_data). Requires numpy and pandas.
# Run from the repository root:
#   python 15_supplementaryFigureData/28_gene_content.py
# ============================================================================

# ============================================================================
# Import Libraries
# ============================================================================
import os
from pathlib import Path
import numpy as np
import pandas as pd
import json

# ============================================================================
# Set Paths and Parameters
# ============================================================================
DATA_ROOT = Path(os.environ.get("ENV_ATTRIBUTION_DATA", ".")) / "00_data"
RTAB = DATA_ROOT / "Model_Input" / "panarooDefault" / "gene_presence_absence.Rtab"
OUT = DATA_ROOT / "Text_Numbers" / "gene_content"
OUT.mkdir(parents=True, exist_ok=True)
OUT = str(OUT) + "/"

CORE = 0.95

# ============================================================================
# Analysed Genomes
# ============================================================================

# ---- Analysed genomes and their clade ----
m = pd.read_csv(
    DATA_ROOT / "Model_Input" / "comprehensive_split_metadata.csv",
    usecols=["Genome_ID", "Clade", "in_feature_matrix"],
    low_memory=False,
)
m = m[m.in_feature_matrix].copy()
m["Clade"] = m.Clade.str.replace("Clade", "Clade ", regex=False)

# ---- Genomes in the Panaroo table (header of the Rtab file) ----
with open(RTAB) as f:
    hdr = f.readline().rstrip("\n").split("\t")
    genomes = hdr[1:]
gidx = {g: i for i, g in enumerate(genomes)}
m["in_rtab"] = m.Genome_ID.isin(gidx)

# ---- Genome counts per clade ----
cnt_rows = []
for cl in ("Clade A", "Clade B", "Clade C"):
    d = m[m.Clade == cl]
    cnt_rows.append({
        "Clade": cl,
        "Analysed genomes": len(d),
        "Of these in the Panaroo table": int(d.in_rtab.sum()),
        "Missing from the Panaroo table": int((~d.in_rtab).sum()),
    })
cnt = pd.DataFrame(cnt_rows)

# ---- Column positions of the Clade A and Clade B genomes in the Rtab ----
use = m[m.in_rtab & m.Clade.isin(["Clade A", "Clade B"])]
colA = np.array([gidx[g] for g in use[use.Clade == "Clade A"].Genome_ID])
colB = np.array([gidx[g] for g in use[use.Clade == "Clade B"].Genome_ID])

# ============================================================================
# Gene Prevalence by Clade
# ============================================================================

# ---- Number of genomes carrying each gene cluster in each clade ----
names, ca, cb = [], [], []
with open(RTAB) as f:
    f.readline()
    for line in f:
        name, rest = line.rstrip("\n").split("\t", 1)
        v = np.array(rest.split("\t"), dtype=np.int8)
        names.append(name)
        ca.append(int(v[colA].sum()))
        cb.append(int(v[colB].sum()))

# ---- Prevalence and state (Core, Accessory or Absent) in each clade ----
g = pd.DataFrame({"gene": names, "n_A": ca, "n_B": cb})
nA, nB = len(colA), len(colB)
g["freq_A"] = g.n_A / nA
g["freq_B"] = g.n_B / nB
assert (g.freq_A <= 1).all() and set(np.unique(v)) <= {0, 1}


def state(f):
    return np.where(f >= CORE, "Core", np.where(f > 0, "Accessory", "Absent"))


g["state_A"] = state(g.freq_A)
g["state_B"] = state(g.freq_B)

# ============================================================================
# Write Outputs
# ============================================================================
g.to_csv(OUT + "gene_content_gene_prevalence_by_clade.csv", index=False)
cnt.to_csv(OUT + "gene_content_genome_counts.csv", index=False)

# ---- State crosstab: Clade A (rows) against Clade B (columns) ----
sts = ["Core", "Accessory", "Absent"]
ct = pd.crosstab(g.state_A, g.state_B).reindex(index=sts, columns=sts, fill_value=0)
ct.index = [f"Clade A: {s}" for s in sts]
ct.columns = [f"Clade B: {s}" for s in sts]
ct.reset_index(names="").rename(columns={"": "State in Clade A (rows) and Clade B (columns)"}).to_csv(
    OUT + "gene_content_state_crosstab.csv", index=False
)


# ---- Overlap of the core, accessory and present gene sets ----
# One row per gene set: sizes in each clade, shared, clade-only counts, Jaccard index.
def row(kind, a, b, both):
    u = a + b - both
    return {
        "Gene set": kind,
        "Clade A genes": a,
        "Clade B genes": b,
        "Shared (in the set in both clades)": both,
        "Clade A only": a - both,
        "Clade B only": b - both,
        "Shared as % of Clade A set": round(100 * both / a, 2),
        "Shared as % of Clade B set": round(100 * both / b, 2),
        "Jaccard index": round(both / u, 4),
        "Percentage gap (100 x (1 - Jaccard))": round(100 * (1 - both / u), 2),
    }


A, B = g.state_A, g.state_B
rows = [
    row("Core (prevalence 95% or more in the clade)", int((A == "Core").sum()), int((B == "Core").sum()),
        int(((A == "Core") & (B == "Core")).sum())),
    row("Accessory (present, below 95% in the clade)", int((A == "Accessory").sum()), int((B == "Accessory").sum()),
        int(((A == "Accessory") & (B == "Accessory")).sum())),
    row("Present in the clade (core or accessory)", int((A != "Absent").sum()), int((B != "Absent").sum()),
        int(((A != "Absent") & (B != "Absent")).sum())),
]
pd.DataFrame(rows).to_csv(OUT + "gene_content_overlap.csv", index=False)

# ---- Summary numbers and console output ----
summ = {"genes": len(g), "nA": nA, "nB": nB, "rtab_genomes": len(genomes)}
json.dump(summ, open(OUT + "gene_content_summary.json", "w"))
print(cnt.to_string(index=False))
print(ct.to_string())
print(pd.DataFrame(rows).T.to_string())
print(summ)
