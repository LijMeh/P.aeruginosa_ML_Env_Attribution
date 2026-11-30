#!/usr/bin/env python3
# ============================================================================
# Re-join mutation calls with environment labels and compare whole-gene with fragment references
# ============================================================================
# Re-joins the calls of the external mutation-calling pipeline with the environment labels, and compares whole-gene
# with fragment references.
#
# For every reference unit listed in references/unit_plan.csv (from 02_build_reference_fastas.py) the per-genome call
# table <unit>_funct_no_funct_alt.csv (columns Genome, Mutation, Mut_Status, Mut_Type) is read from the calling output:
# the batch01 run or the initial panel run, or, for units re-called against the commonest allele of a clade (see
# README), the merged table listed in Mutation_Calling/recalled_units.csv (columns unit, path; written by
# 04_merge_recalls.py). Without that file all units are read from the first run.
# Each row is joined with the nine-class environment label, clade and genomovar cluster of the genome
# (testTrainMetadata.csv of each clade).
#
# Start-residue correction: the reference protein writes an alternative start codon (GTG, TTG, CTG, ATT/ATC/ATA) as M,
# while the pipeline translates the genomes' own nucleotides with the standard table (V, L, L, I), so a genome that
# keeps the reference start codon gets an "M1V"-type call although it is wild type. The corrected columns
# (Mutation_corrected, Mut_Status_corrected, Mut_Type_corrected) drop that token (the original columns are kept); a row
# whose only change was that token becomes WT / Functional.
#
# Fragment comparison: for the genes of category fragment, the calls made against the whole PAO1 gene are compared with
# the calls made against the Panaroo fragment, in the genomes that carry the Panaroo feature and in those that do not.
#
# Inputs (under 00_data/):
#   Mutation_Calling/references/unit_plan.csv, Mutation_Calling/target_genes.csv,
#     Mutation_Calling/recalled_units.csv (optional)
#   Mutation_Calling/calling_output/{batch01,initial_panel}/results/final_outputs/<unit>/<unit>_funct_no_funct_alt.csv
#                                       (written by the external calling pipeline)
#   Mutation_Calling/references/gene_refs/ and Mutation_Calling/calling_output/initial_panel/gene_refs/
#                                       reference nucleotide FASTAs (start codon of each reference)
#   Model_Input/Clade{A,B}/testTrainMetadata.csv
#                                       columns Genome, Clade, Niche, Genomovar_Cluster
#   Model_Input/full_labelled.parquet, full_labelled_ids.csv
#                                       presence/absence matrix of all labelled genomes (columns = features)
# Outputs (under 00_data/Mutation_Calling/):
#   per_gene_mutation_status.csv.gz     one row per unit and genome, original and corrected call columns
#   fragment_vs_wholegene.csv           per fragment gene: share of genomes by call class under each reference,
#                                       carriers and non-carriers of the fragment
#   unit_sources.csv                    which calling output each unit was read from
# Environment variable: ENV_ATTRIBUTION_DATA = directory that contains 00_data/.
# Requires: pandas, numpy, pyarrow; imports final_classifier_compare (NICHE_MAP) from
#   06_processModelOutputs/finalClassifier/.
# Run from the repository root:
#   python 09_mutationCalling/05_rejoin_and_compare.py
# ============================================================================

# ============================================================================
# Import Libraries
# ============================================================================

import sys
import os
import csv
import pandas as pd
import numpy as np
import pyarrow.parquet as pq
from pathlib import Path

# ============================================================================
# Set Paths
# ============================================================================

DATA_ROOT = Path(os.environ.get("ENV_ATTRIBUTION_DATA", ".")) / "00_data"
MC = DATA_ROOT / "Mutation_Calling"
REFS = MC / "references"
CALL = MC / "calling_output"
INIT = CALL / "initial_panel"

sys.path.insert(0, "06_processModelOutputs/finalClassifier")
import final_classifier_compare as fc

# Output folders of the two calling runs (batch01 and the initial panel); batch01 is searched first.
BATCH_DIR = f"{CALL}/batch01/results/final_outputs"
PANEL_DIR = f"{INIT}/results/final_outputs"

# ============================================================================
# Find the Call Table of Every Reference Unit
# ============================================================================

plan = pd.read_csv(REFS / "unit_plan.csv")

def path(u):
    """Return (source label, path of the call table) for unit u, or (None, None) when no run has it."""
    for src, d in (("batch01 calling", BATCH_DIR), ("initial panel calling", PANEL_DIR)):
        p = f"{d}/{u}/{u}_funct_no_funct_alt.csv"
        if os.path.exists(p):
            return src, p
    return None, None

src = {u: path(u) for u in plan.unit}

# Commonest-allele re-call: recalled_units.csv (unit, path) lists the merged call tables of the re-called units
RECALLED = (
    dict(pd.read_csv(MC / "recalled_units.csv")[["unit", "path"]].values)
    if os.path.exists(MC / "recalled_units.csv")
    else {}
)

for _u, _p in RECALLED.items():
    if _u in src:
        src[_u] = ("commonest-allele re-call", _p)

miss = [u for u, (s, _) in src.items() if s is None]
assert not miss, f"missing outputs: {miss}"

# Record which calling output each unit was read from
pd.DataFrame(
    [dict(unit=u, type=t, source=src[u][0]) for u, t in zip(plan.unit, plan.type)]
).to_csv(MC / "unit_sources.csv", index=False)

print(
    "units:", len(plan),
    "| from batch01 calling:", sum(s == "batch01 calling" for s, _ in src.values()),
    "| from the initial panel calling:", sum(s == "initial panel calling" for s, _ in src.values())
)

# ============================================================================
# Genome Metadata: Nine-Class Environment (Niche9), Clade and Genomovar Cluster
# ============================================================================

meta = pd.concat([
    pd.read_csv(DATA_ROOT / "Model_Input" / "CladeA" / "testTrainMetadata.csv"),
    pd.read_csv(DATA_ROOT / "Model_Input" / "CladeB" / "testTrainMetadata.csv")
])

# genome names in the call tables use "_" instead of "."
meta["Genome"] = meta.Genome.str.replace(".", "_", regex=False)
meta["Niche9"] = meta.Niche.map(fc.NICHE_MAP)
meta = meta[meta.Niche9.notna()].set_index("Genome")

print("genomes with a nine-class environment label:", len(meta))

# ============================================================================
# Read All Call Tables and Attach the Metadata (One Row per Unit and Genome)
# ============================================================================

rows = []

for u, t in zip(plan.unit, plan.type):
    d = pd.read_csv(src[u][1])
    d = d[d.Genome.isin(meta.index)].copy()
    assert d.Genome.is_unique, f"{u}: duplicate genomes"

    d["unit"] = u
    d["unit_type"] = t
    d["Niche"] = meta.loc[d.Genome, "Niche9"].values
    d["Clade"] = meta.loc[d.Genome, "Clade"].values
    d["Genomovar_Cluster"] = meta.loc[d.Genome, "Genomovar_Cluster"].values

    rows.append(d[["unit", "unit_type", "Genome", "Niche", "Clade", "Genomovar_Cluster", "Mutation", "Mut_Status", "Mut_Type"]])

all_ = pd.concat(rows)

# ============================================================================
# Start-Residue Correction
# ============================================================================

# Start-residue artefact (see the header): the reference protein writes an alternative start codon
# (GTG, TTG, CTG, ATT/ATC/ATA) as M, the pipeline translates the genomes' own nucleotides with the standard table
# (V, L, L, I), so a genome that keeps the reference start codon gets an "M1V"-type call
# although it is wild type. Corrected columns drop that token (the originals are kept); a row whose only change was
# that token becomes WT / Functional.
ALT = {"GTG": "V", "TTG": "L", "CTG": "L", "ATT": "I", "ATC": "I", "ATA": "I"}

def ref_start(u):
    """First three bases (start codon) of the reference nucleotide sequence of unit u, or None if no reference file is found."""
    for d in (
        f"{REFS}/gene_refs/Accessory_nucleotide",
        f"{REFS}/gene_refs/PAO1_nucleotide",
        f"{INIT}/gene_refs/Accessory_nucleotide",
        f"{INIT}/gene_refs/PAO1_nucleotide"
    ):
        f = f"{d}/{u}_nucl.fna"
        if os.path.exists(f):
            return "".join(l.strip() for l in open(f) if not l.startswith(">"))[:3].upper()

# tok[unit] = the spurious start-residue change to remove (e.g. "M1V"), or None when the reference starts with ATG.
tok = {u: (f"M1{ALT[ref_start(u)]}" if ref_start(u) in ALT else None) for u in plan.unit}

def fix(r):
    """Return (Mutation, Mut_Status, Mut_Type) without the start-residue token; a row that had only that token becomes WT / Functional."""
    t = tok[r.unit]
    m = r.Mutation
    if t is None or not isinstance(m, str) or t not in [x.strip() for x in m.split(",")]:
        return pd.Series([m, r.Mut_Status, r.Mut_Type])
    rest = [x.strip() for x in m.split(",") if x.strip() != t]
    if rest:
        return pd.Series([", ".join(rest), r.Mut_Status, r.Mut_Type])
    return pd.Series(["WT", "Functional", "WT"])

# mask: rows that carry the token (used only for the printed counts)
mask = all_.apply(
    lambda r: tok[r.unit] is not None and isinstance(r.Mutation, str) and tok[r.unit] in [x.strip() for x in r.Mutation.split(",")],
    axis=1
)

all_[["Mutation_corrected", "Mut_Status_corrected", "Mut_Type_corrected"]] = all_.apply(fix, axis=1)

print(
    f"start-residue correction: {int(mask.sum())} of {len(all_)} rows carry the artefact token "
    f"({int((all_.Mut_Status.fillna('NA') != all_.Mut_Status_corrected.fillna('NA')).sum())} change status: Alternative function -> Functional); "
    f"units affected: {all_[mask].unit.nunique()} of {all_.unit.nunique()}"
)

# ============================================================================
# Write Per-Gene Mutation Status
# ============================================================================

all_.to_csv(MC / "per_gene_mutation_status.csv.gz", index=False)

print(
    "rows:", len(all_),
    "| genomes per unit:", all_.groupby("unit").size().min(), "-", all_.groupby("unit").size().max(),
    "| Mut_Status:", all_.Mut_Status.value_counts(dropna=False).to_dict()
)

# ============================================================================
# Fragment vs Whole Gene
# ============================================================================

# Genes of category "fragment" (01_target_genes.py): the Panaroo gene is only part of the PAO1 gene.
t = pd.read_csv(MC / "target_genes.csv").drop_duplicates("gene")
fr = t[t.category == "fragment"]

# ---- Presence/absence of each fragment gene per genome ----
# Used to split genomes into carriers and non-carriers of the Panaroo feature.
ids = pd.read_csv(DATA_ROOT / "Model_Input" / "full_labelled_ids.csv").strain_id.astype(str).str.strip().tolist()
pos = {g: i for i, g in enumerate(ids)}
cols = list(fr.gene)
pres = pq.read_table(DATA_ROOT / "Model_Input" / "full_labelled.parquet", columns=cols)
P = pd.DataFrame({g: pres.column(g).to_numpy() for g in cols}, index=ids)

# ---- Call classes ----
def cls(s, ty):  # used on the corrected status
    """Collapse a status and type into one call class; deletions and missing genes are grouped as 'deletion/missing'."""
    if s == "Functional":
        return "Functional"
    if s == "Alternative function":
        return "Alternative function"
    if s == "No function":
        return "No function: " + ("deletion/missing" if ("Deletion" in str(ty) or "Missing" in str(ty)) else str(ty))
    return str(s)

# ---- Share of genomes in each call class, per fragment gene, reference and genome group ----
out = []

for r in fr.itertuples():
    carr = P.index[(P[r.gene] == 1)]
    carr = [g for g in carr if g in meta.index]
    non = [g for g in meta.index if g not in set(carr)]

    # For each reference (whole PAO1 gene or Panaroo fragment) and each genome group, report the percentage of genomes in each call class.
    for lab, unit in (("whole PAO1 gene (" + r.pao1_locus + ")", r.pao1_locus), ("Panaroo fragment (" + r.gene + ")", r.gene)):
        d = all_[all_.unit == unit].set_index("Genome")

        for who, gs in (("carriers of the fragment", carr), ("non-carriers", non)):
            x = d.loc[[g for g in gs if g in d.index]]
            n = len(x)
            if n == 0:
                continue

            c = pd.Series([cls(s, ty) for s, ty in zip(x.Mut_Status_corrected, x.Mut_Type_corrected)]).value_counts(normalize=True) * 100

            out.append(dict(
                label=r.label,
                gene=r.gene,
                locus=r.pao1_locus,
                share_of_pao1_covered=r.share_of_pao1_covered,
                reference=lab,
                group=who,
                n=n,
                functional=round(c.get("Functional", 0), 1),
                alternative=round(c.get("Alternative function", 0), 1),
                no_function_deletion=round(sum(v for k, v in c.items() if k.startswith("No function: deletion")), 1),
                no_function_other=round(sum(v for k, v in c.items() if k.startswith("No function") and "deletion" not in k), 1),
                other_na=round(sum(v for k, v in c.items() if not k.startswith(("Functional", "Alternative", "No function"))), 1)
            ))

# ============================================================================
# Write Fragment Comparison
# ============================================================================

o = pd.DataFrame(out)
o.to_csv(MC / "fragment_vs_wholegene.csv", index=False)

pd.set_option("display.width", 250)
print(o[o.group == "carriers of the fragment"].drop(columns=["gene", "group"]).to_string(index=False))
