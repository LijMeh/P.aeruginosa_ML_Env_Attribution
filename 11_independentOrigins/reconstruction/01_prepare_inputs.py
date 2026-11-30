#!/usr/bin/env python3
# ============================================================================
# Inputs for the ancestral-state reconstruction (PastML) of the final gene sets, for Clade A and Clade B
# ============================================================================
# Per clade it writes, under 00_data/Independent_Origins/Clade<X>/inputs/:
# - tip_metadata_<X>.csv: environment (Niche, nine classes), Genomovar_Cluster, Clone_Cluster and Submitter of each
#   labelled tip of the tree (tips from tips_<X>.txt of 00_export_trees.R).
# - character_states_pa_<X>.csv: presence/absence (pa) of each final Panaroo gene that has mutation calls;
#   character_states_lof_<X>.csv: loss of function (lof) of each mutation unit (Mut_Status 'No function' including
#   full/potential deletions; start-residue change corrected; contig split counted as not loss of function; no call =
#   missing). Constant characters are dropped (listed in dropped_constant_{pa,lof}_<X>.txt). Only genes/units with
#   mutation calls are included (first mutation-calling run plus the staged batches).
# - directions_pa_<X>.csv, directions_lof_<X>.csv: per gene (or unit) x environment with importance >= 0.001
#   (mean |SHAP|) and nonzero Net Predictive Value, the 'adaptive' state:
#   presence-expected: pa 1; absence-expected: pa 0; lof: 1 if absence is expected, else 0; units with several gene
#   groups take the strongest group per environment.
#
# Inputs (under 00_data/):
#   Mutation_Calling/calling_output/initial_panel/results/final_outputs/<unit>/<unit>_funct_no_funct_alt.csv and
#     Mutation_Calling/calling_output/batch*/results/final_outputs/<unit>/...
#                                       per-unit mutation calls; produced by the mutation-calling pipeline of
#                                       09_mutationCalling
#   Mutation_Calling/recalled_units.csv
#                                       columns unit, path: units re-called against the commonest allele of a clade;
#                                       path to the merged calls; optional
#   Mutation_Calling/references/gene_refs/ and Mutation_Calling/calling_output/initial_panel/gene_refs/
#     {Accessory_nucleotide,PAO1_nucleotide}/<unit>_nucl.fna
#                                       reference start codons
#   Model_Input/full_labelled.parquet, Model_Input/full_labelled_ids.csv
#                                       joint presence/absence matrix and genome ids;
#                                       04_modelInputPrep/13_cacheFullFeatureMatrix.py
#   Model_Input/comprehensive_split_metadata.csv
#                                       Genome_ID, Assembly Submitter, Clone_Cluster, Genomovar_Cluster, Niche
#   Reference_Genes/Clade<X>/gene_names.csv
#                                       gene, locus_tag, ref_used; 08_referenceGeneNames
#   Final_Genes/Clade<X>/shap_genes_annotated.csv
#                                       gene, Env, mean_abs_shap, Net_Predictive_Value
# Outputs: the files listed above, under 00_data/Independent_Origins/Clade<X>/inputs/.
# The environment class names come from NICHE_MAP in 06_processModelOutputs/finalClassifier/final_classifier_compare.py.
# Environment variable: ENV_ATTRIBUTION_DATA. Requires: numpy, pandas, pyarrow.
# Run from the repository root (run 00_export_trees.R first):
#   python 11_independentOrigins/reconstruction/01_prepare_inputs.py
# ============================================================================

# ============================================================================
# Import Libraries
# ============================================================================

import os
import sys
import numpy as np
import pandas as pd
import pyarrow.parquet as pq
from pathlib import Path

sys.path.insert(0, "06_processModelOutputs/finalClassifier")
import final_classifier_compare as fc

# ============================================================================
# Paths and Settings
# ============================================================================

DATA_ROOT = Path(os.environ.get("ENV_ATTRIBUTION_DATA", ".")) / "00_data"
MUT = DATA_ROOT / "Mutation_Calling"
RUN1 = str(MUT / "calling_output" / "initial_panel")
PROJ = str(MUT / "calling_output")
REFS = str(MUT / "references")
Q = str(DATA_ROOT / "Model_Input") + "/"
TH = 0.001     # minimum mean |SHAP| for a gene x environment row to receive an adaptive state

# ============================================================================
# Locate the Call Table of Every Unit
# ============================================================================

# Initial panel first, then the batches.
paths = {u: f"{RUN1}/results/final_outputs/{u}/{u}_funct_no_funct_alt.csv" for u in os.listdir(f"{RUN1}/results/final_outputs")}
for b in sorted(d for d in os.listdir(PROJ) if d.startswith("batch") and os.path.isdir(f"{PROJ}/{d}/results/final_outputs")):
    for u in os.listdir(f"{PROJ}/{b}/results/final_outputs"):
        p = f"{PROJ}/{b}/results/final_outputs/{u}/{u}_funct_no_funct_alt.csv"
        if u not in paths and os.path.exists(p):
            paths[u] = p

# Commonest-allele re-call: use the merged calls for the re-called units
if os.path.exists(MUT / "recalled_units.csv"):
    paths.update(dict(pd.read_csv(MUT / "recalled_units.csv")[["unit", "path"]].values))

# ============================================================================
# Start-Residue Correction
# ============================================================================

# Alternative start codons are translated as V/L/I but written as M in the reference protein.
ALT = {"GTG": "V", "TTG": "L", "CTG": "L", "ATT": "I", "ATC": "I", "ATA": "I"}

def ref_start(u):
    """First three bases (start codon) of the reference nucleotide sequence of unit u, or None if no reference file is found."""
    for d in (
        f"{REFS}/gene_refs/Accessory_nucleotide",
        f"{REFS}/gene_refs/PAO1_nucleotide",
        f"{RUN1}/gene_refs/Accessory_nucleotide",
        f"{RUN1}/gene_refs/PAO1_nucleotide",
    ):
        f = f"{d}/{u}_nucl.fna"
        if os.path.exists(f):
            return "".join(l.strip() for l in open(f) if not l.startswith(">"))[:3].upper()

def lof_states(u, genomes):  # same corrections as 09_mutationCalling/09_observed_support.py
    """Loss-of-function state of unit u for each genome in `genomes`: 1.0 = 'No function', 0.0 = any other status, NaN = no call."""
    d = pd.read_csv(paths[u]).drop_duplicates("Genome").set_index("Genome").reindex(genomes)
    m = d.Mutation.astype(object)
    st = d.Mut_Status.astype(object)

    # tok = the spurious start-residue change (e.g. "M1V") removed from the mutation lists;
    # toks = mutation entries per genome (None = no call).
    tok = f"M1{ALT[ref_start(u)]}" if ref_start(u) in ALT else None
    toks = [[x.strip() for x in str(v).split(",")] if isinstance(v, str) else None for v in m]
    if tok:
        new = []
        for t in toks:
            if t is not None and tok in t:
                t = [x for x in t if x != tok] or ["WT"]
            new.append(t)
        toks = new

    # A genome whose only change was the start-residue change is wild type; a contig split is counted as not loss of function.
    status = np.array(
        [("Functional" if (t == ["WT"] and isinstance(s, str) and s == "Alternative function") else s) for t, s in zip(toks, st)],
        dtype=object,
    )
    split = np.array([t == ["Contig split"] for t in toks])
    status[split] = "Alternative function"
    return np.array([np.nan if not isinstance(s, str) else float(s == "No function") for s in status])

# ============================================================================
# Genome Ids and Metadata
# ============================================================================

# full: genome ids in the row order of the presence/absence matrix; pos maps a genome id to its row.
full = pd.read_csv(Q + "full_labelled_ids.csv").strain_id.astype(str).str.strip().tolist()
pos = {g: i for i, g in enumerate(full)}
cm = pd.read_csv(
    DATA_ROOT / "Model_Input" / "comprehensive_split_metadata.csv",
    usecols=["Genome_ID", "Assembly Submitter", "Clone_Cluster", "Genomovar_Cluster", "Niche"],
    low_memory=False,
)
cm["Genome"] = cm.Genome_ID.astype(str).str.replace(".", "_", regex=False)       # genome names in the call tables use "_" instead of "."
cm = cm.set_index("Genome")

# ============================================================================
# Per Clade: Tip Metadata, Character States and Adaptive Directions
# ============================================================================

for c in "AB":
    O = DATA_ROOT / "Independent_Origins" / f"Clade{c}" / "inputs"

    # ---- Tip metadata ----
    # Labelled genomes = tree tips that have metadata and a niche in the nine-class map.
    tree_tips = [l.strip() for l in open(O / f"tips_{c}.txt")]
    genomes = [g for g in tree_tips if g in cm.index and fc.NICHE_MAP.get(cm.loc[g, "Niche"])]
    print(f"Clade {c}: {len(tree_tips)} tree tips, {len(genomes)} labelled genomes")
    tm = cm.loc[genomes, ["Niche", "Genomovar_Cluster", "Clone_Cluster", "Assembly Submitter"]].copy()
    tm["Niche"] = tm.Niche.map(fc.NICHE_MAP)
    tm.index.name = "id"
    tm.rename(columns={"Assembly Submitter": "Submitter"}).to_csv(O / f"tip_metadata_{c}.csv")

    # ---- Genes and units ----
    # Gene -> mutation-calling unit: the PAO1 locus tag when the gene was assigned to PAO1, otherwise the gene id;
    # only genes/units with calls are kept.
    n = pd.read_csv(DATA_ROOT / "Reference_Genes" / f"Clade{c}" / "gene_names.csv")
    n["unit"] = np.where((n.ref_used == "PAO1") & n.locus_tag.notna(), n.locus_tag, n.gene)
    n.loc[~n.unit.isin(paths) & n.gene.isin(paths), "unit"] = n.gene
    n = n[n.unit.isin(paths)].copy()
    genes = list(n.gene)
    units = list(dict.fromkeys(n.unit))
    print(f"  genes with calls {len(genes)}; units {len(units)}")

    # ---- Presence/absence characters ----
    # Genomes x genes (0/1), constant columns dropped.
    cols = pq.read_table(Q + "full_labelled.parquet", columns=genes)
    X = np.column_stack([cols.column(g).to_numpy() for g in genes]).astype(float)[[pos[g] for g in genomes]]
    pa = pd.DataFrame(X, index=genomes, columns=genes)
    const = [g for g in genes if pa[g].nunique() < 2]
    pa = pa.drop(columns=const)
    open(O / f"dropped_constant_pa_{c}.txt", "w").write("\n".join(const))
    pa.index.name = "id"
    pa.to_csv(O / f"character_states_pa_{c}.csv")

    # ---- Loss-of-function characters ----
    # Genomes x units (1 = loss of function, NaN = no call), constant columns dropped.
    L = pd.DataFrame({u: lof_states(u, genomes) for u in units}, index=genomes)
    constl = [u for u in units if L[u].dropna().nunique() < 2]
    L = L.drop(columns=constl)
    open(O / f"dropped_constant_lof_{c}.txt", "w").write("\n".join(constl))
    L.index.name = "id"
    L.to_csv(O / f"character_states_lof_{c}.csv")
    print(f"  pa characters {pa.shape[1]} (dropped constant {len(const)}); lof characters {L.shape[1]} (dropped constant {len(constl)}); lof missing share {L.isna().mean().mean():.3f}")

    # ---- Adaptive direction per gene x environment ----
    # Importance >= TH and a nonzero net predictive value (npv).
    # pa: presence is adaptive when npv > 0. lof: loss of function is adaptive when npv < 0 (absence expected);
    # for a unit with several genes the strongest gene per environment is used.
    s = pd.read_csv(
        DATA_ROOT / "Final_Genes" / f"Clade{c}" / "shap_genes_annotated.csv",
        usecols=["gene", "Env", "mean_abs_shap", "Net_Predictive_Value"],
    ).rename(columns={"mean_abs_shap": "importance", "Net_Predictive_Value": "npv"})
    s = s[(s.importance >= TH) & (s.npv != 0) & s.gene.isin(genes)].merge(n[["gene", "unit"]], on="gene")
    s["adaptive_pa"] = (s.npv > 0).astype(int)
    s[["gene", "unit", "Env", "importance", "npv", "adaptive_pa"]][s.gene.isin(pa.columns)].to_csv(O / f"directions_pa_{c}.csv", index=False)
    u = s.sort_values("importance", ascending=False).drop_duplicates(["unit", "Env"])
    u["adaptive_lof"] = (u.npv < 0).astype(int)
    u[u.unit.isin(L.columns)][["unit", "gene", "Env", "importance", "npv", "adaptive_lof"]].to_csv(O / f"directions_lof_{c}.csv", index=False)
    print(f"  direction rows: pa {int(s.gene.isin(pa.columns).sum())}, lof {int(u.unit.isin(L.columns).sum())}")
