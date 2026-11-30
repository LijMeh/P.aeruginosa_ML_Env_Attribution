#!/usr/bin/env python3
# ============================================================================
# Merge the commonest-allele re-calls into the call tables
# ============================================================================
# Run after the external calling pipeline has been run on the references built by 03_build_recall_references.py
# (references/recall_A and references/recall_B).
#
# For every unit re-called in a clade, take the first-run calls and replace the genomes of that clade by the clade's
# re-call (reference = the clade's own commonest allele); a unit re-called in both clades gets both replacements.
# Genomes of other clades keep their first-run calls. Each merged table must have N = 11,617 rows without duplicate
# genomes, and each clade's re-call must cover at least 99% of the clade's genomes; otherwise the unit is reported and
# keeps its first-run calls.
#
# Inputs (under $ENV_ATTRIBUTION_DATA/00_data/...):
#   Mutation_Calling/recall_references_clade_{a,b}.csv
#                  from 03_build_recall_references.py; a clade without a file has no re-calls
#   Mutation_Calling/calling_output/{initial_panel,batch0*}/results/final_outputs/<unit>/<unit>_funct_no_funct_alt.csv
#                  first run
#   Mutation_Calling/calling_output/recall_{A,B}/results/final_outputs/<unit>_recall{A,B}/<unit>_recall{A,B}_funct_no_funct_alt.csv
#                  re-call
#   Model_Input/comprehensive_split_metadata.csv   columns Genome_ID, Clade
# Outputs (under 00_data/Mutation_Calling/):
#   calling_output/merged_recalls/<unit>_merged_funct_no_funct_alt.csv
#   recalled_units.csv      columns unit, path: the merged table of every re-called unit; read by
#                           05_rejoin_and_compare.py, 09_observed_support.py and 11_independentOrigins
#   recall_comparison.csv   per unit and clade, before and after the re-call; a summary is printed
# Environment variables: ENV_ATTRIBUTION_DATA = directory that contains 00_data/;
#   N_GENOMES = number of genomes in each call table (default 11617).
# Requires: pandas.
# Run from the repository root:
#   python 09_mutationCalling/04_merge_recalls.py
# ============================================================================

# ============================================================================
# Import Libraries
# ============================================================================
import glob
import os
import re
import pandas as pd
from pathlib import Path

# ============================================================================
# Set Paths
# ============================================================================
DATA_ROOT = Path(os.environ.get("ENV_ATTRIBUTION_DATA", ".")) / "00_data"
MC = DATA_ROOT / "Mutation_Calling"
P = str(MC / "calling_output")
OUT = P + "/merged_recalls"
os.makedirs(OUT, exist_ok=True)
N = int(os.environ.get("N_GENOMES", 11617))
RES = str(MC) + "/"

# ============================================================================
# Genomes of Each Clade and Units Re-called per Clade
# ============================================================================
cm = pd.read_csv(DATA_ROOT / "Model_Input" / "comprehensive_split_metadata.csv", usecols=["Genome_ID", "Clade"], low_memory=False)
cm["Genome"] = cm.Genome_ID.astype(str).str.replace(".", "_", regex=False)
G = {c: set(cm[cm.Clade == f"Clade{c}"].Genome) for c in "AB"}

# units with a commonest-allele reference in each clade (empty when the clade has no file)
refs = {
    c: (
        set(pd.read_csv(RES + f"recall_references_clade_{c.lower()}.csv").unit)
        if os.path.exists(RES + f"recall_references_clade_{c.lower()}.csv")
        else set()
    )
    for c in "AB"
}


# ============================================================================
# Helper Functions
# ============================================================================
# base_path: first-run call table of a unit (initial panel or a batch run).
def base_path(u):
    g = (
        glob.glob(f"{P}/initial_panel/results/final_outputs/{u}/{u}_funct_no_funct_alt.csv")
        + glob.glob(f"{P}/batch0*/results/final_outputs/{u}/{u}_funct_no_funct_alt.csv")
    )
    return g[0]


# clean: drop start-residue calls (M1V, M1L, M1I) from a mutation string; "WT" when nothing is left.
def clean(s):
    t = [x.strip() for x in str(s).split(",")]
    t = [x for x in t if not re.fullmatch(r"M1[VLI]", x)]
    return ", ".join(t) if t else "WT"


# stats: summary of the call table of one clade (shares of each call class and of the commonest allele).
def stats(d):
    d = d.copy()
    d["Mut_Status"] = d.Mut_Status.fillna("no status")
    m = d.Mutation.map(clean)
    vc = m.value_counts()
    n = len(d)
    return dict(
        genomes=n,
        functional_pct=round(100 * (d.Mut_Status == "Functional").mean(), 1),
        any_mutation_pct=round(100 * (d.Mut_Status != "Functional").mean(), 1),
        no_function_pct=round(100 * (d.Mut_Status == "No function").mean(), 1),
        WT_pct=round(100 * (m == "WT").mean(), 1),
        top_allele_pct=round(100 * vc.iloc[0] / n, 1),
        top_is_WT=vc.index[0] == "WT",
    )


# ============================================================================
# Merge the Re-calls into the First-run Tables
# ============================================================================
newmap, rows, bad = {}, [], []
for u in sorted(refs["A"] | refs["B"]):
    base = pd.read_csv(base_path(u))
    merged = base.copy()
    ok = True
    parts = []
    unit_rows = []

    # ---- Replace the genomes of each re-called clade by the clade's re-call ----
    for c in "AB":
        if u not in refs[c]:
            continue
        f = f"{P}/recall_{c}/results/final_outputs/{u}_recall{c}/{u}_recall{c}_funct_no_funct_alt.csv"
        if not os.path.exists(f):
            bad.append((u, c, "missing output"))
            ok = False
            break
        new = pd.read_csv(f)
        new = new[new.Genome.isin(G[c])]
        if len(new) < 0.99 * len(G[c]):
            bad.append((u, c, f"rows {len(new)} of {len(G[c])}"))
            ok = False
            break
        merged = pd.concat([merged[~merged.Genome.isin(G[c])], new])
        parts.append(c)
        unit_rows.append(
            dict(
                unit=u,
                clade=f"Clade{c}",
                **{f"{k}_before": v for k, v in stats(base[base.Genome.isin(G[c])]).items()},
                **{f"{k}_after": v for k, v in stats(new).items()},
            )
        )
    if not ok:
        continue

    # ---- Check the merged table and write it ----
    if len(merged) != N or merged.Genome.duplicated().any():
        bad.append((u, "".join(parts), f"merged rows {len(merged)}, duplicates {int(merged.Genome.duplicated().sum())}"))
        continue
    merged.to_csv(f"{OUT}/{u}_merged_funct_no_funct_alt.csv", index=False)
    newmap[u] = f"{OUT}/{u}_merged_funct_no_funct_alt.csv"
    rows += unit_rows

# ============================================================================
# Write Outputs and Print a Summary
# ============================================================================
pd.DataFrame([dict(unit=u, path=p) for u, p in sorted(newmap.items())], columns=["unit", "path"]).to_csv(RES + "recalled_units.csv", index=False)
R = pd.DataFrame(rows)
R.to_csv(RES + "recall_comparison.csv", index=False)
print(f"{len(R)} unit x clade re-calls merged into {len(newmap)} units (problems: {bad})")
for c in ("CladeA", "CladeB"):
    d = R[R.clade == c] if len(R) else R
    if len(d):
        print(
            f"{c}: {len(d)} units; commonest allele now WT in {int(d.top_is_WT_after.sum())};"
            f" median WT share {d.WT_pct_before.median()} -> {d.WT_pct_after.median()};"
            f" median any-mutation {d.any_mutation_pct_before.median()} -> {d.any_mutation_pct_after.median()};"
            f" above 90% mutated {int((d.any_mutation_pct_before > 90).sum())} -> {int((d.any_mutation_pct_after > 90).sum())}"
        )
