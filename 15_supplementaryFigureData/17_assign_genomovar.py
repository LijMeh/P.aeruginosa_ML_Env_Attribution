#!/usr/bin/env python3
# ============================================================================
# Place the experimental strains in the genomovars of the dataset from fastANI output
# ============================================================================
# Places the 47 analysed experimental strains in the genomovars of the dataset from the fastANI output of
# 16_run_fastani_representatives.sh.
# Rule of the genomovar definition (03_pangenomics/00_clusterANI.py, 06_assignGenomovar.sh): genomes are linked when
# fastANI ANI >= 99.5% (any row, so either direction) and a genomovar is a connected component. Here each strain is
# compared with the representative of every genomovar, so: assigned = the genomovar(s) whose representative has
# ANI >= 99.5% in at least one direction.
#
# Inputs (under 00_data/Phenotypes/ani_placement/):
#   fastani_out/{strains_vs_reps,reps_vs_strains}.txt
#   lists/strain_map.csv
#   lists/representatives.csv
# Outputs (under 00_data/Phenotypes/ani_placement/results/):
#   ani_matrix_long.csv      every strain x representative: ANI each direction, maximum, fragments
#   placement.csv            one row per strain: best genomovar and ANI, clade, assignment status, next best genomovars
#   placement_summary.txt
# Run from the repository root:
#   ENV_ATTRIBUTION_DATA=<directory containing 00_data> python 15_supplementaryFigureData/17_assign_genomovar.py
# ============================================================================

# ============================================================================
# Import Libraries
# ============================================================================
import os
import pandas as pd
import numpy as np
from pathlib import Path

# ============================================================================
# Set Paths
# ============================================================================
DATA_ROOT = Path(os.environ.get("ENV_ATTRIBUTION_DATA", ".")) / "00_data"
A = str(DATA_ROOT / "Phenotypes" / "ani_placement") + "/"
O = A + "results/"
os.makedirs(O, exist_ok=True)

base = lambda p: os.path.splitext(os.path.basename(p))[0]   # file name without directory and extension
cols = ["query", "ref", "ANI", "matches", "total"]          # fastANI columns: ANI in %, matching and total fragments

# ============================================================================
# Read the fastANI Output
# ============================================================================

# ---- Read the two fastANI directions and map file names to strain names ----
f = pd.read_csv(A + "fastani_out/strains_vs_reps.txt", sep="\t", header=None, names=cols)   # strain = query, representative = reference
r = pd.read_csv(A + "fastani_out/reps_vs_strains.txt", sep="\t", header=None, names=cols)   # representative = query, strain = reference
pm = pd.read_csv(A + "lists/strain_map.csv")
pm["fkey"] = pm.file.map(base)
k2s = dict(zip(pm.fkey, pm.strain))   # file key -> strain name

f["strain"] = f["query"].map(base).map(k2s)
f["rep"] = f["ref"].map(base)
r["strain"] = r["ref"].map(base).map(k2s)
r["rep"] = r["query"].map(base)
assert f.strain.notna().all() and r.strain.notna().all()

# ============================================================================
# Strain x Representative Table
# ============================================================================

# ---- One row per strain x representative with ANI in both directions ----
# ANI_max (the larger of the two directions) is what the genomovar rule is applied to.
L = f[["strain", "rep", "ANI", "matches", "total"]].rename(
    columns={"ANI": "ANI_strain_to_rep", "matches": "frag_matches_fwd", "total": "frag_total_fwd"}
).merge(
    r[["strain", "rep", "ANI", "matches", "total"]].rename(
        columns={"ANI": "ANI_rep_to_strain", "matches": "frag_matches_rev", "total": "frag_total_rev"}
    ),
    on=["strain", "rep"],
    how="outer",
)
L["ANI_max"] = L[["ANI_strain_to_rep", "ANI_rep_to_strain"]].max(axis=1)

# Attach the genomovar, clade and size of each representative; every strain must have been compared with every representative
reps = pd.read_csv(A + "lists/representatives.csv")
L = L.merge(
    reps[["Genomovar_Cluster", "Genome_ID", "Clade", "genomovar_size"]].rename(columns={"Genome_ID": "rep"}),
    on="rep",
    how="left",
)
assert L.Genomovar_Cluster.notna().all() and len(L) == 47 * 506
L.sort_values(["strain", "ANI_max"], ascending=[True, False]).round(4).to_csv(O + "ani_matrix_long.csv", index=False)

# ============================================================================
# Assign Each Strain
# ============================================================================

# ---- Assign each strain: representatives at ANI >= THR (hits) decide the status ----
THR = 99.5   # ANI threshold of the genomovar definition (percent)
rows = []
for s, g in L.groupby("strain"):
    g = g.sort_values("ANI_max", ascending=False).reset_index(drop=True)
    hit = g[g.ANI_max >= THR]
    status = (
        "assigned" if len(hit) == 1
        else ("no representative >= 99.5 (follow-up needed)" if len(hit) == 0
              else f"links {len(hit)} genomovars (would merge them)")
    )
    b = g.iloc[0]   # best-matching representative
    rows.append(dict(
        strain=s,
        source=pm.set_index("strain").source[s],
        best_genomovar=b.Genomovar_Cluster,
        best_rep=b.rep,
        best_ANI=b.ANI_max,
        clade=b.Clade,
        genomovar_size=b.genomovar_size,
        status=status,
        n_genomovars_ge_99_5=len(hit),
        second_genomovar=g.iloc[1].Genomovar_Cluster,
        second_ANI=g.iloc[1].ANI_max,
        third_genomovar=g.iloc[2].Genomovar_Cluster,
        third_ANI=g.iloc[2].ANI_max,
        # fraction of fragments matched in the strain-to-representative direction (capped at 1)
        frag_share_best=min(b.frag_matches_fwd / b.frag_total_fwd, 1) if b.frag_total_fwd else np.nan,
    ))
P = pd.DataFrame(rows).sort_values("best_ANI", ascending=False)
P.round(4).to_csv(O + "placement.csv", index=False)

# ============================================================================
# Write Summary
# ============================================================================

# ---- Summary text and console output ----
n = len(P)
s = [
    f"47 experimental strains vs 506 genomovar representatives (fastANI 1.34, both directions; genomovar rule: ANI >= {THR}% to a representative).",
    f"Assigned to exactly one genomovar: {int((P.status=='assigned').sum())}; no representative >= {THR}%: {int(P.status.str.startswith('no').sum())}; link several: {int(P.status.str.startswith('links').sum())}.",
    "Clade of best genomovar: " + str(P.clade.value_counts().to_dict()),
    f"Best ANI: median {P.best_ANI.median():.3f}, min {P.best_ANI.min():.3f}, max {P.best_ANI.max():.3f}",
    f"Distinct best genomovars: {P.best_genomovar.nunique()} (of 506); genomovar sizes of the best matches (median): {P.genomovar_size.median():.0f}",
]
open(O + "placement_summary.txt", "w").write("\n".join(s) + "\n")
print("\n".join(s))
print(P[["strain", "source", "best_genomovar", "clade", "best_ANI", "status", "second_genomovar", "second_ANI"]].round(3).to_string(index=False))
