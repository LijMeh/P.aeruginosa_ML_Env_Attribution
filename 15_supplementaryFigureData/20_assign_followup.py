#!/usr/bin/env python3
# ============================================================================
# Finish the genomovar assignment of the experimental strains with the follow-up fastANI comparison
# ============================================================================
# Finishes the genomovar assignment of the 47 analysed experimental strains (run after 19_run_followup_fastani.sh has
# written fastani_out/FOLLOWUP_DONE).
# Rule (03_pangenomics/00_clusterANI.py, 06_assignGenomovar.sh): two genomes are linked when fastANI ANI >= 99.5% in
# either direction, and a genomovar is a group of linked genomes. A strain therefore joins a genomovar when ANY member
# of it has ANI >= 99.5% with the strain.
# Step 1 (17_assign_genomovar.py): comparison with one representative per genomovar. Step 2 (this script): the strains
# without a representative at >= 99.5% are compared with all members of their three closest genomovars (and the other
# 46 strains).
#
# Inputs (under 00_data/Phenotypes/ani_placement/):
#   fastani_out/followup_{fwd,rev}.txt
#   lists/strain_map.csv
#   lists/followup_members.csv
#   results/placement.csv
# Outputs (under 00_data/Phenotypes/ani_placement/results/):
#   placement_all_strains.csv            one row per strain
#   followup_nearest_members.csv         best-matching dataset genomes for the follow-up strains
#   placement_all_strains_summary.txt
# Run from the repository root:
#   ENV_ATTRIBUTION_DATA=<directory containing 00_data> python 15_supplementaryFigureData/20_assign_followup.py
# ============================================================================

# ============================================================================
# Import Libraries
# ============================================================================
import os
import pandas as pd
from pathlib import Path

# ============================================================================
# Set Paths and Parameters
# ============================================================================
DATA_ROOT = Path(os.environ.get("ENV_ATTRIBUTION_DATA", ".")) / "00_data"
A = str(DATA_ROOT / "Phenotypes" / "ani_placement") + "/"
O = A + "results/"

THR = 99.5   # ANI threshold of the genomovar definition (percent)
base = lambda p: os.path.splitext(os.path.basename(p))[0]   # file name without directory and extension
cols = ["query", "ref", "ANI", "matches", "total"]          # fastANI columns: ANI in %, matching and total fragments

# ============================================================================
# Read the Follow-up fastANI Output
# ============================================================================

# ---- Strain name map and the two follow-up fastANI directions ----
pm = pd.read_csv(A + "lists/strain_map.csv")
pm["fkey"] = pm.file.map(base)
k2s = dict(zip(pm.fkey, pm.strain))   # file key -> strain name
strains = set(pm.strain)

f = pd.read_csv(A + "fastani_out/followup_fwd.txt", sep="\t", header=None, names=cols)   # strain = query
r = pd.read_csv(A + "fastani_out/followup_rev.txt", sep="\t", header=None, names=cols)   # strain = reference
f["strain"] = f["query"].map(base).map(k2s)
f["other"] = f["ref"].map(base)
r["strain"] = r["ref"].map(base).map(k2s)
r["other"] = r["query"].map(base)

# ---- ANI per strain x other genome: larger of the two directions ----
L = f[["strain", "other", "ANI"]].merge(
    r[["strain", "other", "ANI"]],
    on=["strain", "other"],
    how="outer",
    suffixes=("_fwd", "_rev"),
)
L["ANI"] = L[["ANI_fwd", "ANI_rev"]].max(axis=1)
L = L[L.other.map(k2s) != L.strain]   # drop a strain's comparison with itself

# ============================================================================
# Nearest Dataset Genomes
# ============================================================================

# ---- Comparisons with dataset genomes (members of the three closest genomovars) ----
# Attach genomovar, clone cluster and clade to each member; keep the five nearest members per strain.
mem = pd.read_csv(A + "lists/followup_members.csv")
mi = mem.set_index("Genome_ID")
mm = L[L.other.isin(mi.index)].copy()
mm["genomovar"] = mm.other.map(mi.Genomovar_Cluster)
mm["clone"] = mm.other.map(mi.Clone_Cluster)
mm["clade"] = mm.other.map(mi.Clade)
mm.sort_values(["strain", "ANI"], ascending=[True, False]).groupby("strain").head(5).round(4).to_csv(
    O + "followup_nearest_members.csv", index=False
)

# ============================================================================
# Final Placement of Every Strain
# ============================================================================

# ---- Final placement of every strain ----
# step 1 = already assigned by one representative (17_assign_genomovar.py); step 2 = decided here from the member-level comparison.
P = pd.read_csv(O + "placement.csv")
rows = []
for _, p in P.iterrows():
    s = p.strain
    row = dict(strain=s, source=p.source, step=1, status="", genomovar="", clade=p.clade, best_ANI=p.best_ANI,
               best_dataset_genome="", note="")
    if p.status == "assigned":
        row.update(
            status="joins one genomovar",
            genomovar=p.best_genomovar,
            best_dataset_genome=p.best_rep,
            note="representative of that genomovar has ANI >= 99.5%",
        )
    else:
        g = mm[mm.strain == s].sort_values("ANI", ascending=False)
        hit = g[g.ANI >= THR]                 # dataset genomes at ANI >= THR
        best = g.iloc[0]                      # nearest dataset genome
        gv = sorted(hit.genomovar.unique())   # genomovars containing at least one hit
        links = pm.set_index("strain")
        # other experimental strains at ANI >= THR with this strain
        strain_hits = L[(L.strain == s) & L.other.isin(set(pm.fkey)) & (L.ANI >= THR)]
        if len(gv) == 1:
            st = "joins one genomovar"
        elif len(gv) > 1:
            st = f"links {len(gv)} genomovars (the genomovar rule would merge them)"
        else:
            st = "no existing genomovar at ANI >= 99.5% (new genomovar under the genomovar rule)"
        note = f"{len(hit)} dataset genomes at ANI >= 99.5%" + (
            f"; also >= 99.5% with other experimental strains: {', '.join(sorted(k2s[x] for x in strain_hits.other))}"
            if len(strain_hits) else ""
        )
        row.update(
            step=2,
            status=st,
            genomovar=";".join(gv) if gv else "none",
            clade=best.clade if len(gv) <= 1 else ";".join(sorted(hit.clade.unique())),
            best_ANI=best.ANI,
            best_dataset_genome=best.other,
            note=note,
        )
    rows.append(row)
F = pd.DataFrame(rows).sort_values(["status", "genomovar"])
F.round(4).to_csv(O + "placement_all_strains.csv", index=False)

# ============================================================================
# Write Summary
# ============================================================================

# ---- Summary text and console output ----
s = [
    f"47 experimental strains placed with fastANI 1.34 (default parameters, both directions) under the dataset's genomovar rule (ANI >= {THR}% to any member).",
    "Status counts: " + str(F.status.value_counts().to_dict()),
    f"Distinct genomovars joined by single-genomovar strains: {F[F.status=='joins one genomovar'].genomovar.nunique()}",
    "Clade of the placement: " + str(F.clade.value_counts().to_dict()),
    f"Best ANI to a dataset genome: median {F.best_ANI.median():.3f}, minimum {F.best_ANI.min():.3f} ({F.loc[F.best_ANI.idxmin(), 'strain']})",
]
open(O + "placement_all_strains_summary.txt", "w").write("\n".join(s) + "\n")
print("\n".join(s))
print(F[["strain", "status", "genomovar", "best_ANI", "note"]].round(3).to_string(index=False))
