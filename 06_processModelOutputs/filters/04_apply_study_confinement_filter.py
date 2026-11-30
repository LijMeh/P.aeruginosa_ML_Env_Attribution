#!/usr/bin/env python3
# ============================================================================
# Study-Confinement Filter and Final Gene Set
# ============================================================================
# Study-confinement filter: removes genes whose SHAP-linked state is confined to a single study, and writes the final
# gene set.
# For every gene x environment row of the importance-thresholded gene set (mean |SHAP| >= 0.001) where at least 10
# genomes of the environment carry the SHAP-linked state (present for presence-expected genes, absent for
# absence-expected genes), the submitter holding most of those genomes is identified.
# The row is flagged (column confined) when
#   (a) contrast: at least 20 genomes of the environment come from other submitters, the prevalence of the state in them
#       is <= 10% of its prevalence in the top submitter, and a one-sided Fisher exact test gives P < 0.001; or
#   (b) fewer than 20 genomes of the environment come from other submitters and none of the genomes with the state is
#       among them;
# and only rows with mean |SHAP| >= 10% of the gene's largest row count as substantive. A gene with a flagged row is
# removed together with its CD-HIT cluster mates (genes of the gene set sharing the same aa_cluster), as in the
# study-bias filter of 03_processShapBestModel.R.
#
# Inputs ($ENV_ATTRIBUTION_DATA/00_data/):
#   Gene_Filter_Results/Clade<X>/importance_0.001/
#       shap_genes_annotated_blocked_model.csv, shap_genes_of_interest_blocked_model.csv,
#       shap_genes_avg_across_envs_blocked_model.csv, final_genes_by_env.csv
#       (03_processShapBestModel.R, 05_addGeneDataToSHAP.R, filters/02_export.R)
#   Model_Input/comprehensive_split_metadata.csv
#   Model_Input/full_labelled.parquet + full_labelled_ids.csv (Clade A) or Model_Input/CladeB/matrix.parquet + ids.csv (Clade B)
# Outputs in Final_Genes/Clade<X>/:
#   study_confinement_rows.csv, study_confinement_genes.csv (flag and removal reason),
#   shap_genes_of_interest_blocked_model.csv (final gene list), shap_genes_annotated.csv,
#   shap_genes_avg_across_envs_blocked_model.csv and final_genes_by_env.csv (the same tables as in Gene_Filter_Results
#   with the removed genes dropped).
# Requires 06_processModelOutputs/finalClassifier/final_classifier_compare.py (NICHE_MAP).
# Usage (from the repository root):
#   python 06_processModelOutputs/filters/04_apply_study_confinement_filter.py <A|B>
# ============================================================================

# ============================================================================
# Import Libraries
# ============================================================================
import sys
import os
import numpy as np
import pandas as pd
import pyarrow.parquet as pq
from scipy.stats import fisher_exact

REPO = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
sys.path.insert(0, os.path.join(REPO, "06_processModelOutputs", "finalClassifier"))
import final_classifier_compare as fc    # provides NICHE_MAP (Niche -> environment class)

# ============================================================================
# Set Paths
# ============================================================================

# ---- Paths; clade (A or B) is the first command-line argument ----
DATA_ROOT = os.path.join(os.environ.get("ENV_ATTRIBUTION_DATA", "."), "00_data")
MI = os.path.join(DATA_ROOT, "Model_Input")
CL = sys.argv[1]
FILTER_DIR = os.path.join(DATA_ROOT, "Gene_Filter_Results", f"Clade{CL}", "importance_0.001")    # importance-thresholded gene set
OUT = os.path.join(DATA_ROOT, "Final_Genes", f"Clade{CL}")
os.makedirs(OUT, exist_ok=True)

# ============================================================================
# Load Data
# ============================================================================

# ---- Load the gene x environment table and apply the importance threshold ----
# S keeps rows with mean |SHAP| >= 0.001 (the importance threshold of the gene set);
# maxS is each gene's largest mean |SHAP| over environments, used for the 'substantive' criterion below.
ann = pd.read_csv(f"{FILTER_DIR}/shap_genes_annotated_blocked_model.csv")
genes_all = list(pd.read_csv(f"{FILTER_DIR}/shap_genes_of_interest_blocked_model.csv").gene)
S = ann[ann.mean_abs_shap >= 0.001][["gene", "Env", "mean_abs_shap", "Consensus_Pres_Summary"]]
genes = sorted(S.gene.unique())
maxS = S.groupby("gene").mean_abs_shap.max()

# ---- Load the presence/absence matrix (genomes x genes) for the clade ----
if CL == "A":
    Q = MI + "/"
    ids = pd.read_csv(Q + "full_labelled_ids.csv").strain_id.astype(str).str.strip().tolist()
    X = pq.read_table(Q + "full_labelled.parquet", columns=genes).to_pandas()
else:
    D = MI + "/CladeB/"
    ids = pd.read_csv(D + "ids.csv").strain_id.astype(str).str.strip().tolist()
    X = pq.read_table(D + "matrix.parquet", columns=genes).to_pandas()
X.index = ids

# ---- Attach submitter, niche and clade to each genome ----
# Genome IDs in the metadata use '.', the matrix uses '_'; harmonise before joining.
# d: one row per genome of this clade with a mapped environment class (env) and its submitter (sub; NA if missing).
cm = pd.read_csv(
    MI + "/comprehensive_split_metadata.csv",
    usecols=["Genome_ID", "Assembly Submitter", "Niche", "Clade"],
    low_memory=False,
)
cm["g"] = cm.Genome_ID.astype(str).str.replace(".", "_", regex=False)
cm = cm.drop_duplicates("g").set_index("g")
d = X.join(cm[["Assembly Submitter", "Niche", "Clade"]], how="inner")
d = d[d.Clade == f"Clade{CL}"]
d["env"] = d.Niche.map(fc.NICHE_MAP)
d = d[d.env.notna()]
d["sub"] = d["Assembly Submitter"].fillna("NA")
rows = []

# ============================================================================
# Test Each Row for Confinement to One Submitter
# ============================================================================

# ---- Test each gene x environment row for confinement to one submitter ----
# 'holders' are genomes of the environment that carry the SHAP-linked state (1 = present for presence-expected
# genes, 0 = absent for absence-expected genes). Rows with fewer than 10 holders are not evaluated.
for r in S.itertuples():
    pres = r.Consensus_Pres_Summary == "Presence_Expected"
    g = d[d.env == r.Env]
    hold = (g[r.gene] == (1 if pres else 0))
    nh = int(hold.sum())
    if nh < 10:
        continue

    # Submitter with the most holders; compare prevalence of the state in its genomes (top) vs all other submitters (rest).
    top = g.loc[hold, "sub"].value_counts().index[0]
    it = (g["sub"] == top).values
    n_top = int(it.sum())
    n_rest = int((~it).sum())
    h_top = int((hold.values & it).sum())
    h_rest = int((hold.values & ~it).sum())
    pt, pr = h_top / n_top, (h_rest / n_rest if n_rest else np.nan)

    # One-sided Fisher exact test: is the state more common in the top submitter than elsewhere?
    p = (
        fisher_exact([[h_top, n_top - h_top], [h_rest, n_rest - h_rest]], alternative="greater")[1]
        if n_rest
        else np.nan
    )

    # (a) contrast: >= 20 genomes from other submitters, prevalence there <= 10% of the top submitter's, and P < 0.001.
    # (b) none_outside: too few outside genomes to test (< 20), and none of them carries the state.
    # substantive: the row's mean |SHAP| is at least 10% of the gene's largest row, so minor rows do not trigger removal.
    testable = n_rest >= 20
    contrast = bool(testable and pr <= 0.1 * pt and p < 1e-3)
    none_outside = bool((not testable) and h_rest == 0)
    subst = bool(r.mean_abs_shap >= 0.1 * maxS[r.gene])

    rows.append(dict(
        gene=r.gene,
        env=r.Env,
        imp=r.mean_abs_shap,
        expected="presence" if pres else "absence",
        holders=nh,
        top_submitter=top,
        n_top=n_top,
        prev_top=pt,
        n_rest=n_rest,
        prev_rest=pr,
        fisher_p=p,
        testable=testable,
        contrast=contrast,
        none_outside=none_outside,
        substantive=subst,
        confined=bool((contrast or none_outside) and subst),
    ))

R = pd.DataFrame(rows)
R.to_csv(f"{OUT}/study_confinement_rows.csv", index=False)

# ============================================================================
# Flag Genes and Remove Their Cluster Mates
# ============================================================================

# ---- Flag genes and remove their CD-HIT cluster mates ----
# flag: genes with at least one confined row. clus: gene -> aa_cluster (CD-HIT protein cluster).
# mates: other genes of the gene set that share an aa_cluster with a flagged gene.
flag = set(R[R.confined].gene)
clus = ann.drop_duplicates("gene").set_index("gene").aa_cluster
flagged_clusters = {clus[g] for g in flag if pd.notna(clus[g])}
mates = {g for g in genes_all if g not in flag and pd.notna(clus.get(g)) and clus[g] in flagged_clusters}
drop = flag | mates

# ---- Per-gene table with the reason for removal ----
G = pd.DataFrame({"gene": genes_all})
G["global_importance"] = G.gene.map(ann.groupby("gene").mean_abs_shap.mean())    # mean |SHAP| averaged over environment rows
G["flagged_confined"] = G.gene.isin(flag)
G["cluster_mate_of_flagged"] = G.gene.isin(mates)
G["removed"] = G.gene.isin(drop)
G.sort_values("global_importance", ascending=False).to_csv(f"{OUT}/study_confinement_genes.csv", index=False)

# ============================================================================
# Write the Final Gene Set and Filtered Tables
# ============================================================================

# ---- Write the final gene set and the filtered companion tables ----
keep = [g for g in genes_all if g not in drop]
pd.DataFrame({"gene": keep}).to_csv(f"{OUT}/shap_genes_of_interest_blocked_model.csv", index=False, quoting=1)

# write logical columns as TRUE/FALSE as R writes them (the figure scripts test for TRUE)
rb = lambda df: df.apply(lambda c: c.map({True: "TRUE", False: "FALSE"}) if c.dtype == bool else c)
rb(ann[~ann.gene.isin(drop)]).to_csv(f"{OUT}/shap_genes_annotated.csv", index=False)

# global mean |SHAP| of the kept genes (values unchanged)
av = pd.read_csv(f"{FILTER_DIR}/shap_genes_avg_across_envs_blocked_model.csv")
av[~av.gene.isin(drop)].to_csv(f"{OUT}/shap_genes_avg_across_envs_blocked_model.csv", index=False, quoting=1)

fg = pd.read_csv(f"{FILTER_DIR}/final_genes_by_env.csv")
rb(fg[~fg.gene.isin(drop)]).to_csv(f"{OUT}/final_genes_by_env.csv", index=False)

# ============================================================================
# Print Summary
# ============================================================================
tot = G.global_importance.sum()
print(
    f"Clade {CL}: final genes {len(genes_all)}; rows with >= 10 holders {len(R)} (testable {int(R.testable.sum())}); "
    f"confinement flagged {len(flag)} genes in {int(R.confined.sum())} rows {R[R.confined].env.value_counts().to_dict()}; "
    f"cluster mates removed {len(mates)}; kept {len(keep)}; "
    f"importance removed {100*G[G.removed].global_importance.sum()/tot:.1f}%"
)
print(
    "removed:",
    [(r.gene, "confinement" if r.flagged_confined else "mate") for r in G[G.removed].sort_values("global_importance", ascending=False).itertuples()],
)
