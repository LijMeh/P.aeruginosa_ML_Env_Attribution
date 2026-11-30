#!/usr/bin/env python3
# ============================================================================
# Select the target genes for mutation analysis and classify the reference sequence of each
# ============================================================================
# Selects the genes whose mutations are analysed and classifies the reference sequence to use for each.
#
# Targets: every gene shown in the SHAP importance figure (Fig 3A), that is every gene with global mean |SHAP| > 0.01
# in Clade A or Clade B. For each gene the script records its PAO1 locus, how much of the PAO1 protein the pan-genome
# (Panaroo) gene covers, and whether the initial panel of the external calling pipeline already covers it.
# Categories:
#   full      the gene covers >= 70% of the PAO1 protein (identity-weighted: percent identity x alignment length /
#             PAO1 protein length), so the whole PAO1 gene is the natural reference;
#   fragment  strong PAO1 match by query coverage, but the gene covers < 70% of the PAO1 protein (it is a part of the
#             PAO1 gene);
#   other     no usable PAO1 match (the Panaroo-native sequence is the only reference).
#
# Inputs (under $ENV_ATTRIBUTION_DATA/00_data/...):
#   Reference_Genes/results/blast/PAO1_hits.tsv
#                  BLAST hits of the pan-genome genes against PAO1 (tab separated, 13 columns named in the code);
#                  hits with e-value <= 1e-5 and query coverage >= 50% are used
#   Reference_Genes/results/gene_names_union.csv
#                  per gene: ref_used, locus_tag, tier, short_label, Gene_Length
#   Final_Genes/Clade{A,B}/shap_genes_annotated.csv
#                  per gene and environment: mean_abs_shap
#   Mutation_Calling/calling_output/initial_panel/validation_report.csv
#                  units covered by the initial calling panel (column locus_tag_or_feature_id)
# Outputs:
#   Mutation_Calling/target_genes.csv
#                  one row per clade and gene (rank, label, PAO1 locus, share_of_pao1_covered, category,
#                  fullgene_unit, ...)
# Environment variable: ENV_ATTRIBUTION_DATA = directory that contains 00_data/.
# Requires: pandas, numpy.
# Run from the repository root:
#   python 09_mutationCalling/01_target_genes.py
# ============================================================================

# ============================================================================
# Import Libraries
# ============================================================================
import pandas as pd
import numpy as np
import os
from pathlib import Path

# ============================================================================
# Set Paths
# ============================================================================
DATA_ROOT = Path(os.environ.get("ENV_ATTRIBUTION_DATA", ".")) / "00_data"
MC = DATA_ROOT / "Mutation_Calling"
REF = DATA_ROOT / "Reference_Genes"
# calling run covering the initial gene panel
INIT = MC / "calling_output" / "initial_panel"

# ============================================================================
# Best PAO1 BLAST Hit per Pan-genome Gene
# ============================================================================
# Standard BLAST tabular columns; qcovs = query coverage (%), qlen/slen = query/subject length (aa).
cols = [
    "qseqid", "sseqid", "pident", "length", "qlen", "slen", "qstart", "qend", "sstart", "send", "evalue", "bitscore",
    "qcovs",
]
h = pd.read_csv(REF / "results" / "blast" / "PAO1_hits.tsv", sep="\t", names=cols)

# accepted hits: same cut-offs as 04_assign_names.py
h = h[(h.evalue <= 1e-5) & (h.qcovs >= 50)]

# keep the best-scoring hit of each pan-genome gene
b = (
    h.sort_values(["qseqid", "bitscore"], ascending=[True, False])
    .drop_duplicates("qseqid")
    .set_index("qseqid")
)

# w = percent of the PAO1 protein covered, weighted by identity (percent identity x alignment length / PAO1 protein length).
b["w"] = b.pident * b.length / b.slen
b["pao1_len"] = b.slen

# ============================================================================
# Gene Names Table and Units Covered by the Initial Calling Panel
# ============================================================================
n = pd.read_csv(REF / "results" / "gene_names_union.csv").set_index("gene")
V = pd.read_csv(INIT / "validation_report.csv")
run_units = set(V.locus_tag_or_feature_id.dropna())

# ============================================================================
# Select Target Genes per Clade and Assign a Reference Category
# ============================================================================
rows = []
for c in "AB":
    na = pd.read_csv(DATA_ROOT / "Final_Genes" / f"Clade{c}" / "shap_genes_annotated.csv")

    # Global importance of a gene = mean over its per-environment mean |SHAP| values; keep genes above 0.01 (those shown in the figure).
    g = na.groupby("gene").mean_abs_shap.mean().sort_values(ascending=False)
    g = g[g > 0.01]

    for rank, (gene, imp) in enumerate(g.items(), 1):
        r = n.loc[gene]

        # A PAO1 reference is only used when PAO1 was the reference chosen for the gene in 04_assign_names.py.
        has = gene in b.index and r.ref_used == "PAO1"
        w = b.w.get(gene, np.nan)
        loc = r.locus_tag if has else None
        cat = "other" if not has else ("full" if w >= 70 else ("fragment" if r.tier == "strong" else "other"))

        rows.append(
            dict(
                clade=c,
                rank=rank,
                gene=gene,
                label=r.short_label,
                global_mean_abs_shap=round(imp, 4),
                pao1_locus=loc,
                tier=r.tier,
                query_aa=int(r.Gene_Length),
                pao1_aa=(int(b.pao1_len[gene]) if has else None),
                share_of_pao1_covered=(round(w, 1) if has else None),
                category=cat,
            )
        )
d = pd.DataFrame(rows)

# ============================================================================
# Flag Units the Initial Calling Panel Already Covers
# ============================================================================
# fullgene_unit: the PAO1 locus to use as a whole-gene reference (full and fragment categories only).
d["fullgene_unit"] = np.where(d.category.isin(["full", "fragment"]), d.pao1_locus, None)
d["fullgene_already_run"] = d.fullgene_unit.isin(run_units)
d["panaroo_unit_already_run"] = d.gene.isin(run_units)

os.makedirs(MC, exist_ok=True)
d.to_csv(MC / "target_genes.csv", index=False)

# ============================================================================
# Print a Summary
# ============================================================================
# genes shared by both clades are counted once as distinct gene ids
u = d.drop_duplicates("gene")
print(
    "labelled genes: A", int((d.clade == "A").sum()),
    "B", int((d.clade == "B").sum()),
    "| distinct gene ids", len(u),
    "| shared by both clades", int(d.duplicated("gene").sum()),
)
print("categories (distinct gene ids):", u.category.value_counts().to_dict())

fu = u[u.category.isin(["full", "fragment"])]
print(
    "distinct PAO1 loci needed for a full-gene reference:", fu.fullgene_unit.nunique(),
    "| already in the initial panel:", fu[fu.fullgene_already_run].fullgene_unit.nunique(),
    "| new:", fu[~fu.fullgene_already_run].fullgene_unit.nunique(),
)

fr = u[u.category == "fragment"]
print("fragment-like genes:", len(fr))
print(
    fr[[
        "clade", "label", "gene", "query_aa", "pao1_aa", "share_of_pao1_covered", "pao1_locus",
        "panaroo_unit_already_run", "fullgene_already_run",
    ]].to_string(index=False)
)

ot = u[u.category == "other"]
print("\nno usable PAO1 match (Panaroo-native reference only):", len(ot))
print(ot[["clade", "label", "gene", "query_aa", "tier", "panaroo_unit_already_run"]].to_string(index=False))
