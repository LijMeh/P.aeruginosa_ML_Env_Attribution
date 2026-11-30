#!/usr/bin/env python3
# ============================================================================
# Genome-count tables for the whole collection
# ============================================================================
# Genome-count tables from the metadata of the whole collection: genomovar totals per clade, genome counts per raw niche
# category and per final class (nine classes) by clade, and assembly levels (and contig, N50 and CheckM summaries) from
# the NCBI assembly summaries. Prints the headline numbers. Run after 01_fetch_assembly_level.sh.
#
# Inputs (under $ENV_ATTRIBUTION_DATA/00_data/):
#   Model_Input/comprehensive_split_metadata.csv          columns Genome_ID, Clade, Niche, Genomovar_Cluster
#   Text_Numbers/assembly_level/assembly_summary.jsonl    (01_fetch_assembly_level.sh)
# Outputs (under Text_Numbers/):
#   genomovar_counts.csv
#   niche_counts_by_clade.csv
#   final_class_counts_by_clade.csv
#   assembly_level_by_clade_all.csv
#   assembly_level_by_clade_nine_class.csv
#   assembly_level/assembly_parsed.csv
# 03_counts_analysed_set.py then rewrites three of these tables for the analysed genomes only.
# Requires: numpy, pandas.
# Run from the repository root:
#   python 14_textNumbers/02_summaries.py
# ============================================================================

# ============================================================================
# Import Libraries
# ============================================================================

import json
import os
import pandas as pd
import numpy as np
import sys
from pathlib import Path

sys.path.insert(0, "06_processModelOutputs/finalClassifier")
import final_classifier_compare as fc

# ============================================================================
# Set Paths
# ============================================================================

DATA_ROOT = Path(os.environ.get("ENV_ATTRIBUTION_DATA", ".")) / "00_data"
R = str(DATA_ROOT / "Text_Numbers") + "/"

# ============================================================================
# Load the Metadata of the Whole Collection
# ============================================================================

# Genome_ID uses '_' where the NCBI accession has '.'; the last '_' is turned back into '.' to give the accession.
m = pd.read_csv(DATA_ROOT / "Model_Input" / "comprehensive_split_metadata.csv", low_memory=False)
m["accession"] = m.Genome_ID.astype(str).str.rsplit("_", n=1).str.join(".")

# ============================================================================
# Genomovar Totals per Clade
# ============================================================================

# "nine_class" columns count only genomes whose niche maps to one of the nine classes (fc.NICHE_MAP);
# top50_* = genomes in the 50 largest genomovars and their share of the clade; singletons = genomovars with a single genome.
rows = []
for c in ["CladeA", "CladeB", "CladeC"]:
    g = m[m.Clade == c]
    n9 = g[g.Niche.isin(fc.NICHE_MAP)]
    vc = g.Genomovar_Cluster.value_counts()
    rows.append(
        dict(
            clade=c,
            genomes=len(g),
            genomovars=g.Genomovar_Cluster.nunique(),
            nine_class_genomes=len(n9),
            nine_class_genomovars=n9.Genomovar_Cluster.nunique(),
            top50_genomovar_genomes=int(vc.head(50).sum()),
            top50_share=round(vc.head(50).sum() / len(g), 3),
            singleton_genomovars=int((vc == 1).sum()),
        )
    )
G = pd.DataFrame(rows)
G.to_csv(R + "genomovar_counts.csv", index=False)
print(G.to_string(index=False))

# ============================================================================
# Genome Counts per Raw Niche Category and per Final Class, by Clade
# ============================================================================

# Raw categories that are not in the nine-class mapping are labelled "not used".
t = pd.crosstab(m.Niche, m.Clade)
t["total"] = t.sum(axis=1)
t["final_class"] = [fc.NICHE_MAP.get(i, "not used") for i in t.index]
t.sort_values("total", ascending=False).to_csv(R + "niche_counts_by_clade.csv")

# Counts of the nine final classes
fin = m[m.Niche.isin(fc.NICHE_MAP)].assign(final_class=lambda d: d.Niche.map(fc.NICHE_MAP))
F = pd.crosstab(fin.final_class, fin.Clade)
F["total"] = F.sum(axis=1)
F.to_csv(R + "final_class_counts_by_clade.csv")
print("\n", F.to_string())

# ============================================================================
# Parse the NCBI Assembly Summaries (One JSON Record per Line)
# ============================================================================

d = []
for l in open(R + "assembly_level/assembly_summary.jsonl"):
    r = json.loads(l)
    a = r["assembly_info"]
    s = r.get("assembly_stats", {})
    c = r.get("checkm_info", {})
    d.append(
        dict(
            accession=r["accession"],
            assembly_level=a.get("assembly_level"),
            contigs=s.get("number_of_contigs"),
            n50=s.get("contig_n50"),
            checkm_completeness=c.get("completeness"),
            checkm_contamination=c.get("contamination"),
            sequencing_tech=a.get("sequencing_tech"),
        )
    )
d = pd.DataFrame(d)
d.to_csv(R + "assembly_level/assembly_parsed.csv", index=False)

# ============================================================================
# Assembly Level by Clade
# ============================================================================

# j = all genomes with their assembly information (genomes without a summary record show as "missing");
# n = the nine-class genomes of Clades A and B.
j = m[["accession", "Clade", "Niche"]].merge(d, on="accession", how="left")
n = j[j.Niche.isin(fc.NICHE_MAP) & j.Clade.isin(["CladeA", "CladeB"])]
pd.crosstab(j.assembly_level.fillna("missing"), j.Clade, margins=True).to_csv(R + "assembly_level_by_clade_all.csv")
L = pd.crosstab(n.assembly_level.fillna("missing"), n.Clade, margins=True)
L.to_csv(R + "assembly_level_by_clade_nine_class.csv")
print("\n", L.to_string())

# ============================================================================
# Assembly Quality of the Nine-Class Genomes (Contig Number, N50, CheckM)
# ============================================================================

print(
    "\nnine-class genomes: contigs median %.0f (IQR %.0f-%.0f, max %.0f); N50 median %.0f kb; "
    "CheckM completeness median %.1f%% (min %.1f%%); contamination median %.2f%% (max %.2f%%)"
    % (
        n.contigs.median(),
        n.contigs.quantile(0.25),
        n.contigs.quantile(0.75),
        n.contigs.max(),
        n.n50.median() / 1e3,
        n.checkm_completeness.median(),
        n.checkm_completeness.min(),
        n.checkm_contamination.median(),
        n.checkm_contamination.max(),
    )
)
