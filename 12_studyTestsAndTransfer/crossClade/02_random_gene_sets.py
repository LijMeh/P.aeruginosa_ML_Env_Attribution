#!/usr/bin/env python3
# ============================================================================
# Random gene sets for the random-gene baseline of the cross-clade retrain
# ============================================================================
# For clade X (A or B) draws N genes (N = size of the OTHER clade's final gene list, read from
# Final_Genes/Clade<other>/shap_genes_of_interest_blocked_model.csv) from the columns of full_labelled.parquet that are
# present in 1-99% of X's Train and Monitor genomes (constant genes excluded). Three independent draws (seeds 1 to 3).
#
# Inputs (under 00_data/):
#   Model_Input/{full_labelled.parquet, full_labelled_ids.csv}
#   Model_Input/Clade{A,B}/testTrainMetadata.csv
#   Final_Genes/Clade{A,B}/shap_genes_of_interest_blocked_model.csv
# Output:
#   Cross_Clade_Tests/random_sets/random_<X>_n<N>_draw<k>.csv     column 'gene' (read by run_random_baseline.sh)
# Environment variable: ENV_ATTRIBUTION_DATA. Requires numpy, pandas, pyarrow.
# Run from the repository root:
#   python 12_studyTestsAndTransfer/crossClade/02_random_gene_sets.py
# ============================================================================

# ============================================================================
# Import Libraries
# ============================================================================
import sys
import os
sys.path.insert(0, "06_processModelOutputs/finalClassifier")
import final_classifier_compare as fc
import numpy as np
import pandas as pd
import pyarrow.parquet as pq
from pathlib import Path

# ============================================================================
# Set Paths and Load Gene-Set Sizes
# ============================================================================
DATA_ROOT = Path(os.environ.get("ENV_ATTRIBUTION_DATA", ".")) / "00_data"
Q = str(DATA_ROOT / "Model_Input") + "/"
out = DATA_ROOT / "Cross_Clade_Tests" / "random_sets"
out.mkdir(parents=True, exist_ok=True)

M = {c: str(DATA_ROOT / "Model_Input" / f"Clade{c}" / "testTrainMetadata.csv") for c in "AB"}

# N[c] = number of genes in the other clade's final gene list
N = {
    c: pd.read_csv(DATA_ROOT / "Final_Genes" / f"Clade{o}" / "shap_genes_of_interest_blocked_model.csv").gene.nunique()
    for c, o in (("A", "B"), ("B", "A"))
}

# Genome ids (row order of the matrix) and gene column names
ids = pd.read_csv(Q + "full_labelled_ids.csv").strain_id.astype(str).str.strip().tolist()
pos = {g: i for i, g in enumerate(ids)}
names = [n for n in pq.read_schema(Q + "full_labelled.parquet").names if not n.startswith("__") and n != "Genome_ID"]

# ============================================================================
# Draw the Random Gene Sets
# ============================================================================
for c in "AB":
    # Train and Monitor genomes of clade c
    m = pd.read_csv(M[c])
    m["Genome"] = m.Genome.astype(str).str.replace(".", "_", regex=False)
    m = m[m.Niche.isin(fc.NICHE_MAP) & m.Test_Train.isin(["Train", "Monitor"])]
    sel = [pos[g] for g in m.Genome]

    # Prevalence of every gene in those genomes, read in blocks of 20000 columns
    prev = np.empty(len(names))
    for s in range(0, len(names), 20000):
        t = pq.read_table(Q + "full_labelled.parquet", columns=names[s:s + 20000]).to_pandas().values[sel]
        prev[s:s + 20000] = (t > 0).mean(0)

    # Pool of genes present in 1-99% of the genomes
    pool = [n for n, p in zip(names, prev) if 0.01 <= p <= 0.99]
    print(c, "train genomes", len(sel), "pool", len(pool), flush=True)

    # Three independent draws (seeds 1 to 3)
    for k in (1, 2, 3):
        g = np.random.default_rng(k).choice(pool, N[c], replace=False)
        pd.DataFrame({"gene": g}).to_csv(out / f"random_{c}_n{N[c]}_draw{k}.csv", index=False)
