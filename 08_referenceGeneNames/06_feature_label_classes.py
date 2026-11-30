#!/usr/bin/env python3
# ============================================================================
# Three-way label (WT / Variant / Fragment) for every model feature
# ============================================================================
# Three-way label for every model feature, used for bold/regular gene names in Figure 3.
#   WT             full length (the feature covers >= 90% of the reference protein) and 100% identical over the
#                  alignment
#   Variant        full length with amino-acid changes (identity < 100%)
#   Fragment       partial length (covers < 90% of the reference protein; e.g. the C-terminal 26% of tonB2)
#   'no reference' no PAO1 or PA14 hit accepted by the match rule (E <= 1e-5, query coverage >= 50%; see
#                  04_assign_names.py)
# Reference = the one in Reference_Genes/Clade<X>/gene_names.csv (PAO1, else PA14); the best hit by bitscore in
# Reference_Genes/results/blast/<ref>_hits.tsv gives the reference protein length (slen) and the alignment length.
#
# Inputs (under $ENV_ATTRIBUTION_DATA/00_data/Reference_Genes/):
#   Clade{A,B}/gene_names.csv
#   results/blast/{PAO1,PA14}_hits.tsv
# Outputs:
#   Clade{A,B}/feature_label_class.csv   columns gene, label, ref_used, feature_aa, ref_aa, pct_identity,
#                                        ref_covered_pct, label_class, bold
# Run from the repository root:
#   ENV_ATTRIBUTION_DATA=/path/to/data_dir python 08_referenceGeneNames/06_feature_label_classes.py
# ============================================================================

# ============================================================================
# Import Libraries
# ============================================================================

import os
import pandas as pd
import numpy as np

# ============================================================================
# Load the Best BLAST Hit per Gene
# ============================================================================

H0 = os.path.join(os.environ.get("ENV_ATTRIBUTION_DATA", "."), "00_data", "Reference_Genes")
cols = ["query", "subject", "pident", "aln_len", "qlen", "slen", "qstart", "qend", "sstart", "send", "evalue", "bitscore", "qcovs"]

# Best hit (highest bitscore) per query gene for each reference
H = {
    r: pd.read_csv(f"{H0}/results/blast/{r}_hits.tsv", sep="\t", header=None, names=cols)
    .sort_values("bitscore", ascending=False)
    .drop_duplicates("query")
    .set_index("query")
    for r in ("PAO1", "PA14")
}

# ============================================================================
# Label Every Feature of Each Clade
# ============================================================================

for c in "AB":
    n = pd.read_csv(f"{H0}/Clade{c}/gene_names.csv").drop_duplicates("gene")
    rows = []
    for r in n.itertuples():
        ref = r.ref_used
        if ref in H and r.gene in H[ref].index:
            # Share of the reference protein covered by the alignment and percent identity decide the class
            b = H[ref].loc[r.gene]
            cov = 100 * b.aln_len / b.slen
            pid = float(b.pident)
            cls = "Fragment" if cov < 90 else ("WT" if pid == 100 else "Variant")
            fa, ra = int(b.qlen), int(b.slen)
        else:
            # No accepted hit in either reference
            cov = pid = np.nan
            cls = "no reference"
            fa = ra = np.nan
        rows.append(
            dict(
                gene=r.gene,
                label=r.short_label,
                ref_used=ref,
                feature_aa=fa,
                ref_aa=ra,
                pct_identity=round(pid, 2) if pid == pid else np.nan,
                ref_covered_pct=round(cov, 1) if cov == cov else np.nan,
                label_class=cls,
                bold=cls in ("Variant", "Fragment"),
            )
        )

    # Write the table of the clade and print the class counts
    D = pd.DataFrame(rows)
    D.to_csv(f"{H0}/Clade{c}/feature_label_class.csv", index=False)
    print(c, D.label_class.value_counts().to_dict())
