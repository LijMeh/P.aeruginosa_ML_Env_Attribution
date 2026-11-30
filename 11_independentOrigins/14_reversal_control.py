#!/usr/bin/env python3
# ============================================================================
# Reversal control and paired test for the rate test of 13_rate_test_restricted_clades.py
# ============================================================================
# The excess of changes into the adaptive state inside environment-restricted clades could also reflect recent, shallow
# clades in which any state change is likely to be seen. The control therefore counts, for the same gene-environment
# rows and the same restricted clades, the changes in the opposite direction (reversal: from the adaptive state to the
# other state), with the same event and at-risk-length definitions as in 13 (clade-forming changes, unambiguous nodes,
# branch leading to a clade root excluded).
#
# Rows are the gene or unit x linked-environment rows of directions_<kind>_<X>.csv, each evaluated in the restricted
# clades of Adult CF and of Bronchiectasis (the two environments with large, strongly restricted clades; the clade
# environment is the 'clade_env' column). 'matched' = the clade environment is the environment the gene is linked to.
#
# Summary per clade and kind (one row of Independent_Origins/reversal_control_summary.csv):
#  (a) exclusive genes: characters with no row in Adult CF, Bronchiectasis or Pediatric CF; pooled rate ratio of their
#      adaptive changes inside Adult CF and Bronchiectasis clades (the generic baseline for recent clades), with
#      observed and expected changes inside (expected = all changes x share of at-risk length inside);
#  (b) matched rows of genes linked to Adult CF or Bronchiectasis: pooled adaptive rate ratio and pooled reversal rate
#      ratio, with observed and expected changes inside;
#  (c) paired test over the matched rows with at least 5 changes inside in the two directions together and changes
#      elsewhere in both directions: x = log2((adaptive rate ratio + 0.05) / (reversal rate ratio + 0.05)); share of
#      rows with x > 0, median ratio (2 to the median x), and a two-sided Wilcoxon signed-rank P (rows >= 8); the same
#      for rows with importance >= 0.05.
#
# Inputs (under 00_data/Independent_Origins/Clade<X>/):
#   inputs/tip_metadata_<X>.csv
#   inputs/directions_{pa,lof}_<X>.csv
#   pastml_work/<X>_{pa,lof}/<character>/named.tree_tree_<X>.nwk    (see 13)
# Outputs:
#   Clade<X>/origins/reversal_control_{pa,lof}.csv
#                                       one row per character x linked environment x clade environment x direction:
#                                       changes and at-risk length inside and elsewhere
#   Independent_Origins/reversal_control_summary.csv
# Requires: dendropy, numpy, pandas, scipy.
# Run from the repository root (ENV_ATTRIBUTION_DATA set):
#   python 11_independentOrigins/14_reversal_control.py [workers, default 8] [minimum environment share, default 0.8]
# ============================================================================

# ============================================================================
# Import Libraries
# ============================================================================

import os
import sys
import numpy as np
import pandas as pd
import dendropy
from pathlib import Path
from multiprocessing import Pool
from scipy.stats import wilcoxon

# ============================================================================
# Settings and Paths
# ============================================================================

DATA_ROOT = Path(os.environ.get("ENV_ATTRIBUTION_DATA", ".")) / "00_data" / "Independent_Origins"
WORK = int(sys.argv[1]) if len(sys.argv) > 1 else 8
FR = float(sys.argv[2]) if len(sys.argv) > 2 else 0.8      # minimum share of a clade's labelled tips from the environment
BIG = ["Adult CF", "Bronchiectasis"]                       # environments whose restricted clades are used
AIR = ["Adult CF", "Bronchiectasis", "Pediatric CF"]       # chronic-lung environments (excluded when choosing exclusive genes)
KINDS = {"pa": ("adaptive_pa", "gene"), "lof": ("adaptive_lof", "unit")}

# ============================================================================
# Reconstructed State of a Node
# ============================================================================

def state(node, ch):
    """Reconstructed state ('0' or '1') of a node for character ch; None when ambiguous or absent."""
    for a in node.annotations:
        if a.name == ch:
            return None if "|" in str(a.value) else str(int(float(a.value)))
    return None

# ============================================================================
# Adaptive and Reversal Counts for One Character
# ============================================================================

def analyse(job):
    """Adaptive and reversal counts of every row of one character in the restricted clades of Adult CF and Bronchiectasis."""
    clade, kind, ch, rows = job
    R = DATA_ROOT / f"Clade{clade}"
    p = R / "pastml_work" / f"{clade}_{kind}" / ch / f"named.tree_tree_{clade}.nwk"
    if not p.exists():
        return []
    TM = pd.read_csv(R / "inputs" / f"tip_metadata_{clade}.csv", dtype=str).set_index("id")
    ENVS = sorted(TM.Niche.unique())
    tree = dendropy.Tree.get(path=str(p), schema="newick", extract_comment_metadata=True, preserve_underscores=True)

    # ---- Labelled tips below every node ----
    info = {}
    for node in tree.postorder_node_iter():
        if node.is_leaf():
            t = node.taxon.label
            ok = t in TM.index
            e = np.zeros(len(ENVS), int)
            if ok:
                e[ENVS.index(TM.loc[t, "Niche"])] = 1
            info[node] = (int(ok), e)
        else:
            info[node] = (sum(info[c][0] for c in node.child_nodes()), sum(info[c][1] for c in node.child_nodes()))

    # ---- Parent and child states of every internal branch ----
    nodes = [n for n in tree.preorder_node_iter() if n.parent_node is not None and not n.is_leaf()]
    ps = {n: state(n.parent_node, ch) for n in nodes}
    cs = {n: state(n, ch) for n in nodes}
    col, _ = KINDS[kind]

    # ---- Counts in the restricted clades of each clade environment, in both directions ----
    out = []
    for _, d in rows.iterrows():
        a0 = str(int(d[col]))
        for ce in BIG:
            if ce not in ENVS:
                continue
            ei = ENVS.index(ce)
            qual = lambda n: (not n.is_leaf()) and info[n][0] >= 2 and info[n][1][ei] / info[n][0] >= FR

            # Restricted clades: maximal qualifying nodes (roots); everything below a root is inside.
            inside = set()
            roots = set()
            for n in tree.preorder_node_iter():
                if n.is_leaf() or not qual(n) or (n.parent_node is not None and qual(n.parent_node)):
                    continue
                roots.add(n)
                for m in n.preorder_iter():
                    if m is not n:
                        inside.add(m)

            # Changes and at-risk length for the adaptive direction and for its reversal.
            for direction, a in (("adaptive", a0), ("reversal", str(1 - int(a0)))):
                evi = evo = 0
                Li = Lo = 0.0
                for n in nodes:
                    if ps[n] is None or cs[n] is None or ps[n] == a or n in roots:
                        continue
                    bl = n.edge_length or 0.0
                    hit = int(cs[n] == a)
                    if n in inside:
                        evi += hit
                        Li += bl
                    else:
                        evo += hit
                        Lo += bl
                out.append(dict(
                    character=ch,
                    kind=kind,
                    linked_env=d.Env,
                    importance=d.importance,
                    clade_env=ce,
                    matched=(d.Env == ce),
                    direction=direction,
                    n_clades=len(roots),
                    events_in=evi,
                    events_out=evo,
                    len_in=Li,
                    len_out=Lo,
                ))
    return out

# ============================================================================
# Pooled Rate Ratio
# ============================================================================

def pooled(g):
    """Pooled rate ratio, observed changes inside, and changes inside expected from the at-risk length."""
    ei, eo, li, lo = g.events_in.sum(), g.events_out.sum(), g.len_in.sum(), g.len_out.sum()
    return (np.nan, 0, np.nan) if eo == 0 or li == 0 else ((ei / li) / (eo / lo), int(ei), (ei + eo) * li / (li + lo))


if __name__ == "__main__":
    # ============================================================================
    # Run the Control for Each Clade and Kind
    # ============================================================================

    summary = []
    for clade in "AB":
        for kind, (col, key) in KINDS.items():
            D = pd.read_csv(DATA_ROOT / f"Clade{clade}" / "inputs" / f"directions_{kind}_{clade}.csv")
            jobs = [(clade, kind, ch, g) for ch, g in D.groupby(key)]
            res = []
            with Pool(WORK) as pool:
                for r in pool.imap_unordered(analyse, jobs, chunksize=2):
                    res += r
            X = pd.DataFrame(res).sort_values(["character", "linked_env", "clade_env", "direction"]).reset_index(drop=True)
            out = DATA_ROOT / f"Clade{clade}" / "origins"
            out.mkdir(parents=True, exist_ok=True)
            X.to_csv(out / f"reversal_control_{kind}.csv", index=False)

            # (a) Exclusive genes: no row in a chronic-lung environment.
            ad = X[X.direction == "adaptive"]
            rv = X[X.direction == "reversal"]
            airway = set(ad[ad.linked_env.isin(AIR)].character)
            ex = pooled(ad[~ad.character.isin(airway)])                      # clade_env is already Adult CF / Bronchiectasis

            # (b) Matched rows of genes linked to Adult CF or Bronchiectasis.
            m = ad[ad.matched & ad.linked_env.isin(BIG)]
            mr = rv[rv.matched & rv.linked_env.isin(BIG)]
            a_, r_ = pooled(m), pooled(mr)

            # (c) Paired test over the matched rows.
            j = m.merge(mr, on=["character", "linked_env", "clade_env"], suffixes=("", "_rev"))
            j = j[(j.events_in + j.events_in_rev >= 5) & (j.len_in > 0) & (j.events_out > 0) & (j.events_out_rev > 0)]
            x = (j.events_in / j.len_in) / (j.events_out / j.len_out)
            y = (j.events_in_rev / j.len_in_rev) / (j.events_out_rev / j.len_out_rev)
            lr = np.log2((x + 0.05) / (y + 0.05))
            hi = j.importance >= 0.05
            summary.append(dict(
                clade=clade,
                kind=kind,
                exclusive_genes_rate_ratio=ex[0],
                exclusive_genes_observed=ex[1],
                exclusive_genes_expected=ex[2],
                linked_adaptive_rate_ratio=a_[0],
                linked_adaptive_observed=a_[1],
                linked_adaptive_expected=a_[2],
                linked_reversal_rate_ratio=r_[0],
                linked_reversal_observed=r_[1],
                linked_reversal_expected=r_[2],
                paired_rows=len(j),
                paired_share_adaptive_higher=(lr > 0).mean() if len(j) else np.nan,
                paired_median_ratio=2 ** lr.median() if len(j) else np.nan,
                paired_wilcoxon_p=wilcoxon(lr).pvalue if len(j) >= 8 else np.nan,
                paired_rows_importance_ge_0_05=int(hi.sum()),
                paired_share_higher_important=(lr[hi] > 0).mean() if hi.sum() else np.nan,
                paired_median_ratio_important=2 ** lr[hi].median() if hi.sum() else np.nan,
            ))
            print(f"Clade {clade} {kind}: {len(X)} rows", flush=True)

    # ============================================================================
    # Write the Summary
    # ============================================================================

    S = pd.DataFrame(summary)
    S.to_csv(DATA_ROOT / "reversal_control_summary.csv", index=False, float_format="%.6g")
    print(S.round(4).T.to_string())
