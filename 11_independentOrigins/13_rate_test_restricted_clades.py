#!/usr/bin/env python3
# ============================================================================
# Rate test of state changes inside environment-restricted clades versus elsewhere on the tree
# ============================================================================
# Rate test with Benjamini-Hochberg calls. For every gene (presence/absence, kind pa) or mutation unit (loss of
# function, kind lof) and every environment in which the SHAP analysis links an 'adaptive' state to it
# (directions_<kind>_<X>.csv), the PastML reconstruction (marginal posterior probability approximation, F81; one run
# per character) is read from the tree annotations and the changes into the adaptive state are counted:
#  - A change is a branch whose parent node is not in the adaptive state and whose child node is, with both ends
#    reconstructed unambiguously (nodes with several states with probability are dropped). Only clade-forming changes
#    count: the child must be an internal node (two or more descendant tips); changes on single terminal branches are
#    not counted.
#  - Environment-restricted clades of an environment: maximal internal nodes with at least two labelled tips of which
#    at least 80% come from the environment (the parent of the clade root does not qualify). Branches below a clade
#    root are 'inside'; the branch leading to the root is excluded; everything else is 'elsewhere'.
#  - At-risk branch length = summed length of the branches whose parent is not in the adaptive state (both ends
#    resolved), separately inside and elsewhere. Rate ratio = (changes / at-risk length) inside divided by the same
#    elsewhere.
#  - One-sided binomial test: of all changes, the number inside is compared with the share of at-risk length that lies
#    inside (alternative: more changes inside than expected from length).
#
# Calls, within each clade and kind: a row is testable when it has at least 5 changes in total, at least 10 restricted
# clades and a P value; Benjamini-Hochberg q is computed over the testable rows of the clade and kind; a row is called
# 'post-entry enrichment' when it has at least 3 changes inside, a rate ratio above 1 and q < 0.05, otherwise
# 'no enrichment' (and 'untestable' when not testable).
#
# Inputs (under 00_data/Independent_Origins/Clade<X>/, X = A and B):
#   inputs/tip_metadata_<X>.csv         id, Niche, Genomovar_Cluster, Clone_Cluster, Submitter
#   inputs/directions_{pa,lof}_<X>.csv  (reconstruction/01_prepare_inputs.py)
#   pastml_work/<X>_{pa,lof}/<character>/named.tree_tree_<X>.nwk
#                                       (reconstruction/run_pastml.sh)
# Outputs:
#   Clade<X>/origins/rate_test_{pa,lof}.csv
#                                       one row per character x environment: changes and at-risk length inside and
#                                       elsewhere, rate ratio, binomial P, q, testable, call
#   Independent_Origins/rate_test_summary.csv
#                                       per clade, kind and adaptive-state direction: rows, testable rows, rows called
# The testable rows of a clade and kind are the 'testable gene-state by environment rows' of the supplementary
# statistics table.
# Requires: dendropy, numpy, pandas, scipy, statsmodels.
# Run from the repository root (ENV_ATTRIBUTION_DATA set):
#   python 11_independentOrigins/13_rate_test_restricted_clades.py [workers, default 8] [minimum environment share, default 0.8]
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
from scipy.stats import binomtest
from statsmodels.stats.multitest import multipletests

# ============================================================================
# Settings and Paths
# ============================================================================

DATA_ROOT = Path(os.environ.get("ENV_ATTRIBUTION_DATA", ".")) / "00_data" / "Independent_Origins"
WORK = int(sys.argv[1]) if len(sys.argv) > 1 else 8
FR = float(sys.argv[2]) if len(sys.argv) > 2 else 0.8      # minimum share of a clade's labelled tips from the environment
MIN_TOTAL, MIN_CLADES, MIN_INSIDE, ALPHA = 5, 10, 3, 0.05  # testability and calling thresholds
KINDS = {"pa": ("adaptive_pa", "gene"), "lof": ("adaptive_lof", "unit")}

# ============================================================================
# Reconstructed State of a Node
# ============================================================================

def state(node, ch):
    """Reconstructed state ('0' or '1') of a node for character ch; None when several states are retained (ambiguous) or absent."""
    for a in node.annotations:
        if a.name == ch:
            return None if "|" in str(a.value) else str(int(float(a.value)))
    return None

# ============================================================================
# Rate Test of Every Environment Row of One Character
# ============================================================================

def analyse(job):
    """Rate test of every environment row of one character. job = (clade, kind, character, rows of the directions table)."""
    clade, kind, ch, rows = job
    R = DATA_ROOT / f"Clade{clade}"
    p = R / "pastml_work" / f"{clade}_{kind}" / ch / f"named.tree_tree_{clade}.nwk"
    if not p.exists():
        return ch, None
    TM = pd.read_csv(R / "inputs" / f"tip_metadata_{clade}.csv", dtype=str).set_index("id")
    ENVS = sorted(TM.Niche.unique())
    tree = dendropy.Tree.get(path=str(p), schema="newick", extract_comment_metadata=True, preserve_underscores=True)

    # ---- Labelled tips below every node ----
    # info[node] = (number of labelled tips below, labelled tips per environment)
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

    # ---- Changes and at-risk length inside and outside the restricted clades of each environment ----
    out = []
    for _, d in rows.iterrows():
        a = str(int(d[col]))
        if d.Env not in ENVS:
            continue
        ei = ENVS.index(d.Env)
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

        # Count changes into the adaptive state and the at-risk length, inside and elsewhere.
        ev_in = ev_out = 0
        L_in = L_out = 0.0
        for n in nodes:
            if ps[n] is None or cs[n] is None or ps[n] == a or n in roots:
                continue
            bl = n.edge_length or 0.0
            hit = int(cs[n] == a)
            if n in inside:
                ev_in += hit
                L_in += bl
            else:
                ev_out += hit
                L_out += bl
        N = ev_in + ev_out
        pexp = L_in / (L_in + L_out) if (L_in + L_out) > 0 else np.nan      # share of at-risk length inside
        pval = binomtest(ev_in, N, pexp, alternative="greater").pvalue if N > 0 and 0 < pexp < 1 else np.nan
        rr = (ev_in / L_in) / (ev_out / L_out) if L_in > 0 and L_out > 0 and ev_out > 0 else np.nan
        out.append(dict(
            character=ch,
            kind=kind,
            Env=d.Env,
            adaptive_state=a,
            importance=d.importance,
            n_env_clades=len(roots),
            events_inside=ev_in,
            events_outside=ev_out,
            atrisk_len_inside=L_in,
            atrisk_len_outside=L_out,
            rate_ratio_inside_vs_outside=rr,
            p_events_enriched_inside=pval,
        ))
    return ch, out


if __name__ == "__main__":
    # ============================================================================
    # Run the Rate Test for Each Clade and Kind
    # ============================================================================

    summary = []
    for clade in "AB":
        for kind, (col, key) in KINDS.items():
            D = pd.read_csv(DATA_ROOT / f"Clade{clade}" / "inputs" / f"directions_{kind}_{clade}.csv")
            jobs = [(clade, kind, ch, g) for ch, g in D.groupby(key)]
            res, missing = [], []
            with Pool(WORK) as pool:
                for ch, rows in pool.imap_unordered(analyse, jobs, chunksize=2):
                    if rows is None:
                        missing.append(ch)
                    else:
                        res += rows
            r = pd.DataFrame(res).sort_values(["character", "Env"]).reset_index(drop=True)
            r["testable"] = ((r.events_inside + r.events_outside) >= MIN_TOTAL) & (r.n_env_clades >= MIN_CLADES) & r.p_events_enriched_inside.notna()

            # Benjamini-Hochberg within the clade and kind, over the testable rows
            q = np.full(len(r), np.nan)
            t = r.testable.values
            q[t] = multipletests(r.p_events_enriched_inside[t], method="fdr_bh")[1]
            r["q"] = q
            r["call"] = np.where(
                ~r.testable,
                "untestable",
                np.where(
                    (r.events_inside >= MIN_INSIDE) & (r.rate_ratio_inside_vs_outside > 1) & (r.q < ALPHA),
                    "post-entry enrichment",
                    "no enrichment",
                ),
            )
            out = DATA_ROOT / f"Clade{clade}" / "origins"
            out.mkdir(parents=True, exist_ok=True)
            r.to_csv(out / f"rate_test_{kind}.csv", index=False)

            # Summary rows per adaptive-state direction.
            r["direction"] = np.where(r.adaptive_state.astype(int) == 1, "adaptive state 1", "adaptive state 0")
            for dr, g in r.groupby("direction"):
                summary.append(dict(
                    clade=clade,
                    kind=kind,
                    direction=dr,
                    rows=len(g),
                    testable=int(g.testable.sum()),
                    post_entry_enrichment=int((g.call == "post-entry enrichment").sum()),
                ))
            print(f"Clade {clade} {kind}: {len(r)} rows, {int(r.testable.sum())} testable, {int((r.call == 'post-entry enrichment').sum())} called; characters without a reconstruction: {len(missing)}", flush=True)

    # ============================================================================
    # Write the Summary
    # ============================================================================

    S = pd.DataFrame(summary)
    tot = S.groupby(["clade", "kind"], as_index=False)[["rows", "testable", "post_entry_enrichment"]].sum()
    tot["direction"] = "all"
    S = pd.concat([S, tot]).sort_values(["clade", "kind", "direction"])
    S.to_csv(DATA_ROOT / "rate_test_summary.csv", index=False)
    print(S.to_string(index=False))
