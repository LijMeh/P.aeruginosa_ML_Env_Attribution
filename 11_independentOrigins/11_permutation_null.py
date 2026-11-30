#!/usr/bin/env python3
# ============================================================================
# Permutation null for the rarefied independent origins, for one clade
# ============================================================================
# Question: does an environment-linked gene change have more independent origins in its linked environment than
# expected if the environment labels were unrelated to the lineages?
#
# The reconstructed gains of the state (PastML, as in 06_rarefied_origins.py) stay fixed; the niche labels of the tips
# are shuffled among clone clusters of the same size (singletons among singletons, larger clusters among clusters of
# the same size), so every environment keeps exactly its number of genomes and clone clusters stay intact; origins are
# then recounted with the same rules as in 06 (gains inside lineages >= 80% from the environment, events inside one
# clone cluster count once, rarefied to N niche genomes). B shuffles (default 1000) are drawn with a fixed seed (2026);
# `reps` rarefaction draws are used per shuffle.
# One-sided empirical P = (1 + number of shuffles with a rarefied count >= the observed one) / (1 + B);
# Benjamini-Hochberg across rows (column fdr_bh).
# For N use the smallest niche of the clade (A: 180, B: 76).
#
# Inputs (under 00_data/):
#   Independent_Origins/Clade<X>/origins/top_derived_genes_origins_maintenance_best_measure.csv
#                                       rows and adaptive states
#   Independent_Origins/Clade<X>/origins/rarefied_origins.csv
#                                       observed rarefied means, used as a consistency check
#   Independent_Origins/Clade<X>/{pastml_work,inputs}/
# Outputs:
#   Independent_Origins/Clade<X>/origins/permutation_null.csv
#                                       the observed-versus-table difference of the rarefied mean is printed and stored
#                                       as check_diff
# Environment variables: ENV_ATTRIBUTION_DATA; TEST_ONLY=<n> restricts the run to the first n characters (quick test).
# Run from the repository root:
#   python 11_independentOrigins/11_permutation_null.py <A|B> [N=180] [B=1000] [workers=8] [reps=20]
# ============================================================================

# ============================================================================
# Import Libraries
# ============================================================================

import sys
import os
import numpy as np
import pandas as pd
import dendropy
from pathlib import Path
import multiprocessing as mp

# ============================================================================
# Settings
# ============================================================================

# N = rarefaction size, B = number of shuffles, WORK = worker processes, NREP = rarefaction draws per shuffle.
DATA_ROOT = Path(os.environ.get("ENV_ATTRIBUTION_DATA", ".")) / "00_data"
CL = sys.argv[1] if len(sys.argv) > 1 else "A"
N = int(sys.argv[2]) if len(sys.argv) > 2 else 180
B = int(sys.argv[3]) if len(sys.argv) > 3 else 1000
WORK = int(sys.argv[4]) if len(sys.argv) > 4 else 8
NREP = int(sys.argv[5]) if len(sys.argv) > 5 else 20

# FR = minimum share of labelled tips from the environment for an event to count as in the niche;
# REPS_OBS = rarefaction draws for the observed value.
FR = .8
REPS_OBS = 100

# ============================================================================
# Folders of This Clade
# ============================================================================

# R = clade folder (inputs, PastML reconstructions); OUT = folder with the origins tables and the output of this script.
R = str(DATA_ROOT / "Independent_Origins" / f"Clade{CL}") + "/"
OUT = R + "origins"

# ============================================================================
# Load Tip Metadata and Per-Tip Character States
# ============================================================================

TM = pd.read_csv(R + f"inputs/tip_metadata_{CL}.csv", dtype=str).set_index("id")
TM = TM[TM.Niche.notna()]
ST = {k: pd.read_csv(R + f"inputs/character_states_{k}_{CL}.csv").set_index("id") for k in ("pa", "lof")}

# Numeric codes: ncode = niche -> integer; codes = niche code of each tip (rows of TM);
# clone_code = clone-cluster number of each tip.
niches = sorted(TM.Niche.unique())
ncode = {n: i for i, n in enumerate(niches)}
tm_ids = list(TM.index)
tm_pos = {t: i for i, t in enumerate(tm_ids)}
codes = np.array([ncode[n] for n in TM.Niche])
clones = TM.Clone_Cluster.values
clone_code = pd.factorize(clones)[0]

# ============================================================================
# Size-Matched Shuffle of Niche Labels among Clone Clusters
# ============================================================================

# members: tip positions of each clone cluster; groups: for each cluster size, the list of clusters of that size.
members = pd.Series(np.arange(len(tm_ids))).groupby(clone_code).apply(list)
sizes = members.map(len)
groups = {s: [members[c] for c in sizes.index[sizes == s]] for s in sizes.unique()}

def shuffled(rs):
    """Return niche codes for all tips after permuting the label sets among clusters of equal size (a cluster keeps its internal pattern)."""
    out = codes.copy()
    for s, cl in groups.items():
        if len(cl) < 2:
            continue
        perm = rs.permutation(len(cl))
        labs = [codes[m] for m in cl]
        for i, j in enumerate(perm):
            out[cl[i]] = labs[j]
    return out

PERMS = None     # list of B shuffled label vectors; set in the main block and inherited by the worker processes (fork)

# ============================================================================
# Count Origins for One Environment under a Given Labelling
# ============================================================================

def events_and_counts(cand, P_ok, nz, st, cl_leaf, env_code, a, rs, reps):
    """Count origins for one environment under the niche labels `nz`.
    cand = (first tip, end tip, single-cluster flag) of every possible gain of state a (parent not in a, child in a); the lineages >= FR from the environment are kept.
    Returns (origins on all niche tips, mean origins over `reps` rarefaction draws of N niche tips)."""
    lo, hi, sc = cand
    nt = P_ok[hi] - P_ok[lo]
    P_env = np.concatenate([[0], np.cumsum(nz == env_code)])
    with np.errstate(divide="ignore", invalid="ignore"):
        frac = np.where(nt > 0, (P_env[hi] - P_env[lo]) / nt, 0)
    sel = np.where((nt > 0) & (frac >= FR))[0]
    ev = []
    inn = np.where(nz == env_code)[0]
    for k in sel:
        l, h = lo[k], hi[k]
        key = int(cl_leaf[l]) if sc[k] else -1 - len(ev)           # clone-cluster number (counted once) or a unique negative number
        idx = np.arange(l, h)
        idx = idx[(nz[idx] == env_code) & (st[idx] == a)]           # niche carriers below the event
        if len(idx):
            ev.append((key, idx))
    full = len({k for k, _ in ev})
    counts = []
    if len(inn) >= N and ev:
        for _ in range(reps):
            m = np.zeros(len(nz), bool)
            m[rs.choice(inn, N, replace=False)] = True
            counts.append(len({k for k, idx in ev if m[idx].any()}))
    elif ev:
        counts = [full]
    return full, (float(np.mean(counts)) if counts else 0.0)

# ============================================================================
# Observed Value and Null for One Reconstructed Character
# ============================================================================

def analyse(job):
    """For one reconstructed character, compute the observed rarefied origins and a null from the shuffled labels, for each (environment, state) row.
    job = (kind, character, rows). Returns one dict per row."""
    kind, ch, rows = job
    tree = dendropy.Tree.get(
        path=f"{R}pastml_work/{CL}_{kind}/{ch}/named.tree_tree_{CL}.nwk",
        schema="newick",
        extract_comment_metadata=True,
        preserve_underscores=True,
    )

    # ---- Number the tips left to right ----
    # rng[node] = (first, end) is the slice of tips below the node.
    leaves = []
    rng = {}

    def walk(n):
        lo = len(leaves)
        if n.is_leaf():
            leaves.append(n.taxon.label)
        else:
            for c in n.child_node_iter():
                walk(c)
        rng[n] = (lo, len(leaves))

    sys.setrecursionlimit(100000)
    walk(tree.seed_node)

    # ---- Per-tip arrays ----
    # pos: position of each tree tip in TM (-1 = no metadata); ok marks tips with metadata;
    # cl_leaf = clone-cluster number per tip; st = observed state per tip.
    pos = np.array([tm_pos.get(t, -1) for t in leaves])
    ok = pos >= 0
    cl_leaf = np.where(ok, clone_code[np.maximum(pos, 0)], -1)
    st = np.array([ST[kind][ch].get(t, np.nan) if t in ST[kind].index else np.nan for t in leaves], float)
    cs = lambda x: np.concatenate([[0], np.cumsum(x)])
    P_ok = cs(ok.astype(int))

    def state(n):
        """Reconstructed state of a node; None when the PastML state is ambiguous (several states separated by '|')."""
        for a in n.annotations:
            if a.name == ch:
                return None if "|" in str(a.value) else int(float(a.value))

    nodes = [(n, state(n.parent_node), state(n)) for n in tree.preorder_node_iter() if n.parent_node is not None]

    # ---- Possible gain events for each state a (0 or 1) ----
    # Branches whose parent is not in a and whose child is in a. The reconstruction is fixed, so this is done once;
    # only the niche labels change between shuffles. S = True when all tips below lie in one clone cluster.
    cands = {}
    for a in (0, 1):
        L, H, S = [], [], []
        for n, ps, c in nodes:
            if ps is None or c is None or ps == a or c != a:
                continue
            lo, hi = rng[n]
            L.append(lo)
            H.append(hi)
            S.append(bool((hi - lo == 1 or np.ptp(cl_leaf[lo:hi]) == 0) and cl_leaf[lo] >= 0))
        cands[a] = (np.array(L, int), np.array(H, int), np.array(S, bool))
    actual = np.where(ok, codes[np.maximum(pos, 0)], -1)        # observed niche code of each tip (-1 = no label)

    # ---- Observed value and null for each (environment, state) row ----
    out = []
    for env, a in rows:
        ec = ncode[env]
        rs = np.random.default_rng(12345)
        full, obs = events_and_counts(cands[a], P_ok, actual, st, cl_leaf, ec, a, rs, REPS_OBS)

        # Null: the same count under each shuffled labelling.
        null = np.empty(len(PERMS))
        rs2 = np.random.default_rng(777)
        for b, pc in enumerate(PERMS):
            _, null[b] = events_and_counts(cands[a], P_ok, np.where(ok, pc[np.maximum(pos, 0)], -1), st, cl_leaf, ec, a, rs2, NREP)[0:2]
        out.append(dict(
            kind=kind,
            char=ch,
            env=env,
            adaptive_state=a,
            origins_full=full,
            rarefied_obs=obs,
            null_mean=float(null.mean()),
            null_p95=float(np.percentile(null, 95)),
            null_max=float(null.max()),
            n_perm=len(null),
            p_value=(1 + int((null >= obs - 1e-9).sum())) / (1 + len(null)),
        ))
    return out

if __name__ == "__main__":
    # ============================================================================
    # Rows to Test
    # ============================================================================

    # From the best-measure table, grouped into one job per character.
    T = pd.read_csv(f"{OUT}/top_derived_genes_origins_maintenance_best_measure.csv")
    jobs = {}
    for _, r in T.iterrows():
        if r.measure == "loss of function":
            jobs.setdefault(("lof", r.unit), []).append((r.env, int(r.lof_adaptive_state)))
        else:
            jobs.setdefault(("pa", r.group), []).append((r.env, int(r.pa_adaptive_state)))
    if os.environ.get("TEST_ONLY"):
        jobs = dict(list(jobs.items())[:int(os.environ["TEST_ONLY"])])

    # ============================================================================
    # Draw the Shuffles and Run the Jobs in Parallel
    # ============================================================================

    # The B shuffles are drawn once (fixed seed).
    rs = np.random.default_rng(2026)
    PERMS = [shuffled(rs) for _ in range(B)]
    with mp.get_context('fork').Pool(WORK) as pool:
        res = pool.map(analyse, [(k, c, rw) for (k, c), rw in jobs.items()], chunksize=1)
    A = pd.DataFrame([x for r in res for x in r]).drop_duplicates(["kind", "char", "env", "adaptive_state"])

    # ============================================================================
    # Attach the Observed Table Values
    # ============================================================================

    # check_diff = difference between the rarefied mean recomputed here and the one in rarefied_origins.csv.
    obs = pd.read_csv(f"{OUT}/rarefied_origins.csv")
    obs["kind"] = np.where(obs.measure == "loss of function", "lof", "pa")
    obs["char"] = np.where(obs.measure == "loss of function", obs.unit, obs.group)
    obs["adaptive_state"] = np.where(obs.measure == "loss of function", obs.lof_adaptive_state, obs.pa_adaptive_state).astype(int)
    M = A.merge(
        obs[["kind", "char", "env", "adaptive_state", "unit", "gene", "measure", "importance", "origins", "rarefied_mean"]]
        .drop_duplicates(["kind", "char", "env", "adaptive_state"]),
        on=["kind", "char", "env", "adaptive_state"],
        how="left",
    )
    M["check_diff"] = (M.rarefied_obs - M.rarefied_mean).abs()

    # ============================================================================
    # Benjamini-Hochberg FDR and Write Output
    # ============================================================================

    # Adjusted q = running minimum, from the largest P downwards, of P x m / rank.
    order = np.argsort(M.p_value.values)
    m = len(M)
    q = np.empty(m)
    run = 1.0
    for rank, i in reversed(list(enumerate(order))):
        run = min(run, M.p_value.values[i] * m / (rank + 1))
        q[i] = run
    M["fdr_bh"] = q
    M.to_csv(f"{OUT}/permutation_null.csv", index=False)
    print(f"rows {m}; observed-vs-table max abs difference in rarefied mean {M.check_diff.max():.3f} (median {M.check_diff.median():.3f}); P < 0.05: {(M.p_value < 0.05).sum()}; FDR < 0.05: {(M.fdr_bh < 0.05).sum()}")
