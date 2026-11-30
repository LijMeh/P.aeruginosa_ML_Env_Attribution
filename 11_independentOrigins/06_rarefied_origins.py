#!/usr/bin/env python3
# ============================================================================
# Rarefied independent origins for the rows of the derived-state table, for one clade
# ============================================================================
# Origins are counted as in 05_top_derived_genes_table.py (reconstructed gains of the adaptive state inside lineages
# >= 80% from the environment; events inside one clone cluster count once), but only carrier tips drawn into a random
# subsample of N niche genomes can reveal an origin: an event counts in a replicate if at least one niche tip below it
# that carries the state is in the subsample. N is the size of the smallest niche of the clade (Clade A: 180, Fecal;
# Clade B: 76, Pediatric CF). 100 replicates per row (fixed seed 12345); the events come from the full reconstruction.
# Reports the mean and the 2.5/97.5 percentiles.
#
# Inputs (under 00_data/):
#   Independent_Origins/Clade<X>/origins/top_derived_genes_origins_maintenance_best_measure.csv
#                                       rows and adaptive states
#   Independent_Origins/Clade<X>/{pastml_work,inputs}/
#                                       PastML reconstructions, tip metadata, tip states
# Outputs (same origins folder):
#   rarefied_origins_raw.csv
#   rarefied_origins.csv
# Environment variable: ENV_ATTRIBUTION_DATA.
# Run from the repository root (8 worker processes):
#   python 11_independentOrigins/06_rarefied_origins.py [clade A|B, default A] [rarefaction size N, default 180]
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
from multiprocessing import Pool

# ============================================================================
# Settings and Paths
# ============================================================================

DATA_ROOT = Path(os.environ.get("ENV_ATTRIBUTION_DATA", ".")) / "00_data"
CL = sys.argv[1] if len(sys.argv) > 1 else "A"
N = int(sys.argv[2]) if len(sys.argv) > 2 else 180   # clade and rarefaction size
R = str(DATA_ROOT / "Independent_Origins" / f"Clade{CL}") + "/"
OUT = R + "origins"

# FR = minimum share of labelled tips from the environment for an event to count as in the niche;
# REPS = rarefaction replicates per row.
FR = .8
REPS = 100

# ============================================================================
# Load Tip Metadata and Per-Tip Character States
# ============================================================================

# As in 05_top_derived_genes_table.py.
TM = pd.read_csv(R + f"inputs/tip_metadata_{CL}.csv", dtype=str).set_index("id")
cl_id = {c: i for i, c in enumerate(TM.Clone_Cluster.unique())}
ST = {k: pd.read_csv(R + f"inputs/character_states_{k}_{CL}.csv").set_index("id") for k in ("pa", "lof")}

# ============================================================================
# Rarefied Origins for One Reconstructed Character
# ============================================================================

def analyse(job):
    """For one reconstructed character, find the in-niche events and count how many origins remain visible in random subsamples of N niche tips.
    job = (kind, character, rows) with rows a list of (environment, adaptive state). Returns one dict per row."""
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

    # ---- Per-tip arrays in tree order ----
    # ok = tip has metadata; niche = environment label; st = observed state (NaN if missing);
    # cl = clone-cluster number (-1 if unknown).
    ok = np.array([t in TM.index for t in leaves])
    niche = np.array([TM.Niche.get(t, "") for t in leaves])
    st = np.array([ST[kind][ch].get(t, np.nan) if t in ST[kind].index else np.nan for t in leaves], float)
    cl = np.array([cl_id.get(TM.Clone_Cluster.get(t, ""), -1) for t in leaves])

    # cs: prefix sums, so counts of tips below any node are differences of two entries.
    cs = lambda a: np.concatenate([[0], np.cumsum(a)])
    P_ok = cs(ok.astype(int))

    def state(n):
        """Reconstructed state of a node; None when the PastML state is ambiguous (several states separated by '|')."""
        for a in n.annotations:
            if a.name == ch:
                return None if "|" in str(a.value) else int(float(a.value))

    nodes = [(n, state(n.parent_node), state(n)) for n in tree.preorder_node_iter() if n.parent_node is not None]

    # ---- Events, full and rarefied origins for each (environment, adaptive state) row ----
    out = []
    for env, a in rows:
        P_env = cs((niche == env).astype(int))
        ev = []
        inn = np.where(niche == env)[0]              # positions of the niche tips
        rs = np.random.default_rng(12345)            # fixed seed: the same subsamples for every row
        for n, ps, c in nodes:
            # Event: parent not adaptive, child adaptive (unambiguous), and the lineage is >= FR from the environment.
            if ps is None or c is None or ps == a or c != a:
                continue
            lo, hi = rng[n]
            nt = P_ok[hi] - P_ok[lo]
            if nt == 0 or (P_env[hi] - P_env[lo]) / nt < FR:
                continue

            # key = clone-cluster number when the event lies within one cluster (so it counts once),
            # else a unique negative number.
            key = int(cl[lo]) if (hi - lo == 1 or np.ptp(cl[lo:hi]) == 0) and cl[lo] >= 0 else -1 - len(ev)

            # idx = niche tips below the event that carry the adaptive state; only these can reveal the event
            # in a subsample.
            idx = np.arange(lo, hi)
            idx = idx[(niche[idx] == env) & (st[idx] == a)]
            if len(idx):
                ev.append((key, idx))
        full = len({k for k, _ in ev})               # origins counted on all niche tips
        counts = []
        if len(inn) >= N and ev:
            # Each replicate draws N niche tips without replacement and counts the origins with at least one
            # drawn carrier.
            for _ in range(REPS):
                m = np.zeros(len(leaves), bool)
                m[rs.choice(inn, N, replace=False)] = True
                counts.append(len({k for k, idx in ev if m[idx].any()}))
        elif ev:
            counts = [full]                          # niche not larger than N: no subsampling
        counts = np.array(counts) if counts else np.array([0])
        out.append(dict(
            kind=kind,
            char=ch,
            env=env,
            adaptive_state=a,
            niche_tips=len(inn),
            origins_full=full,
            rarefied_mean=float(counts.mean()),
            rarefied_p2_5=float(np.percentile(counts, 2.5)),
            rarefied_p97_5=float(np.percentile(counts, 97.5)),
            rarefied_n=N,
        ))
    return out

if __name__ == "__main__":
    # ============================================================================
    # Jobs and Rarefaction
    # ============================================================================

    # One job per character (loss-of-function or presence/absence), all environments of a character together.
    T = pd.read_csv(f"{OUT}/top_derived_genes_origins_maintenance_best_measure.csv")
    jobs = {}
    for _, r in T.iterrows():
        if r.measure == "loss of function":
            jobs.setdefault(("lof", r.unit), []).append((r.env, int(r.lof_adaptive_state)))
        else:
            jobs.setdefault(("pa", r.group), []).append((r.env, int(r.pa_adaptive_state)))
    with Pool(8) as pool:
        res = pool.map(analyse, [(k, c, rw) for (k, c), rw in jobs.items()], chunksize=1)
    A = pd.DataFrame([x for r in res for x in r])
    A["kind_key"] = A.kind
    A.to_csv(f"{OUT}/rarefied_origins_raw.csv", index=False)

    # ============================================================================
    # Merge the Rarefied Counts onto the Table Rows
    # ============================================================================

    T["kind"] = np.where(T.measure == "loss of function", "lof", "pa")
    T["char"] = np.where(T.measure == "loss of function", T.unit, T.group)
    T["adaptive_state"] = np.where(T.measure == "loss of function", T.lof_adaptive_state, T.pa_adaptive_state).astype(int)
    M = T.merge(
        A[["kind", "char", "env", "adaptive_state", "origins_full", "rarefied_mean", "rarefied_p2_5", "rarefied_p97_5", "rarefied_n"]],
        on=["kind", "char", "env", "adaptive_state"],
        how="left",
    ).drop_duplicates(["env", "group", "unit", "measure", "importance", "adaptive_state"])
    M.to_csv(f"{OUT}/rarefied_origins.csv", index=False)

    # Per environment: raw origins (median over rows), origins recomputed here on all niche tips (origins_full),
    # and the rarefied median.
    print(
        M.groupby("env")
        .agg(
            niche=("niche_tips", "first"),
            raw_median=("origins", "median"),
            full_check=("origins_full", "median"),
            rarefied_median=("rarefied_mean", "median"),
        )
        .round(1)
        .to_string()
    )
