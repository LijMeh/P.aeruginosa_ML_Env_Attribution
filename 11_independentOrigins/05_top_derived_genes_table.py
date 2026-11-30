#!/usr/bin/env python3
# ============================================================================
# Independent origins and maintenance of the top environment-linked gene states, for one clade
# ============================================================================
# Rows: only gene x environment rows where the adaptive state is a DERIVED change, i.e. the minority state across all
# tips of the clade (overall prevalence below 50%; 30 to 50% flagged borderline), ranked by importance within that set
# (top 10 per environment). Gain of a gene, loss of a gene or a broken gene counts; presence of a historically common
# gene does not. Importance >= 0.001 (mean |SHAP|) among the model's presence/absence features.
# The adaptive state is the state that the SHAP analysis links to the environment (presence or absence; for genes with
# mutation calls and absence expected, also loss of function).
#
# Definitions. Event = a branch (terminal branches included) whose parent is reconstructed NOT adaptive and whose child
# is reconstructed adaptive (unambiguous PastML states only). An event is in the niche when >= 80% of the labelled tips
# below it are from the environment. Independent origins = events inside one clone cluster counted once, plus one per
# event spanning several clusters. Maintained = for events with >= 5 tips, the share of those tips that carry the
# adaptive state. 'Calculable' = at least 20 niche tips carry the adaptive state and at least 3 origins have 5 or more
# tips.
#
# Inputs (under 00_data/):
#   Independent_Origins/Clade<X>/pastml_work/<X>_{pa,lof}/<character>/named.tree_tree_<X>.nwk
#                                       PastML reconstructions (external step, see reconstruction/run_pastml.sh)
#   Independent_Origins/Clade<X>/inputs/{tip_metadata_<X>, character_states_{pa,lof}_<X>, directions_{pa,lof}_<X>}.csv
#                                       (written by reconstruction/01_prepare_inputs.py)
#   Reference_Genes/Clade<X>/gene_names.csv
#                                       display names; column display_name is used when present
# Outputs:
#   Independent_Origins/Clade<X>/origins/top_derived_genes_origins_maintenance.csv
# Environment variable: ENV_ATTRIBUTION_DATA (directory containing 00_data).
# Requires: dendropy, numpy, pandas.
# Run from the repository root (8 worker processes; ENV_ATTRIBUTION_DATA set):
#   python 11_independentOrigins/05_top_derived_genes_table.py [clade A|B, default A]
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
CL = sys.argv[1] if len(sys.argv) > 1 else "A"   # clade (default A)
R = str(DATA_ROOT / "Independent_Origins" / f"Clade{CL}") + "/"
OUT = R + "origins"
os.makedirs(OUT, exist_ok=True)

# FR = minimum share of labelled tips from the environment for an event to count as in the niche;
# MINT = minimum tips for an event to be assessed for maintenance;
# TOP = number of rows kept per environment.
FR = .8
MINT = 5
TOP = 10

# ============================================================================
# Load Tip Metadata and Per-Tip Character States
# ============================================================================

# TM: one row per tip (id), with Niche and Clone_Cluster; cl_id numbers the clone clusters.
TM = pd.read_csv(R + f"inputs/tip_metadata_{CL}.csv", dtype=str).set_index("id")
cl_id = {c: i for i, c in enumerate(TM.Clone_Cluster.unique())}

# ST[kind]: tip x character table of 0/1 states; "pa" = gene presence/absence, "lof" = loss of function.
ST = {k: pd.read_csv(R + f"inputs/character_states_{k}_{CL}.csv").set_index("id") for k in ("pa", "lof")}

# ============================================================================
# Count Events and Origins for One Reconstructed Character
# ============================================================================

def analyse(job):
    """Count events (gains of the adaptive state inside niche lineages) for one reconstructed character.
    job = (kind, character, rows) with rows a list of (environment, adaptive state). Returns one dict per row."""
    kind, ch, rows = job   # rows: list of (env, adaptive_state)
    tree = dendropy.Tree.get(
        path=f"{R}pastml_work/{CL}_{kind}/{ch}/named.tree_tree_{CL}.nwk",
        schema="newick",
        extract_comment_metadata=True,
        preserve_underscores=True,
    )

    # ---- Number the tips left to right ----
    # rng[node] = (first, end) is the slice of tips below the node, so any clade is a contiguous range.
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

    # cs: prefix sums, so the number of tips with a property below any node is a difference of two entries.
    cs = lambda a: np.concatenate([[0], np.cumsum(a)])
    P_ok = cs(ok.astype(int))

    def state(n):
        """Reconstructed state of a node; None when the PastML state is ambiguous (several states separated by '|')."""
        for a in n.annotations:
            if a.name == ch:
                return None if "|" in str(a.value) else int(float(a.value))

    # One entry per branch: (child node, parent state, child state).
    nodes = [(n, state(n.parent_node), state(n)) for n in tree.preorder_node_iter() if n.parent_node is not None]

    # ---- Events and origins for each (environment, adaptive state) row ----
    out = []
    for env, a in rows:
        P_env = cs((niche == env).astype(int))
        P_a = cs((st == a).astype(int))
        ev = []
        for n, ps, c in nodes:
            # Event: parent reconstructed not adaptive, child reconstructed adaptive (both unambiguous).
            if ps is None or c is None or ps == a or c != a:
                continue
            lo, hi = rng[n]
            nt = P_ok[hi] - P_ok[lo]

            # In the niche: at least FR of the labelled tips below the branch are from the environment.
            if nt == 0 or (P_env[hi] - P_env[lo]) / nt < FR:
                continue

            # key identifies the origin: the clone cluster when all tips below lie in one cluster
            # (so such events count once), else a unique negative number.
            key = int(cl[lo]) if (hi - lo == 1 or np.ptp(cl[lo:hi]) == 0) and cl[lo] >= 0 else -1 - len(ev)

            # keep = tips below the event that carry the adaptive state (used for maintenance).
            ev.append((nt, P_a[hi] - P_a[lo], key))
        e = pd.DataFrame(ev, columns=["tips", "keep", "key"])
        big = e[e.tips >= MINT] if len(e) else e
        inn = (niche == env)
        carr = int(((st == a) & inn).sum())                     # niche tips carrying the adaptive state
        out_car = int(((st == a) & ~inn & ok).sum())            # carriers outside the niche
        out.append(dict(
            kind=kind,
            char=ch,
            env=env,
            adaptive_state=a,
            niche_tips=int(inn.sum()),
            niche_carriers=carr,
            prevalence_in_niche=carr / max(inn.sum(), 1),
            prevalence_outside=out_car / max((ok & ~inn).sum(), 1),
            events_in_niche=len(e),
            independent_origins=int(e.key.nunique()) if len(e) else 0,
            single_tip_origins=int((e.tips == 1).sum()) if len(e) else 0,
            origins_5plus_tips=len(big),
            maintained_pooled=float(big.keep.sum() / big.tips.sum()) if len(big) else np.nan,
            origins_all_tips_keep=int((big.keep == big.tips).sum()) if len(big) else 0,
        ))
    return out

if __name__ == "__main__":
    # ============================================================================
    # Direction Tables: Adaptive State of Each Gene x Environment Row
    # ============================================================================

    names = pd.read_csv(DATA_ROOT / "Reference_Genes" / f"Clade{CL}" / "gene_names.csv")
    lab = names.drop_duplicates("gene").set_index("gene").display_name.to_dict() if "display_name" in names else {}
    Dpa = pd.read_csv(R + f"inputs/directions_pa_{CL}.csv")
    Dl = pd.read_csv(R + f"inputs/directions_lof_{CL}.csv")
    okt = TM.index

    def overall(kind, ch, a):
        """Share of tips of the clade (with metadata and a state) that are in state a for character ch."""
        v = ST[kind].loc[ST[kind].index.intersection(okt), ch].dropna()
        return float((v == a).mean())

    # ============================================================================
    # Choose the Adaptive State of Each Row and Its Overall Prevalence
    # ============================================================================

    # Loss of function is used instead of absence only when absence is expected, the loss-of-function direction is
    # also adaptive, and at least 20 tips carry a loss of function.
    recs = []
    for _, r in Dpa.iterrows():
        l = Dl[(Dl.unit == r.unit) & (Dl.Env == r.Env)]
        a_pa = int(r.adaptive_pa)
        use_lof = bool(
            len(l)
            and r.unit in ST["lof"].columns
            and a_pa == 0
            and int(l.adaptive_lof.iloc[0]) == 1
            and (ST["lof"][r.unit] == 1).sum() >= 20
        )
        ov = overall("lof", r.unit, 1) if use_lof else overall("pa", r.gene, a_pa)
        recs.append(dict(r, use_lof=use_lof, overall_prevalence=ov))

    # Derived = adaptive state is the minority state (< 50% of tips); 30-50% is flagged as borderline.
    # Top TOP rows per environment by importance.
    P = pd.DataFrame(recs)
    derived = P[P.overall_prevalence < 0.5].copy()
    derived["borderline"] = derived.overall_prevalence >= 0.3
    top = derived.sort_values("importance", ascending=False).groupby("Env").head(TOP)
    print("rows in the direction table:", len(P), "; with a derived adaptive state:", len(derived), "; top selected:", len(top))

    # ============================================================================
    # Run the Reconstruction Analysis
    # ============================================================================

    # One job per character (all environments of a character in one job).
    jobs = {}
    for _, r in top.iterrows():
        jobs.setdefault(("pa", r.gene), []).append((r.Env, int(r.adaptive_pa)))
        l = Dl[(Dl.unit == r.unit) & (Dl.Env == r.Env)]
        if len(l) and r.unit in ST["lof"].columns:
            jobs.setdefault(("lof", r.unit), []).append((r.Env, int(l.adaptive_lof.iloc[0])))
    with Pool(8) as pool:
        res = pool.map(analyse, [(k, c, rw) for (k, c), rw in jobs.items()], chunksize=1)
    A = pd.DataFrame([x for r in res for x in r])

    # ============================================================================
    # Assemble and Write the Output Table
    # ============================================================================

    # Presence/absence (pa_) and loss-of-function (lof_) results side by side.
    gm = top.set_index(["gene", "Env"])
    rows = []
    for _, r in top.iterrows():
        d = {
            "overall_prevalence": round(r.overall_prevalence, 3),
            "borderline_30_50": bool(r.borderline),
            "measure": "loss of function" if r.use_lof else ("gene absent" if r.adaptive_pa == 0 else "gene present"),
            "env": r.Env,
            "gene": lab.get(r.gene, r.gene),
            "unit": r.unit,
            "group": r.gene,
            "importance": round(r.importance, 3),
            "model_direction": "presence expected" if r.adaptive_pa == 1 else "absence expected",
        }
        for kind, ch, pre in (("pa", r.gene, "pa_"), ("lof", r.unit, "lof_")):
            m = A[(A.kind == kind) & (A.char == ch) & (A.env == r.Env)]
            if len(m):
                d.update({
                    pre + k: v
                    for k, v in m.iloc[0].items()
                    if k in (
                        "adaptive_state",
                        "niche_carriers",
                        "prevalence_in_niche",
                        "prevalence_outside",
                        "independent_origins",
                        "single_tip_origins",
                        "origins_5plus_tips",
                        "maintained_pooled",
                        "origins_all_tips_keep",
                    )
                })
        rows.append(d)
    T = pd.DataFrame(rows)

    # Maintenance is calculable when >= 20 niche tips carry the state and >= 3 origins have 5 or more tips.
    T["pa_calculable"] = (T.pa_niche_carriers >= 20) & (T.pa_origins_5plus_tips >= 3)
    T["lof_calculable"] = (T.lof_niche_carriers >= 20) & (T.lof_origins_5plus_tips >= 3)
    T.to_csv(f"{OUT}/top_derived_genes_origins_maintenance.csv", index=False)
    print(
        len(T), "rows;",
        int(T.pa_calculable.sum()), "calculable (presence/absence);",
        int(T.lof_calculable.sum()), "calculable (loss of function)",
    )
