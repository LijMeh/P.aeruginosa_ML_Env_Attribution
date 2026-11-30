#!/usr/bin/env python3
# ============================================================================
# Control niches for independent origins and maintenance, for one clade
# ============================================================================
# For each top derived-state gene row (linked niche; adaptive state s; rows from
# top_derived_genes_origins_maintenance_best_measure.csv) the same state s is evaluated in ALL nine niches with the same
# event definition as in 05/06 (reconstructed gains of s inside lineages >= 80% from the niche, clone-cluster
# collapsed): prevalence of s in the niche, raw origins, origins rarefied to N genomes (100 draws; an origin counts if
# a carrier tip below it is drawn), origins per carrier, and maintenance (origins with >= 5 tips; calculable with >= 3
# such origins).
#
# Niche role for a gene: 'linked' = the niche of the row; 'shared' = the SHAP analysis also links the SAME state in
# that niche (importance >= 0.001; for example the other chronic-lung niches for mucA loss); 'control' = no SHAP link
# there (importance < 0.001) or the SHAP links the OPPOSITE state. Only 'control' niches form the baseline.
#
# Inputs (under 00_data/):
#   Independent_Origins/Clade<X>/origins/top_derived_genes_origins_maintenance_best_measure.csv
#   Independent_Origins/Clade<X>/{pastml_work,inputs}/
# Outputs (same origins folder):
#   control_niches_long.csv             row x niche
#   control_niches_summary_per_gene.csv
#   CONTROL_NICHES_SUMMARY.md           paired comparison across genes: sign test and Wilcoxon signed-rank test of linked
#                                       versus control-niche rarefied origins
# Environment variable: ENV_ATTRIBUTION_DATA. Requires scipy.
# Run from the repository root (8 worker processes):
#   python 11_independentOrigins/10_control_niches.py [clade A|B, default A] [rarefaction size, default 180 for A and 76 for B]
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
N = int(sys.argv[2]) if len(sys.argv) > 2 else (180 if CL == "A" else 76)   # rarefaction size = smallest niche of the clade
R = str(DATA_ROOT / "Independent_Origins" / f"Clade{CL}") + "/"
OUT = R + "origins"

# FR = minimum share of labelled tips from the niche for an event to count as in the niche;
# MINT = minimum tips for maintenance;
# REPS = rarefaction draws.
FR = .8
MINT = 5
REPS = 100

# ============================================================================
# Load Tip Metadata and Per-Tip Character States
# ============================================================================

# As in 05_top_derived_genes_table.py; ENVS = all niches of the clade.
TM = pd.read_csv(R + f"inputs/tip_metadata_{CL}.csv", dtype=str).set_index("id")
cl_id = {c: i for i, c in enumerate(TM.Clone_Cluster.unique())}
ENVS = sorted(TM.Niche.unique())
ST = {k: pd.read_csv(R + f"inputs/character_states_{k}_{CL}.csv").set_index("id") for k in ("pa", "lof")}

# ============================================================================
# Evaluate One Character in One Fixed State in Every Niche
# ============================================================================

def analyse(job):
    """Evaluate one character in one fixed state in every niche: prevalence, raw and rarefied origins, origins per carrier and maintenance.
    job = (kind, character, state). Returns one dict per niche."""
    kind, ch, state = job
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

    # cs: prefix sums; P_a counts the tips in the evaluated state below any node.
    cs = lambda a: np.concatenate([[0], np.cumsum(a)])
    P_ok = cs(ok.astype(int))
    P_a = cs((st == state).astype(int))

    def sta(n):
        """Reconstructed state of a node; None when the PastML state is ambiguous (several states separated by '|')."""
        for a in n.annotations:
            if a.name == ch:
                return None if "|" in str(a.value) else int(float(a.value))

    nodes = [(n, sta(n.parent_node), sta(n)) for n in tree.preorder_node_iter() if n.parent_node is not None]

    # ---- Evaluate every niche ----
    out = []
    for env in ENVS:
        P_env = cs((niche == env).astype(int))
        inn = np.where(niche == env)[0]
        ev = []
        rs = np.random.default_rng(12345)
        for n, ps, c in nodes:
            # Event: parent not in the state, child in the state (unambiguous), and the lineage is >= FR from this niche.
            if ps is None or c is None or ps == state or c != state:
                continue
            lo, hi = rng[n]
            nt = P_ok[hi] - P_ok[lo]
            if nt == 0 or (P_env[hi] - P_env[lo]) / nt < FR:
                continue

            # key = clone-cluster number when the event lies within one cluster (counted once),
            # else a unique negative number.
            key = int(cl[lo]) if (hi - lo == 1 or np.ptp(cl[lo:hi]) == 0) and cl[lo] >= 0 else -1 - len(ev)
            idx = np.arange(lo, hi)
            ci = idx[(niche[idx] == env) & (st[idx] == state)]       # niche carriers below the event

            # Event record: (labelled tips below, tips below in the state, origin key, niche carrier positions).
            ev.append((int(nt), int(P_a[hi] - P_a[lo]), key, ci))
        carr = int(((niche == env) & (st == state)).sum())
        tot = len(inn)
        outside = ok & (niche != env)
        pout = float(((st == state) & outside).sum() / max(outside.sum(), 1))      # prevalence of the state outside this niche
        full = len({e[2] for e in ev})                                              # raw independent origins
        big = [e for e in ev if e[0] >= MINT]                                       # events with >= MINT tips
        keep = sum(e[1] for e in big)
        tips = sum(e[0] for e in big)
        cnt = []
        if tot >= N and ev:
            # Rarefaction: draw N niche tips; an origin counts when a carrier below it is drawn.
            for _ in range(REPS):
                m = np.zeros(len(leaves), bool)
                m[rs.choice(inn, N, replace=False)] = True
                cnt.append(len({e[2] for e in ev if len(e[3]) and m[e[3]].any()}))

        # Niches smaller than N have no rarefied value (NaN).
        cnt = np.array(cnt) if cnt else (np.array([0.0]) if tot >= N else np.array([np.nan]))
        out.append(dict(
            kind=kind,
            char=ch,
            state=state,
            niche=env,
            niche_tips=tot,
            carriers=carr,
            prevalence=carr / max(tot, 1),
            prevalence_outside=pout,
            origins=full,
            origins_per_carrier=full / carr if carr else np.nan,
            origins_5plus=len(big),
            maintained=keep / tips if tips else np.nan,
            rarefied_mean=float(np.nanmean(cnt)) if tot >= N else np.nan,
            rarefied_lo=float(np.nanpercentile(cnt, 2.5)) if tot >= N else np.nan,
            rarefied_hi=float(np.nanpercentile(cnt, 97.5)) if tot >= N else np.nan,
        ))
    return out

if __name__ == "__main__":
    # ============================================================================
    # Rows to Evaluate
    # ============================================================================

    # Each top gene row with its adaptive state, and the SHAP direction of the gene in every environment.
    T = pd.read_csv(f"{OUT}/top_derived_genes_origins_maintenance_best_measure.csv")
    Dpa = pd.read_csv(R + f"inputs/directions_pa_{CL}.csv")
    Dl = pd.read_csv(R + f"inputs/directions_lof_{CL}.csv")
    rows = []
    for _, r in T.iterrows():
        lof = r.measure == "loss of function"
        ch = r.unit if lof else r.group
        kind = "lof" if lof else "pa"
        s = int(r.lof_adaptive_state if lof else r.pa_adaptive_state)
        D = (
            Dl[Dl.unit == ch].rename(columns={"adaptive_lof": "a"})
            if lof
            else Dpa[Dpa.gene == ch].rename(columns={"adaptive_pa": "a"})
        ).set_index("Env")

        # dir: environment -> (adaptive state, importance) from the SHAP analysis
        rows.append(dict(
            kind=kind,
            char=ch,
            state=s,
            linked=r.env,
            gene=r.gene,
            importance=r.importance,
            measure=r.measure,
            dir={e: (int(D.loc[e, "a"]), float(D.loc[e, "importance"])) for e in D.index},
        ))
    jobs = sorted({(x["kind"], x["char"], x["state"]) for x in rows})
    with Pool(8) as pool:
        res = pool.map(analyse, jobs, chunksize=1)
    A = pd.DataFrame([x for r in res for x in r])

    # ============================================================================
    # Long Table: One Row per Gene Row x Niche, with the Niche Role
    # ============================================================================

    L = []
    for x in rows:
        a = A[(A.kind == x["kind"]) & (A.char == x["char"]) & (A.state == x["state"])].copy()
        a["gene"] = x["gene"]
        a["linked_niche"] = x["linked"]
        a["importance_linked"] = x["importance"]
        a["measure"] = x["measure"]

        def role(e):
            """linked = the row's niche; shared = SHAP links the same state there (importance >= 0.001); otherwise control."""
            if e == x["linked"]:
                return "linked"
            d = x["dir"].get(e)
            if d is None or d[1] < 0.001:
                return "control"
            return "shared" if d[0] == x["state"] else "control"

        a["role"] = a.niche.map(role)
        a["control_reason"] = a.niche.map(
            lambda e: "" if role(e) != "control" else ("no SHAP link" if (x["dir"].get(e) is None or x["dir"][e][1] < 0.001) else "opposite state linked")
        )
        L.append(a)
    L = pd.concat(L, ignore_index=True)
    L.to_csv(f"{OUT}/control_niches_long.csv", index=False)

    # ============================================================================
    # Per Gene Row: Linked Niche against the Control Niches Only
    # ============================================================================

    S = []
    for (g, ln, ms), a in L.groupby(["gene", "linked_niche", "measure"], sort=False):
        lk = a[a.role == "linked"].iloc[0]
        c = a[(a.role == "control") & a.rarefied_mean.notna()]                     # control niches large enough to be rarefied
        cm = c[c.maintained.notna() & (c.origins_5plus >= 3)]                      # control niches where maintenance is calculable
        S.append(dict(
            gene=g,
            linked_niche=ln,
            measure=ms,
            importance=lk.importance_linked,
            linked_prevalence=lk.prevalence,
            linked_origins_rarefied=lk.rarefied_mean,
            linked_origins_per_carrier=lk.origins_per_carrier,
            linked_maintained=lk.maintained if lk.origins_5plus >= 3 else np.nan,
            n_control_niches=len(c),
            control_prevalence_median=c.prevalence.median() if len(c) else np.nan,
            control_origins_rarefied_median=c.rarefied_mean.median() if len(c) else np.nan,
            control_origins_rarefied_max=c.rarefied_mean.max() if len(c) else np.nan,
            control_origins_per_carrier_median=c.origins_per_carrier.median() if len(c) else np.nan,
            n_control_maintenance_testable=len(cm),
            control_maintained_median=cm.maintained.median() if len(cm) else np.nan,
            linked_above_all_controls=bool(len(c) and lk.rarefied_mean > c.rarefied_mean.max()),
            linked_above_control_median=bool(len(c) and lk.rarefied_mean > c.rarefied_mean.median()),
        ))
    S = pd.DataFrame(S)
    S.to_csv(f"{OUT}/control_niches_summary_per_gene.csv", index=False)

    # ============================================================================
    # Paired Tests across Gene Rows
    # ============================================================================

    # Rows with >= 3 control niches: linked rarefied origins minus the control median.
    from scipy.stats import wilcoxon, binomtest
    ok = S[S.n_control_niches >= 3]
    d = (ok.linked_origins_rarefied - ok.control_origins_rarefied_median)
    nz = d[d != 0]                                           # ties are dropped from both tests
    w = wilcoxon(nz).pvalue if len(nz) >= 6 else np.nan
    bt = binomtest(int((d > 0).sum()), int((d != 0).sum()), .5).pvalue if (d != 0).sum() else np.nan
    mk = S.dropna(subset=["linked_maintained", "control_maintained_median"])
    dm = mk.linked_maintained - mk.control_maintained_median

    # ============================================================================
    # Markdown Summary
    # ============================================================================

    Lm = [
        f"# Control niches for the top derived-state genes, Clade {CL} (auto-generated; rarefied to {N} genomes)",
        "",
        "Control niche = a niche where the SHAP does not link the same state (no link, or the opposite state); 'shared' niches (same state linked, e.g. other chronic-lung niches for mucA loss) are excluded. See `11_independentOrigins/10_control_niches.py`.",
        "",
        f"- Gene rows with at least 3 testable control niches: {len(ok)} of {len(S)}.",
        f"- Linked-niche rarefied origins above the median of the control niches: {int((d > 0).sum())} of {len(d)} rows (ties {int((d == 0).sum())}); sign test p = {bt:.3g}; Wilcoxon signed-rank p = {w:.3g}. Above the maximum of all control niches: {int(ok.linked_above_all_controls.sum())} rows.",
        f"- Median over rows: linked niche {ok.linked_origins_rarefied.median():.1f} rarefied origins against {ok.control_origins_rarefied_median.median():.1f} in the control niches (prevalence of the state {ok.linked_prevalence.median():.1%} against {ok.control_prevalence_median.median():.1%}; origins per carrier {ok.linked_origins_per_carrier.median():.2f} against {ok.control_origins_per_carrier_median.median():.2f}).",
        f"- Maintenance testable in the linked niche and at least one control niche: {len(mk)} rows; linked {mk.linked_maintained.median() if len(mk) else float('nan'):.0%} against {mk.control_maintained_median.median() if len(mk) else float('nan'):.0%} (median); linked higher in {int((dm > 0).sum())} of {len(dm)}.",
        "",
        "Caveat: genes are not independent (for example mexA, mexB and mexZ co-occur) and the genes were chosen because they are linked to the niche, so the prevalence difference is partly built in; origins per carrier and the origin counts at equal sample size are the more informative columns.",
        "",
        "## mucA rows",
        "",
        "| Linked niche | State | Linked: rarefied origins (prevalence) | Control niches (n) | Control rarefied origins, median (max) | Control prevalence, median | Maintenance linked / control |",
        "|---|---|---|---|---|---|---|",
    ]
    for _, r in S[S.gene.str.startswith("mucA")].iterrows():
        Lm.append(
            f"| {r.linked_niche} | {r.measure} | {r.linked_origins_rarefied:.1f} ({r.linked_prevalence:.0%}) | {r.n_control_niches} | {r.control_origins_rarefied_median:.1f} ({r.control_origins_rarefied_max:.1f}) | {r.control_prevalence_median:.1%} | {'n/a' if pd.isna(r.linked_maintained) else format(r.linked_maintained, '.0%')} / {'n/a (%d testable)' % r.n_control_maintenance_testable if pd.isna(r.control_maintained_median) else format(r.control_maintained_median, '.0%')} |"
        )
    open(f"{OUT}/CONTROL_NICHES_SUMMARY.md", "w").write("\n".join(Lm) + "\n")
    print("\n".join(Lm[:12]))
