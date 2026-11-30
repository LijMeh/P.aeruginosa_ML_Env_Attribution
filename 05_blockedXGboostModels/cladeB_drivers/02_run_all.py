#!/usr/bin/env python3
# ============================================================================
# Clade B: run all blocked models in parallel
# ============================================================================
# Runs all blocked models of the chosen rounds in parallel (one process per model).
# Total threads = P x T. A model is done when <out-root>/<round>/holdout_stats_<genomovar>.csv exists; finished models
# are skipped on restart; a failed model is retried once.
#
# Default out-root: 00_data/Blocked_Models/CladeB
# Logs:             <out-root>/<round>/logs/<genomovar>.log
# Progress:         00_data/Blocked_Cross_Results/CladeB/run_progress.log
# Environment: ENV_ATTRIBUTION_DATA = directory that contains 00_data/
# Run from the repository root:
#   python 05_blockedXGboostModels/cladeB_drivers/02_run_all.py --processes P --threads T [--rounds r1,r2,...] [--limit N] [--out-root DIR]
# ============================================================================

# ============================================================================
# Import Libraries
# ============================================================================
import argparse
import subprocess
import sys
import time
import threading
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import clade_b_common as C

# ============================================================================
# Parse Arguments and List the Jobs
# ============================================================================
ap = argparse.ArgumentParser()
ap.add_argument("--processes", type=int, required=True)
ap.add_argument("--threads", type=int, required=True)
ap.add_argument("--rounds", default="")
ap.add_argument("--limit", type=int, default=0)
ap.add_argument("--out-root", default=str(C.OUT))
a = ap.parse_args()

rounds = a.rounds.split(",") if a.rounds else C.ROUND_NAMES
out_root = Path(a.out_root)

# One job per (round, genomovar) that has no completion marker yet
jobs = []
for r in rounds:
    for g in C.round_genomovars(r):
        if not (out_root / r / f"holdout_stats_{g}.csv").exists():
            jobs.append((r, g))
if a.limit:
    jobs = jobs[:a.limit]

# ============================================================================
# Run the Jobs
# ============================================================================
print(f"{len(jobs)} models to run, {a.processes} processes x {a.threads} threads", flush=True)
done = [0]
lock = threading.Lock()
t0 = time.time()
C.RESULTS.mkdir(parents=True, exist_ok=True)
prog = open(C.RESULTS / "run_progress.log", "a")


# Run one model in a subprocess (01_run_one.py), retrying once if it did not produce its completion marker
def run(job):
    r, g = job
    (out_root / r / "logs").mkdir(parents=True, exist_ok=True)
    log = out_root / r / "logs" / f"{g}.log"
    for attempt in (1, 2):
        s = time.time()
        with open(log, "a") as fh:
            rc = subprocess.run(
                [sys.executable, "-W", "ignore", str(Path(__file__).resolve().parent / "01_run_one.py"),
                 r, g, str(a.threads), str(out_root)],
                stdout=fh,
                stderr=subprocess.STDOUT,
            ).returncode
        ok = (out_root / r / f"holdout_stats_{g}.csv").exists()
        with lock:
            done[0] += ok
            msg = (f"{time.strftime('%H:%M:%S')} {r} {g} attempt {attempt} rc {rc} ok {ok} {time.time()-s:.0f}s"
                   f" | done {done[0]}/{len(jobs)} | elapsed {time.time()-t0:.0f}s")
            print(msg, flush=True)
            prog.write(msg + "\n")
            prog.flush()
        if ok:
            return


with ThreadPoolExecutor(a.processes) as ex:
    list(ex.map(run, jobs))
print("all done", done[0], "of", len(jobs), flush=True)
