#!/usr/bin/env python3
"""Review 2 (2026-11-30): choose the plain-splitting configuration per case from the tuning runs (pilot seeds 101-105)
and write the evaluation job list (seeds 1-20).

Rule, fixed before the runs: among the configurations whose five pilot runs all completed, take the cheapest (mean
wall time) with pilot relative RMSE <= 0.1; if there is none, take the one with the smallest pilot relative RMSE and
mark the case "target not attained". The tuning time of all configurations is reported separately and charged to
splitting in the comparison.

Usage (from experiments/): python3 analysis/r2_select.py [../results/pc_r2]
"""
import collections
import csv
import math
import os
import re
import sys

OUT = sys.argv[1] if len(sys.argv) > 1 else "../results/pc_r2"
EPS = 0.1
PILOT = set(range(101, 106))


def casedir(case):
    return "cases_big" if "_d500_" in case else "cases"


runs = collections.defaultdict(list)   # (case, N, k) -> [(relerr, time)]
cases = set()
for r in csv.reader(open(os.path.join(OUT, "r2a.csv"))):
    if len(r) < 14 or r[0].startswith("#") or r[1] != "split":
        continue
    if int(r[3]) not in PILOT:
        continue
    p = dict(kv.split("=") for kv in r[2].split(";"))
    case = os.path.basename(r[0])
    cases.add(case)
    lr, ex = float(r[6]), float(r[13])
    err = math.exp(lr - ex) - 1 if math.isfinite(lr) else float("nan")
    runs[(case, int(p["N"]), int(p["k"]))].append((err, float(r[8])))

timeouts = collections.Counter()
try:
    for line in open(os.path.join(OUT, "r2a.csv.log")):
        m = re.search(r"(TIMEOUT|FAIL)\S*\s+\S*\s*(\S+\.txt) split N=(\d+) k=(\d+) seed=(\d+)", line)
        if m and int(m.group(5)) in PILOT:
            timeouts[(os.path.basename(m.group(2)), int(m.group(3)), int(m.group(4)))] += 1
except FileNotFoundError:
    pass

lines, jobs = [], []
for case in sorted(cases):
    cand = []
    for (c, N, k), v in runs.items():
        if c != case:
            continue
        ok = [e for e, _ in v if math.isfinite(e)]
        complete = len(ok) == len(PILOT) and timeouts[(c, N, k)] == 0
        rmse = math.sqrt(sum(e * e for e in ok) / len(ok)) if ok else float("inf")
        tmean = sum(t for _, t in v) / len(v)
        cand.append((N, k, complete, rmse, tmean, len(ok), timeouts[(c, N, k)]))
    tune_time = sum(t for (c, _, _), v in runs.items() if c == case for _, t in v)
    good = [x for x in cand if x[2] and x[3] <= EPS]
    if good:
        sel, note = min(good, key=lambda x: x[4]), "target attained on pilot seeds"
    else:
        pool = [x for x in cand if x[2]] or cand
        sel, note = min(pool, key=lambda x: x[3]), "target not attained on pilot seeds"
    lines.append(f"{case}: N={sel[0]} k={sel[1]} pilot relRMSE={sel[3]:.3f} mean time={sel[4]:.1f}s ({note}); "
                 f"tuning time all configs={tune_time:.0f}s")
    for x in sorted(cand):
        lines.append(f"    N={x[0]:5d} k={x[1]:3d} completed={x[5]} timeouts={x[6]} relRMSE={x[3]:.3f} "
                     f"mean time={x[4]:.1f}s")
    for s in range(1, 21):
        jobs.append(f"{casedir(case)}/{case} split N={sel[0]} k={sel[1]} seed={s}")

open(os.path.join(OUT, "r2_selection.txt"), "w").write("\n".join(lines) + "\n")
with open("jobs/pc/r2b_split_eval.txt", "w") as f:
    f.write("# Review 2: plain splitting evaluation, seeds 1-20, configuration chosen by analysis/r2_select.py\n")
    f.write("\n".join(sorted(jobs, key=lambda j: ("_d500_" not in j, j))) + "\n")
print("\n".join(lines))
