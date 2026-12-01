#!/usr/bin/env python3
"""Review 2 (2026-12-01): hybrid (released v3, eps=0.1) vs plain splitting tuned on separate pilot seeds, evaluated
on fresh seeds 1-20. Per case and method: completed/attempted, mean signed relative error +- SE, relative RMSE with a
95% bootstrap CI over seeds, mean and total wall time, and for splitting the tuning time of all 25 pilot runs.

Relative error of a run: rho_hat/rho - 1 = exp(log rho_hat - log rho) - 1. Wall time is the full relvol process time
(input, rounding, both passes). Attempted runs = finished + failures/timeouts in <csv>.log.

Usage (from experiments/): python3 analysis/r2_compare.py [../results/pc_r2]
"""
import collections
import csv
import math
import os
import random
import re
import sys

OUT = sys.argv[1] if len(sys.argv) > 1 else "../results/pc_r2"
EVAL = set(range(1, 21))
PILOT = set(range(101, 106))
B = 10000


def load(name):
    rows = []
    for r in csv.reader(open(os.path.join(OUT, name))):
        if len(r) < 14 or r[0].startswith("#"):
            continue
        lr, ex = float(r[6]), float(r[13])
        err = math.exp(lr - ex) - 1 if math.isfinite(lr) else float("nan")
        rows.append(dict(case=os.path.basename(r[0]), method=r[1], params=r[2], seed=int(r[3]), err=err,
                         time=float(r[8]), steps=int(r[9])))
    return rows


def unfinished(name):
    c = collections.Counter()
    try:
        for line in open(os.path.join(OUT, name + ".log")):
            m = re.search(r"(\S+\.txt) (hybrid|split) .*seed=(\d+)", line)
            if m:
                c[(m.group(1), m.group(2), int(m.group(3)))] += 1
    except FileNotFoundError:
        pass
    return c


def rmse(e):
    return math.sqrt(sum(x * x for x in e) / len(e))


def boot_ci(e, rng):
    s = sorted(rmse([rng.choice(e) for _ in e]) for _ in range(B))
    return s[int(0.025 * B)], s[int(0.975 * B) - 1]


rng = random.Random(20261201)
ra, rb = load("r2a.csv"), load("r2b.csv")
fail = unfinished("r2a.csv") + unfinished("r2b.csv")
sel = {}
for line in open(os.path.join(OUT, "r2_selection.txt")):
    m = re.match(r"(\S+\.txt): N=(\d+) k=(\d+) .*\((target \S+) .*tuning time all configs=(\d+)s", line)
    if m:
        sel[m.group(1)] = (int(m.group(2)), int(m.group(3)), m.group(4) == "target attained", float(m.group(5)))

order = sorted({r["case"] for r in ra}, key=lambda c: ("simplex" in c, "_d500_" in c, "1e-10" in c))
hdr = (f"{'case':28s} {'method':14s} {'done':>6s} {'bias +- SE':>15s} {'relRMSE [95% CI]':>22s} "
       f"{'mean s':>8s} {'eval h':>7s} {'tune h':>7s} {'total h':>8s}")
print(hdr)
print("-" * len(hdr))
summary = []
for case in order:
    for method in ("hybrid", "split"):
        rows = [r for r in (ra if method == "hybrid" else rb)
                if r["case"] == case and r["method"] == method and r["seed"] in EVAL]
        e = [r["err"] for r in rows if math.isfinite(r["err"])]
        att = len(rows) + sum(v for (c, m, s), v in fail.items() if c == case and m == method and s in EVAL)
        n = len(e)
        bias = sum(e) / n
        se = math.sqrt(sum((x - bias) ** 2 for x in e) / (n - 1) / n)
        lo, hi = boot_ci(e, rng)
        t = [r["time"] for r in rows]
        tune = sel[case][3] if method == "split" else 0.0
        label = "hybrid" if method == "hybrid" else f"split {sel[case][0]}/{sel[case][1]}" + ("" if sel[case][2] else "*")
        print(f"{case[:-4]:28s} {label:14s} {n:>3d}/{att:<2d} {bias:+7.3f} +- {se:5.3f} {rmse(e):6.3f} [{lo:.3f},{hi:.3f}] "
              f"{sum(t) / len(t):8.1f} {sum(t) / 3600:7.2f} {tune / 3600:7.2f} {(sum(t) + tune) / 3600:8.2f}")
        summary.append((case, method, n, att, bias, se, rmse(e), lo, hi, sum(t) / len(t), sum(t), tune))
    print()
print("split N/k: configuration chosen on pilot seeds 101-105; * = pilot relRMSE target 0.1 not attained, lowest "
      "pilot RMSE taken. tune h = all 25 pilot runs of the case (5 configurations x 5 seeds).")

with open(os.path.join(OUT, "r2_compare.csv"), "w") as f:
    f.write("case,method,completed,attempted,bias,bias_se,rel_rmse,rmse_ci_lo,rmse_ci_hi,mean_time_s,"
            "eval_time_s,tune_time_s\n")
    for s in summary:
        f.write(",".join(str(round(x, 6)) if isinstance(x, float) else str(x) for x in s) + "\n")
