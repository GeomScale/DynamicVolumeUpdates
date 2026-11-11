#!/usr/bin/env python3
"""Summarise e11 (C++ re-implementation, method repo) and e12 (the MATLAB repo itself) against the exact rho.

Usage: summ_repo.py [csv ...]   (default: results/e11_repo_cpp.csv results/e12_repo_matlab_*.csv)
Per (method/params, d, rho): runs, relative RMSE, RMSE/eps, mean relative error (bias), median ratio rho^/rho,
mean time, mean steps, failures (no output or non-converged ratios).
"""
import collections
import glob
import math
import re
import os
import sys

RES = os.environ.get("RELVOL_RESULTS", os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "results", "laptop"))

files = sys.argv[1:] or ([RES + "/e11_repo_cpp.csv"] + sorted(glob.glob(RES + "/e12_repo_matlab_[0-9].csv")))
g = collections.defaultdict(list)
for f in files:
    for line in open(f):
        r = line.strip().split(",")
        if len(r) < 14:
            continue
        case, meth, par = r[0], r[1], r[2]
        d, lr, t, steps, extra, fail, ex = int(r[4]), float(r[6]), float(r[8]), float(r[9]), float(r[11]), int(r[12]), float(r[13])
        eps = float(re.search(r"eps=([\d.]+)", par).group(1))
        label = meth + ("" if "prefill=0" not in par else " prefill=0")
        rho = round(-ex / math.log(10))
        g[(label, d, rho)].append((lr, ex, t, steps, extra, fail, eps, case))

print(f"{'method':22s} {'d':>4s} {'rho':>6s} {'runs':>4s} {'rrmse':>6s} {'/eps':>5s} {'bias':>7s} {'med':>5s} {'time':>8s} {'steps':>8s} {'bad':>3s}")
for k in sorted(g):
    v = g[k]
    ok = [x for x in v if not math.isnan(x[0])]
    e = [math.exp(x[0] - x[1]) - 1 for x in ok]
    if not e:
        print(f"{k[0]:22s} {k[1]:4d} 1e-{k[2]:<3d} {len(v):4d}  (no valid runs)")
        continue
    rr = math.sqrt(sum(x * x for x in e) / len(e))
    med = sorted(1 + x for x in e)[len(e) // 2]
    bad = sum(1 for x in v if math.isnan(x[0]) or x[5] or (k[0] == "repo_matlab" and x[4] > 0))
    eps = v[0][6]
    print(f"{k[0]:22s} {k[1]:4d} 1e-{k[2]:<3d} {len(v):4d} {rr:6.3f} {rr/eps:5.2f} {sum(e)/len(e):+7.3f} {med:5.2f} "
          f"{sum(x[2] for x in ok)/len(ok):8.2f} {sum(x[3] for x in ok)/len(ok)/1e3:7.0f}k {bad:3d}")
