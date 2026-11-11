#!/usr/bin/env python3
"""Per-cell summary of relvol CSV files (any experiment): one line per (case, method, parameters).

Usage: summarize.py CSV [CSV ...] [--grep SUBSTRING]
Columns: runs, relative RMSE of rho^ (exact cases), RMSE/eps (when eps is a parameter), mean relative error (bias),
exact log10 rho, mean time (s), mean walk steps (thousands), runs with a non-zero 'failures' column.
Seeds are pooled; failed runs (no CSV line) are in the matching .csv.log, not here.
"""
import collections
import math
import re
import sys

args = sys.argv[1:]
pat = None
if "--grep" in args:
    i = args.index("--grep")
    pat = args[i + 1]
    del args[i:i + 2]
cells = collections.defaultdict(list)
for f in args:
    for line in open(f):
        r = line.strip().split(",")
        if len(r) < 14 or (pat and pat not in line):
            continue
        try:
            row = (float(r[6]), float(r[13]), float(r[8]), float(r[9]), int(r[12]))
        except ValueError:
            continue
        cells[(r[0], r[1], r[2])].append(row)
print(f"{'case':36s} {'method':8s} {'params':40s} {'runs':>4s} {'rrmse':>7s} {'/eps':>5s} {'bias':>7s} "
      f"{'log10rho':>8s} {'time':>8s} {'ksteps':>8s} {'fail':>4s}")
for (case, meth, par), v in sorted(cells.items()):
    ok = [x for x in v if math.isfinite(x[0]) and math.isfinite(x[1])]
    e = [math.exp(x[0] - x[1]) - 1 for x in ok]
    m = re.search(r"eps=([\d.]+)", par)
    eps = float(m.group(1)) if m else float("nan")
    rr = math.sqrt(sum(x * x for x in e) / len(e)) if e else float("nan")
    bias = sum(e) / len(e) if e else float("nan")
    lr = v[0][1] / math.log(10) if math.isfinite(v[0][1]) else float("nan")
    print(f"{case:36s} {meth:8s} {par[:40]:40s} {len(v):4d} {rr:7.3f} {rr / eps:5.2f} {bias:+7.3f} {lr:8.2f} "
          f"{sum(x[2] for x in v) / len(v):8.1f} {sum(x[3] for x in v) / len(v) / 1e3:8.0f} "
          f"{sum(1 for x in v if x[4]):4d}")
