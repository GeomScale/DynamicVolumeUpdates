#!/usr/bin/env python3
"""Compact comparison tables from relvol CSVs (exact families pooled).

Per (method+params, d, rho), pooled over the exact families (cube_e1, cube_diag, simplex, cubeill_diag, simplexill):
  rrmse  sqrt(mean (rho^/rho - 1)^2) over finished runs with a finite estimate
  time   mean wall time (s)
  T10    time * (rrmse / 0.1)^2: projected time to 10 % relative error if error ~ 1/sqrt(cost)
  bad    runs that aborted (in the .log), gave -inf (direct: no hit), or are off by more than 10x;
         runs stopped by hand (rc=-15) are left out
Usage: report.py [--exp e1_split,e3_note,...] [--fam regex]
"""
import argparse
import csv
import math
import os
import re
from collections import defaultdict

HERE = os.path.dirname(os.path.abspath(__file__))
RES = os.environ.get("RELVOL_RESULTS", os.path.join(HERE, "..", "..", "results", "laptop"))
COLS = "case,method,params,seed,d,m,log_rho_hat,levels,time_s,steps,reflections,extra,failures,log_rho_exact".split(",")
EXACT = r"^(cube_e1|cube_diag|simplex|cubeill_diag|simplexill)_d"


def label(method, params):
    p = dict(kv.split("=") for kv in params.split(";") if "=" in kv)
    if method == "split":
        return f"split N={p['N']} k={p['k']}"
    if method == "note":
        return f"note W={p['W']}"
    if method == "naive":
        return f"naive {p.get('walk', 'abw')}"
    if method == "direct":
        return f"direct N={p['N']}"
    if method == "hybrid":
        return f"hybrid eps={p['eps']}"
    return method


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--exp", default="e1_split,e4_direct,e3_note,e2_naive,e6_ksens,e7_heavy,e9_note_d200,e10_hybrid")
    ap.add_argument("--fam", default="")
    a = ap.parse_args()
    runs = defaultdict(list)
    aborted = defaultdict(int)
    for e in a.exp.split(","):
        fn = os.path.join(RES, e + ".csv")
        if not os.path.exists(fn):
            continue
        for row in csv.reader(open(fn)):
            r = dict(zip(COLS, row))
            if not re.match(EXACT, r["case"]) or (a.fam and not re.search(a.fam, r["case"])):
                continue
            rho = re.search(r"_r([\de.+-]+)\.txt", r["case"]).group(1)
            runs[(label(r["method"], r["params"]), int(r["d"]), float(rho))].append(r)
        lg = fn + ".log"
        if os.path.exists(lg):
            for line in open(lg):
                if line.startswith("FAIL rc=-15 "):
                    continue   # stopped by hand (SIGTERM), not a failure of the method
                m = re.match(r"(FAIL|TIMEOUT)\S* .*?(cases/(\S+)\.txt) (\w+) (.*)", line.strip())
                if not m or not re.match(EXACT, m.group(3)) or (a.fam and not re.search(a.fam, m.group(3))):
                    continue
                kv = dict(x.split("=") for x in m.group(5).split() if "=" in x)
                meth = m.group(4)
                d = int(re.search(r"_d(\d+)_", m.group(3)).group(1))
                rho = float(re.search(r"_r([\de.+-]+)$", m.group(3)).group(1))
                if meth == "naive":
                    lab = f"naive {kv.get('walk', 'abw')}"
                elif meth == "note":
                    lab = f"note W={4 * d * d + 500}"
                elif meth == "hybrid":
                    lab = f"hybrid eps={kv.get('eps', 0.1)}"
                elif meth == "split":
                    lab = f"split N={kv.get('N', 1000)} k={kv.get('k', 1)}"
                else:
                    lab = f"direct N={kv.get('N')}"
                aborted[(lab, d, rho)] += 1
    keys = sorted(set(runs) | set(aborted), key=lambda k: (k[0].split()[0], k[1], -k[2], k[0]))
    print(f"{'method':24s} {'d':>4s} {'rho':>6s} {'runs':>4s} {'rrmse':>6s} {'time_s':>8s} {'T10_s':>9s} {'bad':>4s}")
    last = None
    for k in keys:
        if last and last != (k[0], k[1]) and k[0].split()[0] != last[0].split()[0]:
            print()
        last = (k[0], k[1])
        rs = runs.get(k, [])
        errs, bad = [], aborted.get(k, 0)
        for r in rs:
            lh, ex = float(r["log_rho_hat"]), float(r["log_rho_exact"])
            if not math.isfinite(lh) or abs(lh - ex) > math.log(10):
                bad += 1
                continue
            errs.append(math.exp(lh - ex) - 1)
        t = sum(float(r["time_s"]) for r in rs) / len(rs) if rs else float("nan")
        if errs:
            rr = math.sqrt(sum(e * e for e in errs) / len(errs))
            t10 = t * (rr / 0.1) ** 2
            print(f"{k[0]:24s} {k[1]:4d} {k[2]:6.0e} {len(rs) + aborted.get(k, 0):4d} {rr:6.3f} {t:8.3f} {t10:9.3f} {bad:4d}")
        else:
            print(f"{k[0]:24s} {k[1]:4d} {k[2]:6.0e} {len(rs) + aborted.get(k, 0):4d} {'-':>6s} {t:8.3f} {'-':>9s} {bad:4d}")


if __name__ == "__main__":
    main()
