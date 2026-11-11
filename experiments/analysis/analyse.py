#!/usr/bin/env python3
"""Summarise relvol CSV output: per (case, method, params) over seeds.

Columns of relvol: case,method,params,seed,d,m,log_rho_hat,levels,time_s,steps,reflections,extra,failures,log_rho_exact
For exact cases: bias = mean(rho^/rho) - 1, rrmse = sqrt(mean((rho^/rho - 1)^2)), sdlog = std(log rho^),
mlog = mean(log rho^ - log rho), and the work-normalised figure time * rrmse^2 (time for 1 % error is ~ that * 1e4).
For non-exact cases: mean and std of log10 rho^ only.
Usage: analyse.py CSV [CSV ...] [--by case|family] [--filter substring]
"""
import argparse
import csv
import math
import re
from collections import defaultdict

COLS = "case,method,params,seed,d,m,log_rho_hat,levels,time_s,steps,reflections,extra,failures,log_rho_exact".split(",")


def family(case):
    m = re.match(r"(.*?)_(d\d+|n\d+)_(r[\de.+-]+|f[\d.]+)\.txt", case)
    return m.groups() if m else (case, "", "")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("csv", nargs="+")
    ap.add_argument("--filter", default="")
    a = ap.parse_args()
    groups = defaultdict(list)
    for fn in a.csv:
        for row in csv.reader(open(fn)):
            r = dict(zip(COLS, row))
            if a.filter and not re.search(a.filter, ",".join(row)):
                continue
            groups[(r["case"], r["method"], r["params"])].append(r)
    print(f"{'case':34s} {'method':6s} {'params':26s} {'n':>3s} {'lev':>5s} {'log10rho':>9s} {'bias':>7s} "
          f"{'rrmse':>7s} {'sdlog':>6s} {'mlog':>7s} {'time_s':>8s} {'steps':>9s} {'t*rrmse2':>9s} {'fail':>4s}")
    for key in sorted(groups, key=lambda k: (family(k[0])[0], int(re.sub(r"\D", "", family(k[0])[1]) or 0),
                                              family(k[0])[2], k[1], k[2])):
        rs = groups[key]
        lh = [float(r["log_rho_hat"]) for r in rs]
        ex = float(rs[0]["log_rho_exact"])
        t = sum(float(r["time_s"]) for r in rs) / len(rs)
        st = sum(float(r["steps"]) for r in rs) / len(rs)
        lev = sum(float(r["levels"]) for r in rs) / len(rs)
        fails = sum(int(float(r["failures"])) for r in rs)
        fin = [x for x in lh if math.isfinite(x)]
        ninf = len(lh) - len(fin)
        if not fin:
            print(f"{key[0]:34s} {key[1]:6s} {key[2]:26s} {len(rs):3d}  all estimates -inf")
            continue
        mu = sum(fin) / len(fin)
        sd = math.sqrt(sum((x - mu) ** 2 for x in fin) / max(1, len(fin) - 1))
        if math.isfinite(ex):
            ratios = [math.exp(x - ex) if math.isfinite(x) else 0.0 for x in lh]
            bias = sum(ratios) / len(ratios) - 1
            rrmse = math.sqrt(sum((q - 1) ** 2 for q in ratios) / len(ratios))
            mlog = mu - ex
            print(f"{key[0]:34s} {key[1]:6s} {key[2]:26s} {len(rs):3d} {lev:5.1f} {ex / math.log(10):9.2f} "
                  f"{bias:+7.3f} {rrmse:7.3f} {sd:6.3f} {mlog:+7.3f} {t:8.3f} {st:9.0f} {t * rrmse ** 2:9.2e} "
                  f"{fails:4d}" + (f"  ({ninf} -inf)" if ninf else ""))
        else:
            print(f"{key[0]:34s} {key[1]:6s} {key[2]:26s} {len(rs):3d} {lev:5.1f} {mu / math.log(10):9.3f} "
                  f"{'':7s} {'':7s} {sd:6.3f} {'':7s} {t:8.3f} {st:9.0f} {'':9s} {fails:4d}"
                  + (f"  ({ninf} -inf)" if ninf else ""))


if __name__ == "__main__":
    main()
