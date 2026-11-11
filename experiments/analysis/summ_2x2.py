#!/usr/bin/env python3
"""2x2 estimator x sampler on the five exact families, eps = 0.1 (and hybrid-CRHMC at eps = 0.03).

  hybrid  + billiard : results/e10_hybrid.csv      (method hybrid, eps=0.1)
  repo    + billiard : results/e11_repo_cpp.csv    (method repo, prefill on)
  hybrid  + CRHMC    : results/e13_crhmc_cpp.csv   (method hybrid, sampler=crhmc)
  repo    + CRHMC    : results/e13_crhmc_cpp.csv   (method repo, sampler=crhmc)
  repo    + CRHMC (MATLAB, PSM) : results/e12_repo_matlab_[0-5].csv
Timeouts are read from the runner logs (*.csv.log, TIMEOUT lines) and from MATLAB rows with failures = 2.
Per (cell = d, rho): RMSE/eps over valid runs, mean relative error, mean time, mean steps, #timeouts.
"""
import collections, csv, glob, math, os, re, sys

RES = os.environ.get("RELVOL_RESULTS", os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "results", "laptop"))

def fam_of(case):
    return re.match(r"(.+)_d\d+_r", case).group(1)

def load(files, keep, label):
    out = collections.defaultdict(list)
    for f in files:
        try:
            rows = list(csv.reader(open(f)))
        except FileNotFoundError:
            continue
        for r in rows:
            if len(r) < 14 or r[0].startswith("#") or not keep(r):
                continue
            ex = float(r[13])
            if math.isnan(ex):
                continue
            d, rho = int(r[4]), round(-ex / math.log(10))
            lr = float(r[6])
            to = (r[12] == "2") or math.isnan(lr)
            out[(d, rho)].append(dict(err=None if to else math.exp(lr - ex) - 1, t=float(r[8]), steps=float(r[9]),
                                      fam=fam_of(r[0]), to=to))
    return out

def timeouts(logfile, pat):
    c = collections.Counter()
    try:
        for l in open(logfile):
            if l.startswith("TIMEOUT") and re.search(pat, l):
                m = re.search(r"cases/(.+)_d(\d+)_r(1e-\d+)", l)
                c[(int(m.group(2)), int(m.group(3)[3:]))] += 1
    except FileNotFoundError:
        pass
    return c

eps = 0.1
sets = {
    "hybrid+billiard": load([RES + "/e10_hybrid.csv"], lambda r: r[1] == "hybrid" and "eps=0.1;" in r[2], ""),
    "repo+billiard": load([RES + "/e11_repo_cpp.csv"], lambda r: r[1] == "repo" and "prefill=0" not in r[2], ""),
    "hybrid+CRHMC": load([RES + "/e13_crhmc_cpp.csv"], lambda r: r[1] == "hybrid" and "eps=0.1;" in r[2], ""),
    "repo+CRHMC": load([RES + "/e13_crhmc_cpp.csv"], lambda r: r[1] == "repo", ""),
    "repo+PSM(MATLAB)": load(sorted(glob.glob(RES + "/e12_repo_matlab_[0-5].csv")), lambda r: True, ""),
}
to_extra = {
    "hybrid+CRHMC": timeouts(RES + "/e13_crhmc_cpp.csv.log", r" hybrid sampler=crhmc eps=0.1 "),
    "repo+CRHMC": timeouts(RES + "/e13_crhmc_cpp.csv.log", r" repo sampler=crhmc "),
}
cells = [(d, r) for d in (10, 20, 50, 100, 200) for r in (1, 3, 6, 10)]
print("RMSE/eps at eps = 0.1 (valid runs; [n timeouts])")
print(f"{'d':>4s} {'rho':>6s} " + " ".join(f"{k:>18s}" for k in sets))
for (d, r) in cells:
    row = []
    for k, S in sets.items():
        v = S.get((d, r), [])
        ok = [x["err"] for x in v if not x["to"]]
        nto = sum(1 for x in v if x["to"]) + to_extra.get(k, {}).get((d, r), 0)
        s = f"{math.sqrt(sum(e * e for e in ok) / len(ok)) / eps:5.2f}" if ok else "    -"
        s += f" ({len(ok)}" + (f";{nto}to" if nto else "") + ")"
        row.append(f"{s:>18s}")
    print(f"{d:4d} 1e-{r:<3d} " + " ".join(row))
print("\nmean relative error (bias)")
for (d, r) in cells:
    row = []
    for k, S in sets.items():
        ok = [x["err"] for x in S.get((d, r), []) if not x["to"]]
        row.append(f"{(sum(ok) / len(ok)):+18.3f}" if ok else f"{'-':>18s}")
    print(f"{d:4d} 1e-{r:<3d} " + " ".join(row))
print("\nmean time per valid run (s) / mean steps (k)")
for (d, r) in cells:
    row = []
    for k, S in sets.items():
        ok = [x for x in S.get((d, r), []) if not x["to"]]
        row.append(f"{sum(x['t'] for x in ok) / len(ok):8.1f}/{sum(x['steps'] for x in ok) / len(ok) / 1e3:7.0f}k" if ok else f"{'-':>17s}")
    print(f"{d:4d} 1e-{r:<3d} " + " ".join(row))
# hybrid+CRHMC at eps = 0.03
h3 = load([RES + "/e13_crhmc_cpp.csv"], lambda r: r[1] == "hybrid" and "eps=0.03" in r[2], "")
if h3:
    print("\nhybrid+CRHMC at eps = 0.03: RMSE/eps (n), time s")
    for (d, r) in cells:
        ok = [x for x in h3.get((d, r), []) if not x["to"]]
        if ok:
            e = [x["err"] for x in ok]
            print(f"{d:4d} 1e-{r:<3d} {math.sqrt(sum(x * x for x in e) / len(e)) / 0.03:5.2f} ({len(ok)}) "
                  f"{sum(x['t'] for x in ok) / len(ok):8.1f}")
