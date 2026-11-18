#!/usr/bin/env python3
"""The paper's tables from the v2 runs on the benchmark PC (results/pc_v2, 2026-11-12..14).

v2 = the current code (order-statistic pilot threshold, splitting factor ns/N) with the hybrid's pilot-ratio target
(target=pilot). Rows replaced by clean reruns (see experiments/run_after_v2_pc.sh): the 870 jobs of v2_ecoli that ran
under CPU contention are taken from v2r_ecoli, and v2_p0sweep is replaced by v2r_p0sweep. The hybrid's params string
does not record p0, so the p0 of each p0-sweep row is recovered from the .done file (run_jobs.py writes the CSV line
and the .done line of a job together, under one lock, so finished jobs appear in the same order in both).

Usage: tables_v2.py [section ...]   sections: calib tau s10 scaling fixedgeom xrho split p0 ecoli (default: all)
"""
import csv
import math
import os
import re
import statistics as st
import sys
from collections import defaultdict

HERE = os.path.dirname(os.path.abspath(__file__))
RES = os.environ.get("RELVOL_RESULTS", os.path.join(HERE, "..", "..", "results", "pc_v2"))
COLS = "case,method,params,seed,d,m,log_rho_hat,levels,time_s,steps,reflections,extra,failures,log_rho_exact".split(",")
FAMS = ("cube_e1", "cube_diag", "simplex", "cubeill_diag", "simplexill")
DS = (10, 20, 50, 100, 200)
RHOS = (1e-1, 1e-3, 1e-6, 1e-10)


def load(name):
    """Rows of results/pc_v2/<name>.csv, each with its job line ('job') when the .done file allows the alignment."""
    fn = os.path.join(RES, name + ".csv")
    rows = [dict(zip(COLS, r)) for r in csv.reader(open(fn))]
    bad = set()
    if os.path.exists(fn + ".log"):
        for line in open(fn + ".log"):
            if line.startswith(("TIMEOUT ", "FAIL ")):
                bad.add(line.split(None, 2)[2].strip())
    done = [j for j in open(fn + ".done").read().splitlines() if j not in bad] if os.path.exists(fn + ".done") else []
    if len(done) == len(rows):
        for r, j in zip(rows, done):
            assert os.path.basename(j.split()[0]) == r["case"], (name, j, r["case"])
            r["job"] = j
    for r in rows:
        for k in ("d", "levels"):
            r[k] = int(float(r[k]))
        for k in ("log_rho_hat", "time_s", "steps", "extra", "log_rho_exact"):
            r[k] = float(r[k])
        r["p"] = dict(kv.split("=") for kv in r["params"].split(";") if "=" in kv)
        m = re.search(r"(?:^| )p0=([\d.]+)", r.get("job", ""))
        if m:
            r["p"]["p0"] = m.group(1)
    return rows


def timeouts(name):
    fn = os.path.join(RES, name + ".csv.log")
    return [l.split(None, 2)[2].strip() for l in open(fn) if l.startswith("TIMEOUT ")] if os.path.exists(fn) else []


def fam(case):
    m = re.match(r"(.*?)_d(\d+)_r([\de.+-]+)\.txt$", case)
    return (m.group(1), int(m.group(2)), float(m.group(3))) if m else (None, None, None)


def relerr(r):
    return math.exp(r["log_rho_hat"] - r["log_rho_exact"]) - 1


def rrmse(rs):
    e = [relerr(r) for r in rs]
    return math.sqrt(sum(x * x for x in e) / len(e)) if e else float("nan")


def bias(rs):
    e = [relerr(r) for r in rs]
    return sum(e) / len(e) if e else float("nan")


def mean(xs):
    xs = list(xs)
    return sum(xs) / len(xs) if xs else float("nan")


def tfmt(t):
    return f"{t:.2f}\\,s" if t < 0.1 else f"{t:.2g}\\,s" if t < 10 else f"{t:.0f}\\,s"


def cells(rows, method, cond=lambda r: True):
    c = defaultdict(list)
    for r in rows:
        f, d, rho = fam(r["case"])
        if f in FAMS and r["method"] == method and cond(r):
            c[(d, rho)].append(r)
    return c


def sec_calib(R):
    rows = R["v2_calib"]
    print("== tab:calib  hybrid RMSE/eps pooled over 5 families (n per cell; mean rel err)")
    for eps in ("0.3", "0.1", "0.03"):
        c = cells(rows, "hybrid", lambda r: r["p"]["eps"] == eps)
        vals = []
        for d in DS:
            line = []
            for rho in RHOS:
                rs = c[(d, rho)]
                q = rrmse(rs) / float(eps)
                vals.append(q)
                line.append(f"{q:.2f}")
            print(f"  eps={eps:4s} d={d:3d}: " + " & ".join(line) +
                  "   n=" + ",".join(str(len(c[(d, rho)])) for rho in RHOS) +
                  "   bias=" + ",".join(f"{bias(c[(d, rho)]):+.3f}" for rho in RHOS))
        print(f"  eps={eps}: RMSE/eps range [{min(vals):.2f}, {max(vals):.2f}]")
    allb = [bias(rs) for eps in ("0.1", "0.03")
            for rs in cells(rows, "hybrid", lambda r, e=eps: r["p"]["eps"] == e).values()]
    print(f"  eps<=0.1: mean rel err range [{min(allb):+.3f}, {max(allb):+.3f}]")
    b03 = [bias(rs) for rs in cells(rows, "hybrid", lambda r: r["p"]["eps"] == "0.3").values()]
    print(f"  eps=0.3: mean rel err range [{min(b03):+.3f}, {max(b03):+.3f}]")
    print(f"  runs {len(rows)}, rows with failures>0: {sum(1 for r in rows if r['failures'] != '0')}, "
          f"timeouts {len(timeouts('v2_calib'))}")


def sec_tau(R):
    rows = R["v2_calib"]
    print("== tab:tau  hybrid eps=0.03: tau^ = pass-2 steps / (9 n^2 / eps^2), n = levels (mean over runs); time")
    c = cells(rows, "hybrid", lambda r: r["p"]["eps"] == "0.03")
    taus = []
    for d in DS:
        tl, tt = [], []
        for rho in RHOS:
            rs = c[(d, rho)]
            tau = mean(r["extra"] / (9 * r["levels"] ** 2 / 0.03 ** 2) for r in rs)
            taus.append(tau)
            tl.append(f"{tau:.2f}")
            tt.append(tfmt(mean(r["time_s"] for r in rs)))
        print(f"  {d:3d} & " + " & ".join(tl) + " && " + " & ".join(tt) + " \\\\")
    print(f"  tau range [{min(taus):.2f}, {max(taus):.2f}]")
    c1 = cells(rows, "hybrid", lambda r: r["p"]["eps"] == "0.1")
    rt = [mean(r["time_s"] for r in c[k]) / mean(r["time_s"] for r in c1[k]) for k in c if c1.get(k)]
    rs2 = [mean(r["extra"] for r in c[k]) / mean(r["extra"] for r in c1[k]) for k in c if c1.get(k)]
    print(f"  time ratio eps 0.03/0.1: median {st.median(rt):.1f} (range {min(rt):.1f}-{max(rt):.1f}); "
          f"pass-2 steps ratio median {st.median(rs2):.1f}; predicted {(0.1 / 0.03) ** 2:.1f}")
    for d in DS:
        refl = mean(r["steps"] and float(r["reflections"]) / r["steps"] for r in rows if r["d"] == d)
        print(f"  d={d}: reflections per step {refl:.2f} = {refl / d:.2f} d")


def sec_s10(R):
    print("== tab:s10  S10 = mean steps * (RMSE/0.1)^2 (thousands), d = 10/50/200")
    sp = cells(R["v2_split"], "split")
    hy = cells(R["v2_calib"], "hybrid", lambda r: r["p"]["eps"] == "0.03")
    for rho in RHOS:
        a = [mean(r["steps"] for r in sp[(d, rho)]) * (rrmse(sp[(d, rho)]) / 0.1) ** 2 / 1e3 for d in (10, 50, 200)]
        b = [mean(r["steps"] for r in hy[(d, rho)]) * (rrmse(hy[(d, rho)]) / 0.1) ** 2 / 1e3 for d in (10, 50, 200)]
        print(f"  {rho:.0e}: split " + " / ".join(f"{x:.0f}" for x in a) + "   hybrid " + " / ".join(f"{x:.0f}" for x in b))


def sec_scaling(R):
    print("== tab:scaling  hybrid eps=0.1 at d=500 (Np=1000) and d=1000 (Np=2000): RMSE, steps, time; n")
    for name, d in (("v2_d500", 500), ("v2_d1000", 1000)):
        rows = R[name]
        c = cells(rows, "hybrid", lambda r: r["p"]["eps"] == "0.1" and "sampler" not in r["p"])
        print(f"  d={d}: RMSE " + " & ".join(f"{rrmse(c[(d, rho)]):.3f}" for rho in RHOS))
        print(f"         steps " + " & ".join(f"{mean(r['steps'] for r in c[(d, rho)]) / 1e3:.0f}k" for rho in RHOS))
        print(f"         time " + " & ".join(tfmt(mean(r['time_s'] for r in c[(d, rho)])) for rho in RHOS))
        print(f"         bias " + " & ".join(f"{bias(c[(d, rho)]):+.3f}" for rho in RHOS) +
              "  n=" + ",".join(str(len(c[(d, rho)])) for rho in RHOS))
        rr = [rrmse(c[(d, rho)]) / 0.1 for rho in RHOS]
        print(f"         RMSE/eps range [{min(rr):.2f}, {max(rr):.2f}]")
        for eps in ("0.3", "0.03"):
            ce = [r for r in rows if r["method"] == "hybrid" and r["p"].get("eps") == eps and fam(r["case"])[0] in FAMS]
            if ce:
                print(f"         eps={eps}: pooled RMSE/eps {rrmse(ce) / float(eps):.2f} ({len(ce)} runs), mean rel err "
                      f"{bias(ce):+.3f} +- {st.pstdev(relerr(r) for r in ce) / math.sqrt(len(ce)):.3f}, max steps "
                      f"{max(r['steps'] for r in ce) / 1e6:.1f}M, max time {max(r['time_s'] for r in ce) / 60:.0f} min, "
                      f"steps range {min(r['steps'] for r in ce) / 1e6:.2f}-{max(r['steps'] for r in ce) / 1e6:.1f}M")
        for lab, cond in (("split k=3", lambda r: r["p"].get("k") == "3"), ("split k=10", lambda r: r["p"].get("k") == "10")):
            cs = cells(rows, "split", cond)
            if cs:
                print(f"         {lab}: RMSE " + " ".join(f"{rrmse(cs[(d, rho)]):.3f}" for rho in RHOS) + "  bias " +
                      " ".join(f"{bias(cs[(d, rho)]):+.3f}" for rho in RHOS))
        cr = cells(rows, "hybrid", lambda r: "sampler" in r["p"])
        if cr:
            print("         crhmc: " + " ".join(f"{rho:.0e}:n={len(cr[(d, rho)])} rmse={rrmse(cr[(d, rho)]):.3f} "
                                         f"t={mean(r['time_s'] for r in cr[(d, rho)]):.0f}s"
                                         for rho in RHOS if cr.get((d, rho))))
        other = [r for r in rows if fam(r["case"])[0] not in FAMS]
        for r in other:
            print(f"         {r['case']} {r['method']} {r['params'][:30]} log10rho={r['log_rho_hat'] / math.log(10):.1f} "
                  f"levels={r['levels']} time={r['time_s'] / 60:.0f}min")
        for j in timeouts(name):
            print(f"         TIMEOUT {j}")


def sec_fixedgeom(R):
    print("== tab:fixedgeom  mean steps (k) per run; hybrid eps=0.1, split")
    rows = R["v2_fixedgeom"] + R["v2_vertex1000"]
    g = defaultdict(list)
    for r in rows:
        m = re.match(r"(\w+?)_l([\d.e-]+)_d(\d+)\.txt", r["case"])
        g[(m.group(1), m.group(2), int(m.group(3)), r["method"])].append(r)
    fams = sorted({(k[0], k[1]) for k in g})
    for f, lam in fams:
        print(f"  {f} lambda={lam}: d | log10 rho | hybrid n, levels, steps(k), RMSE, bias | split n, levels, steps(k), RMSE")
        for d in sorted({k[2] for k in g if k[:2] == (f, lam)}):
            h, s = g.get((f, lam, d, "hybrid"), []), g.get((f, lam, d, "split"), [])
            ex = (h or s)[0]["log_rho_exact"] / math.log(10)
            hs = (f"{len(h)} {mean(r['levels'] for r in h):5.1f} {mean(r['steps'] for r in h) / 1e3:6.0f} "
                  f"{rrmse(h):.2f} {bias(h):+.2f}") if h else "-"
            ss = (f"{len(s)} {mean(r['levels'] for r in s):5.1f} {mean(r['steps'] for r in s) / 1e3:6.0f} "
                  f"{rrmse(s):.2f}") if s else "-"
            print(f"    {d:5d} {ex:7.2f} | {hs} | {ss}")
    for j in timeouts("v2_fixedgeom"):
        print(f"  TIMEOUT {j}")


def sec_xrho(R):
    print("== extreme rho (v2_xrho)")
    rows = R["v2_xrho"]
    for meth in ("hybrid", "split"):
        c = defaultdict(list)
        for r in rows:
            if r["method"] == meth:
                f, d, rho = fam(r["case"])
                c[rho].append(r)
        for rho in sorted(c, reverse=True):
            rs = c[rho]
            per_d = {d: mean(r["steps"] for r in rs if r["d"] == d) for d in sorted({r["d"] for r in rs})}
            print(f"  {meth} rho={rho:.0e}: n={len(rs)} steps {mean(r['steps'] for r in rs):.3g} (per d: " +
                  ", ".join(f"{d}:{v:.3g}" for d, v in per_d.items()) + f") RMSE {rrmse(rs):.2f} bias {bias(rs):+.3f} "
                  f"time {min(r['time_s'] for r in rs):.0f}-{max(r['time_s'] for r in rs):.0f}s")
    h = [r for r in rows if r["method"] == "hybrid"]
    eps = float(h[0]["p"]["eps"])
    e = [relerr(r) for r in h]
    print(f"  hybrid pooled: RMSE/eps {rrmse(h) / eps:.2f} ({len(h)} runs), mean rel err {mean(e):+.3f} +- "
          f"{st.pstdev(e) / math.sqrt(len(e)):.3f}")
    s30 = mean(r["steps"] for r in h if fam(r["case"])[2] == 1e-30)
    s60 = mean(r["steps"] for r in h if fam(r["case"])[2] == 1e-60)
    print(f"  hybrid steps factor 1e-30 -> 1e-60: {s60 / s30:.2f}")
    print(f"  failures/timeouts: {len(timeouts('v2_xrho'))}")


def sec_split(R):
    print("== tab:split  plain splitting N=1000 k=3: RMSE / mean time; n; bias")
    c = cells(R["v2_split"], "split")
    for d in DS:
        print(f"  {d:3d} & " + " & ".join(f"{rrmse(c[(d, rho)]):.3f} / {tfmt(mean(r['time_s'] for r in c[(d, rho)]))}"
                                           for rho in RHOS) + " \\\\   n=" +
              ",".join(str(len(c[(d, rho)])) for rho in RHOS) + "  bias=" +
              ",".join(f"{bias(c[(d, rho)]):+.3f}" for rho in RHOS))
    for rho in RHOS:
        allr = [r for d in DS for r in c[(d, rho)]]
        e = [relerr(r) for r in allr]
        print(f"  rho={rho:.0e}: pooled bias {mean(e):+.3f} +- {st.pstdev(e) / math.sqrt(len(e)):.3f} ({len(e)} runs)")


def sec_p0(R):
    print("== p0 sweep (v2r_p0sweep): mean total steps / pass-2 steps / time per (d, eps, rho), relative to p0 = 0.1")
    rows = R["v2r_p0sweep"]
    assert all("p0" in r["p"] for r in rows), "p0 not recovered"
    g = defaultdict(list)
    for r in rows:
        f, d, rho = fam(r["case"])
        g[(d, r["p"]["eps"], rho, r["p"]["p0"])].append(r)
    p0s = sorted({k[3] for k in g}, key=float)
    rel = defaultdict(list)
    for d, eps, rho in sorted({k[:3] for k in g}):
        base = mean(r["steps"] for r in g[(d, eps, rho, "0.1")])
        tb = mean(r["time_s"] for r in g[(d, eps, rho, "0.1")])
        parts = []
        for p in p0s:
            rs = g[(d, eps, rho, p)]
            s, t = mean(r["steps"] for r in rs), mean(r["time_s"] for r in rs)
            rel[p].append((s / base, t / tb, rrmse(rs) / float(eps)))
            parts.append(f"p0={p}: {s / 1e3:.0f}k ({s / base:.2f}) t={t:.0f}s ({t / tb:.2f}) lev={mean(r['levels'] for r in rs):.1f} "
                         f"err/eps={rrmse(rs) / float(eps):.2f}")
        print(f"  d={d} eps={eps} rho={rho:.0e}: " + "; ".join(parts))
    for p in p0s:
        v = rel[p]
        print(f"  p0={p}: steps rel to 0.1 geo-mean {math.exp(mean(math.log(x[0]) for x in v)):.2f} "
              f"(range {min(x[0] for x in v):.2f}-{max(x[0] for x in v):.2f}); time {math.exp(mean(math.log(x[1]) for x in v)):.2f}; "
              f"err/eps median {st.median(x[2] for x in v):.2f}")
    for p in p0s:
        pf = float(p)
        print(f"  g(p0) = (1-p0)/(p0 log^2(1/p0)) = {(1 - pf) / (pf * math.log(1 / pf) ** 2):.3f} "
              f"(rel to 0.1: {((1 - pf) / (pf * math.log(1 / pf) ** 2)) / (0.9 / (0.1 * math.log(10) ** 2)):.2f})")


def sec_ecoli(R):
    print("== e_coli_core, all reactions: hybrid billiard (3 seeds) vs hybrid CRHMC cweight=0 (2 seeds), no exact answers")
    rows = R["ecoli"]
    g = defaultdict(lambda: defaultdict(list))
    for r in rows:
        stem = os.path.splitext(r["case"])[0]
        g[stem]["crhmc" if "sampler" in r["p"] else "billiard"].append(r)
    diffs, both, lr = [], 0, []
    for stem, v in g.items():
        b, c = v.get("billiard", []), v.get("crhmc", [])
        if b:
            lr.append(mean(r["log_rho_hat"] for r in b))
        if b and c:
            both += 1
            diffs.append(mean(r["log_rho_hat"] for r in c) - mean(r["log_rho_hat"] for r in b))
    print(f"  cases {len(g)}, with both samplers {both}; log rho range [{min(lr):.1f}, {max(lr):.1f}], "
          f"median {st.median(lr):.1f}")
    ad = sorted(abs(x) for x in diffs)
    print(f"  |mean log rho CRHMC - billiard|: median {st.median(ad):.3f}, 90% {ad[int(0.9 * len(ad))]:.3f}, max {ad[-1]:.3f}; "
          f"mean signed {mean(diffs):+.3f}")
    print(f"    within 0.1: {sum(x <= 0.1 for x in ad)}, within 0.2: {sum(x <= 0.2 for x in ad)}, of {len(ad)}")
    sb = [st.pstdev([r["log_rho_hat"] for r in v["billiard"]]) for v in g.values() if len(v.get("billiard", [])) > 1]
    print(f"  billiard seed sd of log rho: median {st.median(sb):.3f}, max {max(sb):.3f}")
    for lab in ("billiard", "crhmc"):
        rs = [r for v in g.values() for r in v.get(lab, [])]
        print(f"  {lab}: runs {len(rs)}, mean time {mean(r['time_s'] for r in rs):.1f}s, max {max(r['time_s'] for r in rs):.0f}s, "
              f"mean steps {mean(r['steps'] for r in rs) / 1e3:.0f}k")
    print(f"  timeouts in the clean rerun: {len(timeouts('v2r_ecoli'))}; in the first 1305 jobs: "
          f"{len([j for j in timeouts('v2_ecoli') if j not in R['ecoli_rerun_jobs']])}")


def main():
    want = sys.argv[1:] or "calib tau s10 scaling fixedgeom xrho split p0 ecoli".split()
    R = {}
    for n in ("v2_calib", "v2_split", "v2_d500", "v2_d1000", "v2_fixedgeom", "v2_vertex1000", "v2_xrho", "v2r_p0sweep"):
        R[n] = load(n)
    if "ecoli" in want:
        rerun = load("v2r_ecoli")
        jobs = set(open(os.path.join(RES, "jobs_after", "v2r_ecoli.txt")).read().splitlines())
        first = load("v2_ecoli")
        assert all("job" in r for r in first)
        R["ecoli"] = [r for r in first if r["job"] not in jobs] + rerun
        R["ecoli_rerun_jobs"] = jobs
    for s in want:
        globals()["sec_" + s](R)
        print()


if __name__ == "__main__":
    main()
