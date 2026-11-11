#!/usr/bin/env python3
"""Build report/results.html: a self-contained page (inline SVG, no external assets) from results/*.csv.

Usage: make_report.py            (writes results/report.html from results/laptop, or $RELVOL_RESULTS)
"""
import csv
import html
import math
import os
import re
from collections import defaultdict

from report import COLS, EXACT, RES, label

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(RES, "..", "report.html")
DS = [10, 20, 50, 100, 200]
RHOS = [1e-1, 1e-3, 1e-6, 1e-10]
RHO_TXT = {1e-1: "ρ = 10⁻¹", 1e-3: "ρ = 10⁻³", 1e-6: "ρ = 10⁻⁶", 1e-10: "ρ = 10⁻¹⁰"}
ALL_EXP = "e1_split,e3_note,e2_naive,e4_direct,e6_ksens,e7_heavy,e8_extra,e9_note_d200,e10_hybrid"


# ------------------------------------------------------------------------------------------------ data

def pooled(exps=ALL_EXP):
    """(label, d, rho) -> n, rrmse, t, t10, bad; the same pooling as report.py."""
    runs, aborted = defaultdict(list), defaultdict(int)
    for e in exps.split(","):
        fn = os.path.join(RES, e + ".csv")
        for row in csv.reader(open(fn)):
            r = dict(zip(COLS, row))
            if not re.match(EXACT, r["case"]):
                continue
            rho = float(re.search(r"_r([\de.+-]+)\.txt", r["case"]).group(1))
            runs[(label(r["method"], r["params"]), int(r["d"]), rho)].append(r)
        lg = fn + ".log"
        if os.path.exists(lg):
            for line in open(lg):
                if line.startswith("FAIL rc=-15 "):
                    continue
                m = re.match(r"(FAIL|TIMEOUT)\S* .*?(cases/(\S+)\.txt) (\w+) (.*)", line.strip())
                if not m or not re.match(EXACT, m.group(3)):
                    continue
                kv = dict(x.split("=") for x in m.group(5).split() if "=" in x)
                meth, d = m.group(4), int(re.search(r"_d(\d+)_", m.group(3)).group(1))
                rho = float(re.search(r"_r([\de.+-]+)$", m.group(3)).group(1))
                lab = {"naive": f"naive {kv.get('walk', 'abw')}", "note": f"note W={4 * d * d + 500}",
                       "split": f"split N={kv.get('N', 1000)} k={kv.get('k', 1)}",
                       "hybrid": f"hybrid eps={kv.get('eps', 0.1)}"}.get(meth, f"direct N={kv.get('N')}")
                aborted[(lab, d, rho)] += 1
    out = {}
    for k in set(runs) | set(aborted):
        rs, bad, errs = runs.get(k, []), aborted.get(k, 0), []
        for r in rs:
            lh, ex = float(r["log_rho_hat"]), float(r["log_rho_exact"])
            if not math.isfinite(lh) or abs(lh - ex) > math.log(10):
                bad += 1
            else:
                errs.append(math.exp(lh - ex) - 1)
        t = sum(float(r["time_s"]) for r in rs) / len(rs) if rs else float("nan")
        rr = math.sqrt(sum(e * e for e in errs) / len(errs)) if errs else float("nan")
        out[k] = dict(n=len(rs) + aborted.get(k, 0), rrmse=rr, t=t, t10=t * (rr / 0.1) ** 2, bad=bad)
    return out


def naive_cube_split():
    """Naive on the cube families: RMS error of log vol(P) (round cube) vs log vol(P ∩ H) (cut, rounded)."""
    g = defaultdict(list)
    for row in csv.reader(open(os.path.join(RES, "e2_naive.csv"))):
        r = dict(zip(COLS, row))
        if not r["case"].startswith("cube_"):
            continue
        d, lvp, lr, lex = int(r["d"]), float(r["extra"]), float(r["log_rho_hat"]), float(r["log_rho_exact"])
        if math.isfinite(lr) and math.isfinite(lvp):
            exp_p = d * math.log(2)
            g[d].append((lvp - exp_p, lr + lvp - lex - exp_p, lr - lex, float(r["time_s"])))
    rms = lambda xs: math.sqrt(sum(x * x for x in xs) / len(xs))
    return [(d, len(a), rms([x[0] for x in a]), rms([x[1] for x in a]), rms([x[2] for x in a]),
             sum(x[3] for x in a) / len(a)) for d, a in sorted(g.items())]


def nonexact():
    """case -> method -> (n, mean log10 rho, sd, mean time)."""
    g = defaultdict(lambda: defaultdict(list))
    for row in csv.reader(open(os.path.join(RES, "e5_nonexact.csv"))):
        r = dict(zip(COLS, row))
        lh = float(r["log_rho_hat"])
        if math.isfinite(lh):
            g[r["case"].replace(".txt", "")][r["method"]].append((lh / math.log(10), float(r["time_s"]), int(r["d"])))
    out = {}
    for c, ms in g.items():
        out[c] = {}
        for m, xs in ms.items():
            mu = sum(x[0] for x in xs) / len(xs)
            sd = math.sqrt(sum((x[0] - mu) ** 2 for x in xs) / max(1, len(xs) - 1))
            out[c][m] = (len(xs), mu, sd, sum(x[1] for x in xs) / len(xs), xs[0][2])
    return out


# ------------------------------------------------------------------------------------------------ svg

def fmt(v):
    if v >= 100:
        return f"{v:,.0f}"
    if v >= 1:
        return f"{v:.3g}"
    return f"{v:.2g}"


class Axis:
    def __init__(self, lo, hi, a, b, log):
        self.lo, self.hi, self.a, self.b, self.log = lo, hi, a, b, log

    def __call__(self, v):
        f = (math.log10(v) - math.log10(self.lo)) / (math.log10(self.hi) - math.log10(self.lo)) if self.log \
            else (v - self.lo) / (self.hi - self.lo)
        return self.a + f * (self.b - self.a)


def chart(series, *, xr, yr, xticks, yticks, xlog=True, ylog=False, xlab="", ylab="", w=900, h=330,
          guides=(), endlabels=True, lines=True, yfmt=fmt, xfmt=fmt, iso=()):
    """series: list of (name, slot, [(x, y, tip)]); guides: list of (slot, y) thin reference lines;
    iso: T10 values for hairlines y = 0.1 sqrt(T10 / x) (equal cost for 10 % error; log-log axes only)."""
    ml, mr, mt, mb = 52, (96 if endlabels else 16), 12, 40
    X = Axis(*xr, ml, w - mr, xlog)
    Y = Axis(*yr, h - mb, mt, ylog)
    s = [f'<svg viewBox="0 0 {w} {h}" class="chart" role="img">']
    for v in yticks:
        y = Y(v)
        s.append(f'<line class="grid" x1="{ml}" x2="{w - mr}" y1="{y:.1f}" y2="{y:.1f}"/>')
        s.append(f'<text class="tick" x="{ml - 6}" y="{y + 4:.1f}" text-anchor="end">{yfmt(v)}</text>')
    s.append(f'<line class="base" x1="{ml}" x2="{w - mr}" y1="{h - mb}" y2="{h - mb}"/>')
    for v in xticks:
        x = X(v)
        s.append(f'<text class="tick" x="{x:.1f}" y="{h - mb + 16}" text-anchor="middle">{xfmt(v)}</text>')
    if xlab:
        s.append(f'<text class="axl" x="{(ml + w - mr) / 2:.0f}" y="{h - 6}" text-anchor="middle">{xlab}</text>')
    if ylab:
        s.append(f'<text class="axl" x="12" y="{(mt + h - mb) / 2:.0f}" text-anchor="middle" '
                 f'transform="rotate(-90 12 {(mt + h - mb) / 2:.0f})">{ylab}</text>')
    for slot, v in guides:
        y = Y(v)
        s.append(f'<line class="guide" style="stroke:var(--s{slot})" x1="{ml}" x2="{w - mr}" y1="{y:.1f}" y2="{y:.1f}"/>')
    for t10 in iso:
        xs = [xr[0] * (xr[1] / xr[0]) ** (i / 60) for i in range(61)]
        pts = [(x, 0.1 * math.sqrt(t10 / x)) for x in xs]
        pts = [p for p in pts if yr[0] <= p[1] <= yr[1]]
        if len(pts) > 1:
            d = " ".join(f"{'M' if i == 0 else 'L'}{X(p[0]):.1f},{Y(p[1]):.1f}" for i, p in enumerate(pts))
            s.append(f'<path class="iso" d="{d}"/>')
            lx, ly = pts[0] if Y(pts[0][1]) > mt + 10 else pts[min(len(pts) - 1, 4)]
            s.append(f'<text class="isol" x="{X(lx) + 4:.1f}" y="{Y(ly) - 4:.1f}">T10 = {fmt(t10)} s</text>')
    ends = []
    for name, slot, pts in series:
        pts = [p for p in pts if p[1] is not None and math.isfinite(p[1]) and p[1] > 0]
        if not pts:
            continue
        if lines and len(pts) > 1:
            d = " ".join(f"{'M' if i == 0 else 'L'}{X(p[0]):.1f},{Y(p[1]):.1f}" for i, p in enumerate(pts))
            s.append(f'<path class="ln" style="stroke:var(--s{slot})" d="{d}"/>')
        for p in pts:
            cx, cy = X(p[0]), Y(p[1])
            s.append(f'<circle class="dot" style="fill:var(--s{slot})" cx="{cx:.1f}" cy="{cy:.1f}" r="4.5"/>')
            s.append(f'<circle class="hit" cx="{cx:.1f}" cy="{cy:.1f}" r="11" tabindex="0" '
                     f'data-tip="{html.escape(p[2])}"/>')
        ends.append((Y(pts[-1][1]), X(pts[-1][0]), name))
    if endlabels:
        ends.sort()
        for i, (y, x, name) in enumerate(ends):
            near = [abs(y - o[0]) < 13 for j, o in enumerate(ends) if j != i]
            if not any(near):   # converging labels: legend + tooltip carry identity instead
                s.append(f'<text class="endl" x="{x + 9:.1f}" y="{y + 4:.1f}">{name}</text>')
    s.append("</svg>")
    return "\n".join(s)


def legend(items):
    return '<div class="legend">' + "".join(
        f'<span><i style="background:var(--s{slot})"></i>{html.escape(n)}</span>' for n, slot in items) + "</div>"


def table(head, rows, cls=""):
    s = [f'<table class="{cls}"><thead><tr>' + "".join(f"<th>{h}</th>" for h in head) + "</tr></thead><tbody>"]
    for r in rows:
        s.append("<tr>" + "".join(f"<td>{c}</td>" for c in r) + "</tr>")
    return "\n".join(s) + "</tbody></table>"


def details(summary, inner):
    return f"<details><summary>{summary}</summary>{inner}</details>"


def fig(title, sub, body, tbl=""):
    return f'<figure><figcaption><b>{title}</b><span>{sub}</span></figcaption>{body}{tbl}</figure>'


# ------------------------------------------------------------------------------------------------ page

def num(v, nd=3):
    return "–" if v is None or not math.isfinite(v) else f"{v:.{nd}f}"


def secs(v):
    if v is None or not math.isfinite(v):
        return "–"
    return f"{v:.3f}" if v < 1 else (f"{v:.2f}" if v < 10 else f"{v:.1f}")


def main():
    P = pooled()
    SPL, NOTE, NAIVE, DIR = "split N=1000 k=3", None, "naive bw", "direct N=100000"
    note = lambda d: f"note W={4 * d * d + 500}"
    get = lambda lab, d, r: P.get((lab, d, r))
    parts = []

    # ---- Fig 1: splitting accuracy vs d
    pred = {1e-1: 1.5, 1e-3: 3.5, 1e-6: 6.5, 1e-10: 10.5}
    ser, rows = [], []
    for i, r in enumerate(RHOS, 1):
        pts = []
        for d in DS:
            q = get(SPL, d, r)
            pts.append((d, q["rrmse"], f"splitting, d = {d}, {RHO_TXT[r]}<br>relative RMSE {q['rrmse']:.3f} "
                        f"({q['n']} runs)<br>mean time {secs(q['t'])} s"))
        ser.append((RHO_TXT[r], i, pts))
        rows.append([RHO_TXT[r]] + [num(get(SPL, d, r)["rrmse"]) for d in DS] + [num(math.sqrt(pred[r] * 9 / 1000))])
    parts.append(fig(
        "1 · Splitting: error does not grow with dimension",
        "Relative RMSE of ρ̂ against the exact ρ, N = 1000 points per level, k = 3 walk steps between points, pooled over "
        "the five exact families (50–100 runs per point). Thin lines: independent-sample prediction √(L·9/N).",
        legend([(RHO_TXT[r], i) for i, r in enumerate(RHOS, 1)]) +
        chart(ser, xr=(8, 250), yr=(0, 0.5), xticks=DS, yticks=[0, 0.1, 0.2, 0.3, 0.4, 0.5],
              xlab="dimension d (log scale)", ylab="relative RMSE",
              guides=[(i, math.sqrt(pred[r] * 9 / 1000)) for i, r in enumerate(RHOS, 1)],
              yfmt=lambda v: f"{v:.1f}"),
        details("Table", table(["", *[f"d = {d}" for d in DS], "predicted"], rows))))

    # ---- Fig 2: splitting time vs d
    ser, rows = [], []
    for i, r in enumerate(RHOS, 1):
        ser.append((RHO_TXT[r], i, [(d, get(SPL, d, r)["t"], f"splitting, d = {d}, {RHO_TXT[r]}<br>mean time "
                                     f"{secs(get(SPL, d, r)['t'])} s") for d in DS]))
        rows.append([RHO_TXT[r]] + [secs(get(SPL, d, r)["t"]) for d in DS])
    parts.append(fig(
        "2 · Splitting: wall time per run",
        "Same runs as figure 1. The number of walk steps does not depend on d; only the cost of one step does. "
        "Laptop, one core per run.",
        legend([(RHO_TXT[r], i) for i, r in enumerate(RHOS, 1)]) +
        chart(ser, xr=(8, 250), yr=(0.003, 10), ylog=True, xticks=DS, yticks=[0.01, 0.1, 1, 10],
              xlab="dimension d (log scale)", ylab="seconds (log scale)"),
        details("Table (seconds)", table(["", *[f"d = {d}" for d in DS]], rows))))

    # ---- Fig 3: T10 small multiples
    meths = [("splitting", 1, lambda d: SPL), ("note's algorithm", 2, note), ("naive (two volumes)", 3, lambda d: NAIVE),
             ("direct Monte Carlo", 4, lambda d: DIR), ("hybrid ε = 0.03", 5, lambda d: "hybrid eps=0.03")]
    panels, rows = [], []
    for r in RHOS:
        ser = []
        for name, slot, lab in meths:
            pts = []
            for d in DS:
                q = get(lab(d), d, r)
                if not q or not math.isfinite(q["t10"]):
                    continue
                tip = (f"{name}, d = {d}, {RHO_TXT[r]}<br>T10 {secs(q['t10'])} s<br>one run: {secs(q['t'])} s, "
                       f"RMSE {q['rrmse']:.3f}<br>runs {q['n']}, failed or &gt;10× off {q['bad']}")
                pts.append((d, q["t10"], tip))
            ser.append((name, slot, pts))
        panels.append(f'<div class="panel"><h4>{RHO_TXT[r]}</h4>' +
                      chart(ser, xr=(8, 250), yr=(0.0005, 400), ylog=True, xticks=DS,
                            yticks=[0.001, 0.01, 0.1, 1, 10, 100], w=470, h=270, endlabels=False,
                            ylab="T10, s (log)") + "</div>")
        for name, slot, lab in meths:
            cells = []
            for d in DS:
                q = get(lab(d), d, r)
                if not q:
                    cells.append("–")
                elif not math.isfinite(q["t10"]):
                    cells.append(f"no hits ({q['bad']}/{q['n']})")
                else:
                    cells.append(secs(q["t10"]) + (f' <span class="bad">{q["bad"]}/{q["n"]} bad</span>' if q["bad"] else ""))
            rows.append([RHO_TXT[r], name, *cells])
    parts.append(fig(
        "3 · Cost to reach 10 % error, by method",
        "T10 = time × (RMSE / 0.1)²: the time one run would need for 10 % relative error if error ∝ 1/√cost. "
        "Lower is better. Missing points: naive was not run at d = 200 (not scheduled, for cost); "
        "direct Monte Carlo had no hits at ρ ≤ 10⁻⁶. Naive also fails outright on part of d ≥ 50 (table).",
        legend([(n, s) for n, s, _ in meths]) + '<div class="grid4">' + "".join(panels) + "</div>",
        details("Table (T10 in seconds; “bad” = aborted, no estimate, or more than 10× off)",
                table(["", "method", *[f"d = {d}" for d in DS]], rows, "small"))))

    # ---- Fig 4: d = 100 one-run time vs error
    ser = []
    cfgs = [("splitting", 1, [("split N=1000 k=3", "N = 10³"), ("split N=10000 k=3", "N = 10⁴")]),
            ("note's algorithm", 2, [(note(100), "W = 4d² + 500")]),
            ("naive (two volumes)", 3, [(NAIVE, "ε = 0.1 each")])]
    rows = []
    for name, slot, labs in cfgs:
        for lab, cfg in labs:
            pts = []
            for r in RHOS:
                q = get(lab, 100, r)
                if not q or not math.isfinite(q["rrmse"]):
                    continue
                pts.append((q["t"], q["rrmse"], f"{name} ({cfg}), {RHO_TXT[r]}<br>one run {secs(q['t'])} s, "
                            f"RMSE {q['rrmse']:.3f}<br>T10 {secs(q['t10'])} s"))
                rows.append([name, cfg, RHO_TXT[r], secs(q["t"]), num(q["rrmse"]), secs(q["t10"]),
                             f"{q['bad']}/{q['n']}"])
            if slot == 3:   # naive: its time is not monotone in rho (failing runs), so dots only
                ser.extend((name, slot, [p]) for p in pts)
            else:
                ser.append((name, slot, pts))
    parts.append(fig(
        "4 · d = 100: what one run costs and what it delivers",
        "Each dot is one (method, ρ) cell: mean wall time of a single run against its relative RMSE. With N = 10³, "
        "splitting takes 0.4–1.2 s for 9–35 % error; the note's algorithm cannot run below its window, which puts "
        "it at 5–60 s for 1.4–5 % error. Each line joins ρ = 10⁻¹ (left) to 10⁻¹⁰ (right) for one configuration; "
        "splitting has two (N = 10³ and N = 10⁴, the latter at ρ = 10⁻⁶ and 10⁻¹⁰ only); naive is shown as dots. "
        "Grey diagonals: equal T10. Per unit of accuracy the note and splitting are about equal here; naive is "
        "3–120× worse than splitting.",
        legend([(n, s) for n, s, _ in cfgs]) +
        chart(ser, xr=(0.2, 100), yr=(0.008, 0.5), xlog=True, ylog=True, endlabels=False, iso=(1, 10, 100),
              xticks=[0.3, 1, 3, 10, 30, 100], yticks=[0.01, 0.03, 0.1, 0.3], xlab="seconds per run (log)",
              ylab="relative RMSE (log)"),
        details("Table", table(["method", "configuration", "ρ", "time s", "RMSE", "T10 s", "bad/runs"], rows))))

    # ---- Fig 5: hybrid calibration
    ser, rows = [], []
    for i, e in enumerate(["0.3", "0.1", "0.03"], 1):
        pts = []
        for d in DS:
            vals = [get(f"hybrid eps={e}", d, r) for r in RHOS]
            ratios = [q["rrmse"] / float(e) for q in vals if q and math.isfinite(q["rrmse"])]
            if not ratios:
                continue
            lo, hi, mid = min(ratios), max(ratios), sum(ratios) / len(ratios)
            pts.append((d, mid, f"hybrid, ε = {e}, d = {d}<br>RMSE/ε: mean {mid:.2f} over the 4 ρ (range {lo:.2f}–{hi:.2f})"))
            rows.append([f"ε = {e}", d] + [num(q["rrmse"] / float(e), 2) if q else "–" for q in vals] +
                        [secs(sum(q["t"] for q in vals) / 4)])
        ser.append((f"ε = {e}", i, pts))
    parts.append(fig(
        "5 · Hybrid: the delivered error follows the requested ε at every d",
        "Hybrid = splitting's quantile planes (pilot, 500 points per level) + per level 4 chains stopped when the "
        "effective sample size of the indicator reaches (1−r)/(r ε_i²). Each dot: RMSE/ε averaged over ρ = 10⁻¹ … 10⁻¹⁰ "
        "(15–25 runs per ρ). 1 means the target is met exactly. The note's window delivered 0.06–1.3 ε on the same cases.",
        legend([(f"ε = {e}", i) for i, e in enumerate(["0.3", "0.1", "0.03"], 1)]) +
        chart(ser, xr=(8, 250), yr=(0, 1.6), xticks=DS, yticks=[0, 0.5, 1.0, 1.5], xlab="dimension d (log scale)",
              ylab="RMSE / ε", guides=[(2, 1.0)], yfmt=lambda v: f"{v:.1f}"),
        details("Table (RMSE/ε per ρ; mean time per run)",
                table(["ε", "d", *[RHO_TXT[r] for r in RHOS], "time s"], rows))))

    # ---- naive decomposition
    rows = [[d, n, num(a), num(b), num(c), secs(t)] for d, n, a, b, c, t in naive_cube_split()]
    naive_tbl = table(["d", "runs", "log vol(P): uncut cube", "log vol(P ∩ H): cut body", "log ρ̂", "time s"], rows)

    # ---- k sensitivity
    rows = []
    for d in (100, 200):
        for r in RHOS:
            rows.append([d, RHO_TXT[r]] + [
                f"{secs(get(f'split N=1000 k={k}', d, r)['t10'])} ({num(get(f'split N=1000 k={k}', d, r)['rrmse'], 2)})"
                for k in (1, 3, 10)])
    k_tbl = table(["d", "ρ", "k = 1", "k = 3", "k = 10"], rows)

    # ---- cross-check
    NE = nonexact()
    rows = []
    for c in sorted(NE, key=lambda c: (c.split("_")[0], int(re.search(r"_[dn](\d+)_", c).group(1)), c)):
        ms = NE[c]
        sp, nv = ms.get("split"), ms.get("naive")
        rows.append([c, sp[4] if sp else nv[4],
                     f"{sp[1]:.3f} ± {sp[2]:.3f}" if sp else "–", secs(sp[3]) if sp else "–",
                     f"{nv[1]:.3f} ± {nv[2]:.3f}" if nv else "–", secs(nv[3]) if nv else "–"])
    ne_tbl = table(["case", "d", "splitting log₁₀ ρ̂ (mean ± sd)", "time s", "naive log₁₀ ρ̂", "time s"], rows, "small")

    page = TEMPLATE.format(figs="\n".join(parts), naive_tbl=naive_tbl, k_tbl=k_tbl, ne_tbl=ne_tbl)
    os.makedirs(os.path.dirname(OUT), exist_ok=True)
    open(OUT, "w").write(page)
    print(os.path.abspath(OUT))


TEMPLATE = """<!DOCTYPE html>
<html lang="en"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width, initial-scale=1">
<title>Relative volume of a cut: results</title>
<style>
.viz-root {{ color-scheme: light; --surface:#fcfcfb; --page:#f9f9f7; --ink:#0b0b0b; --ink2:#52514e; --muted:#898781;
  --grid:#e1e0d9; --base:#c3c2b7; --ring:rgba(11,11,11,.10);
  --s1:#2a78d6; --s2:#eb6834; --s3:#1baf7a; --s4:#eda100; --s5:#e87ba4; --crit:#d03b3b; }}
@media (prefers-color-scheme: dark) {{ :root:where(:not([data-theme="light"])) .viz-root {{ color-scheme: dark;
  --surface:#1a1a19; --page:#0d0d0d; --ink:#f0efec; --ink2:#c3c2b7; --muted:#898781; --grid:#2c2c2a; --base:#383835;
  --ring:rgba(255,255,255,.10); --s1:#3987e5; --s2:#d95926; --s3:#199e70; --s4:#c98500; --s5:#d55181; --crit:#e66767; }} }}
:root[data-theme="dark"] .viz-root {{ color-scheme: dark; --surface:#1a1a19; --page:#0d0d0d; --ink:#f0efec;
  --ink2:#c3c2b7; --muted:#898781; --grid:#2c2c2a; --base:#383835; --ring:rgba(255,255,255,.10);
  --s1:#3987e5; --s2:#d95926; --s3:#199e70; --s4:#c98500; --s5:#d55181; --crit:#e66767; }}
body {{ margin:0; }}
.viz-root {{ background:var(--page); color:var(--ink); font:15px/1.55 system-ui,-apple-system,"Segoe UI",sans-serif;
  min-height:100vh; }}
main {{ max-width:1040px; margin:0 auto; padding:32px 24px 64px; }}
h1 {{ font-size:26px; margin:0 0 4px; }} h2 {{ font-size:19px; margin:40px 0 8px; }}
h4 {{ margin:0 0 2px; font-size:13px; font-weight:600; color:var(--ink2); }}
p, li {{ color:var(--ink); max-width:78ch; }} .sub {{ color:var(--ink2); margin:0 0 24px; }}
figure {{ background:var(--surface); border:1px solid var(--ring); border-radius:10px; padding:18px 20px 12px;
  margin:20px 0; }}
figcaption b {{ display:block; font-size:16px; }} figcaption span {{ display:block; color:var(--ink2); font-size:13.5px;
  margin:2px 0 10px; max-width:96ch; }}
.chart {{ width:100%; height:auto; display:block; }}
.chart .grid {{ stroke:var(--grid); stroke-width:1; }} .chart .base {{ stroke:var(--base); stroke-width:1; }}
.chart .tick {{ fill:var(--muted); font-size:11px; font-variant-numeric:tabular-nums; }}
.chart .axl {{ fill:var(--ink2); font-size:11.5px; }} .chart .endl {{ fill:var(--ink2); font-size:12px; }}
.chart .ln {{ fill:none; stroke-width:2; stroke-linejoin:round; stroke-linecap:round; }}
.chart .guide {{ stroke-width:1; opacity:.45; }}
.chart .iso {{ fill:none; stroke:var(--base); stroke-width:1; }}
.chart .isol {{ fill:var(--muted); font-size:11px; }}
.chart .dot {{ stroke:var(--surface); stroke-width:2; }}
.chart .hit {{ fill:transparent; cursor:default; outline:none; }}
.chart .hit:focus-visible {{ stroke:var(--ink2); stroke-width:1.5; }}
.legend {{ display:flex; flex-wrap:wrap; gap:6px 18px; font-size:13px; color:var(--ink2); margin:0 0 6px; }}
.legend i {{ display:inline-block; width:14px; height:4px; border-radius:2px; margin-right:6px; vertical-align:middle; }}
.grid4 {{ display:grid; grid-template-columns:repeat(2, 1fr); gap:8px 24px; }}
@media (max-width:720px) {{ .grid4 {{ grid-template-columns:1fr; }} }}
details {{ margin:8px 0 4px; font-size:13px; }} summary {{ color:var(--ink2); cursor:pointer; }}
table {{ border-collapse:collapse; margin:8px 0; font-size:13px; font-variant-numeric:tabular-nums; }}
th, td {{ padding:4px 10px; border-bottom:1px solid var(--grid); text-align:right; }}
th:first-child, td:first-child {{ text-align:left; }} th {{ color:var(--ink2); font-weight:600; }}
table.small {{ font-size:12px; }} .bad {{ color:var(--crit); white-space:nowrap; }}
.cards {{ display:grid; grid-template-columns:repeat(auto-fit, minmax(230px, 1fr)); gap:12px; margin:8px 0 8px; }}
.card {{ background:var(--surface); border:1px solid var(--ring); border-radius:10px; padding:14px 16px; }}
.card .l {{ color:var(--ink2); font-size:13px; }} .card .v {{ font-size:24px; font-weight:600; margin:2px 0; }}
.card .n {{ color:var(--ink2); font-size:12.5px; }}
#tip {{ position:fixed; z-index:9; pointer-events:none; background:var(--surface); color:var(--ink);
  border:1px solid var(--ring); box-shadow:0 4px 14px rgba(0,0,0,.14); border-radius:8px; padding:7px 10px;
  font-size:12.5px; line-height:1.45; max-width:300px; }}
code {{ font-size:13px; }}
</style></head>
<body><div class="viz-root"><main>
<h1>Relative volume of a cut: prototype vs the note vs naive</h1>
<p class="sub">ρ = vol(P ∩ {{c·x ≤ c₀}}) / vol(P). Prototype and benchmark of 6 Nov 2026,
<code>research_dynamic_volume_update/</code>. About 5,000 runs, 100 cases with exact ρ (d = 10 … 200,
ρ = 10⁻¹ … 10⁻¹⁰), plus random H-polytopes and Birkhoff polytopes as cross-checks.</p>

<div class="cards">
<div class="card"><div class="l">Splitting error at ρ = 10⁻¹⁰</div><div class="v">0.26–0.39</div>
<div class="n">relative RMSE, the same for every d from 10 to 200 (N = 1000)</div></div>
<div class="card"><div class="l">Splitting at d = 200, ρ = 10⁻¹⁰</div><div class="v">4.4 s</div>
<div class="n">one run, one laptop core</div></div>
<div class="card"><div class="l">Hybrid: error follows ε</div><div class="v">0.67–1.27 ε</div>
<div class="n">per walk step all three estimators are within ~2×; the note cannot run cheaply (1–9 min at d = 200)</div></div>
<div class="card"><div class="l">Naive at d ≥ 50</div><div class="v">1 in 5 runs fail</div>
<div class="n">aborts after rounding, or off by e¹⁴⁰; best method only at d ≤ 20</div></div>
</div>

<h2>The methods</h2>
<ul>
<li><b>Splitting</b> (the prototype): adaptive multilevel splitting. Sample N points, set the next threshold at the
10 % quantile of c·x, restart walks from the points below it, repeat until c₀ is reached;
ρ̂ = 0.1<sup>L</sup> × final fraction. Billiard walk, re-whitened at every level in the current coordinates.</li>
<li><b>The note's algorithm</b>, implemented on equal terms: same walk, rounding and whitening; U/L t-tests and a binary
search for each threshold (one sample reused per search); sliding-window ratio estimates with W = 4d² + 500.</li>
<li><b>Naive</b>: two independent volesti volumes (cooling balls, BilliardWalk, ε = 0.1 each), each body rounded first
with volesti's max-inscribed-ellipsoid rounding, then ρ̂ = vol(P ∩ H) / vol(P).</li>
<li><b>Direct Monte Carlo</b>: 10⁵ near-uniform points in P, ρ̂ = fraction below c₀.</li>
</ul>
<p>Exact cases: cube cut along a coordinate and along the diagonal (Irwin–Hall), simplex cuts, and κ = 10⁴ affine images of
the cube and simplex cases (ρ is affine invariant). Hover a dot for its numbers; each figure has its table.</p>

<h2>Results</h2>
{figs}

<h2>Why naive is weak at high d: the volume algorithm, not the cut body's shape</h2>
<p>Naive already rounds both bodies. On the cube families the error splits into the two volumes: the skinny cut body,
after rounding, is no harder than the perfectly round cube. At d = 100 the cooling-balls volume gives about 26 % error
on the round cube with ε = 0.1, and ρ̂ is the difference of two such logs. RMS errors in natural log:</p>
{naive_tbl}
<p>Rounding is necessary on the κ = 10⁴ images, but it is also where naive breaks. Every abort ("failed to compute an
inner ball") and the e¹⁴⁶ underestimate came after max-ellipsoid rounding of a small cut simplex. Without rounding,
<code>simplex_d100_r1e-06</code> gave log vol −377.28 (exact −377.56) in 24 s instead of 100–160 s.</p>

<h2>Walk steps between points (k)</h2>
<p>T10 in seconds, relative RMSE in parentheses. k = 3 is the cheapest in every cell. A fixed k is not safe, though:
on a random H-polytope at d = 10, k = 3 is about 6 % high, a 4σ bias. A direct Monte Carlo reference with 3·10⁶ points
gives log₁₀ ρ = −1.864, and k = 10 or 30 gives −1.879 ± 0.01. The fix is to choose k from how fast c·x decorrelates
along the chains.</p>
{k_tbl}

<h2>Cross-check without an exact answer</h2>
<p>Splitting with N = 1000, k = 3 (10 runs per case) against naive (3 runs, d ≤ 50). They agree within noise except on
<code>randhpoly_d10</code>: at f = 0.25 that is the k = 3 bias above (confirmed by direct Monte Carlo), and f = 0.1
leans the same way (splitting higher by 0.08 in log₁₀, about 2σ). Splitting alone reaches ρ ≈ 10⁻¹⁰⁴ on the Birkhoff polytope B₁₅
(d = 196).</p>
{ne_tbl}

<h2>What this means for the note</h2>
<ul>
<li>With one sample reused per binary search, the note's algorithm is as efficient as splitting per unit of accuracy.
Taken literally (fresh samples for every probe, Remark 1) the search adds 14–113 % more walk steps (d = 100 down to 10).</li>
<li>Its d² window does not waste effort; it buys more accuracy as d grows. Its apparent T10 advantage at d = 200 is
mostly splitting's fixed setup cost: per walk step, splitting, the note and the hybrid are within ~2× everywhere. The
note sets a floor on the cost of one run (1–9 min at d = 200), and its accuracy is not controlled by ε (0.06–1.3 ε).
The hybrid (quantile planes + ESS-stopped chains) keeps the efficiency and delivers 0.67–1.27 ε at every d.</li>
<li>Open points in the note stand: the search interval [t*, t_curr] is empty after the first step; the edge cases
(ρ = 0, ρ = 1, t_lo) are missing; and the method is multilevel splitting, so the novelty claim does not hold.</li>
<li>Next step worth trying: splitting's one-pass quantile schedule, then one long chain per level stopped by an
effective-sample-size rule on c·x instead of a d²-sized window. Not tested: CRHMC as the sampler, metabolic polytopes.</li>
</ul>

<h2>volesti issues found on the way</h2>
<ul>
<li><b>Cooling balls with AcceleratedBilliardWalk overestimates volumes</b> (e³·⁵ at d = 50, e¹⁴ at d = 100 on the
cube). This is the known W8, same cause and one-line fix. Rvolesti is not affected (its vendored
<code>hpolytope.h</code> predates #361); ovolesti is. The same pattern is in <code>zonoIntersecthpoly.h</code>, not yet
tested. Naive therefore uses BilliardWalk.</li>
<li><b>Max-ellipsoid rounding, then cooling balls, fails on some small cut bodies</b>: no inner ball (uncaught throw),
or an e¹⁴⁶ underestimate. Not W6 (d): log round_val equals log |det T|. Possibly W6 (b)/(c). Repro in
the workspace issue register <code>VOLESTI_ISSUES.md</code>, B24.</li>
<li>lp_solve returned UNBOUNDED, then NUMFAILURE, on the d = 200 κ = 10⁴ cube image, even after rounding. The driver
uses its own barrier LP for min/max of c·x.</li>
</ul>

<h2>Caveats</h2>
<ul>
<li>The note and naive have 5 seeds per case (3 for the note at d = 100), so their RMSE values are rough, about ±30 %.</li>
<li>Laptop timings under light desktop load. During 09:41–10:20 a few diagnostic jobs ran on the SMT sibling of
benchmark CPU 2, which may inflate some split and naive times by up to about 2×. Ratios of 10× or more are unaffected.</li>
<li>T10 assumes error ∝ 1/√cost; for splitting this was checked (N = 10³ → 10⁴ divides the RMSE by 3.1–3.6), for naive
it was not.</li>
</ul>
<p class="sub">Generated by <code>src/make_report.py</code> from <code>results/*.csv</code>. Full write-up:
<code>README.md</code>.</p>
</main><div id="tip" hidden></div></div>
<script>
const tip = document.getElementById("tip");
function place(x, y) {{
  const r = tip.getBoundingClientRect();
  tip.style.left = Math.min(x + 14, innerWidth - r.width - 8) + "px";
  tip.style.top = (y + 14 + r.height > innerHeight ? y - r.height - 10 : y + 14) + "px";
}}
document.querySelectorAll("[data-tip]").forEach(el => {{
  el.addEventListener("mouseenter", e => {{ tip.innerHTML = el.dataset.tip; tip.hidden = false; place(e.clientX, e.clientY); }});
  el.addEventListener("mousemove", e => place(e.clientX, e.clientY));
  el.addEventListener("mouseleave", () => {{ tip.hidden = true; }});
  el.addEventListener("focus", () => {{ const b = el.getBoundingClientRect(); tip.innerHTML = el.dataset.tip;
    tip.hidden = false; place(b.right, b.bottom); }});
  el.addEventListener("blur", () => {{ tip.hidden = true; }});
}});
</script>
</body></html>
"""

if __name__ == "__main__":
    main()
