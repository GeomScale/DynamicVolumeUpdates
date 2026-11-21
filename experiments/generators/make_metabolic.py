#!/usr/bin/env python3
"""Knockdown cuts of any metabolic model exported by relvol/tools/simplify_export (volesti PR #520).

Input: PREFIX.poly (relvol polytope {z : A z <= b}), PREFIX.N.npy and PREFIX.shift.npy (v = N z + shift), and
optionally the model's BiGG JSON for reaction ids and the objective. The polytope is the model's flux polytope
P = {v : S v = 0, lb <= v <= ub} itself, so relative volumes agree in both forms.

Preprocessing (once per model, so that relvol needs neither volesti's rounding nor its own LPs):
  - An interior point z* (PR #520's, PREFIX.z0.npy, or else the Chebyshev centre by one LP) and the radius r of the
    largest ball around it; the polytope is rewritten in y = (z - z*) / r, {A y <= (b - A z*) / r}, which contains
    the unit ball around the origin: OUT/<model>.y.poly.
  - Cut (knockdown of reaction j): v_j <= c0_v = lo_j + lambda (hi_j - lo_j), lo/hi = min/max of v_j over P, from two
    sparse LPs on PREFIX.sf (HiGHS; flux variability analysis of the picked reactions). Since
    v_j = shift_j + N_j z* + r N_j y, the cut in y is N_j . y <= (c0_v - shift_j - N_j z*) / r.
Run the .txt cases with relvol keys 'ellround=0 lp=0 preround=R' (hybrid, billiard walk). The .sfcase files are the
same cuts on the sparse model for 'sampler=crhmc' (an independent check: no exact answers here).

Reactions: the objective (if the JSON names one and it is not fixed), then K reactions drawn at random (seeded) among
those that are not fixed (|N_j| > 0) and, when ids are known, not exchange/demand/sink reactions (EX_, DM_, SK_,
sink_).

Writes OUT/<model>.y.poly, OUT/<model>_<reaction>_f<lambda>.txt ('poly:<model>.y.poly', c = N_j, numeric c0) and
OUT/<model>_<reaction>_f<lambda>.sfcase (relative path of PREFIX.sf, '-', reaction index, c0_v).

Usage: make_metabolic.py PREFIX OUT [--json MODEL.json] [--k 10] [--seed 1] [--lams 0.1,0.001,1e-05]
"""
import argparse
import json
import os
import time

import numpy as np
import scipy.sparse as sp
from scipy.optimize import linprog

ap = argparse.ArgumentParser()
ap.add_argument("prefix")
ap.add_argument("out")
ap.add_argument("--json")
ap.add_argument("--k", type=int, default=10)
ap.add_argument("--seed", type=int, default=1)
ap.add_argument("--lams", default="0.1,0.001,1e-05")
a = ap.parse_args()
t0 = time.time()

model = os.path.basename(a.prefix)
N = np.load(a.prefix + ".N.npy")
n, d = N.shape
with open(a.prefix + ".poly") as f:
    vals = np.array(" ".join(l for l in f if not l.startswith("#")).split(), dtype=float)
assert int(vals[0]) == d, (vals[0], d)
m = int(vals[1])
A = vals[2:2 + m * d].reshape(m, d)
b = vals[2 + m * d:2 + m * d + m]
assert len(vals) == 2 + m * d + m

nr = np.linalg.norm(A, axis=1)
if os.path.exists(a.prefix + ".z0.npy"):
    # the simplifier's interior point (written by simplify_export), with the radius of the largest ball around it
    zc = np.load(a.prefix + ".z0.npy")
    rc = float(((b - A @ zc) / nr).min())
    centre = "PR #520 interior point"
else:
    # Chebyshev centre: max r s.t. A z + r |a_i| <= b (one dense LP; slow beyond d ~ 1000)
    res = linprog(np.r_[np.zeros(d), -1.0], A_ub=np.c_[A, nr], b_ub=b, bounds=[(None, None)] * d + [(0, None)],
                  method="highs")
    assert res.status == 0, res.message
    zc, rc = res.x[:d], res.x[d]
    centre = "Chebyshev centre"
assert rc > 0, rc
by = (b - A @ zc) / rc
assert by.min() > 0
print(f"{model}: d={d} m={m} {centre}, inner radius {rc:.6g} ({time.time() - t0:.0f} s)")

ids, objective = None, []
if a.json:
    rx = json.load(open(a.json))["reactions"]
    assert len(rx) == n, (len(rx), n)
    ids = [r["id"] for r in rx]
    objective = [j for j, r in enumerate(rx) if r.get("objective_coefficient")]
norms = np.linalg.norm(N, axis=1)
special = ("EX_", "DM_", "SK_", "sink_")
cand = [j for j in range(n) if norms[j] > 1e-9 and j not in objective
        and (ids is None or not ids[j].startswith(special))]
rng = np.random.default_rng(a.seed)
pick = [j for j in objective if norms[j] > 1e-9] + sorted(int(j) for j in rng.choice(cand, size=a.k, replace=False))
lams = [float(x) for x in a.lams.split(",")]

os.makedirs(a.out, exist_ok=True)
ypoly = f"{model}.y.poly"
with open(os.path.join(a.out, ypoly), "w") as fo:
    fo.write(f"# {model}: PR #520 full-dimensional form in y = (z - z*) / r ({centre} z*, radius {float(rc)!r}); "
             f"v = N (z* + r y) + shift\n{d} {m}\n")
    np.savetxt(fo, A, fmt="%.17g")
    fo.write(" ".join(repr(float(x)) for x in by) + "\n")
shift = np.load(a.prefix + ".shift.npy")
# the sparse model, for the flux ranges of the picked reactions
tok = open(a.prefix + ".sf").read().split()
ms, ns_, nnz = int(tok[0]), int(tok[1]), int(tok[2])
assert ns_ == n, (ns_, n)
tr = np.array(tok[3:3 + 3 * nnz], dtype=float).reshape(nnz, 3)
S = sp.csr_matrix((tr[:, 2], (tr[:, 0].astype(int) - 1, tr[:, 1].astype(int) - 1)), shape=(ms, n))
lu = np.array(tok[3 + 3 * nnz:3 + 3 * nnz + 2 * n], dtype=float).reshape(n, 2)
vb = [(None if l <= -1e299 else l, None if u >= 1e299 else u) for l, u in lu]
sfrel = os.path.relpath(a.prefix + ".sf", a.out)
for j in pick:
    c = N[j]
    e = np.zeros(n); e[j] = 1
    lo = linprog(e, A_eq=S, b_eq=np.zeros(ms), bounds=vb, method="highs")
    hi = linprog(-e, A_eq=S, b_eq=np.zeros(ms), bounds=vb, method="highs")
    assert lo.status == 0 and hi.status == 0, (j, lo.message, hi.message)
    vlo, vhi = lo.fun, -hi.fun                                  # v_j range (flux units)
    off = shift[j] + c @ zc                                     # v_j = off + r (N_j . y)
    name = ids[j] if ids else f"r{j}"
    for lam in lams:
        c0v = vlo + lam * (vhi - vlo)
        c0 = (c0v - off) / rc
        with open(os.path.join(a.out, f"{model}_{name}_f{lam:g}.txt"), "w") as fo:
            fo.write(f"# {model}: knockdown of {name} (index {j}): v_j <= lo + {lam:g} (hi - lo), v_j range "
                     f"[{vlo:.6g}, {vhi:.6g}]; dim {d}, {m} facets; y-coordinates (relvol: ellround=0 lp=0)\n")
            fo.write(f"poly:{ypoly}\n")
            fo.write(" ".join(repr(float(x)) for x in c) + "\n")
            fo.write(f"{float(c0)!r}\nnan\n")
        with open(os.path.join(a.out, f"{model}_{name}_f{lam:g}.sfcase"), "w") as fo:
            fo.write(f"{sfrel}\n-\n{j}\n{float(c0v)!r}\n")
print(f"{model}: n={n} candidates={len(cand)} reactions={[(ids[j] if ids else j) for j in pick]} "
      f"({time.time() - t0:.0f} s)")
