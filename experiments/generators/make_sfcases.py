#!/usr/bin/env python3
"""Knockdown cuts on a sparse metabolic model (.sf) for relvol's CRHMC path, optionally on k-fold block products.

No full-dimensional export is needed (unlike make_metabolic.py): relvol's .sfcase runs CRHMC on the sparse form
directly, with volesti's presolve. The cut is v_j <= c0 = lo_j + lambda (hi_j - lo_j), lo/hi = min/max of v_j over
P = {v : S v = 0, l <= v <= u}, from two sparse LPs (HiGHS).

Block products (--copies 1,4,16): the model P^k = P x ... x P has S^k = diag(S, ..., S) and tiled bounds, dimension
k dim(P). A cut on reaction j of the first copy has relative volume rho(P^k, H) = rho(P, H) exactly, so the single
model's estimate is a reference at every k: a validation of relative-volume estimates at dimensions where no volume
algorithm runs.

Usage: make_sfcases.py MODEL.sf OUT [--json MODEL.json] [--k 3] [--seed 1] [--lams 0.1,0.001,1e-05]
                       [--reactions ID|INDEX,...] [--copies 1]
Writes OUT/<model>_x<k>.sf for k > 1 and OUT/<model>[_x<k>]_<reaction>_f<lambda>.sfcase (relative model path, '-',
0-based reaction index, c0).
"""
import argparse
import json
import os
import time

import numpy as np
import scipy.sparse as sp
from scipy.optimize import linprog

ap = argparse.ArgumentParser()
ap.add_argument("sf")
ap.add_argument("out")
ap.add_argument("--json")
ap.add_argument("--k", type=int, default=3)
ap.add_argument("--seed", type=int, default=1)
ap.add_argument("--lams", default="0.1,0.001,1e-05")
ap.add_argument("--reactions", default="")
ap.add_argument("--copies", default="1")
a = ap.parse_args()
t0 = time.time()

model = os.path.splitext(os.path.basename(a.sf))[0]
tok = open(a.sf).read().split()
ms, n, nnz = int(tok[0]), int(tok[1]), int(tok[2])
assert len(tok) == 3 + 3 * nnz + 2 * n, (len(tok), 3 + 3 * nnz + 2 * n)
tr = np.array(tok[3:3 + 3 * nnz], dtype=float).reshape(nnz, 3)
S = sp.csr_matrix((tr[:, 2], (tr[:, 0].astype(int) - 1, tr[:, 1].astype(int) - 1)), shape=(ms, n))
lu = np.array(tok[3 + 3 * nnz:], dtype=float).reshape(n, 2)
vb = [(None if l <= -1e299 else l, None if u >= 1e299 else u) for l, u in lu]

ids, objective = None, []
if a.json:
    rx = json.load(open(a.json))["reactions"]
    assert len(rx) == n, (len(rx), n)
    ids = [r["id"] for r in rx]
    objective = [j for j, r in enumerate(rx) if r.get("objective_coefficient")]


def fva(j):
    e = np.zeros(n)
    e[j] = 1
    lo = linprog(e, A_eq=S, b_eq=np.zeros(ms), bounds=vb, method="highs")
    hi = linprog(-e, A_eq=S, b_eq=np.zeros(ms), bounds=vb, method="highs")
    assert lo.status == 0 and hi.status == 0, (j, lo.message, hi.message)
    return lo.fun, -hi.fun


if a.reactions:
    pick = [ids.index(x) if ids and x in ids else int(x) for x in a.reactions.split(",")]
else:
    special = ("EX_", "DM_", "SK_", "sink_")
    rng = np.random.default_rng(a.seed)
    cand = [j for j in rng.permutation(n) if j not in objective and (ids is None or not ids[j].startswith(special))]
    pick = list(objective)
    for j in cand:                      # first K candidates that are not fixed (FVA range > 0)
        if len(pick) >= len(objective) + a.k:
            break
        lo, hi = fva(int(j))
        if hi - lo > 1e-6 * max(1.0, abs(lo), abs(hi)):
            pick.append(int(j))
ranges = {j: fva(j) for j in pick}
lams = [float(x) for x in a.lams.split(",")]
os.makedirs(a.out, exist_ok=True)

for k in (int(x) for x in a.copies.split(",")):
    name = model if k == 1 else f"{model}_x{k}"
    if k == 1:
        sfrel = os.path.relpath(a.sf, a.out)
    else:
        sfrel = name + ".sf"
        with open(os.path.join(a.out, sfrel), "w") as fo:
            fo.write(f"{k * ms} {k * n} {k * nnz}\n")
            for c in range(k):
                for i, j, v in tr:
                    fo.write(f"{int(i) + c * ms} {int(j) + c * n} {float(v)!r}\n")
            for c in range(k):
                for l, u in lu:
                    fo.write(f"{float(l)!r} {float(u)!r}\n")
    for j in pick:
        lo, hi = ranges[j]
        rid = ids[j] if ids else f"r{j}"
        for lam in lams:
            with open(os.path.join(a.out, f"{name}_{rid}_f{lam:g}.sfcase"), "w") as fo:
                fo.write(f"{sfrel}\n-\n{j}\n{float(lo + lam * (hi - lo))!r}\n")
    print(f"{name}: m={k * ms} n={k * n} nnz={k * nnz}")
print(f"{model}: reactions " + ", ".join(f"{ids[j] if ids else j} [{ranges[j][0]:.4g}, {ranges[j][1]:.4g}]"
                                        for j in pick) + f" ({time.time() - t0:.0f} s)")
