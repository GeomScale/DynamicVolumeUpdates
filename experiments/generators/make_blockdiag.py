#!/usr/bin/env python3
"""Block-diagonal products P^k of a metabolic y-polytope (make_metabolic.py output), with cuts on the first block.

P^k = P x ... x P (k copies; the uncoupled version of a k-member community model) has dimension k d and k m facets.
A cut on the first block's coordinates has the same relative volume as on P itself, rho(P^k, H) = rho(P, H), so a
well-measured rho on P (d = 289 for iAT_PLT_636) is a reference for every k, and the cost of the methods can be
measured against the dimension at fixed rho and fixed geometry per block. The unit ball around the origin of R^{kd}
lies in P^k (each block's coordinates have norm <= 1), so the relvol keys 'ellround=0 lp=0' apply as for P.

Usage: make_blockdiag.py MODEL.y.poly OUT --k 1,2,4,8,16 --cases CASE.txt [CASE.txt ...]
Writes OUT/<model>_x<k>.y.poly and, per case, OUT/<model>_x<k>_<cut>.txt (exact field: nan; the reference is the
single model's estimate).
"""
import argparse
import os

import numpy as np


def read_poly(fn):
    with open(fn) as f:
        vals = np.array(" ".join(l for l in f if not l.startswith("#")).split(), dtype=float)
    d, m = int(vals[0]), int(vals[1])
    assert len(vals) == 2 + m * d + m
    return vals[2:2 + m * d].reshape(m, d), vals[2 + m * d:]


def read_case(fn):
    lines = [l.strip() for l in open(fn) if l.strip() and not l.startswith("#")]
    assert lines[0].startswith("poly:"), fn
    return np.array(lines[1].split(), dtype=float), lines[2]


ap = argparse.ArgumentParser()
ap.add_argument("poly")
ap.add_argument("out")
ap.add_argument("--k", default="1,2,4,8,16")
ap.add_argument("--cases", nargs="+", required=True)
a = ap.parse_args()
A, b = read_poly(a.poly)
m, d = A.shape
model = os.path.basename(a.poly).replace(".y.poly", "")
os.makedirs(a.out, exist_ok=True)
for k in (int(x) for x in a.k.split(",")):
    name = f"{model}_x{k}"
    with open(os.path.join(a.out, name + ".y.poly"), "w") as fo:
        fo.write(f"# {k} diagonal copies of {model}.y.poly (d = {d}, m = {m}); make_blockdiag.py\n{k * d} {k * m}\n")
        row = np.zeros(k * d)
        for blk in range(k):
            for i in range(m):
                row[:] = 0
                row[blk * d:(blk + 1) * d] = A[i]
                fo.write(" ".join("0" if x == 0 else repr(float(x)) for x in row) + "\n")
        fo.write(" ".join(repr(float(x)) for x in np.tile(b, k)) + "\n")
    for cf in a.cases:
        c, c0 = read_case(cf)
        assert len(c) == d, (cf, len(c), d)
        cut = os.path.basename(cf)[len(model) + 1:-4]
        with open(os.path.join(a.out, f"{name}_{cut}.txt"), "w") as fo:
            fo.write(f"# {name}: cut of {os.path.basename(cf)} on the first block; rho equals that of {model}\n")
            fo.write(f"poly:{name}.y.poly\n")
            fo.write(" ".join(repr(float(x)) for x in np.r_[c, np.zeros((k - 1) * d)]) + "\n")
            fo.write(f"{c0}\nnan\n")
    print(f"{name}: d = {k * d}, m = {k * m}, {len(a.cases)} cases")
