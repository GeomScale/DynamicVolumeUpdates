#!/usr/bin/env python3
"""The referee's family (review 2026-11-29, item 6): a facet translation whose retained fraction still decays
exponentially in d at fixed relative depth. Exact rho in rational arithmetic.

  P_d = {(s, y) in R x R^(d-1): 0 <= s <= 1, 0 <= y_j <= 1 + s},   cut s <= lam (translate the facet s = 0)
  section at s has volume (1+s)^(d-1), so  rho(lam) = ((1+lam)^d - 1) / (2^d - 1)
  At fixed lam in (0,1), log(1/rho) = Theta(d), although the minimising face is a facet.

  growbox_d{d}_r{rho}    rho fixed (lam on the 2^-40 grid, bisected)        same targets as the calibration grid
  growbox_l{lam}_d{d}    lam fixed (geometry fixed, rho decays with d)

Usage: make_cases_growbox.py OUTDIR [--dims 10,20,50,100,200] [--rhos 1e-1,1e-3,1e-6,1e-10] [--lams 0.5,0.1]
       make_cases_growbox.py --check     (Monte Carlo check of the formula at d = 2..6)
"""
import argparse
import math
import os
import sys
from fractions import Fraction

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from make_cases import E, bisect_threshold, write_case, log_frac  # noqa: E402


def growbox(d):
    """rows over (s, y_1..y_{d-1}): -s <= 0, s <= 1, -y_j <= 0, y_j - s <= 1"""
    A = np.zeros((2 * d, d))
    b = np.zeros(2 * d)
    A[0, 0], b[0] = -1, 0
    A[1, 0], b[1] = 1, 1
    for j in range(1, d):
        A[2 * j, j], b[2 * j] = -1, 0
        A[2 * j + 1, j], A[2 * j + 1, 0], b[2 * j + 1] = 1, -1, 1
    return A, b


def rho_exact(d, lam):
    return ((1 + lam) ** d - 1) / (Fraction(2) ** d - 1)


def check():
    rng = np.random.default_rng(1)
    for d in range(2, 7):
        A, b = growbox(d)
        n = 2_000_000
        x = rng.uniform(0, 1, n)
        y = rng.uniform(0, 2, (n, d - 1))
        X = np.column_stack([x, y])
        inside = np.all(X @ A.T <= b, axis=1)
        for lam in (0.5, 0.1):
            mc = np.mean(X[inside, 0] <= lam)
            ex = float(rho_exact(d, Fraction(lam)))
            print(f"d={d} lam={lam}: MC {mc:.5f}  exact {ex:.5f}  ({inside.sum()} points)")


ap = argparse.ArgumentParser()
ap.add_argument("out", nargs="?")
ap.add_argument("--dims", default="10,20,50,100,200")
ap.add_argument("--rhos", default="1e-1,1e-3,1e-6,1e-10")
ap.add_argument("--lams", default="0.5,0.1")
ap.add_argument("--check", action="store_true")
a = ap.parse_args()
if a.check:
    check()
    sys.exit(0)
os.makedirs(a.out, exist_ok=True)
for d in [int(x) for x in a.dims.split(",")]:
    A, b = growbox(d)
    e1 = np.zeros(d)
    e1[0] = 1
    for rho in [float(x) for x in a.rhos.split(",")]:
        T, lr = bisect_threshold(lambda Tx: rho_exact(d, Fraction(Tx, 2 ** E)), 0, 2 ** E, math.log(rho))
        lam = Fraction(T, 2 ** E)
        write_case(f"{a.out}/growbox_d{d}_r{rho:.0e}.txt", A, b, e1, repr(float(lam)), lr,
                   f"growbox d={d} rho={rho}: rho = ((1+lam)^d-1)/(2^d-1), lam={float(lam)!r}")
        print(f"d={d} rho={rho:.0e}: lam={float(lam):.6g} log10 rho={lr / math.log(10):.4f}", flush=True)
    for lam_s in a.lams.split(","):
        lam = Fraction(float(lam_s))
        lr = log_frac(rho_exact(d, lam))
        write_case(f"{a.out}/growbox_l{lam_s}_d{d}.txt", A, b, e1, repr(float(lam)), lr,
                   f"growbox d={d} lambda={lam_s}: rho = ((1+lam)^d-1)/(2^d-1)")
        print(f"d={d} lam={lam_s}: log10 rho={lr / math.log(10):.4f}  log(1/rho)/d={-lr / d:.3f}", flush=True)
