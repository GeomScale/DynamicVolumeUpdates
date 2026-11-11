#!/usr/bin/env python3
"""Exact cube cases only (cube_e1, cube_diag, cubeill_diag) for large d, reusing make_cases.py. The simplex families
are skipped: their exact divided-difference CDF is too slow at d = 1000 (hours per case).
Usage: make_cases_cube.py OUTDIR --dims 1000 [--rhos ...] [--kappa 1e4]"""
import argparse
import math
import os
import sys
from fractions import Fraction

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from make_cases import E, cube, irwin_hall_cdf, bisect_threshold, write_case, affine_image, log_frac  # noqa: E402

ap = argparse.ArgumentParser()
ap.add_argument("out")
ap.add_argument("--dims", default="1000")
ap.add_argument("--rhos", default="1e-1,1e-3,1e-6,1e-10")
ap.add_argument("--kappa", type=float, default=1e4)
a = ap.parse_args()
os.makedirs(a.out, exist_ok=True)
for d in [int(x) for x in a.dims.split(",")]:
    A_c, b_c = cube(d)
    for rho in [float(x) for x in a.rhos.split(",")]:
        tag = f"d{d}_r{rho:.0e}"
        T = round((2 * rho - 1) * 2 ** E)
        c0 = Fraction(T, 2 ** E)
        lr = log_frac((c0 + 1) / 2)
        e1 = np.zeros(d)
        e1[0] = 1
        write_case(f"{a.out}/cube_e1_{tag}.txt", A_c, b_c, e1, repr(float(c0)), lr, f"cube_e1 d={d} rho={rho}")
        cdf = lambda Tx: irwin_hall_cdf(d, Fraction(Tx, 2 ** E))  # noqa: E731
        Tx, lr = bisect_threshold(cdf, 0, d * 2 ** E, math.log(rho))
        c0 = 2 * Fraction(Tx, 2 ** E) - d
        ones = np.ones(d)
        write_case(f"{a.out}/cube_diag_{tag}.txt", A_c, b_c, ones, repr(float(c0)), lr, f"cube_diag d={d} rho={rho}")
        r2 = np.random.default_rng(2000 + d)
        A2, b2, c2, c02 = affine_image(A_c, b_c, ones, float(c0), a.kappa, r2)
        write_case(f"{a.out}/cubeill_diag_{tag}.txt", A2, b2, c2, repr(float(c02)), lr,
                   f"cube_diag affine image kappa={a.kappa} d={d} rho={rho}")
        print(tag, "cube_diag exact log10 rho", lr / math.log(10), flush=True)
