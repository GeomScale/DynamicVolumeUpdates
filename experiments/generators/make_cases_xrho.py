#!/usr/bin/env python3
"""Extreme-rho exact cases (cube_diag, simplex and their kappa = 1e4 images) via make_cases.py's exact CDFs. cube_e1
is skipped: a slab of relative width 1e-30 is below double precision (c0 = -1 + 2 rho rounds to -1).
Usage: make_cases_xrho.py OUTDIR [--dims 50,100,200] [--rhos 1e-30,1e-60,1e-100] [--kappa 1e4]"""
import argparse, math, os, sys
from fractions import Fraction
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from make_cases import (E, cube, simplex, irwin_hall_cdf, bisect_threshold, write_case, affine_image,  # noqa: E402
                        SimplexCDF)
ap = argparse.ArgumentParser(); ap.add_argument("out"); ap.add_argument("--dims", default="50,100,200")
ap.add_argument("--rhos", default="1e-30,1e-60,1e-100"); ap.add_argument("--kappa", type=float, default=1e4)
a = ap.parse_args(); os.makedirs(a.out, exist_ok=True)
for d in [int(x) for x in a.dims.split(",")]:
    rng = np.random.default_rng(1000 + d)
    A_c, b_c = cube(d); A_s, b_s = simplex(d)
    while True:   # same simplex direction as make_cases.py for this d
        ci = rng.integers(-2 ** 30, 2 ** 30, size=d)
        if len(set(ci.tolist()) | {0}) == d + 1:
            break
    c_int = [int(v) << (E - 30) for v in ci]
    scdf = SimplexCDF(c_int); c_s = np.array([v / 2.0 ** 30 for v in ci])
    s_lo, s_hi = min(0, min(c_int)), max(0, max(c_int))
    for rho in [float(x) for x in a.rhos.split(",")]:
        tag = f"d{d}_r{rho:.0e}"
        cdf = lambda Tx: irwin_hall_cdf(d, Fraction(Tx, 2 ** E))  # noqa: E731
        Tx, lr = bisect_threshold(cdf, 0, d * 2 ** E, math.log(rho))
        c0 = 2 * Fraction(Tx, 2 ** E) - d; ones = np.ones(d)
        write_case(f"{a.out}/cube_diag_{tag}.txt", A_c, b_c, ones, repr(float(c0)), lr, f"cube_diag d={d} rho={rho}")
        A2, b2, c2, c02 = affine_image(A_c, b_c, ones, float(c0), a.kappa, np.random.default_rng(2000 + d))
        write_case(f"{a.out}/cubeill_diag_{tag}.txt", A2, b2, c2, repr(float(c02)), lr, f"cube_diag image d={d} rho={rho}")
        Ts, lrs = bisect_threshold(scdf, s_lo, s_hi, math.log(rho)); c0s = Ts / 2.0 ** E
        write_case(f"{a.out}/simplex_{tag}.txt", A_s, b_s, c_s, repr(c0s), lrs, f"simplex d={d} rho={rho}")
        A2, b2, c2, c02 = affine_image(A_s, b_s, c_s, c0s, a.kappa, np.random.default_rng(3000 + d))
        write_case(f"{a.out}/simplexill_{tag}.txt", A2, b2, c2, repr(float(c02)), lrs, f"simplex image d={d} rho={rho}")
        print(tag, "log10 rho cube_diag", lr / math.log(10), "simplex", lrs / math.log(10), flush=True)
