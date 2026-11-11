#!/usr/bin/env python3
"""Fixed-geometry cases: the cut sits at a fixed relative depth lambda for every d, so rho depends on d.
Exact rho in rational arithmetic.

  facetcube_l{lam}   [-1,1]^d, c = e_1, c0 = -1 + 2 lam             rho = lam                  (facet translation)
  facetsimplex_l{lam} {x >= 0, sum x <= 1}, c = e_1, c0 = lam       rho = 1 - (1 - lam)^d       (facet translation)
  vertexcube_l{lam}  [-1,1]^d, c = (1,...,1), c0 = -d + 2 lam d     rho = IrwinHall_d(lam d)    (cut towards a vertex;
                                                                                               log(1/rho) = Theta(d))
Usage: make_cases_fixedgeom.py OUTDIR [--dims 10,20,50,100,200,500,1000] [--facet 1e-3,1e-6] [--vertex 0.45,0.4]
"""
import argparse
import math
import os
import sys
from fractions import Fraction

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from make_cases import cube, simplex, irwin_hall_cdf, write_case, log_frac  # noqa: E402

ap = argparse.ArgumentParser()
ap.add_argument("out")
ap.add_argument("--dims", default="10,20,50,100,200,500,1000")
ap.add_argument("--facet", default="1e-3,1e-6")
ap.add_argument("--vertex", default="0.45,0.4")
a = ap.parse_args()
os.makedirs(a.out, exist_ok=True)
for d in [int(x) for x in a.dims.split(",")]:
    A_c, b_c = cube(d)
    A_s, b_s = simplex(d)
    e1 = np.zeros(d)
    e1[0] = 1
    for lam_s in a.facet.split(","):
        lam = Fraction(float(lam_s))           # exact value of the float threshold
        c0 = -1 + 2 * lam
        write_case(f"{a.out}/facetcube_l{lam_s}_d{d}.txt", A_c, b_c, e1, repr(float(c0)), log_frac((c0 + 1) / 2),
                   f"facetcube d={d} lambda={lam_s}: rho = lambda")
        rho_s = 1 - (1 - lam) ** d
        write_case(f"{a.out}/facetsimplex_l{lam_s}_d{d}.txt", A_s, b_s, e1, repr(float(lam)), log_frac(rho_s),
                   f"facetsimplex d={d} lambda={lam_s}: rho = 1-(1-lambda)^d")
    for lam_s in a.vertex.split(","):
        c0f = -d + 2 * float(lam_s) * d
        x = (Fraction(c0f) + d) / 2            # c.x = 2 V - d, V ~ Irwin-Hall(d)
        lr = log_frac(irwin_hall_cdf(d, x))
        write_case(f"{a.out}/vertexcube_l{lam_s}_d{d}.txt", A_c, b_c, np.ones(d), repr(c0f), lr,
                   f"vertexcube d={d} lambda={lam_s}: rho = IrwinHall_d(lambda d)")
        print(f"d={d} vertexcube lambda={lam_s} log10 rho = {lr / math.log(10):.3f}", flush=True)
