#!/usr/bin/env python3
"""Regression case (review 2, 2026-11-30): the standard simplex {x >= 0, sum x <= 1} in R^d cut by x_1 <= 1/2, which
retains 1 - 2^-d of the volume. The estimation pass sees no miss; it must stop after its first block and return 1
(relative error 2^-d) rather than sample until the budget cap.

Usage: make_case_nearfull.py OUTDIR [d=100]
  then: build/relvol OUTDIR/simplex_nearfull_d100.txt hybrid eps=0.1 seed=1   (expect log_rho_hat = 0, one level)
"""
import math
import os
import sys

out = sys.argv[1]
d = int(sys.argv[2]) if len(sys.argv) > 2 else 100
os.makedirs(out, exist_ok=True)
rows = [[-1 if j == i else 0 for j in range(d)] for i in range(d)] + [[1] * d]
b = [0] * d + [1]
c = [1] + [0] * (d - 1)
with open(os.path.join(out, f"simplex_nearfull_d{d}.txt"), "w") as f:
    f.write(f"# standard simplex d={d}, cut x1 <= 1/2, rho = 1 - 2^-d\n{d} {d + 1}\n")
    for r in rows:
        f.write(" ".join(map(str, r)) + "\n")
    f.write(" ".join(map(str, b)) + "\n")
    f.write(" ".join(map(str, c)) + "\n")
    f.write("0.5\n")
    f.write(repr(math.log1p(-2.0 ** -d)) + "\n")
