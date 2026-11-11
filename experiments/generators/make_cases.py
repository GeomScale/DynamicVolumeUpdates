#!/usr/bin/env python3
"""Test cases for relvol: H-polytope, cut direction c, threshold c0 and the exact log(rho) when known.

Exact families (rho by exact rational arithmetic, fractions.Fraction / big integers):
  cube_e1    [-1,1]^d, c = e_1                       rho = (c0 + 1) / 2                        (slab: skinny bodies)
  cube_diag  [-1,1]^d, c = (1,...,1)                 rho = Irwin-Hall CDF                      (corner cut)
  simplex    {x >= 0, sum x <= 1}, random c          rho = sum_j (t - a_j)_+^d / prod_{k!=j} (a_k - a_j),
                                                     a = (0, c_1, ..., c_d)   (distinct: c_i on a 2^-30 grid)
  *_ill      affine image y = M x + s of cube_diag / simplex, M = U diag(sigma) V^T with sigma log-spaced in
             [1, kappa]; rho is affine invariant so the exact value carries over.
Non-exact families (c0 given as 'frac:lambda', c0 = t_lo + lambda (t_hi - t_lo); compared across methods):
  randhpoly  m = 10 d random unit normals, b = 1 (volesti random_hpoly style), random Gaussian c
  birkhoff   full-dimensional Birkhoff polytope B_n, d = (n-1)^2, random Gaussian c

Usage: make_cases.py OUTDIR [--dims 10,20,50,100,200] [--rhos 1e-1,1e-3,1e-6,1e-10] [--kappa 1e4]
"""
import argparse
import math
import os
from fractions import Fraction

import numpy as np

E = 40   # thresholds on the 2^-40 grid, simplex directions on the 2^-30 grid


def log_frac(q):
    """natural log of a positive Fraction (big integers allowed)"""
    return math.log(q.numerator) - math.log(q.denominator)


def irwin_hall_cdf(d, x):
    """P(V_1 + ... + V_d <= x), V_i ~ U[0,1], x a Fraction; exact"""
    if x <= 0:
        return Fraction(0)
    if x >= d:
        return Fraction(1)
    s = Fraction(0)
    for k in range(0, math.floor(x) + 1):
        s += (-1) ** k * math.comb(d, k) * (x - k) ** d
    return s / math.factorial(d)


class SimplexCDF:
    """rho(t) for the standard simplex conv(0, e_1, ..., e_d) and direction c; a_j integers on the 2^-E grid"""

    def __init__(self, c_int):   # c_int: integers, c = c_int * 2^-E
        self.a = [0] + list(c_int)
        d = len(c_int)
        self.d = d
        self.den = []
        for j, aj in enumerate(self.a):
            p = 1
            for k, ak in enumerate(self.a):
                if k != j:
                    p *= (ak - aj)
            self.den.append(p)

    def __call__(self, T):   # T integer (t * 2^E)
        s = Fraction(0)
        for aj, dj in zip(self.a, self.den):
            if aj < T:
                s += Fraction((T - aj) ** self.d, dj)
        return s


def bisect_threshold(cdf, lo, hi, target_log):
    """integer T in [lo, hi] with log cdf(T) ~ target_log (cdf increasing); returns T, exact log cdf(T)"""
    for _ in range(200):
        if hi - lo <= 1:
            break
        mid = (lo + hi) // 2
        v = cdf(mid)
        if v > 0 and log_frac(v) > target_log:
            hi = mid
        else:
            lo = mid
    v = cdf(hi)
    return hi, log_frac(v)


def write_case(path, A, b, c, c0spec, log_rho, comment):
    m, d = A.shape
    with open(path, "w") as f:
        f.write(f"# {comment}\n")
        f.write(f"{d} {m}\n")
        for row in A:
            f.write(" ".join(repr(float(v)) for v in row) + "\n")
        f.write(" ".join(repr(float(v)) for v in b) + "\n")
        f.write(" ".join(repr(float(v)) for v in c) + "\n")
        f.write(f"{c0spec}\n")
        f.write(("nan" if log_rho is None else repr(float(log_rho))) + "\n")


def cube(d):
    A = np.vstack([np.eye(d), -np.eye(d)])
    b = np.ones(2 * d)
    return A, b


def simplex(d):
    A = np.vstack([-np.eye(d), np.ones((1, d))])
    b = np.concatenate([np.zeros(d), [1.0]])
    return A, b


def affine_image(A, b, c, c0, kappa, rng):
    """y = M x + s: {A M^-1 y <= b + A M^-1 s}, c' = M^-T c, c0' = c0 + c'.s"""
    d = A.shape[1]
    U, _ = np.linalg.qr(rng.standard_normal((d, d)))
    V, _ = np.linalg.qr(rng.standard_normal((d, d)))
    sig = np.logspace(0, math.log10(kappa), d)
    Minv = V @ np.diag(1.0 / sig) @ U.T
    s = rng.standard_normal(d)
    A2 = A @ Minv
    b2 = b + A2 @ s
    c2 = Minv.T @ c
    c02 = c0 + c2 @ s
    return A2, b2, c2, c02


def birkhoff(n):
    """full-dimensional B_n in the (n-1)^2 free entries x_ij, i, j < n"""
    k = n - 1
    d = k * k
    rows, rhs = [], []
    idx = lambda i, j: i * k + j
    for i in range(k):
        for j in range(k):
            r = np.zeros(d); r[idx(i, j)] = -1; rows.append(r); rhs.append(0.0)       # x_ij >= 0
    for i in range(k):
        r = np.zeros(d); r[[idx(i, j) for j in range(k)]] = 1; rows.append(r); rhs.append(1.0)   # x_in >= 0
    for j in range(k):
        r = np.zeros(d); r[[idx(i, j) for i in range(k)]] = 1; rows.append(r); rhs.append(1.0)   # x_nj >= 0
    r = -np.ones(d); rows.append(r); rhs.append(float(2 - n))                       # x_nn >= 0
    return np.array(rows), np.array(rhs)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("out")
    ap.add_argument("--dims", default="10,20,50,100,200")
    ap.add_argument("--rhos", default="1e-1,1e-3,1e-6,1e-10")
    ap.add_argument("--kappa", type=float, default=1e4)
    ap.add_argument("--fracs", default="0.5,0.25,0.1")
    ap.add_argument("--birkhoff", default="4,5,8,11,15")
    args = ap.parse_args()
    os.makedirs(args.out, exist_ok=True)
    dims = [int(x) for x in args.dims.split(",")]
    rhos = [float(x) for x in args.rhos.split(",")]
    for d in dims:
        rng = np.random.default_rng(1000 + d)
        A_c, b_c = cube(d)
        A_s, b_s = simplex(d)
        # simplex direction: distinct nonzero integers on the 2^-30 grid, scaled to the 2^-E grid
        while True:
            ci = rng.integers(-2 ** 30, 2 ** 30, size=d)
            if len(set(ci.tolist()) | {0}) == d + 1:
                break
        c_int = [int(v) << (E - 30) for v in ci]
        scdf = SimplexCDF(c_int)
        c_s = np.array([v / 2.0 ** 30 for v in ci])
        s_lo, s_hi = min(0, min(c_int)), max(0, max(c_int))
        for rho in rhos:
            tag = f"d{d}_r{rho:.0e}"
            # cube_e1: rho = (c0+1)/2, c0 on the 2^-E grid
            T = round((2 * rho - 1) * 2 ** E)
            c0 = Fraction(T, 2 ** E)
            lr = log_frac((c0 + 1) / 2)
            e1 = np.zeros(d); e1[0] = 1
            write_case(f"{args.out}/cube_e1_{tag}.txt", A_c, b_c, e1, repr(float(c0)), lr, f"cube_e1 d={d} rho={rho}")
            # cube_diag: c.x = 2 V - d with V ~ Irwin-Hall(d); c0 = 2x - d
            cdf = lambda Tx: irwin_hall_cdf(d, Fraction(Tx, 2 ** E))
            Tx, lr = bisect_threshold(cdf, 0, d * 2 ** E, math.log(rho))
            c0 = 2 * Fraction(Tx, 2 ** E) - d
            ones = np.ones(d)
            write_case(f"{args.out}/cube_diag_{tag}.txt", A_c, b_c, ones, repr(float(c0)), lr,
                       f"cube_diag d={d} rho={rho}")
            # simplex
            Ts, lrs = bisect_threshold(scdf, s_lo, s_hi, math.log(rho))
            c0s = Ts / 2.0 ** E
            write_case(f"{args.out}/simplex_{tag}.txt", A_s, b_s, c_s, repr(c0s), lrs, f"simplex d={d} rho={rho}")
            # ill-conditioned images (same rng stream per d so the image is fixed across rho)
            r2 = np.random.default_rng(2000 + d)
            A2, b2, c2, c02 = affine_image(A_c, b_c, ones, float(c0), args.kappa, r2)
            write_case(f"{args.out}/cubeill_diag_{tag}.txt", A2, b2, c2, repr(float(c02)), lr,
                       f"cube_diag affine image kappa={args.kappa} d={d} rho={rho}")
            r2 = np.random.default_rng(3000 + d)
            A2, b2, c2, c02 = affine_image(A_s, b_s, c_s, c0s, args.kappa, r2)
            write_case(f"{args.out}/simplexill_{tag}.txt", A2, b2, c2, repr(float(c02)), lrs,
                       f"simplex affine image kappa={args.kappa} d={d} rho={rho}")
            print(tag, "exact log10 rho: cube_diag", lr / math.log(10), "simplex", lrs / math.log(10), flush=True)
        # non-exact
        r3 = np.random.default_rng(4000 + d)
        m = 10 * d
        A = r3.standard_normal((m, d))
        A /= np.linalg.norm(A, axis=1, keepdims=True)
        b = np.ones(m)
        c = r3.standard_normal(d)
        for lam in args.fracs.split(","):
            write_case(f"{args.out}/randhpoly_d{d}_f{lam}.txt", A, b, c, f"frac:{lam}", None,
                       f"random hpoly m={m} d={d} lambda={lam}")
    for n in [int(x) for x in args.birkhoff.split(",") if x]:
        A, b = birkhoff(n)
        d = A.shape[1]
        c = np.random.default_rng(5000 + n).standard_normal(d)
        for lam in args.fracs.split(","):
            write_case(f"{args.out}/birkhoff_n{n}_f{lam}.txt", A, b, c, f"frac:{lam}", None,
                       f"Birkhoff n={n} d={d} lambda={lam}")


if __name__ == "__main__":
    main()
