#!/usr/bin/env python3
"""Exact check that an exported full-dimensional polytope is its metabolic model's flux polytope, with sparse LPs only.

The export (simplify_export, volesti PR #520) claims that {z : A z <= b} with v = N z + shift is
P = {v : S v = 0, lb <= v <= ub}. Write F for the variables fixed on P and U for the others. The claim holds iff
  (1) the export fixes exactly F, at the right values (N_j = 0 and shift_j = the fixed value for j in F);
  (2) N maps R^d onto {S v = 0, v_F = 0}: S N = 0, rank N = d and d = |U| - rank S[:, U];
  (3) every row of A z <= b is a bound of P written in z (scaled), not a tightened one: then the export is
      Q = {S v = 0, v_F fixed, the kept bounds} in v-space, and P is contained in Q;
  (4) every dropped bound is implied by Q: max v_j over Q <= ub_j (min >= lb_j). Then Q is contained in P.
(1) and (4) are LPs on the sparse model; (2) and (3) are linear algebra. Failures are reported as
  WRONGLY_FIXED / NOT_FIXED (1), DIMENSION (2), UNMAPPED_ROW (3), DROPPED_FACET (4).

Usage: validate_export_sparse.py MODEL.sf PREFIX [--tol 1e-7]   (PREFIX.poly, PREFIX.N.npy, PREFIX.shift.npy)
"""
import argparse
import sys
import time

import highspy
import numpy as np
import scipy.sparse as sp

INF_BOUND = 1e299


def read_sf(path):
    tok = open(path).read().split()
    m, n, nnz = int(tok[0]), int(tok[1]), int(tok[2])
    t = np.array(tok[3:3 + 3 * nnz], dtype=float).reshape(nnz, 3)
    S = sp.csc_matrix((t[:, 2], (t[:, 0].astype(int) - 1, t[:, 1].astype(int) - 1)), shape=(m, n))
    bnd = np.array(tok[3 + 3 * nnz:3 + 3 * nnz + 2 * n], dtype=float).reshape(n, 2)
    lb, ub = bnd[:, 0].copy(), bnd[:, 1].copy()
    lb[lb <= -INF_BOUND] = -np.inf
    ub[ub >= INF_BOUND] = np.inf
    return S, lb, ub


def read_poly(path):
    with open(path) as f:
        line = f.readline()
        while line.lstrip().startswith("#"):
            line = f.readline()
        d, m = map(int, line.split())
        vals = np.array(f.read().split(), dtype=float)
    assert vals.size == m * d + m, (vals.size, m, d)
    return vals[:m * d].reshape(m, d), vals[m * d:]


class SparseLP:
    """{S v = 0, col_lo <= v <= col_hi}; min/max of single coordinates with warm starts and a cold retry."""

    def __init__(self, S, col_lo, col_hi):
        self.h = h = highspy.Highs()
        h.setOptionValue("output_flag", False)
        h.setOptionValue("threads", 1)
        inf = highspy.kHighsInf
        lp = highspy.HighsLp()
        m, n = S.shape
        lp.num_col_, lp.num_row_ = n, m
        lp.col_cost_ = np.zeros(n)
        lp.col_lower_ = np.where(np.isfinite(col_lo), col_lo, -inf)
        lp.col_upper_ = np.where(np.isfinite(col_hi), col_hi, inf)
        lp.row_lower_ = np.zeros(m)
        lp.row_upper_ = np.zeros(m)
        lp.a_matrix_.format_ = highspy.MatrixFormat.kColwise
        lp.a_matrix_.start_ = S.indptr
        lp.a_matrix_.index_ = S.indices
        lp.a_matrix_.value_ = S.data
        h.passModel(lp)
        self.n, self.last = n, None
        self.fails = []

    def opt(self, j, sense):
        """min (sense=+1) or max (sense=-1) of v_j: (value, status); value is -/+inf when unbounded, nan on failure."""
        h = self.h
        if self.last is not None:
            h.changeColCost(self.last, 0.0)
        h.changeColCost(j, float(sense))
        self.last = j
        h.run()
        st = h.getModelStatus()
        if st not in (highspy.HighsModelStatus.kOptimal, highspy.HighsModelStatus.kUnbounded):
            h.clearSolver()
            h.run()
            st = h.getModelStatus()
        if st == highspy.HighsModelStatus.kOptimal:
            return sense * h.getInfo().objective_function_value, "optimal"
        if st == highspy.HighsModelStatus.kUnbounded:
            return -sense * np.inf, "unbounded"
        self.fails.append((j, sense, h.modelStatusToString(st)))
        return np.nan, h.modelStatusToString(st)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("sf")
    ap.add_argument("prefix")
    ap.add_argument("--tol", type=float, default=1e-7)
    a = ap.parse_args()
    t0 = time.time()
    S, lb, ub = read_sf(a.sf)
    A, b = read_poly(a.prefix + ".poly")
    N, shift = np.load(a.prefix + ".N.npy"), np.load(a.prefix + ".shift.npy")
    m, n = S.shape
    d = A.shape[1]
    errors = []
    print(f"model m={m} n={n}; export d={d} rows={A.shape[0]}; read {time.time() - t0:.0f} s", flush=True)

    # (1) fixed variables of P by FVA on the sparse model
    full = SparseLP(S, lb, ub)
    lo, hi = np.empty(n), np.empty(n)
    for j in range(n):
        lo[j], _ = full.opt(j, 1)
        hi[j], _ = full.opt(j, -1)
    assert not full.fails, full.fails[:5]
    nrmN = np.linalg.norm(N, axis=1)
    exp_fixed = nrmN <= 1e-12 * max(1.0, nrmN.max())

    def is_fixed(j):
        return hi[j] - lo[j] <= a.tol * max(1.0, abs(lo[j]))

    # a long chain of warm starts can end slightly off; before reporting a disagreement, re-solve cold
    for j in range(n):
        disagree = is_fixed(j) != exp_fixed[j] or (exp_fixed[j] and abs(shift[j] - lo[j]) > a.tol * max(1.0, abs(lo[j])))
        if disagree:
            cold = SparseLP(S, lb, ub)
            lo[j], _ = cold.opt(j, 1)
            hi[j], _ = cold.opt(j, -1)
            print(f"  re-solved j={j} cold: [{lo[j]:.12g}, {hi[j]:.12g}]", flush=True)
    fixed = np.array([is_fixed(j) for j in range(n)])
    for j in np.where(fixed & ~exp_fixed)[0]:
        errors.append(f"NOT_FIXED j={j}: fixed at {lo[j]:.9g} on P, N_j != 0 in the export")
    for j in np.where(~fixed & exp_fixed)[0]:
        errors.append(f"WRONGLY_FIXED j={j}: range [{lo[j]:.9g}, {hi[j]:.9g}] on P, fixed at {shift[j]:.9g} in the export")
    for j in np.where(fixed & exp_fixed)[0]:
        if abs(shift[j] - lo[j]) > a.tol * max(1.0, abs(lo[j])):
            errors.append(f"WRONGLY_FIXED j={j}: fixed at {lo[j]:.9g} on P, at {shift[j]:.9g} in the export")
    U = np.where(~fixed)[0]
    print(f"(1) FVA: {fixed.sum()} fixed on P, {exp_fixed.sum()} fixed in the export; {time.time() - t0:.0f} s",
          flush=True)

    # (2) dimension and the map v = N z + shift
    SN, Ss = abs(S @ N).max(), abs(S @ shift).max()
    rankN = np.linalg.matrix_rank(N[U]) if len(U) else 0
    rankSU = np.linalg.matrix_rank(S[:, U].toarray()) if len(U) else 0
    d_true = len(U) - rankSU
    print(f"(2) |S N|={SN:.3g} |S shift|={Ss:.3g} rank N={rankN} d={d} d(P)={d_true}; {time.time() - t0:.0f} s",
          flush=True)
    if rankN != d or d_true != d or SN > 1e-8 or Ss > 1e-8 * max(1.0, abs(shift).max()):
        errors.append(f"DIMENSION: rank N={rankN}, d={d}, d(P)={d_true}, |S N|={SN:.3g}, |S shift|={Ss:.3g}")

    # (3) every row is a scaled bound s N_j z <= s (bound - shift_j) of a variable in U
    NU = N[U]
    nN = np.linalg.norm(NU, axis=1)
    nA = np.linalg.norm(A, axis=1)
    kept = set()
    unmapped = 0
    blk = 1000
    for k0 in range(0, A.shape[0], blk):
        C = (A[k0:k0 + blk] / nA[k0:k0 + blk, None]) @ (NU / nN[:, None]).T
        for r in range(C.shape[0]):
            k = k0 + r
            cand = np.where(np.abs(C[r]) > 1 - 1e-9)[0]
            ok = False
            for c in cand:
                j, s = U[c], np.sign(C[r, c])
                alpha = nA[k] / nN[c]
                implied = shift[j] + s * b[k] / alpha
                bound = ub[j] if s > 0 else lb[j]
                if np.isfinite(bound) and abs(implied - bound) <= 1e-7 * max(1.0, abs(bound)):
                    kept.add((j, int(s)))
                    ok = True
            if not ok:
                unmapped += 1
                if unmapped <= 20:
                    errors.append(f"UNMAPPED_ROW k={k}: {len(cand)} parallel reactions, none with this bound")
    if unmapped > 20:
        errors.append(f"UNMAPPED_ROW: {unmapped} rows in total")
    print(f"(3) {A.shape[0]} rows -> {len(kept)} distinct bounds, {unmapped} unmapped; {time.time() - t0:.0f} s",
          flush=True)

    # (4) every dropped bound is implied by Q = {S v = 0, v_F fixed, kept bounds}
    qlo = np.where(fixed, lo, -np.inf)
    qhi = np.where(fixed, lo, np.inf)
    for j, s in kept:
        if s > 0:
            qhi[j] = ub[j]
        else:
            qlo[j] = lb[j]
    Q = SparseLP(S, qlo, qhi)
    Q.h.run()
    if Q.h.getModelStatus() == highspy.HighsModelStatus.kInfeasible:
        errors.append("Q_INFEASIBLE: the fixed values and kept bounds admit no point; step (4) skipped")
        for e in errors:
            print(e)
        print(f"INVALID: {len(errors)} problems; {time.time() - t0:.0f} s", flush=True)
        sys.exit(1)
    dropped, viol = 0, 0
    worst = 0.0
    for j in U:
        for s, bound in ((1, ub[j]), (-1, lb[j])):
            if not np.isfinite(bound) or (j, s) in kept:
                continue
            dropped += 1
            val, st = Q.opt(j, -s)            # max v_j for a dropped upper bound, min v_j for a dropped lower bound
            excess = s * (val - bound)
            scale = max(1.0, hi[j] - lo[j])
            if not np.isnan(val):
                worst = max(worst, excess / scale)
            if np.isnan(val) or excess > a.tol * scale:
                viol += 1
                if viol <= 20:
                    errors.append(f"DROPPED_FACET j={j} {'ub' if s > 0 else 'lb'}={bound:.9g}: "
                                  f"{'max' if s > 0 else 'min'} over the export {val:.9g} ({st})")
    if viol > 20:
        errors.append(f"DROPPED_FACET: {viol} in total")
    print(f"(4) {dropped} dropped bounds, {viol} not implied (largest excess {worst:.3g} of the range); "
          f"{time.time() - t0:.0f} s", flush=True)

    for e in errors:
        print(e)
    print(f"{'VALID' if not errors else 'INVALID'}: {len(errors)} problems; {time.time() - t0:.0f} s", flush=True)
    sys.exit(1 if errors else 0)


if __name__ == "__main__":
    main()
