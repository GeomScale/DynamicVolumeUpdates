#!/usr/bin/env python3
"""e_coli_core knockdown cuts (e15, n6), from data/e_coli_core.sf and its FVA data/e_coli_core.fva (build/fva).

P = {v : S v = 0, lb <= v <= ub}. Blocked reactions (FVA range < 1e-9) become equalities v_j = value. With x0 a
particular solution and N an orthonormal basis of ker [S; e_j (blocked)], v = x0 + N z maps the full-dimensional
polytope {z : fva_lo <= x0 + N z <= fva_hi} isometrically onto P, so relative volumes agree in both forms.
Cut (knockdown of reaction r): v_r <= c0 = fva_lo_r + lambda (fva_hi_r - fva_lo_r).
Run from experiments/. Writes cases_ecoli/<name>.txt (cases_ecoli_all/ with --all) (billiard path, z-coordinates, numeric c0 in z terms) and <name>.sfcase (CRHMC path:
sf path, fva path, r, c0) for the original sparse form with FVA bounds as lb/ub.
"""
import json, os, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.abspath(os.path.join(HERE, "..", "..", "data"))
SF = os.path.join(DATA, "e_coli_core.sf")
FVA = os.path.join(DATA, "e_coli_core.fva")
ALL = "--all" in sys.argv   # every reaction with a non-zero FVA range, written to cases_ecoli_all/
OUT = "cases_ecoli_all" if ALL else "cases_ecoli"
tok = open(SF).read().split()
m, n, nnz = int(tok[0]), int(tok[1]), int(tok[2])
S = np.zeros((m, n)); p = 3
for _ in range(nnz):
    S[int(tok[p]) - 1, int(tok[p + 1]) - 1] = float(tok[p + 2]); p += 3
f = np.loadtxt(FVA); lo, hi = f[:, 1], f[:, 2]
blocked = np.where(hi - lo < 1e-9)[0]
E = np.vstack([S] + [np.eye(n)[j] for j in blocked])
rhs = np.concatenate([np.zeros(m), 0.5 * (lo[blocked] + hi[blocked])])
x0 = np.linalg.lstsq(E, rhs, rcond=None)[0]
U, s, Vt = np.linalg.svd(E)
rank = int((s > 1e-10 * s[0]).sum())
N = Vt[rank:].T
k = N.shape[1]
rows, rhsb = [], []
for j in range(n):
    nr = np.linalg.norm(N[j])
    if nr < 1e-10:
        continue
    rows.append(N[j] / nr); rhsb.append((hi[j] - x0[j]) / nr)
    rows.append(-N[j] / nr); rhsb.append((x0[j] - lo[j]) / nr)
A = np.array(rows); b = np.array(rhsb)
print(f"e_coli_core: n={n} blocked={len(blocked)} dim={k} facets={len(rows)} residual={np.abs(E @ x0 - rhs).max():.1e}")
names = None
js = os.path.join(DATA, "e_coli_core.json")
if os.path.exists(js):
    rx = json.load(open(js))["reactions"]
    if len(rx) == n: names = [r["id"] for r in rx]
# reactions: the biomass reaction and the two widest-range non-exchange reactions (deterministic)
pick = []
if names:
    pick += [j for j in range(n) if names[j].startswith("BIOMASS")]
rng_ = hi - lo
cand = [j for j in np.argsort(-rng_) if rng_[j] > 1e-9 and (names is None or not names[j].startswith("EX_")) and j not in pick]
pick += [int(j) for j in cand[:2]]
if ALL:
    pick = [int(j) for j in range(n) if rng_[j] > 1e-9]
lams = [0.1, 0.01, 0.001, 0.0001, 0.00001]
os.makedirs(OUT, exist_ok=True)
for r in pick:
    cz = N[r]
    for lam in lams:
        c0 = float(lo[r] + lam * (hi[r] - lo[r]))
        c0z = float(c0 - x0[r])                   # v_r = x0_r + N_r z
        name = f"ecoli_{names[r] if names else 'r' + str(r)}_f{lam}"
        with open(os.path.join(OUT, name + ".txt"), "w") as fo:
            fo.write(f"# e_coli_core {names[r] if names else r} (index {r}): v_r <= {c0!r} "
                     f"= lo + {lam} (hi - lo), FVA [{lo[r]}, {hi[r]}]; z-coordinates, dim {k}\n")
            fo.write(f"{k} {len(rows)}\n")
            for a in A: fo.write(" ".join(repr(float(x)) for x in a) + "\n")
            fo.write(" ".join(repr(float(x)) for x in b) + "\n")
            fo.write(" ".join(repr(float(x)) for x in cz) + "\n")
            fo.write(f"{c0z!r}\nnan\n")
        with open(os.path.join(OUT, name + ".sfcase"), "w") as fo:
            fo.write(f"{SF}\n{FVA}\n{r}\n{c0!r}\n")
print("reactions:", [(r, names[r] if names else None, lo[r], hi[r]) for r in pick])
