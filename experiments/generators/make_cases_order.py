#!/usr/bin/env python3
"""Order-polytope cases with exact relative volumes (paper: order polytopes and random linear extensions).

For a poset Q on [d], the order polytope O(Q) = {x in [0,1]^d : x_u <= x_v for u < v} has volume e(Q)/d!, and the cut
{x_a <= x_b} (a, b incomparable) has relative volume Pr[a before b] in a uniformly random linear extension, i.e.
e(Q + a<b) / e(Q).

Families:
  chains  w disjoint chains of length L = d/w (O(Q) is a product of w order simplices). Cut between chain 0 position i
          and chain 1 position j (1-based): Pr[a before b] = Pr[U_(i) < V_(j)] for the order statistics of two
          independent samples of L uniforms = sum_{k=i}^{i+j-1} C(i+j-1, k) C(2L-i-j+1, L-k) / C(2L, L) (merged order:
          a precedes b iff at least i of the first i+j-1 merged elements come from chain 0). Exact in integers, any d.
  rand3   width <= 3: three chains (lengths differing by at most 1) plus cross relations u < v, drawn with probability
          p among pairs in different chains that are ordered in a random base interleaving (so the relation is
          acyclic and the three chains cover Q). Exact by the down-set DP (exact_le, n <= 128), two counts per cut.

H-representation: one row per given relation (x_u - x_v <= 0), -x_u <= 0 for minimal and x_u <= 1 for maximal
elements (the other box rows are implied). Cut c = e_a - e_b, c0 = 0. For each target rho the pair whose exact rho is
closest in log is chosen; the exact log rho is written to the case.

Usage: make_cases_order.py OUT [--chains 2:100,500,1000;4:100,500,1000] [--rand3 64,128] [--p 0.03]
                               [--rhos 1e-1,1e-3,1e-6,1e-10] [--exact-le PATH] [--seed 1] [--check]
--check verifies the chains formula against exact_le on small posets and exits.
"""
import argparse
import math
import os
import random
import subprocess
import sys
import tempfile

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from make_cases import write_case  # noqa: E402


def chains_pair_count(L, i, j):
    """Number of interleavings of two L-chains in which element i of chain 0 precedes element j of chain 1."""
    s = i + j - 1
    return sum(math.comb(s, k) * math.comb(2 * L - s, L - k) for k in range(i, min(s, L) + 1))


def chains_log_rho(L, i, j):
    return math.log(chains_pair_count(L, i, j)) - math.log(math.comb(2 * L, L))


def chains_closest(L, target):
    """(log rho, i, j) closest to target: rho decreases in i for fixed j, so binary search i for each j."""
    best = None
    for j in range(1, L + 1):
        lo, hi = 1, L
        while lo < hi:                       # first i with log rho <= target
            mid = (lo + hi) // 2
            if chains_log_rho(L, mid, j) <= target:
                hi = mid
            else:
                lo = mid + 1
        for i in {max(1, lo - 1), lo}:
            t = (chains_log_rho(L, i, j), i, j)
            if best is None or abs(t[0] - target) < abs(best[0] - target):
                best = t
    return best


def chains_poset(w, L):
    """Relations (u, v) meaning u < v; element (c, i) -> index c*L + i (0-based i)."""
    return [(c * L + i, c * L + i + 1) for c in range(w) for i in range(L - 1)]


def rand3_poset(d, p, rng):
    lens = [d // 3 + (1 if c < d % 3 else 0) for c in range(3)]
    elems, start = [], 0
    for c, ln in enumerate(lens):
        elems.append(list(range(start, start + ln)))
        start += ln
    rel = [(ch[i], ch[i + 1]) for ch in elems for i in range(len(ch) - 1)]
    labels = [c for c, ln in enumerate(lens) for _ in range(ln)]
    rng.shuffle(labels)                      # random base interleaving of the three chains
    pos, nxt = {}, [0, 0, 0]
    for t, c in enumerate(labels):
        pos[elems[c][nxt[c]]] = t
        nxt[c] += 1
    chain_of = {u: c for c, ch in enumerate(elems) for u in ch}
    for u in range(d):
        for v in range(d):
            if chain_of[u] != chain_of[v] and pos[u] < pos[v] and rng.random() < p:
                rel.append((u, v))
    return rel, pos


def closure(d, rel):
    below = [0] * d                          # bitmask of elements < v
    adj = [[] for _ in range(d)]
    indeg = [0] * d
    for u, v in rel:
        adj[u].append(v)
        indeg[v] += 1
    order = [u for u in range(d) if indeg[u] == 0]
    for u in order:
        for v in adj[u]:
            below[v] |= below[u] | (1 << u)
            indeg[v] -= 1
            if indeg[v] == 0:
                order.append(v)
    assert len(order) == d, "relation has a cycle"
    return below


def log_e(d, rel, exact_le):
    a = np.zeros((d, d), dtype=int)
    for u, v in rel:
        a[u, v] = 1
    with tempfile.NamedTemporaryFile("w", suffix=".txt", delete=False) as f:
        for row in a:
            f.write(" ".join(map(str, row)) + "\n")
        fn = f.name
    out = subprocess.run([exact_le, fn], capture_output=True, text=True, check=True).stdout.split()
    os.unlink(fn)
    return float(out[2]) * math.log(10)


def h_rep(d, rel):
    has_pred, has_succ = [False] * d, [False] * d
    rows, b = [], []
    for u, v in rel:
        r = np.zeros(d); r[u], r[v] = 1.0, -1.0
        rows.append(r); b.append(0.0)
        has_succ[u] = has_pred[v] = True
    for u in range(d):
        if not has_pred[u]:
            r = np.zeros(d); r[u] = -1.0; rows.append(r); b.append(0.0)
        if not has_succ[u]:
            r = np.zeros(d); r[u] = 1.0; rows.append(r); b.append(1.0)
    return np.array(rows), np.array(b)


def write(out, name, d, rel, a, b, lr, comment):
    A, bb = h_rep(d, rel)
    c = np.zeros(d); c[a], c[b] = 1.0, -1.0
    write_case(f"{out}/{name}", A, bb, c, "0", lr, comment)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("out")
    ap.add_argument("--chains", default="2:100,500,1000;4:100,500,1000")
    ap.add_argument("--rand3", default="64,128")
    ap.add_argument("--p", type=float, default=0.03)
    ap.add_argument("--rhos", default="1e-1,1e-3,1e-6,1e-10")
    ap.add_argument("--exact-le", default="exact_le")
    ap.add_argument("--seed", type=int, default=1)
    ap.add_argument("--check", action="store_true")
    a = ap.parse_args()
    rhos = [float(x) for x in a.rhos.split(",")]

    if a.check:   # chains formula against the DP on small posets
        worst = 0.0
        for w, L in [(2, 6), (3, 5), (4, 4)]:
            rel = chains_poset(w, L)
            base = log_e(w * L, rel, a.exact_le)
            for i in range(1, L + 1):
                for j in range(1, L + 1):
                    lr = log_e(w * L, rel + [((i - 1), L + j - 1)], a.exact_le) - base
                    worst = max(worst, abs(lr - chains_log_rho(L, i, j)))
        print("chains formula vs exact_le: max |log rho difference| =", worst)
        return

    os.makedirs(a.out, exist_ok=True)
    for spec in a.chains.split(";") if a.chains else []:
        w, dims = spec.split(":")
        w = int(w)
        for d in map(int, dims.split(",")):
            assert d % w == 0
            L = d // w
            rel = chains_poset(w, L)
            for rho in rhos:
                lr, i, j = chains_closest(L, math.log(rho))
                name = f"order_chains{w}_d{d}_r{rho:.0e}.txt"
                write(a.out, name, d, rel, i - 1, L + j - 1, lr,
                      f"order polytope, {w} disjoint chains of length {L}, cut x(chain0,{i}) <= x(chain1,{j}), "
                      f"exact log rho {lr:.12g}")
                print(name, f"log10 rho {lr / math.log(10):.4f}", flush=True)

    rng = random.Random(a.seed)
    for d in map(int, a.rand3.split(",")) if a.rand3 else []:
        rel, pos = rand3_poset(d, a.p, rng)
        below = closure(d, rel)
        base = log_e(d, rel, a.exact_le)
        inc = [(u, v) for u in range(d) for v in range(d)
               if u != v and not (below[v] >> u) & 1 and not (below[u] >> v) & 1]
        # candidates: incomparable pairs ordered against the base interleaving (a late, b early) by a spread of gaps
        inc.sort(key=lambda t: pos[t[1]] - pos[t[0]])
        cand = inc[:: max(1, len(inc) // 150)]
        scored = []
        for u, v in cand:
            scored.append((log_e(d, rel + [(u, v)], a.exact_le) - base, u, v))
        for rho in rhos:
            lr, u, v = min(scored, key=lambda t: abs(t[0] - math.log(rho)))
            name = f"order_rand3_d{d}_r{rho:.0e}.txt"
            write(a.out, name, d, rel, u, v, lr,
                  f"order polytope, width <= 3, d={d}, {len(rel)} relations (p={a.p}, seed {a.seed}), cut x{u} <= x{v}, "
                  f"exact log rho {lr:.12g} (exact_le)")
            print(name, f"log10 rho {lr / math.log(10):.4f}", flush=True)


if __name__ == "__main__":
    main()
