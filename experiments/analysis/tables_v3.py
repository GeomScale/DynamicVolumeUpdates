#!/usr/bin/env python3
"""The paper's tables from the v3 runs (results/pc_v3/v3_all.csv, bench PC, 2026-11-29/30).

v3 reran every hybrid job of v2_{calib,xrho,fixedgeom,d500,d1000,vertex1000} with the same arguments and seeds
(stop test >= ns+1 points below c0, pooled ESS m^2/sum(1/ESS_j), target=pilot as the default). Plain splitting is
unchanged in v3, so the split rows of those files are kept from results/pc_v2. This script replaces the hybrid
rows of each v2 file by their v3 reruns and runs the sections of tables_v2.py on the result.

Usage: tables_v3.py [section ...]   sections: calib tau s10 scaling fixedgeom xrho (default: all six)
"""
import csv
import os
import sys

import tables_v2 as T

V3 = os.path.join(T.HERE, "..", "..", "results", "pc_v3", "v3_all.csv")
_load_v2 = T.load
_v3 = {}
for r in csv.reader(open(V3)):
    r = dict(zip(T.COLS, r))
    _v3[(r["case"], r["params"].replace(";target=pilot", ""), r["seed"])] = r
_used = set()


def load(name):
    rows = _load_v2(name)
    out = []
    for r in rows:
        if r["method"] != "hybrid":
            out.append(r)
            continue
        k = (r["case"], r["params"].replace(";target=pilot", ""), r["seed"])
        if k not in _v3:
            sys.exit(f"no v3 rerun for {name}: {k}")
        _used.add(k)
        n = dict(_v3[k])
        for f in ("d", "levels"):
            n[f] = int(float(n[f]))
        for f in ("log_rho_hat", "time_s", "steps", "extra", "log_rho_exact"):
            n[f] = float(n[f])
        n["p"] = dict(kv.split("=") for kv in n["params"].split(";") if "=" in kv)
        out.append(n)
    return out


def timeouts(name):
    """v3 has no .csv.log per v2 file: report the v3 jobs of this file that have no CSV line."""
    return []


T.load, T.timeouts = load, timeouts
want = sys.argv[1:] or "calib tau s10 scaling fixedgeom xrho".split()
R = {n: load(n) for n in ("v2_calib", "v2_split", "v2_d500", "v2_d1000", "v2_fixedgeom", "v2_vertex1000", "v2_xrho")}
print(f"v3 rows used {len(_used)} of {len(_v3)}; v3 rows not matched: "
      f"{sorted(set(_v3) - _used)[:5]}\n")
for s in want:
    getattr(T, "sec_" + s)(R)
    print()
