#!/usr/bin/env python3
"""Pick the jobs of one stage of a staged run (metabolic models on the benchmark PC, run_after_v2_pc.sh).

A knockdown cut at a smaller lambda lies inside the one at a larger lambda (v_j <= lo + lambda (hi - lo)), so its
relative volume is smaller and it costs more. Near a vertex of the flux polytope rho scales like lambda^d, so some
reactions give log rho of -100 at d = 24 and of thousands at d = 931: those runs cannot finish. Staging by lambda
spends one timeout per such reaction instead of one per job.

  filter_jobs.py JOBS [--lam L] [--seed S,...] [--drop MODEL,...] [--prev OUT.csv ...] [--need-seed1]
                 [--min-logrho X] [--order MODEL,...]

Prints the lines of JOBS ('<case> <method> key=value ...', case <dir>/<model>_<reaction>_f<lambda>.<ext>) whose
lambda is L (all if omitted) and whose seed is in S (all if omitted), without the models in --drop, ordered by
--order (largest models first, for load balance). Using the runs in --prev (OUT.csv, OUT.csv.done, OUT.csv.log):
  - a job is dropped if a job of the same reaction failed or timed out there (a larger lambda);
  - --need-seed1 (instead of the rule above): kept only if the same case with seed=1 finished there (in a .done, not
    in a .log);
  - --min-logrho X: kept only if a finished run of the same case (.txt stem, any method) estimated log rho >= X.
"""
import argparse
import csv
import os
import re


def parse(job):
    case = job.split()[0]
    stem = os.path.splitext(os.path.basename(case))[0]
    reaction, lam = stem.rsplit("_f", 1)
    m = re.search(r"(?:^| )seed=(\d+)(?: |$)", job)
    return stem, reaction, lam, (m.group(1) if m else "1")


ap = argparse.ArgumentParser()
ap.add_argument("jobs")
ap.add_argument("--lam")
ap.add_argument("--seed")
ap.add_argument("--drop", default="")
ap.add_argument("--prev", nargs="*", default=[])
ap.add_argument("--need-seed1", action="store_true")
ap.add_argument("--min-logrho", type=float)
ap.add_argument("--order", default="Recon3D,Recon3,Recon2,RECON1,iAT_PLT_636,e_coli_core")
a = ap.parse_args()

done, bad, logrho = set(), set(), {}
for p in a.prev:
    if os.path.exists(p + ".done"):
        done |= set(open(p + ".done").read().splitlines())
    if os.path.exists(p + ".log"):
        for line in open(p + ".log"):
            if line.startswith(("TIMEOUT ", "FAIL ")):
                bad.add(line.split(None, 2)[2].strip())
    if os.path.exists(p):
        for row in csv.reader(open(p)):
            logrho[os.path.splitext(row[0])[0]] = float(row[6])
bad_reactions = {parse(j)[1] for j in bad}

drop = [m for m in a.drop.split(",") if m]
order = a.order.split(",")
seeds = a.seed.split(",") if a.seed else None
out = []
for line in open(a.jobs):
    j = line.strip()
    if not j or j.startswith("#"):
        continue
    stem, reaction, lam, seed = parse(j)
    model = next((m for m in order if reaction.startswith(m + "_")), "")
    if (a.lam and lam != a.lam) or (seeds and seed not in seeds) or model in drop:
        continue
    if not a.need_seed1 and reaction in bad_reactions:
        continue
    if a.need_seed1:
        j1 = re.sub(r"(^| )seed=\d+( |$)", r"\1seed=1\2", j)
        if j1 not in done or j1 in bad:
            continue
    if a.min_logrho is not None and not logrho.get(stem, -float("inf")) >= a.min_logrho:
        continue
    out.append((order.index(model) if model in order else len(order), j))
for _, j in sorted(out, key=lambda t: t[0]):
    print(j)
