# MetabolicPolytopesCuttingPlanes

How much of a polytope survives one linear cut? This repository estimates

```
rho = vol(P ∩ {c·x ≤ c0}) / vol(P)
```

without computing either volume. `P` is an H-polytope `{x : Ax ≤ b}`, or a metabolic flux polytope
`{v : Sv = 0, lb ≤ v ≤ ub}`.

## The method

1. **Telescoping.** For any thresholds `t1 > t2 > … > c0`, write `P_i = P ∩ {c·x ≤ t_i}`. Then
   `rho = r_0 · r_1 · … · r_{n-1}`, where `r_i = vol(P_{i+1}) / vol(P_i)`. Each `r_i` is about 0.1 and easy to
   estimate, even when `rho` is 1e-10.
2. **Pass 1 (pilot): multilevel splitting.**
   - Sample the current body and put the next threshold at the 10 % quantile of `c·x`.
   - Keep the points below it as seeds. They are already uniform in the next body, so no burn-in is needed.
   - Re-whiten the coordinates and refill the sample from the seeds.
   - Repeat until `c0` is reached. Pass 1 keeps the thresholds, coordinates and samples; its own estimate is
     discarded.
3. **Pass 2: estimation.**
   - For each level, 4 chains start at pilot points and record the indicator `c·x ≤ t_{i+1}` after every step.
   - A level stops when the effective sample size of that indicator gives a relative error of `eps/√n` and the
     chains agree (R̂ < 1.05).
   - The answer is the product of the pass-2 ratios. Pilot points are used only as starting points, never counted.

The delivered error follows the requested `eps`. The cost is about `τ · log²(1/rho) / eps²` walk steps, where `τ`
(the autocorrelation time of the indicator) is 2–2.6 billiard steps in all experiments up to d = 1000. The default
sampler is our billiard walk, which can restart from given points. volesti's CRHMC on the sparse form is the
alternative (`sampler=crhmc`).

## Quick start

```sh
git submodule update --init volesti
cmake -S relvol -B build && cmake --build build -j2      # about 2 minutes; needs C++17, CMake ≥ 3.14
build/relvol data/example_cube10.txt hybrid eps=0.1 seed=1
```

`data/example_cube10.txt` is the cube `[-1,1]^10` cut by `x_1 ≤ -0.999998`, so the exact value is `rho = 1e-6`. The
run prints one CSV line:

```
example_cube10.txt,hybrid,eps=0.1;Np=500;kp=3;chains=4,1,10,20,-13.75419163,6,0.039967484,49780,471923,40680,0,-13.81551056
```

The seventh field is `log(rho_hat)` (−13.754, i.e. `rho_hat ≈ 1.06e-6`) and the last is the exact `log(rho)`
(−13.816). In between come the levels (6), the time (0.04 s) and the walk steps. Add `verbose=1` to see the stages
on stderr. With the same budget, plain Monte Carlo (`direct N=100000`) finds no point in the cut and returns `-inf`.

Input file format, every method and every option: [`relvol/README.md`](relvol/README.md).

## Methods (`build/relvol <case> <method> [key=value …]`)

| method | what it is |
|---|---|
| `hybrid` | **the method above** (the paper's); key options `eps`, `Np`, `chains`, `target=pilot` |
| `split` | plain multilevel splitting (pass 1 alone, with its own estimate); fast but not calibrated |
| `note` | the earlier design: binary-search thresholds and a sliding window `W = 4d² + 500`; the ablation |
| `repo` | the MATLAB code of `src/` re-implemented on the billiard walk |
| `naive` | two volesti volume computations, divided; **pass `walk=bw`** (the default `abw` is biased for d ≥ 50) |
| `direct` | plain Monte Carlo: fraction of N uniform points below `c0` |
| `vdirect`, `crhmccheck` | sampler checks |

## Repository layout

| path | contents |
|---|---|
| `relvol/` | C++ implementation (one file, `relvol.cpp`), CRHMC wrapper, FVA tool, CMake → [README](relvol/README.md) |
| `experiments/` | case generators with exact answers, job lists, parallel runner, analysis scripts → [README](experiments/README.md) |
| `results/` | raw CSV output of every run in the paper (`laptop/`, `pc/`) → [README](results/README.md) |
| `data/` | `example_cube10.txt`; the e_coli_core model as `.mat`, `.json`, `.sf` (sparse text) and `.fva` (flux ranges) |
| `src/` | the original MATLAB implementation (binary search + sliding window + CRHMC) → [README](src/README.md) |
| `misc/` | notes on the MATLAB method |
| `volesti/` | submodule, pinned at `af0e2aa3`; used header-only by `relvol` |
| `PolytopeSamplerMatlab/` | submodule, needed only by the MATLAB code |

## Reproducing the paper

```sh
cd experiments
sh make_cases.sh cases                                   # d = 10..200 benchmark cases (all sets: ~650 MB)
sh run_paper.sh list                                     # experiment names
CORES=0,2,4,6 OUT=../results/rerun sh run_paper.sh e10_hybrid
python3 analysis/summarize.py ../results/rerun/e10_hybrid.csv
```

[`experiments/README.md`](experiments/README.md) maps every table and section of the paper to its experiment.

## Status (2026-11-12)

- **Code version.** The results in `results/` were produced with the pilot threshold at the midpoint of two order
  statistics; the code now uses the order statistic itself. See [`results/README.md`](results/README.md).
- **Incomplete runs.** `n6_ecoli_all` is partial (1804 of 2175 jobs). `n1b_vertex1000` has not finished.
- **Machine-specific paths.** `.sfcase` files (CRHMC on the sparse e_coli form) store absolute paths. Regenerate them
  on each machine with `python3 generators/make_ecoli.py [--all]`.

## License

MIT — see [LICENSE](LICENSE). volesti (submodule) is LGPL-3.0; relvol uses its headers unmodified.
