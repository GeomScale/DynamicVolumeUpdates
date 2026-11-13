# Experiments

Everything here runs from this directory. Case paths in the job lists are relative to it.

```sh
cmake -S ../relvol -B ../build && cmake --build ../build -j2   # ../build/relvol (see ../relvol/README.md)
sh make_cases.sh                      # all case sets, about 650 MB; or e.g. 'sh make_cases.sh cases'
sha256sum -c cases.sha256             # the files used for the paper (see the note below)
sh run_paper.sh list                  # experiment names, job lists, timeouts
CORES=0,2,4,6 OUT=../results/rerun sh run_paper.sh e10_hybrid      # one job per core, resumable
python3 analysis/summarize.py ../results/rerun/e10_hybrid.csv      # per-cell RMSE, RMSE/eps, bias, time, steps
```

A regeneration on 2026-11-12 matched 685 of the 693 checksums bit for bit, including every d = 500 and d = 1000
set. The other 8 are the κ = 10⁴ images at d = 100 (`cubeill_diag_d100_*`, `simplexill_d100_*`). Their numbers
differ from the originals only in the last digits (relative difference below 10⁻¹³): the random
rotation goes through LAPACK, whose last bits depend on the BLAS build and the CPU. ρ and the bodies are the same.

`run_paper.sh` calls `run_jobs.py OUT JOBFILE --cores C --timeout T`. That runs each job line as
`../build/relvol <line>` (or `$RELVOL_BIN`), pinned with `taskset` to one core. It appends the CSV line to OUT and
logs failures and timeouts to `OUT.log`. Jobs already listed in `OUT.done` are skipped, so an interrupted batch
resumes where it stopped. Pin to physical cores of one type, one job per core, on an otherwise idle machine. Timings
in `../results/` were measured that way.

## Case sets (`generators/`)

Exact ρ is computed in rational arithmetic (big integers). Thresholds lie on a 2⁻⁴⁰ grid and hit the target ρ to 10+
digits. ρ is affine invariant, so the ill-conditioned images (κ = 10⁴) keep the exact value.

| set | generator | contents |
|---|---|---|
| `cases/` | `make_cases.py` | d = 10, 20, 50, 100, 200 × ρ = 10⁻¹, 10⁻³, 10⁻⁶, 10⁻¹⁰. Families: `cube_e1` (slab), `cube_diag` (corner cut, Irwin–Hall), `simplex` (random direction), and their images `cubeill_diag`, `simplexill`. No exact answer: `randhpoly` (m = 10d), `birkhoff` B₄…B₁₅ at λ = 0.5, 0.25, 0.1 |
| `cases_big/` | `make_cases.py --dims 500` | the same at d = 500 (randhpoly: m = 5000) |
| `cases_big1000/` | `make_cases_cube.py` | cube families at d = 1000 (the exact simplex CDF takes hours there) |
| `cases_fixedgeom/` | `make_cases_fixedgeom.py` | fixed relative depth for every d = 10…1000: facet translations of the cube and the simplex (λ = 10⁻³, 10⁻⁶), vertex cuts of the cube (λ = 0.45, 0.4, where log(1/ρ) = Θ(d)) |
| `cases_xrho/` | `make_cases_xrho.py` | ρ = 10⁻³⁰, 10⁻⁶⁰, 10⁻¹⁰⁰, d = 50, 100, 200 |
| `cases_ecoli/`, `cases_ecoli_all/` | `make_ecoli.py [--all]` | e_coli_core knockdowns v_r ≤ lo_r + λ(hi_r − lo_r), λ = 10⁻¹…10⁻⁵. Without `--all`: biomass, SUCDi, FRD7. With `--all`: all 87 reactions with a non-zero FVA range. Inputs are in `../data/`. Writes `.txt` (24-dimensional full-dimensional form, billiard walk) and `.sfcase` (sparse form, CRHMC) |
| `cases_metabolic/` | `make_metabolic.py PREFIX cases_metabolic [--json MODEL.json]` | knockdowns v_j ≤ lo_j + λ(hi_j − lo_j), λ = 10⁻¹, 10⁻³, 10⁻⁵, of the objective (if named and not fixed) and 10 random reactions (seed 1) of e_coli_core (d = 24), iAT_PLT_636 (289), RECON1 (931), Recon2 (2430). Input: `relvol/tools/simplify_export` output (volesti PR #520) in `../data/models/`. Writes one shared, centred polytope per model (`<model>.y.poly`), `.txt` cases with a numeric c0 (run with `ellround=0 lp=0 preround=3`) and `.sfcase` files for the CRHMC check. Models: `research_G_standard_form/models/` of the workspace |

## Index: paper → experiment

Names are the `run_paper.sh` names and the CSV names in `../results/`. Raw results: `../results/laptop/` and
`../results/pc/`. The benchmark machine re-ran every timing-bearing grid (`pA*`) and all large runs. Tables with
timings use `pc/`; accuracy replicates on both machines.

| paper (section / table) | experiments | machine |
|---|---|---|
| Hybrid calibration (RMSE/ε table) | `e10_hybrid` (ε = 0.3, 0.1, 0.03; d ≤ 200), `pA1_hybrid` (same, timed) | laptop, PC |
| — target from the pilot ratio (bias fix at ε = 0.3) | `n2_biasfix` | laptop |
| — calibration at d = 500 (ε = 0.3, 0.03) | `n4_calib_d500` | PC |
| Cost of one run (τ table, steps to 10%) | `pA1_hybrid`, `pA2_split` (= `e1_split`), `pA3_note` (= `e3_note` + `e7_heavy` + `e9_note_d200`) | PC (laptop) |
| Ablation: the note's window at d = 500 | `n7_note_d500` | PC |
| Scaling to d = 1000 | `pB1_d500`, `pB2_d1000` | PC |
| Fixed geometry (facet vs vertex cuts) | `n1_fixedgeom`, `n1b_vertex1000` (12 h cap) | PC |
| Estimator vs sampler (2×2 table) | `e10_hybrid`, `e11_repo_cpp`, `e13_crhmc_cpp`, MATLAB `e12` (below); `summ_2x2.py` | laptop |
| — the note's rule at other ε | `e11b_repo_cpp_eps`; `summ_repo.py` | laptop |
| — CRHMC burn-in and weights | `e13e_burn`, `e13f_hburn`, `e13c_noweight`, `pA4_crhmc` (CRHMC hybrid, `hburn=5000`, timed); checks `e14_*.txt` (below) | laptop, PC |
| Plain splitting (error vs d, k, N) | `e1_split`, `e6_ksens`, `e8_extra` (N = 10⁴); `report.py` | laptop |
| Two volume computations | `e2_naive`, `pA6_naive` (cooling balls); `n5_naive_cg` (Gaussian cooling); `abwbug` (accelerated billiard walk bias) | laptop, PC |
| Direct Monte Carlo | `e4_direct` | laptop |
| Bodies without exact answers | `e5_nonexact` | laptop |
| Extreme ρ | `n3_xrho` | PC |
| Application: e_coli_core knockdowns | `e15_ecoli` (3 reactions; CRHMC weighted), `e15b_ecoli_noweight` and `pA5_ecoli` (the same with CRHMC unweighted, `cweight=0`); `n6_ecoli_all` (87 reactions, unweighted) | laptop, PC |
| Application: genome-scale models (cost against d) | `m1_metabolic` (hybrid, billiard walk, 3 seeds), `m2_metabolic_crhmc` (CRHMC on the sparse forms, independent check); on the PC run staged by `run_after_v2_pc.sh` + `filter_jobs.py` (by lambda; Recon2 one seed; m2 only where log rho >= -30) | PC |

`e12_skipped.txt`, `e13_skipped.txt`: jobs dropped on purpose (time budget; CRHMC on the 10⁻¹⁰ slab times out).

### MATLAB: this repository's code (`e12`) and PolytopeSamplerMatlab checks

These need MATLAB with the Statistics and Optimization toolboxes, and the `PolytopeSamplerMatlab` submodule.

```sh
MATLAB=/path/to/matlab sh matlab/run_repo_grid.sh jobs/matlab/e12_repo_matlab_0.txt ../results/rerun/e12_repo_matlab_0.csv 0 1800
```

`run_repo_jobs.m` calls `src/relative_volume.m` unchanged on each case. It passes {Ax ≤ b} as `Aineq`/`bineq` with
an LP bounding box. Each job line is `case eps rep [key=value]` (overrides of `default_params`). Output is CSV in
relvol's format; `failures` = 2 marks a timeout. In the paper, the lists `e12_repo_matlab_{0,1}`,
`e12b_repo_matlab_{0..4}` and `e12c_rerun` were spread over six cores into `e12_repo_matlab_{0..5}.csv`.

- `psm_check.m` gives PSM parity with volesti's CRHMC on 5 bodies → `e14_psm_check.csv`.
- `psm_ecoli.m` is the B27 test in PSM (weighted barrier on/off, Pr[v_SUCDi ≤ 10]) → `e16_psm_ecoli_b27.csv`.

### Sampler checks (single commands, logs in `../results/laptop/`)

- `e14_volesti_check.txt`: `relvol <case> crhmccheck L=20000 seed=s` on `cube_diag_d10`, `cube_diag_d50`,
  `simplex_d50`, `simplexill_d50` and `cubeill_diag_d100` (all at ρ = 10⁻¹).
- `e14_crhmc_step_cost.txt`: cost per CRHMC step against the density of A.
- `e14_b27_cube.txt`: `crhmccheck` with `cweight=1/0` on the uncut cube (no bias there).
- `e15_sucdi_direct.txt`: reference Pr[v_SUCDi ≤ c0] by `direct` (2·10⁶ points), then `crhmccheck L=300000` with
  each combination of `cweight`/`creg`.
- `e15_b27_bisect.txt`: the same over seeds, by configuration: default, `cweight=0`, `creg=0`, sparse vs reduced form,
  and `fixed-Lewis-weights` (the build with `relvol/overrides/crhmc_fixed_weights`).

## Analysis (`analysis/`)

The scripts read `../results/laptop/` by default; set `RELVOL_RESULTS=<dir>` for another directory.

| script | output |
|---|---|
| `summarize.py CSV... [--grep s]` | any experiment, per cell: RMSE, RMSE/ε, bias, time, steps |
| `report.py` | pooled and per-case tables of e1–e8 (`summary_exact_*.txt`, `summary_nonexact.txt`) |
| `analyse.py CSV [--by family]` | bias, RMSE, sd(log ρ̂) by case or family |
| `summ_2x2.py` | the estimator × sampler table (`summary_2x2.txt`) |
| `summ_repo.py` | the note's rule (re-implementation and MATLAB) per d, ρ |
| `make_report.py` | `../results/report.html`: figures and tables of e1–e10 |
