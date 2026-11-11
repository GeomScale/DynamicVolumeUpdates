# MetabolicPolytopesCuttingPlanes

Estimate the fraction of a metabolic polytope that satisfies a linear inequality
cut — that is, compute

```
ρ = vol(P ∩ {cᵀx ≤ c₀}) / vol(P)
```

where `P = {v | Sv = 0, lb ≤ v ≤ ub}` is the steady-state flux space of a
genome-scale metabolic network. This is the **relative volume** on one side of a
cutting plane.

This repository holds two implementations:

| | the paper's method (`relvol/`, C++) | the original method (`src/`, MATLAB) |
|---|---|---|
| thresholds | quantiles of the sample (multilevel splitting): one sample per level | binary search with U/L t-tests |
| each ratio | long Markov chains stopped by an effective-sample-size rule, so the error follows the requested ε | sliding window (Cousins & Vempala) |
| sampler | billiard walk on {Ax ≤ b}, or volesti's CRHMC on the sparse form | CRHMC (PolytopeSamplerMatlab) |
| input | any H-polytope; metabolic models through their reduced or sparse form | metabolic models (`S v = 0, lb ≤ v ≤ ub`) |

`relvol/` also contains the original method on the same walk (`note`, `repo`) for the comparison in the paper.
Everything needed to rerun the paper's experiments is here:

- [`relvol/README.md`](relvol/README.md): build (CMake, volesti submodule pinned at `af0e2aa3`), methods, options,
  file formats;
- [`experiments/README.md`](experiments/README.md): case generators with exact answers, job lists, runner, and the
  index from each section and table of the paper to its experiment;
- [`results/README.md`](results/README.md): the raw output of every run reported in the paper, from both machines.

```sh
git submodule update --init                     # volesti (and PolytopeSamplerMatlab for the MATLAB code)
cmake -S relvol -B build && cmake --build build -j2
cd experiments && sh make_cases.sh cases && sha256sum -c cases.sha256 --ignore-missing
../build/relvol cases/simplex_d50_r1e-06.txt hybrid eps=0.1 seed=1
```

The rest of this file documents the MATLAB implementation.

## The MATLAB implementation

The method combines

- **Simulated annealing** over parallel halfspaces (Chalkis et al., 2023) to
  build a telescopic-product schedule,
- **Sliding-window convergence** (Cousins & Vempala, 2016) for per-ratio
  estimation, and
- **Constrained Riemannian HMC** (Kook et al., 2022) via
  [PolytopeSamplerMatlab](https://github.com/GeomScale/PolytopeSamplerMatlab)
  for affine-invariant, condition-number-independent sampling.

For a full mathematical description, see
[`misc/volume_ratio_method.md`](misc/volume_ratio_method.md); for implementation
details, see [`misc/IMPLEMENTATION_REPORT.md`](misc/IMPLEMENTATION_REPORT.md).

---

## Dependencies

### MATLAB toolboxes

| Toolbox | Used by | Required? |
|---------|---------|-----------|
| Statistics and Machine Learning Toolbox | `ul_test.m` (`tinv`) | **Yes** |
| Optimization Toolbox | `run_relative_volume.m` (`linprog`) | For the runner only |
| Parallel Computing Toolbox | Not used (`nWorkers = 1`) | No |

### PolytopeSamplerMatlab

Included as a git submodule at `PolytopeSamplerMatlab/`.  After cloning:

```bash
git submodule update --init --recursive
```

The upstream repository is
[https://github.com/ConstrainedSampler/PolytopeSamplerMatlab](https://github.com/ConstrainedSampler/PolytopeSamplerMatlab).

### C++ compiler (optional)

`PolytopeSamplerMatlab` ships with pre-compiled MEX binaries for `simdLen = 4`
on Linux, macOS (Intel), and Windows (x86-64). For `simdLen = 8` (roughly 2×
throughput), you need a C++ compiler configured for MATLAB:

```matlab
mex -setup C++
```

If no compiler is available, `init()` falls back to `simdLen = 4` automatically
with a warning.

---

## Quick Start

```matlab
% Add the repo to your MATLAB path
addpath('MetabolicPolytopesCuttingPlanes/src');

% Estimate the volume fraction for the E. coli core model at lambda = 0.5
result = run_relative_volume('data/e_coli_core', 0.5);

% Or call the low-level function directly
params = default_params();
problem = load('data/e_coli_core.mat').problem;
c = randn(size(problem.lb)); c = c / norm(c);
c_min = /* LP min c'x over P */;
c_max = /* LP max c'x over P */;
c0 = 0.5 * c_max + 0.5 * c_min;
[rho, diag] = relative_volume(problem, c, c0);
```

---

## API

### `[rho, result] = relative_volume(problem, c, c0, user_opts)`

Core algorithm. Estimates `vol(P ∩ {cᵀx ≤ c₀}) / vol(P)`.

| Argument | Description |
|----------|-------------|
| `problem` | Struct with `.Aeq` (=`S`), `.beq` (=`0`), `.lb`, `.ub`. Optionally `.Aineq`, `.bineq`. |
| `c` | Cost vector (d×1 or 1×d). |
| `c0` | Scalar threshold for the halfspace `cᵀx ≤ c₀`. |
| `user_opts` | (Optional) parameter struct overriding `default_params()`. |

Returns `rho` (scalar estimate) and `result` (struct with thresholds, per-ratio
estimates, convergence flags, step counts, etc.).

### `result = run_relative_volume(model_path, lambda, user_opts)`

End-to-end runner. Loads a `.mat` model, generates a random unit-norm cost
vector `c`, solves LPs for `c_min`/`c_max`, sets `c₀ = (1−λ)c_max + λc_min`,
and calls `relative_volume`.

| λ | c₀ | Expected ρ |
|---|----|-----------|
| 0 | c_max | ≈ 1 (cut contains nearly all of P) |
| 0.5 | midpoint | intermediate |
| 1 | c_min | ≈ 0 (cut barely intersects P) |

### `params = default_params()`

Returns the default parameter struct. Override individual fields:

```matlab
params = Setfield(default_params(), struct('r', 0.15, 'epsilon', 0.05));
```

| Parameter | Default | Description |
|-----------|---------|-------------|
| `r` | 0.1 | Target lower bound for each volume ratio |
| `delta` | 0.05 | Half-width of target interval `[r, r+δ]` |
| `alpha` | 0.20 | Significance level for U/L t-tests |
| `nu` | 10 | Number of sublists for U/L tests |
| `N_utest` | 320 | Points per sublist (total = ν × N_utest) |
| `epsilon` | 0.10 | Target relative error for final estimate |
| `max_annealing_iter` | 200 | Max Phase 1 construction iterations |
| `max_bisect_iter` | 100 | Max binary search iterations per body |
| `simdLen` | 8 | Parallel chains per `step()` |
| `t_max_safety` | 1.01 | Inflate sampled t_max by this factor |
| `verb` | 1 | 0 = quiet, 1 = normal, 2 = detailed |

### `simdLen = init()`

Sets up MATLAB paths and compiles MEX solvers. Called automatically by both
`relative_volume` and `run_relative_volume`. Idempotent — subsequent calls are
no-ops.

---

## Algorithm sketch

**Phase 1 — Annealing schedule.** Build a descending sequence of thresholds
`t_max > t_k > … > t₁ > c₀` via binary search with U/L statistical tests
(one-tailed t-tests). Each adjacent pair of bodies satisfies
`vol(Pᵢ)/vol(Pᵢ₊₁) ∈ [r, r+δ]` with confidence `1−α`. The number of phases
is `O(log₁/ᵣ ρ⁻¹)`.

**Phase 2 — Ratio estimation.** For each pair, sample from the outer body via
CRHMC and test membership in the inner body. Convergence is detected by a
sliding window on the cumulative running average (Cousins & Vempala, 2016).

**Phase 3 — Assembly.** Multiply ratios in log-space;
`log ρ̂ = Σ log r̂ᵢ`. Per-ratio error is budgeted as `εᵢ = ε/√(n+1)`.

Each body's sampler runs a burn-in of `⌈15 × d^0.52⌉` steps
(Kook et al., 2022, empirical mixing rate) and is then frozen to guarantee
a time-homogeneous chain for the sliding window.

---

## Repository structure

```
MetabolicPolytopesCuttingPlanes/
├── relvol/                     The paper's implementation (C++): relvol.cpp, CMakeLists.txt, README.md
├── volesti/                    volesti submodule (af0e2aa3), used header-only by relvol
├── experiments/                Case generators, job lists, runners, analysis scripts, MATLAB harness
├── results/                    Raw results of every run in the paper (laptop/, pc/)
├── src/
│   ├── init.m                  Path setup & MEX compilation
│   ├── default_params.m        Parameter defaults
│   ├── relative_volume.m       Core algorithm (Phase 1–3)
│   ├── run_relative_volume.m   End-to-end runner
│   ├── ul_test.m               U/L statistical tests
│   ├── new_window.m            Sliding window constructor
│   ├── sliding_window.m        update_window() — O(1) amortized min/max
│   └── update_window.m         (see sliding_window.m)
├── data/
│   ├── e_coli_core.mat         Example metabolic model
│   ├── e_coli_core.json        The same model (BiGG JSON; reaction names)
│   ├── e_coli_core.sf          The same model as sparse text: m n nnz, triplets of S, bounds (relvol input)
│   └── e_coli_core.fva         Flux variability ranges (build/fva data/e_coli_core.sf > data/e_coli_core.fva)
├── misc/
│   ├── volume_ratio_method.md   Mathematical framework
│   └── IMPLEMENTATION_REPORT.md Implementation walkthrough
└── LICENSE                     MIT
```

---

## References

- A. Chalkis, I. Z. Emiris, and V. Fisikopoulos. *A Practical Algorithm for
  Volume Estimation based on Billiard Trajectories and Simulated Annealing.*
  ACM JEA, 28(1):1–34, 2023.
- B. Cousins and S. Vempala. *A Practical Volume Algorithm.* Math. Prog.
  Comp., 8(2):133–160, 2016.
- Y. Kook, Y. T. Lee, R. Shen, and S. S. Vempala. *Sampling with Riemannian
  Hamiltonian Monte Carlo in a Constrained Space.* NeurIPS, 35, 2022.
- M. Dyer and A. Frieze. *On the Complexity of Computing the Volume of a
  Polyhedron.* SIAM J. Comput., 17(5):967–974, 1988.

## License

MIT — see [LICENSE](LICENSE). volesti (submodule) is LGPL-3.0; relvol uses its headers unmodified.
