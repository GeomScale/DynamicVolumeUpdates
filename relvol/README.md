# relvol — the paper's implementation

One C++ driver, `relvol.cpp`, estimates the relative volume of a cut

    rho = vol(P ∩ {c·x ≤ c0}) / vol(P),        P = {x : A x ≤ b}  (or P = {v : S v = 0, lb ≤ v ≤ ub})

with the paper's method (`hybrid`), plain multilevel splitting (`split`), the note's algorithm on the same walk
(`note`, the ablation), a billiard-walk re-implementation of this repository's MATLAB code (`repo`), and two baselines
(`naive`: two volume computations; `direct`: plain Monte Carlo). It uses volesti header-only (the `volesti/` submodule,
commit `af0e2aa3`, which produced every result in `results/`). `crhmc_chains.hpp` wraps volesti's CRHMC so that a
chain can be restarted from given points; `fva.cpp` computes flux variability ranges for the metabolic inputs.

## Build

```sh
git submodule update --init volesti
cmake -S relvol -B build            # from the repository root
cmake --build build -j2             # build/relvol, build/fva  (about 2 minutes; relvol.cpp is one heavy unit)
```

Needs a C++17 compiler, CMake ≥ 3.14, Eigen 3.4 and Boost (the system copies are used if found, otherwise volesti's
CMake downloads them), and network access once for lp_solve 5.5 (fetched into `volesti/external/_deps`).

The published timings used `-march=native` (default; `-DRELVOL_NATIVE=OFF` to disable). Variants with patched volesti
headers, used for two checks in the paper:

```sh
cmake -S relvol -B build_b27 -DRELVOL_OVERRIDE=relvol/overrides/crhmc_fixed_weights   # CRHMC with the Lewis weights fixed
cmake -S relvol -B build_abw -DRELVOL_OVERRIDE=relvol/overrides/abw_fix               # accelerated billiard walk fix
```

## Run

```sh
build/relvol <case file> <method> [key=value ...]
build/relvol experiments/cases/simplex_d50_r1e-06.txt hybrid eps=0.1 seed=1 verbose=1
```

It prints one CSV line (with `verbose=1`, stage messages go to stderr):

| column | meaning |
|---|---|
| case, method, params, seed | the input; params lists the effective parameter values |
| d, m | dimension and number of inequalities (for `.sfcase`: reactions and metabolites) |
| log_rho_hat | natural log of the estimate (NaN on failure) |
| levels | number of thresholds (bodies) used |
| time_s | wall time, including rounding and setup |
| steps | walk steps (CRHMC: steps of one chain × chains) |
| reflections | billiard reflections (0 for CRHMC) |
| extra | method-specific: `hybrid` pass-2 steps; `split` last fraction; `note` extra points of the literal Remark 1; `repo` failed searches; `direct` points below c0; `crhmccheck` τ; `naive` log vol(P) |
| failures | billiard steps that hit the reflection cap and were rejected; `hybrid` budget cap `Lmax` hit; `note`/`repo` searches or windows that did not converge |
| log_rho_exact | exact value from the case file (NaN if unknown) |

### Methods and keys (defaults in parentheses)

- **common:** `seed` (1), `k` walk steps per recorded point (1), `burn` (100), `verbose` (0).
- **`hybrid`**, the paper's method:
  - Pass 1 is a splitting pilot with `Np` points per level (500; use ≥ 2d) and `kp` steps per point (3). It fixes
    the thresholds (empirical p₀ = 0.1 quantiles) and gives stationary points of every body.
  - Pass 2, per level: `chains` chains (4) start from pilot points and record the indicator after every step.
  - A level stops when the batch-means ESS reaches (1 − r)/(r εᵢ²), with εᵢ = `eps`/√n, and R̂ < `Rmax` (1.05).
  - `Lmax` caps the steps (10⁸).
  - `target=pilot` evaluates r at the pilot's ratio instead of the running estimate. This removes the small upward
    bias at ε = 0.3 (paper, calibration section).
- **`split`:** `N` points per level (1000), `p0` (0.1), `k` (the paper uses 3).
- **`note`:** the note's algorithm.
  - Thresholds come from a binary search with U/L t-tests (r, δ, α, ν, N = 0.1, 0.05, 0.10, 10, 125), reusing one
    sample per search.
  - Each ratio is then estimated with the Cousins–Vempala sliding window. `W` is the window (`note` = 4d² + 500, or a
    number) and `Wcap` (100) caps a ratio at Wcap·W points.
- **`repo`:** this repository's MATLAB algorithm on the billiard walk: `eps`, `chains` (8), `prefill` (1),
  `Wrepo` (0 = the repository's window rule), `dimfac` (1).
- **`naive`:** log vol(P ∩ H) − log vol(P) from two volesti volume computations, each after max-ellipsoid rounding.
  - `walk`: `bw` is cooling balls with the billiard walk, used in the paper; `abw` is the accelerated billiard walk
    (biased for d ≥ 50, see `abwbug`); `cg_cdhr` and `cg_ball` are Gaussian cooling.
  - Other keys: `eps` (0.1), `round` (1).
- **`direct`:** `N` points of P, fraction below c0.
- **`vdirect`:** the same with a volesti walk `vwalk` (`rdhr`, `cdhr`, `bw`).
- **`sampler=crhmc`** (for `hybrid`, `repo`, `crhmccheck`) uses volesti's CRHMC on the original form of P:
  - `kp` (10): pilot steps per point.
  - `hburn` (5000): steps after the step-size warm-up has finished, before the chains are frozen.
  - `cweight`: 1 = weighted barrier, volesti's default; 0 = unweighted. This is the B27 switch: the weighted barrier
    biases a tail of e_coli_core.
  - `cburn`, `creg`, `cthresh`, `box`: further CRHMC settings.
  - `crhmccheck` runs `L` steps (20000) of 4 chains and reports the indicator mean and τ.

### Case files

`*.txt`: `#` comment lines, then

    d m
    A            (m rows of d numbers)
    b            (m numbers)
    c            (d numbers)
    c0           (a number, or frac:λ meaning c0 = t_lo + λ (t_hi − t_lo), t_lo/t_hi = min/max of c·x over P)
    log_rho_exact  (or nan)

`*.sfcase` (CRHMC on the sparse metabolic form): four lines, i.e. the path of a `.sf` model, the path of its `.fva`
file, the 0-based reaction index r, and c0; the cut is v_r ≤ c0. A `.sf` file is `m n nnz`, then nnz triplets
`i j value` (1-based) of S, then n lines `lb ub`. `experiments/generators/` writes both kinds.
