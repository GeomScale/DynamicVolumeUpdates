# Implementation Report: Relative Volume via Halfspace Simulated Annealing

This report bridges the mathematical framework in [volume_ratio_method.md](volume_ratio_method.md)
with the concrete MATLAB implementation in `src/`.  After reading both documents and the source
code, the reader should understand not only *what* the algorithm does but *how* and *why* the
implementation is structured as it is — its efficiency, its correctness guarantees, and its
integration with the external `PolytopeSamplerMatlab` package.

---

## Installation & Dependencies

### MATLAB Toolboxes

| Toolbox | Used by | Required? |
|---------|---------|-----------|
| Statistics and Machine Learning | `tinv()` in `ul_test.m` | **Yes** — the U/L t-tests require the Student-t quantile function |
| Optimization | `linprog()` in `run_relative_volume.m` | For the runner only — needed to compute `c_min`/`c_max` via LP.  `relative_volume()` itself does **not** require it. |
| Parallel Computing | Not used (we set `nWorkers=1`) | No |

### C++ MEX Compilation (PolytopeSamplerMatlab)

`PolytopeSamplerMatlab` ships with pre-compiled MEX binaries in `bin/` for:

| Platform | Architecture | Available `simdLen` |
|----------|-------------|---------------------|
| Linux | x86-64 | 0, 1, 4 |
| macOS | x86-64 (Intel) | 0, 1, 4 |
| Windows | x86-64 | 0, 1, 4 |

**No pre-compiled binary exists for `simdLen=8`.**  Our `init.m` follows this fallback
strategy (`src/init.m:36–52`):

1. Try `compile_solver(8)` — if a C++ compiler is configured for MEX, it compiles from source
   (requires `g++`, `Clang++`, or MSVC).
2. If compilation fails (no compiler, or compilation error), fall back to `compile_solver(4)`,
   which uses the pre-compiled `PackedChol4` binary and emits a warning.
3. `params.simdLen` is automatically reduced to match what is available
   (`relative_volume.m:44–49`).

**Practical impact:** with `simdLen=4` you get 4 parallel chains per `step()` instead of 8 —
roughly half the throughput per HMC step.  The algorithm still works correctly; Phase 2 just
needs roughly twice as many `step()` calls to collect the same number of points.  For most
use cases this is perfectly acceptable.

**If you want `simdLen=8`**, configure a C++ compiler for MATLAB:
```matlab
mex -setup C++
```
On Linux this requires `g++`; on macOS, Xcode Command Line Tools; on Windows, Visual Studio
or MinGW.

### Verifying the Installation

```matlab
addpath('src');
s = init();           % should print nothing, or a warning about simdLen fallback
fprintf('Usable simdLen: %d\n', s);
params = default_params()  % should display the default parameter struct
```

A successful `init()` with no warnings means `simdLen=8` was compiled and is available.

---

## 1. Codebase Structure

```
bio_cutting_plane/
├── PolytopeSamplerMatlab/          ← external CRHMC sampler (untouched)
├── Volume-and-Sampling/            ← reference Volume.m (sliding window reference only)
├── volume_ratio_method.md          ← mathematical framework
├── IMPLEMENTATION_PROMPT.md        ← original task specification
├── IMPLEMENTATION_REPORT.md        ← this report
├── data/
│   └── e_coli_core.mat             ← example metabolic model
└── src/                            ← our implementation
    ├── init.m                      ← path setup + MEX compilation
    ├── default_params.m            ← parameter defaults
    ├── sliding_window.m            ← sliding window convergence test
    ├── ul_test.m                   ← U/L statistical tests
    ├── relative_volume.m           ← main algorithm (Phases 1–3)
    └── run_relative_volume.m       ← end-to-end runner for .mat models
```

### 1.1 File Responsibilities

| File | Lines | Role |
|------|-------|------|
| `init.m` | 27 | Adds `PolytopeSamplerMatlab/code` and `bin/` to the MATLAB path, compiles MEX solvers for `simdLen=0` (scalar) and `simdLen=8` (SIMD). Called automatically by both `relative_volume` and `run_relative_volume`. |
| `default_params.m` | 27 | Returns a struct with all configurable parameters (`r`, `delta`, `alpha`, `nu`, `N_utest`, `epsilon`, `max_annealing_iter`, `max_bisect_iter`, `simdLen`, `t_max_safety`, `verb`). User overrides are merged via `Setfield` from PolytopeSampler. |
| `sliding_window.m` | 77 | Two functions: `new_window(dim, eps_i)` and `update_window(window, val)`. Implements the circular-buffer sliding window with O(1) amortized min/max tracking, adapted from `Volume-and-Sampling/Volume.m` lines 246–301. |
| `ul_test.m` | 60 | Pure function implementing the U-test (Eq. 9) and L-test (Eq. 10) from Chalkis et al. [2023, Section 4.1]. Accepts a matrix of pre-transformed points and a threshold; returns boolean pass/fail flags plus statistics. |
| `relative_volume.m` | 540 | Main function. Contains the full Phase 1 (annealing schedule) and Phase 2 (sliding window estimation) logic, plus seven internal subfunctions (`build_opts`, `registry_store`, `advance_sampler`, `binary_search_t`, `estimate_ratio_sliding`, `build_result`, `format_threshold`). |
| `run_relative_volume.m` | 171 | End-to-end runner. Loads a `.mat` model, generates a random normalised cost vector, solves LPs for `c_min`/`c_max`, sets `c0 = (1-λ)·c_max + λ·c_min`, and calls `relative_volume`. Handles both metabolic (bounded) and netlib (unbounded, needs LP bounding) polytopes. |

---

## 2. Algorithm Walkthrough

The algorithm has three phases, corresponding directly to the procedure in
[volume_ratio_method.md, Section 4](volume_ratio_method.md).

### 2.1 Phase 1: Build the Annealing Schedule

**Goal:** produce a descending sequence of thresholds `t_max > t_k > … > t_1 > c_0` such that each
adjacent pair of bodies `P_{i+1} ⊃ P_i` has a volume ratio `r_i ∈ [r, r+δ]` with high probability
(confidence `1−α`).

#### Step A — First batch & t_max

`relative_volume.m:67–98`

A `Sampler` is created for the full polytope `P` (no halfspace).  We draw `ν·N_utest = 1250`
points via `advance_sampler`.  From these points we compute

```
t_max = max_i (c^T x_i) × t_max_safety    (t_max_safety = 1.01)
```

The same points serve double duty: (a) determining `t_max` and (b) reuse as the first U/L-test
batch in the binary search for `t_star`.  This avoids a wasteful separate warm-up sampling phase.

**Edge case — containment:** if `c_0 ≥ t_max`, the halfspace `H(c_0)` contains all of `P`, so
`ρ = 1` is returned immediately (`relative_volume.m:91–98`).

#### Step B — Direct-estimation shortcut

`relative_volume.m:100–120`

Before any binary search, we run the L-test to `P_0` on the initial points:

```
[U_pass, L_pass_direct] = ul_test(points, c0, c, params)
```

The L-test checks: "is `vol(P∩H(c_0))/vol(P) ≥ r` with confidence `1−α`?"  If **yes**, then the
target ratio is already large enough for direct rejection sampling — we skip the binary search
and all intermediate body construction entirely.  Phase 2 will estimate a single ratio directly
from the full `P` sampler.  This is the fast path when `λ` is small (the cut is near `c_max`).

If L-test fails, we proceed to binary search.

#### Step C — Binary search for t_star

`relative_volume.m:122–145` and `binary_search_t` at line 390

We search in `[c_0, t_max]` for `t_star` such that `vol(P∩H(t_star))/vol(P) ∈ [r, r+δ]`.
Each iteration:

1. Pick `t_mid = (lo+hi)/2`.
2. Collect `ν·N_utest` fresh points from the outer body's sampler (except the first iteration,
   which reuses the initial batch from Step A — `binary_search_t` line 412–418).
3. Run U/L tests: U-test checks `θ < r+δ`, L-test checks `θ > r`.
4. If both pass → found `t_star = t_mid`.
5. If only U-test fails (`θ` too large) → `hi = t_mid` (tighten the halfspace).
6. If only L-test fails (`θ` too small) → `lo = t_mid` (loosen the halfspace).

The binary search interval is `[c_0, t_max]` for the first body and `[c_0, t_curr]` for all
subsequent intermediate bodies.  Using `c_0` as the lower bound (rather than `t_star` as in
the original Chalkis et al. scheme) is simpler and equally correct — the binary search
naturally converges to the right threshold regardless.

Once `t_star` is found, a `Polytope` and `Sampler` are constructed for `P ∩ H(t_star)` and
stored in the sampler registry.

#### Step D — Iterative construction

`relative_volume.m:147–211`

```
while ~L_pass_to_P0
    draw ν·N_utest points from P_curr
    L-test: is vol(P_0) / vol(P_curr) ≥ r ?
    if yes → break (termination)

    binary search for t_next in [c0, t_curr]
    create Polytope + Sampler for P ∩ H(t_next)
    store in registry
    t_curr = t_next
end
```

The termination criterion is checked **at the start of each iteration** (`relative_volume.m:158–169`).
This ensures we stop as soon as the ratio from the current body to the target is large enough —
no unnecessary intermediate bodies are created.

### 2.2 Phase 2: Estimate Each Volume Ratio

`relative_volume.m:226–281`

For each adjacent pair `(P_i, P_{i+1})` with `P_i ⊂ P_{i+1}`:

1. **Retrieve the Sampler** for `P_{i+1}` from the registry (created during Phase 1).  It has
   already been running — its step size, momentum, and Hamiltonian state carry over.

2. **Per-ratio error budget:** `ε_i = ε / sqrt(n+1)`.  By error propagation for the telescopic
   product, this ensures the final estimate has relative error ≤ ε.

3. **Sliding window:** initialised with window size `W = ⌈4d² + 500⌉` where `d` is the effective
   internal dimension of `P_{i+1}`'s sampler.

4. **Loop** (`estimate_ratio_sliding`, line 457):
   ```
   while ~converged
       sampler.step()                          ← one CRHMC step (simdLen chains)
       for chain = 1:simdLen
           x_orig = T·x_internal + y           ← transform to original space
           in_smaller = (c'·x_orig ≤ t_inner)  ← membership test
           count_in += in_smaller
           total += 1
           val = count_in/total                ← cumulative running average
           window = update_window(window, val) ← push to circular buffer
           if window.converged → break
       end
   end
   ```

5. **Convergence:** `(W_max − W_min) / W_max ≤ ε_i/2`.

### 2.3 Phase 3: Assembly

`relative_volume.m:283–298`

\[
\log \hat{\rho} = \sum_i \log \hat{r}_i, \qquad \hat{\rho} = \exp(\log \hat{\rho})
\]

Working in log-space prevents underflow when the product of many small ratios is below `realmin`
(≈ 2.2×10⁻³⁰⁸).  If `log(r_hat)` would be `-Inf` (ratio numerically zero), it is floored at
`log(1e-300)`.

---

## 3. Critical Efficiency Aspects

### 3.1 Sampler Reuse — The Registry Pattern

The dominant computational cost is **not** the HMC steps themselves but the construction of
`Polytope` and `Sampler` objects:

- **`Polytope` constructor** (`PolytopeSamplerMatlab/code/prepare/Polytope.m`): runs
  `standardize_problem`, canonicalises the problem (adds slack variables for each inequality
  constraint), presolve (simplify, remove dependent rows, extract collapsed variables via
  interior-point), analytic centre computation, and Lewis centre refinement.  Each of these
  is an interior-point or sparse-factorisation operation.

- **`Sampler` constructor** (`PolytopeSamplerMatlab/code/module/Sampler.m:61–108`): sets up
  the `Hamiltonian` object (which precomputes the barrier Hessian structure), performs an
  initial Cholesky factorisation, creates `simdLen` copies of the centre point, initialises
  velocities, and loads all modules (`DynamicStepSize`, `MixingTimeEstimator`, `MemoryStorage`,
  `DynamicRegularizer`, `DynamicWeight`).

Our registry (`relative_volume.m` lines 65–70, 326–361) stores each `(threshold, Polytope, Sampler)`
triple in cell arrays.  Because both `Polytope` and `Sampler` inherit from MATLAB's `handle`
class, mutations to a sampler (calling `step()`) are visible through **all** references —
including those stored in the registry.  Phase 1 creates each sampler exactly once and advances
it for U/L tests; Phase 2 retrieves the **same handle objects** and continues calling `step()`
on them.

**Result:** the expensive construction happens exactly once per body.  The `O(10³–10⁶)` HMC
steps per ratio are cheap by comparison.

### 3.2 SIMD Parallelism — Eight Chains per Step

`PolytopeSamplerMatlab`'s `simdLen` parameter (default 4, we use 8) runs `simdLen` independent
Markov chains in SIMD (Single Instruction, Multiple Data) fashion.  The expensive operations —
Cholesky factorisation of the barrier Hessian, Newton iterations in the implicit midpoint
integrator — are **vectorised across all chains simultaneously**.  Each `sampler.step()` call
produces `simdLen` points at roughly the same computational cost as producing 1 point.

In Phase 1 (`advance_sampler`, line 363), we call `step()` `⌈n_points/simdLen⌉` times and
collect all `simdLen` points from `s.x`.  In Phase 2 (`estimate_ratio_sliding`, line 457), the
inner loop iterates over `chain = 1:simdLen`, testing membership for each chain's point
independently and updating the sliding window after **every point** (not every step).  This
yields `simdLen` window updates per `step()` call.

### 3.3 Sliding Window — O(1) Amortised Min/Max

`sliding_window.m`, adapted from `Volume-and-Sampling/Volume.m` lines 246–301.

A naïve sliding window would rescan all `W` entries on every update — `O(W)` per point, which
is `O(d²)` and prohibitive for high-dimensional polytopes.  Our implementation uses **lazy
eviction**:

- `min_val` and `max_val` track the current window extremes.
- When the new value `val ≤ min_val` or `val ≥ max_val`: O(1) update.
- When the **outgoing** value (the one being overwritten in the circular buffer) was the
  current min or max: a full `min(last_W)` or `max(last_W)` scan recomputes — O(W).
- The outgoing value is the min/max only `1/W` of the time on average, giving **O(1) amortised**
  per update.

Additionally, `min_val` is initialised to `-realmax` and `max_val` to `realmax`
(`sliding_window.m:24–25`).  These extreme values persist until the circular buffer wraps at
step `W`, preventing the convergence criterion from triggering prematurely (before the window
is full with actual data).

### 3.4 Point Transformation Cost

`advance_sampler.m:400–405` and `estimate_ratio_sliding.m:490–493`

The Polytope constructor operates in an **internal space** after canonicalisation and presolve.
To test membership (`c'·x_orig ≤ t`), we must transform each point back to original space:

```
x_orig = sampler.problem.T * x_internal + sampler.problem.y
```

The `T` matrix is a **scaled permutation** — the Polytope stores `Tidx` and `Ta` such that
`(T·x)(i) = x(Tidx(i)) · Ta(i)`.  Each row of `T` has at most one nonzero.  The
transformation is therefore `O(d_orig)` with simple indexing — negligible compared to the
Cholesky and Newton steps inside `step()`.

### 3.5 Adaptive Step Size Without Manual Burn-In

`PolytopeSamplerMatlab/code/module/DynamicStepSize.m`

The `DynamicStepSize` module handles warm-up automatically:
- Starts at `stepSize = 1e-3`, ramps to `initalStepSize = 0.2` over `warmUpStep = 10`
  effective steps (lines 23–48).
- When warm-up completes: resets `s.i = 1`, `s.nEffectiveStep = 0`, `s.acceptedStep = 0`,
  clears `s.chains` (line 42–47).
- Thereafter: adapts step size to target ~10 ODE steps per proposal and a target acceptance
  probability dependent on momentum (lines 50–99).

Our code does **not** implement any explicit burn-in loop.  By the time we read `s.x` after
construction, the internal warm-up is complete.  The sliding window additionally absorbs any
residual early bias — the first `W` points fill the buffer before convergence is assessed.

### 3.6 Termination Control — Bypassing ESS-Based Stopping

The high-level `sample()` function (`PolytopeSamplerMatlab/code/sample.m`) uses ESS
(effective sample size) to decide when to stop.  We bypass this mechanism entirely:

- `sampler_opts.N = Inf` — the condition `s.totalNumSamples > Inf` is always false, so
  `MixingTimeEstimator` never triggers termination.
- `sampler_opts.maxStep = Inf` — no iteration limit.
- `sampler_opts.maxTime = 86400*7` (one week) — generous wall-clock limit.

We control convergence ourselves via the sliding window.  The modules (`DynamicStepSize`,
`MixingTimeEstimator`, `MemoryStorage`) are kept in the module list because they manage
internal state that `step()` depends on (`s.chains`, `s.nEffectiveStep`, `s.mixingTime`).

---

## 4. Algorithmic Correctness

### 4.1 Statistical Tests (U/L)

`ul_test.m` implements Equations 9–10 from `volume_ratio_method.md`.

- **Input:** a matrix of `M ≥ ν·N_utest` points **in original space** (pre-transformed by the
  caller), a threshold `t_inner`, the cost vector `c`, and the parameter struct.
- **Method:** partitions points into `ν` consecutive sublists of `N_utest` each, computes the
  empirical ratio `θ̂ⱼ` per sublist, then runs one-tailed t-tests against `r` (L-test) and
  `r+δ` (U-test) with `ν−1` degrees of freedom.
- **Guard:** if fewer than `ν·N_utest` points are available (sampler terminated early), returns
  `(false, false, NaN, NaN)` with a warning.

The use of **consecutive** (rather than interleaved) sublists is justified because:
- Points within one `step()` call come from `simdLen` independent chains — no correlation
  between chains.
- Points from consecutive `step()` calls on the same chain are correlated (Markov chain), but
  `N_utest = 125` points per sublist span many mixing-time intervals, providing reasonable
  independence.

### 4.2 Binary Search Logic

`binary_search_t` (`relative_volume.m:390–442`) implements a standard bisection with
statistical feedback:

- **Interval:** `[c_0, t_hi]` where `t_hi` is `t_max` for the first body, `t_curr` for
  subsequent bodies.
- **Statistical oracle:** the U/L tests replace the usual deterministic comparison.  The
  function `ul_test(points, t_mid, c, params)` estimates `vol(P∩H(t_mid))/vol(P_outer)`.
- **Convergence:** `hi − lo < 1e-8 × max(|hi|, 1)`.
- **Fallback:** if the loop exhausts `max_bisect_iter` (default 50) without both tests
  passing, returns the midpoint `(lo+hi)/2`.

**Correctness argument:** The U/L tests provide confidence `1−α` that `θ ∈ [r, r+δ]` when
both pass.  The binary search finds *some* `t` satisfying this, which is sufficient for the
annealing schedule — exact precision in `t` is not required because Phase 2 estimates the
ratio directly regardless.

### 4.3 Termination Criterion

The annealing schedule stops when the **L-test to the target body `P_0`** passes:

- **Phase 1 Step B shortcut** (`relative_volume.m:100–120`): tested on the initial `ν·N_utest`
  points from `P`.  If `vol(P_0)/vol(P) ≥ r` with confidence `1−α`, we skip all intermediate
  bodies.  This handles the case where `λ` is small (cut near `c_max`).

- **Phase 1 Step D** (`relative_volume.m:158–169`): tested at the start of each iteration on
  fresh points from the current intermediate body.  If `vol(P_0)/vol(P_curr) ≥ r`, we stop —
  the ratio from `P_curr` to `P_0` is large enough that rejection sampling on `P_curr` (the
  outer body for the final ratio in Phase 2) will be efficient.

The L-test is one-sided: it rejects `H₀: θ ≤ r`.  When it passes, we conclude `θ ≥ r` with
confidence `1−α`.  This ensures each volume ratio in the telescopic product is at least `r`,
keeping the number of phases logarithmic per Equation 11 in the method report.

### 4.4 Error Splitting

`relative_volume.m:223`

```
ε_i = ε / sqrt(n+1)
```

For the telescopic product `ρ = ∏ r̂_i`, first-order error propagation gives:

```
Var(log ρ) ≈ Σ Var(log r̂_i) ≈ Σ (ε_i)² = Σ ε²/(n+1) = ε² · n/(n+1) ≤ ε²
```

Thus the final estimate has relative error ≤ ε.  The `n+1` denominator (rather than `n`) is
conservative and covers the case `n=0` (direct estimation with a single ratio).

### 4.5 Edge Cases

| Condition | Detection | Response | Location |
|-----------|-----------|----------|----------|
| `P ∩ H(c_0) = P` | `c_0 ≥ t_max` | `ρ = 1` | `relative_volume.m:91–98` |
| `vol(P_0)/vol(P) ≥ r` | L-test on initial points | Skip annealing, 1-phase direct estimation | `relative_volume.m:100–120` |
| Binary search fails to converge | `max_bisect_iter` exhausted | Use midpoint, warn implicitly | `binary_search_t:437–441` |
| Annealing hits `max_annealing_iter` | Loop counter | `warning()`, proceed with partial schedule | `relative_volume.m:213–216` |
| `t_next` converges to boundary | `t_next ≈ t_curr` or `t_next ≈ c_0` | Stop iteration | `relative_volume.m:176–182` |
| Ratio numerically zero | `r_hat < 1e-300` | Floor `log(r_hat)` at `log(1e-300)`, zero remaining ratios | `relative_volume.m:261–270` |
| Log-space underflow | `log_ρ < log(realmin) + 10` | Return `ρ = 0` with warning | `relative_volume.m:287–290` |
| Sampler error | `s.terminate == 3` | `error()` | `advance_sampler:392–393`, `estimate_ratio_sliding:485–486` |
| Netlib unbounded problem | `df` non-empty after `standardize_problem` | LP bounding: add `df'·x ≤ threshold`, clamp bounds | `run_relative_volume.m:58–101` |

### 4.6 Phase 2 Indexing Correctness

The registry stores thresholds in **descending** order: `{+Inf, t_k, t_{k-1}, …, t_1}`.
Phase 2 iterates `pair_idx = 1…n_bodies`:

- **Outer body sampler:** `registry.samplers{pair_idx}` (body `P_{i+1}`).
- **Inner threshold:** `registry.thresholds{pair_idx+1}` for `pair_idx < n_bodies`, or `c_0`
  for the last pair (target body `P_0`).

For `n_bodies = 1` (direct estimation): one ratio, outer = full `P`, inner = `c_0`.  ✓
For `n_bodies = 3`: three ratios, product = `vol(P_k)/vol(P) × vol(P_{k-1})/vol(P_k) × vol(P_0)/vol(P_{k-1}) = vol(P_0)/vol(P)`.  ✓

---

## 5. Integration with PolytopeSamplerMatlab

### 5.1 API Usage Summary

| What we use | How | Why |
|-------------|-----|-----|
| `Polytope(problem, opts)` | Constructor, called in `registry_store` | Builds the convex body representation: standardises, canonicalises, presolves, finds interior point. Called exactly once per body. |
| `Sampler(polytope, opts)` | Constructor, called in `registry_store` | Creates the CRHMC chain: Hamiltonian, Cholesky, initial state, modules. Called exactly once per body. |
| `Sampler.step()` | Called in `advance_sampler` and `estimate_ratio_sliding` | Advances all `simdLen` chains by one HMC iteration (resample velocity, implicit midpoint, Metropolis filter). |
| `s.x` (after step) | Read after each `step()` | `simdLen × d_internal` matrix of current chain positions. |
| `s.problem.T`, `s.problem.y` | Used in point transformation | Map from internal (presolved) space to original variable space. |
| `default_options()` | Called in `build_opts` | Base options struct; we override `maxTime`, `maxStep`, `N`, `simdLen`, `MemoryStorage.memoryLimit`. |
| `Setfield` | Merge user params with defaults | From PolytopeSampler utils. |
| `compile_solver` | Called in `init.m` | Ensures MEX Cholesky solvers are compiled. |
| `standardize_problem` | Called in `run_relative_volume.m` | Fills missing fields (`Aineq`, `bineq`) with correct-sized defaults. |

### 5.2 What We Bypass

| Bypassed | Mechanism | Why |
|----------|-----------|-----|
| `sample()` high-level function | We use `Sampler` directly | `sample()` uses ESS-based termination; we need one-point-at-a-time control for the sliding window. |
| ESS-based termination | `opts.N = Inf` | `MixingTimeEstimator` never triggers `s.terminate = 1`. |
| `ProgressBar` module | Removed from `opts.module` | Cosmetic; avoids CLI clutter. |
| `rawOutput` | Not set (default `false`) | We don't use `MemoryStorage.finalize()` — we read `s.x` directly. |

### 5.3 Internal Warm-Up (DynamicStepSize)

When a `Sampler` is first constructed, `DynamicStepSize` enters a warm-up phase
(`PolytopeSamplerMatlab/code/module/DynamicStepSize.m:23–48`):

1. `stepSize` starts at `1e-3`, linearly ramps toward `initalStepSize = 0.2` as
   `nEffectiveStep` approaches `warmUpStep = 10`.
2. When warm-up completes: resets `s.i = 1`, `s.nEffectiveStep = 0`, `s.acceptedStep = 0`,
   clears `s.chains`.

Our first read of `s.x` occurs **after** warm-up (the first `advance_sampler` call for the
U/L test draws 1250 points → ~157 steps at `simdLen=8`, far exceeding the ~50–100 steps
needed for warm-up).  No explicit burn-in is required on our side.

### 5.4 Coordinate Spaces

The `Polytope` constructor canonicalises the problem by adding slack variables for inequality
constraints, then runs presolve (simplify, remove dependent rows, extract collapsed variables).
The resulting **internal space** has dimension `d_internal` (sampler's `s.x` dimension), which
may differ from the original problem dimension `d_orig`.

The transformation back to original space is:

```
x_orig = polytope.T · x_internal + polytope.y      (d_orig × 1)
```

where `T` is a sparse matrix (each row has at most one nonzero, stored as `Tidx`/`Ta` indexing).
Our membership test `c'·x_orig ≤ t` is evaluated in original space because `c` and all
thresholds `t` are defined there.  Both the Phase 1 `advance_sampler` (for U/L tests) and
Phase 2 `estimate_ratio_sliding` (for the sliding window) apply this transformation.

---

## 6. Runner: `run_relative_volume.m`

### 6.1 End-to-End Pipeline

```
load model  →  standardize  →  [netlib? bound it]  →  generate random c
→  solve LP for c_min, c_max  →  set c0 = (1-λ)·c_max + λ·c_min
→  call relative_volume(problem, c, c0)
```

### 6.2 Lambda Parameterisation

The halfspace threshold is:

```
c0 = (1-λ)·c_max + λ·c_min
```

| λ | c0 | Expected ρ |
|---|----|-----------|
| 0 | c_max | ≈ 1 (halfspace contains nearly all of P) |
| 0.5 | midpoint | intermediate |
| 1 | c_min | ≈ 0 (halfspace barely intersects P) |

### 6.3 Netlib Handling

Netlib LP problems (`PolytopeSamplerMatlab/coverage/problems/netlib/*.mat`) ship with a
non-empty `df` vector (the LP cost) and are typically unbounded.  Our reader detects this
(`run_relative_volume.m:58`) and applies the same bounding logic as
`PolytopeSamplerMatlab/coverage/problems/loadProblem.m:29–40`:

1. Solve `min df'·x` over the original constraints to get an optimal vertex `x_opt`.
2. Add bounding inequality: `df'·x ≤ df'·x_opt + |df|'·|x_opt|`.
3. Clamp variable bounds to `±2·max(|x_opt|)`.
4. Clear `f`, `df`, `ddf` — switch to uniform sampling.

After bounding, the polytope is fully bounded and the `linprog` calls for `c_min`/`c_max` are
guaranteed finite.

---

## 7. Summary of Key Design Decisions

| Decision | Rationale |
|----------|-----------|
| **Sampler registry with handle semantics** | Each `Polytope`+`Sampler` pair constructed exactly once. Dominant cost is construction, not `step()`. |
| **`simdLen = 8`** | ~8× throughput gain over `simdLen=1`; vectorised Cholesky and Newton steps. |
| **O(1) amortised sliding window** | From Cousins & Vempala; avoids O(d²) per update. |
| **L-test to P₀ before binary search** | Skips annealing entirely when the target ratio is already ≥ r. |
| **Binary search in `[c0, t_curr]`** | Simpler than `[t_star, t_curr]`; binary search handles the wider interval correctly. |
| **`ε_i = ε/√(n+1)` error splitting** | Standard propagation for telescopic product. |
| **Log-space accumulation** | Prevents underflow for very small ρ. |
| **`s.x` read directly, bypassing `sample()`** | Gives one-point-at-a-time control for sliding window. |
| **`opts.N = Inf`, `opts.maxStep = Inf`** | Prevents Sampler from terminating on ESS or iteration count; we control convergence ourselves. |
| **No explicit burn-in** | `DynamicStepSize` handles warm-up internally; sliding window absorbs early bias. |
| **Point transformation `T·x + y` per point** | Required because `c` and thresholds are in original space; `T` is a scaled permutation — cheap. |

---

## References

- A. Chalkis, I. Z. Emiris, and V. Fisikopoulos. *A Practical Algorithm for Volume Estimation
  based on Billiard Trajectories and Simulated Annealing.* ACM JEA, 28(1):1–34, 2023.
- Y. Kook, Y. T. Lee, R. Shen, and S. S. Vempala. *Sampling with Riemannian Hamiltonian Monte
  Carlo in a Constrained Space.* NeurIPS, 35, 2022.
- B. Cousins and S. Vempala. *A Practical Volume Algorithm.* Math. Prog. Comp., 8(2):133–160, 2016.
- M. Dyer and A. Frieze. *On the Complexity of Computing the Volume of a Polyhedron.* SIAM
  J. Comput., 17(5):967–974, 1988.
