# DynamicVolumeUpdates

Code, test-case generators, raw results and scripts for the paper *How Much Does a Halfspace Cut Off? Estimating
Relative Volumes of Polytopes* (A. Chalkis, V. Fisikopoulos, I. Janković, E. Tsigaridas).

Given a polytope `P` and a halfspace `H`, `relvol` estimates `rho = vol(P ∩ H) / vol(P)` without computing either
volume: a schedule pass of multilevel splitting fixes a sequence of parallel cuts, and an estimation pass measures
each ratio with Markov chains that stop on the effective sample size of the cut indicator. Samplers: billiard walk
(default) or volesti's CRHMC on the sparse form of metabolic models.

## Quick start

```sh
git submodule update --init volesti
cmake -S relvol -B build && cmake --build build -j2      # C++17, CMake >= 3.14
build/relvol data/example_cube10.txt hybrid eps=0.1 seed=1
```

The example is the cube `[-1,1]^10` cut at `rho = 1e-6`; the seventh field of the output is `log(rho_hat)`, the last
the exact `log(rho)`. Methods, options and the input format: [`relvol/README.md`](relvol/README.md).

## Layout

| path | contents |
|---|---|
| `relvol/` | C++ implementation; `overrides/` holds patched volesti headers used by some experiments (`-DRELVOL_OVERRIDE`) |
| `experiments/` | case generators, job lists, runner (`run_paper.sh`), analysis → [README](experiments/README.md) |
| `results/` | raw CSV output of the runs reported in the paper → [README](results/README.md) |
| `data/` | example case and the e_coli_core model |
| `src/`, `misc/` | earlier MATLAB implementation and notes |
| `volesti/`, `PolytopeSamplerMatlab/` | submodules |

## License

Copyright (C) 2026 Apostolos Chalkis, Vissarion Fisikopoulos, Iva Janković, Elias Tsigaridas.

GNU Lesser General Public License v3.0, the same as volesti: see [LICENSE](LICENSE) (LGPL-3.0) and
[COPYING](COPYING) (the GPL-3.0 it extends).
