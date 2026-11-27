# Raw results

Every run reported in the paper, as written by `experiments/run_jobs.py` (or the MATLAB harness). The experiment index
is in `experiments/README.md`. These are raw outputs, not tables; `experiments/analysis/` turns them into tables.

| directory | machine | cores used | builds |
|---|---|---|---|
| `laptop/` | AMD Ryzen AI 7 PRO 350, Ubuntu, 2026-11-06 to 11-11 | 0, 2, 4, 6 (Zen 5; one job per core) | `relvol` from `relvol/` with volesti `af0e2aa3`, `-O3 -march=native`; MATLAB R2025b for `e12`, `e14_psm_check`, `e16` |
| `pc/` | Intel i7-13700, 62 GB, 2026-11-07 to 11-12 | P-cores 0, 2, …, 14 (one job per core; 3.6–3.7 GHz under load, `thermal.log`) | the same sources, built natively |

Files per experiment:

- `<name>.csv`: one line per finished run, in relvol's format:
  `case,method,params,seed,d,m,log_rho_hat,levels,time_s,steps,reflections,extra,failures,log_rho_exact`
  (see `relvol/README.md`).
- `<name>.csv.log`: runs that failed (exit code and the end of stderr) or timed out. They have no CSV line.

Other files:

- `laptop/summary_*.txt`: tables written by `analysis/report.py` and `analysis/summ_2x2.py`.
- `pc/summary_d500_d1000.txt`, `pc/summary_fixedgeom.txt`: the d = 500/1000 and fixed-geometry tables.
- `laptop/e14_*.txt`, `laptop/e15_*.txt`: logs of the single-command sampler checks.
- `laptop/e16_psm_ecoli_b27.csv`, `laptop/e14_psm_check.csv`: the PolytopeSamplerMatlab checks.
- `export_timing/`: the export pipeline (simplify_export, make_metabolic.py, make_blockdiag.py) timed end to end
  on the PC by `experiments/run_export_timing_pc.sh`, two repetitions per model (`summary.csv`: wall/CPU/peak RSS
  per stage), plus relvol's input-reading time (`read_*.txt`). iAT_PLT_636 and RECON1 reproduce the paper's inputs
  bit for bit. Recon2min does not: this export has 5534 rows against 5533, so every case file differs. The
  validator (`validate/recon2_pc_nolimit.val.log`) shows it is the same polytope plus one redundant row.
  simplify() is reproducible on one machine but not across machines.
- `laptop/e12_licence_lost.csv`: MATLAB jobs lost when the licence server dropped. They were rerun; this file is
  kept for the record.

Code version: every run here used the pilot threshold at the midpoint between the n_s-th and (n_s+1)-th smallest
values of c·x. Since 2026-11-12 `relvol` uses the (n_s+1)-th value itself (exact restarts by order statistics). The
two differ by one order-statistic gap; a 120-run check with the new threshold reproduced the calibration. To
reproduce these files bit for bit, revert that change in `relvol.cpp` (the splitting and pilot thresholds, commented "until 2026-11-12", and the CRHMC pilot threshold next to them).

Timings: tables with times use `pc/`; the laptop was ~30% slower for the hybrid and had light desktop load. Not
complete in this snapshot: `laptop/n6_ecoli_all.csv` (partial, still running) and `n1b_vertex1000` (the hybrid on the
d = 1000 vertex cut, stopped before any seed finished; no file yet).
