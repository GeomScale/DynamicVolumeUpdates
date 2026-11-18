#!/bin/sh
# s14 = B (2026-11-18): d = 1000 crossover. Two-volume jobs on cores 2,4 (48 h cap), ours on 6,12,14 (24 h cap).
cd "$(dirname "$0")" || exit 1
R=../results/scale
for f in cases_xrho1000/cube_diag_d1000_r1e-20.txt cases_xrho1000/cube_diag_d1000_r1e-30.txt; do
  [ -s $f ] || { echo "missing $f"; exit 1; }
done
RELVOL_BIN=../build_abwfix_b15/relvol python3 run_jobs.py $R/s14_2vol.csv jobs/pc/s14_d1000_cross_2vol.txt --cores 2,4 \
  --timeout 172800 --stderr $R/s14_2vol_err &
python3 run_jobs.py $R/s14_ours.csv jobs/pc/s14_d1000_cross.txt --cores 6,12,14 --timeout 86400 --stderr $R/s14_ours_err
wait
echo "$(date) s14 done"
