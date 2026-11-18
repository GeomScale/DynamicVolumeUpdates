#!/bin/sh
# s13 = A2 (2026-11-17): build ../build_abwfix_esc on core 10 (single make job; free until s13 itself; s12 holds 6,14 and
# s8_ours 2,4,12), then wait for s12's d1000 seed-1 row. Launch A2 only if it is bit-identical to
# s11's (-14.55253258, the condition agreed with vissarion) and the s8_ours d200 jobs on cores 10,12 have finished.
cd "$(dirname "$0")" || exit 1
R=../results/scale
if [ ! -x ../build_abwfix_esc/relvol ]; then
  taskset -c 10 cmake -S ../relvol -B ../build_abwfix_esc -DRELVOL_OVERRIDE="$(cd ../relvol/overrides/abw_esc && pwd)" > /dev/null &&
    taskset -c 10 make -C ../build_abwfix_esc -j1 relvol > ../build_abwfix_esc.log 2>&1 || { echo "build failed"; exit 1; }
fi
echo "$(date) build done; waiting for s12 d1000"
while ! grep -q "^cube_diag_d1000_r1e-06.txt,.*,1,1000,2000," $R/s12_b15_diag.csv 2>/dev/null; do
  pgrep -f "run_jobs.py $R/s12_b15_diag.csv" > /dev/null || { echo "$(date) s12 ended without a d1000 row: A2 not started"; exit 1; }
  sleep 300
done
new=$(grep "^cube_diag_d1000_r1e-06.txt,.*,1,1000,2000," $R/s12_b15_diag.csv | cut -d, -f7)
old=$(grep "^cube_diag_d1000_r1e-06.txt,.*,1,1000,2000," $R/s11_abw_scale.csv | cut -d, -f7)
echo "$(date) d1000 seed 1: s12 $new, s11 $old"
[ "$new" = "$old" ] || { echo "not identical: A2 not started (ask vissarion)"; exit 0; }
while pgrep -f "relvol cases_xrho/cube_diag_d200" > /dev/null; do sleep 300; done
echo "$(date) identical; s13 on cores 10,12"
RELVOL_BIN=../build_abwfix_esc/relvol python3 run_jobs.py $R/s13_abw_esc.csv jobs/pc/s13_abw_esc.txt --cores 10,12 \
  --timeout 86400 --stderr $R/s13_err
echo "$(date) s13 done"
