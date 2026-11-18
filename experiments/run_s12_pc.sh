#!/bin/sh
# s12 (2026-11-17): build ../build_abwfix_b15 on one free P-core (single make job), then the B15 diagnostic on cores 6,14.
cd "$(dirname "$0")" || exit 1
R=../results/scale
if [ ! -x ../build_abwfix_b15/relvol ]; then
  taskset -c 6 cmake -S ../relvol -B ../build_abwfix_b15 -DRELVOL_OVERRIDE="$(cd ../relvol/overrides/abw_b15_fix && pwd)" > /dev/null &&
    taskset -c 6 make -C ../build_abwfix_b15 -j1 relvol > ../build_abwfix_b15.log 2>&1 || { echo "build failed"; exit 1; }
fi
grep -q "std::max(\*sum_nom_data, NT(0))" ../relvol/overrides/abw_b15_fix/convex_bodies/hpolytope.h || { echo "no B15 fix"; exit 1; }
grep -q "hit_ball ? -1" ../relvol/overrides/abw_b15_fix/convex_bodies/ballintersectconvex.h || { echo "no B13 fix"; exit 1; }
echo "$(date) build done; s12"
RELVOL_BIN=../build_abwfix_b15/relvol python3 run_jobs.py $R/s12_b15_diag.csv jobs/pc/s12_b15_diag.txt --cores 6,14 \
  --timeout 86400 --stderr $R/s12_err
echo "$(date) s12 done"
