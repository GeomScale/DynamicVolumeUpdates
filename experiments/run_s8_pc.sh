#!/bin/sh
# s8 on the benchmark PC (2026-11-16): rho asymptotics and the iAT^k scaling family (jobs/pc/s8_*.txt).
# Waits for the s6_scale, s7 and s10 run_jobs processes to exit (process state, not log lines), builds the B13-fixed
# variant ../build_abwfix (volesti headers overridden by ../relvol/overrides/abw_fix) while no timed job runs, then
# runs three batches one after another on P-cores 2,4,6,10,12,14 (0: the 48 h s6_long run; 8: s9).
# Launch from experiments/: ssh -n -f PC 'cd ~/relvol_paper/experiments && setsid nohup sh run_s8_pc.sh
#   > ../results/scale/s8.out 2>&1 < /dev/null &'
cd "$(dirname "$0")" || exit 1
R=../results/scale
CORES=2,4,6,10,12,14   # core 8: s9 deep-cut diagnostic
while pgrep -f "run_jobs.py $R/s6_scale.csv" > /dev/null || pgrep -f "run_jobs.py $R/s7_fair2vol.csv" > /dev/null ||
    pgrep -f "run_jobs.py $R/s10_iat_arbiter.csv" > /dev/null; do
  sleep 300
done
echo "$(date) s6_scale and s7 done; building ../build_abwfix"
if [ ! -x ../build_abwfix/relvol ]; then
  cmake -S ../relvol -B ../build_abwfix -DRELVOL_OVERRIDE="$(cd ../relvol/overrides/abw_fix && pwd)" > /dev/null &&
    make -C ../build_abwfix -j4 relvol > ../build_abwfix.log 2>&1 || { echo "abwfix build failed"; exit 1; }
fi
grep -q "hit_ball ? -1" ../relvol/overrides/abw_fix/convex_bodies/ballintersectconvex.h || { echo "no B13 fix"; exit 1; }
echo "$(date) abwfix batch"
RELVOL_BIN=../build_abwfix/relvol python3 run_jobs.py $R/s8_2vol_abwfix.csv jobs/pc/s8_2vol_abwfix.txt --cores $CORES \
  --timeout 86400 --stderr $R/s8_2vol_abwfix_err
echo "$(date) ours batch"
python3 run_jobs.py $R/s8_ours.csv jobs/pc/s8_ours.txt --cores $CORES --timeout 86400 --stderr $R/s8_ours_err
echo "$(date) bw batch"
python3 run_jobs.py $R/s8_2vol_bw.csv jobs/pc/s8_2vol_bw.txt --cores $CORES --timeout 86400 --stderr $R/s8_2vol_bw_err
echo "$(date) s8 done"
