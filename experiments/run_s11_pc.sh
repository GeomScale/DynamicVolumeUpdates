#!/bin/sh
# s11 on the benchmark PC (2026-11-17): fixed-ABW two volumes at the largest sizes (jobs/pc/s11_abw_scale.txt).
# Replaces the tail of run_s8_pc.sh (whose plain-BW batch is superseded): waits for the s8_ours run_jobs process to exit
# (process state), then runs s11 on P-cores 2,4,6,8,10,12,14 (core 0: the 48 h s6_long run). 48 h cap per job.
# Launch from experiments/: ssh -n -f PC 'cd ~/relvol_paper/experiments && setsid nohup sh run_s11_pc.sh
#   > ../results/scale/s11.out 2>&1 < /dev/null &'
cd "$(dirname "$0")" || exit 1
R=../results/scale
while pgrep -f "run_jobs.py $R/s8_ours.csv" > /dev/null; do sleep 300; done
[ -x ../build_abwfix/relvol ] || { echo "no ../build_abwfix/relvol"; exit 1; }
echo "$(date) s11"
RELVOL_BIN=../build_abwfix/relvol python3 run_jobs.py $R/s11_abw_scale.csv jobs/pc/s11_abw_scale.txt \
  --cores 2,4,6,8,10,12,14 --timeout 172800 --stderr $R/s11_err
echo "$(date) s11 done"
