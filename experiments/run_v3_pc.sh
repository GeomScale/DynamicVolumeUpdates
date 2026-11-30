#!/bin/sh
# The v3 queue on the benchmark PC (2026-11-29): the v2 hybrid jobs rerun with the v3 code (pilot stop test at >= ns+1
# points below c0; pooled ESS m^2/sum(1/ESS_j); target=pilot default), same cases and seeds as v2, one job per P-core.
# Binary: ../build_v3/relvol (build/ keeps the v2 binary). Longest jobs first (jobs/pc/v3_all.txt).
# Resumable: rerun this script after an interruption; finished jobs are skipped. Clocks and temperature are logged
# every minute to $OUT/thermal.log.
#   setsid nohup sh run_v3_pc.sh > ../results/pc_v3/queue.log 2>&1 < /dev/null &
cd "$(dirname "$0")" || exit 1
OUT=${OUT:-../results/pc_v3}
CORES=${CORES:-0,2,4,6,8,10,12,14}
RELVOL_BIN=$(cd .. && pwd)/build_v3/relvol
export RELVOL_BIN
[ -x "$RELVOL_BIN" ] || { echo "missing $RELVOL_BIN"; exit 1; }
mkdir -p "$OUT"
sh thermal_log.sh >> "$OUT/thermal.log" &
TPID=$!
trap 'kill $TPID 2>/dev/null' EXIT INT TERM
echo "$(date -Iseconds) v3 queue start, cores $CORES, bin $RELVOL_BIN"
CORES=$CORES OUT=$OUT sh run_paper.sh v3_all
echo "$(date -Iseconds) v3 queue done"
