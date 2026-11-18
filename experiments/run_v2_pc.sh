#!/bin/sh
# The v2 queue on the benchmark PC (2026-11-12): every experiment of the paper that the code change touches, rerun
# with the current code (order-statistic pilot threshold) and hybrid target=pilot, one job per P-core.
# v2b_split/v2b_xrho (split factor (ns+1)/(N+1)) were added at the front on 2026-11-12 20:50; the hybrid code path is
# the same in v2 and v2b, so the v2 hybrid results stand.
# Resumable: rerun this script after an interruption; finished jobs are skipped. Clocks and temperature are logged
# every minute to $OUT/thermal.log.
#   setsid nohup sh run_v2_pc.sh > ../results/pc_v2/queue.log 2>&1 &
cd "$(dirname "$0")" || exit 1
OUT=${OUT:-../results/pc_v2}
CORES=${CORES:-0,2,4,6,8,10,12,14}
mkdir -p "$OUT"
sh thermal_log.sh >> "$OUT/thermal.log" &
TPID=$!
trap 'kill $TPID 2>/dev/null' EXIT INT TERM
echo "$(date -Iseconds) v2 queue start, cores $CORES"
CORES=$CORES OUT=$OUT sh run_paper.sh v2b_split v2b_xrho v2_calib v2_split v2_xrho v2_d500 v2_ecoli v2_p0sweep v2_fixedgeom v2_d1000 \
  v2_vertex1000
echo "$(date -Iseconds) v2 queue done"
