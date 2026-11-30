#!/bin/sh
# Review checks D3a, D4, D3b on the laptop (2026-11-29), fast cores 0,2,4,6, binary ../build_lv3/relvol (v3 + D3
# options). Resumable: rerun after an interruption.
#   setsid nohup sh run_d3d4_laptop.sh > ../results/laptop_d3d4/queue.log 2>&1 < /dev/null &
cd "$(dirname "$0")" || exit 1
OUT=${OUT:-../results/laptop_d3d4}
CORES=${CORES:-0,2,4,6}
RELVOL_BIN=$(cd .. && pwd)/build_lv3/relvol
export RELVOL_BIN
[ -x "$RELVOL_BIN" ] || { echo "missing $RELVOL_BIN"; exit 1; }
mkdir -p "$OUT/tau"
sh thermal_log.sh >> "$OUT/thermal.log" &
TPID=$!
trap 'kill $TPID 2>/dev/null' EXIT INT TERM
echo "$(date -Iseconds) d3/d4 queue start, cores $CORES, bin $RELVOL_BIN"
CORES=$CORES OUT=$OUT sh run_paper.sh d3a_tau d4_growbox d3b_starts
echo "$(date -Iseconds) d3/d4 queue done"
