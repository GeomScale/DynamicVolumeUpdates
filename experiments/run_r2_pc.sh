#!/bin/sh
# Review 2 queue on the benchmark PC (2026-11-30): hybrid (released v3 configuration) versus plain splitting tuned on
# separate pilot seeds, end to end, same billiard sampler and rounding. Phase r2a = hybrid seeds 1-20 and the splitting
# tuning grid (seeds 101-105); phase r2b = splitting evaluation on seeds 1-20 with the configuration chosen per case
# (jobs/pc/r2b_split_eval.txt, written after r2a by analysis/r2_select.py). One job per P-core; resumable.
#   setsid nohup sh run_r2_pc.sh > ../results/pc_r2/queue.log 2>&1 < /dev/null &
#   R2=r2b setsid nohup sh run_r2_pc.sh >> ../results/pc_r2/queue.log 2>&1 < /dev/null &
cd "$(dirname "$0")" || exit 1
OUT=${OUT:-../results/pc_r2}
CORES=${CORES:-0,2,4,6,8,10,12,14}
RELVOL_BIN=$(cd .. && pwd)/build_v3/relvol
export RELVOL_BIN
[ -x "$RELVOL_BIN" ] || { echo "missing $RELVOL_BIN"; exit 1; }
mkdir -p "$OUT"
sh thermal_log.sh >> "$OUT/thermal.log" &
TPID=$!
trap 'kill $TPID 2>/dev/null' EXIT INT TERM
echo "$(date -Iseconds) r2 queue start, cores $CORES, bin $RELVOL_BIN"
CORES=$CORES OUT=$OUT sh run_paper.sh ${R2:-r2a}
echo "$(date -Iseconds) r2 queue done"
