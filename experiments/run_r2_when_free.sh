#!/bin/sh
# Review 2: wait until the benchmark PC's P-cores are free of another batch (python3 run_batch.py), then run phase
# r2a, choose the splitting configuration per case (analysis/r2_select.py, rule fixed in advance), then phase r2b.
#   setsid nohup sh run_r2_when_free.sh > ../results/pc_r2/waiter.log 2>&1 < /dev/null &
cd "$(dirname "$0")" || exit 1
mkdir -p ../results/pc_r2
while pgrep -f "python3 run_batch.py" > /dev/null; do sleep 120; done
echo "$(date -Iseconds) P-cores free"
R2=r2a sh run_r2_pc.sh >> ../results/pc_r2/queue.log 2>&1
python3 analysis/r2_select.py ../results/pc_r2 || { echo "selection failed"; exit 1; }
R2=r2b sh run_r2_pc.sh >> ../results/pc_r2/queue.log 2>&1
echo "$(date -Iseconds) review-2 runs done"
