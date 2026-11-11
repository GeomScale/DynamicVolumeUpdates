#!/bin/sh
# Run MATLAB repo jobs one MATLAB process per job, with a per-job timeout, pinned to one core.
# Usage: run_repo_grid.sh JOBFILE OUTCSV CORE [TIMEOUT_S]. Skips jobs already in OUTCSV.done.
# A timeout is recorded in OUTCSV as log_rho = NaN with failures = 2.
jobs=$1; out=$2; core=$3; to=${4:-1800}
# Run from experiments/ (case paths in JOBFILE are relative to it). MATLAB binary: $MATLAB (default: matlab on PATH).
M=${MATLAB:-matlab}
R=$(cd "$(dirname "$0")/../.." && pwd)
tmp=$(mktemp -d)
touch "$out.done"
while IFS= read -r j; do
  [ -z "$j" ] && continue
  grep -qxF "$j" "$out.done" && continue
  echo "$j" > "$tmp/job.txt"
  t0=$(date +%s)
  timeout "$to" taskset -c "$core" "$M" -singleCompThread -batch \
    "addpath('$R/experiments/matlab'); run_repo_jobs('$tmp/job.txt','$out','$R')" >> "$out.log" 2>&1
  rc=$?
  if [ $rc -eq 124 ]; then
    set -- $j
    nm=$(basename "$1"); d=$(sed -n 2p "$1" | awk '{print $1}'); m=$(sed -n 2p "$1" | awk '{print $2}')
    ex=$(grep -v '^#' "$1" | tr -s ' \n' '\n\n' | tail -1)
    echo "$nm,repo_matlab,eps=$2,$3,$d,$m,NaN,0,$(( $(date +%s) - t0 )),0,0,0,2,$ex" >> "$out"
    echo "TIMEOUT $to s: $j" >> "$out.log"
  fi
  echo "$j" >> "$out.done"
done < "$jobs"
rm -rf "$tmp"
