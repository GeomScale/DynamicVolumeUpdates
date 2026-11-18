#!/bin/sh
# After the v2 queue on the benchmark PC (2026-11-13): reruns of the v2 timings that went bad, then the metabolic-model
# experiments, staged.
#
# What went bad: the first metabolic waiter (run_metabolic_pc.sh, removed) matched a stale "v2 queue done" line in
# queue.log, found all P-cores busy and fell back to run_paper.sh's default cores 0,2,4,6. From 2026-11-12 22:25 to
# 2026-11-13 08:37, m1 ran two jobs per core on 0,2,4,6 next to the v2 queue, and from 21:15 to 08:35 E-core
# preprocessing lowered the P-core clocks (3.6-3.7 -> 3.0-3.3 GHz, thermal.log). Estimates are unaffected; wall times
# of jobs finished in that window are not usable:
#   v2_ecoli    the 870 jobs of the resumed run (the last 870 lines of v2_ecoli.csv.done) -> rerun as v2r_ecoli
#               (also re-decides its CRHMC timeouts);
#   v2_p0sweep  all 192 jobs -> rerun as v2r_p0sweep, which replaces it;
#   m1          moved to m1_metabolic_contended.* (estimates only) -> rerun staged below as m1_l1, m1_l2, m1_l3, m1_s23.
#
# Metabolic stages (filter_jobs.py): seed 1 at lambda = 0.1, then 0.001, then 1e-5, each without the reactions that
# timed out or failed at a larger lambda (their cut is nested in it, so it cannot finish either; vertex-type cuts give
# rho ~ lambda^d); then seeds 2 and 3 of every case that finished, except Recon2 (d = 2430, ~2 h per run: one seed);
# then the CRHMC cross-check m2 on the cases with log rho >= -30.
#
# It waits until the v2 queue (run_v2_pc.sh) runs its last batch, v2_vertex1000 (3 jobs on 3 P-cores, ~12 h), or has
# finished. Each batch then runs on the P-cores that no relvol process uses at its start: after that point the v2 queue
# starts no new job, so the sets cannot clash. Resumable: relaunch it; finished jobs are skipped.
#   setsid nohup sh run_after_v2_pc.sh >> ../results/pc_v2/after_queue.log 2>&1 < /dev/null &
cd "$(dirname "$0")" || exit 1
OUT=${OUT:-../results/pc_v2}
G=$OUT/jobs_after
mkdir -p "$G"
echo "$(date -Iseconds) waiting for v2_vertex1000 or the end of the v2 queue"
while pgrep -f "sh run_v2_pc.sh" > /dev/null && ! pgrep -f "run_jobs.py .*v2_vertex1000" > /dev/null; do sleep 300; done
sleep 120
sh thermal_log.sh >> "$OUT/thermal_after.log" &
TPID=$!
trap 'kill $TPID 2>/dev/null' EXIT INT TERM

freecores() {  # the P-cores no relvol process is pinned to; waits while there is none
  while :; do
    busy=""
    for p in $(pgrep -f "build/relvol"); do busy="$busy $(taskset -pc "$p" 2>/dev/null | sed 's/.*: //')"; done
    C=""
    for c in 0 2 4 6 8 10 12 14; do
      case " $busy " in *" $c "*) ;; *) C="$C${C:+,}$c" ;; esac
    done
    [ -n "$C" ] && { echo "$C"; return; }
    sleep 300
  done
}
run() {  # name jobfile timeout
  C=$(freecores)
  echo "$(date -Iseconds) $1: $(grep -c . "$2") jobs, cores $C"
  python3 run_jobs.py "$OUT/$1.csv" "$2" --cores "$C" --timeout "$3"
}

[ -s "$G/v2r_ecoli.txt" ] || tail -n 870 "$OUT/v2_ecoli.csv.done" > "$G/v2r_ecoli.txt"
run v2r_ecoli "$G/v2r_ecoli.txt" 3600
run v2r_p0sweep jobs/pc/v2_p0sweep.txt 10800

M=jobs/pc/m1_metabolic.txt
python3 filter_jobs.py $M --lam 0.1 --seed 1 > "$G/m1_l1.txt"
run m1_l1 "$G/m1_l1.txt" 14400
python3 filter_jobs.py $M --lam 0.001 --seed 1 --prev "$OUT/m1_l1.csv" > "$G/m1_l2.txt"
run m1_l2 "$G/m1_l2.txt" 14400
python3 filter_jobs.py $M --lam 1e-05 --seed 1 --prev "$OUT/m1_l1.csv" "$OUT/m1_l2.csv" > "$G/m1_l3.txt"
run m1_l3 "$G/m1_l3.txt" 14400
P="$OUT/m1_l1.csv $OUT/m1_l2.csv $OUT/m1_l3.csv"
python3 filter_jobs.py $M --seed 2,3 --drop Recon2 --need-seed1 --prev $P > "$G/m1_s23.txt"
run m1_s23 "$G/m1_s23.txt" 14400
python3 filter_jobs.py jobs/pc/m2_metabolic_crhmc.txt --min-logrho -30 --prev $P > "$G/m2.txt"
run m2_crhmc "$G/m2.txt" 14400
echo "$(date -Iseconds) after-v2 queue done"
