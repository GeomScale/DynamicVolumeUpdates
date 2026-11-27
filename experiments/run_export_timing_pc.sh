#!/bin/bash
# Export timing (paper, two-volume section): every step that turns a metabolic model (.sf) into the dense case files
# that relvol reads, timed end to end on the benchmark PC, plus relvol's own input reading (excluded from time_s).
#
# Stages per model (each under /usr/bin/time -v: wall, CPU, peak RSS):
#   1 simplify_export (volesti PR #520; build_tools_nolimit = HiGHS without the 200 s time limit, threads 1: the
#     configuration that produced Recon2min, register R14)
#   2 make_metabolic.py (centring + flux ranges of the picked reactions + case files; Chebyshev centre for iAT and
#     RECON1 as in cases_metabolic, the PR #520 interior point for Recon2min as in cases_recon2min)
#   3 make_blockdiag.py (iAT x2, x4; RECON1 x2)
#   4 relvol readtime=1 readonly=1 on the paper's case files (3 repetitions)
# Every output is compared with the files the paper's runs used (export .poly, y.poly, case files).
#
# Usage (benchmark PC, from ~/relvol_paper/experiments):
#   setsid nohup ./run_export_timing_pc.sh > ../results/export_timing/run.log 2>&1 < /dev/null &
set -u
cd "$(dirname "$0")"
EXP=$(pwd)
R=$(cd .. && pwd)
OUT=$R/results/export_timing
REPS=2
CAP=7200
mkdir -p "$OUT"
log() { echo "[$(date '+%F %T')] $*"; }

# ---- builds (cores 4,6) ----------------------------------------------------------------------------------------
NOLIM=$HOME/pr520_volesti_nolimit
if [ ! -d "$NOLIM" ]; then
  log "copy pr520_volesti -> $NOLIM"
  cp -a "$HOME/pr520_volesti" "$NOLIM"
fi
H=$NOLIM/include/preprocess/constrained_polytope/highs_polytope.hpp
sed -i 's|highs.setOptionValue("time_limit", 200);|highs.setOptionValue("threads", 1);   // export timing: no time limit (R14)|' "$H"
grep -q 'time_limit' "$H" && { log "ERROR: time_limit still set in $H"; exit 1; }
grep -n 'threads' "$H"
if [ ! -x "$R/build_tools_nolimit/simplify_export" ]; then
  log "build build_tools_nolimit"
  cmake -S "$R/relvol/tools" -B "$R/build_tools_nolimit" -DVOLESTI_PR520="$NOLIM" \
        -DFETCHCONTENT_SOURCE_DIR_HIGHS="$R/build_tools/_deps/highs-src" > "$R/build_tools_nolimit.log" 2>&1 &&
  taskset -c 4,6 cmake --build "$R/build_tools_nolimit" -j2 >> "$R/build_tools_nolimit.log" 2>&1 ||
    { log "ERROR: build_tools_nolimit failed (see build_tools_nolimit.log)"; exit 1; }
fi
if [ ! -x "$R/build_readtime/relvol" ]; then
  log "build build_readtime"
  cmake -S "$R/relvol" -B "$R/build_readtime" > "$R/build_readtime.log" 2>&1 &&
  taskset -c 4,6 cmake --build "$R/build_readtime" -j2 >> "$R/build_readtime.log" 2>&1 ||
    { log "ERROR: build_readtime failed (see build_readtime.log)"; exit 1; }
fi
log "builds done"

# ---- one model: export, cases, products, checks ----------------------------------------------------------------
# $1 model name (prefix), $2 source .sf, $3 core, $4 cheb|z0, $5 reference case dir, $6 json ('' for none)
run_model() {
  local M=$1 SF=$2 C=$3 CENTRE=$4 REF=$5 JSON=$6
  for rep in $(seq 1 $REPS); do
    local D=$OUT/$M/rep$rep
    rm -rf "$D"; mkdir -p "$D/export"
    cp "$SF" "$D/export/$M.sf"
    log "$M rep $rep: export"
    timeout $CAP taskset -c $C /usr/bin/time -v -o "$D/1_export.time" \
      "$R/build_tools_nolimit/simplify_export" "$D/export/$M.sf" "$D/export/$M" > "$D/1_export.out" 2>&1
    echo "rc=$?" >> "$D/1_export.out"
    [ "$CENTRE" = cheb ] && mv "$D/export/$M.z0.npy" "$D/export/$M.z0.npy.unused"
    log "$M rep $rep: cases"
    timeout $CAP taskset -c $C /usr/bin/time -v -o "$D/2_cases.time" \
      python3 generators/make_metabolic.py "$D/export/$M" "$D/cases" ${JSON:+--json "$JSON"} > "$D/2_cases.out" 2>&1
    echo "rc=$?" >> "$D/2_cases.out"
    case $M in
      iAT_PLT_636)
        log "$M rep $rep: products"
        timeout $CAP taskset -c $C /usr/bin/time -v -o "$D/3_products.time" \
          python3 generators/make_blockdiag.py "$D/cases/$M.y.poly" "$D/prod" --k 2,4 --cases \
          "$D/cases/${M}_BHMT_f0.001.txt" "$D/cases/${M}_BHMT_f1e-05.txt" "$D/cases/${M}_O2tm_f0.1.txt" \
          > "$D/3_products.out" 2>&1; echo "rc=$?" >> "$D/3_products.out" ;;
      RECON1)
        log "$M rep $rep: products"
        timeout $CAP taskset -c $C /usr/bin/time -v -o "$D/3_products.time" \
          python3 generators/make_blockdiag.py "$D/cases/$M.y.poly" "$D/prod" --k 2 --cases \
          "$D/cases/${M}_ARGt4_f0.001.txt" > "$D/3_products.out" 2>&1; echo "rc=$?" >> "$D/3_products.out" ;;
    esac
    # checks against the files the paper's runs read
    {
      echo "export .poly: $(md5sum < "$D/export/$M.poly" | cut -c1-32) new, $(md5sum < "$R/data/models/$M.poly" | cut -c1-32) data/models/$M.poly"
      local same=0 diff=0 miss=0 f
      for f in "$D"/cases/*.txt "$D"/cases/*.y.poly; do
        if [ ! -e "$REF/$(basename "$f")" ]; then miss=$((miss+1))
        elif cmp -s "$f" "$REF/$(basename "$f")"; then same=$((same+1))
        else diff=$((diff+1)); echo "DIFF $(basename "$f")"; fi
      done
      echo "cases vs $REF: identical $same, different $diff, not in reference $miss"
      if [ -d "$D/prod" ]; then
        same=0; diff=0
        for f in "$D"/prod/*.txt "$D"/prod/*.y.poly; do
          for refd in "$EXP/cases_iatk" "$EXP/cases_r1k"; do
            [ -e "$refd/$(basename "$f")" ] || continue
            if cmp -s "$f" "$refd/$(basename "$f")"; then same=$((same+1)); else diff=$((diff+1)); echo "DIFF $(basename "$f")"; fi
          done
        done
        echo "products vs cases_iatk/cases_r1k: identical $same, different $diff"
      fi
    } > "$D/4_check.txt" 2>&1
    log "$M rep $rep: $(tail -1 "$D/4_check.txt")"
  done
}

# ---- relvol input reading on the paper's case files ------------------------------------------------------------
read_times() {
  local C=$1; shift
  local f rep
  for f in "$@"; do
    for rep in 1 2 3; do
      echo "$(basename "$f") rep $rep: $(taskset -c $C "$R/build_readtime/relvol" "$f" hybrid readtime=1 readonly=1 2>&1)"
    done
  done
}

(
  run_model iAT_PLT_636 "$R/data/models/iAT_PLT_636.sf" 0 cheb "$EXP/cases_metabolic" "$R/data/models/iAT_PLT_636.json"
  read_times 0 cases_metabolic/iAT_PLT_636_BHMT_f0.001.txt cases_iatk/iAT_PLT_636_x2_BHMT_f0.001.txt \
    cases_iatk/iAT_PLT_636_x4_BHMT_f0.001.txt cases_big1000/cube_diag_d1000_r1e-06.txt > "$OUT/read_iAT.txt"
) &
(
  run_model RECON1 "$R/data/models/RECON1.sf" 2 cheb "$EXP/cases_metabolic" "$R/data/models/RECON1.json"
  read_times 2 cases_metabolic/RECON1_ARGt4_f0.001.txt cases_r1k/RECON1_x2_ARGt4_f0.001.txt > "$OUT/read_RECON1.txt"
) &
(
  run_model Recon2min "$R/data/models/Recon2min.sf" 4 z0 "$EXP/cases_recon2min" ""
  read_times 4 cases_recon2min/Recon2min_r1524_f0.001.txt > "$OUT/read_Recon2min.txt"
) &
wait

# ---- summary ---------------------------------------------------------------------------------------------------
python3 - "$OUT" > "$OUT/summary.csv" <<'EOF'
import glob, os, re, sys
out = sys.argv[1]
print("model,rep,stage,wall_s,user_s,sys_s,maxrss_mb,exit")
def secs(s):
    p = [float(x) for x in s.split(":")]
    return sum(v * 60 ** i for i, v in enumerate(reversed(p)))
for f in sorted(glob.glob(os.path.join(out, "*", "rep*", "*.time"))):
    t = open(f).read()
    g = lambda k: re.search(re.escape(k) + r":\s*(\S+)", t)
    parts = f.split(os.sep)
    stage = os.path.basename(f)[:-5]
    ex = re.search(r"Exit status:\s*(\d+)", t)
    print(f"{parts[-3]},{parts[-2][3:]},{stage},{secs(g('Elapsed (wall clock) time (h:mm:ss or m:ss)').group(1)):.1f},"
          f"{float(g('User time (seconds)').group(1)):.1f},{float(g('System time (seconds)').group(1)):.1f},"
          f"{int(g('Maximum resident set size (kbytes)').group(1)) / 1024:.0f},{ex.group(1) if ex else 'NA'}")
EOF
log "done; $OUT/summary.csv"
