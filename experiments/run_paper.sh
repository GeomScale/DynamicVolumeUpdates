#!/bin/sh
# Run experiments of the paper by name, one job per core, resumable (jobs already in <csv>.done are skipped).
#   CORES=0,2,4,6 OUT=../results/rerun sh run_paper.sh e10_hybrid pB1_d500
#   sh run_paper.sh list            # the names, with job lists and timeouts
# Run from anywhere; case paths in the job lists are relative to experiments/ (generate them with make_cases.sh).
# Each experiment appends CSV lines to $OUT/<name>.csv, failures and timeouts to $OUT/<name>.csv.log.
# The MATLAB experiment e12 has its own runner: matlab/run_repo_grid.sh (see README.md).
cd "$(dirname "$0")" || exit 1
CORES=${CORES:-0,2,4,6}
OUT=${OUT:-../results/rerun}
mkdir -p "$OUT"

# name : job lists (jobs/...) : timeout per job, seconds
spec() {
  case $1 in
    e1_split)            echo "laptop/e1_split.txt 3600" ;;
    e2_naive)            echo "laptop/e2_naive.txt 3600" ;;
    e3_note)             echo "laptop/e3_note.txt 3600" ;;
    e4_direct)           echo "laptop/e4_direct.txt 3600" ;;
    e5_nonexact)         echo "laptop/e5_nonexact.txt 3600" ;;
    e6_ksens)            echo "laptop/e6_ksens.txt 3600" ;;
    e7_heavy)            echo "laptop/e7_heavy.txt 3600" ;;
    e8_extra)            echo "laptop/e8_extra.txt 3600" ;;
    e9_note_d200)        echo "laptop/e9_note_d200.txt 7200" ;;
    e10_hybrid)          echo "laptop/e10_hybrid.txt 7200" ;;
    e11_repo_cpp)        echo "laptop/e11_repo_cpp.txt 3600" ;;
    e11b_repo_cpp_eps)   echo "laptop/e11b_repo_cpp_eps.txt 3600" ;;
    e13_crhmc_cpp)       echo "laptop/e13_crhmc_cpp.txt,laptop/e13b_main.txt,laptop/e13b_dense.txt,laptop/e13d_main.txt,laptop/e13d_slabprobe.txt 3600" ;;
    e13c_noweight)       echo "laptop/e13c_noweight.txt,laptop/e13c_rest.txt 3600" ;;
    e13e_burn)           echo "laptop/e13e_burn.txt 3600" ;;
    e13f_hburn)          echo "laptop/e13f_hburn.txt 3600" ;;
    e15_ecoli)           echo "laptop/e15_ecoli.txt 3600" ;;
    e15b_ecoli_noweight) echo "laptop/e15b_ecoli_noweight.txt 3600" ;;
    n2_biasfix)          echo "laptop/n2_biasfix.txt 3600" ;;
    n6_ecoli_all)        echo "laptop/n6_ecoli_all.txt 3600" ;;
    abwbug)              echo "laptop/abwbug.txt 3600" ;;
    pA1_hybrid)          echo "pc/pA1_hybrid.txt 3600" ;;
    pA2_split)           echo "pc/pA2_split.txt 3600" ;;
    pA3_note)            echo "pc/pA3_note.txt 3600" ;;
    pA4_crhmc)           echo "pc/pA4_crhmc.txt 3600" ;;
    pA5_ecoli)           echo "pc/pA5_ecoli.txt 3600" ;;
    pA6_naive)           echo "pc/pA6_naive.txt 3600" ;;
    pB1_d500)            echo "pc/pB1_d500.txt 7200" ;;
    pB2_d1000)           echo "pc/pB2_d1000.txt 7200" ;;
    n1_fixedgeom)        echo "pc/n1_fixedgeom.txt 10800" ;;
    n1b_vertex1000)      echo "pc/n1b_vertex1000.txt 43200" ;;
    n3_xrho)             echo "pc/n3_xrho.txt 10800" ;;
    n4_calib_d500)       echo "pc/n4_calib_d500.txt 10800" ;;
    n5_naive_cg)         echo "pc/n5_naive_cg.txt 10800" ;;
    n7_note_d500)        echo "pc/n7_note_d500.txt 36000" ;;
    # v2: current code (order-statistic threshold), hybrid with target=pilot (2026-11-12, benchmark PC)
    v2_calib)            echo "pc/v2_calib.txt 7200" ;;
    v2_split)            echo "pc/v2_split.txt 3600" ;;
    v2_xrho)             echo "pc/v2_xrho.txt 10800" ;;
    v2_d500)             echo "pc/v2_d500.txt 10800" ;;
    v2_ecoli)            echo "pc/v2_ecoli.txt 3600" ;;
    v2_p0sweep)          echo "pc/v2_p0sweep.txt 10800" ;;
    v2_fixedgeom)        echo "pc/v2_fixedgeom.txt 10800" ;;
    v2_d1000)            echo "pc/v2_d1000.txt 10800" ;;
    v2_vertex1000)       echo "pc/v2_vertex1000.txt 43200" ;;
    v3_all)              echo "pc/v3_all.txt 43200" ;;
    r2a)                 echo "pc/r2a_hybrid.txt,pc/r2a_tune.txt 7200" ;;
    r2b)                 echo "pc/r2b_split_eval.txt 7200" ;;
    d3a_tau)             echo "laptop/d3a_tau.txt 14400" ;;
    d4_growbox)          echo "laptop/d4_growbox.txt 14400" ;;
    d3b_starts)          echo "laptop/d3b_starts.txt 7200" ;;
    # v2b: split level factor (ns+1)/(N+1) (2026-11-12)
    v2b_split)           echo "pc/v2b_split.txt 3600" ;;
    v2b_xrho)            echo "pc/v2b_xrho.txt 10800" ;;
    # metabolic models (PR #520 forms; cases_metabolic/ from generators/make_metabolic.py), 2026-11-12
    m1_metabolic)        echo "pc/m1_metabolic.txt 14400" ;;
    m2_metabolic_crhmc)  echo "pc/m2_metabolic_crhmc.txt 14400" ;;
    # paired rerun with the released code: Table 2 metabolic rows + order-polytope sample (2026-12-02)
    t1_rerun)            echo "pc/t1_rerun.txt 86400" ;;
    *) return 1 ;;
  esac
}
ALL="e1_split e2_naive e3_note e4_direct e5_nonexact e6_ksens e7_heavy e8_extra e9_note_d200 e10_hybrid e11_repo_cpp
e11b_repo_cpp_eps e13_crhmc_cpp e13c_noweight e13e_burn e13f_hburn e15_ecoli e15b_ecoli_noweight n2_biasfix n6_ecoli_all
abwbug pA1_hybrid pA2_split pA3_note pA4_crhmc pA5_ecoli pA6_naive pB1_d500 pB2_d1000 n1_fixedgeom n1b_vertex1000 n3_xrho
n4_calib_d500 n5_naive_cg n7_note_d500
v2_calib v2_split v2_xrho v2_d500 v2_ecoli v2_p0sweep v2_fixedgeom v2_d1000 v2_vertex1000 v2b_split v2b_xrho m1_metabolic m2_metabolic_crhmc t1_rerun"

if [ "$1" = list ] || [ $# -eq 0 ]; then
  for e in $ALL; do set -- $(spec $e); printf "%-20s timeout %6s s  %s\n" "$e" "$2" "$1"; done
  exit 0
fi
for e in "$@"; do
  s=$(spec "$e") || { echo "unknown experiment $e (sh run_paper.sh list)"; exit 2; }
  set -- $s
  for j in $(echo "$1" | tr , ' '); do
    echo "$(date -Iseconds) $e: jobs/$j"
    python3 run_jobs.py "$OUT/$e.csv" "jobs/$j" --cores "$CORES" --timeout "$2"
  done
done
