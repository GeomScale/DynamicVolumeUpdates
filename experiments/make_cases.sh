#!/bin/sh
# Generate every case set used by the experiments, in experiments/ (about 650 MB; the d = 500 simplex families take
# the longest, exact rational arithmetic). Then check them against the files used for the paper:
#   sh make_cases.sh && sha256sum -c cases.sha256
# Pass set names to generate only some: sh make_cases.sh cases cases_xrho
cd "$(dirname "$0")" || exit 1
G=generators
sets=${*:-"cases cases_big cases_big1000 cases_fixedgeom cases_xrho cases_ecoli cases_ecoli_all"}
for s in $sets; do
  echo "$(date -Iseconds) $s"
  case $s in
    cases)           python3 $G/make_cases.py cases ;;                                    # d = 10..200, exact + non-exact
    cases_big)       python3 $G/make_cases.py cases_big --dims 500 --birkhoff "" ;;       # d = 500
    cases_big1000)   python3 $G/make_cases_cube.py cases_big1000 --dims 1000 ;;           # d = 1000, cube families
    cases_fixedgeom) python3 $G/make_cases_fixedgeom.py cases_fixedgeom ;;               # facet vs vertex cuts
    cases_xrho)      python3 $G/make_cases_xrho.py cases_xrho ;;                         # rho = 1e-30..1e-100
    cases_ecoli)     python3 $G/make_ecoli.py ;;                                          # 3 reactions, data/
    cases_ecoli_all) python3 $G/make_ecoli.py --all ;;                                    # all 87 active reactions
    *) echo "unknown set $s"; exit 2 ;;
  esac
done
