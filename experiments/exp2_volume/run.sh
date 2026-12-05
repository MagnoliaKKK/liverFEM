#!/usr/bin/env bash
# Experiment 2: volume preservation of GB-cFEM in a stretching test, nu = 0.28 and 0.49.
# Protocol and parameter file of the 2026-10-13 runs (parameters_exp2.txt): unrotated mesh, gravity off, dt 0.01,
# posterior 5% slice fixed, anterior 12% slice pulled toward +x by a tracking spring.
# Configurations: A = system (volume correction on, ligament springs on), B = springs off,
#                 C = volume correction off, D = both off (solver only).
set -eu
HERE="$(cd "$(dirname "$0")" && pwd)"; source "$HERE/../common/common.sh"
need "$TETGENFEM" "bash build.sh"
params_begin
for cfg in A B C D; do
  for nu in 0.28 0.49; do
    d="$HERE/data/${cfg}_nu${nu/./}"; mkdir -p "$d"
    cp "$HERE/parameters_exp2.txt" "$PARAMS"
    set_param poisson $nu; set_param exp2_poissonIncompressible $nu
    case $cfg in A|B) set_param tet_volumeConstraintEnabled true ;; *) set_param tet_volumeConstraintEnabled false ;; esac
    case $cfg in B|D) export TETGENFEM_NO_CUSTOM_FIXED=1 ;; *) unset TETGENFEM_NO_CUSTOM_FIXED ;; esac
    rm -rf "$REPO/out/experiment2"
    TETGENFEM_EXP2U=1 run_tetgenfem > "$d/log.txt" 2>&1
    cp "$REPO"/out/experiment2/*/experiment2_* "$d"/
  done
done
python3 "$HERE/analyze.py"
