#!/usr/bin/env bash
# Point indentation: is the stiffness error of GB-cFEM location dependent, and is it larger on group interfaces?
# Bottom 15% of the liver fixed; at 25 top-surface points a surface patch (radius 0.08) is pushed down.
# prepare.py picks the points and solves a linear-FEM reference for each; GB-cFEM is run per point.
set -eu
HERE="$(cd "$(dirname "$0")" && pwd)"; source "$HERE/../common/common.sh"
need "$TETGENFEM" "bash build.sh"
D="$HERE/data"; mkdir -p "$D"
python3 "$HERE/prepare.py"
params_begin; set_param tet_volumeConstraintEnabled false; export TETGENFEM_NO_CUSTOM_FIXED=1
ACC=100
for k in $(seq -w 0 24); do
  d="$D/gb_a${ACC}_pt$k"; mkdir -p "$d"
  printf "out %s\ndir 0 -1 0\nsettle 0\nramp 100\nhold 2000\naccels %s\niters 30\nanchors %s\npatch %s\n" \
    "$d" "$ACC" "$D/anchors_bottom.txt" "$D/patch_$k.txt" > "$d/config.txt"
  TETGENFEM_EXP1U="$d/config.txt" run_tetgenfem > "$d/log.txt" 2>&1
done
python3 "$HERE/analyze.py" $ACC | tee "$HERE/results/summary.txt"
