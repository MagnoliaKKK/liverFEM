#!/usr/bin/env bash
# Lesion contrast: how much does a lesion preset raise the indentation stiffness above it?
# For lesion presets 1-3: one point above the lesion and four nearby normal-tissue points, each pressed with and
# without the lesion. prepare.py builds the matching linear-FEM reference (lesion groups exported by GB-cFEM).
# Needs check_indentation/data/anchors_bottom.txt (run check_indentation/prepare.py first).
set -eu
HERE="$(cd "$(dirname "$0")" && pwd)"; source "$HERE/../common/common.sh"
need "$TETGENFEM" "bash build.sh"
D="$HERE/data"; mkdir -p "$D/probe"
params_begin; set_param tet_volumeConstraintEnabled false; export TETGENFEM_NO_CUSTOM_FIXED=1
# Export the group of every tet and the lesion groups of each preset.
printf "out %s\ndir 0 -1 0\nsettle 0\nramp 1\nhold 2\naccels 0.0\niters 1\nanchors %s\n" "$D/probe" \
  "$HERE/../check_indentation/data/anchors_bottom.txt" > "$D/probe/config.txt"
for m in 1 2 3; do
  TETGENFEM_TUMOR_MODE=$m TETGENFEM_TUMOR_GROUPS_OUT="$D/groups_mode$m.txt" TETGENFEM_EXP1U="$D/probe/config.txt" \
    run_tetgenfem > "$D/probe/log$m.txt" 2>&1
done
python3 "$HERE/prepare.py"
tail -n +2 "$D/points.csv" | while IFS=, read -r id mode role rest; do
  k=$(printf "%02d" "$id")
  for state in on off; do
    d="$D/gb_${state}_pt$k"; mkdir -p "$d"
    printf "out %s\ndir 0 -1 0\nsettle 0\nramp 100\nhold 2000\naccels 100\niters 30\nanchors %s\npatch %s\n" \
      "$d" "$HERE/../check_indentation/data/anchors_bottom.txt" "$D/patch_$k.txt" > "$d/config.txt"
    [ $state = on ] && tm=$mode || tm=0
    TETGENFEM_TUMOR_MODE=$tm TETGENFEM_TUMOR_GROUPS_OUT="$d/groups.txt" TETGENFEM_EXP1U="$d/config.txt" run_tetgenfem > "$d/log.txt" 2>&1
  done
done
python3 "$HERE/analyze.py" | tee "$HERE/results/summary.txt"
