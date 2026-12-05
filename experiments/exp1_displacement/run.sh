#!/usr/bin/env bash
# Experiment 1: large-deformation displacement accuracy of GB-cFEM against a VegaFEM static reference.
# Same mesh, fixed end, material (E=7000 Pa, nu=0.49, density 200) and body force for both solvers.
set -eu
HERE="$(cd "$(dirname "$0")" && pwd)"; source "$HERE/../common/common.sh"
need "$TETGENFEM" "bash build.sh"; need "$VEGA" "bash experiments/common/build_vega.sh"
ACCELS="0.05 0.1 0.2"
D="$HERE/data"; mkdir -p "$D"

# Reference: corotational linear FEM, static solve, Newton iterations to 1e-8.
mkdir -p "$D/vega"
"$VEGA" --veg "$COMMON/liver_unified.veg" --anchors "$COMMON/anchors.txt" --mass "$COMMON/mass_rho200.txt" \
  --dir "$COMMON/load_dir.txt" --out "$D/vega" --accels "${ACCELS// /,}" --iters 40 --static 1 \
  --settle 0 --ramp 1 --hold 1 --eps 1e-8 > "$D/vega/log.txt" 2>&1

# GB-cFEM at the system settings (parameters.txt: E=7000, nu=0.49, density 200, dt 0.008),
# ligament springs off (Exp. 1 has its own fixed end), volume correction on and off.
params_begin
export TETGENFEM_NO_CUSTOM_FIXED=1
for vc in on off; do
  [ $vc = on ] && set_param tet_volumeConstraintEnabled true || set_param tet_volumeConstraintEnabled false
  d="$D/gb_volcorr_$vc"; mkdir -p "$d"
  cat > "$d/config.txt" <<CFG
out $d
dir $(cat "$COMMON/load_dir.txt")
settle 0
ramp 100
hold 3000
accels $ACCELS
iters 30 150
anchors $COMMON/anchors.txt
CFG
  TETGENFEM_EXP1U="$d/config.txt" run_tetgenfem > "$d/log.txt" 2>&1
done

python3 "$HERE/analyze.py"
