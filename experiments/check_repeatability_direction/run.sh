#!/usr/bin/env bash
# Repeatability and directional response of GB-cFEM.
# - 5 identical runs along common/load_dir.txt (bitwise comparison).
# - Uniform body force along +-x, +-y, +-z, compared with a VegaFEM static solve in the same directions.
# Fixed end: common/anchors.txt. GB-cFEM at system settings, volume correction and ligament springs off.
set -eu
HERE="$(cd "$(dirname "$0")" && pwd)"; source "$HERE/../common/common.sh"
need "$TETGENFEM" "bash build.sh"; need "$VEGA" "bash experiments/common/build_vega.sh"
D="$HERE/data"; mkdir -p "$D"
NAMES=(px nx py ny pz nz); DIRS=("1 0 0" "-1 0 0" "0 1 0" "0 -1 0" "0 0 1" "0 0 -1")
for i in 0 1 2 3 4 5; do
  d="$D/vega_${NAMES[$i]}"; mkdir -p "$d"; echo "${DIRS[$i]}" > "$d/dir.txt"
  "$VEGA" --veg "$COMMON/liver_unified.veg" --anchors "$COMMON/anchors.txt" --mass "$COMMON/lumped_mass_rho1000.txt" \
    --dir "$d/dir.txt" --out "$d" --accels 0.01 --iters 40 --static 1 --settle 0 --ramp 1 --hold 1 > "$d/log.txt" 2>&1
done
params_begin; set_param tet_volumeConstraintEnabled false; export TETGENFEM_NO_CUSTOM_FIXED=1
gb_run() {  # name "dx dy dz"
  local d="$D/gb_$1"; mkdir -p "$d"
  printf "out %s\ndir %s\nsettle 0\nramp 100\nhold 3000\naccels 0.1\niters 30\nanchors %s\n" "$d" "$2" "$COMMON/anchors.txt" > "$d/config.txt"
  TETGENFEM_EXP1U="$d/config.txt" run_tetgenfem > "$d/log.txt" 2>&1
}
for i in 0 1 2 3 4 5; do gb_run "${NAMES[$i]}" "${DIRS[$i]}"; done
for r in 1 2 3 4 5; do gb_run "rep$r" "$(cat "$COMMON/load_dir.txt")"; done
python3 "$HERE/analyze.py" | tee "$HERE/results/summary.txt"
