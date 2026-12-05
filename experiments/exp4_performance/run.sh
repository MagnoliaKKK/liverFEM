#!/usr/bin/env bash
# Performance: 6,000-frame software pipeline profile, scalability benchmark (Table 7 / Fig. 9), XPBD step time.
# Uses the default system parameters. Close other programs first: timing depends on machine load.
set -eu
HERE="$(cd "$(dirname "$0")" && pwd)"; source "$HERE/../common/common.sh"
need "$TETGENFEM" "bash build.sh"
D="$HERE/data"; mkdir -p "$D"
params_begin

# 1) Software pipeline profile: synthetic finger input, tracking camera and serial link disabled.
run_tetgenfem --profile-pipeline-frames 6000 --profile-pipeline-warmup 120 > "$D/profile_6000frames.log" 2>&1

# 2) Scalability benchmark over mesh sizes, 1 and 10 threads, 10 and 30 coupling iterations.
for it in 10 30; do
  params_reset; set_param exp4_pbdIterations $it
  rm -rf "$REPO/out/experiment4"
  run_tetgenfem --exp4 > "$D/scalability_${it}iter.log" 2>&1
  mkdir -p "$D/scalability_${it}iter"; cp "$REPO"/out/experiment4/*/* "$D/scalability_${it}iter/"
done

# 3) XPBD (FEM-based) per-step time on the 20,061-tet mesh for 5, 20 and 50 substeps (optional).
if [ -x "$XPBD" ]; then
  d="$D/xpbd_step_time"; mkdir -p "$d"
  cat > "$d/config.txt" <<CFG
out=$d
dir=$COMMON/load_dir.txt
mass=$COMMON/mass_rho200.txt
anchors=$COMMON/anchors.txt
accels=0.1
substeps=5,20,50
settle=0
ramp=100
hold=1000
CFG
  (cd "$(dirname "$XPBD")" && XPBD_EXPU="$d/config.txt" XPBD_EXPU_E=7000 XPBD_EXPU_DAMP=0.5 "$XPBD" "$COMMON/xpbd_scene.json" > "$d/log.txt" 2>&1)
fi

python3 "$HERE/analyze.py"
