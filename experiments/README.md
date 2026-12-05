# Experiments

Each folder is one experiment with the same layout:

```
<experiment>/
  README.md    what it measures, how to run, result
  run.sh       runs the simulations and the analysis
  analyze.py   rebuilds the results from data/ only
  data/        raw outputs of the runs (and earlier runs where relevant)
  results/     tables and figures
```

| Folder | Content | Paper item |
|---|---|---|
| `exp1_displacement/` | Displacement accuracy against a VegaFEM static reference | Table 5, Fig. 6 |
| `exp2_volume/` | Volume preservation in a stretching test, with and without the volume correction and ligament springs | Table 6, Fig. 8 |
| `exp4_performance/` | 6,000-frame pipeline profile, scalability over mesh sizes, XPBD step time | Sec. III-D, Table 7, Fig. 9 |
| `check_repeatability_direction/` | Run-to-run repeatability and directional response | R3 major 2 |
| `check_indentation/` | Location dependence of the stiffness error, group interfaces | R3 major 2 |
| `check_lesion_contrast/` | Indentation stiffness contrast created by the lesion presets | R3 major 1 |
| `common/` | Shared mesh, fixed nodes, masses, VegaFEM runner and helpers | |

All results were produced on the Mac mini (Apple M4 Pro, 12 cores) used in the paper.

## Before running

1. Build GB-cFEM: `bash build.sh` in the repository root (needs Homebrew `llvm`, `libomp`, `glfw`, `glew`, `cmake`).
2. Build the VegaFEM runner (Exp. 1, directional check): build VegaFEM once (`bash vegafem_build_and_run.sh`), then
   `bash experiments/common/build_vega.sh`.
3. XPBD step time only (optional):
   `cmake -S PositionBasedDynamics -B build/pbd_user -DCMAKE_BUILD_TYPE=Release -DUSE_PYTHON_BINDINGS=Off -DPBD_RUNTIME_OUTPUT_DIRECTORY=$PWD/build/pbd_user/bin && cmake --build build/pbd_user --target SceneLoaderDemo`.
4. Python 3 with numpy, pandas, matplotlib and scipy.

The run scripts change `TetgenFEM/parameters.txt` only for the duration of a run and restore it afterwards.

## Program switches used by the experiments (all off by default)

| Switch | Effect |
|---|---|
| `TETGENFEM_EXP1U=<config>` | Headless loading run (keys: out, dir, settle, ramp, hold, accels, iters, anchors, patch) |
| `TETGENFEM_EXP2U=1` | Headless Exp. 2 run |
| `TETGENFEM_NO_CUSTOM_FIXED=1` | Disables the 70 ligament springs ("Custom fixed points" in `main.cpp`) |
| `TETGENFEM_TUMOR_MODE=k` | Starts with lesion preset k (1–3) and rebuilds the stiffness; `TETGENFEM_TUMOR_GROUPS_OUT` lists the lesion groups |
| `--profile-pipeline-frames N --profile-pipeline-warmup W` | Software pipeline profile with synthetic finger input |
| `--exp4` | Scalability benchmark |
| `XPBD_EXPU=<config>`, `XPBD_EXPU_E`, `XPBD_EXPU_DAMP` | Headless FEM-based XPBD run, Young's modulus, optional damping |
