# Performance: pipeline profile and scalability

1. **6,000-frame software pipeline profile** (Sec. III-D): default system configuration on the 20,061-tet liver mesh,
   120 warm-up frames, synthetic fingertip trajectory, tracking camera and serial link disabled.
2. **Scalability benchmark** (Table 7 / Fig. 9): TetGen meshes of increasing size generated from the same liver surface,
   1 and 10 threads, 10 and 30 coupling iterations, 60 warm-up and 240 measured frames.
3. **XPBD step time**: FEM-based XPBD on the 20,061-tet mesh, 5 / 20 / 50 substeps (needs the XPBD build, see
   `experiments/README.md`).

- Run: `./run.sh` (about 40 min, close other programs). Re-analyse: `python3 analyze.py`.
- Output: `results/table7.tex`, `results/fig9.pdf`, profile summary printed by `analyze.py`.

## Result

Profile: mean frame 24.5 ms (40.9 FPS), median 23.1 ms, SD 8.2 ms, p95 / p99 29.8 / 38.8 ms, max 262 ms;
GB-cFEM physics 21.8 ms per frame.

| Method | Setting | Mesh (tets) | FPS |
|---|---|---|---|
| GB-cFEM | 10 iter., 10 threads | 7,790 / 35,486 / 61,988 | 154.4 / 16.9 / 5.1 |
| GB-cFEM | 30 iter., 10 threads | 7,790 / 35,486 / 61,988 | 68.4 / 10.6 / 3.9 |
| XPBD (FEM-based) | 5 / 20 / 50 substeps | 20,061 | 141.9 / 40.9 / 17.3 |
| VegaFEM | implicit backward Euler | 6,858 / 18,245 / 62,897 | 13.1 / 5.53 / 1.15 |

The smallest two mesh targets of the benchmark produce the same mesh (6,111 tets).

## Earlier runs

`data/previous_runs_2025-12/` holds the 2025-12 benchmark used for the current Table 7. In those files GB-cFEM gives
197.2 FPS at 7,790 tets and 18.5 FPS at 35,486 tets (10 iter., 10 threads). The XPBD "Reference" curve of the current
Fig. 9 was obtained in `analyze_comparison.py` by dividing the XPBD Fast frame rate by 10; the table above gives the
measured value instead.
