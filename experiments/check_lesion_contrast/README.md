# Check: lesion contrast

For each of the three lesion presets of the system (`TETGENFEM_TUMOR_MODE` 1–3, lesion groups at E = 30000 Pa, tissue
7000 Pa), one top-surface point above the lesion and four nearby normal-tissue points are pressed with the lesion on and
off (same set-up as `check_indentation`). The ratio on/off is the stiffness contrast created by the lesion. The
linear-FEM reference uses the same lesion groups, exported by GB-cFEM (`data/probe/tetgenfem_tets.csv`).

Run: `./run.sh` (about 45 min, after `check_indentation/prepare.py`). Re-analyse: `python3 analyze.py`.
Output: `results/summary.txt`.

## Result (indentation stiffness above the lesion, lesion on / off)

| Preset | GB-cFEM | Linear FEM reference |
|---|---|---|
| 1 | 1.14 | 1.37 |
| 2 | 1.70 | 2.01 |
| 3 | 1.27 | 1.60 |

Normal-tissue points: 0.99–1.21 (GB-cFEM), 1.00–1.35 (reference).
