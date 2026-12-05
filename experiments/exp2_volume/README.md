# Experiment 2: volume preservation

Stretching test on the liver mesh with the protocol of the 2026-10-13 runs (`parameters_exp2.txt`, see
`data/paper_runs_2026-10-13/README.md`): posterior 5% slice fixed, anterior 12% slice pulled toward +x by a
tracking spring; settle 120, drag 240, hold 480 steps; ν = 0.28 and 0.49. Max and mean |V/V0 − 1| over drag + hold.

Four GB-cFEM configurations separate two system settings that are not part of the solver itself:

| | Volume correction | Ligament springs |
|---|---|---|
| A (system, = manuscript) | on | on |
| B | on | off |
| C | off | on |
| D (solver only) | off | off |

- Run: `./run.sh` (about 20 min). Re-analyse: `python3 analyze.py`. Output: `results/table6.csv`.
- `data/paper_runs_2026-10-13/` contains the GB-cFEM, VegaFEM and XPBD runs of the current Table 6 / Fig. 8 and
  `plot_matched.py`, which draws Fig. 8.

## Result (max / mean deviation, %)

| | ν = 0.28 | ν = 0.49 |
|---|---|---|
| GB-cFEM A (system) | 3.81 / 3.15 | 2.09 / 1.74 |
| GB-cFEM B | 4.06 / 3.35 | 2.32 / 1.92 |
| GB-cFEM C | 7.60 / 6.22 | 4.10 / 3.36 |
| GB-cFEM D (solver only) | 8.25 / 6.75 | 4.58 / 3.76 |
| VegaFEM (2026-10-13) | 3.38 / 2.54 | 1.83 / 1.26 |
| XPBD (2026-10-13) | 8.64 / 5.28 | 7.95 / 4.82 |

Configuration A reproduces the manuscript values exactly.
