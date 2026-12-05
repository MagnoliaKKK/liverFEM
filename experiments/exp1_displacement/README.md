# Experiment 1: displacement accuracy

GB-cFEM against a VegaFEM static reference under identical inputs: same mesh (4,403 nodes, 20,061 tets), fixed end
(`common/anchors.txt`), E = 7000 Pa, ν = 0.49, density 200, uniform body force along `common/load_dir.txt` with
accelerations 0.05, 0.1 and 0.2. GB-cFEM uses the system time step (0.008 s), 30 and 150 coupling iterations, a
100-step ramp and a 3,000-step hold, with the tetrahedral volume correction on (system configuration) and off.

- Run everything: `./run.sh` (about 50 min). Re-analyse existing data: `python3 analyze.py`.
- Output: `results/table5.tex`, `results/table5.csv`, `results/fig6.pdf`.

## Result (mean nodal error relative to the reference)

| GB-cFEM | Iter. | a = 0.05 | a = 0.1 | a = 0.2 |
|---|---|---|---|---|
| Volume correction on | 30 | 3.5% | 4.1% | 6.5% |
| Volume correction on | 150 | 3.4% | 3.9% | 6.4% |
| Solver only | 30 | 7.1% | 8.2% | 10.2% |
| Solver only | 150 | 7.1% | 8.1% | 10.2% |

## Earlier runs

`data/previous_runs_2025-12/table5_source/` holds the summary files behind the current Table 5 / Fig. 6
(17.9% / 52.7% / 42.9%, reproduced by `analyze.py`). The run configuration of those files was not recorded, which is
why the experiment was rerun with this script. `round1_fig5/` is the run plotted in Fig. 5 of the first submission.
