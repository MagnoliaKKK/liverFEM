# Paper: LaTeX source and raw data

## `latex/`

LaTeX source of the third-round submission (Access-2026-53107). Build with `latexmk -pdf Main.tex`.
`Main.pdf` is the compiled version. Figures are in `latex/img/`, references in `latex/references.bib`.

## Raw data behind the figures and tables

| Paper item | Raw data | Script |
|---|---|---|
| Fig. 1, actuator current vs. string tension | `raw_data/fig1_current_force/` (figure source from [17]) | — |
| Table 5, Fig. 6, Exp. 1 displacement | `experiments/exp1_displacement/data/previous_runs_2025-12/table5_source/` | `experiments/exp1_displacement/analyze.py` (prints 17.9 / 52.7 / 42.9%) |
| Fig. 7, final shapes at a = 2000 | `raw_data/fig7_shapes/` (surface meshes: rest, VegaFEM, proposed 30 / 150 iter., XPBD Fast / Ref, loads 800 / 1500 / 2000) | — |
| Table 6, Fig. 8, Exp. 2 volume | `experiments/exp2_volume/data/paper_runs_2026-10-13/` | `plot_matched.py` in that folder (Fig. 8), `experiments/exp2_volume/analyze.py` (Table 6) |
| Table 7, Fig. 9, scalability | `experiments/exp4_performance/data/previous_runs_2025-12/` | `analyze_comparison.py` in that folder |
| Sec. III-D, 6,000-frame profile | rerun: `experiments/exp4_performance/data/profile_6000frames.log` | `experiments/exp4_performance/analyze.py` |
| Sec. III-D, 80-s bench session (commanded output range) | `raw_data/haptic_force_log_80s.csv` (per frame and finger: contact, lesion region, force sent, configured range) | — |
| Table 8, Likert ratings | values as in `latex/Main.tex` | — |

Hardware measurements in Sec. III-D and IV-A (force sensor, 1000-fps camera, wattmeter) are reported in the text.

New results for the revision (rerun Exp. 1, Exp. 2 configurations, performance, Reviewer 3 checks) are in
`experiments/*/results/`.
