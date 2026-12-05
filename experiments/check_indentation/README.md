# Check: point indentation

Bottom 15% of the liver fixed. At 25 top-surface points (half near GB-cFEM group interfaces, half near group centres) a
surface patch of radius 0.08 is pushed down. For each point the indentation stiffness of GB-cFEM is divided by that of a
static linear-FEM reference (same mesh, E = 7000 Pa, ν = 0.49) and normalised by the median over the points.

- `prepare.py`: selects the points, writes `data/points.csv`, `data/patch_XX.txt`, `data/anchors_bottom.txt` and the
  reference stiffness `data/ref.csv`.
- Run: `./run.sh` (about 40 min). Re-analyse: `python3 analyze.py 100`. Output: `results/summary.txt`.

## Result

- Normalised stiffness ratio over 25 points: CV 12.6%, range 0.73–1.20, while the reference stiffness itself varies by
  a factor of 10 between points.
- Points whose patch lies mostly on group interfaces: mean 0.95. Points near group centres: 1.03.
- Doubling the load at two points doubles the displacement (2.0–2.1×).
