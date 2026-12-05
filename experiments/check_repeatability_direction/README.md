# Check: repeatability and directional response

Liver fixed at one end (`common/anchors.txt`), uniform body force. GB-cFEM at system settings with the volume
correction and ligament springs off, 30 coupling iterations, 3,000-step hold.

- **Repeatability**: 5 identical runs along `common/load_dir.txt`.
- **Directional response**: loads along ±x, ±y, ±z, compared with a VegaFEM static solve in the same directions.
  GB-cFEM's displacement field is scaled by the least-squares factor s that best matches VegaFEM; a constant s over
  the six directions means no solver-induced anisotropy, the residual after scaling is the shape error.

Run: `./run.sh` (about 40 min). Re-analyse: `python3 analyze.py`. Output: `results/summary.txt`.

## Result

- The 5 repeated runs are bitwise identical.
- s relative to its mean: x 1.05 / 1.19, y 0.71 / 0.71, z 1.14 / 1.21 (min/max 0.58): relative to VegaFEM,
  GB-cFEM is softer along y than along x and z. Shape error after scaling 7–20%.
