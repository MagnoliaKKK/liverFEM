"""Pilot analysis for R3-2: repeatability and directional (anisotropy) response.

Shape comparison avoids the load-unit mismatch between solvers: GB-cFEM's displacement
field is scaled by the least-squares factor s that best matches VegaFEM. A constant s across
directions means no artificial anisotropy; the residual after scaling is the shape error.
"""
import sys
from pathlib import Path
import numpy as np

OUT = Path(__file__).resolve().parent / "data"
U = Path(__file__).resolve().parent.parent / "common"

lines = (U / "mesh.node").read_text().split("\n")
n = int(lines[0].split()[0])
P0 = np.array([[float(x) for x in l.split()[1:4]] for l in lines[1:] if len(l.split()) >= 4 and not l.startswith("#")][:n])
anchors = set(np.loadtxt(U / "anchors.txt", dtype=int).tolist())
free = np.array([i not in anchors for i in range(n)])


def gb(name):
    f = next((OUT / f"gb_{name}").glob("tetgenfem_it*_a*.csv"), None)
    return None if f is None else np.loadtxt(f, delimiter=",")[:n] - P0


def vega(name):
    f = next((OUT / f"vega_{name}").glob("vega_it*_a*.csv"), None)
    return None if f is None else np.loadtxt(f, delimiter=",")[:n] - P0


print("=== Repeatability: 5 identical GB-cFEM runs (load_dir) ===")
reps = [gb(f"rep{r}") for r in range(1, 6)]
reps = [r for r in reps if r is not None]
if len(reps) >= 2:
    R = np.stack(reps)
    ref_max = np.linalg.norm(R.mean(0), axis=1).max()
    spread = np.linalg.norm(R - R.mean(0), axis=2).max(axis=0)  # per vertex, max deviation from mean
    tip = np.argmax(np.linalg.norm(R.mean(0), axis=1))
    tipd = np.linalg.norm(R[:, tip], axis=1)
    print(f"runs={len(reps)}  max displacement={ref_max:.4g}")
    print(f"max per-vertex deviation from mean = {spread.max():.3g} ({spread.max()/ref_max*100:.3f}% of max disp)")
    print(f"largest-displacement vertex: {np.round(tipd, 5)}  CV={tipd.std()/tipd.mean()*100:.3f}%")
    bitwise = all(np.array_equal(reps[0], r) for r in reps[1:])
    print(f"bitwise identical: {bitwise}")

print("\n=== Directional response: GB-cFEM vs VegaFEM (static) ===")
dirs = {"px": [1, 0, 0], "nx": [-1, 0, 0], "py": [0, 1, 0], "ny": [0, -1, 0], "pz": [0, 0, 1], "nz": [0, 0, -1]}
rows = []
for k, d in dirs.items():
    g, v = gb(k), vega(k)
    if g is None or v is None:
        print(f"{k}: missing ({'gb' if g is None else 'vega'})")
        continue
    d = np.array(d, float)
    gf, vf = g[free], v[free]
    cg, cv = (gf @ d).mean(), (vf @ d).mean()  # mean displacement along load
    s = (gf * vf).sum() / (gf * gf).sum()  # least-squares scale GB -> Vega
    resid = np.linalg.norm(s * gf - vf, axis=1).mean() / np.linalg.norm(vf, axis=1).mean() * 100
    raw = np.linalg.norm(gf - vf, axis=1).mean() / np.linalg.norm(vf, axis=1).mean() * 100
    rows.append((k, cg, cv, s, resid, raw, np.linalg.norm(g, axis=1).max(), np.linalg.norm(v, axis=1).max()))
if rows:
    cg = np.array([r[1] for r in rows]); cv = np.array([r[2] for r in rows]); s = np.array([r[3] for r in rows])
    print(f"{'dir':4s} {'GB along':>10s} {'Vega along':>11s} {'GB rel':>7s} {'Vega rel':>8s} {'s':>8s} {'s/mean':>7s} {'shapeErr%':>9s} {'rawErr%':>8s} {'GBmax':>7s} {'Vmax':>7s}")
    for r, gr, vr, sr in zip(rows, cg / cg.mean(), cv / cv.mean(), s / s.mean()):
        print(f"{r[0]:4s} {r[1]:10.4g} {r[2]:11.4g} {gr:7.3f} {vr:8.3f} {r[3]:8.3g} {sr:7.3f} {r[4]:9.1f} {r[5]:8.1f} {r[6]:7.3g} {r[7]:7.3g}")
    dev = np.abs(cg / cg.mean() - cv / cv.mean()) / (cv / cv.mean()) * 100
    print(f"\nDirectional compliance ratio, GB vs Vega: max deviation {dev.max():.1f}%, mean {dev.mean():.1f}%")
    print(f"Scale factor s across directions: min/max = {s.min()/s.max():.3f}  (1.0 = no artificial anisotropy)")
    print("Lesion/tissue Young's modulus contrast in system: 30000/7000 = 4.29")
