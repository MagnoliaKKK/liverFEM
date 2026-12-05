"""Lesion contrast in GB-cFEM vs linear-FEM reference, at the same pressing points."""
from pathlib import Path
import numpy as np

L = Path(__file__).resolve().parent / "data"
U = Path(__file__).resolve().parent.parent / "common"
lines = (U / "mesh.node").read_text().split("\n")
n = int(lines[0].split()[0])
P0 = np.array([[float(x) for x in l.split()[1:4]] for l in lines[1:] if len(l.split()) >= 4 and not l.startswith("#")][:n])
mass = np.loadtxt(U / "lumped_mass_rho1000.txt")
pts = np.genfromtxt(L / "points.csv", delimiter=",", names=True, dtype=None, encoding=None)
ref = np.genfromtxt(L / "ref.csv", delimiter=",", names=True, dtype=None, encoding=None)

def k_gb(state, pid):
    d = L / f"gb_{state}_pt{pid:02d}"
    f = next(d.glob("tetgenfem_it*_a*.csv"), None) if d.exists() else None
    if f is None:
        return np.nan
    X = np.loadtxt(f, delimiter=",")[:n]
    patch = np.atleast_1d(np.loadtxt(L / f"patch_{pid:02d}.txt", dtype=int))
    w = mass[patch]
    return w.sum() / (-((X[patch, 1] - P0[patch, 1]) * w).sum() / w.sum())

print(f"{'id':>3s} {'preset':>6s} {'role':>7s} {'ref on/off':>10s} {'GB on/off':>10s} {'GB/ref (off)':>12s}")
for p, r in zip(pts, ref):
    on, off = k_gb("on", int(p["id"])), k_gb("off", int(p["id"]))
    print(f"{int(p['id']):3d} {int(p['mode']):6d} {p['role']:>7s} {r['on_over_off']:10.3f} {on/off:10.3f} {off/r['k_off']:12.4g}")
