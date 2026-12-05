"""Compare GB-cFEM point-indentation stiffness with the linear-FEM reference.

For each point: k_GB = (applied load, up to a global constant) / mean downward patch displacement.
ratio = k_GB / k_ref, normalized by its median. The spread of the normalized ratio across points
is the location-dependent artificial stiffness that could act as a false lesion cue.
Usage: indent_analyze.py ACCEL
"""
import sys
from pathlib import Path
import numpy as np

I = Path(__file__).resolve().parent / "data"
U = Path(__file__).resolve().parent.parent / "common"
acc = sys.argv[1] if len(sys.argv) > 1 else "50"
lines = (U / "mesh.node").read_text().split("\n")
n = int(lines[0].split()[0])
P0 = np.array([[float(x) for x in l.split()[1:4]] for l in lines[1:] if len(l.split()) >= 4 and not l.startswith("#")][:n])
mass = np.loadtxt(U / "lumped_mass_rho1000.txt")
pts = np.genfromtxt(I / "points.csv", delimiter=",", names=True)
ref = np.genfromtxt(I / "ref.csv", delimiter=",", names=True)

rows = []
for p, r in zip(pts, ref):
    k = int(p["pt"])
    d = I / f"gb_a{acc}_pt{k:02d}"
    f = next(d.glob("tetgenfem_it*_a*.csv"), None) if d.exists() else None
    if f is None:
        continue
    X = np.loadtxt(f, delimiter=",")[:n]
    patch = np.atleast_1d(np.loadtxt(I / f"patch_{k:02d}.txt", dtype=int))
    w = mass[patch]
    uy = -((X[patch, 1] - P0[patch, 1]) * w).sum() / w.sum()
    umax = np.linalg.norm(X - P0, axis=1).max()
    summ = np.genfromtxt(d / "tetgenfem_summary.csv", delimiter=",", names=True)
    drift = float(np.atleast_1d(summ["drift_last60"])[0])
    copies = np.loadtxt(d / "tetgenfem_copies.csv", dtype=int) if (d / "tetgenfem_copies.csv").exists() else None
    iface_frac = float((copies[patch] > 1).mean()) if copies is not None else np.nan
    k_gb = w.sum() / uy  # load is (mass * accel * const); const cancels after normalization
    rows.append((k, p["iface_dist"], iface_frac, len(patch), uy, umax, drift, k_gb, r["k_mass"]))

if not rows:
    sys.exit("no results yet")
R = np.array(rows)
ratio = R[:, 7] / R[:, 8]
norm = ratio / np.median(ratio)
print(f"{'pt':>3s} {'ifaceDist':>9s} {'ifaceFrac':>9s} {'nPatch':>6s} {'u_down':>8s} {'u_max':>7s} {'drift':>8s} {'k_ref':>8s} {'ratio/med':>9s}")
for row, q in zip(R, norm):
    print(f"{int(row[0]):3d} {row[1]:9.3f} {row[2]:9.2f} {int(row[3]):6d} {row[4]:8.4f} {row[5]:7.4f} {row[6]:8.2g} {row[8]:8.1f} {q:9.3f}")
print(f"\npoints={len(R)}  normalized ratio: min {norm.min():.3f}  max {norm.max():.3f}  max/min {norm.max()/norm.min():.3f}  CV {norm.std()/norm.mean()*100:.1f}%")
on = R[:, 2] > 0.5 if not np.isnan(R[:, 2]).all() else R[:, 1] < 0.12
if on.any() and (~on).any():
    print(f"interface points (n={on.sum()}): mean {norm[on].mean():.3f}   centre points (n={(~on).sum()}): mean {norm[~on].mean():.3f}")
print("Lesion/tissue Young's modulus contrast: 30000/7000 = 4.29")
