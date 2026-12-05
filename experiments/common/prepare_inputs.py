import numpy as np, shutil, json, sys
from pathlib import Path
here = Path(__file__).parent
src = here.parent.parent / "TetgenFEM/out/tetgenfem_exports"
if not (here/"mesh.node").exists():
    shutil.copy(src/"latest.node", here/"mesh.node")
    shutil.copy(src/"latest.ele", here/"mesh.ele")
L = (here/"mesh.node").read_text().split("\n")
n = int(L[0].split()[0])
P = np.array([[float(x) for x in l.split()[1:4]] for l in L[1:] if len(l.split()) >= 4 and not l.startswith("#")][:n])
E = np.array([[int(x) - 1 for x in l.split()[1:5]] for l in (here/"mesh.ele").read_text().split("\n")[1:] if len(l.split()) >= 5 and not l.startswith("#")])
c = P - P.mean(0)
w, U = np.linalg.eigh(c.T @ c / n)
axis_long, axis_load = U[:, 2], U[:, 0]
proj = c @ axis_long
frac = 0.10
anchors = np.where(proj <= proj.min() + frac * (proj.max() - proj.min()))[0]
np.savetxt(here/"anchors.txt", anchors, fmt="%d")
np.savetxt(here/"load_dir.txt", axis_load[None, :], fmt="%.9f")
vol = np.abs(np.linalg.det(np.stack([P[E[:,1]]-P[E[:,0]], P[E[:,2]]-P[E[:,0]], P[E[:,3]]-P[E[:,0]]], axis=1))) / 6
rho = 1.0
mass = np.zeros(n)
for k in range(4):
    np.add.at(mass, E[:, k], rho * vol / 4)
np.savetxt(here/"lumped_mass.txt", mass, fmt="%.9g")
extent = float(proj.max() - proj.min())
with open(here/"liver_unified.veg", "w") as f:
    f.write("*VERTICES\n%d 3 0 0\n" % n)
    for i, p in enumerate(P): f.write("%d %.17g %.17g %.17g\n" % (i + 1, *p))
    f.write("\n*ELEMENTS\nTET\n%d 4 0\n" % len(E))
    for i, e in enumerate(E): f.write("%d %d %d %d %d\n" % (i + 1, *(e + 1)))
    f.write("\n*MATERIAL defaultMaterial\nENU, %g, 7000, 0.49\n\n*REGION\nallElements, defaultMaterial\n" % rho)
with open(here/"liver_unified.fixed.bou", "w") as f:
    f.write("%d\n" % len(anchors))
    a = [str(i + 1) for i in anchors]
    for i in range(0, len(a), 8): f.write(",".join(a[i:i+8]) + "\n")
print("n", n, "tets", len(E), "volume", vol.sum(), "anchors", len(anchors), "extent_long", extent,
      "spans", [float(np.ptp(c @ U[:, k])) for k in range(3)], "load_dir", axis_load)
