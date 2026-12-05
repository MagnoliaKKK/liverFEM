"""Point-indentation test setup and linear-FEM reference.

Bottom of the liver is fixed (resting on a table). At each test point on the top surface a
small patch of surface vertices is pushed down (-y). The reference is a static linear FEM
(same mesh, E=7000, nu=0.49, lumped masses), solved once per point.
Outputs in pilot/indent/: anchors_bottom.txt, points.csv, patch_XX.txt, ref.csv
"""
from pathlib import Path
import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as sla

U = Path(__file__).resolve().parent.parent / "common"
OUT = Path(__file__).resolve().parent / "data"
OUT.mkdir(exist_ok=True)
E_MOD, NU = 7000.0, 0.49
BOTTOM_FRAC, PATCH_R, NPTS = 0.15, 0.08, 25
GRID = (8, 6, 6)  # GB-cFEM group grid (groupNumX/Y/Z)

lines = (U / "mesh.node").read_text().split("\n")
n = int(lines[0].split()[0])
P = np.array([[float(x) for x in l.split()[1:4]] for l in lines[1:] if len(l.split()) >= 4 and not l.startswith("#")][:n])
el = (U / "mesh.ele").read_text().split("\n")
T = np.array([[int(x) for x in l.split()[1:5]] for l in el[1:] if len(l.split()) >= 5 and not l.startswith("#")])
T = T - T.min()  # 0-based
mass = np.loadtxt(U / "lumped_mass_rho1000.txt")

# Surface vertices and outward normals from boundary faces.
faces = np.concatenate([T[:, [0, 1, 2]], T[:, [0, 1, 3]], T[:, [0, 2, 3]], T[:, [1, 2, 3]]])
opp = np.concatenate([T[:, 3], T[:, 2], T[:, 1], T[:, 0]])
key = np.sort(faces, axis=1)
_, inv, cnt = np.unique(key, axis=0, return_inverse=True, return_counts=True)
bnd = cnt[inv] == 1
bf, bo = faces[bnd], opp[bnd]
nrm = np.cross(P[bf[:, 1]] - P[bf[:, 0]], P[bf[:, 2]] - P[bf[:, 0]])
flip = ((P[bo] - P[bf[:, 0]]) * nrm).sum(1) > 0
nrm[flip] *= -1
vn = np.zeros_like(P)
for k in range(3):
    np.add.at(vn, bf[:, k], nrm)
surf = np.unique(bf)
vn[surf] /= np.linalg.norm(vn[surf], axis=1, keepdims=True)

ymin, ymax = P[:, 1].min(), P[:, 1].max()
anchors = np.where(P[:, 1] <= ymin + BOTTOM_FRAC * (ymax - ymin))[0]
np.savetxt(OUT / "anchors_bottom.txt", anchors, fmt="%d")

# Group interfaces of the axis-aligned GB-cFEM grid (by bounding box), for selecting points.
lo, hi = P.min(0), P.max(0)
cell = (hi - lo) / np.array(GRID)
def iface_dist(p):  # distance to nearest internal grid plane in x and z, in cell units (0 = on plane, 0.5 = centre)
    f = (p - lo) / cell
    d = np.abs(f - np.round(f))
    return min(d[0], d[2])

top = [i for i in surf if vn[i, 1] > 0.75 and P[i, 1] > ymin + 0.5 * (ymax - ymin)]
# Half the points near interfaces, half near group centres; spread with farthest-point sampling.
near = [i for i in top if iface_dist(P[i]) < 0.12]
far = [i for i in top if iface_dist(P[i]) > 0.35]
def fps(cands, k, chosen):
    cands = list(cands); out = []
    for _ in range(k):
        ref = P[chosen + out] if chosen + out else P[[cands[0]]]
        dmin = np.min(np.linalg.norm(P[cands][:, None, :] - ref[None, :, :], axis=2), axis=1)
        out.append(cands[int(np.argmax(dmin))])
    return out
pts = fps(far, NPTS // 2, [])
pts += fps(near, NPTS - len(pts), pts)

# Linear FEM stiffness.
lam = E_MOD * NU / ((1 + NU) * (1 - 2 * NU)); mu = E_MOD / (2 * (1 + NU))
D = np.zeros((6, 6)); D[:3, :3] = lam
for i in range(3): D[i, i] += 2 * mu; D[3 + i, 3 + i] = mu
rows, cols, vals = [], [], []
for t in T:
    J = np.hstack([np.ones((4, 1)), P[t]]); vol = abs(np.linalg.det(J)) / 6
    g = np.linalg.inv(J)[1:, :]
    B = np.zeros((6, 12))
    for a in range(4):
        gx, gy, gz = g[:, a]
        B[0, 3*a] = gx; B[1, 3*a+1] = gy; B[2, 3*a+2] = gz
        B[3, 3*a] = gy; B[3, 3*a+1] = gx; B[4, 3*a+1] = gz; B[4, 3*a+2] = gy; B[5, 3*a] = gz; B[5, 3*a+2] = gx
    idx = (3 * t[:, None] + np.arange(3)).ravel()
    rows += list(np.repeat(idx, 12)); cols += list(np.tile(idx, 12)); vals += list((vol * B.T @ D @ B).ravel())
K = sp.csr_matrix((vals, (rows, cols)), shape=(3 * n, 3 * n))
free = np.ones(3 * n, bool)
for a in anchors: free[3*a:3*a+3] = False
lu = sla.splu(K[free][:, free].tocsc())

with open(OUT / "points.csv", "w") as f, open(OUT / "ref.csv", "w") as r:
    f.write("pt,vertex,x,y,z,iface_dist,npatch\n")
    r.write("pt,force_mass,force_unit,u_mass,u_unit,k_mass,k_unit\n")
    for k, i in enumerate(pts):
        patch = np.array([j for j in surf if np.linalg.norm(P[j] - P[i]) <= PATCH_R])
        np.savetxt(OUT / f"patch_{k:02d}.txt", patch, fmt="%d")
        f.write(f"{k},{i},{P[i,0]:.6f},{P[i,1]:.6f},{P[i,2]:.6f},{iface_dist(P[i]):.3f},{len(patch)}\n")
        res = []
        for w in (mass[patch], np.ones(len(patch))):  # mass-weighted load, and uniform load
            F = np.zeros(3 * n); F[3 * patch + 1] = -w
            u = np.zeros(3 * n); u[free] = lu.solve(F[free])
            uy = -(u.reshape(-1, 3)[patch, 1] * w).sum() / w.sum()  # load-weighted mean downward displacement
            res.append((w.sum(), uy))
        (fm, um), (fu, uu) = res
        r.write(f"{k},{fm:.6g},{fu:.6g},{um:.6g},{uu:.6g},{fm/um:.6g},{fu/uu:.6g}\n")
print("anchors", len(anchors), "top candidates", len(top), "near", len(near), "far", len(far), "points", len(pts))
print(open(OUT / "points.csv").read())
print(open(OUT / "ref.csv").read())
