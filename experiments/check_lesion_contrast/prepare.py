"""Lesion indentation setup: points above each lesion preset and nearby normal tissue,
plus linear-FEM reference stiffness with and without the lesion (E=30000 in lesion groups).
Outputs in pilot/lesion/: points.csv, patch_<id>.txt, ref.csv
"""
from pathlib import Path
import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as sla

HERE = Path(__file__).parent
U = Path(__file__).resolve().parent.parent / "common"
OUT = HERE / "data"
E0, E_LES, NU, PATCH_R, GRID = 7000.0, 30000.0, 0.49, 0.08, (8, 6, 6)

lines = (U / "mesh.node").read_text().split("\n")
n = int(lines[0].split()[0])
P = np.array([[float(x) for x in l.split()[1:4]] for l in lines[1:] if len(l.split()) >= 4 and not l.startswith("#")][:n])
GT = np.loadtxt(OUT / "probe/tetgenfem_tets.csv", delimiter=",", dtype=int)  # GB-cFEM group, 4 canonical ids
T, gid = GT[:, 1:], GT[:, 0]
mass = np.loadtxt(U / "lumped_mass_rho1000.txt")
anchors = np.loadtxt(HERE.parent / "check_indentation/data/anchors_bottom.txt", dtype=int)

cnt = np.zeros(n, int)
for g in np.unique(gid):
    cnt[np.unique(T[gid == g])] += 1
gb_copies = np.loadtxt(OUT / "probe/tetgenfem_copies.csv", dtype=int)[:n]
print("group-copy agreement with GB-cFEM:", (cnt == gb_copies).mean())

# Surface and normals.
faces = np.concatenate([T[:, [0, 1, 2]], T[:, [0, 1, 3]], T[:, [0, 2, 3]], T[:, [1, 2, 3]]])
opp = np.concatenate([T[:, 3], T[:, 2], T[:, 1], T[:, 0]])
_, inv, fc = np.unique(np.sort(faces, axis=1), axis=0, return_inverse=True, return_counts=True)
bnd = fc[inv] == 1
bf, bo = faces[bnd], opp[bnd]
nrm = np.cross(P[bf[:, 1]] - P[bf[:, 0]], P[bf[:, 2]] - P[bf[:, 0]])
nrm[((P[bo] - P[bf[:, 0]]) * nrm).sum(1) > 0] *= -1
vn = np.zeros_like(P)
for k in range(3):
    np.add.at(vn, bf[:, k], nrm)
surf = np.unique(bf)
vn[surf] /= np.linalg.norm(vn[surf], axis=1, keepdims=True)
top = np.array([i for i in surf if vn[i, 1] > 0.5])

def stiffness(Evec):
    lamf = NU / ((1 + NU) * (1 - 2 * NU)); muf = 1 / (2 * (1 + NU))
    rows, cols, vals = [], [], []
    for t, E in zip(T, Evec):
        J = np.hstack([np.ones((4, 1)), P[t]]); vol = abs(np.linalg.det(J)) / 6
        g = np.linalg.inv(J)[1:, :]
        B = np.zeros((6, 12))
        for a in range(4):
            gx, gy, gz = g[:, a]
            B[0, 3*a] = gx; B[1, 3*a+1] = gy; B[2, 3*a+2] = gz
            B[3, 3*a] = gy; B[3, 3*a+1] = gx; B[4, 3*a+1] = gz; B[4, 3*a+2] = gy; B[5, 3*a] = gz; B[5, 3*a+2] = gx
        D = np.zeros((6, 6)); D[:3, :3] = E * lamf
        for i in range(3): D[i, i] += 2 * E * muf; D[3 + i, 3 + i] = E * muf
        idx = (3 * t[:, None] + np.arange(3)).ravel()
        rows += list(np.repeat(idx, 12)); cols += list(np.tile(idx, 12)); vals += list((vol * B.T @ D @ B).ravel())
    K = sp.csr_matrix((vals, (rows, cols)), shape=(3 * n, 3 * n))
    free = np.ones(3 * n, bool)
    for a in anchors: free[3*a:3*a+3] = False
    return sla.splu(K[free][:, free].tocsc()), free

def k_point(lu, free, patch):
    w = mass[patch]
    F = np.zeros(3 * n); F[3 * patch + 1] = -w
    u = np.zeros(3 * n); u[free] = lu.solve(F[free])
    return w.sum() / (-(u.reshape(-1, 3)[patch, 1] * w).sum() / w.sum())

lu0, free = stiffness(np.full(len(T), E0))
pts_f = open(OUT / "points.csv", "w"); ref_f = open(OUT / "ref.csv", "w")
pts_f.write("id,mode,role,vertex,x,y,z,depth_to_lesion,npatch\n")
ref_f.write("id,mode,role,k_off,k_on,on_over_off\n")
pid = 0
for mode in (1, 2, 3):
    les_groups = set(int(l.split()[0]) for l in open(OUT / f"groups_mode{mode}.txt") if l.strip())
    les_tet = np.array([g in les_groups for g in gid])
    les_v = np.unique(T[les_tet])
    lu1, _ = stiffness(np.where(les_tet, E_LES, E0))
    cxz = P[les_v][:, [0, 2]].mean(0)
    dxz = np.linalg.norm(P[top][:, [0, 2]] - cxz, axis=1)
    centre = top[np.argmin(dxz)]
    ring_cand = top[(dxz > 0.25) & (dxz < 0.45)]
    ring = []
    for ang in np.linspace(0, 2 * np.pi, 4, endpoint=False):  # one point per quadrant
        dirv = np.array([np.cos(ang), np.sin(ang)])
        proj = (P[ring_cand][:, [0, 2]] - cxz) @ dirv
        if (proj > 0).any():
            ring.append(ring_cand[np.argmax(proj * (proj > 0) - np.abs((P[ring_cand][:, [0, 2]] - cxz) @ np.array([-dirv[1], dirv[0]])))])
    for role, v in [("lesion", centre)] + [("normal", r) for r in dict.fromkeys(ring)]:
        patch = np.array([j for j in surf if np.linalg.norm(P[j] - P[v]) <= PATCH_R])
        np.savetxt(OUT / f"patch_{pid:02d}.txt", patch, fmt="%d")
        depth = np.linalg.norm(P[les_v] - P[v], axis=1).min()
        k0, k1 = k_point(lu0, free, patch), k_point(lu1, free, patch)
        pts_f.write(f"{pid},{mode},{role},{v},{P[v,0]:.5f},{P[v,1]:.5f},{P[v,2]:.5f},{depth:.4f},{len(patch)}\n")
        ref_f.write(f"{pid},{mode},{role},{k0:.6g},{k1:.6g},{k1/k0:.4f}\n")
        pid += 1
pts_f.close(); ref_f.close()
print(open(OUT / "points.csv").read()); print(open(OUT / "ref.csv").read())
