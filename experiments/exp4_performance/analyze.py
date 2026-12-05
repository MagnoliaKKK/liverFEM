"""Performance results: Table 7 (results/table7.tex) and Fig. 9 (results/fig9.pdf/png), plus the profile summary.

- GB-cFEM: scalability benchmark, 10 threads, 10 and 30 coupling iterations (data/scalability_*iter).
- XPBD (FEM-based): measured per-step time on the 20,061-tet mesh (data/xpbd_step_time).
- VegaFEM: 2025-12 benchmark data (data/previous_runs_2025-12).
All values are measured; nothing is estimated or scaled.
"""
import csv
import glob
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

H = Path(__file__).resolve().parent
D, R = H / "data", H / "results"
R.mkdir(exist_ok=True)


def rows(path):
    with open(path) as f:
        return list(csv.DictReader(f))


gb = {}
for it in (10, 30):
    seen = {}
    for r in rows(D / f"scalability_{it}iter" / "experiment4_performance.csv"):
        if int(r["threads"]) == 10:
            seen[int(r["tet_count"])] = float(r["fps"])  # duplicate meshes collapse to one point
    gb[it] = sorted(seen.items())

xpbd = {}
xs = D / "xpbd_step_time" / "xpbd_summary.csv"
if xs.exists():
    for r in rows(xs):
        xpbd.setdefault(int(float(r["substeps"])), []).append(float(r["median_ms"]))
xpbd = {s: 1000.0 / (sum(v) / len(v)) for s, v in xpbd.items()}

vega = {}
for f in glob.glob(str(D / "previous_runs_2025-12" / "VegaFEM_*" / "*_performance.csv")):
    for r in rows(f):
        n, fps = int(r["numElements"]), float(r["avgFPS"])
        vega[n] = max(fps, vega.get(n, 0.0))
vega = sorted(vega.items())

print("GB-cFEM (10 threads)")
for it in (10, 30):
    print(f"  {it} coupling iterations: " + ", ".join(f"{n:,} tets {fps:.1f} FPS" for n, fps in gb[it]))
print("XPBD (FEM-based, 20,061 tets): " + ", ".join(f"{s} substeps {fps:.1f} FPS" for s, fps in sorted(xpbd.items())))
print("VegaFEM (2025-12 data): " + ", ".join(f"{n:,} tets {fps:.2f} FPS" for n, fps in vega))

tex = ["\\begin{tabular}{lccc}", "\\hline", "Method & Setting & Mesh (tets) & FPS \\\\", "\\hline"]
for it in (10, 30):
    for n, fps in gb[it]:
        tex.append(f"GB-cFEM & {it} iter., 10 threads & {n:,} & {fps:.1f} \\\\")
for s, fps in sorted(xpbd.items()):
    tex.append(f"XPBD (FEM-based) & {s} substeps & 20,061 & {fps:.1f} \\\\")
for n, fps in vega:
    tex.append(f"VegaFEM & implicit BE & {n:,} & {fps:.2f} \\\\")
tex += ["\\hline", "\\end{tabular}"]
(R / "table7.tex").write_text("\n".join(tex) + "\n")

plt.rcParams.update({"font.size": 15, "axes.labelsize": 15, "legend.fontsize": 12})
fig, ax = plt.subplots(figsize=(8, 5.2))
style = {10: ("#2a78d6", "o"), 30: ("#1c5cab", "s")}
for it in (10, 30):
    x, y = zip(*gb[it])
    ax.plot(x, y, marker=style[it][1], color=style[it][0], linewidth=2, markersize=8, label=f"GB-cFEM, {it} coupling iter. (10 threads)")
xcol = {5: "#eb6834", 20: "#e87ba4", 50: "#eda100"}
for s, fps in sorted(xpbd.items()):
    ax.plot([20061], [fps], marker="^", color=xcol.get(s, "#eb6834"), markersize=10, linestyle="none", label=f"XPBD (FEM-based), {s} substeps")
if vega:
    x, y = zip(*vega)
    ax.plot(x, y, marker="D", color="#5f5e5a", linewidth=2, markersize=8, label="VegaFEM (2025-12 data)")
ax.set_yscale("log")
ax.set_xlabel("Number of tetrahedra")
ax.set_ylabel("Frames per second (log scale)")
ax.grid(True, which="both", color="#e0dfda", linewidth=0.7)
for s in ("top", "right"):
    ax.spines[s].set_visible(False)
ax.legend(frameon=False, loc="upper right")
fig.tight_layout()
for ext in ("png", "pdf"):
    fig.savefig(R / f"fig9.{ext}", dpi=220)

# Profile summary (6,000 frames).
log = (D / "profile_6000frames.log").read_text().splitlines()
i = next(k for k, l in enumerate(log) if l.startswith("[PipelineProfile] samples="))
print("\n" + "\n".join(log[i:i + 8]))
