"""Experiment 1 results: Table 5 (results/table5.tex, results/table5.csv) and Fig. 6 (results/fig6.pdf/png).

Error = mean nodal distance to the VegaFEM reference / mean reference nodal displacement.
Also checks that the stored 2025-12 summary files give the 17.9% in the current manuscript.
"""
import sys
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "common"))
from mesh import load_nodes, displacement  # noqa: E402

D, R = HERE / "data", HERE / "results"
R.mkdir(exist_ok=True)
ACCELS = [0.05, 0.1, 0.2]
P0 = load_nodes()
ref = {a: displacement(D / "vega" / f"vega_it40_a{a:g}.csv", P0) for a in ACCELS}
tip = int(np.argmax(np.linalg.norm(ref[ACCELS[-1]], axis=1)))

rows = []
for vc in ("on", "off"):
    summ = pd.read_csv(D / f"gb_volcorr_{vc}" / "tetgenfem_summary.csv")
    for it in (30, 150):
        for a in ACCELS:
            X = displacement(D / f"gb_volcorr_{vc}" / f"tetgenfem_it{it}_a{a:g}.csv", P0)
            G = ref[a]
            err = np.linalg.norm(X - G, axis=1).mean() / np.linalg.norm(G, axis=1).mean() * 100
            drift = float(summ[(summ.accel == a) & (summ.iters == it)].drift_last60.iloc[0])
            rows.append(dict(volume_correction=vc, iterations=it, accel=a, mean_error_pct=round(err, 2),
                             tip_disp=np.linalg.norm(X[tip]), ref_tip_disp=np.linalg.norm(G[tip]), drift_last60=drift))
T = pd.DataFrame(rows)
T.to_csv(R / "table5.csv", index=False)
print(T[["volume_correction", "iterations", "accel", "mean_error_pct", "drift_last60"]].to_string(index=False))

label = {"on": "GB-cFEM (volume correction on)", "off": "GB-cFEM (solver only)"}
tex = ["\\begin{tabular}{lcccc}", "\\hline", "Method & Coupling iter. & $a=0.05$ & $a=0.1$ & $a=0.2$ \\\\", "\\hline"]
for vc in ("on", "off"):
    for it in (30, 150):
        e = [T[(T.volume_correction == vc) & (T.iterations == it) & (T.accel == a)].mean_error_pct.iloc[0] for a in ACCELS]
        tex.append(f"{label[vc]} & {it} & " + " & ".join(f"{x:.1f}\\%" for x in e) + " \\\\")
tex += ["\\hline", "\\end{tabular}"]
(R / "table5.tex").write_text("\n".join(tex) + "\n")

plt.rcParams.update({"font.size": 15, "axes.labelsize": 15, "legend.fontsize": 12})
fig, ax = plt.subplots(figsize=(8, 5))
x = np.arange(len(ACCELS))
series = [("VegaFEM reference (static)", [np.linalg.norm(ref[a][tip]) for a in ACCELS], "#5f5e5a"),
          ("GB-cFEM, volume correction on (30 iter.)",
           [T[(T.volume_correction == "on") & (T.iterations == 30) & (T.accel == a)].tip_disp.iloc[0] for a in ACCELS], "#2a78d6"),
          ("GB-cFEM, solver only (30 iter.)",
           [T[(T.volume_correction == "off") & (T.iterations == 30) & (T.accel == a)].tip_disp.iloc[0] for a in ACCELS], "#eb6834")]
w = 0.8 / len(series)
for k, (name, vals, col) in enumerate(series):
    ax.bar(x + (k - (len(series) - 1) / 2) * w, vals, w - 0.02, label=name, color=col, edgecolor="white")
ax.set_xticks(x, [f"{a:g}" for a in ACCELS])
ax.set_xlabel("Body-force acceleration $a$ (model units/s$^2$)")
ax.set_ylabel("Displacement of most-displaced node\n(model units)")
ax.grid(axis="y", color="#e0dfda"); ax.set_axisbelow(True)
for s in ("top", "right"):
    ax.spines[s].set_visible(False)
ax.legend(frameon=False, loc="upper left")
fig.tight_layout()
for ext in ("pdf", "png"):
    fig.savefig(R / f"fig6.{ext}", dpi=220)

# Stored 2025-12 summary files behind the current manuscript (Table 5: 17.9%, 52.7%, 42.9%).
P = D / "previous_runs_2025-12" / "table5_source"
ours = pd.read_csv(P / "proposed_20251218_002006_sweep_summary.csv")
xpbd = pd.read_csv(P / "xpbd_20251220_032312_sweep_summary.csv")
vega = pd.read_csv(P / "vega_20251221_010234_sweep_summary.csv").query("runType == 'reference'")
e = {"proposed": [], "xpbd_fast": [], "xpbd_ref": []}
for a in (800, 1500, 2000):
    v = vega[vega.accel == a].targetDisplacementRef.iloc[0]
    e["proposed"].append(abs(ours[ours.pull_accel == a].target_disp_fast.iloc[0] - v) / v * 100)
    e["xpbd_fast"].append(abs(xpbd[xpbd.pull_accel == a].target_disp_fast.iloc[0] - v) / v * 100)
    e["xpbd_ref"].append(abs(xpbd[xpbd.pull_accel == a].target_disp_reference.iloc[0] - v) / v * 100)
print("\nStored 2025-12 files, mean error over loads 800/1500/2000: " +
      ", ".join(f"{k} {np.mean(v):.1f}%" for k, v in e.items()))
