"""Experiment 2 results: volume deviation |V/V0 - 1| of GB-cFEM configurations A-D, next to the
2026-10-13 runs of GB-cFEM, VegaFEM and XPBD used in the current manuscript. Writes results/table6.csv.
"""
import glob
from pathlib import Path
import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
D, P = HERE / "data", HERE / "data" / "paper_runs_2026-10-13"
NAMES = {"A": "volume correction on, springs on (system)", "B": "springs off", "C": "volume correction off",
         "D": "both off (solver only)"}


def stats(r):
    dev = np.abs(r - 1.0) * 100
    return dev.max(), dev.mean(), r[-1]


rows = []
for nu in (0.28, 0.49):
    tag = f"0{int(round(nu * 100))}"
    for cfg in "ABCD":
        f = D / f"{cfg}_nu{tag}" / "experiment2_volume.csv"
        if f.exists():
            rows.append((f"GB-cFEM {cfg}: {NAMES[cfg]}", nu, *stats(pd.read_csv(f)["volume_ratio"].to_numpy())))
    rows.append(("2026-10-13 GB-cFEM (manuscript)", nu,
                 *stats(pd.read_csv(P / f"proposed_nu{tag}" / "experiment2_volume.csv")["volume_ratio"].to_numpy())))
    v = pd.read_csv(glob.glob(str(P / f"vega_nu{tag}" / "*_volume.csv"))[0])
    rows.append(("2026-10-13 VegaFEM (manuscript)", nu,
                 *stats(v[np.isclose(v["nu"], nu) & (v["step"] >= 120)]["volume_ratio"].to_numpy())))
    x = pd.read_csv(P / "xpbd_nu028_nu049" / "experiment2_volume.csv")
    rows.append(("2026-10-13 XPBD (manuscript)", nu, *stats(x[np.isclose(x["poisson"], nu)]["volume_ratio"].to_numpy())))

T = pd.DataFrame(rows, columns=["run", "nu", "max_dev_pct", "mean_dev_pct", "final_V_over_V0"]).round(3)
(HERE / "results").mkdir(exist_ok=True)
T.to_csv(HERE / "results" / "table6.csv", index=False)
print(T.to_string(index=False))
