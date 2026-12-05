"""Shared helpers for the analysis scripts: repository paths and the liver mesh."""
from pathlib import Path
import numpy as np

COMMON = Path(__file__).resolve().parent
REPO = COMMON.parent.parent


def load_nodes():
    lines = (COMMON / "mesh.node").read_text().split("\n")
    n = int(lines[0].split()[0])
    return np.array([[float(x) for x in l.split()[1:4]] for l in lines[1:]
                     if len(l.split()) >= 4 and not l.startswith("#")][:n])


def load_tets():
    lines = (COMMON / "mesh.ele").read_text().split("\n")
    t = np.array([[int(x) for x in l.split()[1:5]] for l in lines[1:] if len(l.split()) >= 5 and not l.startswith("#")])
    return t - t.min()


def displacement(csv_file, rest):
    return np.loadtxt(csv_file, delimiter=",")[: len(rest)] - rest


def mass(name="mass_rho200.txt"):
    return np.loadtxt(COMMON / name)
