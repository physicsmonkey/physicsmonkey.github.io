#!/usr/bin/env python3
"""Figures for calculation-2 (K -> infinity saddle rates and phase boundary)."""
from __future__ import annotations

import os
from pathlib import Path

os.environ.setdefault("MPLCONFIGDIR", "/tmp/matplotlib")
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

HERE = Path(__file__).resolve().parent
OUT = HERE / "outputs"
FIG = HERE / "figures"
FIG.mkdir(exist_ok=True)

BLUE, ORANGE, AQUA = "#2a78d6", "#eb6834", "#1baf7a"
INK, INK2, GRID = "#0b0b0b", "#52514e", "#e4e3df"
plt.rcParams.update({
    "font.size": 10, "axes.edgecolor": INK2, "axes.labelcolor": INK, "text.color": INK,
    "xtick.color": INK2, "ytick.color": INK2, "axes.spines.top": False, "axes.spines.right": False,
    "axes.grid": True, "grid.color": GRID, "grid.linewidth": 0.8, "lines.linewidth": 2.0,
    "legend.frameon": False, "svg.fonttype": "none", "figure.facecolor": "white",
})


def fig_boundary():
    d = np.genfromtxt(OUT / "boundary_s1.csv", delimiter=",", names=True)
    f, ax = plt.subplots(figsize=(7.4, 4.6), constrained_layout=True)
    ax.plot(d["delta"], d["gamma_star_bare"], color=INK2, lw=1.4, ls=(0, (4, 3)), label="leading-order perturbation theory (first entry)")
    ax.plot(d["delta"], d["gamma_star_sc"], color=BLUE, label=r"$K=\infty$ saddle points")
    i = int(np.argmin(abs(d["delta"] - 1.0)))
    ax.plot([1.0], [d["gamma_star_sc"][i]], "o", color=BLUE, ms=7)
    ax.annotate(fr"$\delta=1$: {d['gamma_star_sc'][i]:.4f}", (1.0, d["gamma_star_sc"][i]), xytext=(0.18, 0.006),
                fontsize=8.5, color=INK, arrowprops=dict(arrowstyle="-", color=INK2, lw=0.8))
    ax.plot([1.0], [d["gamma_star_bare"][i]], "o", color=INK2, ms=6)
    ax.annotate(f"{d['gamma_star_bare'][i]:.4f}", (1.0, d["gamma_star_bare"][i]), xytext=(1.25, 0.13),
                fontsize=8.5, color=INK2, arrowprops=dict(arrowstyle="-", color=INK2, lw=0.8))
    ax.text(0.9, 6e-4, "connected (wormhole)\ndominates", fontsize=9.5, color=INK2, ha="center")
    ax.text(4.6, 0.6, "disconnected dominates", fontsize=9.5, color=INK2, ha="center")
    ax.set_yscale("log")
    ax.set_xlim(0, 8)
    ax.set_ylim(2e-4, 30)
    ax.set_xlabel(r"action cost per unit $K$, $\delta=\Delta I/K$")
    ax.set_ylabel(r"critical coupling $\gamma_*$")
    ax.set_title(r"Large-$K$ phase boundary at $\omega=s=1$", loc="left", fontsize=11)
    ax.legend(fontsize=8.5, loc="upper right")
    f.savefig(FIG / "phase_boundary.svg")
    plt.close(f)


def fig_f():
    d = np.genfromtxt(OUT / "rates_s1.csv", delimiter=",", names=True)
    f, ax = plt.subplots(figsize=(7.4, 4.2), constrained_layout=True)
    ax.plot(d["gamma"], d["f_bare"], color=INK2, lw=1.4, ls=(0, (4, 3)), label=r"leading-order perturbation theory, $f(c(\gamma))$")
    ax.plot(d["gamma"], d["f"], color=BLUE, label=r"$K=\infty$ saddle points, $a_2-a_1$")
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlim(1e-4, 300)
    ax.set_ylim(3e-4, 20)
    ax.set_xlabel(r"$\gamma$")
    ax.set_ylabel(r"$\lim K^{-1}\log(A_2/A_1^{\rm env})$")
    ax.set_title(r"Rate advantage of the connected weight before the action cost, $\omega=s=1$", loc="left", fontsize=11)
    ax.legend(fontsize=8.5, loc="lower left")
    f.savefig(FIG / "rate_advantage.svg")
    plt.close(f)


if __name__ == "__main__":
    fig_boundary()
    fig_f()
    print("figures written")
