#!/usr/bin/env python3
"""Figures for calculation-1 (exact finite-K numerics vs. K -> infinity saddles)."""
from __future__ import annotations

import math
import os
from pathlib import Path

os.environ.setdefault("MPLCONFIGDIR", "/tmp/matplotlib")
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.interpolate import CubicSpline

from analyze import DELTA, analyse, load_rates, load_scan

HERE = Path(__file__).resolve().parent
OUT = HERE / "outputs"
FIG = HERE / "figures"
FIG.mkdir(exist_ok=True)

BLUE, ORANGE, AQUA = "#2a78d6", "#eb6834", "#1baf7a"   # categorical slots 1-3
INK, INK2, GRID = "#0b0b0b", "#52514e", "#e4e3df"
plt.rcParams.update({
    "font.size": 10, "axes.edgecolor": INK2, "axes.labelcolor": INK, "text.color": INK,
    "xtick.color": INK2, "ytick.color": INK2, "axes.spines.top": False, "axes.spines.right": False,
    "axes.grid": True, "grid.color": GRID, "grid.linewidth": 0.8, "lines.linewidth": 2.0,
    "legend.frameon": False, "svg.fonttype": "none", "figure.facecolor": "white",
})


def fig_rates(rates, K=60):
    g, sg, lb, la = load_scan(OUT / f"scan_s1_K{K}.csv")
    x = np.log(g)
    f, ax = plt.subplots(figsize=(7.4, 4.6), constrained_layout=True)
    ax.plot(g, 2 * lb / K, color=BLUE, lw=1.2, label=fr"disconnected $A_1$, exact $K={K}$")
    ax.plot(g, rates["a1"](x), color=BLUE, lw=2.4, alpha=0.45, label=r"disconnected, $K=\infty$ saddle envelope $a_1$")
    ax.plot(g, la / K - DELTA, color=ORANGE, lw=1.2, label=fr"connected $A_2e^{{-K\delta}}$, exact $K={K}$")
    ax.plot(g, rates["a2"](x) - DELTA, color=ORANGE, lw=2.4, alpha=0.45, label=r"connected, $K=\infty$ saddle $a_2-\delta$")
    ax.plot(g, rates["a1_bare"](x), color=INK2, lw=1.2, ls=(0, (4, 3)), label="leading-order perturbation theory (both)")
    ax.plot(g, rates["a2_bare"](x) - DELTA, color=INK2, lw=1.2, ls=(0, (4, 3)))
    ax.set_xscale("log")
    ax.set_xlim(g[0], g[-1])
    ax.set_ylim(-13.5, -2.5)
    ax.set_xlabel(r"$\gamma$")
    ax.set_ylabel(r"$K^{-1}\log\,(\mathrm{weight}/(4K)!)$")
    ax.set_title(r"Competing weights at $\omega=s=\delta=1$", loc="left", fontsize=11)
    ax.legend(fontsize=8.5, loc="lower right")
    f.savefig(FIG / "rates_exact_vs_saddle.svg")
    plt.close(f)


def fig_flat(rates, K=40):
    g, sg, lb, la = load_scan(OUT / f"scan_s1_K{K}.csv")
    row, zrows, aux = analyse(K, g, sg, lb, la, rates)
    f, ax = plt.subplots(figsize=(7.4, 3.9), constrained_layout=True)
    R = np.sqrt(aux["R2"])
    ax.plot(g, R, color=INK2, lw=1.0, label=r"$\pm R$ (quadrature envelope)")
    ax.plot(g, -R, color=INK2, lw=1.0)
    ax.plot(g, aux["r"], color=BLUE, label=r"$r=b\,e^{-Ka_1(\gamma)/2}$ (exact $b$, saddle $a_1$)")
    ax.axhline(0, color=INK2, lw=0.8)
    ax.set_xscale("log")
    ax.set_xlim(g[0], g[-1])
    ax.set_xlabel(r"$\gamma$")
    ax.set_ylabel(r"flattened amplitude $r$")
    ax.set_title(fr"Disconnected amplitude with its $K=\infty$ envelope divided out, $K={K}$", loc="left", fontsize=11)
    ax.legend(fontsize=8.5, loc="upper right", ncol=2)
    f.savefig(FIG / "flattened_amplitude.svg")
    plt.close(f)


def fig_crossover():
    d = np.genfromtxt(OUT / "crossover_vs_K.csv", delimiter=",", names=True)
    K = d["K"]
    g_inf = d["gamma_inf_sc"][0]
    f, ax = plt.subplots(figsize=(7.4, 4.4), constrained_layout=True)
    ax.axhline(0.06541110658, color=INK2, lw=1.2, ls=(0, (4, 3)))
    ax.text(0.101, 0.0660, "leading-order perturbative value 0.0654", color=INK2, fontsize=8.5, ha="right", va="bottom")
    ax.axhline(g_inf, color=INK, lw=1.2)
    ax.text(0.101, g_inf - 0.0006, fr"$K=\infty$ saddle value {g_inf:.4f}", color=INK, fontsize=8.5, ha="right", va="top")
    ax.plot(1 / K, d["gamma_peak_env"], "o-", color=ORANGE, ms=5, lw=1.4, label="envelope through local maxima (method of the first entry)")
    ax.plot(1 / K, d["gamma_quad"], "o-", color=BLUE, ms=5, lw=1.4, label="quadrature envelope")
    ax.plot([0], [g_inf], "D", color=INK, ms=6, clip_on=False)
    ax.set_xlim(0, 0.103)
    ax.set_ylim(0.026, 0.069)
    ax.set_xlabel(r"$1/K$")
    ax.set_ylabel(r"crossover $\gamma_*(K)$")
    ax.set_title(r"Finite-$K$ crossover from exact arithmetic, $\omega=s=\delta=1$", loc="left", fontsize=11)
    ax.legend(fontsize=8.5, loc="center right")
    f.savefig(FIG / "crossover_vs_K.svg")
    plt.close(f)


if __name__ == "__main__":
    rates = load_rates()
    fig_rates(rates)
    fig_flat(rates)
    fig_crossover()
    print("figures written")
