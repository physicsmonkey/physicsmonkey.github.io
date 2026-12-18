#!/usr/bin/env python3
r"""The saddle branch at strong coupling, gamma up to 3e5 (omega = s = 1).

Added in response to the GPT-6 report of 2026-12-18, which continued the
branch from gamma = 300 to 10^4 and gave the identity

    d(gamma f)/d gamma = 4 log( |zeta_d|^2 / |zeta_c|^2 ),

with zeta_d, zeta_c the initial values beta(0) of the disconnected and the
connected solution.  The boundary at fixed g and Delta I is
gamma f(gamma) = g Delta I, so the question is whether gamma f keeps growing.

This script

  * continues both collocation solutions from gamma = 0.01 to 3e5;
  * checks the identity against a finite difference of gamma f along the path
    (the two sides come from different parts of the solution: the action and
    the initial data);
  * repeats the run at a looser collocation tolerance to estimate the error;
  * fits the tail to gamma f = F_inf - c gamma^(-p) on several windows.

Writes outputs/strong_coupling_s1.csv.  Only the branch connected to
perturbation theory is followed; its dominance at these couplings is not
tested.
"""
from __future__ import annotations

import csv
import math
from pathlib import Path

import numpy as np
from scipy.optimize import least_squares

import saddles

OUT = Path(__file__).resolve().parent / "outputs"
OUT.mkdir(exist_ok=True)

G_LO, G_HI, PER_DECADE = 1e-2, 3e5, 20


def run(tol, s=1.0):
    saddles.BVP_TOL = tol
    # PER_DECADE points per decade, so that powers of ten are on the grid, then G_HI itself
    n = int(math.floor(PER_DECADE * math.log10(G_HI / G_LO) + 1e-9))
    gs = [G_LO * 10.0 ** (k / PER_DECADE) for k in range(n + 1)]
    if gs[-1] < G_HI * (1.0 - 1e-12):
        gs.append(G_HI)
    res, _ = saddles.continuation_bvp(gs, s)
    rows = []
    for g, d, c in res:
        f = c["a2"] - d["a1"]
        slope = 4.0 * math.log(abs(d["zeta"]) ** 2 / abs(c["zeta"]) ** 2)
        rows.append(dict(gamma=g, a1=d["a1"], a2=c["a2"], f=f, gamma_f=g * f,
                         dgf_dgamma_identity=slope, gamma_dgf_dgamma=g * slope,
                         rho=c["rho"], gamma_rho=g * c["rho"]))
    return rows


def tail_fit(lg, gf, lo):
    m = lg >= math.log(lo)
    x, y = lg[m], gf[m]
    r = least_squares(lambda p: p[0] - p[1] * np.exp(-p[2] * x) - y, [0.14, 0.05, 0.2], xtol=1e-15, ftol=1e-15)
    return r.x, float(np.max(np.abs(r.fun)))


def main():
    rows = run(1e-9)
    loose = run(1e-8)
    with open(OUT / "strong_coupling_s1.csv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
        w.writeheader()
        for r in rows:
            w.writerow({k: repr(float(v)) for k, v in r.items()})

    g = np.array([r["gamma"] for r in rows])
    f = np.array([r["f"] for r in rows])
    gf = g * f
    gD = np.array([r["gamma_dgf_dgamma"] for r in rows])
    lg = np.log(g)
    print(f"f decreasing along the path: {bool(np.all(np.diff(f) < 0))};  gamma f increasing: {bool(np.all(np.diff(gf) > 0))}")
    print(f"f at the upper end: {f[-1]:.3e}")

    fd = np.gradient(gf, lg)
    rel = (np.abs(fd - gD) / gD)[1:-2]          # interior points of the uniform part of the grid
    print(f"identity against finite difference of gamma f: max relative difference {rel.max():.1e}")
    d_gf = np.abs(gf - np.array([r["gamma_f"] for r in loose]))
    d_gD = np.abs(gD - np.array([r["gamma_dgf_dgamma"] for r in loose])) / gD
    print(f"tolerance 1e-9 against 1e-8: max |change in gamma f| {d_gf.max():.1e}, max relative change in the slope {d_gD.max():.1e}")

    print("     gamma     gamma f    gamma d(gamma f)/dgamma   local exponent   gamma rho")
    for tgt in (10, 100, 1e3, 1e4, 1e5, 3e5):
        i = int(np.argmin(np.abs(lg - math.log(tgt))))
        j0, j1 = max(i - 5, 0), min(i + 5, len(g) - 1)
        p_loc = -(math.log(gD[j1]) - math.log(gD[j0])) / (lg[j1] - lg[j0])
        print(f"  {g[i]:9.4g}   {gf[i]:.5f}        {gD[i]:.5f}              {p_loc:.3f}          {rows[i]['gamma_rho']:.4f}")

    print("tail fits  gamma f = F_inf - c gamma^(-p):")
    for lo in (1e2, 1e3, 1e4, 3e4):
        (F, c, p), resid = tail_fit(lg, gf, lo)
        print(f"  gamma > {lo:7.0f}:  F_inf = {F:.4f}   p = {p:.3f}   max residual {resid:.1e}")
    # the slope alone: integrate gamma D ~ gamma^(-p) from the end of the table
    for p in (0.20, 0.25, 0.30):
        print(f"  from the last point with the slope falling as gamma^(-{p:.2f}):  F_inf = {gf[-1] + gD[-1] / p:.4f}")


if __name__ == "__main__":
    main()
