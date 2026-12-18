#!/usr/bin/env python3
r"""Midpoint occupation <n>/4K of psi = e^{-sH}|4K> against the saddle value rho.

The entry quotes an extrapolation of <n>/4K in 1/K at gamma = 0.005 and 0.035
(omega = s = 1).  This script records the finite-K values at K = 10, 20, 40, 60
and three extrapolations, next to rho from
../calculation-2/outputs/rates_s1.csv.

Writes outputs/midpoint_occupation.csv.
"""
from __future__ import annotations

import csv
import math
from fractions import Fraction
from pathlib import Path

import numpy as np
from scipy.interpolate import CubicSpline

from exact_engine import midpoint_occupation

HERE = Path(__file__).resolve().parent
OUT = HERE / "outputs"
RATES = HERE.parent / "calculation-2" / "outputs" / "rates_s1.csv"
KS = (10, 20, 40, 60)


def saddle_rho():
    gam, rho = [], []
    with open(RATES) as fh:
        for r in csv.DictReader(fh):
            gam.append(float(r["gamma"]))
            rho.append(float(r["rho"]))
    return CubicSpline(np.log(gam), rho)


def main():
    rho = saddle_rho()
    rows = []
    for gam in (Fraction(5, 1000), Fraction(35, 1000)):
        v = {K: midpoint_occupation(K, gam, 1)[0] for K in KS}
        two = lambda a, b: (b * v[b] - a * v[a]) / (b - a)          # linear in 1/K through two points
        lsq = float(np.polyfit([1.0 / K for K in KS[:3]], [v[K] for K in KS[:3]], 1)[1])
        row = dict(gamma=float(gam), **{f"K{K}": v[K] for K in KS}, extrap_20_40=two(20, 40),
                   extrap_40_60=two(40, 60), lsq_10_20_40=lsq, rho_saddle=float(rho(math.log(float(gam)))))
        rows.append(row)
        print(f"gamma = {float(gam)}:  " + "  ".join(f"K={K}: {v[K]:.6f}" for K in KS))
        print(f"   extrapolated  (20,40) {row['extrap_20_40']:.6f}   (40,60) {row['extrap_40_60']:.6f}"
              f"   least squares (10,20,40) {lsq:.6f}   saddle rho {row['rho_saddle']:.6f}")
    with open(OUT / "midpoint_occupation.csv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)


if __name__ == "__main__":
    main()
