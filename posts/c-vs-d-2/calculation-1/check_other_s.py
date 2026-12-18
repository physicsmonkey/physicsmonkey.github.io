#!/usr/bin/env python3
"""Test the saddle rates away from s = 1.

If  A2/(4K)! = C2 K^{-1/2} e^{K a2}  and  A1_env/(4K)! = C1 K^{-1/2} e^{K a1},
then  log a2 - K a2 + (1/2) log K  and  log R^2 + (1/2) log K  must be the same
at K = 30 and K = 60 up to O(1/K).  An error eps in a rate would show up as a
difference of 30 eps between the two K.  Writes outputs/check_other_s.csv.
"""
from __future__ import annotations

import csv
import math
from pathlib import Path

import numpy as np
from scipy.interpolate import CubicSpline

from analyze import analyse, load_rates, load_scan

HERE = Path(__file__).resolve().parent
OUT = HERE / "outputs"
CASES = {"0.5": (0.03, 0.1, 0.2273, 0.6), "2": (0.0003, 0.0011, 0.004, 0.02)}

rows = []
for tag, gammas in CASES.items():
    rates = load_rates(HERE.parent / "calculation-2" / "outputs" / f"rates_s{tag}.csv")
    print(f"s = {tag}")
    vals = {}
    for K in (30, 60):
        g, sg, lb, la = load_scan(OUT / f"scan_s{tag}_K{K}.csv")
        row, zrows, aux = analyse(K, g, sg, lb, la, rates)
        sp = -np.diff([b for _, b in zrows])
        print(f"  K={K}: {row['n_zeros']} zeros, mean spacing in K theta/pi = {sp.mean():.4f}, "
              f"finite-K crossover (delta=1) = {row['gamma_quad']:.5g}")
        las = CubicSpline(aux["x"], la)
        r2s = CubicSpline(aux["x"], np.log(aux["R2"]))
        for gg in gammas:
            x = math.log(gg)
            vals[(K, gg)] = (float(las(x)) - K * float(rates["a2"](x)) + 0.5 * math.log(K),
                             float(r2s(x)) + 0.5 * math.log(K))
    for gg in gammas:
        c2_30, c1_30 = vals[(30, gg)]
        c2_60, c1_60 = vals[(60, gg)]
        print(f"  gamma={gg:<7g} log C2: K=30 {c2_30:+.4f}, K=60 {c2_60:+.4f} (diff {c2_60-c2_30:+.4f}) | "
              f"log C1: K=30 {c1_30:+.4f}, K=60 {c1_60:+.4f} (diff {c1_60-c1_30:+.4f})")
        rows.append(dict(s=tag, gamma=gg, logC2_K30=c2_30, logC2_K60=c2_60, logC1_K30=c1_30, logC1_K60=c1_60))

with open(OUT / "check_other_s.csv", "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
    w.writeheader()
    w.writerows(rows)
