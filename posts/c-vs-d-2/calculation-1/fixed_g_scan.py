#!/usr/bin/env python3
r"""Which integers K win at fixed coupling g and fixed action cost Delta I?

Added in response to the GPT-6 report of 2026-12-18, which showed that at
g = 0.01, Delta I = 3 the winner alternates for K = 1..4.  The smooth large-K
estimate of the entry says the connected weight wins for K > K_min, with
K_min = gamma_*/g and gamma_* f(gamma_*) = g Delta I.  Here the competition is
evaluated at integer K with the finite-K engine,

    margin(K) = log(A2/A1) - Delta I   at gamma = g K,

for three cases with the same product g Delta I = 0.03 and growing Delta I,
and for one case with g Delta I = 0.18 (g = 0.03, Delta I = 6, the example of
the second GPT-6 report).  The last product is above the largest value of
gamma f on the saddle branch (about 0.14 by extrapolation), so the smooth
rate has no crossing there, yet the connected weight still wins the integers
that land near a zero of b.

For each case the script also prints the smooth K_min and the slope
D = d(gamma f)/d gamma at the smooth crossing, both from the saddle table
../calculation-2/outputs/rates_s1.csv.  The envelope margin changes by D per
unit of K, so 1/D sets the number of integers over which a finite-K prefactor
or a nearby zero of b can decide the winner.

Writes outputs/fixed_g_scan.csv.
"""
from __future__ import annotations

import csv
import math
from fractions import Fraction
from multiprocessing import Pool
from pathlib import Path

import numpy as np
from scipy.interpolate import CubicSpline
from scipy.optimize import brentq

from exact_engine import compute

HERE = Path(__file__).resolve().parent
OUT = HERE / "outputs"
RATES = HERE.parent / "calculation-2" / "outputs" / "rates_s1.csv"

CASES = [  # g, Delta I, K range
    (Fraction(1, 100), 3, range(1, 31)),
    (Fraction(1, 1000), 30, range(8, 46)),
    (Fraction(1, 3000), 90, range(30, 96)),
    (Fraction(3, 100), 6, range(1, 61)),            # g Delta I = 0.18: no smooth crossing
]


def job(args):
    g, dI, K = args
    sign, logb, loga2, *_ = compute(K, g * K, s_list=(1,))[1]
    return dict(g=float(g), DeltaI=dI, K=K, gamma=float(g * K), sign_b=sign,
                log_A2_over_A1=loga2 - 2.0 * logb, margin=loga2 - 2.0 * logb - dI)


def smooth(x):
    """gamma_* and D = d(gamma f)/d gamma at gamma f = x, from the saddle table."""
    gam, f = [], []
    with open(RATES) as fh:
        for r in csv.DictReader(fh):
            gam.append(float(r["gamma"]))
            f.append(float(r["f"]))
    lg = np.log(gam)
    gf = CubicSpline(lg, np.array(gam) * np.array(f))
    if x >= float(gf(lg[-1])):                      # above the largest gamma f in the table
        return None
    t = brentq(lambda u: gf(u) - x, lg[0], lg[-1], xtol=1e-13)
    return math.exp(t), float(gf(t, 1)) / math.exp(t)


def main():
    jobs = [(g, dI, K) for g, dI, Ks in CASES for K in Ks]
    with Pool() as pool:
        rows = pool.map(job, jobs, chunksize=2)
    with open(OUT / "fixed_g_scan.csv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)
    for g, dI, Ks in CASES:
        sub = [r for r in rows if r["DeltaI"] == dI]
        sm = smooth(float(g) * dI)
        if sm is None:
            win = [r["K"] for r in sub if r["margin"] > 0]
            lo = min(r["margin"] for r in sub)
            print(f"g = {g}, Delta I = {dI}:  g Delta I = {float(g) * dI:.2f}, no smooth crossing")
            print(f"   K scanned {Ks.start}..{Ks.stop - 1};  connected wins at K = {win};  most negative margin {lo:.1f}")
            continue
        gstar, D = sm
        kmin = gstar / float(g)
        win = [r["K"] for r in sub if r["margin"] > 0]
        lose = [r["K"] for r in sub if r["margin"] <= 0]
        last_loss = max(lose)
        strays = [K for K in win if K < last_loss]
        print(f"g = {g}, Delta I = {dI}:  smooth gamma_* = {gstar:.5f}, K_min = {kmin:.1f}, D = {D:.3f}, 1/D = {1/D:.1f}")
        print(f"   K scanned {Ks.start}..{Ks.stop - 1};  connected wins at every K > {last_loss};"
              f"  below that it also wins at K = {strays}")
        near = [r for r in sub if abs(r["K"] - kmin) <= 6]
        print("   margins near K_min: " + "  ".join(f"{r['K']}:{r['margin']:+.1f}" for r in near))


if __name__ == "__main__":
    main()
