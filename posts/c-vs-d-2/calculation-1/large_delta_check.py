#!/usr/bin/env python3
"""Exact finite-K crossover at large delta (omega = s = 1 by default).

At large delta the transition sits at gamma << 1/K^2, below the first zero of
b, so the raw condition  A1 = A2 exp(-K delta)  has a single well-defined
solution and no envelope is needed.  This script finds it by exact arithmetic
and compares it with

  closed-K :  (K / I) [ (K!)^2 / (4K)! ]^(1/2K) exp(-4 omega s - delta/2),
              from b_LO = sqrt((4K)!)/K! (-g I)^K and a2 = exp(-8 K omega s);
  K = inf  :  gamma_0 exp(-delta/2),  gamma_0 = exp(1 - 4 omega s)/(16 I).

Writes outputs/large_delta_check.csv.
"""
from __future__ import annotations

import csv
import math
import sys
from fractions import Fraction
from pathlib import Path

from scipy.optimize import brentq

from exact_engine import compute

OUT = Path(__file__).resolve().parent / "outputs"


def advantage(K, gamma, s, delta):
    """log[ A2 exp(-K delta) / A1 ] and the sign of b."""
    sign, logb, loga2, *_ = compute(K, Fraction(gamma), s_list=(Fraction(s),))[Fraction(s)]
    return loga2 - K * delta - 2.0 * logb, sign


def closed_K(K, s, delta, omega=1.0):
    I = (1.0 - math.exp(-4.0 * omega * s)) / (4.0 * omega)
    lg = (2.0 * math.lgamma(K + 1) - math.lgamma(4 * K + 1)) / (2.0 * K)
    return (K / I) * math.exp(lg - 4.0 * omega * s - delta / 2.0)


def closed_inf(s, delta, omega=1.0):
    I = (1.0 - math.exp(-4.0 * omega * s)) / (4.0 * omega)
    return math.exp(1.0 - 4.0 * omega * s - delta / 2.0) / (16.0 * I)


def crossover(K, s, delta):
    g0 = closed_K(K, s, delta)
    lo, hi = math.log(g0 / 2.0), math.log(g0 * 2.0)
    f = lambda x: advantage(K, math.exp(x), s, delta)[0]
    if not (f(lo) > 0.0 > f(hi)):
        return None
    x = brentq(f, lo, hi, xtol=1e-10)
    # b must keep the leading-order sign (-1)^K up to the crossover
    sign = advantage(K, math.exp(x), s, delta)[1]
    return math.exp(x), sign == (-1) ** K


def main():
    s = Fraction(sys.argv[1]) if len(sys.argv) > 1 else Fraction(1)
    rows = []
    print(f"s = {s}")
    print("   K  delta   exact        closed-K     K=inf        exact/closed-K  exact/K=inf  K^2 gamma*  LO sign")
    for delta in (6, 8, 12, 16, 20):
        for K in (1, 2, 3, 5, 8, 12, 20, 30):
            r = crossover(K, float(s), delta)
            gk, gi = closed_K(K, float(s), delta), closed_inf(float(s), delta)
            if r is None:
                print(f"  {K:2d}  {delta:4d}   no bracket")
                continue
            g, lo_sign = r
            rows.append(dict(s=float(s), K=K, delta=delta, gamma_exact=g, gamma_closed_K=gk, gamma_closed_inf=gi,
                             K2gamma=K * K * g, leading_sign=int(lo_sign)))
            print(f"  {K:2d}  {delta:4d}   {g:.5e}  {gk:.5e}  {gi:.5e}  {g/gk:10.4f}  {g/gi:12.4f}  {K*K*g:10.4f}  {lo_sign}")
    tag = "" if s == 1 else f"_s{float(s):g}"
    with open(OUT / f"large_delta_check{tag}.csv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)


if __name__ == "__main__":
    main()
