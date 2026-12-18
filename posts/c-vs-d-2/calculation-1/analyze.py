#!/usr/bin/env python3
r"""Compare the exact finite-K weights with the K -> infinity saddle rates.

Inputs
  outputs/scan_s1_K*.csv                 (scan.py; exact, integer arithmetic)
  ../calculation-2/outputs/rates_s1.csv  (complex-trajectory rate functions)

For each K this script

  * forms the "flattened" disconnected amplitude
        r(gamma) = b(gamma) exp(-K a1(gamma)/2),   b = B / sqrt((4K)!),
    which the saddle analysis predicts to be  R cos(K theta(gamma) + alpha)
    with R, alpha slowly varying;
  * locates the zeros of b and records K theta / pi there;
  * builds a smooth finite-K envelope by quadrature demodulation,
        R^2 = r^2 + (dr/dphi)^2,   phi = K theta(gamma),
    (errors O(1/K) relative), and the old-style envelope through the local
    maxima of log|b| for comparison;
  * solves  log a2 - K delta = K a1 + log R^2  for the finite-K crossover.

Writes outputs/crossover_vs_K.csv, outputs/zeros_K<K>.csv,
outputs/prefactors.csv.
"""
from __future__ import annotations

import csv
import glob
import math
import re
from pathlib import Path

import numpy as np
from scipy.interpolate import CubicSpline
from scipy.optimize import brentq

HERE = Path(__file__).resolve().parent
OUT = HERE / "outputs"
DELTA = 1.0


def load_rates(path=HERE.parent / "calculation-2" / "outputs" / "rates_s1.csv"):
    d = np.genfromtxt(path, delimiter=",", names=True)
    x = np.log(d["gamma"])
    return {k: CubicSpline(x, d[k]) for k in ("a1", "theta", "a2", "f", "rho", "a1_bare", "a2_bare")}


def load_scan(path):
    d = np.genfromtxt(path, delimiter=",", names=True)
    return d["gamma"], d["sign_b"], d["log_abs_b"], d["log_a2"]


def analyse(K, g, sg, lb, la, rates, delta=DELTA):
    x = np.log(g)
    a1 = rates["a1"](x)
    th = rates["theta"](x)
    r = sg * np.exp(lb - 0.5 * K * a1)
    rs = CubicSpline(x, r)
    phi_x = K * rates["theta"](x, 1)
    R2 = r**2 + (rs(x, 1) / phi_x) ** 2

    # zeros of b: roots of the spline of r
    zeros = [z for z in rs.roots(extrapolate=False) if x[0] < z < x[-1]]
    zrows = [(math.exp(z), K * float(rates["theta"](z)) / math.pi) for z in zeros]

    # quadrature-envelope crossover:  D = log(A2 e^{-K delta}) - log(A1 envelope)
    D = (la - K * delta) - (K * a1 + np.log(R2))
    Ds = CubicSpline(x, D)
    sign_change = [i for i in range(len(x) - 1) if D[i] > 0 >= D[i + 1]]
    g_quad = math.exp(brentq(Ds, x[sign_change[-1]], x[sign_change[-1] + 1])) if sign_change else float("nan")
    n_cross_quad = len([i for i in range(len(x) - 1) if D[i] * D[i + 1] <= 0])

    # cycle-averaged variant (A1 -> R^2/2)
    Dav = D + math.log(2.0)
    sc = [i for i in range(len(x) - 1) if Dav[i] > 0 >= Dav[i + 1]]
    g_avg = math.exp(brentq(CubicSpline(x, Dav), x[sc[-1]], x[sc[-1] + 1])) if sc else float("nan")

    # old-style envelope: straight lines through local maxima of log A1 (calc-2 of the first entry)
    l1 = 2.0 * lb
    pk = [i for i in range(1, len(l1) - 1) if l1[i] >= l1[i - 1] and l1[i] >= l1[i + 1]]
    g_peak = float("nan")
    if len(pk) >= 2:
        env = np.interp(x, x[pk], l1[pk])
        dd = env - (la - K * delta)
        cr = [i for i in range(pk[0], pk[-1]) if dd[i] < 0 <= dd[i + 1]]
        if cr:
            i = cr[-1]
            t = -dd[i] / (dd[i + 1] - dd[i])
            g_peak = math.exp(x[i] + t * (x[i + 1] - x[i]))

    # naive raw crossings of A2 e^{-K delta} with A1 (for the record)
    raw = (la - K * delta) - l1
    n_raw = int(np.sum(raw[:-1] * raw[1:] < 0))
    g_first = float("nan")
    for i in range(len(x) - 1):
        if raw[i] > 0 >= raw[i + 1]:
            t = raw[i] / (raw[i] - raw[i + 1])
            g_first = math.exp(x[i] + t * (x[i + 1] - x[i]))
            break

    return dict(
        K=K, gamma_quad=g_quad, gamma_cycle_avg=g_avg, gamma_peak_env=g_peak,
        gamma_first_raw=g_first, n_raw_crossings=n_raw, n_quad_crossings=n_cross_quad,
        n_zeros=len(zeros),
    ), zrows, dict(x=x, r=r, R2=R2, a1=a1, th=th, D=D)


def main():
    rates = load_rates()
    f = rates["f"]
    xs = np.linspace(math.log(1e-3), math.log(1.0), 4000)
    g_inf = math.exp(brentq(lambda t: f(t) - DELTA, xs[0], xs[-1]))
    print(f"K=inf semiclassical crossover (delta={DELTA}): gamma* = {g_inf:.6f}")

    files = sorted(glob.glob(str(OUT / "scan_s1_K*.csv")), key=lambda p: int(re.search(r"K(\d+)", p).group(1)))
    summary = []
    pref = []
    for path in files:
        K = int(re.search(r"K(\d+)", path).group(1))
        g, sg, lb, la = load_scan(path)
        row, zrows, aux = analyse(K, g, sg, lb, la, rates)
        row["gamma_inf_sc"] = g_inf
        summary.append(row)
        with open(OUT / f"zeros_K{K}.csv", "w", newline="") as fh:
            w = csv.writer(fh)
            w.writerow(["gamma_zero", "K_theta_over_pi"])
            w.writerows([[repr(a), repr(b)] for a, b in zrows])
        sp = np.diff([b for _, b in zrows])
        # prefactor diagnostics at fixed gammas
        for gg in (0.01, 0.035, 0.1):
            if g[0] < gg < g[-1]:
                xx = math.log(gg)
                la_i = float(CubicSpline(aux["x"], la)(xx))
                R2_i = float(CubicSpline(aux["x"], aux["R2"])(xx))
                pref.append(dict(K=K, gamma=gg, logA2_minus_K_a2=la_i - K * float(rates["a2"](xx)),
                                 log_R2=math.log(R2_i)))
        print(
            f"K={K:4d}: gamma*_quad={row['gamma_quad']:.5f} cycle-avg={row['gamma_cycle_avg']:.5f} "
            f"peak-env={row['gamma_peak_env']:.5f} | zeros={row['n_zeros']:3d} "
            f"zero spacing in K*theta/pi: {(-sp).mean() if len(sp) else float('nan'):.4f} "
            f"| raw crossings={row['n_raw_crossings']}"
        )
    with open(OUT / "crossover_vs_K.csv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(summary[0].keys()))
        w.writeheader()
        w.writerows(summary)
    with open(OUT / "prefactors.csv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(pref[0].keys()))
        w.writeheader()
        w.writerows(pref)
    print("\nprefactors: log(A2/(4K)!) - K a2   and   log R^2 (A1 envelope / e^{K a1})")
    for gg in (0.01, 0.035, 0.1):
        print(f" gamma={gg}")
        for p in pref:
            if p["gamma"] == gg:
                print(f"   K={p['K']:4d}  {p['logA2_minus_K_a2']:+.4f}   {p['log_R2']:+.4f}   (0.5 log K = {0.5*math.log(p['K']):.3f})")

    # 1/K extrapolation of the crossover
    Ks = np.array([r["K"] for r in summary], float)
    gq = np.array([r["gamma_quad"] for r in summary])
    sel = Ks >= 30
    if sel.sum() >= 3:
        A = np.vstack([np.ones(sel.sum()), 1 / Ks[sel], 1 / Ks[sel] ** 2]).T
        coef, *_ = np.linalg.lstsq(A, gq[sel], rcond=None)
        print(f"\nfit gamma*(K) = g0 + g1/K + g2/K^2 over K>=30: g0={coef[0]:.5f}, g1={coef[1]:.4f}, g2={coef[2]:.3f}  (saddle: {g_inf:.5f})")


if __name__ == "__main__":
    main()
