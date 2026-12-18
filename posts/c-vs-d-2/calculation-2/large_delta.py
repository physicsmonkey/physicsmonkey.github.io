#!/usr/bin/env python3
"""The large-delta (dilute) corner of the K -> infinity phase boundary.

Three tables at omega = 1 (outputs/):

  first_order.csv
      Check of the analytic O(gamma) connected saddle,
        a2 = -8 omega s + gamma A(s),   1 - rho = gamma Q(s),
      against the collocation solution at small gamma, with the leading-order
      values of the first entry (8 (e^{4 omega s} - 1)/omega and half of it)
      alongside.  The O(gamma) coefficient of a1 is listed twice: from
      collocation (a difference of nearly equal actions divided by a very
      small gamma, so noisy at large s) and from the closed form derived in
      the GPT-6 report of 2026-12-18 (`a1_coeff`).

  large_delta_s<s>.csv
      delta, gamma_star from the saddles, from leading-order perturbation
      theory, and from the closed form gamma_0 exp(-delta/2) with
      gamma_0 = exp(1 - 4 omega s) / (16 I(s));  the annihilating fraction
      1 - rho_star with its closed form C(s) exp(1 - delta/2);  the nonlinearity
      24 gamma_star / omega;  the phase deviation theta + pi.

  threshold_s1.csv
      The same boundary read at fixed quartic coupling g and fixed action cost
      Delta I.  With gamma = g K and delta = Delta I / K the connected weight
      wins when K f(g K) > Delta I, i.e. gamma f(gamma) > g Delta I.  The table
      lists x = gamma f(gamma) against gamma, with delta = f and the minimum
      number of quanta in units of Delta I, K_min / Delta I = 1 / delta, next
      to the closed form K_min = Delta I / (2 L), L = log(gamma_0 / (g K_min)).
"""
from __future__ import annotations

import csv
import math
from pathlib import Path

import numpy as np
from scipy.integrate import quad
from scipy.interpolate import CubicSpline
from scipy.optimize import brentq

from make_tables import bare_boundary, table
from saddles import continuation_bvp

OUT = Path(__file__).resolve().parent / "outputs"
OUT.mkdir(exist_ok=True)


def gamma0(s, omega=1.0):
    I = (1.0 - math.exp(-4.0 * omega * s)) / (4.0 * omega)
    return math.exp(1.0 - 4.0 * omega * s) / (16.0 * I)


def A_coeff(s, omega=1.0):
    """d a2 / d gamma at gamma = 0."""
    x = omega * s
    return -192.0 * s + 128.0 / omega * math.tanh(2 * x) + 16.0 / omega * math.sinh(4 * x) * (1.0 - 2.0 / math.cosh(2 * x) ** 2)


def Q_coeff(s, omega=1.0):
    """d (1 - rho) / d gamma at gamma = 0."""
    x = omega * s
    return 64.0 / omega * (math.sinh(2 * x) ** 4 / 4.0 + math.sinh(x) ** 4) / math.cosh(2 * x) ** 2


def C_factor(s, omega=1.0):
    """Q(s) divided by its leading-order value 4 (e^{4 omega s} - 1) / omega."""
    return Q_coeff(s, omega) / (4.0 * math.expm1(4.0 * omega * s) / omega)


def _T_moments(s, omega=1.0):
    """I(s) and the weighted moments <T>, <T^2> of
    T(t) = int_0^t e^{-2 omega r} dr + e^{2 omega t} int_t^s e^{-4 omega r} dr,
    with weight e^{-4 omega t} / I on [0, s]."""
    I = (1.0 - math.exp(-4.0 * omega * s)) / (4.0 * omega)

    def T(t):
        J = (math.exp(-4.0 * omega * t) - math.exp(-4.0 * omega * s)) / (4.0 * omega)
        return (1.0 - math.exp(-2.0 * omega * t)) / (2.0 * omega) + math.exp(2.0 * omega * t) * J

    m1 = quad(lambda t: math.exp(-4.0 * omega * t) * T(t), 0.0, s, epsabs=1e-14, epsrel=1e-14)[0] / I
    m2 = quad(lambda t: math.exp(-4.0 * omega * t) * T(t) ** 2, 0.0, s, epsabs=1e-14, epsrel=1e-14)[0] / I
    return I, m1, m2


def a1_coeff(s, omega=1.0):
    """O(gamma) coefficient of a1 - a1_LO (closed form of the GPT-6 report)."""
    I, m1, m2 = _T_moments(s, omega)
    return 48.0 / I * (3.0 * m1 * m1 - 4.0 * m2)


def c_theta(s, omega=1.0):
    """theta = -pi - c_theta sqrt(gamma): the report's form 8 <T> / sqrt(I).
    Equal to the expression in the entry."""
    I, m1, _ = _T_moments(s, omega)
    return 8.0 * m1 / math.sqrt(I)


def first_order(s_list=(0.25, 0.5, 1.0, 2.0, 3.0), omega=1.0):
    out = []
    for s in s_list:
        g = 1e-3 * gamma0(s, omega) * math.exp(-4.0)       # deep in the linear regime
        res, _ = continuation_bvp([10.0 * g, g], s, omega)
        _, d, c = res[-1]
        I = (1.0 - math.exp(-4.0 * omega * s)) / (4.0 * omega)
        a1_lo = 4.0 * math.log(4.0) - 2.0 + 2.0 * math.log(g * I)
        out.append(
            dict(
                s=s, gamma=g, A_numeric=(c["a2"] + 8.0 * omega * s) / g, A_formula=A_coeff(s, omega),
                A_leading_order=8.0 * math.expm1(4.0 * omega * s) / omega,
                Q_numeric=(1.0 - c["rho"]) / g, Q_formula=Q_coeff(s, omega),
                Q_leading_order=4.0 * math.expm1(4.0 * omega * s) / omega, C=C_factor(s, omega),
                a1_coeff_numeric=(d["a1"] - a1_lo) / g, a1_coeff_formula=a1_coeff(s, omega),
                c_theta_formula=c_theta(s, omega),
            )
        )
    return out


def large_delta(s, deltas, omega=1.0):
    g0 = gamma0(s, omega)
    lo = 0.3 * g0 * math.exp(-max(deltas) / 2.0)
    hi = 3.0 * bare_boundary(min(deltas), s)[0]
    rows = table(s, lo, hi, 260)
    lg = np.log([r["gamma"] for r in rows])
    f = np.array([r["f"] for r in rows])
    assert np.all(np.diff(f) < 0)
    fs = CubicSpline(lg, f)
    q_s = CubicSpline(lg, np.log([1.0 - r["rho"] for r in rows]))
    th_s = CubicSpline(lg, [r["theta"] for r in rows])
    out = []
    for dl in deltas:
        x = brentq(lambda t: fs(t) - dl, lg[0], lg[-1], xtol=1e-13)
        g_sc = math.exp(x)
        g_lo, rho_lo = bare_boundary(dl, s)
        out.append(
            dict(
                delta=dl, gamma_star_sc=g_sc, gamma_star_lo=g_lo,
                gamma_star_closed=g0 * math.exp(-dl / 2.0),
                q_sc=math.exp(float(q_s(x))), q_lo=1.0 - rho_lo,
                q_closed=C_factor(s, omega) * math.exp(1.0 - dl / 2.0),
                nonlinearity=24.0 * g_sc / omega, theta_plus_pi=float(th_s(x)) + math.pi,
            )
        )
    return out


def kmin_closed(x, g0):
    """Smaller root k = K_min / Delta I of 2 k log(gamma_0 / (x k)) = 1, or nan."""
    top = g0 / (math.e * x)                       # where the left side is largest
    if 2.0 * top <= 1.0:
        return float("nan")
    return brentq(lambda k: 2.0 * k * math.log(g0 / (x * k)) - 1.0, 1e-300, top)


def threshold(s=1.0, omega=1.0):
    """x = gamma f(gamma) along the boundary, from the full rate table."""
    rows = []
    with open(OUT / f"rates_s{s:g}.csv") as fh:
        for r in csv.DictReader(fh):
            rows.append((float(r["gamma"]), float(r["f"])))
    small = table(s, 1e-7, rows[0][0], 60)[:-1]
    rows = [(r["gamma"], r["f"]) for r in small] + rows
    g = np.array([r[0] for r in rows])
    f = np.array([r[1] for r in rows])
    x = g * f
    g0 = gamma0(s, omega)
    out = []
    for gi, fi, xi in zip(g, f, x):
        # closed form: 2 K L = Delta I with L = log(gamma_0 / (g K));  in units
        # of Delta I, k = K / Delta I solves 2 k log(gamma_0 / (x k)) = 1
        k_closed = kmin_closed(xi, g0)
        out.append(dict(gamma=gi, delta=fi, g_DeltaI=xi, Kmin_over_DeltaI=1.0 / fi, Kmin_over_DeltaI_closed=k_closed))
    return out, bool(np.all(np.diff(x) > 0))


def write(path, rows):
    with open(path, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
        w.writeheader()
        for r in rows:
            w.writerow({k: repr(float(v)) for k, v in r.items()})


def main():
    rows = first_order()
    write(OUT / "first_order.csv", rows)
    print("   s     A numeric    A formula    A (LO)      | Q numeric    Q formula    Q (LO)       C      | a1 coeff: numeric, formula")
    for r in rows:
        print(f"  {r['s']:4.2f}  {r['A_numeric']:11.5g}  {r['A_formula']:11.5g}  {r['A_leading_order']:11.5g} |"
              f" {r['Q_numeric']:11.5g}  {r['Q_formula']:11.5g}  {r['Q_leading_order']:11.5g}  {r['C']:.5f} | {r['a1_coeff_numeric']:.4f}  {r['a1_coeff_formula']:.4f}")
    deltas = [2, 3, 4, 5, 6, 7, 8, 10, 12, 14, 16]
    for s in (1.0, 0.5, 2.0):
        rows = large_delta(s, deltas)
        write(OUT / f"large_delta_s{s:g}.csv", rows)
        print(f"s = {s:g}   gamma_0 = {gamma0(s):.6g}")
        print("  delta  gamma*_sc    gamma*_LO    closed       sc/LO   sc/closed | 1-rho*: sc      LO       closed  | 24g*    theta+pi")
        for r in rows:
            print(
                f"  {r['delta']:5.1f}  {r['gamma_star_sc']:.4e}  {r['gamma_star_lo']:.4e}  {r['gamma_star_closed']:.4e}"
                f"  {r['gamma_star_sc']/r['gamma_star_lo']:.4f}  {r['gamma_star_sc']/r['gamma_star_closed']:.4f}  |"
                f"  {r['q_sc']:.5f}  {r['q_lo']:.5f}  {r['q_closed']:.5f} |"
                f" {r['nonlinearity']:.5f}  {r['theta_plus_pi']:+.5f}"
            )
    rows, mono = threshold(1.0)
    write(OUT / "threshold_s1.csv", rows)
    x = np.array([r["g_DeltaI"] for r in rows])
    print(f"gamma f(gamma) monotone increasing over the table: {mono};  range {x.min():.3e} .. {x.max():.4f}")
    d_s = CubicSpline(np.log(x), [r["delta"] for r in rows])
    print("  g*DeltaI   delta*   Kmin/DeltaI  closed form")
    for xv in [1e-5, 1e-4, 1e-3, 3e-3, 1e-2, 2e-2, 3e-2, 5e-2, 7e-2, 1e-1]:
        d = float(d_s(math.log(xv)))
        print(f"  {xv:8.1e}  {d:7.3f}  {1.0/d:9.4f}   {kmin_closed(xv, gamma0(1.0)):9.4f}")


if __name__ == "__main__":
    main()
