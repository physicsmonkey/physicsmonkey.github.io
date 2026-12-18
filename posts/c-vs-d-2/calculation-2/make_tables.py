#!/usr/bin/env python3
"""Tabulate the K -> infinity rate functions and the resulting phase boundary.

Outputs (outputs/):
  rates_s<s>.csv        gamma, a1, theta, a2, f=a2-a1, rho, saddle data, and the
                        bare leading-order perturbative rates of the original entry
  boundary_s<s>.csv     delta, gamma_star (semiclassical), rho at the transition,
                        gamma_star (bare perturbative), rho (bare)
  boundary_vs_s.csv     s, gamma_star(delta=1) semiclassical and bare
"""
from __future__ import annotations

import csv
import math
from pathlib import Path

import numpy as np
from scipy.interpolate import CubicSpline
from scipy.optimize import brentq

from saddles import continuation_bvp, pert_rates

OUT = Path(__file__).resolve().parent / "outputs"
OUT.mkdir(exist_ok=True)


def table(s, g_lo, g_hi, n):
    gs = list(np.geomspace(g_lo, g_hi, n))
    res, _ = continuation_bvp(gs, s)
    rows = []
    for g, d, c in res:
        p = pert_rates(g, s)
        rows.append(
            dict(
                gamma=g, a1=d["a1"], theta=d["theta"], a2=c["a2"], f=c["a2"] - d["a1"],
                rho=c["rho"], eps_conn=c["eps"], X_mid=c["X"], P_mid=c["P"],
                zeta_re=d["zeta"].real, zeta_im=d["zeta"].imag,
                eps_disc_re=d["eps"].real, eps_disc_im=d["eps"].imag,
                a1_bare=p["a1"], a2_bare=p["a2"], f_bare=p["f"], rho_bare=p["rho"],
            )
        )
    return rows


def write(path, rows):
    with open(path, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
        w.writeheader()
        for r in rows:
            w.writerow({k: repr(float(v)) for k, v in r.items()})


def bare_boundary(delta, s, omega=1.0):
    q = brentq(lambda x: 1.0 - x - math.log(x) - delta / 2.0, 1e-300, 1.0)
    cstar = 16.0 * (1.0 - q) ** 2 / q
    e = math.exp(-4.0 * omega * s)
    return 4.0 * omega * e / (cstar * (1.0 - e)), 1.0 - q


def boundary(rows, deltas):
    lg = np.log([r["gamma"] for r in rows])
    f = np.array([r["f"] for r in rows])
    rho = np.array([r["rho"] for r in rows])
    assert np.all(np.diff(f) < 0), "f(gamma) is not monotone"
    fs = CubicSpline(lg, f)
    rs = CubicSpline(lg, rho)
    out = []
    for dl in deltas:
        if not (f.min() < dl < f.max()):
            continue
        x = brentq(lambda t: fs(t) - dl, lg[0], lg[-1], xtol=1e-13)
        out.append((dl, math.exp(x), float(rs(x))))
    return out


def main():
    for s, lo, hi, n in [(1.0, 1e-4, 300.0, 520), (0.5, 1e-4, 300.0, 400), (2.0, 1e-6, 300.0, 520)]:
        rows = table(s, lo, hi, n)
        write(OUT / f"rates_s{s:g}.csv", rows)
        deltas = np.concatenate([np.geomspace(0.01, 1.0, 41)[:-1], np.linspace(1.0, 8.0, 71)])
        b = boundary(rows, deltas)
        with open(OUT / f"boundary_s{s:g}.csv", "w", newline="") as f:
            w = csv.writer(f)
            w.writerow(["delta", "gamma_star_sc", "rho_star_sc", "gamma_star_bare", "rho_star_bare"])
            for dl, gstar, rho in b:
                gb, rb = bare_boundary(dl, s)
                w.writerow([repr(float(dl)), repr(gstar), repr(rho), repr(gb), repr(rb)])
        d1 = [x for x in b if abs(x[0] - 1.0) < 1e-12][0]
        print(f"s={s:g}: delta=1 -> gamma*_sc={d1[1]:.8f} rho*={d1[2]:.5f} | bare gamma*={bare_boundary(1.0, s)[0]:.8f} rho*={bare_boundary(1.0, s)[1]:.5f}")
        fl = [r for r in rows if r["gamma"] > 30]
        print("   large-gamma f*gamma:", [round(r["f"] * r["gamma"], 4) for r in fl[:: max(1, len(fl) // 5)]])

    # gamma_star(delta = 1) as a function of s
    with open(OUT / "boundary_vs_s.csv", "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["s", "gamma_star_sc", "rho_star_sc", "gamma_star_bare", "rho_star_bare"])
        for s in [0.25, 0.375, 0.5, 0.625, 0.75, 0.875, 1.0, 1.25, 1.5, 1.75, 2.0, 2.5, 3.0]:
            gb, rb = bare_boundary(1.0, s)
            rows = table(s, gb / 30.0, gb * 3.0, 70)
            b = boundary(rows, [1.0])
            w.writerow([s, repr(b[0][1]), repr(b[0][2]), repr(gb), repr(rb)])
            print(f"s={s}: gamma*_sc={b[0][1]:.6g} (rho {b[0][2]:.4f}) bare={gb:.6g} ratio={b[0][1]/gb:.4f}")


if __name__ == "__main__":
    main()
