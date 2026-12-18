#!/usr/bin/env python3
r"""K -> infinity rate functions of the oscillator wormhole model from complex
classical trajectories.

With n = 4K quanta and g = gamma/K the model is semiclassical with hbar = 1/K:
writing a = sqrt(K) beta, H = K h,

    h(bbar, b) = omega bbar b + gamma (b + bbar)^4      (+ O(1/K) ordering terms).

Euclidean coherent-state equations of motion (b, bbar independent):

    db/dtau    = - dh/dbbar = -omega b    - 4 gamma (b + bbar)^3
    dbbar/dtau = + dh/db    = +omega bbar + 4 gamma (b + bbar)^3

Fock boundary states are handled by (a^dag)^n|0> = n! \oint dz z^{-n-1} e^{z a^dag}|0>,
which turns the "fixed occupation" boundary condition into  bbar b = 4.

Disconnected:  B = <0|e^{-sH}(a^dag)^{4K}|0>
    b(0) = zeta, bbar(0) = 4/zeta, bbar(s) = 0
    Psi1 = -\int_0^s bbar db - s eps - 4 log zeta           (complex)
    A1/(4K)! ~ |2 Re[C e^{K Psi1}]|^2 :  envelope rate a1 = 4 log 4 - 4 + 2 Re Psi1,
    oscillation phase K Im Psi1  (complex-conjugate saddle pair).

Connected:  A2 = <0|a^{4K} e^{-2sH} (a^dag)^{4K}|0>
    reflection-conjugation symmetric trajectory: real phase-space point (X,P)
    at tau = s, and bbar(0) b(0) = 4.
    Psi2 = N_m - 2 Re\int_0^s bbar db - 2 s eps - 4 log|b(0)|^2,  N_m = (X^2+P^2)/2
    A2/(4K)! ~ e^{K a2},  a2 = 4 log 4 - 4 + Psi2.
"""
from __future__ import annotations

import math

import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq

RTOL = 1e-12
ATOL = 1e-13
C0 = 4.0 * math.log(4.0) - 4.0


def _rhs(gamma, omega):
    def f(t, y):
        b, bb, _ = y
        u3 = 4.0 * gamma * (b + bb) ** 3
        db = -omega * b - u3
        dbb = omega * bb + u3
        return [db, dbb, bb * db]

    return f


def energy(b, bb, gamma, omega):
    return omega * bb * b + gamma * (b + bb) ** 4


def evolve(b0, bb0, t0, t1, gamma, omega):
    y0 = np.array([b0, bb0, 0.0], dtype=complex)
    sol = solve_ivp(_rhs(gamma, omega), (t0, t1), y0, method="DOP853", rtol=RTOL, atol=ATOL)
    if not sol.success:
        raise RuntimeError(sol.message)
    return sol.y[:, -1]


# ---------------------------------------------------------------- disconnected
def disc_residual(zeta, gamma, s, omega):
    b, bb, J = evolve(zeta, 4.0 / zeta, 0.0, s, gamma, omega)
    return bb, b, J


def disc_pert_guess(gamma, s, omega):
    I = (1.0 - math.exp(-4.0 * omega * s)) / (4.0 * omega)
    return (gamma * I) ** (-0.25) * np.exp(1j * math.pi / 4.0)


def solve_disc(gamma, s, omega=1.0, zeta0=None, tol=1e-11, maxit=60):
    """Newton solve for zeta.  Returns dict with zeta, Psi1, a1, theta, eps."""
    zeta = disc_pert_guess(gamma, s, omega) if zeta0 is None else zeta0
    for _ in range(maxit):
        F, _, _ = disc_residual(zeta, gamma, s, omega)
        if abs(F) < tol:
            break
        h = 1e-6 * zeta
        Fp, _, _ = disc_residual(zeta + h, gamma, s, omega)
        dF = (Fp - F) / h
        step = -F / dF
        # damp wild steps
        if abs(step) > 0.2 * abs(zeta):
            step *= 0.2 * abs(zeta) / abs(step)
        zeta = zeta + step
    else:
        raise RuntimeError(f"disc Newton failed at gamma={gamma}, |F|={abs(F)}")
    F, b_s, J = disc_residual(zeta, gamma, s, omega)
    eps = energy(zeta, 4.0 / zeta, gamma, omega)
    psi = -J - s * eps - 4.0 * np.log(zeta)
    return dict(zeta=zeta, psi=psi, a1=C0 + 2.0 * psi.real, theta=psi.imag, eps=eps, b_s=b_s)


# ------------------------------------------------------------------- connected
def conn_residual(X, P, gamma, s, omega):
    bm = (X + 1j * P) / math.sqrt(2.0)
    bbm = (X - 1j * P) / math.sqrt(2.0)
    b0, bb0, J = evolve(bm, bbm, s, 0.0, gamma, omega)  # backward: J = \int_s^0 bbar db
    return b0 * bb0 - 4.0, b0, bb0, -J


def conn_pert_guess(gamma, s, omega):
    I = (1.0 - math.exp(-4.0 * omega * s)) / (4.0 * omega)
    c = math.exp(-4.0 * omega * s) / (gamma * I)
    rho = (-c + math.sqrt(c * c + 64.0 * c)) / 32.0  # c(1-rho) = 16 rho^2
    return 2.0 * math.sqrt(rho), 2.0 * math.sqrt(rho)


def solve_conn(gamma, s, omega=1.0, xp0=None, tol=1e-11, maxit=80):
    X, P = conn_pert_guess(gamma, s, omega) if xp0 is None else xp0
    for _ in range(maxit):
        F, *_ = conn_residual(X, P, gamma, s, omega)
        if abs(F) < tol:
            break
        hx = 1e-6 * max(abs(X), 1e-3)
        hp = 1e-6 * max(abs(P), 1e-3)
        Fx = (conn_residual(X + hx, P, gamma, s, omega)[0] - F) / hx
        Fp = (conn_residual(X, P + hp, gamma, s, omega)[0] - F) / hp
        Jm = np.array([[Fx.real, Fp.real], [Fx.imag, Fp.imag]])
        step = np.linalg.solve(Jm, -np.array([F.real, F.imag]))
        nrm = math.hypot(*step)
        lim = 0.2 * math.hypot(X, P)
        if nrm > lim:
            step *= lim / nrm
        X, P = X + step[0], P + step[1]
    else:
        raise RuntimeError(f"conn Newton failed at gamma={gamma}, |F|={abs(F)}")
    F, b0, bb0, J = conn_residual(X, P, gamma, s, omega)
    Nm = 0.5 * (X * X + P * P)
    eps = energy((X + 1j * P) / math.sqrt(2), (X - 1j * P) / math.sqrt(2), gamma, omega).real
    psi2 = Nm - 2.0 * J.real - 2.0 * s * eps - 4.0 * math.log(abs(b0) ** 2)
    return dict(X=X, P=P, Nm=Nm, rho=Nm / 4.0, eps=eps, a2=C0 + psi2, zeta=b0)


# ------------------------------------------------------------- bare perturbative
def pert_rates(gamma, s, omega=1.0):
    """Leading-order ("bare") large-K rates of the original entry."""
    I = (1.0 - math.exp(-4.0 * omega * s)) / (4.0 * omega)
    a1 = C0 + 2.0 + 2.0 * math.log(gamma * I)
    c = math.exp(-4.0 * omega * s) / (gamma * I)
    rho = (-c + math.sqrt(c * c + 64.0 * c)) / 32.0
    f = 2.0 * rho - 2.0 * math.log(1.0 - rho)
    return dict(a1=a1, a2=a1 + f, f=f, rho=rho)


def continuation(gammas, s, omega=1.0):
    """Follow both saddles along an increasing list of gammas."""
    out = []
    z = None
    xp = None
    for g in gammas:
        d = solve_disc(g, s, omega, zeta0=z)
        c = solve_conn(g, s, omega, xp0=xp)
        z = d["zeta"]
        xp = (c["X"], c["P"])
        out.append((g, d, c))
    return out


if __name__ == "__main__":
    s = 1.0
    gs = np.geomspace(1e-4, 0.3, 60)
    res = continuation(gs, s)
    print(" gamma     a1(sc)     a1(pert)   theta/pi    a2(sc)     a2(pert)   rho(sc) rho(pt)  eps_c   f(sc)   f(pt)")
    for g, d, c in res:
        p = pert_rates(g, s)
        print(
            f"{g:8.5f} {d['a1']:10.5f} {p['a1']:10.5f} {d['theta']/math.pi:9.5f} "
            f"{c['a2']:10.5f} {p['a2']:10.5f} {c['rho']:7.4f} {p['rho']:7.4f} {c['eps']:7.4f} "
            f"{c['a2']-d['a1']:7.4f} {p['f']:7.4f}"
        )


# ======================================================================
# Collocation (two-point BVP) versions: robust at large gamma and large s,
# where forward shooting is ill conditioned.
# Real-ified state  y = (Re b, Im b, Re bbar, Im bbar, Re J, Im J).
# ======================================================================
from scipy.integrate import solve_bvp  # noqa: E402

BVP_TOL = 1e-9
BVP_SEED_NODES = 400


def _rhs_real(gamma, omega):
    def f(t, y):
        b = y[0] + 1j * y[1]
        bb = y[2] + 1j * y[3]
        u3 = 4.0 * gamma * (b + bb) ** 3
        db = -omega * b - u3
        dbb = omega * bb + u3
        dJ = bb * db
        return np.vstack([db.real, db.imag, dbb.real, dbb.imag, dJ.real, dJ.imag])

    return f


def _bc_disc(ya, yb):
    b0 = ya[0] + 1j * ya[1]
    bb0 = ya[2] + 1j * ya[3]
    r = b0 * bb0 - 4.0
    return np.array([r.real, r.imag, yb[2], yb[3], ya[4], ya[5]])


def _bc_conn(ya, yb):
    b0 = ya[0] + 1j * ya[1]
    bb0 = ya[2] + 1j * ya[3]
    r = b0 * bb0 - 4.0
    return np.array([r.real, r.imag, yb[2] - yb[0], yb[3] + yb[1], ya[4], ya[5]])


def _ivp_profile(b0, bb0, t0, t1, gamma, omega, n=400):
    ts = np.linspace(t0, t1, n)
    sol = solve_ivp(
        _rhs(gamma, omega), (t0, t1), np.array([b0, bb0, 0.0], dtype=complex),
        method="DOP853", rtol=1e-10, atol=1e-12, t_eval=ts,
    )
    return sol.t, sol.y


def _to_real(yc):
    return np.vstack([yc[0].real, yc[0].imag, yc[1].real, yc[1].imag, yc[2].real, yc[2].imag])


def disc_seed(gamma, s, omega=1.0):
    d = solve_disc(gamma, s, omega)
    t, y = _ivp_profile(d["zeta"], 4.0 / d["zeta"], 0.0, s, gamma, omega)
    return t, _to_real(y)


def conn_seed(gamma, s, omega=1.0):
    c = solve_conn(gamma, s, omega)
    bm = (c["X"] + 1j * c["P"]) / math.sqrt(2.0)
    t, y = _ivp_profile(bm, np.conj(bm), s, 0.0, gamma, omega)
    t, y = t[::-1], y[:, ::-1]
    y = y.copy()
    y[2] = y[2] - y[2][0]  # J measured from tau = 0
    return t, _to_real(y)


def _bvp(kind, gamma, s, omega, guess):
    t, y = guess
    if abs(t[-1] - s) > 1e-14:  # rescale mesh when continuing in s
        t = t * (s / t[-1])
    bc = _bc_disc if kind == "disc" else _bc_conn
    sol = solve_bvp(_rhs_real(gamma, omega), bc, t, y, tol=BVP_TOL, max_nodes=200000)
    if sol.status != 0:
        raise RuntimeError(f"{kind} BVP failed at gamma={gamma}, s={s}: {sol.message}")
    return sol


def disc_from_bvp(sol, gamma, s, omega=1.0):
    zeta = sol.y[0, 0] + 1j * sol.y[1, 0]
    bb0 = sol.y[2, 0] + 1j * sol.y[3, 0]
    J = sol.y[4, -1] + 1j * sol.y[5, -1]
    eps = energy(zeta, bb0, gamma, omega)
    psi = -J - s * eps - 4.0 * np.log(zeta)
    return dict(zeta=zeta, psi=psi, a1=C0 + 2.0 * psi.real, theta=psi.imag, eps=eps)


def conn_from_bvp(sol, gamma, s, omega=1.0):
    b0 = sol.y[0, 0] + 1j * sol.y[1, 0]
    bm = sol.y[0, -1] + 1j * sol.y[1, -1]
    J = sol.y[4, -1] + 1j * sol.y[5, -1]
    X, P = math.sqrt(2.0) * bm.real, math.sqrt(2.0) * bm.imag
    Nm = abs(bm) ** 2
    eps = energy(bm, np.conj(bm), gamma, omega).real
    psi2 = Nm - 2.0 * J.real - 2.0 * s * eps - 4.0 * math.log(abs(b0) ** 2)
    return dict(X=X, P=P, Nm=Nm, rho=Nm / 4.0, eps=eps, a2=C0 + psi2, zeta=b0)


def _unwrap_theta(theta, prev):
    """4 log zeta is defined mod 2 pi i * 4; keep theta continuous along a path."""
    if prev is None:
        return theta
    k = round((prev - theta) / (2.0 * math.pi))
    return theta + 2.0 * math.pi * k


def continuation_bvp(gammas, s, omega=1.0, seeds=None):
    """Follow both saddles along a monotone list of gammas (collocation)."""
    g0 = gammas[0]
    gd, gc = seeds if seeds is not None else (disc_seed(g0, s, omega), conn_seed(g0, s, omega))
    out = []
    prev_theta = None
    for g in gammas:
        sd = _bvp("disc", g, s, omega, gd)
        sc = _bvp("conn", g, s, omega, gc)
        # resample onto a fixed mesh so nodes do not pile up along the path
        tt = np.linspace(0.0, s, BVP_SEED_NODES)
        gd = (tt, sd.sol(tt))
        gc = (tt, sc.sol(tt))
        d = disc_from_bvp(sd, g, s, omega)
        d["theta"] = _unwrap_theta(d["theta"], prev_theta)
        prev_theta = d["theta"]
        out.append((g, d, conn_from_bvp(sc, g, s, omega)))
    return out, (gd, gc)
