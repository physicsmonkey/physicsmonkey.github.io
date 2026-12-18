# K = ∞ rate functions from complex classical trajectories

This folder supports the "Saddle points" and "Phase boundary" sections of
`../c-vs-d-2.md`. It computes the exact large-$K$ exponential rates of the two
weights of the oscillator wormhole model,

$$a_1=\lim_{K\to\infty}\frac1K\log\frac{A_1^{\rm env}}{(4K)!},\qquad
a_2=\lim_{K\to\infty}\frac1K\log\frac{A_2}{(4K)!},$$

and the oscillation phase $\theta$ of the disconnected amplitude, as functions
of $\gamma$ and $s$.

## Setup

With $a=\sqrt K\beta$ the Hamiltonian is $H=K\,h$ with
$h=\omega\bar\beta\beta+\gamma(\beta+\bar\beta)^4$ up to $O(1/K)$ ordering
terms, so $1/K$ plays the role of $\hbar$. In the Euclidean coherent-state
path integral $\beta$ and $\bar\beta$ are independent and obey

$$\dot\beta=-\omega\beta-4\gamma(\beta+\bar\beta)^3,\qquad
\dot{\bar\beta}=\omega\bar\beta+4\gamma(\beta+\bar\beta)^3 .$$

A Fock boundary state $(a^\dagger)^{4K}|0\rangle$ is written as a contour
integral over coherent states, whose saddle condition is $\bar\beta\beta=4$.

- **Disconnected.** $\bar\beta(0)\beta(0)=4$, $\bar\beta(s)=0$. The solution
  is complex and comes with its complex conjugate. With $\zeta=\beta(0)$ and
  $\varepsilon$ the conserved value of $h$,
  $\Psi_1=-\int_0^s\bar\beta\dot\beta\,d\tau-s\varepsilon-4\log\zeta$,
  $a_1=4\log4-4+2\,\mathrm{Re}\,\Psi_1$, $\theta=\mathrm{Im}\,\Psi_1$.
- **Connected.** $\bar\beta(0)\beta(0)=4$ and a real phase-space point at the
  midpoint, $\bar\beta(s)=\beta(s)^*$. With $N_m=|\beta(s)|^2$,
  $\Psi_2=N_m-2\,\mathrm{Re}\int_0^s\bar\beta\dot\beta\,d\tau-2s\varepsilon-4\log|\beta(0)|^2$,
  $a_2=4\log4-4+\Psi_2$, and $\rho=N_m/4$ is the fraction of quanta present
  at the midpoint.

## Files

- `saddles.py` — both boundary-value problems, solved two ways: Newton
  shooting on the initial-value problem (`solve_disc`, `solve_conn`) and
  collocation (`continuation_bvp`, built on `scipy.integrate.solve_bvp`). The
  two agree to $10^{-12}$ for $10^{-3}\le\gamma\le0.3$ at $s=1$. Shooting
  fails for $\gamma\gtrsim20$ at $s=1$ and for $\gamma\gtrsim0.05$ at $s=2$;
  collocation works over the whole range used. `pert_rates` gives the
  leading-order perturbative rates of the first entry.
- `make_tables.py` — writes
  - `outputs/rates_s1.csv`, `rates_s0.5.csv`, `rates_s2.csv`: $a_1$, $\theta$,
    $a_2$, $f=a_2-a_1$, $\rho$ and saddle data against $\gamma$, with the
    leading-order perturbative rates alongside;
  - `outputs/boundary_s1.csv`, `boundary_s0.5.csv`, `boundary_s2.csv`: the
    critical coupling $\gamma_*(\delta)$ and $\rho$ at the transition;
  - `outputs/boundary_vs_s.csv`: $\gamma_*$ at $\delta=1$ against $s$.
- `large_delta.py` — the dilute corner $\delta\gg1$ (section "The dilute
  limit" of the entry). Writes
  - `outputs/first_order.csv`: check of the analytic first-order connected
    saddle, $a_2=-8\omega s+\gamma A(s)$ and $1-\rho=\gamma Q(s)$, against
    collocation at small $\gamma$ for $s=0.25,0.5,1,2,3$, with the
    $O(\gamma)$ coefficient of $a_1$ from collocation and from the closed
    form of the GPT-6 report (`a1_coeff`), and $c_\theta$ in the report's form;
  - `outputs/large_delta_s1.csv`, `large_delta_s0.5.csv`, `large_delta_s2.csv`:
    $\gamma_*$ for $2\le\delta\le16$ from the saddles, from leading order and
    from the closed form $\gamma_0e^{-\delta/2}$, with $1-\rho_*$, $24\gamma_*$
    and $\theta+\pi$ at the transition;
  - `outputs/threshold_s1.csv`: the boundary at fixed $g$ and $\Delta I$, that
    is $\gamma f(\gamma)=g\,\Delta I$, with $\delta_*$ and $K_{\min}/\Delta I$.
- `strong_coupling.py` — continues both solutions to $\gamma=3\times10^5$ at
  $s=1$ (paragraph "Strong coupling" of the entry; added after the GPT-6
  report, which went to $10^4$). Writes `outputs/strong_coupling_s1.csv` with
  $f$, $\gamma f$, the slope $d(\gamma f)/d\gamma$ from the report's identity
  $4\log(|\zeta_d|^2/|\zeta_c|^2)$, and $\rho$. Prints the consistency of
  that identity with a finite difference of $\gamma f$, the change under a
  looser collocation tolerance, and fits of the tail.
- `make_figures.py` — writes `figures/phase_boundary.svg` and
  `figures/rate_advantage.svg`.

## Checks

- As $\gamma\to0$ the rates reduce to the leading-order formulas of the first
  entry, and $\theta\to-\pi$, which is the sign $(-1)^K$ of the leading
  amplitude.
- The first correction to the phase is derived analytically in the entry,
  $\theta=-\pi-c_\theta\sqrt\gamma$ with $c_\theta=5.2092$ at $\omega=s=1$;
  the tables give $5.205$ at $\gamma=10^{-4}$. The formula also matches at
  $s=1/2$ ($4.601$ against $4.598$) and $s=2$ ($5.331$ against $5.331$).
- $f=a_2-a_1>0$ everywhere, as the Cauchy–Schwarz inequality requires, and
  $f$ decreases monotonically in $\gamma$.
- The first-order connected formulas (`A_coeff`, `Q_coeff` in
  `large_delta.py`) match collocation to four digits or better at all five
  values of $s$. The $O(\gamma)$ coefficient of $a_1$ has the closed form
  $(48/I)(3\langle T\rangle^2-4\langle T^2\rangle)$ derived in the GPT-6
  report: $-10.088,\,-16.700,\,-22.479,\,-23.964,\,-23.999$ at
  $s=0.25,0.5,1,2,3$. Collocation gives
  $-10.088,\,-16.699,\,-22.479,\,-23.965,\,-24.080$. The last value is off
  because the coefficient is a difference of nearly equal actions divided by
  $\gamma=7.6\times10^{-11}$; the closed form is the one to use.
- $\gamma f(\gamma)$ is monotone increasing over $10^{-7}<\gamma<300$ at $s=1$
  and reaches $0.120$ at the upper end (`large_delta.py`).
- `strong_coupling.py`: $\gamma f$ keeps increasing up to $3\times10^5$,
  through $0.1249$, $0.1309$, $0.1346$, $0.1357$ at
  $\gamma=10^3,10^4,10^5,3\times10^5$ (the report has $0.12489$ and $0.13094$
  at $10^3$ and $10^4$). The report's slope identity agrees with a finite
  difference of $\gamma f$ to $3\times10^{-4}$ along the path, and loosening
  the collocation tolerance from $10^{-9}$ to $10^{-8}$ changes $\gamma f$ by
  less than $10^{-6}$. The logarithmic slope falls as $\gamma^{-p}$ with $p$
  drifting from $0.17$ to $0.24$, and fits of the tail to
  $F_\infty-c\gamma^{-p}$ give $F_\infty=0.1396$ to $0.1402$ depending on the
  window. So $\gamma f$ appears to converge to about $0.14$. This is an
  extrapolation on one branch. Tolerances tighter than $10^{-9}$ fail in
  `solve_bvp` at large $\gamma$, so the error estimate rests on the two
  checks above.
- Comparison with exact arithmetic at finite $K$ is in `../calculation-1`.

## To rerun

```bash
python make_tables.py     # a few minutes
python make_figures.py
python large_delta.py     # 15 s; needs outputs/rates_s1.csv
python strong_coupling.py # 1 min
```

## Status

Complete for $\omega=1$. Only the saddle continuously connected to the
perturbative one at small $\gamma$ is followed; the agreement with the exact
numerics over $0.003\le\gamma\le0.3$ at $s=1$ shows it is the dominant one
there. Outside that range, and at other $s$ beyond the two spot checks in
`../calculation-1`, dominance is assumed, not tested. This includes all of
`strong_coupling.py`. The other complex solutions have not been enumerated
and the contour deformation has not been shown. At small $\gamma$ the
closed forms of `large_delta.py` are tested against exact arithmetic for
$1\le K\le30$ in `../calculation-1/large_delta_check.py`.
