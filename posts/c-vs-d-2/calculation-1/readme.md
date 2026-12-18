# Finite-K weights by integer fixed-point arithmetic

This folder supports the "Exact numerics" section of `../c-vs-d-2.md`. It
computes the two weights of the oscillator wormhole model,

$$b(s)=\langle 0|e^{-sH}|4K\rangle,\qquad a_2(s)=\langle 4K|e^{-2sH}|4K\rangle,
\qquad H=\omega a^\dagger a+\frac{\gamma}{K}(a+a^\dagger)^4,$$

so that $A_1=(4K)!\,b^2$ and $A_2=(4K)!\,a_2$, for $K$ up to 200, and
compares them with the $K=\infty$ rate functions of `../calculation-2`. The
recurrence is integer fixed point in a truncated Fock space. Floating point
enters only in the spectral bound that sets the rescaling, in the choice of
Chebyshev order, and in the final logarithms. The entry calls the results
"exact" in the sense of the convergence checks below.

## Method

`exact_engine.py` expands $e^{-sH}$ in Chebyshev polynomials of the rescaled
Hamiltonian $x=(H-c)/d$ (spectrum inside $[-1,1]$ by a Gershgorin bound),

$$e^{-sH}=e^{-sc}\Big[I_0(sd)+2\sum_{k\ge1}(-1)^kI_k(sd)\,T_k(x)\Big].$$

The vectors $T_k(x)|4K\rangle$ are bounded by one, so they are stored as
fixed-point integers with $P=16K\max(1,\omega s)+260$ fractional bits (Python big integers in
NumPy object arrays). There is no Taylor-series blow-up, and the only
precision needed is the number of bits by which $b$ is small. The Bessel
weights come from Miller's backward recurrence, also in integers. The moments
$\langle 0|T_k|4K\rangle$ and $\langle 4K|T_k|4K\rangle$ give $b$ and $a_2$;
the second set uses the doubling identities $T_{2k}=2T_k^2-1$,
$T_{2k+1}=2T_{k+1}T_k-T_1$. Only the even Fock sector is kept, cut off at
$n_{\max}=4K+80$.

Checks made:

- Agreement with the 40-digit eigensolver data of the first entry
  (`conn-vs-disconn/calculation-2/outputs/diagnostic_K15.csv`) to all nine
  printed decimals of $\log A_1$ and $\log A_2$ at six values of $\gamma$.
- At $K=40$ and $K=100$, $\gamma\in\{0.01,0.04,0.15\}$: raising $P$ by 400 bits
  or $n_{\max}$ by $2K+40$ changes the logarithms by less than $10^{-12}$;
  lowering $n_{\max}$ to $4K+24$ changes them by at most $2\times10^{-9}$.
- The GPT-6 report of 2026-12-18 compared the engine with an independent
  60-digit diagonalization at four points with $K\le10$ (agreement to
  $5\times10^{-14}$ in the logarithms) and repeated the convergence test at
  seven points with $K\le60$ ($3\times10^{-13}$). The cutoff has not been
  separately tested at $K=140$ and $200$.

## Files

- `exact_engine.py` — the engine. `compute(K, gamma, s_list)` returns the sign
  of $b$, $\log|b|$ and $\log a_2$; `midpoint_occupation(K, gamma, s)` returns
  the Fock distribution of $e^{-sH}|4K\rangle$.
- `scan.py` — scans $\gamma$ on a logarithmic grid in parallel and writes
  `outputs/scan_<tag>_K<K>.csv` (`gamma, sign_b, log_abs_b, log_a2`).
- `analyze.py` — compares the scans at $s=1$ with the saddle rates: flattened
  amplitude, zeros, envelope, finite-$K$ crossover, prefactors. Writes
  `outputs/crossover_vs_K.csv`, `outputs/zeros_K<K>.csv`,
  `outputs/prefactors.csv`.
- `check_other_s.py` — the same prefactor test at $s=1/2$ and $s=2$.
- `large_delta_check.py` — the dilute corner (section "The dilute limit" of
  the entry). For $\delta=6,8,12,16,20$ and $K=1,\dots,30$ at $s=1$ it solves
  $A_1=A_2e^{-K\delta}$ exactly, with no envelope, and compares with
  $\gamma_*=(K/I)\,[(K!)^2/(4K)!]^{1/2K}e^{-4\omega s-\delta/2}$ and with its
  $K=\infty$ limit. It also records whether $b$ still has the leading-order
  sign $(-1)^K$ at the crossover, which fails once $K^2\gamma_*\gtrsim0.09$.
  Writes `outputs/large_delta_check.csv`.
- `fixed_g_scan.py` — which integers $K$ win at fixed coupling $g$ and fixed
  action cost $\Delta I$ (paragraph "Integer $K$" of the entry; added after
  the GPT-6 report, which gave the example $g=0.01$, $\Delta I=3$). Evaluates
  $\log(A_2/A_1)-\Delta I$ at $\gamma=gK$ for $(g,\Delta I)=(1/100,3)$,
  $(1/1000,30)$, $(1/3000,90)$ and prints the smooth $K_{\min}$ and the slope
  $D=d(\gamma f)/d\gamma$ from the saddle table. Writes
  `outputs/fixed_g_scan.csv`. Result: the winner is not monotone in $K$. The
  connected weight wins for every $K$ above $6$, $25$, $71$ (smooth
  $K_{\min}=2.3$, $23.3$, $70.0$) and also at $K=\{2,4,5\}$, $\{24\}$,
  $\{56,66,69\}$, within the scanned ranges $1$–$30$, $8$–$45$, $30$–$95$. A
  fourth case, $g=0.03$, $\Delta I=6$ (the example of the second GPT-6
  report), has $g\,\Delta I=0.18$, above the apparent limit $0.14$ of
  $\gamma f$, so the smooth rate has no crossing; the connected weight still
  wins at $K=9,14,38,59$ for $1\le K\le60$.
- `midpoint_check.py` — $\langle n\rangle/4K$ of $e^{-sH}|4K\rangle$ at
  $K=10,20,40,60$ and $\gamma=0.005,0.035$, extrapolated in $1/K$ and compared
  with the saddle $\rho$. Writes `outputs/midpoint_occupation.csv`.
- `make_figures.py` — writes `figures/rates_exact_vs_saddle.svg`,
  `figures/flattened_amplitude.svg`, `figures/crossover_vs_K.svg`.

## Scans in `outputs/`

| tag | $s$ | $K$ | $\gamma$ range |
|---|---|---|---|
| `s1` | 1 | 10, 12, 14, 15, 16, 18, 20, 25, 30, 40, 50, 60, 80, 100 | 0.003 – 0.3 |
| `s1` | 1 | 140 | 0.012 – 0.1 |
| `s1` | 1 | 200 | 0.022 – 0.055 |
| `s0.5` | 1/2 | 30, 60 | 0.01 – 1.5 |
| `s2` | 2 | 30, 60 | 0.0001 – 0.05 |

## How the envelope is defined

The saddle analysis gives $b\simeq R\,e^{Ka_1(\gamma)/2}\cos(K\theta(\gamma)+\alpha)$
with $R$ and $\alpha$ slowly varying. `analyze.py` divides the exact $b$ by
$e^{Ka_1/2}$ to get the flattened amplitude $r$ and sets
$R^2=r^2+(dr/d\phi)^2$ with $\phi=K\theta(\gamma)$. This is smooth in $\gamma$
and correct up to relative $O(1/K)$. The finite-$K$ crossover solves
$\log a_2-K\delta=Ka_1+\log R^2$. For comparison the script also reproduces the
envelope of the first entry (straight lines through the local maxima of
$\log A_1$), and a cycle-averaged variant ($R^2\to R^2/2$).

## To rerun

```bash
python scan.py 10 12 14 15 16 18 20 25 30 40 50 60 80 100      # about 12 min on 30 cores
python scan.py 140 --lo 0.012 --hi 0.1 --pts 420               # about 7 min
python scan.py 200 --lo 0.022 --hi 0.055 --pts 200             # about 15 min
python scan.py 30 60 --s 1/2 --tag s0.5 --lo 0.01 --hi 1.5 --pts 300
python scan.py 30 60 --s 2 --tag s2 --lo 0.0001 --hi 0.05 --pts 300
python analyze.py && python check_other_s.py && python make_figures.py
python large_delta_check.py                                    # 10 s
python fixed_g_scan.py                                         # 15 s on 30 cores
python midpoint_check.py                                       # a few seconds
```

`analyze.py`, `fixed_g_scan.py` and `midpoint_check.py` need
`../calculation-2/outputs/rates_s1.csv`.

## Status

Complete for $\omega=s=\delta=1$. The scans at $s=1/2$ and $s=2$ test the
saddle rates only at $K=30$ and $60$. The large-$\delta$ check and the
fixed-$g$ scan are at $s=1$ only.
