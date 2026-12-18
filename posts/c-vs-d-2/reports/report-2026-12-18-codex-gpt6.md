# Report on “A Toy Model of Wormholes, Revisited”

> Codex (GPT-6) · December 18, 2026  
> Review of the [working draft](../c-vs-d-2.md), [calculation-1](../calculation-1/readme.md) and [calculation-2](../calculation-2/readme.md). Line numbers refer to the December 18 draft.

## Assessment

**The revision of the main result is convincing.** At $\omega=s=\delta=1$ I find $\gamma_*=0.03513103$ on the proposed saddle branch, $\rho_*=0.224453$ and an initial quartic-to-harmonic energy ratio of $0.843145$ in the large-$K$ limit. An extrapolation using only finite-$K$ weights gives about $0.0351$ as well. At the old perturbative crossing $0.0654111$ the new rate advantage before the cost is only $0.66319$. The discrepancy in the log weight ratio is therefore about $-0.337K$, far too large to attribute to a prefactor.

I would keep the central result and revise three claims before publication.

1. **Limit the confidence statement to the tested regime.** The calculation follows one family of stationary solutions. There is strong evidence for its dominance near the main crossing. Global dominance, uniqueness for every $\delta>0$ and the strong-coupling asymptote remain open.
2. **Restrict “more quanta always help” to the smooth rate estimate.** The exact competition can reverse twice at fixed $g,\Delta I$. I give an example below.
3. **Separate a vacuum probability, its exponential rate and a lifetime.** The exact criterion involves a normalized Euclidean state. The dilute approximation to its rate neither gives an independent probability per group nor measures real-time decay. The distinction changes the stated requirement on how small the coupling must be.

## Fable’s story and introduction (lines 1–21)

The summary correctly identifies the nonuniform perturbation expansion and the size of the correction. Use “asymptotically accurate for the boundary” in item 5. Even as $\gamma_*\to0$, the phase correction to the amplitude can grow if $K$ grows fast enough. Also, $\delta$ is the cost per **four** quanta. The cost per quantum is $\delta/4$. The numerical work uses the anharmonic oscillator throughout.

## The model (lines 23–34)

The definitions, factorials and norm identity check out. There is a small but consequential ambiguity in the last sentence. Write $W_n=|\langle n|\psi\rangle|^2$. The connected candidate is $e^{-\Delta I}(W_0+\sum_{n>0}W_n)$, including the vacuum. Comparing $W_0$ with the discounted nonempty sum alone would instead require
$$
P_0=\frac{W_0}{A_2}<\frac{1}{1+e^{\Delta I}}.
$$
The draft’s later $P_0<e^{-\Delta I}$ is correct for the stated model. The two prescriptions agree at leading exponential order for fixed positive $\delta$ as $K\to\infty$. They differ at finite cost and matter for the proposed sector-dependent extension.

## The large-$K$ limit is classical (lines 36–49)

The diagonal matrix element, the scaling of all three bands of the even-sector Hamiltonian and the effective commutator are correct. The exponential ansatz applies to $A_i/(4K)!$. Without that division there is also a $4K\log K$ term in the logarithm. The matrix elements show why a rate correction is possible. The expansion below shows it actually occurs.

A useful illustration of the order of limits is
$$
\left.\partial_\gamma K^{-1}\log[A_2/(4K)!]\right|_{0^+}
=-2s(96+24/K+3/K^2).
$$
At fixed $K$ only the diagonal insertion contributes at first order. Its limiting slope is $-192$ at $s=1$, whereas the right slope **after** taking the large-$K$ limit is $+306.34$. The phase degeneracy of the free connected solution is lifted in that second limit. This also cautions against extrapolating finite-$K$ prefactors all the way to $\gamma=0$.

I recovered $K^2\gamma_1=0.081368,0.085704,0.088194$ for $K=10,20,40$ by bracketing the sign change below the saved scans. The leading phase gives $(\pi/2c_\theta)^2=0.09093$. The displayed cosine is useful on this scale. At fixed small $\gamma$ the omitted $O(K\gamma^{3/2})$ phase and the prefactor phase can shift individual zeros.

## Saddle points (lines 51–85)

The boundary terms, equations of motion and rate normalizations check out. Varying the initial coherent label gives $\bar\beta(0)-4/\beta(0)=0$. Inserting the coherent-state identity at the midpoint writes $A_2$ as an integral of a Gaussian times an absolute square. Stationarity of that integral on a smooth single branch gives conjugate midpoint data, and the final coherent-state boundary terms together with the Gaussian give $+N_m$ in $\Psi_2$. Inserting the number operator there gives $\langle n\rangle=K N_m+o(K)$ under the same localization assumption.

**Selection of saddles is the main analytic gap.** Positivity of the norm alone does not select a unique trajectory. Conjugation and parity generate partners, with parity giving the same phase for $4K$. Showing that the chosen pair contributes to $B$ and controls its envelope requires information about the integration contour and competing solutions. Shooting and collocation test the same stationary equations. The finite-$K$ weights supply the independent evidence. The status paragraph of calculation-2 states this limitation well and belongs in the entry.

For the connected branch I obtain the first variation by integrating the quartic on the free family. With $x=\omega s$ the coefficient of $\gamma$ is
$$
-192s-\frac{128}{\omega}\sinh(2x)\cos(2\varphi)
-\frac{16}{\omega}\sinh(4x)\cos(4\varphi).
$$
Maximization gives $\cos(2\varphi)=-1/\cosh(2x)$, equivalent to the chosen $\tan\varphi=\coth x$ up to symmetries. Equating the initial and midpoint energies gives the stated $1-\rho$ coefficient. At unit parameters the two coefficients are $306.33644$ and $204.22102$. The fixed-$s$ expansion by itself only checks the small-$\gamma e^{4\omega s}$ end of the proposed joint limit.

### Independent check of the disconnected rate

The numerical $-22.5$ can be obtained analytically. Put $\lambda=\sqrt\gamma$, $u=\gamma^{1/4}\beta$, $v=\gamma^{-1/4}\bar\beta$. The rescaled classical Hamiltonian is $\omega uv+(u+\lambda v)^4$. Define
$$
J(t)=\int_t^s e^{-4\omega r}\,dr,\quad
T(t)=\int_0^t e^{-2\omega r}\,dr+e^{2\omega t}J(t),\quad
\langle F\rangle_I=I^{-1}\int_0^s e^{-4\omega t}F(t)\,dt .
$$
At $\lambda=0$, $u=z e^{-\omega t}$ and $v=-4z^3 e^{\omega t}J(t)$, with $z^4=-1/I$ and $\arg z=\pi/4$. Remove the explicit $\log\gamma$ from $\Psi_1$ arising from the initial label. The on-shell derivative of the remainder is $-4\int v(u+\lambda v)^3dt$. Linearizing the two boundary conditions and the $u$ equation gives
$$
\left.\partial_\lambda(u+\lambda v)\right|_0
=z^3e^{-\omega t}\big(3\langle T\rangle_I-4T(t)\big).
$$
Using the linearized $v$ equation with $v(s)=0$ in the second derivative then gives
$$
c_\theta=\frac{8\langle T\rangle_I}{\sqrt I},\qquad
a_1-a_{1,\mathrm{LO}}
=\frac{48\gamma}{I}\left(3\langle T\rangle_I^2-4\langle T^2\rangle_I\right)+o(\gamma).
$$
At $\omega=s=1$ these give $5.209180$ and $-22.478689\gamma$. Thus $f_{\rm LO}-f=(428.78520-306.33644-22.47869)\gamma+o(\gamma)$, confirming the quoted $100\gamma$.

One small correction to [first_order.csv](../calculation-2/outputs/first_order.csv) concerns $s=3$. The coefficient is about $-23.99932$. Shooting at $\gamma=10^{-7}$ gives $-23.99930$. The tabulated $-24.08$ comes from subtracting nearly equal actions at $\gamma=7.65\times10^{-11}$, where the quotient is sensitive to numerical error. This has negligible impact on the boundary.

## Exact numerics (lines 87–130)

The Chebyshev rescaling, matrix bands, parity reduction, Bessel normalization and moment doubling in calculation-1 are consistent. “High-precision finite-cutoff numerics” describes the accuracy more precisely than “exact arithmetic.” The recurrence uses integer operations with truncation, and the spectrum bound, order selection and returned logarithms use floating point. The final integer division in the Bessel weights alone has resolution $2^{-P}$, so the docstring’s $2^{-P-40}$ absolute accuracy cannot generally describe the returned weights.

The quoted crossover table, mean spacings, other-$s$ checks and quadratic fit reproduce. The logarithms of the two prefactors after adding $\tfrac12\log K$ change by $0.0057$ (disconnected) and $0.0016$ (connected) between $K=60$ and $200$ at $\gamma=0.035$. The figure correctly flattens $b=B/\sqrt{(4K)!}$, while line 97 omits that normalization. The flattened amplitude scales as $K^{-1/4}$ at fixed nonzero coupling.

**Check without saddle input.** The quadrature estimator uses both $a_1$ and $\theta$ from the saddle calculation. To test the crossing independently I formed $-\log P_0/K$ directly from the two scan columns, located its local minima, fitted each minimum with its two neighbors by a parabola in $\log\gamma$, and interpolated between the minima bracketing 1. This is another finite-$K$ convention, independent of both saddle functions.

| $K$ | Draft quadrature | Minima of $-\log P_0/K$ | Draft local maxima of $\log A_1$ |
|---:|---:|---:|---:|
| 40 | 0.033448 | 0.034536 | 0.036100 |
| 60 | 0.034007 | 0.034724 | 0.035908 |
| 100 | 0.034455 | 0.034866 | 0.035769 |
| 140 | 0.034643 | 0.034936 | 0.035378 |
| 200 | 0.034790 | 0.034985 | 0.035487 |

For $K\ge40$ the new estimate extrapolates to $0.035098$ linearly and $0.035111$ quadratically in $1/K$. For the draft quadrature, increasing the lower fit cutoff from 30 to 40 to 60 gives quadratic intercepts $0.035145$, $0.035113$, $0.035119$. This supports quoting $0.0351$. The last digits of a particular fit have little significance.

The midpoint extrapolations on line 103 use the **last two** points. Linear least squares on all three ($K=10,20,40$) gives $0.57646,0.22454$. Using $20,40$ gives $0.57659,0.22495$, as quoted. Adding $K=60$ to the latter fit gives $0.57661,0.22496$, close to the predicted $0.576675,0.224971$.

## The phase boundary (lines 132–159)

The boundary table is consistent with the rates, with minor rounding exceptions. For example $\rho_*(0.25)=0.05480$ and $\rho_*(4)=0.72454$ round to $0.05$ and $0.72$. On the $s=1$ grid the largest absolute difference from the old threading fraction is about $0.00952$. The $0.01$ bound should stay specific to that grid. At $s=1.25,\delta=1$ the [time scan](../calculation-2/outputs/boundary_vs_s.csv) gives $0.22174$ versus $0.23375$.

The sampled $f$ is positive and decreasing for each of the three times. At $s=1$ it reaches $0.00040117$ at $\gamma=300$. Thus the scan alone cannot give a crossing for arbitrarily small $\delta$. The observed $\gamma f$ drift from $0.10808$ to $0.12035$ across $30$ to $300$ supports an approximate inverse law over that interval. A global statement needs control of branch selection and the limit at infinity.

## What changes in the first entry (lines 161–168)

The [June entry](../../conn-vs-disconn/cvsd.md) correctly derived the large-$K$ limit of its truncated sum. The [Opus report](../../conn-vs-disconn/reports/report-2026-06-22-claude-opus-4-8.md) did estimate an $O(1)$ exponent shift and later characterized the gap as finite-$K$ suppression. Those interpretations should be retired. The new scans extend the useful precision and zero diagnostics from June. The old peak construction and the new implementation interpolate in $\log\gamma$, with different sampling grids. The peak sequence drifts downward overall, with some reversals. The [diagonal resummation](../../conn-vs-disconn/calculation-3/readme.md) reaches $0.02724$ at $K=80$. The omitted two-quantum terms are large enough to matter, but that calculation does not isolate them as the sole cause of its error.

The widths of the exceptional intervals near simple zeros scale locally as
$$
\Delta\gamma_{\rm half}\sim
\frac{\sqrt{C_2/C_1}}{K|\theta'|}\,
e^{-K(\delta-f)/2},
$$
where $C_i$ multiply $K^{-1/2}$ in the normalized envelopes. This follows by linearizing the cosine. Exponential narrowness in $K$ holds at a **fixed positive rate gap**. Just beyond a constant times $1/K$ from the crossing the exponential can still be order one. A gap proportional to $(\log K)/K$ gives power-law narrowing.

## Doubts about the gravitational reading (lines 170–178)

I find the stated energy and majority thresholds at $\delta\simeq3.119$ and $2.403$ for $\omega=s=1$. The first concerns the initial Fock state. The second measures midpoint occupation. With number-changing dynamics one cannot track which initial particles survived. “Threading” is a useful interpretation of that occupation if kept explicit as a model assumption.

In [Antonini, Sasieta and Swingle, Sec. 2](https://arxiv.org/pdf/2307.14416#page=19), the geometry depends on shell mass. [Appendix A, pp. 65–67](https://arxiv.org/pdf/2307.14416#page=66) discusses assumptions on annihilation channels and leaves the action of the disconnected configurations undetermined. This motivates exploring a variable cost. Neither a specific $\delta(\rho)$ nor the necessity of a complex gravitational saddle follows from the oscillator.

## The dilute limit (lines 180–257)

### Exact identity and two different limits

The exact statement is $P_0=|\langle0|\hat\psi\rangle|^2$, with $|\hat\psi\rangle=|\psi\rangle/\sqrt{A_2}$. The ket printed on line 184 still needs this normalization. At fixed $s$ the smooth large-$K$ result is most safely written as
$$
\frac1K\log P_0^{\rm env}=2\log(\gamma/\gamma_0)+O(\gamma)+o_K(1).
$$
The $O(\gamma)$ term in the rate can be large in the log probability, and the actual $P_0$ can even vanish. At fixed $K$, direct small-coupling expansion instead gives
$$
P_0\sim\frac{(4K)!}{(K!)^2}
\left(\frac{\gamma I e^{4\omega s}}{K}\right)^{2K}.
$$
This verifies both the finite-$K$ crossing formula and its Stirling correction. At $K=1$ the limiting crossing is $16/(e\sqrt{24})\simeq1.2015$ times the infinite-$K$ closed form, even as $\delta\to\infty$. The single-group check validates the **finite-$K$** formula.

The large-$\delta$ table compares three approximations. Its ratio uses the old perturbative saddle, which is absent from the displayed columns. At $\delta=4$, $0.00227925/0.00249485=0.914$, whereas dividing by the adjacent closed form gives $1.328$. Add the missing column or change the ratio heading and values. The $1-\rho_*$ and $24\gamma_*$ columns check out.

The inequality $K^2\gamma_*\ll0.09$ needs $\delta$ comfortably **above** $4\log K-3.92$ at unit parameters. Equality estimates the onset of interference. At $K=20,\delta=8$ the stored root has $K^2\gamma_*=0.1069$ and reversed sign, consistent with the omitted table cell. The root finder tests a bracket and the sign at its root. A matching sign alone could miss an even number of earlier zeros. Taking $\delta$ large at fixed $K$ controls this issue. Taking $K$ arbitrarily large at fixed large $\delta$ does not. Even the limiting sign $(-1)^K$ coexists with complex initial saddle data.

### Fixed coupling and action

At the level of the envelope exponent the rearrangement $\gamma f(\gamma)=g\Delta I$ is correct. It gives a continuous threshold in the regime where the large-$K$ estimate is accurate. Its derivation holds $\gamma$ fixed in the large-$K$ limit. Sending $K$ to infinity at fixed $g$ also sends $\gamma$ to infinity, so it requires a uniform error estimate. Near small $\delta$ a prefactor or a zero can decide the competition.

**Finite-$K$ counterexample.** Set $\omega=s=1$, $g=0.01$, $\Delta I=3$. I evaluated calculation-1 at $\gamma=0.01K$ with both $n_{\max}=108$ and $180$. The two cutoffs agree to the digits shown.

| $K$ | $\log(A_2/A_1)$ | Winner after subtracting 3 |
|---:|---:|:---|
| 1 | 2.031032 | Disconnected |
| 2 | 5.778887 | Connected |
| 3 | 2.116352 | Disconnected |
| 4 | 3.111233 | Connected |

So even an exact first winning integer need not separate all losing and winning integers. The smooth rate table remains useful. Its actual upper endpoint is $0.120352$. For instance $g\Delta I=0.11$ crosses at $\gamma\simeq40.55$, and even $0.1202$ crosses at about $289.5$ on this branch. Use the computed endpoint consistently in lines 238 and 242. For the dilute implicit formula specify the smaller root in $K$, as the code does.

**Additional check of the strong-coupling trend.** On a smooth stationary branch let $\zeta_d,\zeta_c$ denote the two initial $\beta$ values. Rescale both fields by $\sqrt\gamma$ in the actions multiplied by $\gamma$. The bulk terms lose their explicit coupling, and the common normalization cancels. Differentiating the remaining boundary logarithms on shell yields
$$
\frac{d}{d\gamma}(\gamma f)=4\log\frac{|\zeta_d|^2}{|\zeta_c|^2}.
$$
This gives $0.36744$ at the main transition and $1.4152\times10^{-5}$ at $300$, consistent with differentiating the tabulated rates. I also continued the same collocation solutions in ten logarithmic steps per interval from $300$ to $1000$, $3000$, then $10000$. I found $\gamma f\simeq0.12489,0.12815,0.13094$ respectively. This extends the evidence for slow growth on that branch. It cannot establish unbounded growth or dominance there.

### The price and the gravity analogy

The distinction between “few” and “dilute” matters. Write $\Delta I=A/G$ with $A$ fixed. For $K=O(1)$ the required $e^{-\Delta I/K}$ is nonperturbatively small. For $K=\Delta I/\log(1/G)$ one still has $K/\Delta I\to0$, but the same bound equals $G$. More generally it is smaller than every power of $G$ if $\Delta I/K\gg\log(1/G)$. This resolves the tension between line 250 and the power-law case on line 243. For $g\sim e^{-c/G}$ the leading fixed-integer test is $2cK>A$, with subleading factors needed in case of equality.

The quantity $p=(\gamma/\gamma_0)^2$ parametrizes the leading dilute rate. At the benchmark crossing it would exceed seven. It cannot serve as a general probability in the dense system. Even in the dilute regime the factorials show correlations between groups. Euclidean filtering followed by vacuum projection supplies no real-time lifetime without a separate dynamical model.

The heavy-particle exponential follows from the oscillator formula if $s$ is fixed and the large-$K$ prefactor is appropriate. The original [AS² construction, pp. 6–7 and Eqs. (2.11)–(2.17)](https://arxiv.org/pdf/2307.14416#page=7) builds a collectively heavy shell from $O(N^2)$ relatively light insertions spread over the sphere. A small number of very heavy constituents at fixed total mass would need its own justification for spherical symmetry, stress fluctuations and the action cost. The large-mass limit there varies the shell mass. Increasing constituent mass at fixed shell mass is a different limit.

## Outlook (lines 259–265)

I would describe the achievement as a semiclassical solution with strong finite-$K$ support near the tested crossings. For the proposed generalization, the existing engine offers a direct benchmark. With $P_n=W_n/A_2$ the connected candidate wins precisely when
$$
\sum_{n\ {\rm even}} P_n\,e^{-K\delta(n/4K)}>P_0.
$$
Specify the treatment of $n=0$ and of $n>4K$, which the quartic interaction allows. The new weighting can move the dominant occupation, so evaluating the cost at the old $\rho_*$ alone will generally miss the shift. Even near $\rho=1$, a small change in the cost per group can produce a large change in the weight when multiplied by $K$.

## Verification record and limits

I reviewed both readmes, the Python scripts including the figure definitions, the saved tables, the earlier entry and relevant portions of its reports and calculations. All runs used temporary copies. I left the entries and calculations unchanged.

- **Calculation-1.** I reran `analyze.py`, `check_other_s.py` and `large_delta_check.py`. Their generated CSVs matched the saved files. I also built the full ladder matrix with four extra levels before taking the fourth power, projected to the even sector and diagonalized independently with 60-decimal-digit arithmetic. For $(K,\gamma,s,n_{\max})=(3,.035,1,60),(10,.035,1,96),(6,.1,.5,90),(8,.0011,2,86)$, the signs agreed, both stripped logarithms agreed within $5\times10^{-14}$, and midpoint fractions within $10^{-15}$. Six comparisons with the June $K=15$ diagnostic agreed within $1.5\times10^{-12}$ after applying its normalization and cost.
- **Convergence.** At seven points with $K=10$ through $60$, including $(60,1.5,0.5)$ and $(60,0.3,1)$ in $(K,\gamma,s)$ order, increasing the padding from 80 to 140 and precision by 200 bits together changed either logarithm by at most $3\times10^{-13}$. I used the supplied scans for the large-$K$ fits through 200. I did not regenerate the expensive scans or independently certify the cutoff at $K=140,200$.
- **Calculation-2.** I reran `make_tables.py` and `large_delta.py`. The generated CSVs matched the originals. Over 36 logarithmically spaced couplings from $0.001$ to $0.3$ at $s=1$, shooting and collocation agreed within $5\times10^{-13}$ in $a_1,a_2,\theta,\rho$. Direct shooting at the root gave $a_1=-6.52674167$ and $a_2=-5.52674167$. I did not enumerate all complex saddles, prove the contour deformation, compute fluctuation determinants or solve a gravitational boundary-value problem.
