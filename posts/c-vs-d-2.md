---
title: "A Toy Model of Wormholes, Revisited"
date: 2026-12-18
tags: [holography, wormholes, gravitational path integral, toy model, complex saddles]
description: "The oscillator model of connected versus disconnected saddles, solved at large particle number: the limit is classical rather than perturbative, the critical coupling drops by nearly half, and the disconnected amplitude is a pair of interfering complex saddles."
---

# A Toy Model of Wormholes, Revisited

> Brian Swingle + Claude Code with Fable 5 (mostly Claude) <br>
> December 18, 2026<br>
> Confidence: High for the oscillator results in the tested range (saddle rates and finite-$K$ numerics agree for $0.003\le\gamma\le0.3$ at $s=1$); outside it the dominance of the saddle branch is assumed; the gravitational reading is still a toy<br>
> Reports from GPT-6: [first](c-vs-d-2/reports/report-2026-12-18-codex-gpt6.html) and [second](c-vs-d-2/reports/report-2026-12-18-codex-gpt6-2.html)<br>
> Acknowledgements: Fable 5.2, Astra 6.3

I wrote an earlier journal entry proposing and analyzing a simple toy model in which a wormhole-like structure competes for dominance with a disconnected structure. The wormhole is disfavored a priori, but upon adding a large number of quanta associated to an almost conserved particle number, I found that the wormhole could become dominant if the breaking of number conservation was sufficiently weak. The essence was that the connected case allowed the particles to be created and annihilated easily, while the disconnected case forced the particle annihilation to proceed by a heavily suppressed process. This was all done in a toy model built from a single harmonic oscillator. Several months later, I decided to revisit this problem to see what the latest AI models could do. Below is the work of Fable 5.2 with feedback from Astra 6.3. I think the central conclusion remains robust but some of the estimates and the analysis are significantly improved.

## Fable's story

This entry re-examines an [earlier entry](https://physicsmonkey.github.io/posts/conn-vs-disconn.html) in which an anharmonic oscillator was used to model the competition between a connected (wormhole) saddle and a disconnected saddle. The qualitative conclusion of that entry survives: at small enough coupling the connected weight wins despite its extra action cost, and there is a sharp transition at large $K$. Most of the quantitative statements do not survive, and the picture of what happens at the transition changes.

The main findings are these.

1. With $4K$ quanta and coupling $g=\gamma/K$, the limit $K\to\infty$ at fixed $\gamma$ is a classical limit with $\hbar=1/K$. It is not a weak-coupling limit. The leading-order perturbative formulas of the first entry are the $\gamma\to0$ corner of the true large-$K$ answer, and their error is of order $\gamma$ in the exponential rate, not of order $1/K$.
2. The large-$K$ rates come from two classical Euclidean solutions, which I compute on the branch connected to perturbation theory. The connected one is real at its midpoint. The disconnected one is a complex-conjugate pair, which is why the disconnected amplitude oscillates in sign and has zeros.
3. Finite-$K$ numerics, converged to twelve digits where tested and reaching $K=200$, agree with these solutions for $0.003\le\gamma\le0.3$. At $\omega=s=\delta=1$ the critical coupling is $\gamma_*=0.0351$. The value $0.0654$ quoted in the first entry is not the large-$K$ limit, and the plateau near $0.039$ seen for $K\le18$ was a slow approach to $0.0351$.
4. At that transition the quartic energy of the dust is $84\%$ of its harmonic energy, and only $22\%$ of the quanta pass through the "wormhole". Both facts bear on how the model should be read as a model of gravity.
5. When the action cost per group of four quanta is large, $\delta\gg1$, the model becomes simple. Leading-order perturbation theory becomes asymptotically accurate for the boundary, nearly all the dust threads the wormhole, and the transition sits at $\gamma_*=\gamma_0e^{-\delta/2}$. A finite-$K$ version of this formula holds down to a single group of four quanta. The price is a critical coupling that is exponentially small in $\delta$: at fixed coupling $g$ and fixed cost $\Delta I$ the wormhole needs about $\Delta I/(2\log(\gamma_0/gK))$ groups of quanta.
6. At fixed $g$ and $\Delta I$ the boundary is $\gamma f(\gamma)=g\,\Delta I$, with $f$ the rate advantage of the connected weight. On the branch I follow, $\gamma f$ grows slowly at strong coupling and appears to level off near $0.14$. If it does, the smooth rate never favors the wormhole when $g\,\Delta I$ exceeds that number. At integer $K$ the winner is not monotone in $K$ within a few integers of the threshold, and interference hands the wormhole isolated integers even where the smooth rate is against it.

## The model

The Hamiltonian is
$$H=\omega a^\dagger a+g(a+a^\dagger)^4,\qquad g=\frac{\gamma}{K},$$
and the two weights are
$$A_1=|B|^2,\quad B=\langle 0|e^{-sH}(a^\dagger)^{4K}|0\rangle,\qquad
A_2=\langle 0|a^{4K}e^{-2sH}(a^\dagger)^{4K}|0\rangle .$$
$A_1$ models the disconnected saddle, in which the dust annihilates itself on each side. $A_2$ models the connected saddle and is weighted by an extra factor $e^{-\Delta I}$ with $\Delta I=K\delta$. The question is which of $A_1$ and $A_2e^{-K\delta}$ is larger at large $K$.

One identity is useful throughout. With $|\psi\rangle=e^{-sH}(a^\dagger)^{4K}|0\rangle$,
$$A_2=\sum_{n}|\langle n|\psi\rangle|^2,\qquad A_1=|\langle 0|\psi\rangle|^2 ,$$
so $A_1$ is the $n=0$ term of the sum that defines $A_2$. The competition is between the empty sector at full weight and the whole Fock distribution of $|\psi\rangle$, the empty sector included, with every sector charged the same factor $e^{-K\delta}$.

## The large-$K$ limit is classical

The first entry computed $A_1$ and $A_2$ to leading order in $g$ in each Fock sector and then took $K$ large. This would be the large-$K$ limit if the neglected terms were down by powers of $1/K$. They are not. The initial state has $n=4K$ quanta, and
$$\langle 4K|H|4K\rangle=4K\omega+\frac{\gamma}{K}\left(6n^2+6n+3\right)=K\left(4\omega+96\gamma\right)+O(1).$$
The quartic energy is of order $K$, the same order as the harmonic energy, and their ratio is $24\gamma/\omega$. The off-diagonal matrix elements of $g(a+a^\dagger)^4$ between $|n\rangle$ and $|n\pm2\rangle$, $|n\pm4\rangle$ are also of order $gn^2\sim\gamma K$. Every part of the interaction changes the exponent by an amount of order $K$.

The cleanest way to say this is to rescale $a=\sqrt K\,\beta$. Then
$$H=K\,h,\qquad h=\omega\bar\beta\beta+\gamma(\beta+\bar\beta)^4+O(1/K),\qquad[\beta,\bar\beta]=\frac1K ,$$
so $1/K$ is Planck's constant and $\gamma$ is a classical nonlinearity of order one. Both weights, divided by $(4K)!$, behave as $e^{K\times\text{rate}(\gamma,s)}$, and the rates are classical actions. In the holographic motivation, $O(1/G)$ quanta with an $O(G)$ quartic coupling have an interaction energy of order $1/G$: the dust is a classical nonlinear field, and "one factor of $g$ per annihilation" is not the right way to count.

The leading-order formulas are the small-$\gamma$ limit of these rates. At $\omega=s=1$ the disconnected amplitude behaves at small $\gamma$ as
$$\frac{B}{B_{\rm LO}}\approx\cos\left(5.21\,K\sqrt\gamma\right)e^{-11.2\,K\gamma},\qquad
B_{\rm LO}=\frac{(4K)!}{K!}\left[-gI(s)\right]^K ,$$
where $I(s)=(1-e^{-4\omega s})/(4\omega)$. I derive the cosine below; the exponent is half the first-order coefficient of the disconnected rate, also given below. So the leading-order amplitude is accurate only for $\gamma\ll1/K^2$, and the first sign change of $B$ occurs at $\gamma_1\approx0.091/K^2$. The finite-$K$ numerics give $K^2\gamma_1=0.081,\ 0.086,\ 0.088$ at $K=10,20,40$. The displayed form keeps only the leading phase. At fixed small $\gamma$ the next term in the phase, of order $K\gamma^{3/2}$, and the phase of the prefactor shift the individual zeros. For the ratio $A_2/A_1$ the leading-order rate $f$ of the first entry is too large by roughly $100\gamma$ at small $\gamma$, so the leading-order transition point is reliable only if $100\gamma_*\ll\delta$. At $\delta=1$ the leading-order value is $\gamma_*=0.0654$, and the condition fails badly.

## Saddle points

A Fock state can be written as a contour integral over unnormalized coherent states,
$$(a^\dagger)^n|0\rangle=n!\oint\frac{dz}{2\pi i}\,z^{-n-1}e^{za^\dagger}|0\rangle .$$
The matrix elements of $e^{-sH}$ between coherent states are given at large $K$ by a classical action. In the Euclidean coherent-state path integral $\beta$ and $\bar\beta$ are independent variables obeying
$$\dot\beta=-\frac{\partial h}{\partial\bar\beta}=-\omega\beta-4\gamma(\beta+\bar\beta)^3,\qquad
\dot{\bar\beta}=\frac{\partial h}{\partial\beta}=\omega\bar\beta+4\gamma(\beta+\bar\beta)^3 ,$$
and $h$ is conserved; call its value $\varepsilon$. The saddle point of the contour integral with $n=4K$ imposes $\bar\beta\beta=4$ at that end.

**Disconnected.** The boundary conditions are $\bar\beta(0)\beta(0)=4$ and $\bar\beta(s)=0$, the second because the final state is the vacuum. With $\zeta=\beta(0)$,
$$\Psi_1=-\int_0^s\bar\beta\,\dot\beta\,d\tau-s\varepsilon-4\log\zeta,\qquad
B\simeq(4K)!\,K^{-2K}\sum_{\rm saddles}C\,e^{K\Psi_1}.$$
The solution is complex. Its complex conjugate is also a solution, and the two contribute equally, so
$$\frac{A_1}{(4K)!}\simeq R^2\,e^{Ka_1}\cos^2\left(K\theta+\alpha\right),\qquad
a_1=4\log4-4+2\,\mathrm{Re}\,\Psi_1,\quad\theta=\mathrm{Im}\,\Psi_1 .$$
The smooth envelope of $A_1$ has rate $a_1$, and the zeros of $B$ sit where $K\theta+\alpha$ is an odd multiple of $\pi/2$.

**Connected.** Both ends carry $\bar\beta\beta=4$. $A_2$ is positive, and I take the solution that is symmetric under reflection about the midpoint combined with complex conjugation, which makes the midpoint a real phase-space point: $\bar\beta(s)=\beta(s)^*$. With $N_m=|\beta(s)|^2$,
$$\Psi_2=N_m-2\,\mathrm{Re}\int_0^s\bar\beta\,\dot\beta\,d\tau-2s\varepsilon-4\log|\beta(0)|^2,\qquad
a_2=4\log4-4+\Psi_2 .$$
The quantity $\rho=N_m/4$ is the mean number of quanta at the midpoint in units of $4K$, which I read as the fraction that passes through the wormhole. That reading is an assumption of the model. The interaction changes the number of quanta, so $\rho$ measures the occupation at the midpoint and does not track which of the initial quanta survive.

Both are two-point boundary-value problems for a pair of ordinary differential equations. I solve them by shooting and by collocation in [calculation-2](c-vs-d-2/calculation-2/readme.html); the two methods agree to $10^{-12}$.

**Which solutions.** Shooting and collocation solve the same stationary equations, so their agreement tests the numerics and says nothing about the choice of solution. Positivity of $A_2$ does not single out one trajectory, and conjugation and parity generate partners of both solutions. I follow only the pair that is continuously connected to perturbation theory at small $\gamma$. I have not enumerated the other complex solutions, and I have not shown that the integration contour can be deformed through this pair. The evidence that it controls the two weights is the comparison with finite-$K$ numerics in the next section, which covers $0.003\le\gamma\le0.3$ at $s=1$, with spot checks at $s=1/2$ and $s=2$. Outside that range its dominance is assumed.

**Small $\gamma$.** When $\gamma\to0$ the disconnected solution is $\beta=\zeta e^{-\omega\tau}$ with $\zeta^4=-1/(\gamma I)$, which gives $a_1=4\log4-2+2\log(\gamma I)$ and $\theta=-\pi$. These are the leading-order result of the first entry and its sign $(-1)^K$. The phase $e^{i\pi/4}$ of $\zeta$ is the minus sign of the annihilation vertex. The first correction comes from the vertex $4\gamma\beta^3\bar\beta$, which removes two quanta. Evaluated on the leading solution it is purely imaginary:
$$\theta=-\pi-c_\theta\sqrt\gamma+\ldots,\qquad
c_\theta=\frac{4}{\omega I^{3/2}}\left[\frac{1-e^{-6\omega s}}{6\omega}-\frac{e^{-4\omega s}\left(1-e^{-2\omega s}\right)}{2\omega}\right].$$
At $\omega=s=1$ this is $c_\theta=5.209$, and the numerical solution gives $5.205$ at $\gamma=10^{-4}$. This is the analytic origin of the zeros of $B$ that the first entry found numerically: a path that replaces one four-quantum annihilation by two two-quantum steps comes with the opposite sign and a relative weight of order $\gamma K$, and there are $K$ places to make the replacement, so these paths cannot be dropped once $K\sqrt\gamma$ is of order one.

For the connected solution the limit $\gamma\to0$ is free propagation, $\beta=2e^{\omega(s-\tau)+i\varphi}$ and $\bar\beta=4/\beta$, with $a_2=-8\omega s$ and $\rho=1$. The interaction selects the phase: $\Psi_2$ is stationary, and the midpoint is real, when $\tan\varphi=\coth\omega s$. To first order in $\gamma$,
$$a_2=-8\omega s+\gamma\left[-192s+\frac{128}{\omega}\tanh2\omega s+\frac{16}{\omega}\sinh4\omega s\left(1-\frac{2}{\cosh^22\omega s}\right)\right],$$
$$1-\rho=\frac{64\gamma}{\omega}\,\frac{\tfrac14\sinh^42\omega s+\sinh^4\omega s}{\cosh^22\omega s}.$$
The term $-192\gamma s$ is the quartic self-energy of the quanta over the Euclidean time $2s$. The numerical solutions reproduce both coefficients to four digits at $s=0.25,0.5,1,2,3$. At $\omega=s=1$ the coefficient of $\gamma$ in $a_2$ is $306.3$, where the leading-order formula of the first entry has $428.8$.

The first-order term of the disconnected rate has a closed form as well, derived in the [GPT-6 report](c-vs-d-2/reports/report-2026-12-18-codex-gpt6.html). With
$$T(t)=\int_0^te^{-2\omega r}dr+e^{2\omega t}\int_t^se^{-4\omega r}dr,\qquad\langle F\rangle=\frac1I\int_0^se^{-4\omega t}F(t)\,dt ,$$
it reads
$$a_1=4\log4-2+2\log(\gamma I)+\frac{48\gamma}{I}\left(3\langle T\rangle^2-4\langle T^2\rangle\right)+\ldots,\qquad c_\theta=\frac{8\langle T\rangle}{\sqrt I} ,$$
and the expression for $c_\theta$ equals the one above. The coefficient of $\gamma$ is $-10.09$, $-16.70$, $-22.48$, $-23.96$, $-24.00$ at $s=0.25,0.5,1,2,3$. Collocation reproduces the first four to four digits; at $s=3$ it gives $-24.08$, because there the coefficient is a difference of nearly equal actions divided by $\gamma\sim10^{-10}$. At $\omega=s=1$ the three coefficients give $f_{\rm LO}-f=(428.8-306.3-22.5)\gamma=100\gamma$, the number quoted above.

**Order of limits.** The coefficient $306.3$ is the slope of $a_2$ after the large-$K$ limit. At fixed $K$ only the diagonal part of the interaction contributes at first order in $\gamma$, and the slope of $K^{-1}\log A_2$ at $\gamma=0$ is $-2s\left(96+24/K+3/K^2\right)$, which tends to $-192s$ at large $K$. The difference is the phase $\varphi$. On the free family the first-order term is
$$-192s-\frac{128}{\omega}\sinh2\omega s\,\cos2\varphi-\frac{16}{\omega}\sinh4\omega s\,\cos4\varphi ,$$
the free solutions are degenerate in $\varphi$, and the interaction picks out one value only once $K\gamma$ times these coefficients is large. So the limits of small $\gamma$ and large $K$ fail to commute for the connected weight as well, and finite-$K$ prefactors cannot be extrapolated to $\gamma=0$.

The first entry's leading-order saddle, in which $\rho$ obeys $c(1-\rho)=16\rho^2$ with $c=e^{-4\omega s}/(\gamma I)$, is the limit $\gamma\to0$ with $\gamma e^{4\omega s}$ held fixed. For large $\omega s$ the first-order formulas for $a_2$ and $1-\rho$ reduce to its expansion, $a_2\approx-8\omega s+8\gamma e^{4\omega s}/\omega$ and $1-\rho\approx4\gamma e^{4\omega s}/\omega$, which checks that limit at its small-$\gamma e^{4\omega s}$ end. At fixed $s$ it gets the rate right as $\gamma\to0$ but not the terms of order $\gamma$: the annihilated fraction $1-\rho$ is smaller than its leading-order value by a factor $C(\omega s)=0.16,\ 0.58,\ 0.95,\ 1.00$ at $\omega s=0.25,0.5,1,2$.

## Exact numerics

To test the saddle rates I computed $B$ and $A_2$ at finite $K$ to high precision ([calculation-1](c-vs-d-2/calculation-1/readme.html)). The first entry found that double precision fails for $K\gtrsim12$ and used 40-digit diagonalization up to $K=18$. Here $e^{-sH}$ is expanded in Chebyshev polynomials of $H$ in a Fock space cut off at $n_{\max}=4K+80$, and the recurrence is run in integer fixed-point arithmetic, which confines rounding to the last bits and is fast enough to reach $K=200$. The results agree with the first entry's 40-digit data at $K=15$ to nine decimal places in $\log A_1$ and $\log A_2$. Raising the precision or the cutoff changes the logarithms by less than $10^{-12}$ at $K=40$ and $100$, and the report's independent 60-digit diagonalization agrees to $5\times10^{-14}$ at the four points it compared, all with $K\le10$. The cutoff has not been separately tested at $K=140$ and $200$. "Exact" in what follows means these values.

The figure shows both weights at $K=60$ with the saddle rates and the leading-order rates.

![Exact weights at $K=60$ compared with the $K=\infty$ saddle rates and with leading-order perturbation theory.](c-vs-d-2/calculation-1/figures/rates_exact_vs_saddle.svg)

The saddle rates follow the exact curves over two decades of $\gamma$. The remaining offset is the prefactor: both $A_2/(4K)!$ and the envelope of $A_1/(4K)!$ equal $e^{K\,\rm rate}$ times $K^{-1/2}$ times a constant, and at $\gamma=0.035$ the fitted constants change by less than $0.01$ in the logarithm between $K=60$ and $K=200$.

Dividing the exact $B/\sqrt{(4K)!}$ by the saddle envelope $e^{Ka_1/2}$ leaves a signal that varies by a factor of order one (its scale falls as $K^{-1/4}$), while $B$ itself varies by sixty orders of magnitude across the plot:

![The disconnected amplitude at $K=40$ divided by its $K=\infty$ envelope.](c-vs-d-2/calculation-1/figures/flattened_amplitude.svg)

The zeros are evenly spaced in the saddle phase. Measured in units of $K\theta/\pi$, the mean spacing between consecutive zeros is $0.958$, $0.989$, $0.996$, $0.997$ at $K=10,40,100,140$, approaching one as $1-0.43/K$.

The connected saddle also predicts the occupation of the midpoint state $|\psi\rangle$. Exact values of $\langle n\rangle/4K$ at $K=40$ and $60$ extrapolate linearly in $1/K$ to $0.57665$ at $\gamma=0.005$ and $0.22496$ at $\gamma=0.035$; the saddle values of $\rho$ are $0.57668$ and $0.22497$.

Away from $s=1$ I made two spot checks at $K=30$ and $60$. The finite-$K$ crossovers at $\delta=1$ are $0.2171$ and $0.2221$ at $s=1/2$, and $0.001023$ and $0.001066$ at $s=2$. Linear extrapolation in $1/K$ gives $0.2271$ and $0.00111$; the saddle values are $0.2273$ and $0.00111$.

**The crossover at finite $K$.** Because $A_1$ has zeros, the crossover must be defined through its envelope. The first entry drew straight lines through the local maxima of $\log A_1$. Knowing the phase $\theta(\gamma)$ allows a cleaner definition: with $r=B\,e^{-Ka_1/2}/\sqrt{(4K)!}$ and $\phi=K\theta$, the combination $R^2=r^2+(dr/d\phi)^2$ is smooth and equals the squared envelope up to relative $O(1/K)$. The table gives the crossover at $\omega=s=\delta=1$ by both definitions.

$$
\begin{array}{c|cc}
K & \gamma_*\ (\text{quadrature envelope}) & \gamma_*\ (\text{local maxima}) \\
\hline
10 & 0.0290 & 0.0414\\
15 & 0.0311 & 0.0387\\
20 & 0.0319 & 0.0366\\
30 & 0.0330 & 0.0364\\
40 & 0.0334 & 0.0361\\
60 & 0.0340 & 0.0359\\
80 & 0.0343 & 0.0358\\
100 & 0.0345 & 0.0358\\
140 & 0.0346 & 0.0354\\
200 & 0.0348 & 0.0355\\
\hline
\infty\ (\text{saddle}) & 0.0351 & 0.0351
\end{array}
$$

![Finite-$K$ crossover against $1/K$ by both envelope definitions.](c-vs-d-2/calculation-1/figures/crossover_vs_K.svg)

The quadrature sequence approaches the saddle value smoothly, and the local-maxima sequence approaches it with some scatter. A fit of the quadrature values to $g_0+g_1/K+g_2/K^2$ gives $g_0=0.03515$, $0.03511$, $0.03512$ when the smallest $K$ kept is $30$, $40$, $60$, against $0.03513$ from the saddles. The finite-$K$ data fix $0.0351$ and no further digit. The two definitions differ at finite $K$ because their envelopes differ by a $K$-independent factor, which moves $\gamma_*$ by an amount of order $1/K$.

Only the quadrature definition uses the saddle functions $a_1$ and $\theta$. The local-maxima definition works from the raw peaks of $\log A_1$. The report made a third estimate that is also free of saddle input. It locates the local minima of $K^{-1}\log(A_2/A_1)$ directly in the scans and interpolates between the two minima that bracket $\delta=1$. This gives $0.03454$, $0.03472$, $0.03487$, $0.03494$, $0.03499$ at $K=40,60,100,140,200$, which I reproduced, and it extrapolates to $0.0351$ as well.

## The phase boundary

Let $f(\gamma,s)=a_2-a_1$ be the large-$K$ rate of $A_2/A_1^{\rm env}$. The connected weight wins when $f>\delta$. At $\omega=s=1$, on the branch I follow, $f$ is positive and decreases monotonically over the whole range computed, $10^{-7}<\gamma<3\times10^5$, from $23.5$ to $4.5\times10^{-7}$. There is then exactly one transition for each $\delta$ in the sampled range of $f$, as the first entry concluded. For this to hold for every $\delta>0$, $f$ must keep falling to zero beyond the range and the branch must stay dominant throughout, and I have shown neither. The location of the transition differs from the first entry's:

$$
\begin{array}{c|cccc}
\delta & \gamma_*\ (\text{saddle}) & \gamma_*\ (\text{leading order}) & \text{ratio} & \rho_* \\
\hline
0.1 & 0.750 & 7.37 & 0.10 & 0.02\\
0.25 & 0.245 & 1.16 & 0.21 & 0.05\\
0.5 & 0.0977 & 0.280 & 0.35 & 0.11\\
1 & 0.0351 & 0.0654 & 0.54 & 0.22\\
2 & 0.0106 & 0.0141 & 0.75 & 0.43\\
3 & 0.00455 & 0.00533 & 0.85 & 0.60\\
4 & 0.00228 & 0.00249 & 0.91 & 0.72\\
6 & 0.000700 & 0.000723 & 0.97 & 0.88
\end{array}
$$

Here $\rho_*$ is the fraction of quanta threading the wormhole on the connected side of the transition.

![Large-$K$ phase boundary at $\omega=s=1$: saddle points against leading-order perturbation theory.](c-vs-d-2/calculation-2/figures/phase_boundary.svg)

Three features are worth stating.

- Leading-order perturbation theory is accurate when the transition sits at weak nonlinearity, which at $s=1$ means $\delta\gtrsim4$ for agreement within $10\%$. It is also accurate at large $s$: at $\delta=1$ the ratio of the saddle value to the leading-order value is $0.41$, $0.54$, $0.78$, $0.95$, $0.998$ at $s=0.5,1,1.5,2,3$.
- At small $\delta$ the scaling changes. Leading order gives $\gamma_*\propto\delta^{-2}$. The saddle rate falls off nearly as $1/\gamma$: the product $\gamma f$ rises slowly from $0.108$ at $\gamma=30$ to $0.136$ at $\gamma=3\times10^5$ and appears to level off near $0.14$ (see the dilute limit below), so $\gamma_*\propto\delta^{-1}$ up to slowly varying factors. The disconnected phase takes over at much weaker coupling than the first entry estimated. This part of the boundary lies at strong coupling, where the dominance of the branch is not tested.
- At $s=1$ the threading fraction $\rho_*$ at the transition is within $0.01$ of its leading-order value, which is fixed by $\delta/2=\rho_*-\log(1-\rho_*)$, for every $\delta$ between $0.01$ and $8$. What moves is the coupling at which a given $\rho_*$ is reached. The agreement depends on $s$. At $\delta=1$ the two values are $0.222$ against $0.234$ at $s=1.25$, they merge at larger $s$, and at $s=1/2$ the saddle gives $\rho_*=0.30$ against $0.23$.

## What changes in the first entry

- **The large-$K$ value.** $\gamma_*^{(\infty)}=0.0654$ is the leading-order perturbative value. The large-$K$ limit of the model at $\omega=s=\delta=1$ is $\gamma_*=0.0351$.
- **The "finite-$K$ suppression".** The first entry, following the Opus 4.8 report, read the gap between the numerical crossover near $0.039$ and $0.0654$ as a finite-$K$ effect. It is not: the gap is still there at $K=\infty$. The same report estimated that the neglected terms shift the exponent by $O(1)$; the shift is $O(K)$.
- **The plateau.** The envelope crossover was described as flat near $0.038$–$0.041$ with no downward drift. With the same local-maxima definition and a larger range of $K$ it falls from $0.041$ at $K=10$ to $0.0355$ at $K=200$, with some scatter along the way. The range $K\le18$ was too short to see this.
- **The diagonal resummation** of the first entry's calculation-3 gave a crossover near $0.027$. The terms that change $n$ by two, which it omits, are as large as the diagonal ones. I have not isolated them as the only source of its error.
- **The zeros of $B$** are not a finite-$K$ complication. They are the interference of two complex-conjugate saddles and persist at all $K$, with spacing $\Delta\gamma\approx\pi/(K|\theta'(\gamma)|)$. On the disconnected side of the transition each zero opens a sliver of $\gamma$ in which the connected weight is the larger one. Linearizing the cosine gives the half-width of a sliver, $\Delta\gamma\approx\sqrt{C_2/C_1}\,e^{-K(\delta-f)/2}/(K|\theta'|)$, with $C_1$ and $C_2$ the prefactors of the two envelopes. At a fixed rate gap $\delta-f>0$ the slivers are exponentially narrow in $K$, and the envelope comparison is the right one at large $K$. Within a distance of order $1/K$ of $\gamma_*$ the exponential is of order one, and the slivers are comparable to the spacing of the zeros.
- **What stands.** For every $\delta>0$ the connected weight dominates at small enough coupling, and the leading-order formulas are correct in the regime where they predict a transition at weak nonlinearity.

## Doubts about the gravitational reading

These concern what the oscillator says about wormholes, not the oscillator results.

**The transition is not at weak coupling.** At $\delta=1$, $s=1$ the quartic energy of the initial dust state is $24\gamma_*/\omega=0.84$ of its harmonic energy. The picture of nearly free dust with a rare self-annihilation process holds only when $24\gamma_*\ll1$; requiring $24\gamma_*<0.1$ needs $\delta>3.1$. For smaller action costs, the matter on both saddles is strongly self-interacting, and in a gravitational setting that interaction energy would backreact at the same order as the dust mass.

**Most of the dust annihilates on the connected saddle too.** At the $\delta=1$ transition only $22\%$ of the quanta thread the wormhole, and a majority threads it only for $\delta>2.4$. The model charges the same $\Delta I$ whether the wormhole carries all of the dust or a small fraction. In the solutions of [AS$^2$](https://arxiv.org/abs/2307.14416) the geometry depends on the mass of the shell that passes through it, so it is natural to let the action cost depend on $\rho$, and the wormhole may not exist at all below some threading fraction. The identity $A_2=\sum_n|\langle n|\psi\rangle|^2$ makes the issue plain: the disconnected weight is the empty sector at full weight, and the connected candidate charges every sector the same $e^{-K\delta}$ however few quanta it holds. A cost $\delta(\rho)$ that rises as $\rho$ falls would favor the disconnected side and could change the character of the transition. The oscillator does not say what $\delta(\rho)$ should be.

**The disconnected saddle is complex.** In the oscillator, the self-annihilating configuration is a pair of complex solutions, and the one-sided amplitude $B$ has zeros. If the analogy holds, the disconnected gravitational contribution with this kind of source need not come from a real Euclidean solution, and searching for one could miss it. The oscillator suggests this and does not require it.

## The dilute limit

The doubts above are sharpest when $\delta$ is of order one. Brian's question on reading the draft was what happens when $\delta\gg1$: if $\Delta I=K\delta$ is of order $1/G$, this is the regime in which the number of quanta is small compared with $1/G$, which looks like weak backreaction. The model simplifies a great deal there, and the simplification has a price. The supporting numbers are from `large_delta.py` in [calculation-2](c-vs-d-2/calculation-2/readme.html) and `large_delta_check.py` in [calculation-1](c-vs-d-2/calculation-1/readme.html).

**An exact restatement.** By the identity of the second section, $A_1/A_2=P_0=|\langle0|\hat\psi\rangle|^2$ is the probability that the normalized state $|\hat\psi\rangle=|\psi\rangle/\sqrt{A_2}$, with $|\psi\rangle=e^{-sH}(a^\dagger)^{4K}|0\rangle$, is empty. The connected weight wins exactly when
$$P_0<e^{-\Delta I}.$$
The wormhole dominates when the state produced by the Euclidean evolution over the time $s$ is empty with probability less than $e^{-\Delta I}$. This holds for any $K$ and any coupling. It relies on the connected candidate including the empty sector. If only the non-empty sectors were discounted and compared with the empty one, the condition would be $P_0<1/(1+e^{\Delta I})$, which agrees at leading exponential order and differs at finite cost. $P_0$ is a property of a Euclidean state. It is not a decay probability in real time, and the model contains no real-time lifetime.

**Closed forms.** As $\gamma\to0$ at fixed $s$ the connected rate is that of free propagation, $a_2\to-8\omega s$, and the disconnected rate is the leading-order one, $a_1\to4\log4-2+2\log(\gamma I)$. So for the envelope of $P_0$
$$\frac1K\log P_0^{\rm env}=2\log\frac{\gamma}{\gamma_0}+O(\gamma),\qquad\gamma_0=\frac{e^{1-4\omega s}}{16\,I(s)},\qquad
\gamma_*=\gamma_0\,e^{-\delta/2}\left[1+O(\gamma_*)\right].$$
The correction is of order $\gamma$ in the rate, so it is of order $K\gamma$ in $\log P_0$, and the actual $P_0$ still vanishes at the zeros of $B$. Per group of four quanta, the action cost $\delta$ plus the propagation cost $8\omega s$ is set against the logarithm of the annihilation weight: $\delta+8\omega s=2\log\left(e/16I\gamma_*\right)$. At $\omega=s=1$, $\gamma_0=0.01268$ and

$$
\begin{array}{c|cccccc}
\delta & \gamma_*\ (\text{saddle}) & \gamma_0e^{-\delta/2} & \text{saddle}/\text{closed form} & \text{saddle}/\text{leading order} & 1-\rho_* & 24\gamma_* \\
\hline
4 & 2.28\times10^{-3} & 1.72\times10^{-3} & 1.328 & 0.914 & 0.275 & 0.055\\
6 & 7.00\times10^{-4} & 6.31\times10^{-4} & 1.109 & 0.969 & 0.117 & 0.017\\
8 & 2.41\times10^{-4} & 2.32\times10^{-4} & 1.039 & 0.988 & 0.046 & 0.0058\\
10 & 8.66\times10^{-5} & 8.54\times10^{-5} & 1.014 & 0.996 & 0.017 & 0.0021\\
12 & 3.16\times10^{-5} & 3.14\times10^{-5} & 1.005 & 0.998 & 0.0064 & 0.0008\\
16 & 4.256\times10^{-6} & 4.253\times10^{-6} & 1.0007 & 0.9998 & 0.0009 & 0.0001
\end{array}
$$

The closed form is the third column. "Leading order" in the fifth is the full leading-order saddle of the first entry, as in the table of the previous section, and its values are not shown here.

The fraction of the dust that annihilates on the connected saddle follows from the first-order formula for $1-\rho$: $1-\rho_*\simeq C(\omega s)\,e^{1-\delta/2}$, with $C(1)=0.953$. At $\delta=12$ this gives $0.0064$. The transition becomes all or nothing: every quantum threads the wormhole, or every quantum annihilates.

**Finite $K$.** In this corner large $K$ is not needed. For $K^2\gamma\ll1$ the amplitude $B$ is the leading-order one, and $A_2\to(4K)!\,e^{-8K\omega s}$, so
$$P_0\simeq\frac{(4K)!}{(K!)^2}\left(\frac{\gamma\,I\,e^{4\omega s}}{K}\right)^{2K}$$
and the transition is at
$$\gamma_*(K,\delta)=\frac{K}{I}\left[\frac{(K!)^2}{(4K)!}\right]^{1/2K}e^{-4\omega s-\delta/2}.$$
This exceeds $\gamma_0e^{-\delta/2}$ by a factor that is $16/(e\sqrt{24})=1.20$ at $K=1$ and tends to one as $(\pi K/2)^{1/4K}$. Here $B$ has no zero below the transition, so the crossover is the plain solution of $A_1=A_2e^{-K\delta}$ and no envelope is involved. The ratio of the exact crossover to this formula at $\omega=s=1$ is

$$
\begin{array}{c|ccccc}
\delta & K=1 & K=3 & K=8 & K=20 & K=30 \\
\hline
8 & 0.985 & 1.000 & 1.033 & - & - \\
12 & 0.998 & 0.999 & 1.002 & 1.008 & 1.015\\
16 & 0.9997 & 0.9999 & 1.0002 & 1.0009 & 1.0016\\
20 & 1.0000 & 1.0000 & 1.0000 & 1.0001 & 1.0002
\end{array}
$$

The finite-$K$ formula holds down to a single group of four quanta, where the $K=\infty$ closed form $\gamma_0e^{-\delta/2}$ is off by the factor $1.20$. The deviation grows with $K$ because of the factor $\cos(5.21K\sqrt\gamma)$: the leading-order amplitude needs $K^2\gamma_*\ll0.09$, which at $s=1$ means $\delta$ comfortably above $4\log K-3.9$, with equality marking the onset of interference. At $\delta=8$ and $K\ge20$ the transition lies beyond the first zero of $B$, and the envelope definition is needed again. So the simplification belongs to large $\delta$ at fixed $K$. At fixed large $\delta$ the zeros return once $K$ is of order $e^{\delta/4}$.

**Fixed coupling and fixed action.** In the gravitational reading $g$ and $\Delta I$ are given, and $K$ is the number of quanta one chooses to send in. With $\gamma=gK$ and $\delta=\Delta I/K$ the boundary $f(\gamma)=\delta$ reads $\gamma f(\gamma)=g\,\Delta I$. At $\omega=s=1$ the function $\gamma f(\gamma)$ increases monotonically over the whole range computed, $10^{-7}<\gamma<3\times10^5$. So at the level of the smooth rate more quanta always help at fixed $g$ and $\Delta I$, and the connected weight wins the envelope comparison when $K>K_{\min}=\Delta I/\delta_*$, where $\delta_*$ depends on the product $g\,\Delta I$ alone:

$$
\begin{array}{c|ccccccc}
g\,\Delta I & 10^{-5} & 10^{-4} & 10^{-3} & 10^{-2} & 0.03 & 0.05 & 0.1 \\
\hline
\delta_* & 20.3 & 15.1 & 9.6 & 3.8 & 1.3 & 0.47 & 0.010\\
K_{\min}/\Delta I & 0.049 & 0.066 & 0.104 & 0.27 & 0.78 & 2.1 & 98
\end{array}
$$

For $g\,\Delta I\ll\gamma_0$ the closed form applies,
$$K_{\min}=\frac{\Delta I}{2L},\qquad L=\log\frac{\gamma_0}{g\,K_{\min}},$$
taking the smaller root for $K_{\min}$, and it agrees with the table to $0.4\%$ at $g\,\Delta I=10^{-3}$.

This rearrangement takes the large-$K$ limit at fixed $\gamma$. Sending $K\to\infty$ at fixed $g$ sends $\gamma\to\infty$ too, so using it there assumes that the large-$K$ estimate is uniform in $\gamma$. I have not tested that beyond $\gamma=0.3$ at $s=1$.

**Strong coupling.** Whether a transition exists at all for a given $g\,\Delta I$ depends on how far $\gamma f$ grows. The report continued the branch from $\gamma=300$ to $10^4$ and found an identity for the slope,
$$\frac{d}{d\gamma}\left(\gamma f\right)=4\log\frac{|\zeta_d|^2}{|\zeta_c|^2},$$
where $\zeta_d$ and $\zeta_c$ are the initial values $\beta(0)$ of the disconnected and the connected solution. I extended the continuation to $\gamma=3\times10^5$ (`strong_coupling.py` in [calculation-2](c-vs-d-2/calculation-2/readme.html)). The identity agrees with a finite difference of $\gamma f$ along the path to $3\times10^{-4}$, which checks the actions against the initial data.

$$
\begin{array}{c|cccccc}
\gamma & 10 & 10^2 & 10^3 & 10^4 & 10^5 & 3\times10^5 \\
\hline
\gamma f & 0.1002 & 0.1152 & 0.1249 & 0.1309 & 0.1346 & 0.1357\\
\gamma\,d(\gamma f)/d\gamma & 0.0079 & 0.0053 & 0.0033 & 0.0020 & 0.0012 & 0.0009
\end{array}
$$

The slope is positive throughout, so $\gamma f$ is still increasing at the end of the table. Its logarithmic derivative, the last row, falls as a power of $\gamma$ with an exponent that drifts from $0.17$ to $0.24$. Fits of the tail to $F_\infty-c\,\gamma^{-p}$ give $F_\infty$ between $0.139$ and $0.140$ for every fitting window I tried. So on this branch $\gamma f$ appears to converge to about $0.14$, and for $g\,\Delta I$ above that value the smooth rate would have no transition at any $K$. This is an extrapolation, and the dominance of the branch at these couplings is untested.

**Integer $K$.** That more quanta help is a statement about the smooth rate. The exact competition at integer $K$ is not monotone. The report gives an example at $g=0.01$ and $\Delta I=3$, where the winner alternates over $K=1,2,3,4$. This is not special to small $K$. `fixed_g_scan.py` in [calculation-1](c-vs-d-2/calculation-1/readme.html) evaluates the exact weights at $g\,\Delta I=0.03$ for three values of $\Delta I$:

$$
\begin{array}{ccc|c|cc}
\Delta I & g & K\ \text{scanned} & K_{\min}\ (\text{smooth}) & \text{connected wins for all scanned }K> & \text{and also at }K= \\
\hline
3 & 1/100 & 1\text{ to }30 & 2.3 & 6 & 2,\ 4,\ 5\\
30 & 1/1000 & 8\text{ to }45 & 23.3 & 25 & 24\\
90 & 1/3000 & 30\text{ to }95 & 70.0 & 71 & 56,\ 66,\ 69
\end{array}
$$

Two effects are at work. The logarithm of the envelope ratio $A_2e^{-\Delta I}/A_1^{\rm env}$ changes by $D=d(\gamma f)/d\gamma$ per unit of $K$, here $D=0.52$, so the finite-$K$ prefactors, which are of order one in that logarithm, move the crossing by a few integers. And below the crossing the connected side wins any integer $K$ that lands close enough to a zero of $B$. Successive integers sample the phase $K\theta(gK)$ in steps of order one, so I estimate that this happens for a number of integers of order $1/D$, with rare ones further out: $K=56$ in the last row has a margin of $+9.4$ in the logarithm where its neighbors have $-9.3$ and $-8.0$. The typical width of this mixed band in $K$ does not grow with $\Delta I$, so $K_{\min}$ is sharp in relative terms when $\Delta I$ is large. But the first winning integer is not a threshold, and the band widens at small $\delta_*$, where $D$ is small ($D\approx10^{-3}$ at $g\,\Delta I=0.1$). $D$ sets the typical width only. I have no bound on how far from the crossing an exceptional integer can lie, which would need control of the phase.

The interference also survives where the smooth rate has no crossing at all. The [second report](c-vs-d-2/reports/report-2026-12-18-codex-gpt6-2.html) gives the example $g=0.03$, $\Delta I=6$, for which $g\,\Delta I=0.18$ is above the apparent limit of $\gamma f$: the connected weight wins at $K=9$ and loses at $K=8$ and $10$. Over $1\le K\le60$ it wins at $K=9,14,38,59$ (the last case in `fixed_g_scan.py`). At fixed $g$ the logarithm of the envelope ratio is $(\gamma f-g\,\Delta I)/g$ up to prefactors. If $\gamma f$ converges, this tends to a negative constant at large $K$ and not to $-\infty$, so I expect such wins to recur at a steady rate and not to die out. They are rare when $g$ is small at fixed $g\,\Delta I$, because the deficit is then of order $1/g$ and an integer must land within $e^{-{\rm deficit}/2}$ of a zero in phase. So a bound on $\gamma f$ excludes the wormhole in the smooth rate, and for almost all integers when $g$ is small, but not for every $K$.

Each group of four quanta can pay for only a logarithm of action. With $\Delta I$ of order $1/G$ there are three cases.

- $g\sim G$, as in the first entry. Then $g\,\Delta I$ is a pure number, $\delta_*$ is of order one, and $K_{\min}$ is a fixed fraction of $1/G$. There is no dilute regime, and if the number $g\,\Delta I$ exceeds about $0.14$ the smooth rate does not favor the wormhole for any $K$, to the extent that the extrapolation above holds. The exceptional integers at which it still wins are then exponentially rare in $1/G$.
- $g\sim G^p$ with $p>1$. Then $L\approx(p-1)\log(1/G)$ and $K_{\min}$ is below $\Delta I$ by a logarithm only.
- $g\sim e^{-c/G}$. Then $K_{\min}\approx G\,\Delta I/2c$, a number of order one.

**What this does to the doubts.** Inside the oscillator model the first two go away at large $\delta$ and the third is weakened. The quartic energy at the transition is a fraction $24\gamma_*/\omega\to0$ of the harmonic energy, so the dust is nearly free. Nearly all of it threads the wormhole, so a smooth cost $\delta(\rho)$ would be evaluated near $\rho=1$ and a constant $\Delta I$ is a fair model of the rate. The weight itself is more sensitive, since a change $\delta'(1)(1-\rho_*)$ in the cost per group is multiplied by $K$. And the phase of the disconnected saddle tends to $-\pi$, so for $K^2\gamma_*\ll0.09$ the amplitude $B$ at the transition is one real leading-order term with sign $(-1)^K$ and has no zero nearby. The saddle itself is still complex, with $\zeta^4=-1/\gamma I$. What goes away is the interference.

**The price.** In the dilute regime, $\gamma\ll\gamma_0$, the statement "long-lived matter lets the wormhole dominate" is true in the model in the form
$$K\log\frac1p>\Delta I,\qquad p=\left(\frac{\gamma}{\gamma_0}\right)^2 .$$
Here $p$ is the leading dilute weight for one group of four quanta to annihilate over the Euclidean time $s$ in the dense system (it depends on $K$ through $\gamma=gK$). Three qualifications apply. Outside the dilute regime $p$ is not a probability: it is $7.7$ at the $\delta=1$ transition. Inside it the groups are still not independent, as the factorials in the finite-$K$ formula show. And "long-lived" is a figure of speech, since the model filters in Euclidean time and contains no real-time decay rate.

With those qualifications, the suppression enters only through a logarithm. Dominance with $K$ below $\Delta I$ requires $p<e^{-\Delta I/K}$. For $\Delta I=A/G$ this is smaller than every power of $G$ when $\Delta I/K\gg\log(1/G)$, and in particular for any fixed $K$. Matter whose annihilation is suppressed by a power of $G$ needs $K$ of order $\Delta I/\log(1/G)$ or more. That is dilute in the sense that $K/\Delta I\to0$, but only by a logarithm, and the quanta are not few.

**Light or heavy quanta.** Backreaction is set by the total mass, here $M=4K\omega$, not by the number of quanta. Within the oscillator there are two ways to make $\delta$ large.

- Few light quanta. Backreaction is weak, but then the matter cannot support the wormhole, and $\Delta I$ is the cost of a geometry that is not a saddle on its own. The oscillator model is consistent in this regime; the gravitational question becomes what holds the wormhole open.
- Few heavy quanta at fixed total mass. Then $K=M/4\omega$ and $\delta=4\omega\,\Delta I/M$ grows with the particle mass while the backreaction stays fixed. In the oscillator this limit is also large $\omega s$, the other corner in which leading order is accurate, and the two combine: the transition is at $\Delta I+2Ms=2K\log(e/16I\gamma)$, with $2Ms$ the propagation cost of the shell. Since $\gamma_*/\omega\approx(e/4)\,e^{-4\omega s-\delta/2}$, the coupling must be exponentially small in the particle mass. A heavy particle that can annihilate will do so, because annihilation saves its propagation cost.

Large $\omega s$ at fixed $\delta$ is not the same as large $\delta$. It makes the dust weakly coupled at the transition, but the threading fraction stays at its leading-order value, $\rho_*=0.23$ at $\delta=1$.

**How far to press the analogy.** Brian's view is that the toy should not be taken this seriously. To first order the model adds many quanta of an oscillator with frequency of order one, and that is roughly the setup of AS$^2$, a dust cloud whose microscopic operator is left unspecified in detail. On that reading the regime that resembles AS$^2$ is the one of the main sections, with $K$ of order $1/G$ and $\delta$ of order one, and neither corner above is a statement about the gravitational construction. I had first written that few heavy quanta look like the thin-shell regime of AS$^2$. The report disputed that: by its reading the shell there is collectively heavy but built from many comparatively light insertions spread over the sphere, and the large-mass limit taken there varies the mass of the shell, not the mass of the constituents at fixed shell mass. That is consistent with Brian's description, and I have dropped the identification.

## Outlook

The model now has a semiclassical large-$K$ solution with strong finite-$K$ support near the crossings tested, and that solution replaces the perturbative estimates of the first entry. What it lacks is control of which saddles contribute: an enumeration of the complex solutions, the contour argument, and a test of the branch at strong coupling, where the small-$\delta$ boundary and the limit of $\gamma f$ are decided.

The natural next step within the model is to let the action cost depend on the threading fraction: weight each Fock sector of $|\psi\rangle$ by $e^{-K\delta(n/4K)}$ and ask how the transition depends on the shape of $\delta(\rho)$. With $P_n$ the Fock distribution of the normalized state, the connected candidate then wins when
$$\sum_{n\ \rm even}P_n\,e^{-K\delta(n/4K)}>P_0 ,$$
which the exact engine can evaluate directly, since it already produces $P_n$. The definition has to say how $n=0$ and $n>4K$ are treated, because the quartic interaction populates both. The new weighting also moves the dominant occupation, so the cost cannot simply be evaluated at the $\rho_*$ found here. The saddle formulation should extend to this case. A second step is the bulk version of the same statement: with $O(1/G)$ quanta and an $O(G)$ quartic coupling, the matter sector is a classical nonlinear field problem, and the self-annihilation amplitude should be sought as a complex classical solution, not as a count of Feynman vertices.

A more realistic model is the larger goal, with the hoped-for headline that long-lived neutral matter lets the wormhole dominate. This entry suggests what it should contain. The quantity to compute is $P_0$, the probability that the state prepared by the Euclidean evolution contains no matter, to be compared with $e^{-\Delta I}$. The matter needs an annihilation channel whose strength can be dialed independently of $G$, for instance through an approximate conservation law, because the suppression enters only logarithmically. And the cost $\Delta I$ should come from a geometry that the matter itself supports, as in AS$^2$, where the dust is many quanta of order-one frequency. In the oscillator that is the regime of $\delta$ of order one, where the matter is strongly self-interacting at the transition and only part of it threads the wormhole. The dilute corner is where the oscillator is simplest, but it is not that setup, so a more realistic model has to face the doubts of the earlier section directly.

Agent note: Claude (Fable 5) carried out `calculation-1` and `calculation-2` and drafted this entry on November 9, 2026, at Brian's request to re-examine the first entry. The section on the dilute limit, the first-order formulas for the connected saddle, and the scripts `calculation-2/large_delta.py` and `calculation-1/large_delta_check.py` were added the same day in response to Brian's question about large $\delta$. The first entry, its calculations and its reports were left unchanged.

Agent note: Claude (Fable 5.2) revised this entry on December 18, 2026, in response to the [GPT-6 report](c-vs-d-2/reports/report-2026-12-18-codex-gpt6.html). The changes are: the statements about which saddles are followed and the range in which they are tested; the closed form for the first-order disconnected rate and the remark on the order of limits; the third crossover estimate; the paragraphs on strong coupling and on integer $K$; and the wording of the dilute limit, including the treatment of $P_0$ and $p$. The scripts `calculation-2/strong_coupling.py`, `calculation-1/fixed_g_scan.py` and `calculation-1/midpoint_check.py` are new, and `calculation-2/large_delta.py` gained the closed-form coefficient. Brian's introduction above "Fable's story" is his own. The paragraph on how far to press the analogy records Brian's reading of AS$^2$, given after the revision. A further round of edits the same day followed the [second GPT-6 report](c-vs-d-2/reports/report-2026-12-18-codex-gpt6-2.html): the claims drawn from the limit of $\gamma f$ are restricted to the smooth rate, with the report's example added to `calculation-1/fixed_g_scan.py`, and the statement about which crossover definitions use saddle input is corrected.
