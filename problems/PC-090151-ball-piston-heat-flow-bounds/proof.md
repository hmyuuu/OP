# PC-90151 · How much of the heat current can concentration change?

**Rigorous partial result.** I obtain a decomposition for the preparation in the question, valid along arbitrary sequences of depths and times. There is a single exceptional mass in the bound. It is the fraction of the time-averaged phase law concentrating on sets of vanishing thermal volume. The current carried by that fraction, including possible loss of endpoint moments, lies between zero and its mass times a two-bath ceiling. At fixed depth the exceptional mass has an invariant-measure characterization. I cannot show that it vanishes in the required limits.

## 1. Statement and comparison

Fix even $n\ge4$, $`T_L>T_R>0`$ and $`1/2<\rho<1/\sqrt2`$ as in [PC-90151](https://github.com/OpenRSI-Foundation/physics-commons/issues/1695). Site $2k+1$ is a planar ball in the component about $(k,0)$ of its centered unit square outside the four radius- $\rho$ corner disks. Denote the translated cell about the origin by $D$. Site $2k+2$ is a horizontal piston in an interval about $k+1/2$ of length $\ell=\lambda_0+2\epsilon$, with $\lambda_0=\sqrt{4\rho^2-1}$. Each adjacent left particle must stay horizontally to the left of its right neighbor. The unit masses fly freely, reflect specularly at fixed boundaries and swap horizontal velocities at contact. Start from uniform legal positions and independent site Gaussians $`N(0,T_i^0 I_{r_i})`$, $`T_i^0>0`$, with $r_i=2,1$ on balls and pistons respectively. For small positive depth use slow time $t=c_\epsilon s$ with

```math
 c_\epsilon=\frac{|D\cap\{x\ge (1-\lambda_0)/2-\epsilon\}|}
                   {\sqrt2\,\pi |D|\ell}.
```

Only the endpoints refresh, leaving positions unchanged. All times below are slow times. The full mechanical state is $Z$, with energies $`E_i=|v_i|^2/2`$, $H=\sum E_i$, and endpoint energies $`x_L=E_1,\ x_R=E_n`$. Write

```math
 w(x,y)=1+\sqrt x+\sqrt y,\qquad
 \gamma_a=\mathrm{Gamma}(\alpha_a,\text{scale }T_a),\quad
 (\alpha_L,\alpha_R)=(1,1/2),\qquad
 \beta_a=1/T_a,\quad \delta=\beta_R-\beta_L.
```

A refresh has energy kernel $w(x,y)\gamma_a(dy)$ and a uniform new direction. Set

```math
 b_a(x)=\int(y-x)w(x,y)\gamma_a(dy)
       =\alpha_a T_a+\gamma_a(y^{3/2})+\alpha_a T_a\sqrt x
        -(1+\gamma_a(\sqrt y))x-x^{3/2},\qquad B_a=\max b_a.
```

Both $b_a$'s count heat **into** the chain. Use rightward signs for the two mean currents

```math
 \eta_{\epsilon,S}=\frac1S\int_0^S\mathcal L(Z_t)\,dt,\qquad
 j=A_\epsilon(S)=\eta_{\epsilon,S} b_L,\qquad k=-\eta_{\epsilon,S} b_R.
```

Let $\nu_{\epsilon,\beta}$ have uniform legal positions and Maxwellian velocities at common inverse temperature $`\beta>0`$. This is a reference measure. Put $`f=d\eta_{\epsilon,S}/d\nu_{\epsilon,\beta}`$.

### Main bounds

Take any sequence $S_i\to\infty$, with either $\epsilon_i\to0$ or $`\epsilon_i=\epsilon>0`$ fixed and sufficiently small. Pass to any subsequential current limits $`j_*,k_*`$ and refine the subsequence as needed. Define

```math
 p=\lim_{K\to\infty}\lim_i \eta_i\{f_i>K\}.                                      \tag{1}
```

Here $`\eta_i=\eta_{\epsilon_i,S_i}`$, with corresponding density $f_i$. Integer cutoffs suffice after diagonal extraction. This number is independent of the common temperature. Equivalently it is the largest mass capturable in the limit on sets whose reference probabilities go to zero.

* **Vanishing depth.** With $J_n$ the stationary current of the exchange process in [Peng, Deng and Zou, (1.1)–(1.2)](https://arxiv.org/abs/2612.23908v1), one has

```math
 \quad (1-p)J_n\ \le\ k_*\ \le\ j_*\ \le\ (1-p)J_n+p\,C_*\quad .             \tag{2}
```

  Section 5 proves $`0<J_n<C_*`$. The low-density part in (1) contributes exactly $(1-p)J_n$ at both ends in the iterated cutoff limit. The input from that paper for (2) is its fixed-window convergence of energy paths, Theorem 5. No estimate from that theorem is applied with a growing window.
* **Fixed depth.** Let $C_\epsilon$ be the maximal support modulo volume of absolutely continuous invariant probabilities for the mechanical chain, taking the empty set if there are none. Here support means the measurable set of positive density. Then $`p=\mu_0(C_\epsilon^c)`$ for the imposed initial law $\mu_0$, independently of subsequence. The Cesàro laws restricted to $C_\epsilon$ converge in total variation to an invariant subprobability $\lambda_\epsilon$. With $`I_\epsilon=\lambda_\epsilon b_L=-\lambda_\epsilon b_R`$,

```math
 \quad I_\epsilon\ \le\ k_*\ \le\ j_*\ \le\ I_\epsilon+p\,C_*\quad .          \tag{3}
```

  In particular, existence of an invariant probability **equivalent to phase volume** suffices for the inner limit. No moment, ergodicity or rate of mixing of that probability is required. There is also a criterion using just one subsequence of occupations in §6.
* The constant $`C_*`$ is defined below by a scalar convex optimization with single-endpoint marginals. Unconditionally, for both regimes,

```math
 0\le k_*\le j_*\le C_*< B_L .
```

  In particular this improves the [proposal's finite-time upper bound](https://github.com/DelicateNorman/pc-open-questions-20261216/blob/64681196a6a672144951c1c0884954bb538aa1a7/piston/README.md) in the long-time problem. In fact (12a) gives the upper bound $`C_*+O(S^{-1})`$ for all depths. The ceiling is sharp for the stated marginal entropy relaxation. Section 7 evaluates it through second order near equal temperatures and bounds the sum of missing moments and storage by $O(p\delta^2)$. I make no claim of mechanical attainment.
* Section 8 gives a separate quantitative estimate of $`|A_\epsilon(S)-J_n|`$ from **bounded** one-window tests. It needs no assumed tightness of the mechanical states or integrability beyond the preparation. It provides a way to target the remaining error even if (1) is positive.

Here is the optimization. For a measure $m$ of endpoint energies with finite $3/2$ moment, let

```math
 P_a(m)(dx,dy)=m(dx)w(x,y)\gamma_a(dy),\quad Q_a(m)=P_a(m)^{\rm swap},\qquad
 D_a(m)=\mathcal H(P_a(m)\mid Q_a(m)).
```

Use relative entropy for finite measures, including the mass correction $-P(1)+Q(1)$, zero here. Define for $q\ge0$

```math
 F_L(q)=\inf_{m b_L=q}D_L(m),\qquad
 F_R(q)=\inf_{-m b_R=q}D_R(m),\qquad
 C_*=\sup\{q\ge0:F_L(q)+F_R(q)\le\delta q\}.                                    \tag{4}
```

The infima are over probabilities of finite $3/2$ moment. Empty infima are infinite.

[Bálint et al., §§2, 5](https://arxiv.org/abs/1510.06408v2) compute the one-contact law and motivate the Markov approximation. [Peng, Deng and Zou, §§7–8](https://arxiv.org/abs/2612.23908v1) pass to the rare limit on fixed windows, then to the stationary jump current. Their comparison (7.1) grows exponentially in the window length. Their diagonal periodic orbit in §8.2 is singular. None of the bounds here assumes that such an orbit is sampled. The proposal proves a lower bound of order $-1/(S\delta)$ and an upper bound independent of $T_R$, and identifies the $3/2$-moment difficulty. General entropy bounds for heat currents have precedents in [Shiraishi, Saito and Tasaki](https://doi.org/10.1103/PhysRevLett.117.190601) and [Shiraishi and Saito](https://doi.org/10.1007/s10955-018-2180-0). The argument here localizes an entropy inequality to the concentrating part of the actual mechanical occupations and retains both signs of the tail corrections.

## 2. Finite-horizon facts

The billiard flow at each fixed depth preserves phase volume and $H$, hence every $\nu_{\epsilon,\beta}$. To recall the almost-everywhere justification, work at bounded speed. Backtracking a regular incoming face point with its incidence time through a finite regular history gives the normal flux element times time. The regular past is unique. Thus the integral of the count truncated at the first $m$ hits is bounded independently of $m$ by time times the sum of bounded-speed face fluxes. Grazing and multiple hits as first singularities have null preimages by the lower dimension of their incidence data including time and the countable smooth regular charts. This rules out accumulation almost everywhere. Reflection preserves the flux element, and reversal gives invertibility. This is also the argument of [Peng, Deng and Zou, §6.1](https://arxiv.org/abs/2612.23908v1). The fixed clock change does not affect it.

A positive bath increment has $`y>x`$, so its mark intensity is bounded by $(1+2\sqrt y)\gamma_a(dy)$. Total energy is bounded by its initial value plus the sum of such marks. This gives finite moments of every order on finite windows by Poisson domination, first stopped at high energy, then removing the stop. Rates are bounded on bounded energy sets, so refreshes do not accumulate. The laws stay absolutely continuous by volume preservation, waiting weights and the refresh densities. The bath compensators and energy conservation now give the formulas for $j,k$ and

```math
 j-k=(\mathbb E H_S-\mathbb E H_0)/S,\qquad
 \eta_{\epsilon,S}(x_L^{3/2}+x_R^{3/2})\le C+\mathbb E H_0/S .                     \tag{5}
```

Indeed $b_a(x)\le C-x^{3/2}$ by the quadratic bound on $`\alpha_a T_a\sqrt x-x`$. In particular $j,k$ are bounded for $S\ge1$.

One useful tail estimate follows already from the total energy. With $`R>0`$, apply the compensator to $(H-R)_+$. Positive changes are bounded by the injected marks, and require $`H>R/2`$ or $`y>R/2`$. For $`x_a>4R,\ y\le x_a/2`$, the decrease is at least $x_a/2$. For $R\ge1$, integrating this event yields

```math
 \sum_a\eta_{\epsilon,S}(x_a^{3/2};x_a>4R)
 \le C\left[\eta_{\epsilon,S}\{H>R/2\}+e^{-cR}
             +S^{-1}\mathbb E(H_0-R)_+\right].                                  \tag{6}
```

Thus tightness of the total energy occupation alone would imply uniform integrability of both drifts. The proof below allows even a failure of tightness.

## 3. Entropy at high phase density

This is the step that prevents an uncontrolled negative contribution from large old refresh energies. Use any fixed $`0<\beta<\beta_L`$, and suppress the depth. Write $\nu=\nu_{\epsilon,\beta}$. For a bath let

```math
 q(dz,dz')=\nu(dz)W_a(z,dz'),\qquad q^r(dz,dz')=q(dz',dz)
```

where $W_a$ is its full refresh rate. With $x,y$ the old and new endpoint energies, the common Maxwellian directions give

```math
 r_a(x,y)=\log(dq/dq^r)=(\beta_a-\beta)(x-y).
```

The first marginals of both measures are bounded by $C(1+\sqrt x)\nu(dz)$. For the reversed one this uses boundedness of the bath Maxwellian divided by the reference Maxwellian. Integrals below involving $q$ are summed over the two baths when indicated.

### A stationary equation with a source and a sink

Let $`\mu_t=\mathcal L(Z_t)`$, $f=d\eta/d\nu$, $f'=f(z')$. For the continuous bounded truncation $`U_M(s)=\min(M,\log_+(s/K))`$, $U_M(0)=0,\ K\ge1$, we have

```math
 \sum_a\int f\,[U_M(f')-U_M(f)]\,dq
   = S^{-1}(\mu_S-\mu_0)U_M(f)\ \ge -C_\beta/S .                                \tag{7}
```

For clarity, the transport cancellation does not require differentiable densities. Let $V_t$ be free billiard transport of densities (including all mechanical contacts) on $L^1(\nu)$. It is a strongly continuous isometric group by volume preservation and approximation by bounded continuous functions. Let $`B^*`$ be the net gain minus loss of densities at the two baths. On a finite horizon the mild equation

```math
 f_t=V_t f_0+\int_0^t V_{t-u} B^*f_u\,du
```

follows by telescoping a bounded test transported back along the no-refresh flow from time $t$ and compensating its jumps. Here $`f_t=d\mu_t/d\nu`$. All rate integrals are finite by §2. Integrating in time, or shifting this formula by $`h>0`$ and integrating $`f_{t+h}-V_h f_t`$ over $[0,S]$, gives

```math
 \lim_{h\downarrow0}(V_h f-f)/h=(f_S-f_0)/S-B^*f
 \quad\text{in }L^1 .
```

Indeed the gain-loss terms in the shifted difference are averages of translates of the integrable $`B^*f_t`$, and the mild equation is $L^1$-continuous in time. Transport preserves the integral of the primitive of $U_M$ evaluated at $f$. Differentiation is valid since the difference quotients converge in $L^1$ and the averaged derivatives converge in measure and are bounded. This proves the identity. For the bound, with $`f_0=d\mu_0/d\nu`$, Jensen gives $`\mu_0 U_M(f)\le\mathcal H(\mu_0\mid\nu)+\log\nu(e^{U_M(f)})\le\mathcal H(\mu_0\mid\nu)+\log 2`$. The initial entropy is a fixed Gaussian integral independent of depth.

In (7) one may pass to $U=\log_+(s/K)$. Here are details on integrability. On finite horizons $f_t$ and $f$ are bounded above by a finite constant times a **hotter** Gibbs density relative to $\nu$. Choose inverse temperature $`\beta'<\min(\beta,1/\max_i T_i^0)`$. Relative to that hotter reference the initial density is bounded. The bath gain applied to density one is bounded, since at the target energy $y$ it is a constant times $e^{-(\beta_a-\beta')y}(1+\sqrt y+\text{constant})$. Expand in the number of jumps, dropping survival factors, to bound the density by $C e^{Ct}$ relative to that reference. Thus $U(f)\le C_S+C H$, which is integrable at both traces with the rate weight by §2. No uniform-in- $S$ use is made of this comparison.

### Localization

Let $`A=\{f>K\}`$ and $g_a(x,y)$ be arbitrary bounded continuous functions. For each bath,

```math
 \int f[U(f')-U(f)]\,dq
 \ \le\ \int_A f\left[e^{g_a(x,y)}dq^r-(1+g_a(y,x))dq\right]
       +C_g\int_A K(1+\log(f/K))(1+\sqrt x)\,d\nu .                              \tag{8}
```

Here and below $A$ in an edge integral restricts its first state. On a high-to-high edge use
$`\log(f'/f)\le (f'/f)e^{g_a(y,x)}-1-g_a(y,x)`$.
On a high-to-low edge replace $f'$ on the right by $K$ to estimate $\log(K/f)$. The extra positive term is bounded by $`K e^{\|g_a\|_\infty}dq`$ there. On a low-to-high edge reverse the variables and bound the contribution by $K\log(f/K)dq^r$ at its high end. Low-to-low edges vanish. Swapping the first exponential term on high-to-high edges and extending that positive term to every high source gives (8), using the marginal bounds. This proves the inequality including the leakage through the cutoff.

Pass to a subsequence so $f_i$ under $\eta_i$ converges in distribution on the compactified half-line, with atom $p$ at infinity. Take further diagonal subsequences for the low-density energy submeasures $`\eta_i|_{\{f_i\le K\}}`$ projected onto the full energy vector, at all integer $K$. Their weak limits $l_K$ exist by domination by $K$ times the common product gamma law. They are increasing. Write $`l=\lim_K l_K`$ of mass $1-p$. This also proves (1), by squeezing between continuity cutoffs. At each fixed $K$ the endpoint $3/2$ moments pass to the limit by domination. By (5) and monotone convergence they then converge as $K\to\infty$ to those of $l$. This order of operations is essential.

Take weak limits of the full endpoint laws, which are tight by (5), and denote by $m_a$ their differences from the corresponding marginals of $l$. They are positive of mass $p$. For any reference-null sequence of sets, meaning $`\nu_i(A_i)\to0`$, one has $`\limsup\eta_i(A_i)\le p`$ by cutting at $K$. Conversely, slowly increasing cutoffs realize $p$, since $`\nu_i\{f_i>K\}\le 1/K`$. The references for any two fixed temperatures are uniformly mutually absolutely continuous, by the common position law and fixed velocity density ratios. More precisely the low limits are also independent of reference. For two such references, the mass low at cutoff $K$ for the first and high at cutoff $M$ for the second is at most $K$ times the first reference probability of a set of second probability at most $1/M$. Let $M\to\infty$ and then $K\to\infty$, and interchange the references. We can thus work simultaneously with a countable sequence $\beta\downarrow0$.

The error in (8) tends to zero in the iterated limit. After division by $f$ its cutoff factor is $`1_{\{f>K\}}(1+\log(f/K))/(f/K)`$. This is bounded by one and vanishes at infinity for each fixed $K$. Its upper semicontinuous envelope, allowing equality at $K$, has limiting integral tending to zero as $K\to\infty$ by dominated convergence on the compactified half-line. The factor $1+\sqrt x$ is uniformly integrable by (5).

Consequently (7)–(8) imply, with $`P_a=P_a(m_a)`$, $`Q_a=P_a^{\rm swap}`$,

```math
 \sum_a\left[\int g_a\,dQ_a-\int e^{g_a-r_a}\,dP_a+P_a(1)\right]\le0 .             \tag{9}
```

The projected integrands after integrating the target are continuous of growth at most $C_g(1+\sqrt x)$, using the hotter reference and $`\beta>0`$. This is why (9) does not require convergence of any high-density $3/2$ moments.

Take the supremum over the $g_a$'s. For finite measures $Q,R$ the supremum of $Qg-Re^g$ is $`\int\log(dQ/dR)\,dQ-Q(1)`$, infinite for a singular component. This follows by pointwise optimization and clipping the log ratio, or taking large values on a singular set. Bounded measurable tests at each truncation can be approximated by bounded continuous ones in $L^1(Q+R)$ by regularity. Here $`R=e^{-r_a}P_a`$, $`Q_a(1)=P_a(1)`$, and $`Q_a r_a=-P_a r_a`$ is finite by (5). Reversal gives $`\mathcal H(Q_a\mid P_a)=D_a(m_a)`$. Letting $\beta\downarrow0$ gives the localized inequality

```math
 \boxed{\quad D_L(m_L)+D_R(m_R)\le -\beta_L\,\bar j+\beta_R\,\bar k,\qquad
 \bar j=m_L b_L,\quad \bar k=-m_R b_R .\quad}                                    \tag{10}
```

### A finite-window inequality for the full law

For the uncut law one gets a sharper finite-time remainder. Write $m_a^S$ for the endpoint marginals of $\eta_{\epsilon,S}$, and $`D_0(\beta)=\tfrac12\sum_i r_i(\beta T_i^0-1-\log(\beta T_i^0))`$. For every $`\beta>0`$,

```math
 D_L(m_L^S)+D_R(m_R^S)
 \le D_0(\beta)/S +(\beta-\beta_L)j+(\beta_R-\beta)k .                              \tag{10a}
```

Use the time reversal in the [proposal's calculation](https://github.com/DelicateNorman/pc-open-questions-20261216/blob/64681196a6a672144951c1c0884954bb538aa1a7/piston/README.md), with the following change. Compare the forward path law to the reversal, including velocity signs, of a chain started at $\nu_{\epsilon,\beta}$ with the two refresh kernels multiplied by $e^{h_a(x,y)}$, for arbitrary bounded continuous $h_a$. These chains are nonexplosive by the same domination up to a constant. At fixed refresh times and labels the change of variables on initial phase volume and all proposed new velocities has unit absolute Jacobian. Each flight preserves volume and a refresh simply exchanges the endpoint velocity with an extra velocity coordinate, retaining the old value for the inverse. The Maxwellian rate ratio at a forward jump contributes $-\beta_a(y-x)$ to the log ratio. The reference density contributes $`\beta(H_S-H_0)`$ in addition to the initial log density ratio. The survival factors of the unmodified rates cancel by reversal. The additional terms from the changed rates are

```math
  -\sum_{\rm jumps}h_a(y,x)
  +\int_0^S\sum_a\int (e^{h_a(x_a(t),y)}-1)w(x_a(t),y)\gamma_a(dy)\,dt .
```

All terms are integrable by §2. Take expectations, use nonnegativity of path relative entropy and maximize over $h_a$ as in (9), now with the ordinary swapped and forward edge measures. This proves (10a). We use (10a) directly for the full current.

## 4. From endpoint entropy to a current interval

First record facts about (4). The functions are convex by joint convexity of entropy, vanish at zero, and are nondecreasing on the nonnegative axis. The hot function is finite on $`[0,B_L)`$, by mixing equilibrium with a positive density concentrated near a maximizer of $b_L$ (a mixture of equilibrium and its conditioning on a small interval suffices). It diverges at $B_L$. In fact, writing $m=f\gamma_a$,

```math
 D_a(m)=\tfrac12\iint w(x,y)(f(x)-f(y))(\log f(x)-\log f(y))\,d\gamma_a(x)d\gamma_a(y)
 \ \ge\ \mathcal H(m\mid\gamma_a)+\mathcal H(\gamma_a\mid m).                     \tag{11}
```

This follows by dropping the excess over one in $w$. Non-equivalence gives infinite cost. The maximizer of $b_L$ is unique by strict concavity in $\sqrt x$, so approaching the maximum forces concentration on arbitrarily short intervals of vanishing gamma probability, at divergent entropy by the two-set partition bound.

For the cold bath, tilt its gamma law by $e^{s x}$, $`0<s<\beta_R`$. The outward flux $q=-m b_R$ tends to infinity as $s\uparrow\beta_R$ by gamma scaling, and $D_R=s q$ by the log ratio. Thus $F_R$ is finite on the whole nonnegative axis and

```math
 F_R(v)-F_R(u)\le\beta_R(v-u),\qquad 0\le u\le v,                                \tag{12}
```

by comparing secant slopes to arbitrarily distant tilted points. Small tilts of either sign give $F_a(q)=O(q^2)$ near zero, since the derivative of outward flux is $`\tfrac12\iint w(x,y)(x-y)^2\,d\gamma_a(x)d\gamma_a(y)>0`$. Thus $`0<C_*<B_L`$, and continuity gives equality in (4) at the upper edge. This is the least ceiling following from just the two marginal costs and the entropy budget with equal currents. Indeed, at every $`0<q<C_*`$ the inequality is strict by convexity and the small- $q$ bound, so approximating infima supplies feasible marginals. Even allowing unequal fluxes $\bar j\ge\bar k$ under (10) does not increase the ceiling, by (12).

**Finite-time improvement.** There is a depth-independent $`C<\infty`$ such that for every $`S>0`$

```math
                 -D_0(\beta_R)/(S\delta)\le j\le C_*+C/S.                         \tag{12a}
```

The lower bound is the proposal's, immediate from (10a). For the upper bound one can replace $\beta_R$ in (12) by a strictly smaller number $`b>0`$ on $[0,B_L]$. Indeed for the tilted cold laws of flux $q_s$, $`(\beta_R-s)q_s\to\infty`$ by the leading $3/2$ power of the temperature. Choose $s$ with $`q_s>B_L`$ and $`b=s q_s/(q_s-B_L)<\beta_R`$. Convexity bounds all the indicated secants by $b$. Use $\beta=\beta_R-b$ in (10a). For $j\ge0$ and $k\le j$ we have $`F_R(j)\le D_R(m_R^S)+b(j-k)`$, using zero as the intermediate flux if $`k<0`$. For $`k>j`$ use monotonicity and $k-j\le\mathbb E H_0/S$. Thus

```math
       F_L(j)+F_R(j)-\delta j\le [D_0(\beta)+b\,\mathbb E H_0]/S .
```

The convex function on the left is zero at $`C_*`$ and strictly negative at $`C_*/2`$. Its secant between those points has positive slope, which bounds its growth from below to the right of $`C_*`$. This gives (12a), with the case $`j<0`$ automatic. The same argument with no remainder applies to the exchange process in stationarity, or one can take the published ordered limits in (12a).

Suppose now that the low part $l$ satisfies $`l b_L=-l b_R=I`$. We prove this premise separately in §§5–6. Since $b_a$ is continuous bounded above, with a negative tail, weak convergence and (5) give numbers $`d_L,d_R\ge0`$ such that

```math
             j_*=I+\bar j-d_L,\qquad k_*=I+\bar k+d_R,\qquad j_*\ge k_* .          \tag{13}
```

These numbers account for any lost $3/2$ moments of the old energies. In particular $\bar j\ge\bar k$. By (10), $\bar k\ge0$ (otherwise $`\beta_R\bar k-\beta_L\bar j<0`$). If $`p>0`$, divide by $p$ and apply (12) to get

```math
 F_L(\bar j/p)+F_R(\bar j/p)\le\delta\bar j/p .
```

For $p=0$ both raw fluxes vanish. Thus $`0\le k_*-I\le j_*-I\le p C_*`$ in all cases, and even

```math
          d_L+d_R+\lim_i\mathbb E H_{S_i}/S_i=\bar j-\bar k\le p C_* .
```

For the unconditional bound, (12a) gives $`j_*\le C_*`$ and (10a) with fixed $`\beta>0`$, followed by $\beta\downarrow0$, gives $`\beta_R k_*\ge\beta_L j_*`$.

## 5. The low-density part as depth vanishes

### Fixed-window averaging for the comparison process

Write $P_t$ for the exchange semigroup on energies. A bulk jump on a ball-piston pair $(b,p')$ replaces it by $((1-u)b+p',ub)$ at rate

```math
 \pi\max(\sqrt{p'},\sqrt{ub})\,\frac{du}{\pi\sqrt{u(1-u)}} .
```

Bath kernels are as in §1. We give details of a strengthening of the fixed- $n$ recurrence estimates of [Peng, Deng and Zou, §2.1](https://arxiv.org/abs/2612.23908v1). For every $`t>0`$, $P_t$ has a common minorizing probability with positive weight over **all** starts. Its invariant probability $\pi_n$ has an exponential moment in $H$.

Let $P$ denote the embedded transition and $\Lambda$ the total rate, comparable to $1+\sqrt H$ by the kernel formulas. The argument of §2 for positive injections applies. In at most $n$ jumps, with probability at least $`p_0>0`$ for large starting $H$, one removes at least $cH$ in decreases. Move energy from a largest site successively leftward with $1/4\le u\le3/4$, then refresh site 1 into $[0,1]$. At least a quarter of the donor reaches the receiver at each step, and prescribed rates up to the refresh are bounded below by $c_n\sqrt H$ while the total rate is at most $C_n\sqrt H$. For the full $n$ jumps the sum $Y$ of positive increments satisfies $\mathbb E e^{\theta Y}\le(1+C\theta)^n$ for all small $`\theta>0`$, since the embedded mark bound divides by $\Lambda\ge2$. Hence

```math
 P^n H\le (1-c')H+C,\qquad P^n e^{\theta H}\le (1-c'')e^{\theta H}+C_\theta .
```

For the second inequality divide by $e^{\theta H}$ and subtract at least $p_0(1-e^{-\theta cH})$ from the bound on $\mathbb E e^{\theta Y}$, choosing $\theta$ small first.

For $U=H,e^{\theta H}$, put $`V_U=\sum_{r=0}^{n-1}P^r U`$. It lies between $U$ and $C(1+U)$, and $L V_U=\Lambda(P^n U-U)$. Thus $`L V_H\le C-c V_H^{3/2}`$ and $`L V_{\exp}\le C-c V_{\exp}`$. Dynkin's formula from a point is justified by the finite-window Poisson bound with a slightly larger exponent. Jensen and scalar comparison give

```math
 \sup_z P_t H(z)\le C(1+t^{-2}),\qquad
 \sup_{t\ge0} P_t e^{\theta H}(0)<\infty .                                        \tag{14}
```

Indeed above a constant threshold the derivative of the first mean is at most $-c'$ times its $3/2$ power.

To see the minorization, by time $t/2$ there is probability at least $1/2$ of entering a fixed compact energy set at that time by (14). During the next quarter prescribe a sweep, a left refresh in $[1,2]$ followed by bonds $1,\dots,n-1$ with interior fractions in $[1/4,3/4]$, and no other jumps. This has uniformly positive probability by the transmitted-energy bound, bounded rates and the time simplex. All ball energies are then bounded below by some $`a>0`$, and all energies above by $M$. During the last quarter use another sweep. For input $x$, choose a common box of target energies $t_j$, small in $[a/4,a/2]$ for even $j$ and large in $[2M+2,2M+3]$ for odd $j$. The pre-turn energies are

```math
 A_n=t_n,\qquad A_j=t_j+A_{j+1}-x_{j+1}.
```

At odd $`j<n`$ the new piston mark is $`A_{j+1}\in(0,A_j)`$. At even $`j<n`$ it is $`t_j\in(0,x_{j+1})`$. Indeed each odd target more than pays for the next two subtractions, and the final $A_n$ is positive. The refresh is $A_1$. The marks as functions of the targets have absolute Jacobian one. For example use signed rightward transfers on successive bonds and the new first energy as coordinates. The output is their triangular first-difference map with the unchanged inputs added. In this coordinate change each successive transfer depends on its current piston mark with derivative $1$ or $-1$ given earlier marks. The rates in the new piston energies have densities bounded below on this box by compactness and the displayed kernel. The same holds for the refresh. Survival factors have a common lower bound. This proves minorization by normalized volume on the box.

In particular the unit skeleton contracts total variation distance by a fixed factor less than one, by subtracting the common measure. Completeness gives its unique invariant probability, also invariant in continuous time by commutation, and convergence uniform over starts at a geometric rate at integer times. Equation (14) gives the asserted exponential moment by truncation. Integrating total-energy balance now gives $`\pi_n b_L=-\pi_n b_R=J_n`$. For each bounded continuous energy test $\phi$,

```math
 \mathbb E\left|\frac1U\int_0^U \phi(X_t)dt-\pi_n\phi\right|^2\le C\|\phi\|_\infty^2/U
 \quad(U\ge1).                                                                     \tag{15}
```

Condition on the earlier of two times and use uniform geometric decay for the later centered test. This proof needs no stationarity of the start.

### The comparison current is strictly inside the interval

In fact $`0<J_n<C_*`$. Here are details that do not use a large-system limit. Start the exchange process with the equilibrium product gammas at $T_R$. For each bulk bond let $P_i^\circ$ be the stationary rate measure on ordered pre- and post-pair energies, and $D_i^\circ$ its entropy relative to its swap. Write $\pi_{n,a}$ for the endpoint marginals. Then

```math
 \delta J_n\ \ge\ D_L(\pi_{n,L})+D_R(\pi_{n,R})+\sum_{i=1}^{n-1}D_i^\circ.          \tag{15a}
```

Indeed at pair total $`h>0`$, old piston energy $p'$ and new piston energy $y$, the bulk rate has density

```math
        \frac{\max(\sqrt{p'},\sqrt y)}{\sqrt{y(h-p'-y)}},\qquad 0<y<h-p'
```

when $`p'<h`$. Multiplication by the conditional equilibrium density proportional to $(p')^{-1/2}$ makes this symmetric under interchange of $p',y$. The equilibrium product also reverses the equilibrium bath rates. Consequently the log ratio for reversing a finite list of jumps, with the same equilibrium start on both sides and the actual two-temperature rates, is just $\delta$ times left heat. For the unmodified rates this follows by multiplying the edge detailed-balance identities along the list, since holding factors cancel and the left target density changes by a constant times $e^{\delta y}$. Finite-time laws from this product stay absolutely continuous by the same edge symmetry and the bath densities. Tilt the reverse rates independently by exponentials of bounded continuous tests of each ordered edge as for (10a), including bulk bonds. Divide by time and pass to stationarity for these tests and the left heat by uniform mixing and the exponential moment bound from the drift of $V_{\exp}$, taking $`\theta<\beta_R`$. Maximizing then gives (15a).

If $J_n=0$, all terms vanish. The endpoints have their own equilibrium gamma marginals by (11). Bulk symmetry implies that every adjacent ball has mean twice that of the piston. To see this directly, divide the symmetric pair edge measure by $\max(\sqrt{p'},\sqrt y)$ wherever positive. For a positive ball energy the resultant kernel has total mass $\pi$ and mean mark $(h-p')/2$ after normalization, by the arcsine law. For a zero ball energy and positive piston energy it instead has mass $\pi$ at zero by the original mark rule, giving the same mean. The all-zero pair contributes zero on both sides. Equality of the integrals of $p'$ and $y$ proves the assertion. The mean ratios along the chain would force $`T_L=T_R`$. Thus $`J_n>0`$. By prefix conservation every bulk mean transfer equals $J_n$, so its edge measure cannot be symmetric and (15a) has strictly positive bulk cost. This gives $`F_L(J_n)+F_R(J_n)<\delta J_n`$, proving the strict upper inequality as well.

### Transferring the law of large numbers to the low-density mass

Let $T_t^\epsilon$ be the mechanical semigroup, and let $`\sigma_i^K=\eta_i|_{\{f_i\le K\}}`$. For fixed $U$ write $`R_U^\epsilon=U^{-1}\int_0^U T_t^\epsilon dt`$. We have

```math
 \|\eta_i R_U^{\epsilon_i}-\eta_i\|_{\rm TV}\le 2U/S_i,\qquad
 \sigma_i^K R_U^{\epsilon_i}\le K C_U \nu_i .                                       \tag{16}
```

For the second inequality use the finite-window gain bound in §3 directly at inverse temperature $`\beta<\beta_L`$, starting at the reference. Thus for nonnegative bounded $\phi$, the limsup of $`(\sigma_i^K R_U^{\epsilon_i})\phi`$ is at most $l\phi$ for continuous energy tests. Indeed, split final states at $f_i=M$. The high part costs at most $`K C_U\|\phi\|_\infty/M`$, and the low part is bounded by the first inequality and the definition of $l_M$. Send $M\to\infty$ at fixed $K,U$.

On the other hand

```math
 \left|(\sigma_i^K R_U^{\epsilon_i})\phi-\sigma_i^K(1)\pi_n\phi\right|
 \le K\,\mathbb E_{\nu_i}\left|U^{-1}\int_0^U \phi(E_t)dt-\pi_n\phi\right|.
```

By fixed-window path convergence in [Peng, Deng and Zou, Theorem 5](https://arxiv.org/abs/2612.23908v1) the expectation tends to that of the exchange chain with the common-temperature start. The integral is a bounded continuous path functional at paths with at most finitely many jumps, by convergence at continuity times and bounded convergence. By (15) its limiting value tends to zero as $U\to\infty$. Hence $`l\phi\ge l_K(1)\pi_n\phi`$. Let $K\to\infty$ and use equality of masses to obtain

```math
                               l=(1-p)\pi_n .
```

This proves (2) by §4. The use of a common hot reference avoids imposing any conditional independence of directions or positions on the actual time averages.

## 6. Fixed depth and a sufficient criterion for both limits

Fix the depth. Take the supremal reference mass of positive-density sets of absolutely continuous invariant probabilities. If any exist, a countable positive mixture of a maximizing sequence attains it, since its positive-density set is the union modulo null sets. Denote this invariant probability by $\lambda$ and the set by $C_\epsilon$. Every other such probability is supported there by maximality. If none exist use $C_\epsilon=\varnothing$.

For each fixed time $t$, the mechanical kernel has no flow from $C_\epsilon$ to its complement modulo volume, by invariance of $\lambda$. It also has no flow in the other direction. Indeed changing the two bath temperatures to a common temperature gives equivalent finite-time path laws from the reference start. At each finite list of ordered refresh times and labels the mark densities and survival factors are strictly positive for both dynamics, and nonexplosion was proved in §2. The common-temperature dynamics preserves its Gibbs law by reflection and the symmetry of the refresh edge measures. Consequently zero flow one way implies zero flow the other way for this dynamics and hence for the original one.

On $C_\epsilon$ density evolution relative to $\lambda$ is a contraction on $L^1$ and $L^2$, the latter by conditional Jensen under the stationary law. Its continuous-time averages converge in $L^2$ for $L^2$ inputs. Indeed the closed span of differences $`h-T_t^* h`$, where the star denotes density evolution, has averages tending to zero by telescoping. The orthogonal complement consists of common adjoint fixed vectors, which are themselves fixed by the contractions by equality in Cauchy–Schwarz. The averages are defined by integration against tests, or by strong measurability on these separable spaces. Approximation and $L^1$ contraction prove the asserted total variation convergence from $`\mu_0|_{C_\epsilon}`$ to an invariant subprobability $\lambda_\epsilon$.

On $C_\epsilon^c$ every fixed low-density cutoff has mass tending to zero. To prove it, restrict the Cesàro densities to that complement and call them $h_i$. Extract simultaneous weak $L^2(\nu)$ limits $g_K$ of $\min(h_i,K)$ at integer $K$. They are increasing and $g=\sup g_K$ has integral at most one. For every fixed $t$ and $K$, the transported truncated measures have densities bounded by $`K\,d(\nu T_t^\epsilon)/d\nu`$, an integrable bound, and by the densities of the transported untruncated laws. The latter differ from $h_i$ by $o(1)$ in $L^1$ by telescoping. Hence

```math
                         (g_K\nu)T_t^\epsilon\le g\nu .
```

Explicitly, the transported densities are bounded by $\min(h_i,M)$ plus the absolute telescoping error and the excess of the integrable bound over $M$. Test against bounded nonnegative functions, pass to the weak limits, then send $M\to\infty$. Increasing $K$ gives equality for $g\nu$ by mass conservation. A positive mass would contradict maximality, so $g=0$. This works on every subsequence.

Thus the low-density energy measure $l$ is the energy projection of $\lambda_\epsilon$. On $C_\epsilon$ the converging densities are uniformly integrable relative to $\nu$, while on its complement the preceding argument removes all bounded cutoffs. Equation (5) gives finite endpoint $3/2$ moments for the limit. Invariance gives $`\lambda_\epsilon(b_L+b_R)=0`$ without an assumption on its total-energy moment. Apply invariance to $H\wedge R$ and pass to the limit, since the absolute jump changes times rates are bounded after integration by $`C(1+x_L^{3/2}+x_R^{3/2})`$. This proves (3).

**A criterion using only occupation densities.** If at each sufficiently small fixed depth even one subsequence $S\to\infty$ has uniformly integrable phase densities relative to the reference, (3) has $p=0$, so the inner limits exist. If in addition the resulting invariant laws $\lambda_\epsilon$ have uniformly integrable densities as $\epsilon\downarrow0$, the two orders agree. To see this, for any sequence of depths choose times so large that both the current error to its inner limit and the total variation distance to $\lambda_\epsilon$ tend to zero. Then (1) vanishes and (2) applies. This argument uses fixed-depth convergence proved first. A bounded relative entropy of the occupations along those subsequences, with a common bound for small depths, would suffice for both conditions by the entropy tail bound and lower semicontinuity. I have no such estimate. In particular, (7) controls a rate of entropy production and does not provide it.

## 7. Size and sharpness of the two-bath ceiling

For bath $a$ let $`m_s(dx)=e^{s x}\gamma_a(dx)/\gamma_a(e^{s x})`$, and write $`q_a(s)=-m_s b_a`$ for **outward** heat. Define

```math
 C_a=q_a'(0)=T_a^2\big[\alpha_a+(2\alpha_a+3/4)\gamma_a(\sqrt x)\big],
 \qquad B'_a=q_a''(0)/2 .
```

Here $B'_a$ just denotes the quadratic coefficient. Indeed with $m=\gamma_a(\sqrt x)$, $`T=T_a,\ \alpha=\alpha_a,\ h=(1-sT)^{-1}`$, gamma scaling gives

```math
 q_a(s)=T\{\alpha(h-1)+m[\alpha h+(\alpha+1/2)h^{3/2}
                              -\alpha h^{1/2}-(\alpha+1/2)]\}.                      \tag{17}
```

For bath temperatures tending to a common positive finite value set

```math
 R=C_L^{-1}+C_R^{-1},\qquad
 V=B'_L/C_L^3-B'_R/C_R^3 .
```

The coefficients here are evaluated at the **actual** two temperatures. Then

```math
                    C_*=\delta/R-V\delta^2/R^3+O(\delta^3).                        \tag{18}
```

In particular any limiting mean current is bounded to first order by the two endpoint conductances in series times the inverse-temperature difference. The precision in (18) concerns only the optimal ceiling (4).

Here is a derivation including the lower bound on the optimization cost. Suppress the bath index. For prescribed signed outward flux $q=q(s)$ near zero, the infimum of $D$ is

```math
                                s q(s)+O(s^4).                                     \tag{19}
```

The upper bound $s q(s)$ follows from $m_s$. For the lower bound take any candidate $\mu=f\gamma$ of this flux and cost at most $s q(s)$. By (11), $`\|\mu-\gamma\|_{\rm TV}=O(|s|)`$. For instance $(a-b)\log(a/b)\ge2(a-b)^2/(a+b)$ and Cauchy–Schwarz suffice.

On $`x<y`$ use $P=\mu(dx)w(x,y)\gamma(dy)$, $r=f(y)/f(x)$, and $\varphi(r)=(r-1)\log r$. Then $`D=\int_{x<y}\varphi(r)dP`$. Let $`G(u)=\sup_{r>0}\{(r-1)u-\varphi(r)\}`$. The maximizing $r$ solves $\log r+1-1/r=u$, so $G(0)=G'(0)=0,\ G''(u)=r^2/(1+r)\le e^{|u|}$. Put

```math
 c_s(x)=\int_{y>x} w\,G(2s(y-x))\,\gamma(dy),\qquad
 M h(x)=\int w(x,y)(h(x)-h(y))\gamma(dy).
```

Here $`\|c_s\|_\infty=O(s^2)`$ because on this half-plane $w\le1+2\sqrt y$. Solve $`M h=c_s-\gamma c_s`$ with $\gamma h=0$ by taking

```math
 h(x)=\frac{c_s(x)-\gamma c_s+c}{1+\sqrt x+\gamma(\sqrt y)}
```

where $c$ enforces centering. Indeed $Mh$ differs from the desired function by a constant and both have zero mean. Thus $`\|h\|_\infty=O(s^2)`$.

Apply the defining inequality of $G$ at $u=2s(y-x)+h(y)-h(x)$. The integral of $(r-1)u$ on this half-plane is $2s q+\mu M h$. With

```math
 d_s(x)=\int_{y>x}w\,[G(u)-G(2s(y-x))]\,\gamma(dy)
```

we obtain $`D(\mu)\ge 2s q-\gamma c_s-\mu d_s`$. The derivative bound gives $`\|d_s\|_\infty=O(|s|^3)`$ by gamma integration. For $\mu=m_s$ the gap in this inequality is $O(s^4)$ because the optimizing dual variable for $r=e^{s(y-x)}$ is $`u_*=s(y-x)+1-e^{-s(y-x)}`$. We have

```math
 |u-u_*|\le C s^2(1+y^2)e^{|s|y}.
```

In Taylor's remainder for $G$ between these two arguments one can bound $G''$ by $`e^{\max(0,u,u_*)}\le C e^{2|s|y}`$, since $r\le1$ at negative arguments and $1-e^{-v}\le v$. Integration against $P(m_s)$ gives the claimed order. Finally replacing $`m_s d_s`$ by $\mu d_s$ costs $O(s^4)$ by total variation. This proves (19) with all constants uniform on a compact temperature interval in $(0,\infty)$.

Series inversion gives the cost $`q^2/C_a-B'_a q^3/C_a^3+O(q^4)`$ for outward $q$. Use $-q$ at the left and $q$ at the right in (4). The resulting cost divided by $`q>0`$ is nondecreasing and equals $R q+V q^2+O(q^3)$. This places the upper edge at order $\delta$ and proves (18).

There is also a smaller scale for the total missing moments and storage in (13). Define

```math
 W_*=\sup\{v-u:0\le u\le v,\ F_L(v)+F_R(u)\le\beta_R u-\beta_L v\}.
```

Equation (10) shows

```math
 d_L+d_R+\lim_i\mathbb E H_{S_i}/S_i\le p W_*,
 \qquad W_*\le \delta C_*/\beta_R,\qquad
 W_*=\frac{\delta^2}{4\beta_R R}+O(\delta^3).
```

Indeed for $`p>0`$ use $v=\bar j/p,\ u=\bar k/p$. Every feasible pair satisfies $`v\le C_*`$ by (12) and $v-u\le\delta v/\beta_R$, so $v=O(\delta)$ and $v-u=O(\delta^2)$. By (19) the cost is $R v^2+O(\delta^3)$. Complete the square in $\delta v-Rv^2$ to get the upper bound. Taking $v=\delta/(2R)$ and $v-u=\delta^2/(4\beta_R R)-K\delta^3$ with a sufficiently large fixed $K$ gives feasibility for small $\delta$. This last sharpness assertion is again only for the entropy constraints.

## 8. An alternative quantitative reduction to bounded tests

Use the Euclidean distance of square-root energy vectors and the norm $`\|g\|_{\rm BL}=\|g\|_\infty+\mathrm{Lip}(g)`$. Fix a unit slow-time window. Define

```math
 d=\sup_{\|g\|_{\rm BL}\le1}
 \left|\frac1S\int_0^S \mathbb E\,[g(E_{t+1})-P_1 g(E_t)]\,dt\right|,\qquad
 v=\min(1,d+2/S).
```

Here $E_t$ is mechanical, and the predictor $P_1$ uses just the exchange chain. For every $S\ge1$ there is a bound with constants independent of depth and time,

```math
 \boxed{\quad |A_\epsilon(S)-J_n|
        \le \mathbb E H_0/S+C v(1+\log(1/v))^{3/2}.\quad}                        \tag{20}
```

In fact $d+2/S$ may be replaced by $`\|\zeta-\zeta P_1\|_{\rm BL}^*`$, where $\zeta$ is the energy projection of $\eta_{\epsilon,S}$, the star denotes the supremum over the unit test ball and the right side at zero is interpreted by continuity. The latter discrepancy is bounded by $d+2/S$ by telescoping. In using an upper bound for the discrepancy we make the truncation choice below directly at that upper bound.

### A Lipschitz estimate for the skeleton

There exist constants $`a<1`$, $`C<\infty`$ such that

```math
 \mathrm{Lip}(P_1 g)\le a\mathrm{Lip}(g)+C\mathrm{osc}(g).        \tag{21}
```

Couple two copies by using the minimum of the two rate densities for common marks, and running excess rates separately up to the first mismatch. This has the prescribed marginals by summing rates. After a mismatch use any coupling. In square roots, a common bath mark kills the difference at its site. A common bulk mark maps the ball and piston coordinates $`(z_b,z_p)`$ to $`(\|(\sqrt{1-u}z_b,z_p)\|,\sqrt u\, z_b)`$. Consequently the squared differences satisfy

```math
 e_b'\le(1-u)e_b+e_p,\qquad e_p'=u e_b .
```

Distance cannot increase before a mismatch. The mismatch rate is at most $C$ times the initial distance $D$, since each rate density relative to the fixed mark law is Lipschitz uniformly in the mark. Thus the mismatch probability by time one is at most $CD$.

For all sufficiently small $D$ there is a probability bounded below, independent of the starts, that no mismatch occurs and the final distance is at most $\kappa D$, with $`\kappa<1`$. Indeed by (14), the first copy is in a fixed compact set at time $1/2$ with probability at least $3/4$. Subtract the mismatch probability. The other copy is then in a slightly larger compact set. Prescribe a common forward sweep as in §5, then **twice** run bonds $n-1,n-2,\ldots,1$ in reverse order, followed by a common left refresh into $[1,2]$. Use interior fractions as before. The forward sweep makes all balls uniformly positive. During the two reverse sweeps each ball retains at least a quarter of its energy at each of its at most four hits, giving uniform lower rates for the common marks. Bounded total rates and the time simplex give the positive probability including absence of other events. In the nonnegative linear upper bounds for the $e_i$'s, each column has sum one at a bulk hit. At least $4^{-2(n-1)}$ of each column at the start of the two reverse sweeps reaches site one. To see this, in the first sweep follow an initial ball's column by retaining at least a quarter at every hit. An initial piston's column moves entirely to a ball at its first incident hit. Follow it there by retention through the rest of the sweep. Thus every column has at least $4^{-(n-1)}$ on some ball. In the second sweep that ball keeps at least a quarter when first hit on its right, then one can follow successive transfers left at each incident bond, each with fraction at least a quarter. For site one just follow retention. This gives the stated bound, and the last refresh kills the mass that reached site one. Hence $\kappa=\sqrt{1-4^{-2(n-1)}}$ works. A single reverse sweep would fail this column argument, since an interior piston first sends its mass to the right. On other matched paths use nonexpansion, and on mismatches use the oscillation. This proves (21) for nearby starts. Subdivision of a straight segment in the square-root orthant gives the global bound.

By the minorization in §5 the oscillations of $P_1^m g$ decay geometrically. Summing (21) therefore gives a finite Lipschitz sum, and the Poisson series

```math
 u_g=\sum_{m\ge0}(P_1^m g-\pi_n g)
```

converges uniformly with $`\|u_g\|_{\rm BL}\le C\|g\|_{\rm BL}`$. Telescoping proves

```math
              |(\zeta-\pi_n)g|\le C\|g\|_{\rm BL}\|\zeta-\zeta P_1\|_{\rm BL}^*.     \tag{22}
```

### Two opposite truncations

For $M$ above a fixed constant define $`b_a^M(x)=b_a(\min(x,M))`$. This dominates $b_a$ because the latter eventually decreases, and its bounded Lipschitz norm in square roots is $O(M^{3/2})$. Its $\pi_n$-mean differs from the uncut mean by $O(e^{-cM})$ by (14). By (5),

```math
          -\zeta b_R^M-\mathbb E H_0/S\ \le\ A_\epsilon(S)\ \le\ \zeta b_L^M .
```

Apply (22) at the two ends and choose $M=M_0+c^{-1}\log(1/v)$, with $M_0$ large. At $v=1$ use the trivial discrepancy bound two. This proves (20). In particular, after establishing inner existence, it would suffice that $`\lim_{\epsilon\downarrow0}\limsup_{S\to\infty} d=0`$. The published fixed-window theorem alone gives no such estimate over late starting times.

The logarithmic power is sharp for the inference from an approximate invariant **energy law and scalar mean energy balance alone**. To see this, stationarity of $\pi_n$ implies that for all large $M$ it gives mass at least $e^{-C_0 M}$ to a set with $x_L\in[M,M+1]$ and all other energies in a fixed compact box. Start in a compact box of positive mass, prescribe just a left refresh into that interval in unit time, and use the exponential gamma density and survival lower bound $e^{-C(1+\sqrt M)}$. Remove a proportional submeasure of mass $`s_M=e^{-C_0 M}`$ from this set and replace it by the same mass at a point with left energy zero and right energy chosen to preserve the mean of $`b_L+b_R`$. Such a right energy exists by continuity and the negative divergence of $b_R$. Call the resulting probability $\zeta_M$. Its scalar mean balance is zero, its discrepancy in (22) is at most $4s_M$ by total variation, yet $`\zeta_M b_L-J_n\ge c s_M M^{3/2}`$. This example tests the estimate alone. Its construction does not show that such laws occur in the mechanical chain.

## 9. Scope and checks

The main open step is to control the concentrating part at fixed depth and then as depth vanishes, or to show by other means that its current has the required limits. Neither a full-volume invariant probability at each small depth nor the uniform control in §6 or §8 has been proved here. A singular invariant orbit does not supply a failure of any of these conditions for the prescribed start. The fixed-depth limit and its proposed equality with the known ordered limit therefore remain unresolved.

Run `python3 verify_all.py` without optimization. The companion Python verifier checks exact finite identities and inequality certificates used above. In particular it exercises the cutoff crossing terms, the entropy reversal sign, both directions of the moment correction, the sweep Jacobians and contraction, bulk reversal, the storage optimum and the expansion at the two endpoints. It cannot verify an infinite-time billiard theorem or replace the cited fixed-window convergence result.

