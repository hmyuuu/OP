# A reversible spin system with finite Mpemba onset times

**Scope.** This solves the microscopic construction and size-scaling parts of [Physics Commons PC-1358](https://openrsi.foundation/openrsi-physics/commons/p/PC-001358/). It gives a quantitative test for a matched experiment. **The experimental observation remains open here.** All numbers below are theoretical predictions or bounds.

In the cooling example, the temperatures in decreasing order are $7,7/3,1$. The last is the common bath. In units of one ring per spin on average, the instability occurs at **1.6288 versus 4.1114** (rounded). Both times are strictly positive. Their standard deviations are asymptotic to $\sqrt{154.663/N}$ with the coefficient rounded. For $N\ge4096$ a finite-sample bound separates them by at least $0.2$ with probability above $0.998$, even with specified readout error. A second parameter set gives inverse Mpemba ordering under heating.

The instability is an actual sign change in the drift of a small magnetization. One can also read it from a two-time spin correlation. Reaching a fixed visible magnetization below the ordered equilibrium magnitude takes order $\log N$ time to appear. We derive the limiting distribution of that later time and show that even its **ranking** can differ from the instability ranking.

## 1. What is being compared

[Holtzman and Raz, Communications Physics 5, 280 (2022)](https://doi.org/10.1038/s42005-022-01063-2) construct a phenomenological free energy with the timing effect. Their separate antiferromagnetic example illustrates finite-time loss of stability and its finite-size statistics. See also the [preprint, Secs. IV–V and Appendix A](https://arxiv.org/abs/2204.03995). [Teza et al., Sec. 3.2](https://arxiv.org/abs/2502.01758v3) ([journal version](https://doi.org/10.1016/j.physrep.2025.10.009)) distinguish this from final relaxation and identify the microscopic and experimental questions. The present construction realizes both the transient stability change and the reversed timings in one reversible chain. It follows the proposed kinetic Ising route. The slow variable is the fraction of sites with equal slot occupancies, and both its temperature dependence and its feedback on the spins follow from Gibbs conditioning.

There is earlier microscopic numerical evidence of faster ordering from hotter starts by other measures, including [Ising simulations](https://arxiv.org/abs/2210.02727) and [energy and ordering growth in Potts and Ising models](https://arxiv.org/abs/2309.03709). [Blom et al.](https://arxiv.org/abs/2604.28117) analyze reentrance and relaxation modes for a paramagnetic destination. These are different tests. The claims here concern the specified onset, its noise, and its relation to a later threshold. No priority claim, finite-range result or conclusion about mixing time is needed.

## 2. Sites, Hamiltonian and dynamics

Set $k_B=1$, $\beta=1/T$. At each of $N$ sites put an Ising spin $\sigma_i$ and two internal slots. A slot is either empty (one state) or occupied ($D$ distinct colors, each costing $E=k\log 2$). A label is the pair of slot states. Write $n_i$ for the number occupied and $b_i=1$ if $n_i=0$ or $2$, zero otherwise. Put

```math
 m=N^{-1}\sum_i\sigma_i,\qquad y=N^{-1}\sum_i b_i,\qquad
 J(y)=1/4+y,\qquad
 H_N=E\sum_i n_i-\tfrac{N}{2} J(y)m^2 .
```

This is an extensive, all-to-all interaction, including a coupling of one label to pairs of spins. The Hamiltonian is independent of temperature. Keep its diagonal terms as written.

Each spin has a rate-one clock and each whole label a clock of rate $r=1/4$. All clocks are independent Poisson clocks. On a ring redraw that variable from its conditional Gibbs law at the current bath. For a spin the new mean is $`\tanh[\beta J(y)(m-\sigma_i/N)]`$. For a label the three occupancy weights are

```math
 e^{\beta m^2/2},\quad 2w,\quad w^2 e^{\beta m^2/2},
 \qquad w=D2^{-k\beta},
```

with uniform choice within occupancy classes. Thus the new mark has probability

```math
 P_\beta(m)=\frac{(1+w^2)e^{\beta m^2/2}}
 {2w+(1+w^2)e^{\beta m^2/2}},\qquad
 p_\beta=P_\beta(0)=\frac{1+w^2}{(1+w)^2}.
```

The mark probability has its minimum at $w=1$. Its nonmonotonicity comes entirely from fixed energies and multiplicities. The magnetization feeds back on the labels, with
$`0\le P_\beta(m)-p_\beta\le\beta m^2/8`$ by the logistic derivative bound.

These conditionals follow by taking differences of $H_N$. Both directions along a single update edge have the common marginal Gibbs factor times the product of the two conditional probabilities and the clock rate. This proves detailed balance. All choices have positive probability, so the chain is irreducible. The counts $(m,y)$ themselves form a Markov chain because updates use only those counts and the old value being replaced. Colors need never be simulated. The preparation is the full finite- $N$ canonical law. Switch only the bath at time zero to $\beta_b=1$.

|Protocol|$(k,D)$|Start|$\beta_i$|$w_i$|$`p_i=p_{\beta_i}`$|Limiting onset|
|---|---|---|---|---|---|---|
|Cooling|$(7,8)$|H, farther|$1/7$|$4$|$17/25$|$(1.6288,1.6289)$|
|Cooling|same|W, nearer|$3/7$|$1$|$1/2$|$(4.1113,4.1114)$|
|Cooling|same|C, alternative nearer|$\log 30/\log 128$|$4/15$|$241/361$|$(1.8592,1.8593)$|
|Heating|$(24,2^{28})$|farther|$29/24$|$1/2$|$5/9$|$(3.4954,3.4955)$|
|Heating|same|nearer|$7/6$|$1$|$1/2$|$(4.1113,4.1114)$|

The heating example uses large, finite degeneracy. Compare rows only within a protocol. Both parameter sets have the same projected bath law since $w_b$ equals $1/16$ or $16$. Write

```math
 q=p_b=257/289,\quad \theta=3/4,\quad a=q-\theta>0,\quad d_i=q-p_i .
```

## 3. Equilibrium phase diagram along the quenches

Summing the labels exactly leaves the spin binomial multiplicity times
$`\exp(N\beta m^2/8)[2w+(1+w^2)e^{\beta m^2/2}]^N`$.
The log weight per site in the limit, up to a constant, is

```math
 \Phi_\beta(m)=h((1+m)/2)+\beta m^2/8+
       \log[2w+(1+w^2)e^{\beta m^2/2}],
 \qquad h(x)=-x\log x-(1-x)\log(1-x).
```

By binomial bounds the error is uniformly $O(\log N/N)$, so the equilibrium concentrates on global maximizers. At fixed $m$ the marks are iid Bernoulli of mean $P_\beta(m)$.

For $`0<u<1`$ put

```math
 B_\beta(u)=\frac{\mathrm{atanh}\sqrt u}{\sqrt u}
            -\beta J(P_\beta(\sqrt u)).
```

Then $`\Phi_\beta'(m)=-m B_\beta(m^2)`$. By the power series of the first term and the logistic derivative,
$`B_\beta'(u)\ge 1/3-\beta^2/8>0`$ throughout $0\le\beta\le29/24$. Also $B_\beta(1^-)=+\infty$. Hence $L(\beta)=\beta J(p_\beta)$ completely decides the phase. For $L\le1$ only zero maximizes, and for $`L>1`$ precisely $\pm m_{\rm eq}$ maximize with $`B_\beta(m_{\rm eq}^2)=0`$. At a transverse crossing the ordered solution has
$`m_{\rm eq}^2\sim(L-1)/B'_{\beta_c}(0)`$. The gain in $\Phi$ over zero is asymptotic to $`(L-1)^2/(4B'_{\beta_c}(0))`$, by integrating $-m B_\beta(m^2)$. This establishes second order and excludes first-order preemption.

* In cooling $`L<1`$ through $\beta=3/7$ by $J\le5/4$. From there to the bath $p_\beta$ increases, and $`L(1)>1`$. Start C has $`\beta_C<4/5`$ so is also disordered. Exactly one transition intervenes.
* In heating on $[1,29/24]$, $w$ decreases from $16$ to $1/2$ as $\beta$ increases. On $[1/2,2]$ in $w$, $p_\beta\le5/9$ and $`(29/24)J(5/9)<1`$. On $[2,16]$,

```math
 -p_\beta'=24\log 2\,\frac{2w(w-1)}{(1+w)^3}>5/4.
```

The rational factor takes its minimum at an endpoint, since its derivative has the sign of $-w^2+4w-1$. Thus $`L'<0`$ there. Since $`L(1)>1`$, exactly one transverse transition intervenes on heating as well. We make no assertion about colder phases outside this interval.

For later use, at each start

```math
 \sqrt N m(0)\Rightarrow \mathcal N(0,v_i),\qquad
 v_i=[1-\beta_i J(p_i)]^{-1}.
```

Indeed $\Phi(m)-\Phi(0)\le -m^2/(2v_i)$ by monotonicity of $B$. On $|m|\le1/2$, Stirling gives a smooth positive prefactor times $N^{-1/2}e^{N\Phi(m)}(1+O(1/N))$. Summation on $|m|\le N^{-1/2}$ bounds the normalization below by a constant times $e^{N\Phi(0)}$. Outside $|m|\le1/2$ the exponential gap absorbs polynomial factors. The Gaussian bound and the Taylor expansion at zero now give the displayed limit by Riemann sums and uniformly bounded moments of all fixed orders. The same moment bounds hold for $\sqrt N(y(0)-p_i)$ by conditional binomial concentration and the quadratic mark correction.

## 4. An exact microscopic onset and its size law

Let $`P=P_{\beta_b}`$. At the bath the conditional drifts are

```math
 f_N(m,y)=\sum_{s=\pm1}\frac{1+sm}{2}\tanh[J(y)(m-s/N)]-m,
 \qquad g(m,y)=r(P(m)-y).
```

Uniformly, $f_N=f+O(|m|/N)$ with $f=\tanh(J(y)m)-m$. Indeed the smooth extensions in $m$ are odd and their derivatives differ by $O(1/N)$ on the compact domain. Thus

```math
 f_N(m,y)=(y-\theta)m+O(|m|^3+|m|/N).
 \tag{1}
```

So $\theta$ is the loss of linear stability of the zero solution at fixed current $y$. It is also the zero of the constrained dimensionless free-energy curvature $1-J(y)$ in $m$ at zero, since fixing the label count leaves the spin binomial times $\exp(NJ(y)m^2/2)$.

**Finite rule.** For $N\ge16$ let $`m_*=\ell/N`$ with $\ell=1$ for odd $N$ and $2$ for even $N$. Use the first time

```math
 \tau_N=\inf\{t\ge0:f_N(m_*,y(t))\ge0\}.
```

This tests whether the conditional mean drift would amplify a minimal positive spin imbalance at the observed mark count. By symmetry the same test works for a negative imbalance. It requires no applied field. At $`m_*`$ the drift is strictly increasing in $J$, and its zero $\theta_N$ in $y$ satisfies

```math
 \theta+1/N < \theta_N < \theta+3/(2N).
 \tag{2}
```

In fact, $`f_N/m_*`$ is strictly below $J(1-1/N)-1$, and at least this expression minus $7J^3/(3N^2)$. Use $x-x^3/3\le\tanh x\le x$ for $x\ge0$ and the weighted average of $(\ell-s)^3$ at most $\ell^3+3\ell$. At $J=1+3/(2N)$ the lower bound is positive since $`N/2-3/2>(7/3)(1+3/(2N))^3`$ for $N\ge16$. Thus the detector is just $y(t)\ge\theta_N$. We also treat the simpler threshold $\theta$ in the limit law.

**Deterministic path.** The limiting equations $\dot m=f,\ \dot y=g$ from $(0,p_i)$ give

```math
 m(t)=0,\qquad \bar y_i(t)=q-d_i e^{-rt},\qquad
 t_i=\frac1r\log\frac{d_i}{a}.
 \tag{3}
```

Here $t_i$ is the first zero of $\bar y_i(t)-\theta$. The crossing velocity is $`ra>0`$. All starts satisfy $`p_i<\theta<q`$. The larger initial mark fraction in each farther preparation gives its strictly smaller positive $t_i$. The inequalities persist for small changes of energies, temperatures and positive clock rates within this two-clock family, by the transverse crossings. Exact symmetry keeps the limiting trajectory at zero even beyond the instability.

**Fluctuations.** For either threshold the uncensored first passage satisfies

```math
 \sqrt N(\tau_N-t_i)\Rightarrow \mathcal N(0,V),\qquad
 V=\frac{\theta(1-\theta)}{r^2a^2}\in(154.6625,154.6626),
 \quad
 \mathbb E\tau_N=t_i+O(N^{-1}),\qquad
 N\mathrm{Var}\tau_N\longrightarrow V .
 \tag{4}
```

In particular the probability of correct ordering tends to one. The two empirical coordinates with their integrated drifts subtracted and initial values removed are martingales $`M_m,M_y`$, by conditioning on rings in a short interval. Their jumps have sizes at most $2/N,1/N$ and rates at most $N,rN$ respectively. Their predictable variance rates are at most $4/N,r/N$.

For every fixed $T$ and integer $j\ge1$,

```math
 \mathbb E\sup_{t\le T}(|m(t)|+|y(t)-\bar y_i(t)|)^{2j}
       =O_{T,j}(N^{-j}). \tag{5}
```

For either martingale, $\exp(\pm\sqrt N M(t)-Ct)$ is a supermartingale for a common constant $C$. Indeed the exponential drift after compensation is bounded in units of the exponential by the rate times $e^z-1-z\le e^2 z^2/2$ with $|z|\le 2/\sqrt N$. Stopping at a level gives exponential tails in that level for the scaled supremum on $[0,T]$. Integrate the tails, then use the initial moment bounds, uniform Lipschitz drift and Gronwall's inequality on the integral equations. This proves (5).

Couple marks to an independent-site comparison process by sharing initial independent uniforms conditional on the initial spins, then label clocks and fresh uniforms. In the comparison use fixed probabilities $p_i$ initially and $q$ on redraw. At time $t_i$ its count is binomial $(N,\theta)$. The expected number of initial mismatches plus all discrepant redraws up to fixed $T$ is at most

```math
 (N\beta_i/8)\mathbb E m(0)^2+(rN/8)\int_0^T\mathbb E m(s)^2\,ds=O_T(1).
```

Consequently $\sqrt N(y(t_i)-\theta)$ has limit $\mathcal N(0,\theta(1-\theta))$.

Choose a fixed $`T>t_i`$. A deviation by $x$ of $\tau_N\wedge T$ from $t_i$ forces a path error of at least $c_T x-O(1/N)$ by (2) and the positive minimum slope in (3). This controls the truncated time in every scaled moment by (5). For the unbounded tail, from **any** state the actual marks dominate the comparison started all zero and refreshed with $q$. At a fixed block length $B$ with $`q(1-e^{-rB})>\theta`$ its binomial lower-tail failure is exponentially small for all sufficiently large $N$. Applying the bound successively gives uniformly bounded remaining moments of every order from any state. Since $`\Pr(\tau_N>T)=O_{T,j}(N^{-j})`$ for all $j$, truncation is harmless, including for convergence of second moments.

Write $`D_N(t)=y(t)-\bar y_i(t)`$. On $|t-t_i|\le K/\sqrt N$ the oscillation of $\sqrt N D_N$ tends to zero in probability for every fixed $K$. The drift contribution follows from (5) and the drift $-rD_N+r(P(m)-q)$, and the martingale contribution follows from the variance bound and the maximal $L^2$ inequality starting at the left endpoint. With probability tending to one the crossing is from below with overshoot at most $1/N$. Taylor expansion gives

```math
 ra\sqrt N(\tau_N-t_i)=-\sqrt N D_N(t_i)+o_p(1),
```

by first choosing $K$ large. This proves the normal law and variance claim.

For the sharper mean estimate use $`F(y)=r^{-1}\log[d_i/(q-y)]`$ through a fixed neighborhood of $[0,\theta]$, extended smoothly and boundedly to $[0,1]$. Before hitting, the label generator gives
$\mathcal L F=1+O(m^2+1/N)$ by Taylor expansion. Initially $\mathbb E F(y(0))=O(1/N)$ since the initial mean mark correction is $O(1/N)$ and its mean square deviation is $O(1/N)$. At $\tau_N\wedge T$ the expected value is $t_i+O(1/N)$ by (2), overshoot, and the negligible probabilities of initial or missed crossing. Integrating the stopped generator identity and using (5) proves the asserted mean, including removal of the cutoff.

## 5. Reading stability from spins alone

For fixed $`s<t`$ define the ensemble regression gain

```math
 R_N(s,t)=\frac{\mathbb E[m(s)m(t)]}{\mathbb E[m(s)^2]} .
```

With $`G_i(t)=at-d_i(1-e^{-rt})/r`$,

```math
 R_N(s,t)\longrightarrow e^{G_i(t)-G_i(s)}. \tag{6}
```

Indeed (1) and (5) imply that in the drift of $\sqrt N m$ the residual from replacing $f_N$ by $(\bar y_i-\theta)m$ is $O_T(N^{-1/2})$ in $L^2$. Variation of constants gives an error of that order on fixed intervals. The martingale integral after $s$ is orthogonal to $m(s)$, and $N\mathbb E m(s)^2$ is bounded below by the propagated initial variance $`e^{2G_i(s)}v_i`$ up to $o(1)$. This proves (6).

For the window $[t-h,t+h]$ the limiting log gain is
$2ha-2d_i e^{-rt}\sinh(rh)/r$. It increases through zero at
$t_i+r^{-1}\log(\sinh(rh)/(rh))$, a common known offset for windows contained in positive time. Thus the same timing difference is accessible through a passive spin measurement. In particular the limiting gains on $[1.8,3.8]$ are above $1.07$ for H and below $0.90$ for W. This is an ensemble measurement. A single noisy ratio of magnetizations would not estimate (6).

## 6. A nonasymptotic test for matched pairs

For the H and W cooling pair, set $\epsilon=0.005$ and $N\ge4096$. The following joint event has probability greater than $0.998$.

```math
 y_H(0)<\theta-\epsilon,\qquad
 y_H(2.8)>\theta+3/(2N)+\epsilon,\qquad
 \sup_{0\le t\le3} y_W(t)<\theta-\epsilon . \tag{7}
```

Thus both true onsets and the recorded order are separated even with absolute errors at most $\epsilon$ in the mark fractions. Use a common sampling grid containing $0,2.8,3$ and either threshold. The actual and recorded H times then lie in $(0,2.8]$ and both W times exceed 3, where a missed W onset through 3 can be recorded as right-censored. The proof needs only the two marginal laws.

We use the one-sided bound $\exp(-2N x^2)$ for a binomial fraction deviating by $`x>0`$. For completeness, the centered Bernoulli log moment generating function at $z$ is at most $z^2/8$, since its second derivative is a tilted Bernoulli variance. Exponential Markov and optimization give the bound.

* Conditional on the initial H spins the mark probability is at most $p_H+1/56$. This bounds failure at zero by $2\cdot10^{-8}$. At 2.8 the independent-site comparison in Sec. 4 is a **lower** process for H for all times. Its mean is $q-d_H e^{-0.7}$. Thus the second failure probability is less than $0.00064$.
* For W stop at the first $y\ge\theta-\epsilon$ or $|m|\ge u=0.18$, or at 3. Up to and including this stop on paths starting with $`|m(0)|<u`$, the marks are dominated by a process with independent-site initial and refresh probabilities

```math
 p_+=p_W+\beta_W u^2/8,\qquad q_+=q+u^2/8.
```

Use the same uniforms as before, without conditioning the comparison process on survival. Write $Y$ for its fraction. If $Y$ first hits $b=\theta-\epsilon$ by time 3, its conditional expected fraction at 3 given the stopped history is at least $b$, since $`q_+>b`$. Jensen applied to $\exp(zNY(3))$, $`z>0`$, on this event gives

```math
 \Pr(\sup_{t\le3}Y(t)\ge b)\le
 e^{-zNb}\mathbb E e^{zNY(3)}
 \le \exp[-zN(b-q_++(q_+-p_+)e^{-3r})+Nz^2/8].
```

Optimization gives less than $0.000017$. This controls a first passage over the entire interval.

It remains to bound the W spin excursion at or before this stop, including time zero. Until then $J\le1$, so $m f_N\le0$ by the upper tanh bound for $m\ge1/N$ and oddness. The total spin flip rate is at most $(N+1)/2$ because

```math
 N^{-1}\sum_i \sigma_i\tanh[J(m-\sigma_i/N)]
 \ge m\tanh(Jm)-J/N\ge-1/N.
```

For $h=1/50$, set $c=(N+1)(\cosh(2h)-1)/2$. The stopped process $e^{-ct}\cosh(hNm(t))$ (time factor also stopped) is a supermartingale. In its generator the term proportional to $\sinh(hNm)\sinh(2h)$ has coefficient $N f_N/2$ of the opposing sign, and $c$ covers the other term.

Initially, conditional on all labels, the spin law tilts iid fair signs by $e^{K S^2/(2N)}$ with $S=Nm$ and $K=\beta_W J(y)\le15/28$. The normalizer is at least one. For $Z$ standard normal write the tilt as $\mathbb E_Z e^{\sqrt{K/N} ZS}$, bound $\cosh(x)^N\le e^{Nx^2/2}$ and integrate the Gaussian. This gives
$\mathbb E\cosh(hS)\le \delta^{-1/2}e^{Nh^2/(2\delta)}$ with $\delta=13/28$. Thus the excursion probability is at most

```math
 2\delta^{-1/2}\exp[-Nhu+Nh^2/(2\delta)+3c]<0.00095 .
```

All four bounds decrease with $N$ (for the second, its positive deviation gap increases). Their sum proves (7).

### Curvature at the actual magnetization

One can also use the instantaneous curvature of the constrained dimensionless free energy at the **observed** $(m,y)$, in the spirit of [Holtzman and Raz, Methods, Eq. (15)](https://doi.org/10.1038/s42005-022-01063-2). Declare onset at its first nonpositive value, equivalently

```math
 \kappa(m,y)=J(y)-\frac{1}{1-m^2}\ \ge 0 ,
```

with $\kappa=-\infty$ at $|m|=1$. This uses the limiting constrained free energy on finite-system data. At fixed $y$ that free energy is $-h((1+m)/2)-J(y)m^2/2$ plus a constant. Here $h$ is binary entropy. For $`m>0`$, $\kappa\ge0$ implies $`J(y)>\mathrm{atanh}(m)/m`$ and hence strictly outward limiting drift. The analogous statement holds for $`m<0`$ by symmetry.

With perfect measurements and a fixed observation horizon $`T>t_i`$, the first such time capped at $T$ has the same centered normal limit and limiting scaled variance as (4). Indeed on $[0,T]$ with $|m|\le1/2$ the upward threshold shift is at most $2\sup m^2=O_p(1/N)$ by (5). The complement has probability smaller than any fixed inverse power by the same estimate. The path-error bound, moment argument and local oscillation proof of Sec. 4 therefore apply, with an additional $2\sup m^2$ error and at most $O(1/N)$ overshoot in $\kappa$ on this set. No assertion on the mean of an **uncapped** actual-curvature time is needed.

For H versus W, even with absolute readout errors $0.005$ in $y$ and $0.003$ in $m$ (clip to the physical intervals), the same separation of recorded times as in Sec. 6 for this curvature detector holds with probability above **0.993 for $N\ge16384$** under the ideal dynamics. On (7) the measured H curvature test cannot trigger at zero and the W test cannot trigger through 3. For H it suffices at $T=2.8$ that $`y>\theta+0.022`$ and $`|m|<1/8`$, since $`0.128^2/(1-0.128^2)+0.005<0.022`$. The lower binomial comparison bounds failure of the first condition by $0.003$.

To bound the second failure, use a time-dependent parameter $`h_t=h_0 e^{-\lambda t}`$ with $h_0=0.014,\ \lambda=0.26$. Globally $f_N\le m/4$ for positive lattice $m$ and the total flip rate is at most $(N+5/4)/2$ by the preceding calculations. In the drift of $\cosh(h_t Nm)$ the coefficient of $\sinh(h_t Nm)$ for $`m>0`$ is at most
$`Nm[\sinh(2h_t)/8-\lambda h_t]\le0`$, using $\sinh z\le z/(1-z^2/6)$ here. The contribution also has nonpositive sign for negative $m$. The remaining drift is bounded by the test function times $(N+5/4)(\cosh(2h_0)-1)e^{-2\lambda t}/2$ by the cosh series. Integrate this inequality and apply the initial Gaussian bound with $`\delta_H=1-\beta_H(5/4)=23/28`$. The result is

```math
 \Pr(|m_H(T)|\ge1/8)
 \le \frac{2}{\sqrt{\delta_H}}
 \exp\left[-Nh_T/8+\frac{Nh_0^2}{2\delta_H}
  +\frac{(N+5/4)(\cosh(2h_0)-1)(1-e^{-2\lambda T})}{4\lambda}\right]
 <0.0018 .
```

The exponent decreases with $N$. Adding the failure bound from (7) gives less than $0.007$.

### Tolerances for an implementation

Here is one sufficient specification, conditional on a device actually meeting it. At **exactly 4096 sites per arm**, even a perturbed pair succeeds in (7) with probability above $0.99$ if

* its joint initial spin and mark law is within $0.002$ in total variation of the ideal independent pair,
* each update clock has predictable intensity within relative $\rho=0.0005$ of its nominal rate, with no simultaneous updates or additional state changes,
* at every ring, given the past and ring identity, the binary redraw log odds are within $\eta=0.001$ of the ideal conditional log odds.

These tolerances refer to the projected binary system including rings that do not change the state. They allow history dependence. They bound test reliability under implementation error and do not guarantee that an arbitrary perturbation still has the stated equilibrium transition.

To prove this, start temporarily with the exact initial law. For a Bernoulli probability $p$ changed to $p'$ by a logit error at most $\eta$, the odds formula gives $|p'-p|\le p(1-p)\eta e^\eta$. Thus the sum of squared changes in outcome probabilities divided by the old probabilities is at most $b_0=\eta^2 e^{2\eta}/4$. For one clock of rate $\lambda$ changed to $\lambda(1+s)$ the analogous sum over its two **intensities** is at most $`\lambda[\rho^2+(1+\rho)^2 b_0]`$ by expansion.

Let $L$ be the perturbed path likelihood relative to the ideal one, recording ring identities and outcomes. On a ring of type $j$ it multiplies by $`\lambda'_j/\lambda_j`$ for that marked intensity. Between rings it accumulates log derivative $`-\sum_j(\lambda'_j-\lambda_j)`$ from the no-ring probabilities. These factors follow by multiplying conditional waiting-time densities. Hence the conditional drift of $L^2$ under the ideal law is $`L^2\sum_j(\lambda'_j-\lambda_j)^2/\lambda_j`$. The intensities and ratios are bounded, so integration (or stopping first at a finite likelihood and taking limits) yields

```math
 \mathbb E (L(3)-1)^2\le
 \exp\{30720[\rho^2+(1+\rho)^2 b_0]\}-1 < 0.016 .
```

Here $30720=3\cdot2\cdot4096(1+r)$. Cauchy–Schwarz on the ideal failure event gives perturbed failure at most $0.002+\sqrt{0.002\cdot0.016}$. Allowing the initial law error costs at most another $0.002$ by conditioning on the initial state. The sum is less than $0.01$.

## 7. What happens at a visible magnetization

This section establishes an additional, distinct ordering test. Let $`0<b<m_{\rm eq}`$ at the bath and $`\sigma_N(b)=\inf\{t:|m(t)|\ge b\}`$. Put $t_N^0=(\log N)/(2a)$. There is a common deterministic constant $s_b$ such that, for every row,

```math
 \sigma_N(b)-t_N^0
 \ \Rightarrow\ s_b-a^{-1}\log|A_i|,\qquad
 A_i\sim\mathcal N(0,S_i),
 \tag{8}
```

```math
 S_i=e^{-2d_i/r}v_i
       +2\int_0^\infty \exp[-2at-(2d_i/r)e^{-rt}]\,dt . \tag{9}
```

There is no seed field. Probability of a fixed threshold crossing by any fixed time tends to zero by (5).

### The random seed and the logarithmic time window

Suppress the start index. Define

```math
 Z_N(t)=\sqrt N m(0)+\sqrt N\int_0^t e^{-G(u)}\,dM_m(u),
 \qquad A_N=e^{-d/r} Z_N(\infty).
```

The integral converges in $L^2$ since $G(t)\ge at-d/r$ and the variance rate is bounded by $4/N$. In particular $`\sup_{t\ge0}|Z_N(t)|`$ is tight by the maximal inequality. We show $`A_N\Rightarrow A_i`$.

On every bounded interval, the predictable variance rate of $\sqrt N M_m$ is
$`2[1-N^{-1}\sum_j\sigma_j\tanh(J(y)(m-\sigma_j/N))]`$, tending to 2 in $L^1$ uniformly by (5). The weighted jumps are $O_T(N^{-1/2})$. For clarity, the characteristic function $`\phi_N(t)=\mathbb E e^{izZ_N(t)}`$ satisfies on this interval

```math
 \phi_N'(t)=-z^2e^{-2G(t)}\phi_N(t)+o(1)
```

for each fixed real $z$. Compensation cancels the first-order term in the exponential, the variance rate gives the second, and the absolute cubic remainder per unit time is $O_T(N^{-1/2})$ from the rate bound. The initial Gaussian limit and this linear equation give limiting variance $`v_i+2\int_0^t e^{-2G(u)}du`$. The remaining integral beyond $t$ has second moment bounded by $4\int_t^\infty e^{-2G(u)}du$, uniformly in $N$. Multiplication by $e^{-d/r}$ now gives (9).

To justify using the seed up to escape, let $U_N(t)=\sqrt N e^{-G(t)}m(t)$ and $`t_-=t_N^0-K`$ with $K$ large and fixed. By (1),

```math
 |U_N(t)-Z_N(t)|\le C\int_0^t |U_N(u)|
 (|D_N(u)|+m(u)^2+1/N)\,du . \tag{10}
```

The linear label equation yields

```math
 |D_N(t)|\le e^{-rt}|D_N(0)|+2\sup_{u\le t}|M_y(u)|
       +(r/8)\int_0^t e^{-r(t-u)}m(u)^2du .
```

Here the martingale convolution was integrated by parts. Through $t_-$ the integral in time of the first two bounds is $o_p(1)$ because $`\sup|M_y|=O_p(\sqrt{\log N/N})`$ there.

Restrict to $\sup|Z_N|\le B$ for a large fixed $B$. Until a possible first exit of $|U_N|$ above $2B$, for $t\le t_-$,

```math
 |m(t)|\le 2B e^{a(t-t_N^0)},\qquad
 \int_0^t m(u)^2du\le (2B^2/a)e^{-2aK}.
```

The time integral of the label convolution is at most one eighth of this last bound. Thus (10) bounds $`|U_N-Z_N|`$ by $`C_B e^{-2aK}+o_p(1)`$ through the candidate exit, including the exit jump because the difference in (10) is continuous. For sufficiently large $K$ this prevents exit except on an event of vanishing probability on the restriction. Using also $`Z_N(t_-)-Z_N(\infty)=o_p(1)`$ gives

```math
 m(t_-)=e^{-aK} A_N+O_B(e^{-3aK})+o_p(1),\qquad
 y(t_-)=q+O_B(e^{-2aK})+o_p(1).
 \tag{11}
```

In these estimates $N$ tends to infinity first. The earlier magnetization stays below $b$ in absolute value for $`2B e^{-aK}<b`$.

### The deterministic orbit and passage

For the limiting ODE at the bath there is a positive orbit $(x(s),z(s))$ normalized by

```math
 x(s)=e^{as}+O(e^{3as}),\qquad z(s)=q+O(e^{2as})\quad(s\to-\infty).
 \tag{12}
```

To see existence, start at $(e^{-aL},q)$ at time $-L$ for large $L$. The rectangle $[0,1]^2$ is invariant. Through a sufficiently negative fixed time $s_0$, assuming $x\le2e^{as}$ gives $0\le z-q\le C e^{2as}$ by the label equation. Since $`x>0`$, integrating
$|(\log x)'-a|\le |z-q|+Cx^2$ gives $|\log x-as|\le C'e^{2as}$. Choose $s_0$ so this prevents a first failure of the assumed bound. The estimates imply (12) uniformly on those segments. Bounded derivatives give a subsequential limit on compact intervals by equicontinuity and diagonal extraction, and the integral equations pass to the limit.

At $(0,q)$ the Jacobian is diagonal with entries $a,-r$. Since $`r<2a`$, on a sufficiently small convex neighborhood a Lipschitz constant $`L_0<2a`$ exists in Euclidean norm. Two normalized solutions differ by $O(e^{-2aK})$ at $-K$, hence by $`O(e^{-2aK}e^{L_0(K+s_0)})`$ at a common sufficiently negative $s_0$. This tends to zero, proving uniqueness. Both coordinates increase strictly along the orbit. For the approximating starts the two initial derivatives are positive for large $L$, and the velocity solves the variational equation with nonnegative off-diagonal entries for $x\ge0$. An integrating factor for each diagonal preserves positivity. In the limit the derivatives are nonnegative, and $`x'>0`$ near $-\infty$ by (12) and the drift. Positivity then propagates to both components since $`P'(x)>0`$ for $`x>0`$. The monotone bounded orbit ends at a fixed point, necessarily $`(m_{\rm eq},P(m_{\rm eq}))`$ by Sec. 3. Define $s_b$ by $x(s_b)=b$. The crossing is unique and transverse.

For $A\ne0$ shift this orbit by $a^{-1}\log|A|$ in its argument and reflect the magnetization for $`A<0`$. The shifted orbit has leading term $Ae^{as}$. Restrict further to $`|A_N|\ge c>0`$. The upper bound on $Z_N$ also bounds $|A_N|$. The shifts therefore range in a compact set, and all these orbits stay in the small neighborhood through a common negative $s_0$ chosen with $`|x|<b/2`$ there and earlier. Equation (11) differs from the shifted orbit for $A_N$ at $-K$ by $`O_{B,c}(e^{-2aK})+o_p(1)`$.

On each fixed shifted interval $[-K,S]$ the chain tracks the ODE from its own starting state up to $o_p(1)$ by the martingale bounds and Gronwall, as in (5). For the two deterministic paths, up to $s_0$ the initial discrepancy grows by at most $`e^{L_0(K+s_0)}`$. This comparison holds to first exit from the neighborhood and prevents exit for large $K$ with high probability, choosing the reference paths inside a smaller neighborhood. From $s_0$ to $S$ a fixed Lipschitz bound suffices. Choose $S$ beyond all the shifted crossings. Uniform transversality on this compact family and the earlier smallness bound show that
$`\sigma_N(b)-t_N^0-s_b+a^{-1}\log|A_N|\to0`$ in probability, by taking $N$ large for each $K$, then increasing $K$. For definiteness set the logarithm term to zero on the exceptional event $A_N=0$, whose probability tends to zero. The excluded probabilities can be made arbitrarily small by increasing $B$ and decreasing $c$, since the limiting Gaussian has no atom at zero. This proves (8).

### Observable consequences

The variances in (9) satisfy the certified bounds

|Start|$S_i$|
|---|---|
|H|$(3.5376,3.5377)$|
|W|$(2.0820,2.0821)$|
|C|$(3.6703,3.6704)$|
|Heating farther|$(4.9210,4.9211)$|
|Heating nearer|$(2.3718,2.3719)$|

Since the limiting distribution function in (8) is continuous and strictly increasing, each fixed quantile of order in $(0,1)$ converges after centering. The quantile difference for starts $i$ minus $j$ tends to $`\log(S_j/S_i)/(2a)`$. Thus W trails H by between $1.903$ and $1.904$ and the nearer heating start trails the farther by between $2.61$ and $2.64$ in this limit, for **every** fixed $b$ in the stated range. But C leads H by between $0.132$ and $0.133$ even though H loses stability first. The different initial spin susceptibilities in (9) matter. The fixed-threshold law retains random scatter. For independent runs the limiting probability that $i$ beats $j$ at this threshold is $`(2/\pi)\arctan\sqrt{S_i/S_j}`$, by the uniform polar angle of two independent standardized normals.

## 8. Matched experiment proposed for the cooling pair

There is no laboratory dataset in this result. The primary review [Sec. 3.2](https://arxiv.org/abs/2502.01758v3) reports the experimental gap as of its writing. I have not identified a matched measurement of the instability times in the sources examined. Absence of such data here is not a proof of impossibility.

A physical stochastic emulator could target the binary spin and mark chain. [Aadit et al.](https://arxiv.org/abs/2606.25313) describe programmable p-bit Gibbs-sampling hardware. That is context for an implementation only. The global couplings, asynchronous dynamics, precision and thermodynamic interpretation required here must be independently validated. Each update needs only $m,y$ and the selected bit. Its new positive-spin log odds are $2\beta J(y)(m-\sigma_i/N)$, or for a mark the log odds are $`\log[(1+w^2)/(2w)]+\beta m^2/2`$. Counts must reflect all earlier updates. These formulas exactly implement the projection of the fixed Hamiltonian, including the entropy of the hidden slots. An emulator using programmed effective temperature would test the kinetic model. A material experiment would additionally require physical thermal equilibration and a verified common bath.

A matched protocol would proceed as follows.

1. Characterize the equilibrium transition independently by a temperature scan over sizes, measuring the magnetization distribution, susceptibility and mark fraction. Check the continuous splitting and critical point against Sec. 3. Verify both sides of the minimal-imbalance drift test by independent conditional repeats near the predicted mark count. Check clock statistics, bath step response, preparation and readout errors separately. Do not infer drift calibration from the timing comparison.
2. Use equal sizes and couplings, zero field, identical bath coupling, fixed clock ratio, common time origin and acquisition grid. Randomize H and W over the two instruments and swap assignments across pairs. Re-equilibrate independently before each pair and check stationarity and the joint count law. For a reference distribution the spin binomial times the exact label factor in Sec. 3 gives the initial up count, followed by the conditional binomial mark count and independent uniform arrangements given both counts.
3. Switch from $7$ and $7/3$ to $1$ with matched bath histories. Log the full time series and the measured bath histories. Predefine the first grid crossing from Sec. 4 and run through at least 3. Score a success if both start below threshold, H is recorded across by 2.8 and W has no recorded crossing through 3. Count ties, ambiguous starts and incomplete measurements as failures. Report all pairs, both onset distributions with censoring and uncertainties, and the spin-only regression (6) on extended records. A grid refines the continuous first passage only when sufficiently fast relative to the dynamics. The specific event (7) protects the proposed score without a fine-grid assumption.
4. For instance, in 20 independent pairs at $N=4096$, 16 or more successes have one-sided null probability at most $`6196/2^{20}<0.006`$ whenever each null success probability is at most $1/2$. This includes exchangeable timings since exchanging the labels gives a disjoint success event. Randomization alone does not establish exchangeability for different initial temperatures. Repeat at several sizes for (4), accounting for resolution and missed recrossings. Equal-temperature pairs with randomized labels test instrumental bias. A fixed $J$ independent of labels removes the delayed stability change altogether and provides a mechanism control.

The calibrated physical trials and their data analysis remain to be done. A simulation, the probability guarantee in Sec. 6, or a late magnetization ranking alone cannot establish that observation.

## 9. Numerical certificate

Run the accompanying verifier with `python3 -I -B -S verify_all.py`. It uses integer and rational arithmetic to check the Boltzmann weights and phase margins, sample projected detailed-balance ratios symbolically in their exponential powers, the secant bound, onset and gain inequalities, concentration and calibration budgets, and visible-threshold comparisons. For the last calculation it bounds the integral in (9) by integrating the odd and even Taylor bounds for $e^{-x e^{-rt}}$ with $x=2d_i/r$. The resulting terms are $`2(-x)^j/[j!(2a+jr)]`$. For logarithms it reduces by powers of two and bounds the atanh series geometrically. Swapped preparations, equal preparations and an already unstable start must fail the strict positive-time test. The verifier checks numerical certificates for the foregoing analytic proof. It does not formally verify the probabilistic arguments or use experimental observations.
