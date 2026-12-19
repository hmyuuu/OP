# PC-1357 · A first-order heating quench in which the colder sample converts first

## Answer and scope

**Yes for a microscopic model.** In a square-lattice system with a fixed Hamiltonian, a warmer equilibrium preparation populates an internal state that inhibits conversion. The colder preparation leaves more sites ready to convert. Both samples then follow the same reversible, local heat-bath dynamics. The order parameter has a discontinuity and the transition has strictly positive latent heat.

For the explicit parameters below, let $\tau_i$ be the first time at least half the sites are in their high-temperature state. Index 1 denotes the colder preparation. On every $L\times L$ torus with $L\ge32$,

```math
\Pr(\tau_1\le13,\ \tau_2>34)>0.9995,\qquad
\mathbb E\tau_1<5,\qquad \mathbb E\tau_2>41.3.
```

With probability above 0.99 the colder sample wins **simultaneously for every threshold from 25% to 75%**. As $L\to\infty$, the half-conversion times converge in probability and in mean to constants in $(2.27,2.29)$ and $(44.74,44.92)$, respectively. The limiting ratio of warm to cold times exceeds 19.53. A second construction gives unbounded speedup across a family with shrinking temperature jumps.

I tested the main example in a numerical heating experiment with 128 pairs. A **physical experiment remains open here**. The construction models a cooperative spin crossover with an extra internal coordinate. It makes no claim about a particular compound, melting of ice, the ordinary $q$-state Potts model, or the time to equilibrium in a distributional metric.

## 1. Model and protocol

Put $N=L^2$, use periodic nearest-neighbor edges counted once, and set $k_B=1$, $\beta=1/T$, $z=e^\beta$. At each site take two labels in $`\{0,\ldots,G\}`$ and $`\{0,\ldots,B\}`$. Write $X,Y$ for their respective indicators of being nonzero. A high-state site has $X=1$. An occupied internal state $Y=1$ inhibits $X=1$ through the positive energy $U$. The energy is

```math
H=\sum_i(D X_i+E Y_i+U X_iY_i)+\sum_{\langle i,j\rangle}|X_i-X_j|.
```

The table lists the fixed parameters, two initial temperatures and common bath temperature in the variable $z$.

| $D$ | $E$ | $U$ | $G$ | $B$ | $z_1$ | $z_2$ | $z_b$ |
|---|---|---|---|---|---|---|---|
| 5 | 1 | 64 | 294912 | 64 | 4096 | 32 | $3/2$ |

The labels encode degeneracies. We call $Y$ the gate and $Y=1$ the blocked state. All energies are finite. Start each sample with the **full** Gibbs law proportional to $e^{-\beta_i H}$, including any initial high-state sites. At time zero set the bath to $z_b$, holding all other parameters fixed. Give each label its own independent rate-one Poisson clock. At a ring draw that label from its conditional Gibbs law given everything else. For odds $u$, write $P(u)=u/(1+u)$. With $k$ high neighbors the probabilities of a nonzero label are

```math
p_k(y;z)=P(G z^{-D-4+2k-Uy}),\qquad
q(x;z)=P(B z^{-E-Ux}).
\tag{1}
```

Nonzero labels are uniform within their class. The exponents follow by subtracting local energies. Refreshing one conditional distribution satisfies detailed balance since, with the other labels fixed, the equilibrium transition weight is proportional to the product of the old and new conditional probabilities. Their sum as generators is reversible. All label values have positive conditional probability, so the finite chain is irreducible. Time is in units of one mean waiting time per coordinate. Neither the rates nor the bath remember the preparation.

The predetermined readout is $`F_N(t)=N^{-1}\sum_i X_i(t)`$ and $`\tau_i(a)=\inf\{t\ge0:F_N(t)\ge a\}`$ in arm $i$, with primary $a=1/2$. Reversals are allowed. At low-phase sites, $q(0;z_1)=1/65$ and $q(0;z_2)=2/3$. At the bath, a blocked low site clears its internal state on a $Y$ update with probability $3/131$. On an $X$ update an unblocked site converts with probability above 0.9998 even with no high neighbors. At a blocked site this probability is below $0.000002$ even with four high neighbors. This competition explains the delay.

## 2. Equilibrium proof of a first-order transition

Summing out internal labels gives the $X$ weight

```math
w_0^N R^{\sum_i X_i} z^{-|\partial X|},\qquad
w_0=1+Bz^{-E},\quad w_1=Gz^{-D}(1+Bz^{-E-U}),\quad R=w_1/w_0 ,
\tag{2}
```

where $|\partial X|$ counts disagreeing edges. Conditional on $X$, the $Y_i$ are independent with probabilities (1). This is a ferromagnetic Ising weight in a temperature-dependent field, in the spirit of [spin-crossover models with degeneracies](https://arxiv.org/abs/cond-mat/0507362). Here the original microscopic Hamiltonian is temperature independent. The derivative of $\log R$ with respect to $\beta$ is

```math
-D-(E+U)q(1;z)+E q(0;z)<-(D-E).
```

Since $`R(8)>1>R(9)`$, there is just one zero-field point $`8<z_*<9`$. In particular $`T_1<T_2<T_*<T_b`$.

### Coexistence and heat of conversion

For a square box fix the exterior $X$ to all ones or all zeros, including crossing edges in the energy. At $R=1$ these projected laws are related by complementation. In the ones box a zero at a specified site forces an enclosing simple polygon on the dual lattice, each of whose edges crosses a disagreeing bond. Indeed the dual edge set has even degrees, decomposes into simple cycles, and a horizontal ray from the site to the exterior crosses an odd number of these edges. For each such polygon of length $n$, complementing all spins inside is injective and eliminates its $n$ disagreements, changing no others. Its probability is at most $`z_*^{-n}`$.

A positive horizontal ray runs between dual vertices. There are at most $n/2$ possible positions of a crossing edge since the polygon width is at most $n/2$ and it extends left of the site. Start there in the upward direction, with at most three choices per subsequent edge. Thus the probability of the minority spin at any site is bounded by

```math
\delta=\frac16\sum_{n\ge4}n(3/8)^n
=\frac{(3/8)^4(4-9/8)}{6(1-3/8)^2}=\frac{621}{25600}<\frac1{40}.
\tag{3}
```

This is the [Peierls argument](https://doi.org/10.1103/PhysRev.136.A437). The two boundary laws give distinct infinite-volume Gibbs states by taking subsequences of all finite marginals. The local conditional identities pass to the limit.

Write $\psi(\beta)=\lim N^{-1}\log Z_N$. The limit exists also with an extra real field $h\sum X_i$ in the exponent. Indeed, tile a large side- $L$ box by side- $l$ squares, leaving at most $2lL$ sites. Removing intertile edges costs $O(1/l+l/L)$ in log partition function per site, since each edge contribution to the log weight is bounded. The leftover sites contribute $O(l/L)$ for fixed parameters. Taking $L$ large and then $l$ large makes the limsup and liminf agree. Fixed or periodic boundaries cost $O(1/L)$.

At coexistence the mean edge energies are identical in the two boxes. The conditional mean onsite energy difference between $X=1$ and $X=0$ is $`D+(E+U)q(1;z_*)-E q(0;z_*)>D-E`$. Hence the ones box has mean energy per site higher by at least $`(1-2\delta)(D-E)>3.8`$. The finite-volume log partition functions per site are convex in $\beta$ with derivatives equal to minus the mean energy density. Taking a common subsequence of the bounded derivatives at coexistence, both limiting slopes support $\psi$ there by the convex tangent inequality. Thus $`\psi'_+ -\psi'_->3.8`$, a positive latent heat per site on heating. The same argument in $h$ gives a density jump of at least $1-2\delta$ across zero field.

### The two sides of the thermal transition

For completeness, here is a short zero-free argument excluding hidden transitions between the two preparations. Write $v=1/z$ and $r=R e^h$. For real $`0<v<1`$, the edge polynomial $1+v(s+t)+st$ is nonzero for $`|s|,|t|<1`$, since
$`|1+vs|^2-|v+s|^2=(1-v^2)(1-|s|^2)>0`$.
For a given $`0<r<1`$ choose $`r^{1/4}<d<1`$. Nonvanishing on the closed bidisk of radius $d$ persists for nearby complex $v$ by compactness.

Multiply the edge polynomials with a distinct variable at each edge end. At each vertex contract pairs of its variables by replacing $A+Bs+Ct+Dst$ with $A+Du$. If the former is nonzero on closed disks of radii $`d_1,d_2`$, the latter is nonzero for $`|u|\le d_1d_2`$. For fixed remaining variables set $`s=d_1w,t=d_2w`$. When $D\ne0$, both roots in $w$ have modulus greater than one, so $`|A|>|D|d_1d_2`$. The case $D=0$ is immediate. This is the disk case of [Asano–Ruelle contraction](https://doi.org/10.1103/PhysRevLett.26.303).

The contraction keeps precisely the choices where all ends at a vertex agree. Putting the surviving variables equal to $r$ gives the projected torus partition polynomial with constant term one and no roots for $|r|\le d^4$. Its log per site is locally uniformly bounded and analytic near the real parameters, by expanding each root factor $\log(1-r/r_j)$ from zero and using at most $N$ roots. For $`r>1`$ complement spins and extract $r^N$. The prefactors are locally analytic after taking logs. These bounds imply analyticity of the limiting pressure separately along the real thermal and field lines off $r=1$. Indeed Cauchy bounds on a slightly smaller disk give subsequential convergence by diagonal extraction of Taylor coefficients, and convergence on the real interval fixes every subsequential limit.

The projected conditional odds $r z^{2k-4}$ increase with $k$ and $r$. Updating with a common uniform variable therefore orders finite boxes by their boundary spins and by field at fixed $z$. Iteration converges to the finite Gibbs laws by positivity. Nested boxes with ones boundary decrease in stochastic order on any fixed interior set, by conditioning on the nearer exterior, and zeros boxes increase. The limiting extremal laws are translation invariant by box inclusion. Their one-site density difference is bounded above by the average difference in any finite box, by the same inclusions. Off $r=1$ that average tends to zero since both boundary pressures converge to a differentiable function of $h$ and the derivatives are squeezed by secants. An ordered coupling then agrees sitewise, proving uniqueness. In particular all initial samples are in one low branch. For $`R<1`$ the zeros box is bounded above in density by its zero-field version at the same $z$, and for $`R>1`$ the ones box is bounded below by its zero-field version. The density also has one-sided limits because the thermal conditional odds decrease with $\beta$ for each $k$ when $D-E\ge4$, as shown in Section 5. The contour bound with $3/z$ in place of $3/8$ works in a neighborhood of $`z_*`$. This gives the same separation of the one-sided thermal densities in the limit, with low density at most $\delta$ and high density at least $1-\delta$. At the bath the projected conditional high probability is at least $`P(R(z_b)z_b^{-4})>0.99`$. Thus the chosen fraction measures the changing phase.

## 3. Finite-size first-passage bounds

### Initial high sites

Let $S=\sum X_i(0)$. For either preparation, tilt the Gibbs weight by $e^{\lambda S}$ for $0\le\lambda\le1/2$. The new activity $r$ is at most $`a_0=2R(32)<0.006`$. A specified connected component of $s$ high sites containing the origin has probability at most $r^s z^{-|\partial C|}$ by deleting it. Each proper nonempty set has at least four cut edges on the torus. A partial row and partial column give two each, and if either kind is absent, all lines in the other direction are partial. There are at most $16^{s-1}$ connected sets of size $s$ containing the origin by encoding a traversal of a spanning tree in $2(s-1)$ steps. Counting the full torus separately gives for $L\ge3$

```math
\mathbb E_\lambda S/N\le
\frac{a_0}{32^4(1-16a_0)}+a_0^9<\eta=7\cdot10^{-9}.
```

Integrating the log moment derivative yields $\mathbb E e^{\lambda S}\le e^{N\eta\lambda}$. This step retains rare equilibrium configurations, including those already over threshold.

### Independent comparisons on the entire path

Order a site by increasing $X$ and **decreasing** $Y$. Equation (1) preserves this order under shared uniforms and ordered neighbor counts. Compare each site to two independent-site systems at the same bath. Both start at $X=0$ with $Y$ Bernoulli of parameter $q(0;z_i)$. Generate the real initial $X$ first. Draw one independent uniform per site and use it for all three initial gates at that site, with each gate set to one below its own conditional probability. Likewise share clocks and update uniforms at a site across the three systems. The comparison initial states and clock randomness are independent of the initial $X$ field.

* In the lower system fix $k=0$ forever. Its site starts below the true site even when the latter starts high, since $`q(1;z_i)<q(0;z_i)`$. Write $\ell_i(t)$ for its high probability at $t$, and $b_i(t)$ for its gate probability.
* In the upper system fix $k=4$ and stop a site on its first high visit. Write $u_i(t)$ for the probability of such a visit by $t$. At a site initially low, a real high visit requires an upper visit no later. This follows from the order up to the first upper visit. Count every initially high site separately.

Consequently the real high count at $t$ dominates a binomial with parameter $\ell_i(t)$, while the maximum count up to $t$ is at most $S$ plus an independent binomial with parameter $u_i(t)$. This use of an **ever-visited** event on the upper side avoids assuming irreversible conversion.

For $`[x]_+=\max(x,0)`$ define

```math
A_N(l,a)=\exp(-2N[l-a]_+^2),\qquad
C_N(u,a)=\exp\{-2N\min(1/8,[a-u-\eta]_+)^2\}.
```

Then

```math
\Pr(\tau_i(a)>t)\le A_N(\ell_i(t),a),\qquad
\Pr(\tau_i(a)\le t)\le C_N(u_i(t),a).
\tag{4}
```

Indeed the centered log moment generating function of a Bernoulli variable is at most $\lambda^2/8$ since its second derivative is a tilted Bernoulli variance at most $1/4$. Apply the exponential Markov inequality to the two sums. For the upper count use the initial moment bound and choose $`\lambda=4\min(1/8,[a-u-\eta]_+)`$.

### Numerical certificate with rational enclosures

Use the four states $00,01,10,11$ of $(X,Y)$. Form a row kernel $K$ by choosing one coordinate with probability $1/2$ and using (1), making high rows absorbing only for the upper comparison. The time step of length $0.01$ has matrix

```math
M=e^{-1/50}\sum_{j\ge0}\frac{K^j}{50^j j!}.
```

This follows by conditioning on the Poisson number of attempts. Keep terms through $j=11$ and multiply by the degree-11 Taylor lower bound for $e^{-1/50}$ (alternating series). Round every entry down to a multiple of $10^{-19}$. Round the initial distribution and each subsequent row-vector product down on the same grid. All components remain lower bounds by positivity. Complementary sums give upper bounds. Each stored matrix row loses at most five grid units, checked directly, so after $j$ steps the deficit is at most $2+9j$ units. For $e^{-x}$ in (4) the verifier lowers $x$ to at most 40, rounds down the nonnegative exponential series through degree 80 for $e^x$, then reciprocates upward. All comparisons precede display rounding.

Here are the finite calculations, using $N=1024$ on the right of (4), valid also for larger $N$.

* $`A_N(\ell_1(13),1/2)+C_N(u_2(34),1/2)<0.000483`$. The union bound applies even if the two samples use dependent randomness with the stipulated marginal laws.
* For the following consecutive intervals $[a,b]$, require the cold fraction at time $t$ to reach $b$ and the warm fraction never to have reached $a$ by $t$. The sum over rows of $`A_N(\ell_1(t),b)+C_N(u_2(t),a)`$ is below $0.009572$.

| $a$ | $b$ | $t$ |
|---|---|---|
| .250 | .407 | 2 |
| .407 | .514 | 18 |
| .514 | .592 | 35 |
| .592 | .645 | 49 |
| .645 | .681 | 60 |
| .681 | .704 | 68 |
| .704 | .722 | 74 |
| .722 | .736 | 79 |
| .736 | .746 | 83 |
| .746 | .750 | 86 |

For a uniform restart bound, the lower process started at the least site $(0,1)$ has high probability above $0.68$ at time 100. Hence from any state the probability of missing half conversion for another 100 units is bounded by $`Q=A_N(\ell_{\rm least}(100),1/2)<10^{-15}`$. Iterating gives a geometric tail. With threshold $1/2$ implicit, monotonicity of the actual survival function gives

```math
\begin{aligned}
\mathbb E\tau_1
&\le 0.1\sum_{j=0}^{299} A_N(\ell_1(j/10),1/2)
+\frac{100 A_N(\ell_1(30),1/2)}{1-Q}<5,\\
\mathbb E\tau_2
&\ge 0.1\sum_{j=1}^{450} [1-C_N(u_2(j/10),1/2)]>41.3 .
\end{aligned}
```

The strict margins also permit small perturbations of the energies and temperatures by continuity of the bounds, keeping the degeneracies fixed.

## 4. Limiting passage times for the fixed model

We give the convergence argument because a large separation of means alone could reflect atypical trajectories.

For either preparation the finite-volume density process converges in probability uniformly on bounded time intervals to a deterministic continuous function $x(t)$, the infinite-volume one-site expectation. To see this, first consider a fixed initial window. Conditional on the outside of a surrounding box the law of $X$ lies between the two fixed-boundary laws from Section 2. Their restriction to the window agrees in the limit, uniformly in exterior conditions, by an ordered coupling and the sum of the one-site differences. This also holds after generating $Y$ locally. Two distant fixed windows therefore decorrelate uniformly on large tori, by conditioning outside a box around the first.

For a time horizon $T$, dependence at a site on data a distance $r$ away requires a time-ordered chain of at least $r$ neighboring updates. A union bound for chains of length $r$ is $(10T)^r/r!$, using at most five possible next sites including the current one, rate two per site and the time simplex volume. The same bound holds for repeated sites by counting distinct ordered Poisson marks. Thus finite windows suffice with vanishing error as their radius increases. This constructs the limiting local evolution, gives convergence of expectations and preserves decorrelation at large distances. The variance of a spatial average tends to zero by separating close pairs from distant pairs. On a fixed time mesh this proves convergence in probability. Between mesh points the change is bounded by the number of $X$ attempts divided by $N$, converging on each interval to its length by the Poisson variance formula. The expectation is 1-Lipschitz. Refining the mesh proves the assertion.

For the crossing check suppress $i$ and introduce constants

```math
p=p_0(0;z_b),\quad d=p-p_0(1;z_b),\quad
q_0=q(0;z_b),\quad f=q_0-q(1;z_b).
```

The lower-chain expectations obey
$\ell'=p-db-\ell,\ b'=q_0-f\ell-b$
by the two refresh rates. The limiting real expectation obeys
$`x'=\mathbb E p_k(Y;z_b)-x\ge p-db-x`$
because its gate probability is at most $b$. These equations follow by averaging the change at a clock ring, with continuous local expectations by bounded rates. In particular $\ell(t)\le x(t)\le u(t)+\eta$.

| Arm | $a$ | $`b_*`$ | upper bound on $u(a)+\eta$ | lower bound on $`\ell(b_*)`$ |
|---|---|---|---|---|
| Cold | 2.27 | 2.29 | 0.499928 | 0.500145 |
| Warm | 44.74 | 44.92 | 0.499914 | 0.500067 |

Set $`M=u(b_*)+\eta`$. On $`[0,b_*]`$ we have $\ell\le M$ by monotonicity of the ever-visit probability. Direct substitution with the enclosures gives

```math
p-dq_0-(1-df)M>0,\qquad
p-d\max\{b(a),q_0-f\ell(a)\}-M>0.0038 .
```

Since $\ell''+2\ell'=p-dq_0-(1-df)\ell$ and $`\ell'(0)>0`$, $\ell$ increases on this time range. Integrating the gate equation bounds $b(t)$ by the displayed maximum on $`[a,b_*]`$. Thus $`x'>0.0038`$ there. Before $a$ the ever-visit bound excludes any crossing of $1/2$ by $x$, and at $`b_*`$ the lower bound forces a crossing already. Uniform convergence on compact intervals and the strict crossing imply convergence of the first-passage times in probability. The uniform geometric tail proves convergence of means. In particular the limiting time ratio exceeds $`44.74/2.29>19.53`$.

## 5. A kinetic control and a limitation on distributional order

Keep the same equilibrium laws and instead refresh the **whole pair of labels** at a site in one conditional Gibbs draw. The $X$ dynamics then closes with odds $R(z)z^{2k-4}$. These increase with $k$ and strictly decrease with $\beta$ at every $k$, since
$`\partial_\beta\log R+2k-4<-(D-E)+4=0`$ for the fixed model. Coupling finite-volume Gibbs samplers at the two preparations orders the initial $X$ fields with cold below warm. Shared bath updates preserve that order. Under this control the warmer sample has stochastically earlier passage for every increasing fraction threshold. Thus changing the update rule alone can remove the effect.

This also explains why we do not assert first-order stochastic dominance of the cold time under the original dynamics. Even there, in finite volume the warm sample has strictly more mass at time zero for every threshold in $(0,1]$. For strictness in the stationary ordered preparation coupling, a prescribed sweep can set every warm site high and every cold site low with positive probability, using the strictly separated conditional probabilities at each step. The ordering in this work concerns typical races, quantiles and means. It tolerates the exponentially unlikely equilibrium tail at zero.

## 6. Shrinking temperature jumps and unbounded ratios

The large temperature jump in the explicit example can be reduced across a family of Hamiltonians. **Both samples in each comparison always have the same parameters.** Onsite energies and degeneracies grow across the family, so this result does not claim arbitrarily large ratios in one fixed material.

For integers $m\to\infty$ let

```math
E=U=m^2,\quad D=2m^2,\quad B=2^m 8^{m^2},\quad G=(1+2^m)8^{2m^2},
\qquad
(z_1,z_2,z_b)=8(2^{4/m},2^{1/(2m)},2^{-1/m}).
```

Keep the interaction and the two rate-one updates unchanged. Equation (2) gives $`R(8)>1`$, $R(z_2)=O(2^{-m/2})$ and $R(z_1)=O(2^{-7m})$. For all sufficiently large $m$, Section 2 places the first-order point strictly between $8$ and $z_2$, with latent heat at least $(1-2\delta)m^2$. All three temperatures approach $1/\log 8$.

Use the iterated regime of large lattice first, then large $m$. More precisely, in the next formulas an error $o(1)$ in probability means that for each $`\epsilon>0`$ the $\limsup_{L\to\infty}$ probability of absolute error above $\epsilon$ tends to zero as $m\to\infty$. Set $\kappa=4^{-m}$. We obtain

```math
\begin{aligned}
\tau_1&=m\log 2-\tfrac12\log m+\tfrac12\log(2/\log 2)+o(1),\\
\kappa\tau_2&=2\log 2+o(1).
\end{aligned}
\tag{5}
```

These estimates also hold for expectations in this iterated sense. Hence the ratio of mean times is asymptotic to $2\cdot4^m/m$.

**Comparison with a three-state process.** At low $X$, the gate odds in the three environments are $2^{-3m},2^{m/2},2^{2m}$ respectively. In both frozen-neighbor comparisons approximate the bath probabilities by $p_k(0)=1$, $p_k(1)=0$, $q(1)=0$, keeping $q(0)=1/(1+\kappa)$. The sum of worst errors per unit time is at most

```math
\epsilon_m=8^4 2^{-3m}+[8^4(1+2^m)+1]\,2^{3m}8^{-m^2}.
```

Indeed $Gz_b^{-D}=(1+2^m)2^{2m}$, the neighbor factor lies between $8^{-4}$ and $8^4$, and $z_b^{-U}=2^m8^{-m^2}$. Shared uniform updates bound the probability of a discrepancy by $t\epsilon_m$ by time $t$, for endpoint and stopped chains alike.

In the ideal process $A=(0,0)$ converts to the absorbing high state at rate one or enters $C=(0,1)$ at rate $1-v$, with $v=\kappa/(1+\kappa)$. State $C$ returns to $A$ at rate $v$. If $S(t)$ is the survival probability then $S'=-\Pr(A)$ and $S''+2S'+vS=0$. For $\lambda=1-\sqrt{1-v}$, $\mu=1+\sqrt{1-v}$ the two initial conditions give

```math
S_A(t)=\tfrac12(e^{-\lambda t}+e^{-\mu t}),\qquad
S_C(t)=\frac{\mu e^{-\lambda t}-\lambda e^{-\mu t}}{\mu-\lambda}.
```

Thus both $`\ell_1,u_1`$ differ from $1-S_A$ by at most $2^{-3m}+t\epsilon_m$, and both $`\ell_2,u_2`$ differ from $1-S_C$ by at most $2^{-m/2}+t\epsilon_m$. For initial high sites use (4) with the corresponding
$`\eta_i=2R(z_i)/[z_i^4(1-32R(z_i))]+(2R(z_i))^9`$
once $`32R(z_i)<1`$.

Let $t_0$ be the cold expression in (5) without its error. Since $\lambda=\kappa/2+O(\kappa^2)$ and $\mu=2-\lambda$, for each fixed real $s$

```math
S_A(t_0+s)-\tfrac12
=\frac{\kappa m\log 2}{4}(e^{-2s}-1)+o(m\kappa).
```

All cold comparison and initial errors are $o(m\kappa)$ on this scale. For fixed $`c>0`$, $S_C(c/\kappa)\to e^{-c/2}$ and the warm errors vanish. Apply (4) on either side of each proposed passage time. At fixed sufficiently large $m$ the margins are strictly positive for any prescribed nonzero tolerance and the failure probabilities vanish exponentially in $N$. This proves (5).

The same comparison explains the dependence on threshold. For fixed $`0<a<1`$ the warm limit is $\kappa\tau_2(a)\to -2\log(1-a)$. For $`0<a<1/2`$ the cold limit is $\tau_1(a)\to -\tfrac12\log(1-2a)$, since $1-S_A(t)\to(1-e^{-2t})/2$ at fixed $t$. For $`1/2<a<1`$ it is $\kappa\tau_1(a)\to -2\log(2(1-a))$, since $S_A(c/\kappa)\to e^{-c/2}/2$ for $`c>0`$. Each convergence is in probability in the same iterated regime, by bracketing with (4) at times on both sides of the stated value. Thus even a fixed threshold strictly below half yields an unbounded typical speedup.

For the half-conversion means, restart from $(0,1)$ at every site. At time $4/\kappa$ the lower-chain success probability tends to $`1-e^{-2}>1/2`$ by the same comparison. For fixed sufficiently large $m$ the probability to miss the threshold in such a block from any state is at most $e^{-c_m N}$ for some $`c_m>0`$. Beyond either upper time bracket the integral of the survival tail is bounded by the probability of missing that bracket times $(4/\kappa)/(1-e^{-c_mN})$. Taking the lattice limit first proves the expectation version.

**Finite check.** For $m=20$, $N\ge10^{27}$, the colder sample hits by 20 and the warmer one waits beyond $2^{39}$ with joint probability above $1-10^{-14}$. This very large size is a sufficient bound only. To check it, the ideal chance from $A$ of converting before the first blockage and by time $m$ is $(1-e^{-(1+q(0))m})/(1+q(0))$. Multiply by $1-2^{-3m}$ and subtract $m\epsilon_m$ to lower bound $\ell_1(m)$ by more than $1/2+0.15\kappa$. For the warm arm $S_C(t)\ge e^{-\lambda t}$ and $\lambda\le2\kappa/3$, so by $1/(2\kappa)$ the ideal conversion probability from $C$ is at most $1/3$. Add $2^{-m/2}+\epsilon_m/(2\kappa)$ and the initial tilt bound $10^{-6}$ to get less than $0.35$. For this tilt bound use $z_2\ge8$ and $R(z_2)\le(1+2^{-m})(1+2^{3m}8^{-m^2})/(1+2^{m/2})$. Equation (4) gives the claim.

## 7. Numerical heating experiment and verification

Run `OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1 python3 -B -S verify_all.py`. The standalone script uses integer and rational inequalities for the numerical certificates, including both negative controls. The analytic arguments above supply the thermodynamic and limiting steps. The simulation is separate from the certificate. The accompanying `verification_output.txt` records the run.

I used a $32\times32$ torus and one pseudorandom stream seeded once with 1357. I paired the 128 cold trials in order with the 128 warm trials. Independently propose the initial $X$ sites with probability $P(R)$ and accept the field with probability $z^{-|\partial X|}$. By (2) this is exact rejection sampling. Generate $Y$ conditionally. Use uniform random coordinate attempts and rational categorical probabilities from (1), stopping on the first half-conversion event. There are $2N$ independent unit clocks, so conditional on $`j>0`$ attempts the elapsed time is gamma with shape $j$ and scale $1/(2N)$, independent of the chosen updates. For an initial hit record zero. The code uses pseudorandom integer decisions and a floating-point gamma draw. All trajectories are followed to passage without censoring.

| Preparation | Mean initial $Y$ | Mean time | 5th percentile | Median | 95th percentile |
|---|---|---|---|---|---|
| Colder | 0.015434 | 2.825277 | 1.433413 | 2.366917 | 5.886104 |
| Warmer | 0.665619 | 44.586269 | 39.621693 | 44.551230 | 49.016208 |

All 128 pairs satisfied $`\tau_1\le13<34<\tau_2`$. Neither arm happened to have initial high sites. The quantiles use nearest ranks. Two deliberately invalid checks were rejected, one using the wrong neighbor count in detailed balance and the other imposing the warm gate population on both preparations in the separation test. Section 5 gives a separate mathematical control on the dynamics.

## 8. Comparison and experimental next step

[PC-1357](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1357) suggests simulating Potts quenches. The existential question allows other microscopic models. [Teza et al., *Physics Reports*, Sections 2.1.5, 3.1 and 3.3](https://doi.org/10.1016/j.physrep.2025.10.009) ([open text](https://arxiv.org/html/2502.01758v3)) distinguish inverse relaxation from timing a first-order conversion. They describe finite-bath feedback, whose sign is unfavorable on heating, and different basins in a mean-field cooling example. They report a gap in experimental evidence for first-order inverse passage. Here the bath stays fixed, the interactions are finite range, and an internal excitation delays the warmer preparation. The mechanism can operate even without collective barriers at the bath. Cooperativity supplies a genuine first-order equilibrium transition. We have not shown that the thermodynamic discontinuity itself causes the kinetic advantage.

For comparison, [Li and Hou](https://doi.org/10.3390/e28010100) study barrier counts on cooling. [Herz](https://doi.org/10.1103/hnjl-fwl7) also models inverse heating in a phase-change system. The [heating example in Fig. 3](https://arxiv.org/html/2606.22552v1) uses different hysteresis histories and temperature intersections. Our criterion compares first passage of the phase fraction after two canonical preparations. I make no claim of priority.

**Proposed laboratory test.** I have not performed this experiment. A useful measurement precedent is [optical tracking of thermally driven spin-crossover nanoparticles](https://doi.org/10.1073/pnas.2415379121), including repeated temperature jumps and reference-particle checks for optical drift. That work motivates a readout. It does not establish that the particles have the internal gate proposed here.

1. Screen a cooperative spin-crossover sample for a single discontinuous thermal transition with calorimetric latent heat, a calibrated high-state fraction, and a spectroscopically distinguishable low-state subpopulation that increases from $T_1$ to $T_2$ and inhibits conversion. Establish coexistence independently of a kinetic hysteresis endpoint.
2. Preselect $`T_1<T_2<T_*<T_b`$, the half-fraction threshold, observation window and calibration on separate pilot samples. Verify equilibrium by stationarity, agreement from both preparation histories and insensitivity to longer holds, including the internal population. Keep pressure, substrate, geometry, probe intensity and atmosphere fixed.
3. In 64 independent matched pairs randomize which specimen gets each preparation. Switch both to the same regulated hot bath, synchronize readout at the switch and record local temperature histories. Check thermal contact and bath stability, and remove optical drift using inert references. Reject a mechanistic interpretation if differential heat delivery can explain the timing. Record first passages including early hits and retain failures to cross.
4. Count only resolved strict cold wins, treating ties and unresolved pairs as nonwins. Under independent pairs with cold-win probability at most $1/2$, at least 40 wins have one-sided probability at most $`2^{-64}\sum_{j=40}^{64}\binom{64}{j}<0.03`$. Report both time distributions with censoring indicated. Test the mechanistic prediction that greater initial blocking delays conversion at matched thermal histories. A successful timing test alone would not identify the gate.

The theoretical existence question and the numerical test are addressed here. A material with the necessary kinetics and a controlled two-preparation laboratory measurement remain to be established.
