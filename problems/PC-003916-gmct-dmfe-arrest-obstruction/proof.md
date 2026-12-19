# What survives the large-dimensional limit of diagonal GMCT?

## Result and scope for PC-3916

A controlled resummation of **wavevector-dependent diagonal** generalized mode-coupling theory (GMCT) gives dynamics that disagree with the target already at equilibrium. Increasing its order cannot by itself give the out-of-equilibrium dynamical mean-field equations (DMFE), since those include the equilibrium test below. An expansion of an exact projection hierarchy that retains the discarded terms is still open.

Take Brownian particles, interaction length and temperature one, unit bare diffusivity, time $\tau=d^2 t$, and

```math
  \mu=\rho V_d/d=2^d\varphi/d ,
```

where $V_d$ is unit-ball volume. Use the Mayer direct correlation as a specified static input. Sections 1–7 analyze the diagonal approximation. Section 8 retains the full pair modes.

* For a smooth repulsion under a temperature quench, retaining **all** momentum transfers in the two-particle density block recovers the first density coefficient of the target correlation and response equations, including all three kernels (Section 8). This positive result is coefficientwise, with the density derivative taken before the volume and dimension limits.
* In the joint large- $d$, large-order limit at any fixed finite $\mu$, the diagonal hierarchy reduces to the scalar recursion (12) below. Its zero-frequency limit can be summed exactly. The tagged diffusivity divided by the bare one is $\exp(-\mu m_0/2)$, where $m_0$ is the limiting squared Mayer norm in units of $V_d$. For hard spheres $m_0=1$. There is **no finite- $\mu$ arrest** in this limit.
* The disagreement with DMFE can be tested without extrapolating any plateau. For a smooth, bounded repulsion the two equal-time friction kernels differ by a strictly positive explicit integral. For hard spheres the first density coefficients of the Laplace-transformed excess friction at $z=3/2$ are $1/4$ in the resummation and $1/3$ in DMFE, in the same units.
* The proposed entry point has a positive answer for two families of finite closures beyond standard MCT, with a qualification about the order of limits. For hard spheres the critical packing fraction obeys

```math
 \boxed{\quad c\,d\,\min(N,d)\,2^{-d}
       \ \le\ \varphi_c(d,N)\ \le\ C\,d\,N\,2^{-d}
       \qquad(3\le N\le d^2).\quad}                                      \tag{1}
```

Thus it is $`\Theta_N(d\,2^{-d})`$ for every fixed $N\ge3$, and the dependence on both variables is sharp up to constants throughout $3\le N\le d$. The lower exclusion applies for arbitrary $N\ge3$. For standard MCT ($N=2$ in the correlator closure) I get $\Theta(d^2 2^{-d})$. No prefactor or monotonicity in $N$ is asserted.

All constants in bounds are independent of $d,N$ and of the wavevector cutoff unless indicated. Statements concern sufficiently large $d$. The range $N\le d^2$ for the upper bound just keeps the density polynomial. Throughout the proof it suffices to consider $0\le\mu\le d^3$. A constant denoted by $C$ can increase from line to line.

### Sources and comparison

[Agoritsas, Maimbourg and Zamponi, Secs. I, VII B and VIII A](https://doi.org/10.1088/1751-8121/ab099d) ([preprint](https://arxiv.org/abs/1808.00236)) suggest the GMCT route and give the target, in particular their Eqs. (112)–(120). Their derivations use the cavity method and a path integral. They do not give this GMCT expansion. [Manacorda, Schehr and Zamponi, Eqs. (1)–(4), (24)–(26), (52)](https://arxiv.org/abs/2002.09216) give equilibrium and hard-sphere benchmarks, including a hard-sphere plateau threshold $\mu\simeq4.8067$. I use that number only for context.

The equations analyzed here are the $d$-dimensional integral versions of [Luo and Janssen I, Eqs. (2)–(8)](https://arxiv.org/abs/1909.00428) and [II, Eqs. (2)–(6), (12)–(14)](https://arxiv.org/abs/2008.10550), with [Luo, Debets and Janssen, Eqs. (7)–(19)](https://arxiv.org/abs/2105.03565) for the tag. They use static factorization and omit off-diagonal dynamical correlations already below the final closure. The hard-sphere input is that of [Schmid and Schilling, Eqs. (10)–(11)](https://arxiv.org/abs/1003.4559). Their Eq. (42) gives the standard-MCT scaling using a transition profile and asymptotic approximations. Here it follows from inequalities on the integral operator.

[Cang, *More particles or the pair?*, pp. 1–3](https://arxiv.org/abs/2611.11806) already proves order dilution and absence of an infinite-order plateau **on fixed grids**, and discusses missing within-pair dynamics using a Mari–Kurchan benchmark. The grid constant involves a maximum vertex row sum divided by a minimum rate. The minimum rate vanishes in the continuum and the bare hard-sphere ultraviolet integral is problematic. The estimates below allow arbitrarily small wave numbers and removal of the upper cutoff. They control products of operators, give matching finite-order density powers, and lead to a time-dependent limit and transport law. I do not claim priority for the qualitative warning about diagonal propagation.

## 1. The model and the meaning of arrest

Write $`g(h)=1-\exp[-\bar v(h)]`$ for the nonnegative magnitude of the Mayer function, $h=d(r-1)$. Use either $`g=1_{h<0}`$ or a nonincreasing $C^2$ profile, constant below a fixed negative number and zero above zero, with $`0\le g<1`$. Put

```math
 g_d(r)=g(d(r-1)),\qquad c(k)=-\int e^{-i\mathbf k\cdot\mathbf r}g_d(|\mathbf r|)\,d^d r,
 \qquad S(k)=(1-\rho c(k))^{-1}.
```

These are inputs, with no assumed uniform virial error estimate for a physical fluid.

For positive wave numbers $`K=(k_1,\dots,k_n)`$ define

```math
 b_i=k_i^2/S(k_i),\quad B=\sum_i b_i,\quad
 x_i=k_i/d,\quad E=\sum_i x_i^2,\quad b=B/d^2 .
```

$K^{i;q,p}$ replaces entry $i$ by $q,p$ where $\mathbf p=\mathbf k_i-\mathbf q$. The normalized memory operator is

```math
 T_n F(K)=\frac{\rho}{2 B^2}\sum_i b_i
 \int\frac{d^d q}{(2\pi)^d}\, S(q)S(p)
 \big[(\widehat{\mathbf k}_i\cdot\mathbf q)c(q)
       +(\widehat{\mathbf k}_i\cdot\mathbf p)c(p)\big]^2
 F(K^{i;q,p}).                                                        \tag{2}
```

All functions are symmetric in like entries. A cutoff $\Lambda$ means retaining only modes $`0<k\le\Lambda`$ and requiring **both** children in range. There is no lower cutoff. Null sets of zero lengths in integrals are ignored.

With unit effective frictions, the equations for normalized correlators are

```math
 \partial_\tau\phi_n+b\phi_n+b\,m_n*\partial_\tau\phi_n=0,\qquad
 \phi_n(0)=1,\qquad m_n=T_n\phi_{n+1}.
```

The star is causal time convolution. Write $R(a)=a/(1+a)$ and $`X_n=z\mathcal L_\tau\phi_n`$ for real $`z>0`$. Then

```math
 X_n=R(z/b+T_n X_{n+1}),\qquad f_n=R(T_n f_{n+1})                        \tag{3}
```

at ordinary levels, where $f_n$ denotes the long-time plateau. For the top level use one of the following formulas, with $-j$ denoting deletion. The same time-domain products apply to the plateaus.

```math
\begin{array}{ll}
 \text{A. Correlator}&
 \displaystyle\phi_N=\frac1N\sum_j \phi_1(k_j)\phi_{N-1}(K_{-j}),\\[4pt]
 \text{B. Memory}&
 \displaystyle m_N=\frac1{N-1}\sum_j (B_{-j}/B)^2\,
      \phi_1(k_j)\,(T_{N-1}\phi_N)(K_{-j}).
\end{array}                                                           \tag{4}
```

In B evolve $\phi_N$ by the same differential equation with this memory. The squared ratio results from dividing Luo and Janssen I's memory by the bare rate. $N$ here is literally the number of inputs on the left of (4), to avoid labeling conventions. B is used for $N\ge3$ only. A at two is standard MCT. Products in (4) are never replaced by products of Laplace transforms.

For a tagged hierarchy one entry is tagged and carries $`b_i=k_i^2`$. In its split replace the factor $`S(q)S(p)[\cdots]^2/2`$ by $`S(q)[(\widehat{\mathbf k}_i\cdot\mathbf q)c(q)]^2`$, retaining $p$ as the tag. Other splits use (2). This follows also by dividing the tagged memories by the static product times $B^2$. We allow the tagged top with one tag and $N$ collective modes to equal the product of the single-tag correlator and $\phi_N$ of those collective modes. The number of entries in $E$ includes the tag. We also allow a zero terminal correlator in either hierarchy for the dynamical limit.

**Plateau convention.** The threshold is the infimum of densities with a nonzero collective $f_1$ in the nonnegative plateau equations, $0\le f\le1$. At finite cutoff take the greatest solution. For the unbounded integral equations use solutions with $`\sup E f_n<\infty`$ at each of the finitely many levels. We prove that cutoff limits meet this condition and that (1) holds under either convention. The finite-cutoff lower exclusions need no tail hypothesis. The upper constructions work for every $\Lambda\ge4d$ for (1) and every $\Lambda\ge d^{3/2}$ for standard MCT.

**Relation to the dynamics.** At finite cutoff the plateau maps preserve order. Iteration from one decreases to the greatest fixed point by dominated convergence. Any subsolution in $[0,1]$ is below it. For the dynamics one can likewise iterate the time-domain memory, starting from constant correlators one. To see this, a nonnegative finite mixture of decaying exponentials (including rate zero) for $m$ gives a probability mixture for $\phi$. Indeed with rates $r$ and weights $a_r$, put $`D(z)=1+z/b+\sum_r a_r z/(z+r)`$. The transform is $(1-1/D(z))/z$. Between consecutive negative poles $D$ is increasing, with a zero in each gap and in both outer intervals up to zero, counting only the positive rates as poles. The residues at the negative zeros are positive, the possible zero-frequency residue is nonnegative, and the total is one by the large- $z$ limit. The no-pole case follows directly. Approximation gives the same conclusion for finite positive mixing measures by compactness on $[0,\infty]$ and the large- $z$ limit excluding lost mass. Products and positive integrals preserve mixtures.

The difference of two responses for the same $b$ is
$`(m_a-m_b)*(-\phi'_a)*(-\phi'_b)`$, by Laplace transformation. Hence the update preserves pointwise order. The decreasing iteration converges to a solution by bounded convergence at each tuple. Its limit at infinite time dominates every plateau fixed point, since each iterate has a plateau obtained by the static update, and the infima over iteration and time commute. The solution's own plateau satisfies that update by $z\downarrow0$, proving maximality. For uniqueness among mixture solutions, $0\le-\phi'\le b$ by the first moment at $z=\infty$. At fixed $d,N,\Lambda$, $b$ is bounded above and $`b\,m`$ is uniformly Lipschitz in the input functions in supremum norm, by (2) and (4) including the factor $B_{-j}^2/B^2$. The difference formula on an interval of length $L$ thus bounds output differences by $C_{d,N,\Lambda}L^2$ times input differences when previous histories agree. Iterating short intervals proves uniqueness. A zero terminal input is simply prescribed. These arguments do not require a positive minimum $b$.

## 2. Spectral estimates without a Bessel turning-point approximation

For all polynomial densities in use, $`0<S\le2`$ and $S(dx)\to1$ exponentially on $`x\ge\epsilon>0`$. To check this, let $a(s)$ be the characteristic function along an axis of the uniform unit ball. The slice density is proportional to $(1-y^2)^{(d-1)/2}$ on $[-1,1]$. Integration by parts gives
$a''+(d+1)a'/s+a=0$. Up to $s=d/4$, $s^{(d+1)/2}a(s)$ has second derivative $((d^2-1)/(4s^2)-1)$ times itself, so stays positive by convexity from the origin. There

```math
 -a'(s)=s^{-d-1}\int_0^s t^{d+1}a(t)\,dt\ge s\,a(s)/(d+2),
```

using monotonicity. Thus $a(s)\le e^{-s^2/(2(d+2))}$. At any fixed $s/d\in(0,1/4]$ the derivative is exponentially small too, by splitting this integral at $s/2$. Beyond that point $a^2+(a')^2$ is nonincreasing. A nonincreasing $g_d$ here is a positive mixture of ball indicators with radii in $`[1-O(1/d),1]`$ and total weight at most one. This proves the claims, including the sign $c\le0$ at small $k$.

Let $\nu_d$ be the image of $|c(q)|^2 d^d q/((2\pi)^d V_d)$ under $u=q^2/d^2$. It has mass at most one by Plancherel. We will use

```math
\begin{aligned}
 \nu_d([0,r^2])&\le (e r)^d,\\
 \nu_d([L,\infty))&\le C/\sqrt L,\qquad
 \int u^{-1/2}\,d\nu_d\le C,\\
 \nu_d&\ \Longrightarrow\ \nu,\qquad
 \int H(u)\,d\nu=\int_{\mathbb{R}} H(1/4+\xi^2)
                  |\widehat G(\xi)|^2\,\frac{d\xi}{2\pi},\qquad
 G(h)=e^{h/2}g(h).
\end{aligned}                                                         \tag{5}
```

The Fourier transform has no forward normalization. The first bound follows from $|c|\le V_d$ and $V_d\le(2\pi e/d)^{d/2}$ by Gaussian integration. Summing dyadic shells below $r=1/4$ gives the negative moment.

For $`s>0`$, the Laplace transform of $\nu_d$ is

```math
 V_d^{-1}\int g_d(|\mathbf r|)\,
    {\mathbb{E}}g_d(|\mathbf r+\sqrt{2s}\,\mathbf Z/d|)\,d^d r ,
```

where $\mathbf Z$ is standard normal. Its decrease from $s=0$ is at most $C\sqrt{s}$ by the mixture of balls. Translation by length $l$ changes a ball indicator in $L^1$ by at most $2l V_{d-1}$, by slicing parallel to the shift, and $`V_{d-1}/V_d\le C\sqrt d`$ by integrating slices of width $1/\sqrt d$. Taking $s=1/L$ proves the tail bound. In the radial variable $h$ the measure becomes $(1+h/d)^{d-1}dh$, bounded on $`-d<h\le0`$ by $e^{h/2}dh$ for $d\ge2$. At fixed $h$ the shifted gap converges in law to $h+s+\sqrt{2s}Z_1$, by expanding the squared radius and using $|\mathbf Z|^2/d\to1$. The jump for hard spheres has probability zero in this limit. Dominated convergence gives
$`\int e^h g(h){\mathbb{E}}g(h+s+\sqrt{2s}Z_1)\,dh`$.
Completing the square turns this into the heat-kernel quadratic form on $G$ times $e^{-s/4}$, proving (5) by Fourier transformation, tightness and uniqueness of Laplace transforms. In particular

```math
 m_0=\nu(\mathbb{R})=\int e^h g^2\,dh,\qquad
 d\nu_{\rm HS}(u)=\frac{1_{u>1/4}\,du}{2\pi u\sqrt{u-1/4}} .
```

For a smooth profile $`\int u\,d\nu=\int e^h(g')^2\,dh`$ by Plancherel and integration by parts.

Let $w=\widehat{\mathbf k}_i\cdot\widehat{\mathbf q}$ under uniform angular measure, independent of $u$. We have $\mathbb{E}[d w^2]=1$ and

```math
 \sup_{0\le s\le d/4}\mathbb{E}[d w^2(1-w^2)^{-s}]\le C .                  \tag{6}
```

Indeed its density is proportional to $(1-w^2)^{(d-3)/2}$ with normalizer $O(\sqrt d)$, and the remaining power after subtraction is at least $d/8$ for large $d$. Also $`\sqrt d\,w`$ tends to a standard normal by the normalized Gaussian representation.

## 3. Bounds for consecutive splits

Write $`\|F\|_s=\sup_K E(K)^s|F(K)|`$. By $(a+b)^2\le2a^2+2b^2$, exchanging $\mathbf q,\mathbf p$, and $B\ge d^2 E/2$, (2) is bounded on nonnegative functions by

```math
 \frac{C\mu}{E}\sum_i\frac{b_i}{B}
      \int {\mathbb{E}}_w[d w^2\, u F(K^{i;q,p})]\,d\nu_d(u).                \tag{7}
```

The same inequality holds with a tag. The factor $d w^2$ is essential. The child energy satisfies

```math
 E'=E+2u-2x_i\sqrt u\,w\ \ge\ (1-w^2)E+u .
```

We will also use positive operators $P$ bounded as in (7), allowing subaverages of total mass bounded by a constant and evaluation at tuples of energy at least $(1-w^2)(E+u/2)$. For $1\le s\le d/4$,

```math
\begin{array}{ll}
 \|P F\|_{s+1/2}\le C\mu s^{-1/2}\|F\|_s,&
 \|P F\|_s\le C\mu s^{-1}\|F\|_s,\\
 \|P F\|_{s-1/2}\le C\mu s^{-3/2}\|F\|_s & (s\ge3/2).
\end{array}                                                            \tag{8}
```

After (6) the radial factor for a shift $\eta$ is
$E^{\eta-1}\int u(1+u/(2E))^{-s}d\nu_d$.
For $\eta=0,-1/2$, maximize $v^{1-\eta}(1+v/2)^{-s}$ at $v=u/E$, keeping $u^\eta$ outside. The maximum is $\le C s^{\eta-1}$, including the endpoint $s=1-\eta$ by a limit. For $\eta=1/2$, Bernoulli's inequality bounds the integral by $\int\min(u,2E/s)d\nu_d\le C\sqrt{E/s}$ by (5).

Consequently **any** $m$ successive such operators satisfy

```math
 \|P_1\cdots P_m\|_{1\to1}
 \le \left(\frac{C_0\mu}{\min(m,d)}\right)^m=:A_m,\qquad A_0=1.             \tag{9}
```

Starting at the right, raise $s$ from one in $\ell=\min(\lfloor m/2\rfloor,\lfloor d/8\rfloor)$ half steps, stay at the maximum for $m-2\ell$ steps and descend in $\ell$ steps. The paired denominators give at least $(\ell!)^2/4^\ell$. The remaining factors are $(1+\ell/2)^{m-2\ell}$. Use $\ell!\ge(\ell/e)^\ell$ and handle $m=1$ directly. Thus for $\mu\le c_0d$ with $c_0$ sufficiently small,
$`\sum_{m\ge0} A_m\le C e^{C\mu}`$, by the exponential series up to $d$ and a geometric tail beyond it.

One further estimate controls ultraviolet behavior. For $0\le F\le1$, $`H=\|F\|_1`$,

```math
 \|T_n F\|_1\le C\mu\sqrt H,                                           \tag{10}
```

since $E'\ge u$ and $\int \min(u,H)d\nu_d\le C\sqrt H$. All estimates survive restriction of the integration domain.

## 4. The joint dynamical limit

For fixed $`z>0`$, all finite-cutoff hierarchies described above have

```math
 \max_n\|X_n\|_1\le C(z+\mu^2).
```

Indeed an ordinary level is bounded in this norm by $2z+C\mu\sqrt H$ with $H$ the largest norm, by (3) and (10). A product at the top in A or for the tag costs at most the sum of the two factors' norms, since its transform is bounded by each factor's transform and the energies add. In B drop $\phi_1\le1$ in the memory. For $`E_-=E(K_{-j})`$, the prefactor $`E(B_{-j}/B)^2/E_-`$ might be large if a structure factor is small. Instead use (7) **before** replacing $B_{-j}$ by its lower bound. The estimate for $`(T_{N-1}X_N)(K_{-j})`$ is $C\mu(d^2/B_{-j})\sqrt H$. After multiplication, $E d^2 B_{-j}/B^2\le2$. Thus $H\le C(z+\mu\sqrt H)$ as claimed. At a plateau this argument gives $H\le C\mu^2$ with $z=0$. In particular the bounds hold for cutoff limits. Increasing the cutoff weakly increases the finite-depth solutions on the old domain by order preservation in the iterations. The plateau limit solves the uncut equations by monotone convergence.

For an ordinary block of $m$ levels replace its terminal input by zero. The induced error in $`\|\cdot\|_1`$ is at most $C(z+\mu^2) A_m$ since $R$ is 1-Lipschitz. Thus no prescribed relation between the rates of increase of dimension, depth and cutoff is needed below. This also proves uniqueness for the unclosed real-Laplace recursion in the class of uniformly bounded first norms when $\mu\le c_0d$, by sending the terminal level to infinity. Its solution exists by the zero-terminal approximations and (7)–(9).

Take $d\to\infty$, $\Lambda/d\to\infty$, $N\to\infty$, with $\mu$ fixed. First consider finitely many ordinary steps with zero terminal input. At every fixed tuple of strictly positive scaled lengths, the limiting operator is

```math
 \mathcal T_n F(x)=\frac{\mu}{E}\sum_i\frac{x_i^2}{E}
  \int u F(x^{i;\sqrt u,\sqrt{x_i^2+u}})\,d\nu(u) .                      \tag{11}
```

For a tagged split the second child is tagged. Here and below convergence holds also along converging tuples with positive limiting entries.

To prove this claim, induct from the zero function, using continuity of the limiting functions on the positive domain. For either squared term in (2), in its own radial variable the tail errors are bounded by constants times the omitted $\nu_d$ mass using $E'\ge u$ and the first norm. On compact annuli $w\to0$ under the angular probability tilted by the factor $d w^2$ by angular concentration. The structure factors tend to one there when both lengths stay away from zero. Equation (5) and the induction hypothesis now give the diagonal terms, which cancel the factor $1/2$ by their equality. The tagged term already has coefficient one.

For the mixed term, use Cauchy–Schwarz with the common positive weight including $F$. Outside a compact annulus in $q/d$ or for $`|w|>\epsilon`$ the first square has arbitrarily small integral while the second stays bounded. On the remaining part choose $\epsilon$ small relative to the limiting parent length and the annulus. There $\widehat{\mathbf k}_i\cdot\widehat{\mathbf p}$ is bounded below by a positive constant. The second square therefore has vanishing integral by angular concentration in its own coordinates. This proves the mixed term vanishes. The argument also proves continuity of the limit by domination, and sequential convergence implies uniform convergence on each compact interior set. With a tag and its sole initial length tending to zero the tagged split has no mixed term and its two children still have positive limiting lengths for $\nu$-almost all $u$.

Every zero-terminal iterate of the limit depends only on $E$, because each split adds $2u$. Taking the number of iterates to infinity gives the same function at every fixed level, with and without a tag,

```math
 \boxed{\quad X(E,z)=R\!\left(\frac zE+
      \frac{\mu}{E}\int u X(E+2u,z)\,d\nu(u)\right).\quad}                \tag{12}
```

Indeed the error bound from (9) tends to zero after $d\to\infty$ and then $m\to\infty$. The limit operator satisfies (8) for every $s$ by (5) or the same radial estimates, so the corresponding bound is $(C_0\mu/m)^m$ for all $m$. This proves uniqueness in the first norm and gives a controlled resummation at all finite $\mu$. In particular $X(E,z)\le C e^{C\mu} z/E$ by iterating $R(a)\le a$. This last estimate precludes a plateau after taking the dimensional limit.

## 5. Transport and the DMFE test

Let $Y(E)=\lim_{z\downarrow0}X(E,z)/z$. The quotient increases as $z$ decreases by zero-terminal iteration of (12), since $a/(1+za)$ increases in $a$ and decreases in $z$. It is dominated by $C_\mu/E$. Consequently

```math
 E Y(E)=1+\mu\int u Y(E+2u)\,d\nu(u).
```

The unique solution in the first norm is

```math
 Y(E)=\int_0^\infty e^{-Et} F(t)\,dt,\qquad
 F(t)=\exp\!\left[\frac\mu2\int(1-e^{-2ut})\,d\nu(u)\right].              \tag{13}
```

In fact $F(0)=1$, $F$ is bounded, and $F'=\mu F\int u e^{-2ut}d\nu$ for positive $t$. This derivative is integrable down to zero by Tonelli. Integration by parts proves the equation and (9) for the limit proves uniqueness.

For a single tag $E=x^2$ the scaled MSD is read from the coefficient of $-E/2$ in the normalized self correlator. Specifically $\Delta=d\langle|\delta\mathbf r|^2\rangle$ in length-one units. Write $\widetilde\Delta$ for its Laplace transform in $\tau$. The small-wave-number prescription gives

```math
 z\widetilde\Delta(z)=\lim_{E\downarrow0}\frac{2(1-X(E,z))}{E}
 =\frac{2}{z[1+K(z)]},\qquad
 K(z)=\mu\int u\frac{X(2u,z)}{z}\,d\nu(u).                              \tag{14}
```

Dominated convergence is valid since $u/(E+2u)\le1/2$. Equivalently, take the small tagged parent first in (3). The formula for $(1-X)/E$ then uses $`E T_1 X_2`$ whose tagged integral has precisely the domination used for (11), uniform even down to zero parent length. The terminal error in this integral is bounded by $C\mu$ times the first-norm error at level two. Thus the same result holds along arbitrary positive tagged lengths tending to zero in scaled units.

The slope extracted from (14) is an actual limiting time slope. For clarity, at each fixed $E$ the limiting transform is that of a probability mixture of exponentials. Compactness of the mixing measures gives a subsequential representation and $X\ge z/(z+E)$ excludes mass at infinite rate. Its mean rate is at most $E$ by $z(1-X)\le E$ and monotone convergence. Hence $2(1-\phi(E,\tau))/E$ is increasing, concave, vanishes at zero and is 2-Lipschitz. Subsequence compactness and uniqueness of the Laplace transform give a limiting function $\Delta$ with the same properties. Concavity implies existence of $\lim_{\tau\to\infty}\Delta(\tau)/\tau$, and scaling the Laplace integral with the bound $2\tau$ identifies it with $\lim_{z\downarrow0}z^2\widetilde\Delta(z)$.

Now $`1+K(0+)=1+\mu\int uY(2u)\,d\nu=F(\infty)`$ by (13). Thus

```math
 \boxed{\quad \frac{D}{D_0}:=\lim_{\tau\to\infty}\frac{\Delta(\tau)}{2\tau}
         = e^{-\mu m_0/2}.\quad}                                       \tag{15}
```

This is the transport prediction of the specified limiting equations, with the large-dimensional and large-order limit taken first.

### Smooth potential

In the equilibrium specialization of the [target equations](https://arxiv.org/abs/1808.00236), friction in the scaled time used here is $\widehat\zeta=1/2$ so the free MSD is $2\tau$. Equivalently see [the equilibrium MSD and memory equations (2)–(3)](https://arxiv.org/abs/2002.09216). The excess kernel in (14) would have to be the transform of $2\mathcal M_C(\tau,0)$ at temperature one. By the initial gap distribution, the required initial value is

```math
 2\mathcal M_C(0,0)
  =\mu\int e^h e^{-\bar v}(\bar v')^2 dh
  =\mu\int e^h\frac{(g')^2}{1-g}\,dh .
```

Continuity at zero here follows for a continuous gap process from bounded continuous force and the compact support of the force at time zero. In contrast, (12) gives $X(2u,z)\to1$ as $z\to\infty$, so

```math
 \lim_{z\to\infty}zK(z)=\mu\int u\,d\nu=\mu\int e^h(g')^2\,dh .
```

The shortfall is $`\mu\int e^h g(g')^2/(1-g)\,dh>0`$ for every nonconstant allowed smooth profile at $`\mu>0`$. It is already in the first force variance. No choice of the high-order terminal condition covered by (9) repairs it.

An exact example uses $y=2e^h-1$ and $a(y)=(1+10y^3-15y^4+6y^5)/2$ on $[0,1]$, extended by its endpoint values. Take $\bar v=-2\log a$, $g=1-a^2$. This is a bounded $C^2$ repulsion. With $w(y)=2(1+y)^2(a'(y))^2$, the two coefficients per unit $\mu$ are $\int_0^1 w a^2 dy=58595/58786$ (GMCT) and $`\int_0^1 w\,dy=125/77`$ (DMFE). The verifier integrates both in rational arithmetic.

### Hard spheres

For small $\mu$, at fixed positive $z$, use $X(E,z)=z/(z+E)+O_z(\mu/E)$ in (14). This follows by the Lipschitz property, (12) and the uniform $O(z/E)$ bound for bounded $\mu$. By (5)

```math
 K(z)=\mu\int\frac{u}{z+2u}\,d\nu_{\rm HS}+O_z(\mu^2)
     =\frac{\mu}{2\sqrt{1+2z}}+O_z(\mu^2).
```

For the integral put $u=1/4+r^2$. The [DMFE first density calculation, Eq. (24)](https://arxiv.org/abs/2002.09216) gives $\mu/(1+\sqrt{1+2z})$ in our convention. Their Brownian time is $2\tau$, so their transform argument is $z/2$ and the normalized friction transforms with no extra factor. One can see the coefficient directly. At zero memory the gap in $\tau$ has drift 2, diffusion 2, and reflection at zero. Its resolvent density from contact on $`h>0`$ solves $2p''-2p'=zp$ and integrates to $1/z$. Hence $p(h)=\alpha e^{-\alpha h}/z$ with $\alpha=(\sqrt{1+2z}-1)/2$. Its contact value is $1/(1+\sqrt{1+2z})$, the coefficient of $\mu$ in the normalized excess friction. The two theories agree at $z=0$ to this order and disagree for every $`z>0`$. This comparison uses the first density calculation only, without assuming convergence of an all-order DMFE density expansion.

### Stability under small static errors

For the joint dynamical limit (12)–(15) at fixed $\mu$, one can relax the exact Mayer input. Suppose the replacement radial direct correlation $\tilde c$ satisfies

```math
 \epsilon_d^2=\frac1{V_d}\int|\tilde c-c|^2\frac{d^d q}{(2\pi)^d}=o(1),
```

and the replacement structure factor is positive, bounded away from zero on bounded wave-number intervals at each fixed $d$, uniformly bounded above and tends to one locally uniformly at $k=dx$ for $`x>0`$. These sufficient conditions would have to be checked separately for actual fluid statics.

In (10) we now get $C\mu(\sqrt H+\epsilon_d^2 H)$ from $|\tilde c|^2\le2|c|^2+2|\tilde c-c|^2$ and $E'\ge u$. The same estimate before replacing $B$ by its lower bound applies to (4). Thus the uniform first-norm bound still holds by absorption for large $d$. Let $T^\circ$ use the replacement structure factors everywhere but $c$ in the squared vertex. The proof of (9) applies to $T^\circ$. The operator with only the vertex difference squared has first-norm operator bound $C\mu\epsilon_d^2$ by (7). Cauchy–Schwarz on the cross term gives $`\|\tilde T-T^\circ\|_{1\to1}\le C\mu(\epsilon_d+\epsilon_d^2)`$. Across any fixed $m$ steps this produces an $o(1)$ error by telescoping and the Lipschitz bound, also for the numerator $`E T_1 X_2`$ in (14). The remaining terminal influence for $T^\circ$ is bounded by (9). Taking $d\to\infty$ first at fixed block length, then sending the length to infinity, gives the same limit. This argument does not assert the finite-order threshold estimates under those weaker assumptions.

## 6. Finite-order lower bounds

We now prove (1). This step is needed because decay of the infinite hierarchy alone does not exclude small nonzero finite-order plateaus. Consider a plateau solution and set $h=f_{N-1}$ in A or $h=f_N$ in B. At the top, with $f_1$ held fixed, (3)–(4) give

```math
 h\le L h .
```

In A the positive linear operator $L$ splits an entry by (2) then deletes one entry $r$ of the resulting tuple, with weight $f_1(r)/N$, summed over all deletions. In B it deletes $r$ first with weight $`(B_-/B)^2 f_1(r)/(N-1)`$ and splits in the reduced tuple. Here $r$ denotes an unscaled length. In B the factor $B_-^2$ cancels the denominator of that split exactly. Thus in both cases the bound (7) is available with the deletion averages included, of total weight at most two. In bounding the two squares in A, swapping the children also permutes the deletion choices.

Separate the contributions with $(r/d)^2\le1/64$ and $u\ge1/16$ in the **majorant** (7) after exchange of the two squares. Call this positive operator $P$ and the remaining majorant $Q$, so $h\le(P+Q)h$. In either order of deletion the new energy is at least $(1-w^2)E+u-1/64$ on $P$, which meets the condition for (8). For all terms of $Q$ the retained energy is at least $u(1-w^2)$. Indeed if $q$ is deleted after splitting, then $p^2/d^2\ge u(1-w^2)$, and otherwise $q$ is retained. Thus (5)–(7) give

```math
 \|Q\|_{1\to1}\le C\mu\big[(e/4)^d+64\|f_1\|_1\big].                    \tag{16}
```

Here and below the first norm means $`\|\cdot\|_1`$, finite by the plateau convention. For $\mu\le c_0d$, iteration of $h\le P h+Qh$ and (9) imply that nonzero $h$ requires

```math
 1\le C e^{C\mu}\mu\big[(e/4)^d+64\|f_1\|_1\big].
```

But $`\|h\|_1\le C\mu^2`$ by (10) and the top bounds in Section 4. There are $m=N-2$ ordinary steps from $h$ to $f_1$ in A and $m=N-1$ in B. Hence $`\|f_1\|_1\le C\mu^2 A_m`$. For $N\ge3$ and $\mu\le c\min(N,d)$ the right side is strictly below one for sufficiently small absolute $c$. Explicitly, $\min(m,d)\ge\min(N,d)/3$, $\mu\le3cm$, so the second part is bounded by $C(3cm)^3(3C_0 c e^{3Cc})^m$ uniformly in $m\ge1$, and the first part is exponentially small in $d$. Thus $h=0$ and all lower levels vanish.

For **standard MCT**, $`f_2(q,p)=f_1(q)f_1(p)`$. At fixed $d$, $`\|f_1\|_s`$ is finite up to $s=\lfloor d/8\rfloor$, since $`\|f_2\|_s\le2^s\|f_1\|_s`$ and (8) bootstraps finiteness a half step at a time. To obtain a bound with no $2^s$ loss use $`f_2\le f_1(p)`$ after exchanging squares in (7). For $x=k/d$,

```math
 p^2/d^2=x^2+u-2x\sqrt u\, w\ge (1-w^2)^2(x^2+u/2).
```

Indeed with $v=w^2$, $a=(1-v)^2$, the quadratic-form determinant is $(1-a)(1-a/2)-v=v^2(1-v)(3-v)/2\ge0$. Equation (6) with exponent $2s$ and the middle estimate of (8) now give $`\|f_1\|_s\le(C\mu/s)\|f_1\|_s`$. Taking $s=\lfloor d/8\rfloor$ excludes arrest for $`\mu<c d`$.

## 7. Hard-sphere subsolutions

First we give a common lower estimate for the exact squared vertex, including its cross term. Let $1\le x_i\le\sqrt d$ and restrict the split to

```math
  1\le\sqrt u\le21/20,\qquad 2\le\sqrt d\,w\le3.                          \tag{17}
```

For all sufficiently large $d$, both children have scaled length at least one. For the $p$ child use $p^2/d^2\ge (x_i^2+u)(1-3/\sqrt d)$. The integral in (2) on (17), before multiplication by $\rho b_i/(2B^2)$ and with test function one, is at least $c V_d d$. Indeed the first square has this much mass by (5), (6), the Gaussian angular limit and $S\to1$. For the other square, in its own variables $p/d\le\sqrt d+2$ and

```math
 \widehat{\mathbf k}_i\cdot\widehat{\mathbf p}
    \ge\frac{x_i-(21/20)3/\sqrt d}{x_i+21/20}\ge1/4.
```

Its integral is $o(V_d d)$ by exponential angular concentration, even after bounding $p^2$ by $d^2(\sqrt d+2)^2$. The inequality $(a+b)^2\ge a^2/2-b^2$ proves the assertion. This argument does not require pointwise separation from zeros of $c$.

For MCT take $f_1=1/2$ on $1\le x\le\sqrt d$ and zero elsewhere as trial function. On (17) both children stay in this interval. For $x\le\sqrt d/2$ use the triangle inequality and for $x\ge\sqrt d/2$ use $`2xw\ge2>\sqrt u`$. The memory is bounded below by $c\mu/x^2\ge c\mu/d$ there. At $\mu=C d$ it is at least one, so the trial function is a subsolution.

For $N\ge3$ use the following sets of **scaled** lengths. At level one take $[1,3]$. At level $n\ge2$ require that one distinguished entry belongs to $[1,4]$ and the remaining $\ell=n-1$ ordinary entries belong to $[1,3]$ with sum of squares at most $5\ell$. Membership means some such designation exists. Take each evolved trial plateau to be $1/2$ on its set and zero elsewhere. In A only the levels through $N-1$ are evolved. In B include $N$.

At level one (17) produces an ordinary $q$ and a distinguished $p$ of scaled length at most four. Subsequently split an ordinary entry of square at most seven. At least $2/7$ of the ordinary entries qualify by averaging. Both children are ordinary since $`7+(21/20)^2<9`$. The ordinary sum of squares increases by at most $`2(21/20)^2<9/4`$, so stays within the new budget. On these sets $b_i$ is comparable to $d^2$ and $B$ to $n d^2$. Each eligible split thus contributes at least $c\mu/n^2$ times the lower bound on the child test function, by (17). A fixed positive fraction of choices suffices for a total lower bound of order $\mu/n$.

We must check that a uniform fraction is still available at closure.

* **A.** At $n=N-1$ there were $\ell=N-2\ge1$ ordinary entries. After splitting, if their new sum is at most $5\ell$, any ordinary deletion suffices. Otherwise their new average exceeds $5\ell/(\ell+1)\ge5/2$. At least $(5/2-9/4)/(9-9/4)=1/27$ of them have square at least $9/4$. Deleting any such entry restores the budget. The deleted entry lies in the level-one interval. Hence the product average is bounded below by a positive constant.
* **B.** At $n=N$, $\ell=N-1\ge2$. Delete any of the largest $\lceil\ell/10\rceil$ ordinary squares. The remainder has sum at most $5\ell-9/4$. Indeed if the original sum exceeded this bound, even the smallest of these deletion candidates was at least $`5-9/(4\ell)-9/10>9/4`$ by bounding all preceding entries by nine. For $\ell\ge3$ the remaining average is at most $`5+11/[4(\ell-1)]\le51/8<7`$. For $\ell=2$ the smaller square left is at most five. Thus a uniform fraction of survivors can be split by (17) and the increase of at most $9/4$ restores a valid tuple at level $N$. Each deleted entry qualifies for $f_1$, and $B_{-j}/B$ is bounded below uniformly on these sets.

It follows that all required memories on the supports are at least $c\mu/N$. Choosing $\mu=C N$ makes them at least one. This supplies a nonzero subsolution for either map. At unbounded cutoff take the increasing limit of the finite-cutoff greatest plateaus as in Section 4. This proves (1). In particular, a mechanism enabling the finite-order upper bound is the freedom to retain a distinguished mode while splitting and refactorizing other modes. Ordinary MCT factorizes both children at once.

The same bounds in the density variable $\rho V_d/2^d$ apply to any fixed nonzero smooth profile above, with profile-dependent constants. The only extra requirement is positive limiting spectral mass on the interval in (17). Since $G$ vanishes on the positive half-line and decays at least as $e^{h/2}$ on the negative one, its Fourier transform is analytic in an open strip around the real axis. It cannot vanish on an interval unless $G=0$. Equation (5) therefore gives the required mass.

## 8. A positive result with off-diagonal pair propagation

One coefficient of the nonequilibrium target can actually be recovered. For the smooth repulsions above, consider a quench from inverse temperature $\beta_0\ge0$ to one, with no colored bath. Retain the full joint density modes of the tag and a bath particle. In this section $t,s$ denote scaled times ($\tau$ above).

**Claim.** Differentiate the tagged two-time displacement correlation and the impulse response once in scaled bath activity at zero, then take the thermodynamic limit and $d\to\infty$ on fixed time intervals. The results agree with the first-density equations of [Agoritsas, Maimbourg and Zamponi, Eqs. (115), (116), (119)](https://arxiv.org/abs/1808.00236) for this quench. The coefficient uses the entire two-body propagator, including repeated momentum transfer. This is a calculation in the underlying density-mode hierarchy before the diagonal approximation. The transfer terms used here have already been discarded in (2).

### Isolating the two-particle block

In a large periodic cube with the tag initially at the origin, give the bath grand-canonical weights $\lambda^j e^{-\beta_0 V}/j!$ against the $j$ particle position measures, including tag interactions in $V$. Differentiate a normalized expectation at $\lambda=0$ with respect to $\lambda V_d/d$. Writing $A$ for a path observable and $`h_0=d(|\mathbf r_0|-1)`$ gives exactly

```math
 \frac d{V_d}\int d^d r_0\, e^{-\beta_0\bar v(h_0)}
       \left({\mathbb{E}}_{\rm pair}A-{\mathbb{E}}_{\rm free}A\right).
                                                                         \tag{18}
```

The subtraction comes from differentiating the denominator. For bounded times the observables used below have moments growing at most polynomially in particle count for displacements and exponentially for tangent responses, since force and Hessian are bounded at fixed $d$. The finite-volume series are differentiable at zero by the factorial. The bulk density has unit derivative in ordinary activity at zero, so this is also the linear density coefficient in that order of limits.

Here is its density-mode interpretation. In scaled positions $`X_i=d\mathbf r_i`$ use the tagged plane wave times products of bath waves summed over distinct bath indices. An interaction of a selected particle with an unselected one adds one bath index under the backward generator. Internal interactions preserve the number of indices. Two or more distinct bath indices have zero first activity coefficient, including with tagged initial factors inserted. Thus one must keep the free block and one bath index, with all transfers inside the latter. In particular, on the two-particle block the generator acting on $`e_{k,l}=\exp(i k\cdot X_0+i l\cdot X_1)`$ is

```math
 -(|k|^2+|l|^2)e_{k,l}
 +\sum_p (k-l)\cdot p\,v_p\,e_{k+p,l-p},                                \tag{19}
```

where $v_p$ are the periodic Fourier coefficients of $`\bar v(|X_0-X_1|-d)`$, with the potential periodized in the large box. This follows by differentiation, with the Fourier expansion understood in $L^2$. Missing from a diagonal free propagation is the whole transfer matrix in (19). Plane waves span the block. Solving its backward equation by the pair diffusion sums these transfers without a perturbation expansion in the potential. Multi-time expectations use consecutive propagations with observable insertions. The unwrapped displacement may equivalently be obtained by tracking the increments of the tagged diffusion. Formula (18) is a direct way to implement this block selection without interchanging infinite Fourier sums.

### Finite-dimensional identities

Let $`Y=X_0-X_1`$, $h=|Y|-d$, $n=Y/|Y|$, $F=-n\bar v'(h)$, and define

```math
 H=\bar v''(h)nn^\top+
  \frac{\bar v'(h)}{d+h}(I-nn^\top).
```

Gradients vanish in a neighborhood of the origin for large $d$. In infinite space, with an applied scaled tag drift $a(t)e$ for a fixed unit vector $e$, the tag increment $`U=X_0(t)-X_0(0)`$ and $Y$ satisfy

```math
 dU=\sqrt2\,dB_0+(F+a e)dt,\qquad
 dY=\sqrt2(dB_0-dB_1)+(2F+a e)dt
```

with independent standard vector Brownian motions. At zero bias let $J(t,s)$ solve $\partial_t J=-2H(t)J$, $J(s,s)=I$. Differentiating the pathwise integral equation gives
$\delta(e\cdot F(t))/\delta a(s)=-e^\top H(t)J(t,s)e$ for $`s<t`$.

Denote integration against $`(1+h_0/d)^{d-1}e^{-\beta_0\bar v(h_0)}dh_0`$ for $`h_0>-d`$, averaging the initial direction and zero-bias pair noise, by $`[\,\cdot\,]_d`$. This measure need not be normalized. The angular average replaces a quadratic form by its trace divided by $d$, canceling the remaining factor $d$ in (18). Define

```math
 D_d(t,s)=-[\mathrm{tr}(H(t)J(t,s))]_d,\qquad
 A_d(t,s)=[F(t)\cdot F(s)]_d .
```

For the component response to $a$ and covariance of $e\cdot U$, write the first coefficients as $`R_1,C_1`$ with a superscript $d$ here. The exact identities are

```math
\begin{aligned}
 R_1^d(t,s)&=\int_s^t D_d(u,s)\,du\quad(t>s),\\
 C_1^d(t,t')&=\int_0^t du\int_0^{t'}dv\,
 \left[A_d(u,v)+2\,1_{v<u}D_d(u,v)+2\,1_{u<v}D_d(v,u)\right].
\end{aligned}                                                            \tag{20}
```

The response is zero for $`t<s`$. For the covariance, expand the two increments. The pure Brownian term cancels against the subtraction in (18). For the cross terms shifting the drift of $\sqrt2 B_0$ by $a e$ differentiates expectations with score $`\int a\,e\cdot dB_0/\sqrt2`$ at zero bias. This follows first for step functions by translating Gaussian increments, then by $L^2$ approximation. Thus pairing $e\cdot F$ with $`\sqrt2\,e\cdot dB_0`$ gives twice its causal drift derivative. The means under the ensemble with the direction averaged vanish by symmetry.

We justify the thermodynamic limit first at fixed $d$. Couple the periodic pair and the free-space pair by the same Brownian paths with $Y_0$ in the centered fundamental cube. On bounded initial sets the path and its tangent agree up to exit from the region of agreement, with exit probability tending to zero. To contribute force or Hessian one must first reach the support. Before then the relative motion is free, and the closest periodic center to $Y_0$ is the origin. The supremum norm of the Brownian displacement must exceed $h_0$ if $`h_0>0`$. Its fixed- $d$ Gaussian tail is integrable against the radial volume, giving dominated convergence for the force and tangent expressions. The same reasoning works before taking angular traces.

### The gap and the three kernels

By Itô's formula the unbiased radial process solves

```math
 dh_d=2\left(\frac{d-1}{d+h_d}-\bar v'(h_d)\right)dt+2\,dW
 \quad\longrightarrow\quad
 dh=2(1-\bar v'(h))dt+2\,dW.                                           \tag{21}
```

For fixed $h_0$ and bounded time couple by the radial Brownian motion. Stop on leaving a fixed compact gap interval. Uniform drift convergence and a Lipschitz bound give uniform path convergence there by Gronwall. The limiting drift is bounded, so enlarging the interval removes the stopping by the Brownian supremum bound. Also $\sup_{t\le T}|Y(t)-Y(0)|/d\to0$ in probability from the vector equation and the Brownian maximal second moment $O(dT)$. Thus $n(t)$ stays close to $n(0)$.

Write $`[\,\cdot\,]`$ for the limiting integral with $`e^{h_0-\beta_0\bar v(h_0)}dh_0`$ and the process (21). Then

```math
 \begin{aligned}
 A(t,s)&=[\bar v'(h_t)\bar v'(h_s)],\\
 D(t,s)&=-[\bar v'(h_t)+\bar v''(h_t)
                  \exp(-2\int_s^t \bar v''(h_v)\,dv)] .
 \end{aligned}                                                           \tag{22}
```

To see the second limit, $H$ is close in operator norm to $\bar v''(h_t)n(0)n(0)^\top$, so the tangent is close to the identity on the orthogonal space and multiplies the initial radial direction by the displayed exponential. This follows by subtracting the tangent integral equations. In the trace keep the transverse part of $H$ itself. Its factor $1/(d+h_t)$ multiplies a transverse trace asymptotic to $d$, producing $\bar v'(h_t)$. The bounds $`\|J\|\le e^{2T\sup\|H\|}`$ and $`\|H\|_{\rm trace}\le C`$ hold uniformly because derivatives are supported in a fixed shell. For $`h_0<0`$ the weight is bounded by $e^{h_0/2}$. For $`h_0>0`$ it is at most $e^{h_0}$ and a hit by time $T$ requires that the initial radial projection of the free Brownian displacement reach $-h_0$. The probability is at most $2e^{-h_0^2/(8T)}$. These bounds justify all the gap and time integrations in (20)–(22).

Finally, at order zero in the target, $\Delta_r(t)=2t$ so the gap obeys (21). The coefficient kernels read

```math
 \kappa_1(t)=\tfrac12[\bar v''(h_t)+\bar v'(h_t)],\quad
 M_{C,1}=A/2,\quad
 M_{R,1}(t,s)=[\bar v''(h_t)e^{-2\int_s^t\bar v''(h_v)dv}\bar v''(h_s)]
 \quad(s<t).
```

Indeed the shift $\bar v'(h-P)$ in the gap drift gives a source $2\bar v''(h_s)$ in the tangent, with the retarded kernel taken strictly before observation. Direct integration gives
$`D(t,s)=-2\kappa_1(t)+2\int_s^t M_{R,1}(t,u)du`$.
Differentiating (20) after taking limits yields, with $`R_0(t,s)=1_{s<t}`$ and $C_0(t,t')=2\min(t,t')$,

```math
\begin{aligned}
 \partial_t R_1(t,s)&=-2\kappa_1(t)+2\int_s^t M_{R,1}(t,u)du\quad(t>s),\\
 \partial_t C_1(t,t')&=2R_1(t',t)-2\kappa_1(t)C_0(t,t')\\
 &\quad+2\int_0^t M_{R,1}(t,u)C_0(u,t')du+
             2\int_0^{t'} M_{C,1}(t,u)du .
\end{aligned}                                                            \tag{23}
```

These are exactly the coefficient equations of the source in this normalization. No time-translation invariance or fluctuation-dissipation relation was used. This identifies what the full two-particle block supplies for a quench, with no control on the higher activity coefficients at fixed nonzero $\mu$.

## 9. Interpretation and checks

The fixed-order density power alone is insufficient evidence for the proposed derivation. The joint limit here keeps the wavevector integrals and all ordinary levels, yet has a finite integrated relaxation time at every positive scaled wave number and an explicit positive tagged diffusion coefficient. The smooth-potential mismatch already occurs in an equal-time kernel. The result excludes derivations that preserve the specified diagonal equations and inputs in this limit. It leaves open the effect of leading corrections from the static projection, off-diagonal correlators, projected evolution, or a different microscopic hierarchy. No exact nonequilibrium closure, error bound replacing true liquid statics by the Mayer input, or solution of the full open problem is claimed.

The companion Python verifier checks the finite algebra, support inequalities, a family of exact resummation identities, the two independent friction comparisons, and a discrete version of the quench response identity. It includes deliberately false variants that must fail. The continuum estimates, limiting arguments and identification of the physical target are analytic parts of this proof, outside the scope of those checks.

