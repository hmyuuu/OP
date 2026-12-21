# Roadmap Target

**Collection** · [3D Ising](https://openrsi.foundation/openrsi-physics/ising-3d/)  
**Track and block** · Track 3B — Rotational invariance  
**Problem ID** · PC-10886 (event label for this unnumbered row)  
**Subproblem** · Quantify the directional error at finite scales for two-point functions, including the centered local energy.

## Roadmap checklist

- [x] **Framework and every input.** Use the zero-field, unit-bond nearest-neighbor Ising model on $\mathbb Z^3$, spins $\pm1$, free infinite-volume state, $0\le\beta\le\beta_c$, and a fixed cubic-invariant nonnegative linear combination of spin monomials. Inputs are lattice symmetries, correlation inequalities and reflection positivity derived in the proof, [subcritical exponential decay](https://doi.org/10.1007/s00220-015-2480-z) and standard analysis. The complex-angle method builds on [Qiu](https://arxiv.org/abs/2611.35889).
- [x] **A priori controllable error estimate.** Before comparison, for every $`0<\delta<1/6`$ the directional error at radius $R$ is at most $C_\delta R^{-\delta}$ in units of the box susceptibility divided by $R^3$. Constants may depend on the fixed observable and rounding tolerance. The rate comes from bounding the angular and radial truncations. It is a guaranteed exponent range, with no calibrated numerical prefactor.
- [x] **Non-MC and non-bootstrap compliance.** No Monte Carlo or bootstrap data, numerical critical coupling, critical exponent, fit or assumed continuum limit enters.
- [x] **Benchmark comparison and remaining open gap.** The comparison is with qualitative rotational invariance of two-point limits. The finite-scale bound covers the covariance sector. The argument does not establish rotation invariance of all higher moments or identify the optimal anisotropy exponent.

---

# [PC-10886] Solution: Power-law bounds on rotational anisotropy of spin and energy correlations (3D Ising Track 3B)

Huai-Ming Yu

## 1. Result and scope

Let $F_x$ be the translate to $x$ of a fixed local observable

```math
 F_0=c+\sum_{A} c_A \prod_{u\in A}\sigma_u,\qquad c_A\ge0,
```

where the sum is finite over nonempty finite subsets, and the coefficients are invariant under signed coordinate permutations about zero. Use the infinite-volume free state of the Ising model with weight proportional to $`\exp(\beta\sum_{\langle x,y\rangle}\sigma_x\sigma_y)`$, each bond counted once. The critical coupling is defined by onset of plus magnetization. Put

```math
 G(x)=\mathrm{Cov}_\beta(F_0,F_x),\qquad
 X_R=\sum_{|x|_\infty\le R}G(x),\qquad R\ge1 .
```

Use Euclidean norms unless a subscript indicates otherwise. Examples are the spin and the local bond energy $`\tfrac12\sum_{|u|=1}\sigma_x\sigma_{x+u}`$. The sign convention for energy has no effect on its covariance. For constant observables the covariance inequalities are immediate. We use normalized measures only for nonconstant observables, whose variance is positive by finite energy.

**Theorem.** Fix $`0<\delta<1/6`$ and $`A_0<\infty`$. For all $0\le\beta\le\beta_c$, $R\ge1$, and lattice points with $R\le |x|,|y|\le 2R$ and $\big||x|-|y|\big|\le A_0$,

```math
 |G(x)-G(y)|\le C_{\delta,F,A_0}\,R^{-\delta}\frac{X_R}{R^3}. \tag{1}
```

Thus one can round points on a rotated sphere to the nearest lattice sites, increasing the radius tolerance and changing the constant if necessary. For a Schwartz test $f$ on $\mathbb R^3$ and any orthogonal map $O$,

```math
 \left|\sum_x G(x)\,[f(Ox/R)-f(x/R)]\right|
 \le C_{\delta,F,f}\,R^{-\delta} X_R . \tag{2}
```

The constants are independent of temperature, radius and rotation. In particular every subsequential distributional limit of $`X_R^{-1}\sum_xG(x)\delta_{x/R}`$ is rotation invariant, even with temperature varying in the indicated interval. Equation (1) is an absolute estimate in susceptibility units. If the covariance is unusually small it does not assert a small relative error.

We prove first, for $`\beta<\beta_c`$ and the lattice structure factor $S(p)=\sum_x G(x)e^{ip\cdot x}$,

```math
 |S(p)-S(Op)|\le C_{\delta,F}\,|p|^\delta X_{1/|p|}
 \qquad(0<|p|\le c_0). \tag{3}
```

The argument retains the lattice dispersion. It uses the two mirror directions in [1, Section 4.2] at finite scale. The main issues are the polynomial from short layer distances, the imperfect agreement of two complex continuations and recovering pointwise information after radial averaging. We treat them in Sections 3, 5 and 6 respectively. All constants denoted by $C,c$ are independent of $\beta$ and $R$ and may change at each use. The proof uses no asymptotic form of $X_R$.

## 2. Positivity, summability and scale comparisons

In a finite free graph, write a current as a nonnegative integer on each edge with product weight $`\prod_e\beta^{n_e}/n_e!`$. Taylor expansion gives the spin moment on $A$ as the total weight with odd vertices $A$ divided by the sourceless weight. At a fixed sum of two currents, distinguish edge copies. Swapping the two colors along paths toggles endpoints in both source sets and preserves the sum. Thus the covariance of two monomials on disjoint sets $A,B$ is the weight of pairs with sources $(A\cup B,\varnothing)$ in which some component of the sum meets $B$ oddly, normalized by the squared sourceless weight. Indeed moving $B$ to the second current is possible exactly when every component meets $B$ evenly, by pairing within components. The argument also works with intersections using symmetric difference of sources.

This proves nonnegativity and, by differentiating spin moments in a coupling, monotonicity of those moments. In the disjoint case each odd component connects a mark $u\in A$ to a mark $v\in B$. Switch these two marks and drop the connection constraint. One factor is the spin correlation at $u,v$ and the other is at most one. This proves

```math
 0\le\mathrm{Cov}(\sigma_A,\sigma_B)
 \le\sum_{u\in A,v\in B}\langle\sigma_u\sigma_v\rangle .
```

The bounds pass to the free limit. By subcritical exponential decay [2, Theorem 2.1], $G$ decays exponentially for every fixed $`\beta<\beta_c`$. The free two-point function is bounded by the plus one, for example by increasing boundary fields via a ghost spin and the same monotonicity. No decay rate uniform near criticality is used. $S$ is nonnegative by positive definiteness, real, periodic with periods $2\pi$, and invariant under signed permutations.

For $L\ge1$, every translated cube of radius $L$ has $G$-sum at most $C X_L$. In fact take two lattice cubes of radius $\lfloor L/2\rfloor$ with centers differing by the desired shift. The covariance of their centered sums is at most the variance of one by Cauchy–Schwarz, which is bounded by its volume times $X_L$. Each difference in a cube of radius $\lfloor L/2\rfloor$ about the shift occurs with at least a fixed fraction of this volume. Use $G\ge0$ and a bounded covering, or $G(x)\le G(0)$ for $`L<2`$. In particular

```math
 X_T\le C\max(1,(T/L)^3) X_L,\qquad T,L\ge1 . \tag{4}
```

For $`0<r\le1`$, periodic integration against a periodized Gaussian gives

```math
 \int_{|u|\le c_1 r}S(p+u)\,du\le C_{c_1} r^3 X_{1/r}. \tag{5}
```

Indeed majorize the ball indicator by $`C_{c_1}\exp(-|u|^2/(2r^2))`$ on $\mathbb R^3$. Fourier integration bounds the result by $`C_{c_1}r^3\sum_xG(x)\exp(-r^2|x|^2/2)`$, and dyadic shells with (4) finish the estimate.

## 3. Transfer measures with a finite delay

Let $v$ be an axial vector $\pm e_i$ or a face diagonal $`\pm e_i\pm e_j`$, and $n=v/|v|$. For real $k\perp v$ put

```math
 A_l(k)=\sum_{x\cdot v=l}G(x)e^{ik\cdot x}.
```

These are real and even in $l$, by the site reflection $x\mapsto x-2(x\cdot v)v/|v|^2$ and inversion. In particular
$`S(k+sn)=\sum_l A_l(k)e^{ils/|v|}`$.

Choose an integer $m\ge1$ larger than every absolute projection $|u\cdot v|$ of a site in the support of $F_0$, for all these $v$. Set $d=2m$. The matrices

```math
 [A_{d+i+j}(k)]_{i,j\ge0},\qquad
 [A_{d+1+i+j}(k)]_{i,j\ge0}\quad\text{(the second for axial }v\text{)}
```

are positive semidefinite. Here are the details.

* The site mirror $x\cdot v=0$ separates the two open halves because a bond changes $x\cdot v$ by at most one. In a symmetric free box, conditional independence given mirror spins makes the expectation of a half-space polynomial times its conjugate reflection an expected square. For the axial mirror at $x\cdot v=-1/2$ expand each crossing weight as $`\cosh\beta(1+\tanh\beta\,\sigma_u\sigma_{u'})`$ with reflected endpoints. Each expansion term gives a nonnegative multiple of a squared modulus. Pass through symmetric exhaustions. The centered observable reflects to the centered observable at the reflected center by cubic symmetry.
* Use finite sums of the centered observables on layers $m+i$, with coefficients $e^{ik\cdot x}$ and arbitrary layer multipliers. Use translates of a common growing square in a lattice basis of $`\{x:x\cdot v=0\}`$, one translate per layer. Divide by the square's cardinality. For each fixed difference between a point and a reflected point with the required projected distance, the normalized pair count tends to one, since only a fixed translation of the square is lost. The phase is that of the difference because $k\perp v$. In the axial bond case the extra translation of the reflected point is parallel to $v$, producing the offset by one in the layer index. Absolute summability justifies the limit. This also handles odd diagonal layers without imposing a parity restriction on $k$.

Consequently

```math
 A_{d+j}(k)=\int_{-1}^{1}\lambda^j\,d\mu_k(\lambda),\qquad j\ge0, \tag{6}
```

for a positive measure supported in $[0,1]$ for axes. To see this directly, give monomials $t^i,t^j$ the displayed Hankel inner product and quotient by null vectors. Multiplication by $t$ preserves the null space by symmetry. For any polynomial $P$, $`\|t^jP\|^2`$ is bounded in $j$ by boundedness of $A_l$, and log convex by Cauchy–Schwarz. Thus $`\|tP\|\le\|P\|`$. This symmetric contraction is positive for axes by the shifted matrix. Apply the spectral theorem at the vector $1$. Exponential decay of the even moments puts the support in $[-\rho,\rho]$ for some $`\rho<1`$ at fixed subcritical temperature.

Write $c=\cos(s/|v|)$. Summing (6) with the Chebyshev polynomials $T_j(\cos t)=\cos(jt)$ gives a polynomial of degree $`<d`$ plus an integral,

```math
 S(k+sn)=P_k(c)+\int \frac{2[T_d(c)-\lambda T_{d-1}(c)]}{1-2\lambda c+\lambda^2}\,d\mu_k(\lambda). \tag{7}
```

The representation continues the line wherever the denominator stays nonzero on the support. At real nodes $`c_0,\ldots,c_d`$ in $[-1,1]$ the divided difference of order $d$ is

```math
 \int\frac{2^d(1-\lambda^2)}{\prod_{j=0}^d(1-2\lambda c_j+\lambda^2)}\,d\mu_k(\lambda)\ \ge0. \tag{8}
```

For $\lambda\ne0$, divide the numerator at the pole $(\lambda+\lambda^{-1})/2$ to obtain remainder $\lambda^{-d}(1-\lambda^2)$ and use the divided difference of a reciprocal linear function. The case $\lambda=0$ follows directly or by continuity. This calculation removes the entire short-distance polynomial even for observables with overlapping supports.

We record precisely the interpolation consequence. Suppose the real nodes have pairwise spacings at least $`c_*D`$ and distances from a complex target $c'$ at most $`C_*D`$. If

```math
 \sup_{\lambda\in\mathrm{supp}\mu_k}
 \left|\frac{1-2\lambda c_d+\lambda^2}{1-2\lambda c'+\lambda^2}\right|\le M ,
```

then $|S|$ at $c'$ is at most $C(1+M)\max_j S$ at the nodes. Indeed the interpolating polynomial at the first $d$ nodes has this bound without $M$. The remainder is $`\prod_{j<d}(c'-c_j)`$ times the divided difference with last node replaced by $c'$. By positivity in (8) the latter has modulus bounded by $M$ times the original divided difference, itself bounded by $CD^{-d}\max_j S$ from the Lagrange formula. Coincident targets follow by continuity. Constants depend on $`d,c_*,C_*`$.

For small $r$, choose real line parameters in $d+1$ separated subintervals of lengths comparable to $r$ inside $[r,2r]$. Then $D=r^2$ works. More generally any fixed compact interval of positive multiples of $r$ with nonempty interior, or its negative, works with adapted constants. For a complex line parameter $s$ with

```math
 c_*r\le |s|\le C_*r,\qquad \mathrm{Re}s\ne0,
```

we may take $M\le C |s|/|\mathrm{Re}s|$. For $\lambda\le1/2$ the denominator is bounded away from zero for small $s$. Otherwise use

```math
 1-2\lambda\cos(s/|v|)+\lambda^2
 =(1-\lambda)^2+4\lambda\sin^2(s/(2|v|)).
```

For nonnegative $a,b$, $|a+bz^2|\ge (a+b|z|^2)|\mathrm{Re}z|/|z|$ by squaring. The sine is comparable to its argument in modulus and its real part is comparable in absolute value to the real part of that argument. This proves the claim. These estimates control analytic continuation without any lower bound on a spectral gap.

## 4. Uniform real and complex estimates

We spell out how the real node values are bounded to avoid assuming a uniform bound on the full susceptibility. For $r=|p|$ small, choose a coordinate $i$ of largest absolute value. Three independent normals are available, namely $e_i$ and the normalized $`e_i\pm e_j`$ for the other two indices, with signs maximizing absolute projection. Each has $|p\cdot n|\ge r/\sqrt6$. This persists with a smaller fixed constant throughout a small multiple of the radius $r$ about $p$.

At any point in this neighborhood interpolate along the first of these normals. Place the separated nodes within a much smaller fixed multiple of $r$ of the point's line parameter, keeping that parameter comparable in modulus to $r$. The real bound of Section 3, integrated with one uniform node in each subinterval, bounds the central value by $C/r$ times an integral of $S$ along that short segment. Repeat in the other two directions, keeping all intermediate points in the initial neighborhood. One can use a common centered interval $[-cr,cr]$ for each displacement and enlarge each positive integral to it. Only finitely many triples occur and all their absolute determinants are bounded below. Equation (5) now gives

```math
 0\le S(p)\le C X_{1/|p|}\qquad(0<|p|\le c_2). \tag{9}
```

The same argument works on compact subsets of the frequency torus away from zero with right side $C G(0)$. Here use representatives $p_i\in[-\pi,\pi]$. For each nonzero coordinate take its axis, where only $\cos s=1$ is dangerous because the transfer spectrum is nonnegative. For each zero coordinate $j$ choose the diagonal with one fixed nonzero coordinate $i$, so $`(p_i+p_j)/2`$ is neither zero nor a multiple of $\pi$. These directions span. For axial parameters equal to $\pm\pi$ the cosine derivative vanishes, but the interpolation nodes can be put in a small nearby interval where it is nonzero. The target denominators remain separated from zero even on a fixed complex neighborhood. On a small neighborhood of each $p$ the averaged interpolation thus works with fixed positive segment lengths and node spacings, and $\int_{\mathbb T^3} S=(2\pi)^3G(0)$. Take a finite covering. For the complex estimates, first obtain the real bound in this way and then apply interpolation again with nodes held within a compact set away from zero.

Combining (9) with Section 3, for a normal $n$ in the allowed list, real $k\perp n$ and complex $s$ with $`0<|s|`$, $`|\mathrm{Re}s|>0`$ and $|k|+2|s|$ sufficiently small, we have

```math
 |S(k+sn)|\le C\frac{|s|}{|\mathrm{Re}s|}\,
 X_{1/(|k|+|s|)} . \tag{10}
```

Take nodes of size $|s|$ and use (4). Reducing all small cutoffs by fixed factors is harmless. The continuation is measurable in real transverse variables, for example by (6)–(7) and polynomial approximation on the common compact spectral interval at fixed $\beta$.

Two consequences will be useful.

1. On an annulus of radius $r\ll1$, in every allowed direction with $|p\cdot n|\ge cr$, derivatives of order $l$ in that direction satisfy $`|\partial_n^l S(p)|\le C_{c,l} r^{-l} X_{1/r}`$ by the Cauchy estimate. In particular the gradient obeys that estimate with $l=1$ by the spanning triples. On the compact region away from zero the analogous estimates with $G(0)$ and fixed directions in each patch follow by the preceding interpolation.
2. For a real nonzero coordinate of size $s_0$ we may multiply that coordinate by $e^{i\phi}$ for $`|\phi|\le\rho<\pi/2`$, holding the others real. The cost in (10) is bounded by $C_\rho$ even when $s_0$ is much smaller than the largest coordinate. Only **one** coordinate will be complexified at a time.

## 5. Complex angle with a finite lattice cutoff

Fix a horizontal radius $`r>0`$, spectator frequency $z\in\mathbb R$ and $`p_*=\sqrt{r^2+z^2}`$ sufficiently small. Normalize by $`X=X_{1/p_*}`$. Write $e(\theta)=(\cos\theta,\sin\theta,0)$. The case $r=0$ requires no comparison. Choose a small constant $`b_0>0`$ within the range of (10), and a smooth cutoff $\psi$ on $`[0,\infty)`$ equal to one through $b_0/2$ and zero from $b_0$ onwards, with $0\le\psi\le1$. We may reduce the common upper bound on $`p_*`$ throughout. Define the radial Fourier integral

```math
 H_\theta(t)= e^{5t-e^t}\psi(r e^t)^2\frac{S(r e^t e(\theta)+ze_3)}X,\qquad
 \Psi_\tau(\theta)=\int_{\mathbb R} e^{-i\tau t}H_\theta(t)\,dt .
```

For real $\theta$ this is $\pi/2$ periodic. By (4), (9) and the gradient estimate, both $|\Psi_\tau|$ and $`|\partial_\theta\Psi_\tau|`$ are bounded independently of $\tau,r,z$ since the normalized structure factor and its angular derivative cost at most $C(1+e^{-3t})$.

**Angular estimate.** For every $`0<\gamma<1/2`$,

```math
 |\Psi_\tau(\theta)-\Psi_\tau(\theta')|
 \le C_\gamma r^\gamma e^{\pi|\tau|/2} \tag{11}
```

for all real angles. We give the details because the continuum proof has exact agreement of charts, which is lost on the lattice.

Take an axis or diagonal of horizontal angle $\alpha\in(\pi/4)\mathbb Z$ as normal $n$, with $e=e(\alpha+\pi/2)$. On a strip $`0<\mathrm{Re}u<\pi/2`$ with $u=\theta-\alpha$, put $s=\sin u$. These strips over all $\alpha$ suffice. For real $u$ change radial variable to $b=r e^t s$. Cut off the transverse parameter $b$ and continue the resulting modified integral.

```math
 \mathcal A_\alpha(\theta)=\int_0^{b_0}
 \left(\frac b{r s}\right)^{5-i\tau}\exp\left(-\frac b{r s}\right)
 \frac{S(b\cot u\, n+b e+ze_3)}X\,\frac{db}b . \tag{12}
```

The power uses the principal logarithm since $`\mathrm{Re}s>0`$. Fix a small $`\varepsilon>0`$. Work on the closed inner strips $\varepsilon\le\mathrm{Re}u\le\pi/2-\varepsilon$, choosing $b_0$ sufficiently small depending on $\varepsilon$. Here $|\cot u|$ is bounded above and below, $|s|\asymp_\varepsilon e^{|\mathrm{Im}u|}$, $\mathrm{Re}(1/s)\ge c_\varepsilon/|s|$ and

```math
 \frac{|\cot u|}{|\mathrm{Re}\cot u|}
 \le C_\varepsilon e^{2|\mathrm{Im}u|}.
```

Indeed $\cot(x+iy)=(\sin 2x-i\sinh 2y)/(\cosh 2y-\cos 2x)$. By (10) and (4), the normalized structure factor costs at most $C_\varepsilon e^{2|y|}(1+(r/b)^3)$, uniformly in the spectator. Substituting $b/(r|s|)$ in the majorant gives holomorphy on the interior and

```math
 |\mathcal A_\alpha|\le C_\varepsilon e^{\pi|\tau|/2+2|y|}. \tag{13}
```

On the real part of the inner strip $\mathcal A_\alpha$ differs from $\Psi_\tau$ by at most $`C_\varepsilon e^{-c_\varepsilon/r}`$, since disagreement requires $e^t\ge b_0/(2r)$ and the radial range still satisfies $r e^t\le b_0/\sin\varepsilon$. This is the reason for the exponential radial weight.

**Propagation across an overlap.** Neighboring inner strips overlap in width $W=\pi/4-2\varepsilon$. In the rectangle of this width, height $Y+1$, based on the real interval of overlap, divide their difference by $M=C_\varepsilon\exp(\pi|\tau|/2+2(Y+1))$ chosen so the modulus is at most one. On its base the normalized modulus is at most $e^{-c/r}$ for small $r$. With local horizontal coordinate $0\le x\le W$ the harmonic function

```math
 V(x,y)=\sin(\pi x/W)\frac{\sinh(\pi(Y+1-y)/W)}{\sinh(\pi(Y+1)/W)}
```

vanishes on the other three sides and is between zero and one on the base. Comparing the log modulus with $-cV/r$ shows that on the central vertical seam $x=W/2$, $0\le y\le Y$, the difference is bounded by

```math
 M \exp(-c' e^{-\kappa Y}/r),\qquad \kappa=\pi/W. \tag{14}
```

The reflected lower rectangle gives the same bound. This estimate holds also at zeros of the difference by the subharmonic maximum principle.

Choose $\eta$ with $`\gamma/2<\eta<1/4`$, then $\varepsilon$ small enough that $`\kappa\eta<1`$, and take $Y=\eta\log(1/r)$. The right side of (14) is $O_N(e^{\pi|\tau|/2}r^N)$ for every fixed $N$. Use the eight seams at equal spacing $\pi/4$, each halfway through an overlap, and on each intervening segment use the chart containing that entire segment. For each nonzero angular frequency $m\in4\mathbb Z$, integrate $\Psi_\tau(\theta)e^{-im\theta}$ on a period partitioned at the seams. Replace each piece by its chart, then shift to imaginary height $-\mathrm{sign}(m)Y$. The chart differences on the vertical sides are controlled by (14). At the ends of a full $2\pi$ period the translated charts repeat. The horizontal segments cost at most $C_\varepsilon e^{\pi|\tau|/2}e^{-(|m|-2)Y}$. Thus the absolute Fourier coefficient is bounded by

```math
 C_N e^{\pi|\tau|/2}\left(r^{\eta(|m|-2)}+r^N\right).
```

Sum up to $|m|\le r^{-2}$, taking $N=4$. For the remaining modes the absolute sum is $O(r)$ by Cauchy–Schwarz and Parseval on the uniformly bounded angular derivative. The constant coefficient cancels in a difference, and the first possible frequency is four. This proves (11).

## 6. Removing the radial weight

For each $`0<\rho<\pi/2`$, we claim the following tail estimate uniformly for $T\ge1$ and every fixed positive integer $N$.

```math
 \int_{|\tau|>T}|\Psi_\tau(\theta)|\,d\tau
 \le C_\rho(1+T)e^{-\rho T/2}+ C_{\rho,N}r^N . \tag{15}
```

We prove it by lifting the diagonal $t\mapsto(t,t)$ to two real log coordinates. This avoids requiring joint analytic continuation of the lattice structure factor. By the square symmetries take $a=|\cos\theta|\ge1/\sqrt2$, $b=|\sin\theta|$, interchanging coordinates if necessary. Put

```math
 K(u,v)=e^{4u+v-(e^u+e^v)/2}\psi(r e^u)\psi(r e^v)
 \frac{S(ra e^u,rb e^v,z)}X .
```

Then $K(t,t)=H_\theta(t)$. When shifting just one variable vertically by at most $\rho$, leave its cutoff aside. By (10) and (4) the normalized structure factor is bounded by $C_\rho(1+e^{-3u})$ in terms of the original real $u$, because $|z|+ra e^u$ controls $`p_*\min(1,e^u)`$ from below. If $b=0$, the dependence of $S$ on $v$ is constant. The remaining analytic factors times the structure factor are bounded by

```math
 C_\rho e^{4u+v}(1+e^{-3u})\exp[-c_\rho(e^u+e^v)] . \tag{16}
```

This bound is integrable and uniform up to a fixed enlargement of the real support in each variable, by choosing $b_0$ small enough. Cauchy estimates on fixed disks in one log coordinate, and ordinary differentiation of the smooth cutoffs, give uniform $L^1$ bounds on every pure derivative of $K$ in either variable.

Let $\widehat K(\xi,\nu)$ use the exponential $e^{-i(\xi u+\nu v)}$, and $L=\max(|\xi|,|\nu|)$. Shifting the variable corresponding to $L$ towards decay gives

```math
 |\widehat K|\le C_\rho e^{-\rho L}+C_\rho e^{-c_\rho/r},
 \qquad |\widehat K|\le C_j(1+L)^{-j}\quad(j\ge1). \tag{17}
```

For the first estimate in the shifted variable replace its cutoff on the real line by the indicator through $\log(b_0/r)$. The cost is exponentially small by (16). Shift that half-line by the rectangular contour. Its right edge is exponentially small by the same bound, its left edge vanishes at $-\infty$, and the Fourier exponential on the shifted horizontal segment has modulus $e^{-\rho L}$. The other cutoff stays real. The second estimate is integration by parts in the larger frequency.

By integrable Fourier inversion the transform of the diagonal restriction is
$`\Psi_\tau=(2\pi)^{-1}\int\widehat K(\xi,\tau-\xi)\,d\xi`$ almost everywhere. This follows also by testing the inverse transform against a Schwartz function of $t$. Hence the left side of (15) is bounded by the double integral of $|\widehat K|/(2\pi)$ on $`L>T/2`$. Use the first estimate of (17) up to $L=r^{-1}$ and the second beyond this with $`j>N+2`$. Integration of the exponential and the area bound $4r^{-2}$ for the constant error give (15).

Balance the two errors by taking

```math
 T=\frac{2\gamma}{\pi+\rho}\log(1/r).
```

For sufficiently small $r$ this is at least one. Fourier inversion at $t=0$ in (11), (15) and $`H_\theta(0)=e^{-1}S(r e(\theta)+ze_3)/X`$ now give

```math
 \frac{|S(r e(\theta)+ze_3)-S(r e(\theta')+ze_3)|}X
 \le C_{\rho,\gamma}(1+\log(1/r))\,r^{\gamma\rho/(\pi+\rho)} . \tag{18}
```

The exponent approaches $1/6$ from below as $\gamma\uparrow1/2$ and $\rho\uparrow\pi/2$. Choose the exponent strictly above the desired $\delta$, absorbing the logarithm. Since $`r\le p_*`$, every coordinate-plane rotation costs at most $`C p_*^\delta X_{1/p_*}`$. Every orthogonal map in three dimensions is a product of a bounded number of coordinate-plane rotations and possibly a coordinate reflection. The total frequency length is unchanged throughout. This proves (3).

## 7. Inversion, rounding and the critical temperature

We first bound the high-frequency part in the lattice inversion formula

```math
 G(x)=\frac1{(2\pi)^3}\int_{\mathbb T^3}e^{-ip\cdot x}S(p)\,dp.
```

Take a fixed smooth radial cutoff $\zeta$ equal to one on the unit ball and zero outside the ball of radius two. For $1/R\le P\ll1$ and $|x|\ge R$ the inverse integral with multiplier $1-\zeta(p/P)$ has absolute value at most

```math
 C_j X_R R^{-3}(RP)^{3-j}\qquad(j>3). \tag{19}
```

To see this, partition into dyadic annuli of radii $q\gtrsim P$ up to a fixed small radius, and a fixed compact part outside. On each small annulus use a smooth finite partition into the patches of Section 4, scaled from the unit annulus, so the cutoffs have derivatives of order $l$ bounded by $C_l q^{-l}$. Each patch has three spanning normals with the projection lower bounds there. At least one of these has $|x\cdot n|\ge c|x|$. Integrate by parts $j$ times in that direction only. By the pure derivative estimates the bound on that patch is
$`C_j q^3 X_{1/q}(qR)^{-j}`$. Use $`X_{1/q}\le C X_R`$ by (4) and sum geometrically. On the compact region use the spanning normals there and the same calculation with $q=1$. Smoothness and periodicity prevent boundary terms, since $x$ is a lattice point. This proves (19).

Choose $`\delta<d_0<1/6`$ and use (3) with exponent $d_0$. For $\big||x|-|y|\big|\le A_0$, rotate the low-frequency integral for $y$ to align its position vector with $x$. The cutoff is supported in a Euclidean ball inside a fundamental cube. The change of the structure factor costs at most

```math
 C\int_0^{2P} q^{2+d_0} X_{1/q}\,dq
 \le C X_R R^{-3}\big[R^{-d_0}+R^3 P^{3+d_0}\big]. \tag{20}
```

For $`q<1/R`$ use (4) with the factor $(Rq)^{-3}$, which is integrable here thanks to $`d_0>0`$. For $q\ge1/R$ use monotonicity of the mass. The remaining change of phase costs at most $A_0 q$ pointwise before multiplication by $S$. By (9) it satisfies the same estimate with exponent one. Choose $P=R^{-1+\epsilon}$ where

```math
 0<\epsilon<\frac{d_0-\delta}{3+d_0},
 \qquad j>3+\delta/\epsilon .
```

Both (19) and (20) are then at most $C X_R R^{-3-\delta}$. This gives (1) for large $R$. The bounded range of $R$ is absorbed using $G(x)\le G(0)\le X_R$. The same proof works for distances in any fixed compact subinterval of $(0,\infty)$ times $R$, with the corresponding change of constant.

For (2), use Fourier inversion of $f$ on $\mathbb R^3$. Since $G$ is absolutely summable for $`\beta<\beta_c`$, the two sums differ by the integral of $\widehat f(k)$ against the difference of $S$ at $k/R$ and its rotation, up to the factor $(2\pi)^{-3}$. For $|k|\le c_0 R$, (3) and (4) bound this difference off zero by

```math
 C R^{-\delta} X_R |k|^\delta\max(1,|k|^{-3}),
```

integrable after multiplication by $|\widehat f(k)|$. Outside that ball, tile by rotated or unrotated frequency periods separately. The integral of each nonnegative structure factor over a period is $(2\pi R)^3 G(0)$. Rapid decay of $\widehat f$ makes the sum $O_N(R^{-N}G(0))$ for every $N$ by taking sufficiently many seminorms. This proves (2).

To include $\beta_c$, every free spin monomial moment increases to its value there as $\beta\uparrow\beta_c$. Indeed it is the supremum over free boxes of continuous nondecreasing moments by Section 2. Each finite linear combination, product and difference used in $G$ therefore converges. For fixed $R$ the sums in (2) converge by dominated convergence since the observable is bounded and $f$ is Schwartz. Thus (1) and (2) hold at criticality with exactly the same constants. No pointwise Fourier density at criticality is needed. The growth bound (4) also makes the normalized positive measures locally bounded with at most cubic mass growth, hence subsequentially compact against Schwartz tests. Their limits satisfy (2) with zero right side after normalization and passage to infinity.

For the spin field, (2) applies in particular to the covariance of a field smeared at scale $R$. To see this explicitly, use the normalization $(R^3 X_R)^{-1/2}$ for the lattice sums. The inner Riemann sum for test functions $f,g$ differs from $`\int f(u)g(u+w)\,du`$ by at most $C_N R^{-1}(1+|w|)^{-N}$ uniformly in the relative displacement $w$. Compare on each mesh cell by the first derivatives and use rapid decay of both factors. Summing this error with $G(x)/X_R$ at $w=x/R$ costs $O(R^{-1})$ by (4). The integral of the translated product rotates as a single Schwartz test. Thus simultaneous rotation of both test functions changes the normalized covariance by $O(R^{-\delta})$. This conclusion also applies to the centered local energy with its own $X_R$.

## 8. A priori exponent budget and comparison

The free parameters above may be fixed without any correlation data. As an explicit example use

```math
 \varepsilon=\pi/512,\quad \eta=15/64,\quad \gamma=9/20,\quad
 \rho=15\pi/32,\quad d_0=7/50,\quad
 \epsilon=1/320,\quad j=48 .
```

Here $\varepsilon$ is the strip margin and $\epsilon$ sets the spatial frequency cutoff. The overlap costs $`\kappa\eta=20/21<1`$. The balanced radial exponent is $`27/188>7/50`$. The high-frequency exponent is $\epsilon(j-3)=9/64$ and the low-frequency exponent is $7/50-(3+7/50)/320$. Both exceed $1/8$. Thus these explicit choices prove (1) and (2) with $\delta=1/8$. Optimizing by the open choices already given yields every $`\delta<1/6`$. No bound at the endpoint follows by simply taking the limit of the constants.

An explicit family certifies the open range. For any integer $N\ge13$ choose

```math
 \delta=\tfrac16-\tfrac2N,\quad d_0=\tfrac16-\tfrac1N,\quad
 \varepsilon=\frac{\pi}{16N},\quad
 \eta=\frac{N-1}{4N},\quad
 \gamma=\frac{N-2}{2N},\quad
 \rho=\frac{(N-1)\pi}{2N},\quad
 \epsilon=\frac1{4N},\quad j=N+3.
```

The overlap product is $(2N-2)/(2N-1)$, the radial exponent exceeds $d_0$ by $`5/[3(3N-1)]`$, the low-frequency exponent exceeds $\delta$ by $(1-d_0)/(4N)$, and the high-frequency exponent is $1/4$. These strictly positive margins avoid any appeal to an endpoint bound. For any smaller positive target exponent choose $N$ large enough that $1/6-2/N$ exceeds it.

**Comparison after fixing the rate.** Qiu [1, Theorem 4.3] already proves rotation invariance of limiting two-point functions. That argument uses an exact identity of angular charts for the continuum line representation. Here (12) works on the lattice and the chart discrepancy must be propagated through a rectangle whose height grows with scale. The delay in (6) also accommodates local energy observables that can cross a mirror. As a separate comparison, [3, Theorem D] proposes rotation invariance of subsequential laws including higher moments. We do not rely on that proposal. No priority claim is needed for the estimate above.

**Why delay matters.** Even in the independent-spin case take $`F_x=\sum_{|e|=1}\sigma_{x+e}`$. At zero transverse frequency its axial layer sums are the autocorrelation of $(1,4,1)$, giving $A_0=18$, $A_1=8$, $A_2=1$ and $A_l=0$ for $`l>2`$. The undelayed two-by-two Hankel determinant is $-46$. Shifting past the support resolves this problem. The verifier checks this example separately from ordinary half-space positivity.

For a check on the scale of the estimate, the elementary lattice Green kernel with symbol $`[m^2+2\sum_i(1-\cos p_i)]^{-1}`$ has a nonzero directional correction of relative order $|p|^2$ at $m=0$. Indeed along a coordinate axis the denominator is $r^2-r^4/12+O(r^6)$, whereas along a face diagonal it is $r^2-r^4/24+O(r^6)$. This separate analytic example illustrates why exact rotation at a fixed lattice scale would be too strong. It supplies no input for the Ising estimate.

**Limitations.** This is a proof of a quantitative covariance statement, pending expert review. A rotation-invariant covariance does not identify the law of a non-Gaussian field. Uniform estimates on three or more insertions, optimal rates, critical exponents and uniqueness of the scaling law remain outside the proof. There is no numerical prediction of a critical datum.

## Sources

1. Z. Qiu, [Universal rotational invariance of two-point functions in cubic lattice models: Ising, Potts and O(N)](https://arxiv.org/abs/2611.35889), particularly Sections 2, 4 and 6. [Archived formalization](https://doi.org/10.5281/zenodo.24557203).
2. H. Duminil-Copin and V. Tassion, [A new proof of the sharpness of the phase transition for Bernoulli percolation and the Ising model](https://doi.org/10.1007/s00220-015-2480-z), [arXiv:1502.03050](https://arxiv.org/abs/1502.03050), Theorem 2.1.
3. G. Wang, [Strict infrared decay, non-Gaussianity and rotational invariance in the critical three-dimensional Ising model](https://hexagonmath.org/2612.02303v2), version 2, Theorem D. Comparison only.

