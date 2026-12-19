# PC-90371 · What can oscillate in a minimizing stray field?

**Partial result.** The coefficient for the full trace remains open here. We prove a finite, unscaled cross-field limit for every fixed interior cut, including a planar tangent theorem for individual ordered pairs of branches. We also prove a rigidity and nonconcentration theorem for the distribution of branch shapes at shrinking cuts. The two results give a quantitative reduction of the entire possible oscillation to averages over those shapes.

## 1. Results and scope

Use the half-space problem of [Cosenza, Goldman and Otto, (1.1)–(1.2) and §2.3](https://arxiv.org/pdf/2605.11834v1) with the conventions of PC-90371. Thus a probability curve with finite second moments is continuous in quadratic Wasserstein distance, atomic at almost every positive depth, and solves the continuity equation with velocity $v$. We minimize

```math
 \int_0^\infty (p(s)-1+k(s))\,ds+B(\sigma),\qquad
 p=\sum\sqrt{m_i},\quad k=\int |v|^2\,d\mu_s,\quad
 B(\nu,\omega)=\iint V(x-y)\,d\nu(x)d\omega(y),
 \qquad V(x)=|x|^{-1}.
```

Here $B(\nu)=B(\nu,\nu)$ and $\sigma=\mu_0$ has barycenter zero. We can translate any whole competitor to restore centering. Write

```math
 D=8/5,\quad \beta=2-D=2/5,\quad
 P_a(z)=\frac{a}{2\pi(a^2+|z|^2)^{3/2}},\quad
 J_{\nu,\omega}(a)=\iint P_a(x-y)\,d\nu(x)d\omega(y),
 \qquad H(h)=h^\beta J_{\sigma,\sigma}(2h).
```

By the Poisson semigroup, $H$ is exactly the quantity asked about. Polar integration gives unit mass and direct differentiation gives harmonicity of $P_a$. Taking horizontal Fourier transforms in the harmonic equation with initial value 1 and bounded solution gives $e^{-2\pi a|\xi|}$, proving the semigroup identity. Also $`V=2\pi\int_0^\infty P_a\,da`$, so $`P_a*V=(a^2+|\cdot|^2)^{-1/2}`$.

At a cut of depth $t$ let $\nu_i$ be the surface measure of paths arriving at atom $i$. We justify this description in §2. Set $R=t^{5/7}$, so $t=R^{7/5}$. All constants below may depend on the minimizer. The results hold at every sufficiently small positive cut, for any minimizing path representation.

**Theorem A (cross interactions).** For $i\ne j$ let $\eta_{ij}$ be the image of $`\nu_i\otimes\nu_j`$ by $(x,y)\mapsto x-y$. There are finite numbers $`c_{ij}=c_{ji}\ge0`$ such that, at a fixed cut,

```math
 r^{-2}\eta_{ij}(r\,\cdot)\ \longrightarrow\ c_{ij}\,\mathcal L^2
 \quad\text{vaguely},\qquad
 \lim_{a\downarrow0}J_{\nu_i,\nu_j}(a)=c_{ij}.                    \tag{1}
```

In particular the sharp disk count is $\pi c_{ij}r^2+o(r^2)$, allowing $c_{ij}=0$. Uniformly in small cuts, with $`J_\times=\sum_{i\ne j}J_{\nu_i,\nu_j}`$,

```math
 \sup_{a>0} J_\times(a)+\mathrm{Var}_{(0,\infty)}J_\times
 \le C R^{-\beta},\qquad
 \sum_{i\ne j}\eta_{ij}(B_r)\le C r^2 R^{-\beta}.             \tag{2}
```

The variation is total variation in height. The overlap of one branch support with the other supports has upper box dimension at most $2D-2=6/5$. In fact for $`K_{ij}=\mathrm{supp}\nu_i\cap\mathrm{supp}\nu_j`$,

```math
                 c_{ij}\asymp\mathcal H^{6/5}(K_{ij}).
```

The comparison includes simultaneous vanishing. A localized version is proved at the end of §3. These estimates improve the $O(r^D)$ and $O(a^{-\beta})$ bounds for pairs in different branches. The dependence $R^{-\beta}$ in the uniform field estimate is sharp.

**Theorem B (no concentration on repeated shapes).** Let $`m_i=\nu_i(\mathbb R^2)`$ and $b_i$ be its barycenter. For a length $l$ define the centered rescaling

```math
 S_l\nu_i=l^{-D}[x\mapsto(x-b_i)/l]_\#\nu_i .
```

Shapes are taken up to orthogonal transformations, including reflections. At the common length $R$ set

```math
 \mathcal Q_R=\sum_i m_i\,\delta_{[S_R\nu_i]}.
```

Every weak limit of $\mathcal Q_R$ as $R\downarrow0$ is nonatomic. There is also a version that forgets each branch's size. Choose a depth uniformly in $[t,2t]$, then choose an atom there with probability its mass. Every limiting law of $`[S_{m_i^{1/D}}\nu_i]`$ in this experiment is nonatomic. The depth average in this second assertion is important to our proof.

More precisely, in a pointed limit one centered branch determines the entire surrounding rescaled trace, provided the compared branches have the same scaled cut time. The proof uses transfer of the whole incoming family between cuts and unique continuation of an exterior potential.

**Consequence for the coefficient.** On the compact shape space used below let

```math
 \Phi_A([\nu])=A^{-\beta}\frac{J_{\nu,\nu}(2/A)}{\nu(\mathbb R^2)},\qquad A\ge1.
```

If $\mathcal K$ is the set of subsequential limits of $\mathcal Q_R$, then

```math
 \left|\mathrm{osc}_{h\downarrow0}H(h)
 -\left(\max_{Q\in\mathcal K}\int\Phi_A\,dQ
        -\min_{Q\in\mathcal K}\int\Phi_A\,dQ\right)\right|
 \le C A^{-2/5}.                                                   \tag{3}
```

Here oscillation means limsup minus liminf. In particular a unique limiting law suffices, with no rate assumption. More strongly, convergence of the shape laws on **any one sequence** of cuts determines the whole limiting profile of the field and sharp pair counts at all fixed multiples of those scales, by (16) below. We do not prove uniqueness or that the range in (3) shrinks to zero.

**Theorem C (arbitrarily thin annuli).** The distance distribution $`F(r)=(\sigma\otimes\sigma)\{|x-y|\le r\}`$ has a continuous density $F'$ on $(0,\infty)$. The functions $a\mapsto r^{1-D}F'(ar)$ are bounded in $C^{0,1/10}([1/2,2])$ uniformly as $r\downarrow0$. Convergence of $H$ is equivalent to convergence of $r^{1-D}F'(r)$, or equivalently to convergence to a constant of the normalized counts (19) for every choice of shrinking relative widths. Moreover the normalized density coming from pairs in different branches at scale $R$ is $O((r/R)^{2/55})$ for $`0<r\le R`$. The regularity assertion and equivalence use just the mass law. The cross estimate uses minimality.

**Comparison.** [Cosenza–Goldman–Otto, Theorems 1.1 and 1.4](https://arxiv.org/pdf/2605.11834v1) give existence and a conditional dimension bound. [De Philippis–Goldman–Ruffini, Corollary 1.2](https://arxiv.org/pdf/2304.12715v1) concerns dimension under a layer bound in the plate. The [pinned proof for review by Zhang and Cui, §§2–8](https://github.com/DelicateNorman/branching-stray-field/blob/5ceda27add6c22c3686d82380ce06223a8165c20/proof.md) supplies the two-sided mass estimates, branch scaling, field bounds, pair criterion and a nonminimizing example. We give the needed half-space estimates below with credit to their argument. Our additions concern cross interactions, rigidity, shape laws and (3). They do not settle the periodic problem or exclude a trace merely because it has a self-similar description unrelated to the actual minimizing cuts.

## 2. Preliminaries for every minimizer

This section establishes the estimates used later, following the proposal's random continuation and mass comparisons. We include details so that the results do not presume acceptance of that proposal.

### Paths and separation

A finite-action solution has a probability law on continuous paths $X$ with the given marginals and expected action at most $\int k$. Here is a construction. On a finite time interval project the measure and flux periodically onto a square torus of side $L$. The equation survives by testing with cutoff periodic functions and letting the cutoff radius grow, using integrability of flux. Extend to the endpoints by continuity. Smooth both in space with a smooth probability kernel supported in radius $1/L$, multiply by $1-1/L$ and add uniform mass $1/L$ with zero flux. The new flux divided by the density is smooth in space with integrable bounds on each spatial derivative for fixed $L$, since the density has a positive lower bound. Its flow transports the initial law to the smoothed marginals. Indeed the integral equation for the flow has existence and uniqueness by successive approximation on intervals of small integrated Lipschitz bound. Testing the continuity equation with a smooth terminal function transported backwards by the flow gives uniqueness of the marginals. Such tests are absolutely continuous in time with integrable $C^1$ time derivative and follow by time smoothing. Conditional Jensen under projection, convolution and mixing bounds the expected action by the original action.

Lift the paths continuously from initial representatives in the centered square. Take $L$ and the time horizon to infinity, extending paths constantly past the horizon. The lifted initial laws are tight since the added uniform mass tends to zero. Action bounds and Cauchy–Schwarz give tightness on locally uniform path space by Arzelà–Ascoli. At each fixed time the lifted positions are tight by the same argument, so wrapping has vanishing probability and the limiting marginals are the desired ones. Action is lower semicontinuous by its expression as the supremum of sums of squared increments over time lengths on finite partitions. This expression follows by Cauchy–Schwarz and piecewise linear approximation, with weak compactness of bounded derivatives in $L^2$ for the reverse bound. Thus the limiting expected action has the claimed bound.

Conversely any such path law with the required atomicity induces a velocity by conditional averaging, satisfies the equation by the chain rule and has no greater action. Finite expected action propagates second moments and gives Wasserstein continuity by coupling along paths. Hence for a minimizer we have equality of costs and can compare expected path costs throughout.

Through any positive atom at positive depth there is almost surely a single subsequent path. Otherwise separate two equal positive submasses of its tails with different later distributions, using fractions if needed. Glue histories through the atom independently to its tails and perturb the tail law by plus or minus half the difference of those submasses. These competitors keep the trace, and their average action is unchanged. Their marginal laws differ on an open time interval by continuity. At almost every slice there strict concavity of the square root on the common countable set of possible atoms strictly lowers average perimeter. Elsewhere it cannot increase on average. Integrate using $p-1\ge0$ to obtain finiteness and a contradiction. Testing at countably many later times suffices for the path assertion. In particular at earlier atomic times different groups arriving at one cut do not share atoms, up to null sets. No optimal transport map between arbitrary slices is being assumed.

A useful connection takes mass $m$ in a disk of radius $a$ with barycenter $x$ to $Y$ in time $\tau$ at raw cost (perimeter without subtraction, plus action)

```math
 C(\tau\sqrt{m}+ma^2/\tau)+m|Y-x|^2/\tau.                          \tag{4}
```

First use a square centered at $x$ and dyadic subsquares. Move child centers to parent centers in times proportional to $\tau 2^{-3j/2}$ for parent level $j\ge0$, accumulating at the trace. The sum of square roots at that step is at most $2^{j+1}\sqrt{m}$ and displacements are $O(2^{-j}a)$. Both series converge and shrinking diameters recover the trace. Add the uniform drift $(Y-x)/\tau$. Its action cross term vanishes by the barycenter condition. Superposition can only save perimeter and conditional averaging can only save action.

### Surface upper estimate

Use $`M=\sup_{z,\,r\ge\delta}r^{-D}\sigma(B(z,r))`$ for $`\delta>0`$, and take a ball with mass $m\ge Mr^D/2$. Write $\nu$ for the restriction to it and $\omega=\sigma-\nu$. For $b=Lr$ let $\rho$ be $P_b$ conditioned on $B(0,Ab)$, with $L,A\ge2$. The discarded mass is $(1+A^2)^{-1/2}$. Thus $`\|\rho\|_\infty\le Cb^{-2}`$, $B(\rho)\le C/b$ by splitting at $b$, and $`\int |z|^2\rho(z)\,dz\le CAb^2`$ by radial integration. Uniformly in $x$,

```math
 ((\rho*V-V)*\omega)(x)\le CM b^{D-1} A^{D-2}.
```

Indeed for $d=|x-y|\le2Ab$ the increase is at most $C/(A\max(d,b))$ by the full Poisson potential formula and renormalization. Integrate to $b$ then on doubling shells up to $2Ab$. Beyond $2Ab$ symmetry and the Hessian bound give $CAb^2/d^3$, summable by doubling shells. Only mass estimates at radii at least $b$ were used.

Remove the paths starting in the ball and sample a single one of them with their conditional law. Put $m\rho$ at its initial position, join to its position at $\tau=Abm^{1/4}$ by (4), and continue with mass $m$ along that sampled path. The remaining paths are unchanged. Beyond $\tau$ expected marginals agree with the old ones, so Jensen on each old atomic slice controls expected perimeter and expected action is unchanged. Fubini gives atomicity for almost every draw and almost every depth. Before $\tau$ removal cannot increase raw perimeter, and the removed action in expectation covers the drift term of (4) by Cauchy–Schwarz. The resulting expected interior increase is at most $C_{A,L}r m^{3/4}$. The expected change in boundary energy is

```math
 m^2 B(\rho)-B(\nu)+2\int ((\rho*V-V)*\omega)\,d\nu
 \le \frac{m^2}{r}\big(C/L-1/2+C' L^{D-1}A^{D-2}\big).
```

All comparisons are measurable, using a fixed disk construction translated and drifted by the sampled endpoints. Nonnegativity of the tail cost ensures finite cost almost surely. Choose $L$ large then $A$ large. Minimality yields $m^{5/4}\le Cr^2$, uniformly in $\delta$. Consequently

```math
 \sigma(B(x,r))\le Cr^D,\quad
 |(V*\sigma)(x)-(V*\sigma)(y)|\le C|x-y|^{D-1},\quad
 B(\zeta)\le Cw^{11/8}\quad(0\le\zeta\le\sigma,\ \|\zeta\|=w).        \tag{5}
```

For the potential estimate sum near shells up to twice the displacement, then use the gradient bound $C/d^2$ on farther shells. It applies to every submeasure. For the self term split at $w^{1/D}$, using the upper law inside and total mass outside.

### Branch bounds, including lower bounds for each branch trace

At an atomic cut of depth $t$ and mass $m=m_i\le1/2$ multiply path weights by $1\pm\epsilon(1_i-m)$, with $1_i$ the group indicator and $`0<\epsilon\le1/2`$. The mean action stays unchanged, the mean boundary cost increases by $\epsilon^2 B(\nu_i-m\sigma)$, and before $t$ separation saves at least $\epsilon^2 t\sqrt{m}/32$ in mean perimeter. Indeed $(\sqrt{1+z}+\sqrt{1-z})/2\le 1-z^2/8$ by squaring, and the group perimeter is at least $\sqrt{m}$. At all other atoms concavity suffices. By (5) and positivity of the cross integral,

```math
 t\sqrt{m}\le32 B(\nu_i-m\sigma)\le C m^{11/8}.
```

Thus each mass is at least $ct^{8/7}$ for small $t$. This gives finite atomicity at **every** positive depth by continuity, taking good cuts approaching that depth with a uniform bound on the number of atoms and a positive minimum mass (on large depths use the same inequality for $m\le1/2$). The same estimates then hold at those cuts.

For any selected mass $w=\kappa t^{8/7}$ arriving at $Y$ at $t$, let $J$ be its action up to $t$ and $\zeta$ its trace. Replace its history by a uniform disk $\theta$ of mass $w$ and radius $R=t^{5/7}$ centered at $Y$, joined by (4). Keep the tails. The new raw cost is at most $C_\kappa wt^{3/7}$ and removal saves at least $J$. The quadratic change $B(\theta-\zeta)$ is bounded above by $B(\theta)+B(\zeta)\le C_\kappa wt^{3/7}$. In $`2\int V*\sigma\,d(\theta-\zeta)`$ subtract the value at $Y$ and use (5) and $`\int |x-Y|^2\,d\zeta\le tJ`$. Hence

```math
 J/w\le C_\kappa t^{3/7}+C(tJ/w)^{3/10}\quad\Longrightarrow\quad J/w\le C'_\kappa t^{3/7}
```

by dividing by $t^{3/7}$. Each atom at $t/2$ has enough mass for one fixed small $\kappa$ and has a common tail. The action per unit mass on its shared segment $[t/2,t]$ therefore satisfies this last bound. Sum over dyadically smaller intervals. For almost every path up to a fixed cut the action is at most $Ct^{3/7}$ and the displacement is at most $CR$. In particular

```math
 cR^D\le m_i\le CR^D,\quad
 \mathrm{supp}\nu_i\subset\overline B(Y_i,CR),\quad
 \nu_i(B(x,u))\ge c u^D\quad(x\in\mathrm{supp}\nu_i,\ 0<u\le R).       \tag{6}
```

Here $Y_i$ is the arriving position. The upper mass bound uses (5). For the last assertion cut earlier at depth $(u/C_0)^{7/5}$ with $C_0$ large. The earlier groups partition each later group by separation, and each has diameter less than $u$ and mass at least $cu^D$. There are finitely many, so one support contains $x$. This also proves the lower law for the full trace, whose support is compact by any one cut. The same lower estimate applies to unions of groups on their supports. Each group's raw cost up to the cut is at most $C m_i t^{3/7}$, since the perimeter per unit path mass at $s$ is at most $Cs^{-4/7}$ and we just bounded path action. Finally the two-sided laws give $`0<c\le H(h)\le C`$ for small $h$ by restricting to $B_{2h}$ and summing doubling shells.

## 3. Translation of a whole group and a finite cross-field limit

Fix a cut. Let $\nu$ be **any** union of its groups, $`m=\|\nu\|`$, $\omega=\sigma-\nu$, and $\eta$ the difference measure of $\nu,\omega$ in that order. Write

```math
 g(z)=(V*\eta)(z),\qquad
 q=t^{-1}\sum_{i\text{ selected}}m_i(Y_i-b_i).
```

Translate every selected path by $-(1-s/t)z$ for $0\le s\le t$. Within the two classes perimeter is unchanged, and before the variation the classes were separate. The action increment is $2q\cdot z+m|z|^2/t$. The boundary increment is $2(g(z)-g(0))$. Hence

```math
 g(z)-g(0)+q\cdot z\ge -m|z|^2/(2t).                               \tag{7}
```

This inequality uses free-trace minimality.

Let $\chi$ be a smooth radial cutoff, equal to 1 on $B_R$, zero outside $B_{2R}$ and between 0 and 1. Put $G(z)=g(z)-g(0)+\chi(z)q\cdot z$. We claim

```math
 \int |G(z)|\,|z|^{-3}\,dz\le C m R^{-\beta}.                         \tag{8}
```

For the negative part inside $B_R$, (7) costs $CmR/t$. Outside use $|g(z)-g(0)|\le Cm|z|^{D-1}$ by (5) and $|q|\le CmR/t$ by (6). This costs $CmR^{D-2}$ since $R/t=R^{D-2}$. To bound the positive part, use the sign of the full Poisson smoothing,

```math
 \frac{1}{2\pi}\int\frac{G(z)}{(a^2+|z|^2)^{3/2}}\,dz
 =\frac{(P_a*g)(0)-g(0)}a
 =-\frac{2\pi}a\int_0^a J_{\nu,\omega}(s)\,ds\le0.
```

The odd term integrates to zero. Monotone convergence for the positive part gives (8).

Differentiation at $`a>0`$ now yields

```math
 J_{\nu,\omega}(a)=-\frac{1}{4\pi^2}
 \int G(z)|z|^{-3} W(a/|z|)\,dz,\qquad
 W(v)=\frac{1-2v^2}{(1+v^2)^{5/2}}.                                  \tag{9}
```

Indeed $`\partial_a(P_a*V)=-2\pi P_a`$. The function $W$ is bounded, has $W(0)=1$ and finite variation, since its derivative is $3v(2v^2-3)(1+v^2)^{-7/2}$. Thus the limit is

```math
 c(\nu)=-\frac{1}{4\pi^2}\int G(z)|z|^{-3}\,dz\ge0,
```

and the supremum plus total variation is bounded by $C m R^{-\beta}$ by (8), using the triangle inequality on any partition of heights. Summing the singleton cuts proves the field part of (2). Also $P_r\ge c r^{-2}$ on $B_r$, giving the disk bound for each cut with factor $m$, and then (2). For $r\le R$, any $3r$-separated family of points in $\mathrm{supp}\nu\cap\mathrm{supp}\omega$ of cardinality $N$ gives at least $c N r^{2D}$ cross pairs within $2r$ by (6). Thus

```math
 N\le C m R^{-\beta}r^{2-2D}.                                        \tag{10}
```

This gives the dimension claim. The same count, with changed constants, holds for points of one support at distance at most $r$ from the other.

For sharpness in (2), the full $J_{\sigma,\sigma}(a)$ is at least $c a^{-\beta}$ at small $a$, whereas the within-group sum is at most $`C a^{-2}\sum_i m_i^2\le C a^{-2}R^D`$. Taking $a=K R$ with $K$ fixed sufficiently large gives $J_\times(KR)\ge c'R^{-\beta}$ for small $R$.

### Planar tangents for a cut against its complement

For the same cut, $`r^{-2}\eta(r\,\cdot)`$ has a uniform quadratic ball bound about zero. Take any vague limit $\lambda$ as $r\downarrow0$. For fixed $`b>0`$ and $w\in\mathbb R^2$,

```math
 (P_b*\lambda)(w)
 =\lim_{r\downarrow0}(P_{br}*\eta)(rw)
 =-\frac{1}{2\pi}\lim_{r\downarrow0}
      \left.\partial_a(P_a*g)(rw)\right|_{a=br}
 =c(\nu),                                                         \tag{11}
```

with limits along the subsequence. For the first passage the tails are $O(1/N)$ beyond radius $`N>2|w|+1`$ by the quadratic bound. For the last, the derivative kernel applied to $G$ is dominated by $C_{b,w}|z|^{-3}$ times $|G(z)|$, since $|z|\le |z-rw|+(|w|/b)br$. It converges off zero to $1/(2\pi|z|^3)$. The constant term differentiates to zero. To see that the cutoff linear term contributes zero in the limit, for a smooth compactly supported function $f$ use the symmetric difference

```math
 \tfrac{1}{2}(f(x+z)+f(x-z)-2f(x))
```

against $`\partial_a P_a(z)`$. It is bounded by $C\min(|z|^2,1)$, and at $x=0$ it vanishes for the odd function here. This proves (11) by (8). As $b$ decreases to zero the Poisson integrals recover $\lambda$ in distributions, by compact approximation and the same tail estimate. Thus $\lambda=c(\nu)\mathcal L^2$.

### Ordered pairs of individual groups

For singleton $i$, singleton $j$ and their union, subtraction of the union's cross measure from the sum of the two singleton cross measures gives $`\eta_{ij}+\eta_{ji}`$. It follows that the symmetrization of $`r^{-2}\eta_{ij}(r\,\cdot)`$ tends to $c_{ij}\mathcal L^2$ with

```math
 c_{ij}=\tfrac{1}{2}\big(c(\nu_i)+c(\nu_j)-c(\nu_i+\nu_j)\big).
```

The same subtraction in (9) gives the field limit. The following step rules out an odd part in a planar tangent.

Set $`g_{ij}=V*\eta_{ij}`$ and let $`E_i(z)=g_i(z)-g_i(0)+q_i\cdot z`$, using the singleton data from (7). By (8), $E_i(ru)/r\to0$ in $L^1_{\mathrm{loc}}(du)$, because on any fixed bounded disk its norm is bounded by a constant times the integral in (8) restricted to a shrinking disk. Likewise

```math
 \frac{g_{ij}(ru)+g_{ij}(-ru)-2g_{ij}(0)}r\longrightarrow0
 \quad\text{in }L^1_{\mathrm{loc}}
```

by subtracting the joint cut, for which the linear terms add. Translate groups $i,j$ independently by the displacements from (7) with parameters $ru,rv$. Dividing the energy comparison by $2r$ gives

```math
 0\le E_i(ru)/r+E_j(rv)/r+
 \frac{r}{2t}(m_i|u|^2+m_j|v|^2)+D_r(u,v),
```

```math
 D_r(u,v)=\frac{g_{ij}(r(u-v))-g_{ij}(ru)-g_{ij}(-rv)+g_{ij}(0)}r .
```

Indeed this last term corrects exactly the mutual interaction counted by the two single shifts. On a product of equal centered disks the negative part of $D_r$ therefore tends to zero in $L^1$. Its integral tends to zero as well by averaging with $(-u,-v)$ and using the symmetrized limit just proved (the density of $u-v$ for Lebesgue measure on that product is bounded). Hence $D_r\to0$ in $L^1_{\mathrm{loc}}$.

Take a vague limit $\lambda$ of $`\lambda_r=r^{-2}\eta_{ij}(r\,\cdot)`$. It has density bounded by $2c_{ij}$ by positivity and symmetrization. For $\phi\in C_c^\infty(\mathbb R^2)$ take a smooth compactly supported $\psi$ of integral one and test $D_r$ against
$`\sum_{k=1}^2\partial_{u_k}\partial_{v_k}[\phi(u-v)\psi(v)]`$.
The terms of one variable vanish. Integrating in $v$ after changing to $u-v,v$ gives

```math
 0=\lim_{r\downarrow0}\int (V*\Delta\phi)\,d\lambda_r
   =\int (V*\Delta\phi)\,d\lambda .
```

Here $`g_{ij}(rz)/r=V*\lambda_r(z)`$, and $`V*\Delta\phi`$ is continuous and $O(|z|^{-3})$ at infinity by moving the derivatives to the kernel there. Quadratic growth suffices for passage to the limit.

We may take $\phi=P_b(w-\cdot)$ by truncating it with smooth cutoffs tending to one. Indeed $`\|V*\Delta f\|_1\le C(\|\Delta f\|_1+\|f\|_1)`$ by splitting $V$ smoothly into an integrable near part and a far part with integrable Laplacian, and the cutoffs converge in $W^{2,1}$. The convolution identity extends by this estimate, or by distributional differentiation. Since $`V*\Delta P_b=2\pi\partial_b P_b`$ by harmonicity, $`P_b*\lambda`$ is independent of $b$. It is a bounded harmonic function of $w$ and hence constant by the mean-value property (compare averages on large translated disks). Symmetrization fixes the constant at $c_{ij}$. Taking $b\downarrow0$ proves (1), and the disk assertion follows because circles have area zero.

### The spatial contact measure

In fact, retaining the first endpoint as well, we have the vague convergence

```math
 r^{-2}\big[(x,y)\mapsto(x,(x-y)/r)\big]_\#(\nu_i\otimes\nu_j)
 \ \longrightarrow\ \kappa_{ij}(dx)\otimes\mathcal L^2(dz),
 \qquad
 \kappa_{ij}\asymp\mathcal H^{s}\!\restriction K_{ij},\qquad s=2D-2=6/5.   \tag{11a}
```

To see the product limit, test with $f(x)\phi(z)$ for continuous compactly supported functions. At an earlier cut of length scale $`u<R`$, each of the two groups is a union of entire earlier groups. In the sum over these finer pairs replace $f(x)$ by one value from the corresponding first group. The error is bounded by the modulus of continuity at $Cu$ times a constant independent of $r,u$, using (2) at the **original** cut. The finite sum has a limit by (1) at the earlier cut, with dependence on $\phi$ only via its integral. Let $u\downarrow0$. Local boundedness of the measures and density of sums of tensor products on compact rectangles give (11a)'s product limit. Equivalently, take any vague subsequential limit and use a fixed nonnegative $\phi$ of integral one to read off its unique first factor. This factor has total mass $c_{ij}$ by (1) and compact support, and is carried by $K_{ij}$ since bounded $z$ forces $|x-y|\to0$.

For a ball of radius $`u<R`$, the earlier groups of $i$ at scale $u$ whose supports meet it have summed mass at most $Cu^D$ by (5)–(6). Count their pairs with all of $j$ using the singleton version of (2) at scale $u$. With $`|z|<1`$, the rescaled mass in the ball is at most $Cu^{D-\beta}$. Passing to the limit on open sets gives $`\kappa_{ij}(B_u)\le Cu^s`$. Covering proves the upper measure comparison.

Conversely take a compact $E\subset K_{ij}$ and a maximal $3r$-separated family in $E$ with $N_r$ points. The disjoint radius- $r$ balls about them each contain at least $cr^D$ of both groups by (6). The rescaled mass over the closed $\delta$-neighborhood of $E$ and $|z|\le2$ is at least $c N_r r^{2D-2}$ for $`r<\min(\delta,R)`$. Since the radius- $3r$ balls cover $E$, $`\mathcal H^s(E)\le C\liminf_{r\to0}N_r r^s`$. The closed-set inequality on that compact product and then $\delta\downarrow0$ give $\mathcal H^s(E)\le C\kappa_{ij}(E)$. Apply this first to $K_{ij}$ to get finiteness, then use regularity to extend to Borel subsets. This proves (11a), including the assertion on $c_{ij}$. It does not assume the contact set has positive critical measure.

## 4. Rigidity of a rescaled branch

Here we keep the surface measure of a branch, without prescribing the internal graph. The freedom to use the incoming paths of a different branch is essential.

### Scaling and exterior measures

For lengths $l\downarrow0$ take cuts at $\tau l^{7/5}$ with a common fixed $`\tau>0`$. Rescale space by $l^{-1}$ around the chosen surface barycenter, depth by $l^{-7/5}$, and mass by $l^{-D}$. An orthogonal change of coordinates is allowed. Raw perimeter, action and boundary energy in physical units all acquire the same factor

```math
 l^{D/2+7/5}=l^{D+2-7/5}=l^{2D-1}=l^{11/5}
```

relative to the rescaled costs. The constant subtracted from perimeter cancels in a comparison at fixed total mass. Write $\rho$ for the centered rescaled branch, $\Omega$ for the rescaled remaining trace, $Y$ for its rescaled arrival point (that of the branch), and $\Pi$ for its rescaled incoming path law on $[0,\tau]$. Here and below the path law carries the mass of the branch.

For fixed $\tau$ the mass is bounded above and away from zero, the support of $\rho$ and the point $Y$ stay in one bounded ball, and the raw cost of $\Pi$ is bounded by §2. Both measures have upper growth $Cu^D$ at every radius $u$ and lower growth $cu^D$ on their respective supports for all $u$ below a fixed constant. From (2) with the singleton bound,

```math
 (\rho\otimes\Omega)\{|x-y|\le u\}\le C u^2 .                        \tag{12}
```

In fact the scaling here cancels since $D+2-\beta=2D$. These bounds pass to subsequential limits $`\rho\to\rho_*`$ weakly and $`\Omega\to\Omega_*`$ vaguely. For lower bounds approximate a limiting support point by support points and use closed smaller balls. For (12) use open bounded sets and slightly enlarged radii. In particular the intersection of the two limiting supports has upper box dimension at most $6/5$ by the packing argument (10).

For possibly unbounded exterior measures define the potential modulo constants by

```math
 U_\Omega(x)=\int (V(x-y)-V(-y))\,d\Omega(y).
```

This converges absolutely. Near either pole the contribution inside radius $u$ from the singular term is $O(u^{D-1})$, and outside radius $N$ the difference contributes $O_K(N^{D-2})$ on each compact $K$ for large $N$. Truncating the poles and tails proves local uniform convergence under the stated vague convergence, by equicontinuity or a finite net. Analogous truncation shows continuity of self energies under weak convergence of uniformly bounded compactly supported measures with this growth, also after bounded continuous weight changes.

**Rigidity lemma.** Consider two sequences of such rescalings, denoted by $i=1,2$, with the same $\tau$, possibly different lengths and orientations. Suppose $`\rho_1,\rho_2`$ converge to the same $`\rho_*`$, $`Y_i\to y_i`$ and $`\Omega_i\to\Omega_{i,*}`$. Then

```math
 \Omega_{1,*}=\Omega_{2,*},\qquad y_1=y_2.                              \tag{13}
```

In fact the argument also applies with constant sequences whenever the corresponding bounds hold.

### Transfer and first variation

For a candidate history $\Gamma$ ending at the required $Y_i$, of the required mass $`M_i=\|\rho_i\|`$, write $\theta$ for its initial measure. Use the comparison cost

```math
 C_i(\Gamma)=P(\Gamma)+K(\Gamma)+B(\theta)+2\int U_{\Omega_i}\,d\theta ,
```

where $P,K$ denote integrated raw perimeter and expected action up to $\tau$. Minimality gives $`C_i(\Pi_i)\le C_i(\Gamma)`$ for the histories below. Superpose with the unchanged other groups, concatenate to the old common tail, and translate the resulting whole curve to center its trace. Initially there was no perimeter sharing between groups before the cut. A new coincidence can only lower cost. The subtracted constant in $`U_{\Omega_i}`$ drops out since mass is fixed.

Transfer $\Pi_1$ to problem 2 by multiplying its mass by $`a=M_2/M_1`$ and adding $s d/\tau$ to its paths, where $`d=Y_2-Y_1`$. Call this history $\Gamma_{12}$ and define $\Gamma_{21}$ in reverse. The new trace is $a\rho_1$. The perimeter is $`\sqrt{a}\,P(\Pi_1)`$ and the action is

```math
 aK(\Pi_1)+\frac{M_2}{\tau}(|Y_2|^2-|Y_1|^2)
```

by the zero initial barycenter. The sum of the two nonnegative gaps
$`C_2(\Gamma_{12})-C_2(\Pi_2)`$ and $`C_1(\Gamma_{21})-C_1(\Pi_1)`$ tends to zero. Indeed $a\to1$, raw costs are bounded, drift corrections cancel up to $o(1)$, and the boundary differences vanish by the preceding potential estimates. Thus the transferred history is within $o(1)$ of minimizing the comparison cost.

Take a bounded continuous function $f$, put $`f_1=f-M_1^{-1}\int f\,d\rho_1`$, and multiply weights of $\Pi_1$ and $\Gamma_{12}$ by $1+\epsilon f_1(X(0))$. Both perturbations preserve their respective masses. Each cost has a Taylor remainder bounded by $C_f\epsilon^2$ uniformly for small $|\epsilon|$. At any atom its relative mass perturbation is bounded by $`2|\epsilon|\|f\|_\infty`$, so the perimeter remainder is controlled by the original perimeter times $C_f\epsilon^2$. Kinetic and exterior costs are linear, and the self term is quadratic with bounded coefficient. Thus the first derivative for $\Pi_1$ vanishes, and that for $\Gamma_{12}$ tends to zero by using both signs of $\epsilon$, first letting the cost gap tend to zero and then $\epsilon\to0$.

Subtract the first derivative for $\Pi_1$ multiplied by $a$ from the other derivative. The perimeter discrepancy is a bounded derivative times $\sqrt{a}-a$, and the self discrepancy a bounded derivative times $a^2-a$. The only new kinetic derivative is

```math
 \frac{2a}{\tau}\int f_1(x)d\cdot(Y_1-x)\,d\rho_1(x)
 =-\frac{2a}{\tau}\int f_1(x)d\cdot x\,d\rho_1(x).
```

Taking limits of the exterior terms and using arbitrary $f$ gives

```math
 U_{\Omega_{2,*}}(x)-U_{\Omega_{1,*}}(x)
 =C_0+\frac{(y_2-y_1)\cdot x}{\tau}
 \quad(x\in\mathrm{supp}\rho_*),                               \tag{14}
```

first almost everywhere and then by continuity.

### Recovering the entire exterior

The common support in (14) has positive measure for $`\rho_*`$, which by upper growth charges no set of dimension less than $D$. By (12) its intersections with the two closed exterior supports are null. There is therefore a disk missing both exterior supports whose intersection with the common support has positive $`\rho_*`$-mass. On the disk the left side of (14) is real analytic. To see this and justify continuation, replace $V(x-y)$ by $(|x-y|^2+h^2)^{-1/2}$ in the two renormalized potentials, keeping the subtractions at $(0,0)$. This gives harmonic functions for $`h>0`$ with even harmonic extensions across the disk. The tails converge locally uniformly as above, and truncated integrals away from the sources are harmonic.

The restriction of their difference minus the indicated affine function to the disk vanishes identically. Indeed a nonzero real analytic function on a connected disk has a zero set of Hausdorff dimension at most one. At each zero some finite derivative first fails to vanish, by analyticity. A derivative of one order less then vanishes with nonzero gradient there. The zero set is covered by the regular level curves of these countably many derivatives, each covered by countably many implicit function charts. This proves the assertion since $`D>1`$.

The harmonic difference after affine subtraction has both value and normal derivative zero on the disk, the latter by evenness. The harmonic equation gives all higher normal derivatives zero successively. Analyticity of harmonic functions (also immediate from the ball Poisson formula) and connectedness give zero throughout the upper half-space. Differentiating in $h$ now gives $`P_h*(\Omega_{2,*}-\Omega_{1,*})=0`$. Testing against compactly supported smooth functions and taking $h\downarrow0$ recovers the measures, with tails controlled by upper growth. Thus the two exteriors agree. Equation (14) forces $`y_2=y_1`$ since the support is not contained in a line. This proves (13).

One finite-scale implication is worth recording. If two branch traces match after centering, rotation or reflection and the prescribed rescaling, at equal scaled cut times, the full rescaled traces must match. For a single finite probability this forces equal length scales by total mass, and the matching comes from a symmetry of the full trace. This implication alone would not exclude increasing numbers of nearly matching branches at small scales. We do that next.

## 5. Nonconcentration of branch shapes

We give the packing argument in detail since isolated exact replicas would be much easier to rule out than an atom in a limiting law. In what follows subsequences of lengths always tend to zero. Bounds (6) place all centered shapes under consideration on a common closed ball with total masses in a compact subinterval of $(0,\infty)$. The weak topology there is compact and metrizable, for instance by the bounded Lipschitz distance. Minimizing that distance over the compact orthogonal group gives a metric on classes, with compact quotient. Representatives of shapes approaching a class can be rotated or reflected to approach a fixed representative.

### A selection statement

Fix $`\tau>0`$. Suppose at length $R_n\downarrow0$ we have a collection of disjoint path groups of total mass at least $`\alpha>0`$. Each is one atom's group at some cut of depth $\tau l_i^{7/5}$ where $`cR_n\le l_i\le CR_n`$. The cuts may differ between groups. We claim it is impossible that **all** the shapes $`[S_{l_i}\nu_i]`$ in these collections approach one class uniformly as $n\to\infty$.

In units of $R_n$, mark the centers $`p_i=b_i/R_n`$, counting multiplicities. There are at least $c\alpha R_n^{-D}$ marks, each with original mass between $cR_n^D$ and $CR_n^D$, supported within scaled distance $C_1$ of its center. In these units the whole measure $`\Sigma_n=R_n^{-D}[x\mapsto x/R_n]_\#\sigma`$ has upper growth $Cu^D$ and lower growth $cu^D$ at support points for $`u\le r_0/R_n`$. Disjointness means the sum of the rescaled submeasures is dominated by $\Sigma_n$, even if their supports overlap. Consequently the count in any ball of radius $u\ge1$ is at most $C(u+C_1)^D$.

There is a mark $p_0$ at each sufficiently large $n$ with at least $\delta u^D$ marks within distance $u$ at **every** dyadic $u$ between a fixed large $u_0$ and $`r_0/(2R_n)`$, where $`\delta>0`$ is independent of $n$. Otherwise choose one bad radius at each mark. Greedily select disjoint balls of one fifth these radii, largest first. Each rejected center lies in the full ball of some selected center. Each selected small ball has $\Sigma_n$-mass at least $cu^D$ by lower growth and $`u_0>20(C_1+1)`$. Thus the total number of marks is at most $`\delta\sum_{\mathrm{selected}}u^D\le C\delta R_n^{-D}`$, impossible for small $\delta$.

Recenter $\Sigma_n$ at $p_0$, without changing the scale. Extract a vague limit $\Sigma$, nonzero by (6), with global upper growth $Cu^D$. Along a further subsequence keep the marked centers with their lengths $`a_i=l_i/R_n`$ and aligning orthogonal matrices $O_i$. For clarity one can order the marks by distance from $p_0$, placing this mark first. Each fixed index stays in a bounded ball by the simultaneous count bound just proved. Diagonal extraction gives limiting points $p_i$ (now relative to $p_0=0$), lengths $a_i$ bounded above and away from zero, and matrices $O_i$. In each fixed large dyadic closed ball of radius $u$ the limit list has at least $\lfloor\delta u^D\rfloor$ marks, while every unit disk has bounded count by the uniform upper bound applied to slightly larger disks.

Write $`T_i(x)=O_i(x-p_i)/a_i`$. For every fixed index the limiting full trace at that mark in its own coordinates is $`a_i^{-D}(T_i)_\#\Sigma`$, by convergence on compact sets. All the branch traces there coincide by assumption. Arrival points can be made convergent simultaneously by (6), and the exteriors converge by subtraction. The rigidity lemma implies

```math
 a_i^{-D}(T_i)_\#\Sigma=a_0^{-D}(T_0)_\#\Sigma\quad\text{for every }i .
```

Thus $`g_i=T_i^{-1}T_0`$ maps zero to $p_i$, has length ratio $`a_i/a_0`$ in a fixed compact positive interval, and obeys

```math
 \Sigma(g_i E)=(a_i/a_0)^D\Sigma(E).
```

### A planar symmetry obstruction

Consider the group of all similarities $g(x)=sOx+b$ satisfying $\Sigma(g E)=s^D\Sigma(E)$ for Borel sets. It cannot contain independent translations. Otherwise a ball of positive mass sufficiently small to have disjoint lattice translates would give quadratic growth, contradicting $`D<2`$.

If there are no nonzero translations, the orientation-preserving subgroup is abelian since its linear parts commute and each commutator is a translation. If this subgroup is trivial there are at most two elements in the group. Otherwise any nonidentity orientation-preserving element has a unique fixed point, since its linear part is a nonidentity direct similarity. Commutation gives a common fixed point, unique and hence fixed by the full group by normality. The orbit of zero under bounded ratios is bounded.

If there is a nonzero translation, all translations lie along one line direction. Conjugation shows that all linear parts preserve that direction. In coordinates adapted to it the linear parts are diagonal with entries $\pm s$. They commute, so the induced maps on the perpendicular coordinate commute because commutators translate only parallel to the line. The induced maps are either all identity or have a common fixed point. Indeed a translation by a nonzero amount on this coordinate would come from an isometry with perpendicular slope one whose square is a forbidden translation with nonzero perpendicular component. Any other nonidentity induced affine map has a unique fixed point. Thus the orbit of zero under bounded ratios lies in a strip of finite width.

In both cases the marks in radius $u$ can be covered by $O_\Sigma(1+u)$ unit disks (with constants also depending on the ratio bounds). Their bounded unit-disk count contradicts the lower count since $`D>1`$. This proves the selection statement.

### Applying the statement

For $\mathcal Q_R$ take $l_i=R$, $\tau=1$. An atom of a limiting law gives, along a diagonal subsequence, a fixed positive mass share in balls about that class of radii tending to zero, by the open-set inequality for weak convergence. These disjoint groups contradict the selection statement.

For the second law, let $t=R^{7/5}$. On $[t,2t]$ there are finitely many paths after identifying paths from the same starting atom at $t$. Once they meet they coincide thereafter by separation (use the first meeting time for each of the finitely many fixed tails). The distinct groups in this interval therefore form a merging forest with at most twice the number of initial groups, hence at most $C R^{-D}$ groups in total. Group lifetimes are intervals, with endpoint conventions irrelevant in time averages. Each mass is comparable to $R^D$. Groups with lifetime inside this interval shorter than $\epsilon t$ contribute at most $C\epsilon$ to the time-averaged probability.

Suppose again there is a limiting atom. At a subsequence of scales a fixed positive time-averaged probability lies in shrinking shape balls. Discard short lifetimes with fixed small $\epsilon$, retaining a positive fraction. For each remaining occurrence set $`l_i=m_i^{1/D}`$, so $l_i\asymp R$. Its lifetime in units of $l_i^{7/5}$ is an interval of length at least $c\epsilon$ inside a fixed compact subinterval of $(0,\infty)$. A fixed finite grid of scaled times therefore hits the interior of every such interval. Assign each occurrence one such time. At least one grid time accounts for a fixed positive share along a subsequence. The sum of those masses is at least that share, because each lifetime weight is at most one. To ensure disjointness, choose an ordinary depth in $[t,2t]$ at which the groups assigned to that grid time and then active have total mass at least half that share, by averaging. Those groups remain the very same path sets at their assigned scaled cuts. Apply the selection statement with the common grid time as $\tau$. This proves Theorem B.

In particular bounded lists of rescaled shapes, even with the list allowed to vary with scale and approximation errors tending to zero, cannot describe a fixed positive fraction of the mass in these experiments. Compactness and a subsequence would produce an atom. The result applies, for example, to the proposed digit pattern **with its indicated equal-cell genealogy**. At depths where the groups are those cells, common-scale shapes repeat. The theorem does not identify the groups of a hypothetical different optimizer having that trace.

## 6. Reduction of the remaining oscillation

Take $R=Ah$. By scaling $`P_{2h}(Rz)=R^{-2}P_{2/A}(z)`$, summing the within-group contributions exactly and using (2) for the rest gives

```math
 0\le H(h)-\int\Phi_A\,d\mathcal Q_{Ah}\le C A^{-\beta}.               \tag{15}
```

Indeed $h^\beta R^{2D-2}=A^{-\beta}R^D$, and $`m_i=R^D\|S_R\nu_i\|`$. For each fixed $A$, $\Phi_A$ is continuous on the compact shape space since its kernel is bounded continuous and mass is bounded below. As $h$ decreases to zero, $Ah$ runs through all sufficiently small scales. The limsup and liminf of the integral are exactly the maximum and minimum over $\mathcal K$. Each corresponding extreme of $H$ differs by a number in $[0,CA^{-\beta}]$, proving (3).

At a fixed cut the unnormalized field integral is the sum of the within-branch integrals plus $`\sum_{i\ne j}c_{ij}+o(1)`$. Even if the cut moves, the normalized cross part tends uniformly to zero whenever $R/h\to\infty$. At comparable scales the cross estimate cannot be improved to a uniformly negligible term, as the lower bound after (10) shows.

### Exact profiles from a single sequence of shape laws

There is also a formulation without a large auxiliary factor $A$. It uses the rigidity lemma and is less explicit about the test functions. Take the closure of all aligned pairs $(\rho,\Omega)$ from §4 at $\tau=1$ for this minimizer and all sufficiently small positive lengths, allowing every orthogonal alignment. This is compact in the weak and vague topologies respectively by (5)–(6) and local compactness of bounded families of measures on disks, followed by diagonal extraction. The projection to $\rho$ is injective on the closure by the rigidity lemma. Its proof needs only the uniform estimates there, so also applies to sequences of lengths bounded away from zero. The inverse on the projected compact set is continuous, since both spaces are Hausdorff. Write $\Lambda(\rho)=\rho+\Omega$ for this continuous recovery of the full trace in the branch coordinates. It commutes with orthogonal transformations by uniqueness.

Suppose $`\mathcal Q_{R_n}\to Q`$ with $R_n\downarrow0$ and write $`F(r)=(\sigma\otimes\sigma)\{|x-y|\le r\}`$. Then for every $`a>0`$,

```math
 \begin{aligned}
 \lim_n H(a R_n)
 &=\int \frac{a^\beta J_{\rho,\Lambda(\rho)}(2a)}{\|\rho\|}
       \,dQ([\rho]),\\
 \lim_n R_n^{-D}F(a R_n)
 &=\int\frac{(\rho\otimes\Lambda(\rho))\{|x-y|\le a\}}{\|\rho\|}
       \,dQ([\rho]).
 \end{aligned}                                                     \tag{16}
```

Indeed at finite $n$ the formulas hold exactly with $`\mathcal Q_{R_n}`$ on the right and no limits, by partitioning just the first endpoint and rescaling both. The integrands are invariant under the choice of representative. They are jointly continuous in the class and $`a>0`$. For the field the tail outside a large disk of radius $N$ costs $O(N^{D-3})$ uniformly on compact height intervals. For the sharp count, $\Lambda(\rho)$ gives mass zero to every circle by the upper growth bound with $`D>1`$. The boundary of the test set thus has zero product mass by Fubini, and the assertion follows by sandwiching with slightly smaller and larger radii. Compactness gives convergence locally uniformly in $a$ for both profiles.

Consequently the cluster set of $H$ is exactly the range over $Q\in\mathcal K$ of the first integral in (16) at $a=1$. Formula (3) instead uses only explicit within-branch tests. Nonatomicity of the limiting laws does not force their averages to agree. Establishing that the range in (3) tends to zero, or proving a positive limiting range for the same minimizer, is the missing step.

## 7. The distance density and a thin-annulus test

### Uniform regularity

Here are details because differentiating a power law with an unspecified little-oh remainder would in general be invalid. For $d\in(0,1]$ let $`\lambda_d=d^{-D}[x\mapsto x/d]_\#\sigma`$. It has upper growth $C u^D$ and total mass $d^{-D}$. We will apply a common argument to $`\lambda_d\otimes\lambda_d`$ and to the sum of the products of each rescaled branch measure with itself at any one cut. In either case denote the factors by $\lambda_k$, so $`\sum_k\lambda_k=\lambda_d`$. Write

```math
 Z(\xi)=d^D\sum_k|\widehat{\lambda_k}(\xi)|^2,\qquad
 \widehat\mu(\xi)=\int e^{-2\pi i x\cdot\xi}\,d\mu(x).
```

Integrating against the Gaussian majorant $e^\pi e^{-\pi|\xi|^2/N^2}$ gives

```math
 \int_{|\xi|\le N} Z(\xi)\,d\xi
 \le e^\pi d^D N^2\sum_k\iint e^{-\pi N^2|x-y|^2}\,d\lambda_k(x)d\lambda_k(y)
 \le C N^{2-D}.                                                    \tag{17}
```

The Fourier identity follows by the one-dimensional Gaussian integral in each coordinate. The inner mass integral is $O(N^{-D})$ by upper growth on the first ball of radius $1/N$ and exponentially decaying doubling shells.

Let $S_a$ be arclength measure on the circle of radius $a$. On each compact interval of $`a>0`$,

```math
 |\widehat S_a(\xi)|\le C(1+|\xi|)^{-1/2},\qquad
 |\partial_a\widehat S_a(\xi)|\le C(1+|\xi|)^{1/2}.
```

Indeed write the integral as $`a\int_0^{2\pi}e^{-2\pi i a|\xi|\cos\theta}\,d\theta`$. Differentiation introduces an additional term with amplitude proportional to $|\xi|\cos\theta$. For $`|\xi|>1`$ remove arcs of length $O(|\xi|^{-1/2})$ around the two stationary points. On the rest integrate by parts once, dividing by the phase derivative. For amplitude $1$ or $\cos\theta$ the endpoint terms and the integrated derivative of amplitude divided by $\sin\theta$, including the prefactor $O(1/|\xi|)$, are $O(|\xi|^{-1/2})$ since the integral of $\sin^{-2}\theta$ over the retained arcs is $O(|\xi|^{1/2})$. The small frequency bounds are direct.

The radial distribution function $`d^D\sum_k(\lambda_k\otimes\lambda_k)\{|x-y|\le a\}`$ therefore has continuous derivative

```math
                       \int \widehat S_a(\xi) Z(\xi)\,d\xi.           \tag{18}
```

In fact on each dyadic frequency annulus of inner radius $N\ge1$ the absolute contribution is at most $C N^{3/2-D}=C N^{-1/10}$ by (17). Testing the formula against a smooth function $\varphi$ supported compactly in $(0,\infty)$ gives the radial distribution as a measure by ordinary Fourier inversion on the smooth function $x\mapsto\varphi(|x|)$, using polar coordinates. This proves (18) pointwise by continuity of the resulting density. For increments of length $\delta\le1$ on the compact interval, each annulus contributes at most $C N^{-1/10}\min(1,\delta N)$ by the derivative bound. Summing below and above $1/\delta$, plus the $O(\delta)$ low frequency contribution, proves the claimed $1/10$ Hölder estimate. For the full measure the distribution function is $d^{-D}F(ad)$. This also upgrades the second convergence in (16) to local $C^1$ convergence, by compactness of the derivatives and uniqueness of the derivative of the limit.

Subtracting the within-group version from the full version gives the same uniform Hölder estimate for the nonnegative cross density $g_d(a)$ in these units. By (2) its integral on $[1/2,2]$ is at most $C(d/R)^\beta$ for $d\le R$. Thus for $`0<\delta\le1/2`$,

```math
 g_d(1)\le C\big(\delta^{1/10}+\delta^{-1}(d/R)^\beta\big).
```

Use $\delta=\tfrac12(d/R)^{10\beta/11}$ to get $g_d(1)\le C(d/R)^{2/55}$. In particular even the **density** can be approximated by the within-group densities with a uniform vanishing error when the ratio of scales tends to zero.

### Equivalence and constants

For completeness we include the Poisson inversion step from the proposal in this formulation. For any sequence $r\downarrow0$ the rescaled radial laws with cumulative functions $r^{-D}F(ru)$ are vaguely precompact on $[0,\infty)$ by (5). Their mass up to $u$ is at most $Cu^D$. Write $\eta$ for any limit. Along that subsequence,

```math
 H(ar/2)\ \longrightarrow\
 c_D a^{3-D}\int_0^\infty(a^2+u^2)^{-3/2}\,d\eta(u),
 \qquad c_D=\frac{2^{D-2}}{2\pi}.
```

This follows by scaling and the tail estimate $O_a(N^{D-3})$ above $N$. For $\eta([0,u])=\ell u^D$ the expression is $\ell H_D$ where

```math
 H_D=c_D D\int_0^\infty u^{D-1}(1+u^2)^{-3/2}\,du.
```

If $H$ converges to $L$, every limit $\eta$ has the same displayed integrals for all $`a>0`$ as this power law with $\ell=L/H_D$. Differentiate in $a^2$ at 1 to all orders, justified by domination by a constant times the original integrand near that parameter. The finite measures obtained by weighting by $(1+u^2)^{-3/2}$ and mapping $u$ to $(1+u^2)^{-1}$ have identical polynomial moments on $[0,1]$. Polynomial approximation gives equality. Undoing the map and weight identifies the limit. Conversely convergence of $r^{-D}F(r)$ implies convergence to the power law and hence convergence of $H$ by the same tail estimate.

The local $C^1$ compactness above now shows $r^{1-D}F'(r)\to D\ell$ if $H\to L$. The converse follows by integrating $F'$ from zero, using $F(0)=0$. Finally for every $`0<\delta\le1/2`$ we have

```math
 \left|\frac{F((1+\delta)r)-F(r)}{\delta r^D}
              -r^{1-D}F'(r)\right|\le C\delta^{1/10}.                \tag{19}
```

This is the integral of the uniform Hölder estimate divided by the interval length. In particular convergence of the quotient for even one prescribed positive $\delta(r)\to0$ is sufficient, with no restriction on how fast the widths shrink. All candidate limits have strict positive and finite bounds by §2 and the equivalence.

## 8. Verification scope

The accompanying standard-library script checks finite identities, powers, kernel derivatives, transfer costs, the ordered-pair subtraction and the geometry used in the proof. It includes deliberately incorrect controls. It does not verify the continuum arguments, certify a minimizing trace, or decide convergence.
