# Recovering the static force from Wilson rectangles

**[Physics Commons PC-141 · YM-E4](https://openrsi.foundation/openrsi-physics/yang-mills/YM-E4/) · Track E · Partial result for expert review**

## 1. What is proved

On a four-dimensional periodic hypercubic lattice use the fundamental $SU(3)$ Wilson weight

```math
 Z^{-1}\exp\left(\frac{\beta}{3}\sum_p\mathrm{ReTr}U_p\right),\qquad \beta>0,
```

against product Haar probability. Count each unoriented square once. Write $W_{a,L}(i,j)$ for the expected normalized fundamental trace of the rectangle of sides $i,j$ in lattice units. The physical side of the torus is $L=Na$. Throughout the cutoff limit, fix $L$ first, take $N\to\infty$ and use $ia\to R$, $ja\to T$. Then take $L\to\infty$, then $T\to\infty$, then consider large $R$. The finite-difference observable is

```math
 C_{a,L}(i,j)=-a^{-2}\log
 \frac{W_{a,L}(i+1,j+1) W_{a,L}(i,j)}
      {W_{a,L}(i+1,j) W_{a,L}(i,j+1)}.                         \tag{1}
```

The following three results isolate different parts of the problem.

1. **Finite lattice and removal of the mixed difference.** Every nonwrapping rectangle with $`1\le i,j<N`$ has strictly positive expectation, for odd and even $N$. On the interior, the one-cell expression (1) can be compared with a weighted sum of logarithms of sixteen larger-scale rectangles. The error is at most $300 M h^2$ for a comparison step $h$ equal to any positive integer multiple of $a$. Here $M$ can be bounded using ordinary loop values, without derivatives or fitting the ultraviolet perimeter coefficient. In particular convergence of suitably normalized loop values on a dense set implies convergence of (1), with **no required speed** for that convergence. Section 4 gives a version using only macroscopic ratios and bounds on line curvatures.
2. **Static limit.** For the resulting continuum rectangles, a scalar time-doubling condition on values alone suffices to prove that the static force exists, equals $V'(R)$ and approaches the large-square area coefficient. This holds also with a power of $T$ multiplying the leading exponential. No positive gap above the static energy is assumed.
3. **Counterexample to a weaker criterion.** A symmetric, axis-normalized rectangle function with positive one-direction Laplace representations in both directions, strictly positive mixed force everywhere, a uniform area upper bound and exactly linear static potential can still have **no** pointwise static limit of the mixed force. Two subsequences at separation one differ by $1/81$. The example tests implications between rectangle inequalities. It is not asserted to come from an $SU(3)$ gauge measure.

Here is one precise normalization and sufficient criterion. Lengths are in fixed physical units. Use integer physical torus sides $L\ge6$ and $a=L/N$, and take any specified positive Wilson trajectory $\beta(a)$. Let $s$ be the nearest integer to $1/a$ with ties rounded down. For large $N$, $`1\le s<2s<N`$. Set $`w_1=W_{a,L}(s,s)`$, $`w_2=W_{a,L}(2s,2s)`$ and

```math
 Z_{a,L}(i,j)=\frac{W_{a,L}(i,j)}{w_1}
       \left(\frac{w_1}{w_2}\right)^{(i+j-2s)/(2s)}.             \tag{2}
```

Both anchor squares have normalized value one. The logarithm added to $\log W$ is affine in $i+j$, so (1) is unchanged exactly. Any reference length can replace one by changing units.

**Sufficient inputs on ordinary rectangles.**

* **A.** At every fixed $L$, the values (2) at nearest lattice points to rational pairs in $(0,L/2)^2$ converge to positive finite limits. At each positive rational pair these limits in turn converge to positive finite limits as $L\to\infty$. Denote their continuous extension, established below, by $Z(R,T)$.
* **B.** For some fixed $p\ge0$, the functions

```math
 D_t(R)=\left(\frac{t}{2}\right)^p
                  \frac{Z(R,t)^2}{Z(R,2t)}
                                                                  \tag{3}
```

converge locally uniformly for $`R>0`$ to a continuous strictly positive function $A(R)$ as $t\to\infty$. When $p=0$ pointwise convergence to a continuous positive function suffices.
* **C.** Along even one unbounded sequence of physical squares $S$ one has $-\log Z(S,S)\ge \sigma_0 S^2$ with a common $`\sigma_0>0`$.

**Conclusion.** A gives

```math
 \lim_{L\to\infty}\lim_{a\to0} C_{a,L}(i,j)
              =F(R,T)=-\partial_R\partial_T\log Z(R,T).           \tag{4}
```

Under A and B the potential $V$ defined below is concave and continuously differentiable, and the force converges to its derivative.

```math
 V(R)=\lim_{t\to\infty}-t^{-1}\log Z(R,t),\qquad
 \lim_{T\to\infty}F(R,T)=V'(R).
                                                                  \tag{5}
```

With C as well,

```math
 \lim_{R\to\infty}V'(R)
        =\lim_{S\to\infty}\frac{-\log Z(S,S)}{S^2}
        \ \ge\ \sigma_0 .                                        \tag{6}
```

In particular $V'(R)\ge\sigma_0$ for every $`R>0`$. These are sufficient conditions. **We have not proved A, B or C for a four-dimensional $SU(3)$ scaling state.** The theorem reduces the extraction of the force to these inputs. Existence of that state remains a separate problem. Finite-lattice positivity, the finite comparison inequality and the counterexample do not assume A–C.

## 2. The exact positive spectra on a periodic lattice

Choose one side of the loop as time. A spatial slice $X$ consists of the spatial links with product Haar measure. Let $M$ multiply by the square root of the spatial Wilson weight. On the full $L^2$ of this slice define

```math
 K(X,Y)=\exp\left(\frac{\beta}{3}\sum_e
            \mathrm{ReTr}(X_eY_e^*)\right),\qquad
 B=M K M,\qquad T_0=B Q ,
```

where $Q$ is the orthogonal projection obtained by averaging all vertex gauges on a slice. Both $K$ and $M$ commute with $Q$ by invariance under simultaneous slice gauges. Integrating the time links between two slices replaces $Y$ by a gauge transform of $Y$. This gives the projected step $T_0$. In particular the partition function is $\mathcal Z=\mathrm{Tr}(T_0^N)$, using operator trace.

For completeness $K$ is trace class, positive and injective. In real entry coordinates its kernel is an exponential of a positive multiple of $X\cdot Y$. The monomial expansion is a sum of rank-one positive kernels with factorial weights. Their traces sum to the finite integral of $K(X,X)$. A function in the null space is orthogonal to all restricted real polynomials, dense by Stone–Weierstrass since entries separate points. Multiplication by $M$ is bounded and boundedly invertible on the compact slice at fixed regulator. Thus $B$ is also trace class, positive and injective, and $T_0$ is strictly positive on the gauge-invariant subspace in the sense of a zero kernel there. No uniform lower spectral bound is meant.

Let $P_i(X)$ be the ordered spatial transport along the bottom path of length $i$ and let $P_{uv}$ be multiplication by its $uv$ entry. Choose $`0<j<N`$. Gauge the vertical links on the $j$ time steps traversed by the rectangle to identity by successive vertex transformations, starting at the lower slice. The gauge variables on those steps integrate out by invariance. At least one remaining step is present, where the accumulated transformation is absorbed in an integrated Haar variable. The two paths now give $`\mathrm{Tr}(P_i(X)P_i(Y)^*)`$. Consequently

```math
 W_{a,L}(i,j)=\frac1{3\mathcal Z}
        \sum_{u,v=1}^3\mathrm{Tr}
          \left(T_0^{N-j} P_{uv} B^j P_{uv}^*\right).             \tag{7}
```

The step inside the insertion is **unprojected**. Projecting there would generally annihilate charged endpoints.

Take an orthonormal eigenbasis $\phi_\alpha$ on $Q L^2$ with eigenvalues $`b_\alpha>0`$ of $B$, and a full eigenbasis $\psi_\gamma$ with eigenvalues $`b_\gamma>0`$. Equivalently (7) is

```math
 \frac1{3\mathcal Z}\sum_{\alpha,\gamma,u,v}
  b_\alpha^N |\langle\phi_\alpha,P_{uv}\psi_\gamma\rangle|^2
        \exp\left(j\log(b_\gamma/b_\alpha)\right).     \tag{8}
```

For each $\alpha$ the sum of the squared coefficients over $\gamma,u,v$ is 3 by unitarity and Parseval. Thus the answer is real and strictly positive. At $j=0$ the formula sums to 1. The exponent is linear in the physical length $ja$, with slope $a^{-1}$ times the displayed logarithm. Finite positive exponential moments at intermediate real lengths follow by Hölder between available endpoints. The exponents may have either sign. A periodic trace need not represent a mixture of decaying exponentials alone.

Exchanging the two directions proves the identical property in the other variable. The argument also applies to (2), which merely shifts exponents and rescales the weights. We will use the following property of a positive table or function.

**Separate spectra.** In each variable with the other fixed at an available coordinate the values admit an interpolation

```math
       H(x)=\int_{\mathbb R} e^{u x}\,d\nu(u),\qquad \nu\ge0,       \tag{9}
```

finite on the interior interval under discussion. The two spectral measures may depend on the other coordinate. We never assume a joint Laplace representation or a common interpolation off the mesh. In particular the row and column logarithms are convex. This is the part of reflection positivity used below.

## 3. A quantitative comparison with sixteen rectangles

### 3.1 A fourth derivative from collinear loop values

Write $g=\log H$ on a single interpolated line. For $x\pm d$ inside its interval, tilt the measure (9) by $e^{ux}/H(x)$ to probability. If $m=(g(x+d)-g(x-d))/(2d)$ and $B_d=g(x+d)+g(x-d)-2g(x)$, then

```math
 \mathbb E_x e^{\pm d(u-m)}=e^{B_d/2},\qquad
 |g^{(4)}(x)|\le 768 e^{B_d/2}d^{-4}.                             \tag{10}
```

Indeed the fourth derivative is the fourth centered moment minus three times the squared variance, by differentiating the log moment generating function. It is at most $16\mathbb E_x |u-m|^4$ in absolute value. To see this, the centered fourth moment is bounded by that quantity by Jensen and $(a+b)^4\le8(a^4+b^4)$ for nonnegative $a,b$. The other possible sign costs at most three times the squared variance, with the variance bounded by $\mathbb E_x|u-m|^2$. Now $|v|^4\le24(e^v+e^{-v})$. Differentiation is justified inside the moment interval by domination using slightly displaced arguments.

A usable **grid-only** choice of bound is as follows. For every grid point of a required line segment and its immediate neighbors, suppose the two points at distance $2d$ are available, $d$ is a mesh multiple at least $a$, and

```math
 g(x+2d)+g(x-2d)-2g(x)\le B_*.
```

Any intervening real point $y$ is within $d$ of one such grid point $x$. Subtract the tangent at $x$. The resulting convex function is nonnegative, and on $[x-2d,x+2d]$ it is at most $`B_*`$ since the two endpoint values sum to at most $`B_*`$. Hence $`B_d(y)\le2 B_*`$. This gives the uniform fourth derivative bound $`M=768 e^{B_*}d^{-4}`$. The test uses logarithms of three collinear loops at a time. Their affine counterterms cancel.

### 3.2 Tensor interpolation

For any table $f$ and lower-left base $z=(x,y)$ let

```math
 \mathcal D_a f(z)=
 \frac{f(x+a,y+a)-f(x+a,y)-f(x,y+a)+f(x,y)}{a^2}.
```

Let $\ell_i$ be the four cubic cardinal polynomials at $0,1,2,3$. Let $P_h$ be the tensor cubic through the sixteen values of $f$ at $z+(ih,jh)$, $0\le i,j\le3$. Put

```math
 w_i(u)=\frac{\ell_i(u)-\ell_i(0)}u,\qquad
 \mathcal D_a P_h(z)=\frac1{h^2}\sum_{i,j=0}^3
              w_i(a/h) w_j(a/h) f(x+ih,y+jh).                    \tag{11}
```

Use $`w_i(0)=\ell_i'(0)`$, giving the vector $(-11/6,3,-3/2,1/3)$. The sum of the weights is zero. In particular the right side only uses double ratios when $f$ is a logarithm. One may subtract $f(x+ih,y)+f(x,y+jh)-f(x,y)$ from each term.

**Finite estimate.** Suppose the lines of $f$ through grid coordinates admit $C^4$ interpolations with pure fourth derivative bounded by $M$ on the square $z+[0,3h]^2$. With $h/a$ any positive integer,

```math
       |\mathcal D_a f(z)-\mathcal D_a P_h(z)|\le 300 M h^2 .      \tag{12}
```

In particular $f=\log W_{a,L}$ qualifies by (8)–(10). No mixed derivative or joint interpolation is used as input.

Here are the constants. On $0\le u\le3$,

```math
 \left|\prod_{i=0}^3(u-i)\right|\le1,\qquad
 \sum_i|\ell_i(u)|\le2,\qquad \sum_i|\ell'_i(u)|\le10.             \tag{13}
```

For the first bound use $`v=u(u-3)\in[-9/4,0]`$ and $v(v+2)$. On $[0,1]$ only $\ell_2$ can be negative and its magnitude is $u(1-u)(3-u)/2\le3/8$. On $[1,2]$ the negative terms are $`\ell_0,\ell_3`$, with sum of magnitudes $(u-1)(2-u)/2\le1/8$. Reflect for $[2,3]$. The absolute derivatives of the outer polynomials are at most $11/6$, and those of the inner ones at most 3, by checking quadratic extrema.

For a grid point inside the $3h$ square the one-dimensional cubic remainder along its row costs at most $Mh^4/24$. Replace the four values in that row interpolation by their column interpolants, paying at most $2Mh^4/24$ more by (13). Thus

```math
                       |f-P_h|\le M h^4/8                         \tag{14}
```

at every such grid point. One-dimensional Taylor interpolation with remainder suffices, even when there is no consistent off-grid field.

Take steps $a\le s\le t\le 2s$ that are mesh multiples. The difference $`P_t-P_s`$ is a tensor cubic determined by its values on the $s$ stencil. These values are bounded by $M t^4/8$ by (14). Differentiating the tensor basis at step $s$ and using (13) bounds the mixed derivative on the small square by $100 M t^4/(8s^2)\le 200 M s^2$. The mixed cell quotient is an average of this derivative. Start at $s=a$, where $`\mathcal D_a P_a=\mathcal D_a f`$, double until the next doubling would exceed $h$, then take $h$ itself if needed. The squared starting scales sum to at most $4h^2/3$. This proves (12).

In particular the estimate is stable under a large, cutoff-dependent perimeter term. For $u\in[0,1]$ we have $\sum|w_i(u)|\le10$ by integrating the derivative. If each of the sixteen coarse logarithms has error at most $\eta$, the corresponding uncertainty on the right of (11) is at most $100\eta/h^2$. This yields a finite enclosure by adding the error in (12), provided $M$ too is bounded rigorously. The scale $h$ can be much larger than $a$.


## 4. Cutoff and large-volume limits

### 4.1 Compactness from dense data

Consider positive tables with separate spectra on grids of mesh tending to zero in an open rectangle. Assume their logarithms converge to finite values on the nearest grid points to each pair in a product of dense coordinate sets. Use the same rounding rule for a coordinate in every pair. The following argument also works for functions with full intervals of definition.

On every smaller compact rectangle, with room to spare, the grid logarithms are bounded above by the maximum of their values at four surrounding grid corners from the dense data, by separate convexity. For a lower bound on a horizontal line at a fixed dense height, take two dense abscissas to the left of the compact interval. Extrapolate the secant through these two points to the right. Convexity puts the row above that line, giving a uniform lower bound. Do this at two dense heights below the compact interval. For each horizontal coordinate, extrapolate in the vertical direction from those heights using the lower bound at the nearer height and the upper bound at the farther one. The required upper bound is available by starting with a larger surrounding rectangle. The separations stay strictly positive. Thus on compact subsets there are uniform two-sided bounds. The same argument with one coordinate between grid points covers the individual spectral interpolants, using the grid secants on the enlarged interval.

On a further interior rectangle all secant slopes in each coordinate are now bounded by the oscillation on the larger rectangle divided by the available margin. The tables converge locally uniformly on their grids to the unique continuous extension $g$ of the dense limits, by finite nets and the two one-coordinate bounds. Here and below convergence on grids means uniform comparison with the limiting function at all grid points on the compact set. Arbitrary converging choices of indices therefore give the same limit.

The limit $e^g$ retains separate spectra. For a row, approximate its height by grid heights. The interpolated logarithms converge locally uniformly along the row by the same slope bound. Tilt the representing measures at one interior point $x_0$ to probabilities. Uniform bounds for the moment generating functions at $x_0\pm\epsilon$ give tightness by exponential tail bounds. Take a weak subsequential limit. For any interior $x$, moments of $e^{(x-x_0)u}$ converge by truncation, using bounds at two bracketing points for the tails. Untilt by the multiplier $`e^{g(x_0,y)} e^{-x_0 u}`$. This gives (9) throughout the row, and similarly for the columns. The compact bounds also give uniform $M$ in (10) locally with a fixed positive margin. The argument works on expanding domains by restriction to compact subsets.

### 4.2 Mixed derivatives and convergence

Apply (12) to $f$ equal to the grid logarithms. For any sufficiently small fixed physical $`h>0`$, round $h$ to a mesh multiple tending to $h$. At any moving base tending to $z$ the coarse expression (11) converges to

```math
 J_h g(z)=\frac{1}{h^2}\sum_{i,j=0}^3 w_i(0)w_j(0)\,
                    g(z+(ih,jh)).                              \tag{15}
```

The fine quotient is within $300 M h^2$ in the limit, locally uniformly. In particular for two fixed steps $h,k$, comparison with the same fine quotient gives $`|J_h g-J_k g|\le300M(h^2+k^2)`$ on smaller compact rectangles. Thus $J_hg$ converges locally uniformly to a continuous function $G$, and so do the fine quotients. The same conclusion for a continuous function with separate spectra follows by sampling it on arbitrarily fine grids. This proof requires no estimates of the convergence rates of the sixteen values.

To identify $G$, sum the fine cell differences times $a^2$ on a grid rectangle approximating any fixed interior rectangle. Telescoping on the grid and convergence of Riemann sums give

```math
 g(v,t)-g(u,t)-g(v,s)+g(u,s)
     =\int_u^v\!\int_s^t G(x,y)\,dy\,dx .                        \tag{16}
```

The one-variable sections are smooth by (9). Differentiating (16) shows both mixed derivatives are $G$. In particular $|G-J_hg|\le300Mh^2$ as well. For continuous logarithms $g_n$ converging locally uniformly to $g$, with separate spectra for $e^{g_n}$, the same argument gives local uniform convergence of the mixed derivatives of $g_n$. Indeed the oscillations on enlarged compact sets bound the pure fourth derivatives of $g_n$ uniformly by (10). Apply (15) first with fixed $h$, then decrease $h$.

Apply these results first at each fixed torus side, then to the limiting functions as $L\to\infty$. The anchor normalization and coordinate symmetry are preserved. This proves (4) under A without exchanging limits.

**Variant without convergence of the perimeter normalization.** Suppose that on each compact rectangle there are uniform pure fourth derivative bounds on the interpolated logarithms, for instance by the three-point test after (10). Suppose also that for each fixed sufficiently small $h$ the nine coarse cross differences

```math
 f(z+(ih,jh))-f(z+(ih,0))-f(z+(0,jh))+f(z),\qquad 1\le i,j\le3,
```

converge for every moving base and rounded step as above, with a common limit for all such choices at each $z$. Then the fine mixed quotient converges at each $z$. Indeed the coarse weighted sum uses only these differences. For each fixed $h$ its limit traps all fine limit points in an interval of radius $300Mh^2$. This is a criterion for convergence of the observable even if the individual logarithms diverge. For identification as the derivative of a specific limiting log loop we use A.

## 5. Time doubling and the static derivative

We use only the limit $Z$ supplied by A. Set $g(R,t)=\log Z(R,t)$. The argument is local in the separation variable on the open positive half-line.

### 5.1 Recovering the energy and the leading term

Suppose B holds. For $p=0$, the logarithm of the ratio in (3) has derivative $`2g_t(R,t)-2g_t(R,2t)\le0`$ by convexity. Pointwise convergence to a continuous positive function gives local uniform convergence by Dini's theorem along integers and monotonicity between them. For general $p$, put $u(R,t)=g(R,t)+p\log t$. Then

```math
 h(R,t)=2u(R,t)-u(R,2t)=\log D_t(R)\longrightarrow\log A(R).
```

For $t$ sufficiently large, $h$ is uniformly bounded on each compact separation interval. Iterating the doubling identity gives

```math
 \frac{u(R,t)}{t}-\frac{u(R,2^j t)}{2^j t}
    =\frac1t\sum_{k=0}^{j-1}2^{-k-1} h(R,2^k t).                 \tag{17}
```

Since $g(R,\cdot)$ is convex, $g(R,t)/t$ has an extended limit at infinity, by monotonicity of secants from a positive time. The right side in (17) is bounded as $j\to\infty$, so the limit is finite. Denote it by $-V(R)$. Sending $j$ to infinity and using the tail supremum error for $h$ gives

```math
 g(R,t)=-t V(R)-p\log t+\log A(R)+o(1)                           \tag{18}
```

locally uniformly in $R$. For each fixed $t$, $-g(R,t)/t$ is concave in $R$, hence $V$ is finite, concave and continuous. No derivatives of the remainder in (18) have been taken.

### 5.2 Why a small error here suffices

Fix $`R_0>0`$ and let $\tau\to\infty$. In coordinates $x\in\mathbb R$, $`y>0`$ on an arbitrary compact box, form

```math
 G_\tau(x,y)=g(R_0+x/\tau,\tau y)+\tau y V(R_0)+p\log\tau .      \tag{19}
```

The exponential has separate spectra because the variable changes are affine on each line and the multiplier is exponential-affine. These boxes are contained in the valid domain for all sufficiently large $\tau$. One-sided slopes $`v_-=V'_-(R_0)`$ and $`v_+=V'_+(R_0)`$ exist and are finite by concavity. Formula (18) gives the local uniform limit

```math
 G_\infty(x,y)=\log A(R_0)-p\log y-
 \begin{cases}
 yx v_-, &x<0,\\
 yx v_+, &x\ge0.
 \end{cases}                                                     \tag{20}
```

Uniformity of the directional expansion of $V$ on bounded $x$ follows immediately from the definition of the two one-sided derivatives. By section 4, $e^{G_\infty}$ has separate spectra. Its positive row at $y=1$ must be differentiable at $x=0$. Therefore $`v_-=v_+`$. This excludes a kink without assuming regularity of $A$ beyond continuity. A differentiable concave function on an open interval has continuous derivative, since its monotone derivative has the one-sided slopes as one-sided limits.

Section 4 now gives convergence of the mixed derivatives at $(0,1)$. The factors $1/\tau$ and $\tau$ cancel exactly in that derivative and the added terms have zero mixed derivative. Consequently

```math
      -g_{Rt}(R_0,\tau)=-\partial_x\partial_yG_\tau(0,1)
                                  \longrightarrow V'(R_0).       \tag{21}
```

This proves (5). The convergence is locally uniform in $R_0$ as well. For any sequence $`R_\tau\to R_0`$ use $R_\tau$ in both places on the right of (19). The continuity of $V'$ makes the scaled increment converge uniformly on compact $x$ sets to $xV'(R_0)$, so the same argument applies.

### 5.3 A pointwise alternative when $p=0$

There is a weaker sufficient condition at a single separation $R_0$. Assume A. Suppose $V$ exists and is finite on a neighborhood of $R_0$, is differentiable at $R_0$, and $`\inf_{t\ge1} Z(R_0,t)^2/Z(R_0,2t)>0`$. No amplitude convergence at neighboring separations is needed. Then (21) holds at $R_0$.

Indeed monotonicity and (17) at $R_0$ give a finite limit $a_0$ of $`g(R_0,t)+tV(R_0)`$. At nearby $R$, convexity in $t$ gives

```math
 g(R,t)+t V(R)\le g(R,1)+V(R) \qquad (t\ge1)
```

because the slope of every secant is at most the limiting slope. The right side has a uniform upper bound $B$ near $R_0$ by continuity of the finite concave $V$. Define

```math
 K_\tau(x,y)=g(R_0+x/\tau,\tau y)+\tau y V(R_0)+xy V'(R_0).
```

For every **fixed** $`J>0`$ and $y$ in a compact subinterval of $(0,\infty)$, differentiability gives $K_\tau(x,y)\le B+o(1)$ on $[-J,J]$, with $B$ independent of $J$. At zero the value converges uniformly to $a_0$. Convexity in $x$ sandwiches $`K_\tau(x,y)-K_\tau(0,y)`$ between the bounds $\pm |x|(B+o(1)-K_\tau(0,y))/J$, by the secants to $\pm J$. First send $\tau$ to infinity, then $J$ to infinity. Thus $`K_\tau\to a_0`$ locally uniformly. Its exponential has separate spectra since the extra bilinear term is affine on each line. Section 4 gives vanishing mixed derivative in the limit, proving the assertion.

Consequently if the unscaled doubling ratio stays bounded away from zero **pointwise** at every separation, with bounds allowed to depend on the separation, the static limit holds except at most countably many separations. Equation (17) gives finiteness of $V$ everywhere. The exceptional points of a finite concave function have disjoint nonempty intervals between their right and left slopes, each containing a rational. The stronger continuity assumption in B removes this exceptional set.

### 5.4 A single unbounded sequence of squares

Put $f=-g$. It is separately concave and symmetric. Write $`\gamma=\lim_{R\to\infty} V'(R)=\lim_{R\to\infty}V(R)/R`$, allowing $-\infty$ for the moment. The equality follows by averaging the monotone derivative. Fix $`s>0`$. For $`S>R>s`$ concavity in the first coordinate gives

```math
 \frac{f(S,S)-f(s,S)}{S-s}
     \le\frac{f(R,S)-f(s,S)}{R-s}.
```

Divide by $S$ and take a limsup as $S\to\infty$. Since $f(s,S)/S\to V(s)$, this gives

```math
 \limsup_{S\to\infty} \frac{f(S,S)}{S^2}
                 \le \frac{V(R)-V(s)}{R-s}.
```

Let $R\to\infty$ to obtain the upper bound $\gamma$. In the other direction, the secant in the second variable between $s$ and $S$ at fixed first argument $S$ is at least its limiting slope $V(S)$. Hence

```math
 f(S,S)\ \ge\ f(S,s)+(S-s)V(S).                                  \tag{22}
```

By symmetry $f(S,s)/S\to V(s)$. The lower limit after division by $S^2$ is at least $\gamma$. Condition C rules out $\gamma=-\infty$ and gives (6). This comparison also shows why the square condition concerns **renormalized** loops. Multiplying by a fixed exponential-affine perimeter and corner factor changes neither the square rate nor the derivative in (21).


## 6. A counterexample with positive force at every finite rectangle

This example isolates the additional work done by B. It has all of the following properties simultaneously.

* Symmetry, positivity and the normalization $H(R,0)=H(0,T)=1$.
* Separate Laplace mixtures with **nonnegative energies**. In particular the two directional Hankel tests of every order hold, with arbitrary nonnegative shifts.
* $H(R,T)\le e^{-300 RT}$ and static potential $V(R)=300R$.
* The finite-time mixed force is everywhere at least $42$.
* At $R=1$ its large-time limit fails to exist.

These are tests on rectangles only. There is no claim of an underlying lattice action, joint path reflection positivity, or consistency with a full Wilson-loop hierarchy.

### 6.1 Construction and spectra

Write $A_0(z)=z/(1+z)$ and define

```math
 \alpha=R A_0(T),\qquad \delta=T A_0(R),\qquad
 H(R,T)=e^{-300RT}\frac7{9}
       \sum_{k\in\mathbb Z} 2^{-3|k|}
         \exp(-\alpha\,2^k-\delta\,2^{-k}).                       \tag{23}
```

The weights sum to $1+2/7=9/7$. Thus the axes, symmetry by $k\mapsto-k$, and area bound are immediate. At positive arguments one can differentiate termwise to every order, by exponential decay at both ends uniformly on compact sets.

For any $v\ge0$,

```math
 e^{-v A_0(T)}=e^{-v}\sum_{j\ge0}\frac{v^j}{j!}(1+T)^{-j}.
```

Each factor $(1+T)^{-j}$ for $j\ge1$ is the Laplace transform of $z^{j-1}e^{-z}dz/(j-1)!$ on $`[0,\infty)`$, and $j=0$ gives the atom at zero. The other factors in (23) are ordinary exponentials in $T$ at fixed $R$. This proves the one-direction representation, and symmetry gives the other. The matrices $`[H(R,t_i+t_j+c)]_{ij}`$ for $t_i,c\ge0$ are positive semidefinite by integrating vector outer products. The corresponding claim holds with the variables reversed.

At fixed $`R>0`$ the area bound gives a lower bound $300R$ on the asymptotic energy. Keeping just one term of index $k$ bounds its limsup by $300R+A_0(R)2^{-k}$. Sending $k\to\infty$ yields the exact potential. At any fixed positive separation the remaining amplitude after removing $e^{-300RT}$ tends to zero by dominated convergence. In fact it is at most $e^{-2\sqrt{\alpha\delta}}$ by the arithmetic-geometric mean inequality, so no fixed inverse power captures it. The square rate is 300, for instance by retaining $k=0$ as a lower bound on $H(S,S)$.

### 6.2 No loss of finite-time sign

Under the probability proportional to the summands in (23), let $X=2^k$, $Y=1/X$, and $U=\alpha X+\delta Y$. The force is

```math
 -\partial_R\partial_T\log H
 =300+\mathbb E U_{RT}-\mathrm{Cov}(U_R,U_T),\qquad
 U_{RT}=\frac{X}{(1+T)^2}+\frac{Y}{(1+R)^2}.                     \tag{24}
```

Since $`\mathrm{Cov}(X,Y)=1-\mathbb E X\,\mathbb E Y\le0`$ and the first derivatives of $\alpha,\delta$ are nonnegative,

```math
 \mathrm{Cov}(U_R,U_T)\le
 \frac{\alpha}{(1+T)^2}\mathbb E X^2+
 \frac{\delta}{(1+R)^2}\mathbb E Y^2.
```

We bound each term by 129. Denote the unnormalized weight at a dyadic point $x$ by $w(x)$.

If $\alpha\ge1$, points with $`\alpha x^2<4\delta`$ cost at most $4\delta$ in $\alpha\mathbb E X^2$. At the other points

```math
 w(x)\le8w(x/2)\exp(-\alpha x/4),
```

since the difference in energy is $\alpha x/2-\delta/x\ge\alpha x/4$. As $`\sup_{z\ge0} z^2 e^{-z/4}=64e^{-2}<16`$, summing with the injective shift $x\mapsto x/2$ bounds the rest by $128/\alpha$. Divide by $(1+T)^2$, using $\delta\le T$ and $4T\le(1+T)^2$.

If $`\alpha<1`$, let $x_0$ be the smallest dyadic point at least $\max(1,\delta)$. The contribution from $x\le x_0$ to $\mathbb E X^2$ is at most $x_0^2$. For $j\ge1$, $`w(2^j x_0)/w(x_0)\le e\,2^{-3j}`$ since $\delta/x_0\le1$. Thus $\mathbb E X^2\le (1+e)x_0^2\le16(1+T)^2$. This is more than sufficient. Symmetry gives the other term. Equation (24) now proves the asserted lower bound $300-2\cdot129=42$. In particular every finite grid mixed logarithmic quotient with the minus sign is positive by cell integration.

### 6.3 Two time subsequences

Fix $R=1$, $D=2^n$, $T=2bD^2$ with $b=1$ or $2$ (a sequence label unrelated to gauge coupling). Put $u=X/D\in 2^\mathbb Z$. The energy and the scaled first derivatives are

```math
 \begin{split}
 U/D &= A_0(T)u+b/u,\\
 U_R/D &= A_0(T)u+b/(2u),\\
 D U_T &= D^2 u/(1+T)^2+1/(2u).
 \end{split}                                                      \tag{25}
```

For $b=1$ only $u=1$ minimizes $u+b/u$ on dyadic points. For $b=2$ the two minimizers are 1 and 2. To control all discarded terms at once, for $A_0(T)\ge9/10$ and the other dyadic points,

```math
   A_0(T)u+b/u-(1+b)\ge (u+1/u)/10.
```

Indeed $0.8u+(b-0.1)/u$ is at least $1+b$ for $u\le1/2$ and for $u\ge2$ when $b=1$ or $u\ge4$ when $b=2$, by monotonicity and evaluation at the endpoints. Relative to $u=1$ the weight ratio is thus bounded by

```math
           \max(u,u^{-1})^3 \exp[-D(u+u^{-1})/10].
```

This is summably small even after multiplication by any fixed polynomial in $u,u^{-1}$, by domination on dyadic points. It controls both scaled derivatives, their product and $U_{RT}$. The latter tends to zero at the retained points. For $b=2$, the weight at 2 relative to 1 tends to $1/8$ since the energy difference is $-D/(1+T)\to0$. The limiting probabilities are $8/9,1/9$.

The two scaled derivatives at $b=2$ converge respectively to $(2,5/2)$ and $(1/2,1/4)$ on these points. Their covariance is $(8/81)(1/2)(-1/4)=-1/81$. At $b=1$ the covariance goes to zero. Scaling the two derivatives inversely leaves their covariance unchanged. Therefore

```math
 \begin{split}
 \lim_{n\to\infty}(-\partial_R\partial_T\log H)(1,2\cdot4^n)&=300,\\
 \lim_{n\to\infty}(-\partial_R\partial_T\log H)(1,4\cdot4^n)&=300+1/81 .
 \end{split}                                                      \tag{26}
```

This failure persists if one first samples (23) on successively finer meshes and takes the continuum limit of the elementary quotient, since the function is smooth on the open quadrant. Applying (2) changes neither mixed differences nor mixed derivatives. The example explains why existence of the potential and even a strictly positive linear slope are insufficient to justify exchanging a large-time limit with differentiation.

## 7. Relation to earlier work and remaining inputs

* The target is [PC-141](https://openrsi.foundation/openrsi-physics/#commons/p/PC-141), [YM-E4](https://openrsi.foundation/openrsi-physics/yang-mills/YM-E4/), as recorded in the [19 December 2026 roadmap](https://openrsi.foundation/openrsi-physics/data/yangmills.json). See the [Physics Commons catalogue on Zenodo](https://doi.org/10.5281/zenodo.25305117). The target concerns static charges. No implication from a neutral vacuum gap is used.
* [Creutz, Physical Review Letters 45, 313 (1980)](https://doi.org/10.1103/PhysRevLett.45.313) is the loop-ratio reference. [Sommer, arXiv:hep-lat/9310022](https://arxiv.org/pdf/hep-lat/9310022) discusses setting scales via the static force. [González-Arroyo and Okawa, arXiv:1206.0049](https://arxiv.org/pdf/1206.0049) discuss Creutz ratios and mixed logarithmic derivatives in a numerical setting. We study the unsmeared positive Wilson transfer spectrum.
* [Lüscher, Communications in Mathematical Physics 54 (1977)](https://doi.org/10.1007/BF01614090) and [Borgs and Seiler, Communications in Mathematical Physics 91 (1983)](https://doi.org/10.1007/BF01208780) give the positive-transfer and periodic-trace background. [Bachas, Physical Review D 33, 2723 (1986)](https://doi.org/10.1103/PhysRevD.33.2723) is the classical potential concavity reference. See [Pobylitsa, arXiv:hep-th/0702123](https://arxiv.org/pdf/hep-th/0702123) for inequalities for Wilson loops and cusp issues. For broader finite-rank positivity tests see [Guo, Li, Yang and Zhu, JHEP 12 (2025) 033](https://doi.org/10.1007/JHEP12%282025%29033). The present use of separate spectra needs only the elementary finite-regulator derivation in section 2.
* Earlier accepted PC-141 contributions [#693](https://github.com/OpenRSI-Foundation/physics-commons/issues/693) and [#1760](https://github.com/OpenRSI-Foundation/physics-commons/issues/1760) concern a spectral criterion and a strong-coupling lattice regime. Neither supplies A–C here.

**Check against a perimeter law.** [Roadmap challenge #4220](https://github.com/OpenRSI-Foundation/physics-commons/issues/4220) asks which step distinguishes a confining regime from a perimeter regime. The interpolation and static extraction arguments do not distinguish the groups. A family with log loops affine in the perimeter is normalized to $Z=1$ by (2), satisfies A and B with $p=0$, and gives exactly zero force. More generally a renormalized perimeter asymptotic $-\log Z(S,S)=O(S)$ excludes C. The confinement content lies in C, which is independent of this kinematic argument.

The unresolved inputs are substantive. We have no proof of the dense normalized loop limits for a physical $SU(3)$ trajectory, of the time-doubling control there, or of a positive renormalized square rate. Formula (4) concerns the existence of the finite-time force. It does not by itself imply its sign. The counterexample refutes a shortcut based on directional positivity and the static potential. It does not refute YM-E4.

The [finite checks](verify_all.py) and [recorded output](verification_output.txt) audit constants and identities and independently enclose sample values in (26). They are not formal verification of the analytic arguments. This work needs expert review.

