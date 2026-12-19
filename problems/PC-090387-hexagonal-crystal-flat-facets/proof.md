# PC-90387 · A certificate for six flat facets

For the problem of Zhang and Cui in [issue 3383](https://github.com/OpenRSI-Foundation/physics-commons/issues/3383), I obtain the following bounds, subject to the computational checks described below.

```math
0.75079472<T_*\le 0.75575.
```

The width is $0.00495528$. For the supremum restricted to threefold polygons I get the narrower interval $(0.75079472,0.75082520]$, allowing arbitrary dilation centers even in this restriction.

The external starting point is the proposers' [pinned proof](https://github.com/DelicateNorman/six-facet-growth/blob/bc5414c1ebdfab7d73a86364afce47b0d4101326/proof.md), especially §§3–4 and 8–12. I use their disk formula and symmetric parametrization. The main new step is a uniform test involving all three broad means, one tip integral and a subinterval on one broad side. I also give a sharper symmetric certificate that controls the primitive close to its interior minimum.

## 1. Normalization and disk operator

Label the alternate group of larger total length the broad sides. Label the three tips $0,1,2$ and label each opposite broad side by the matching index. Write $`s_i,l_i`$ for tip and broad lengths, $S=\sum s_i$, $B=\sum l_i$. The broad lines bound an equilateral triangle of inradius $H$. Each tip removes an equilateral triangle of side $s_i$, of depth $\sqrt3 s_i/2$. Consequently

```math
 H=(B+2S)/(6\sqrt3),\qquad T=(B-S)/(B+S).
```

Use conformal radius at infinity (logarithmic capacity) one. This costs no restriction since multiplying lengths by $a$ scales the field, $b$ and $\Gamma$ by $a^2,a,a^3$ respectively, with a free additive far-field constant.

Let $z_j$ be the six prevertices on the unit circle. The exterior Schwarz–Christoffel formula gives

```math
 \Phi'(z)=\eta\prod_j(1-z_j/z)^{1/3},\quad |\eta|=1,\qquad \sum_j z_j=0 .
```

Indeed the angle in the vapor is $4\pi/3$, giving exponent $1/3$. The factors have the boundary turns of the derivative, and division removes the corner powers. The logarithm of the remaining nonvanishing factor has constant imaginary part on the circle, so it is constant. The residue vanishes since the derivative has a single-valued primitive. The arclength density $w=|\Phi'(e^{i\theta})|$ satisfies $w\le 2$ by AM–GM on the six squared distances, whose sum is 12.

Divide the speeds, field and budget by $H$, writing $G=\Gamma/H$. In these units the speeds are

```math
 1+r_i\quad\text{on broad sides},\qquad t_i-r_i\quad\text{on tips},
 \qquad t_i=2-\sqrt3 s_i/(2H),\quad \sum_i r_i=0.
```

This follows by projecting the displacement from the triangle incenter onto the three tip normals. In fact for the upper-bound candidates $T\ge 0.75575$,

```math
 t_i\ge 2-\frac{9S}{B+2S}
     =2-\frac{9(1-T)}{3-T}>1.
```

Thus the source for the triangle incenter used below is a positive sum on disjoint supports. The resistance $b$ is unchanged. If $f$ is speed times $w$, the boundary field is $d+Kf$ where $d$ is free and

```math
 K e^{im\theta}=-|m|^{-1}e^{im\theta}\quad(m\ne0),\quad K1=0.
```

The radial derivative into the exterior is $f$. Its mean supplies the logarithmic mode and each nonzero mode extends by $\rho^{-|m|}$. This proves both necessity and sufficiency, including uniqueness up to $d$. Indeed $f\in L^2$, so the trace converges absolutely by Cauchy–Schwarz and the decaying modes have finite energy. The weak flux identity transfers by conformal invariance of the energy and the boundary change of variables, with no atoms at corners. Equivalently one can first test away from the finitely many prevertices and then use logarithmic cutoffs of vanishing Dirichlet energy there. The same cutoffs and the finite-energy hypothesis justify the inverse implication. After multiplying back by $H$ the log coefficient is $`\sum h_i\ell_i/(2\pi)=|P|/\pi`$ by the divergence theorem.

## 2. A finite obstruction independent of the center and resistance

Let $W_i$ be $w$ restricted to tip $i$, $X_i$ its restriction to broad side $i$. Also use $X_c$ on a contiguous subarc of broad side 2, of length $`l_c=\int X_c`$. All integrals in angular coordinates use unnormalized $d\theta$. Set

```math
 f_0=\sum_i(X_i+t_iW_i),\qquad
 f(r)=\sum_i r_i(X_i-W_i),\qquad f=f_0+f(r).
```

For any source $Y$ write

```math
 A_j(Y)=\frac{\int X_j KY}{l_j}\quad(j=0,1,2,c),\quad
 P(Y)=\int W_0 KY,\quad
 A(Y)=\tfrac13\sum_{i=0}^2 A_i(Y),\quad m=\tfrac13\sum_i 1/l_i .
```

In particular $P(Y)$ is an integral, so this test stays well conditioned even when the smallest angular tip vanishes. The broad endpoint equations and the tip 0 equation give

```math
 A_i(f)-A(f)=b r_i+G(1/l_i-m),\qquad
 G(1-s_0m)=P(f)-s_0 A(f)-b s_0(t_0-1-r_0).
 \tag{1}
```

On the subarc the primitive can decrease by at most $G$. Subtracting the full broad mean gives

```math
 G(1/l_c+1/l_2)\ge A_2(f)-A_c(f). \tag{2}
```

The following bounds can be taken with outward slack. Use

```math
 D\ge\max_i|A_i(f_0)-A(f_0)|,\qquad E\ge\max_i|1/l_i-m|.
```

Take the three directions $`e_k-e_{k+1}`$ cyclically, and their negatives. For each such $v$ use $Y=f(v)$ and require

```math
 \begin{split}
 -v_i(A_i(Y)-A(Y))&\ge \lambda>0\qquad (|v_i|=1),\\
 |P(Y)-s_0 A(Y)|&\le M,\qquad |A_c(Y)-A_2(Y)|\le V .
 \end{split}
```

These directions are the vertices of $`\{\sum v_i=0,\ \|v\|_\infty\le1\}`$. At $`R=\max|r_i|>0`$, choose an index attaining $R$. Then $r/R$ lies on the segment joining the two vertices with that signed coordinate. For a maximizing index $i$ with $\sigma=\mathrm{sign} r_i$ the projected translation contribution obeys $\sigma[A_i(f(r))-A(f(r))]\le-\lambda R$. Multiplying the first equality of (1) by $\sigma$ therefore gives

```math
 (\lambda+b)R\le D+EG .
```

The bound also holds at $R=0$. In boxes where $t_0\ge1$, put $F=\max(M/\lambda,s_0)$. Since $(M+b s_0)R\le F(D+EG)$, the necessary tests are

```math
 \begin{split}
 G(1-s_0m-FE)&\le P(f_0)-s_0A(f_0)+FD,\\
 G(1/l_c+1/l_2+VE/\lambda)&\ge A_2(f_0)-A_c(f_0)-VD/\lambda .
 \end{split} \tag{3}
```

Only a positive lower bound on the first coefficient is used. A negative upper bound on $G$, or an upper bound below a positive lower bound from the second line, excludes the entire box. In particular no bound on $b$ and no rotational symmetry of the unknown polygon are needed.

## 3. Compact coordinates, including collapsing arcs

Let the preimage of tip $i$ have midpoint angle $\theta_i$ and half-width $\alpha_i$. No arc between consecutive prevertices can have length at least $\pi$, since the six distinct prevertices of sum zero would then lie in a closed semicircle. Write

```math
 q_i=1-\cos\alpha_i,\quad c_i=1-q_i,\qquad
 \sum_i c_i e^{i\theta_i}=0.
```

Relabel and reflect so $`q_0\le q_1\le q_2`$, $\theta_2=0$, $`0<\theta_0<\pi<\theta_1<2\pi`$. Indeed the three positive vectors close, and their successive angular gaps are less than $\pi$. For $k=0,1$,

```math
 \cos\theta_k=\frac{c_{1-k}^2-c_k^2-c_2^2}{2c_kc_2},\qquad
 w^3=8\prod_{i=0}^2 |\cos(\theta-\theta_i)-c_i|.
 \tag{4}
```

For $T\ge0.75575$ it suffices to use $q_i\le1/2$. In fact $S\le 2\pi(1-T)$ since $w\le2$. If an arc has half-width at least $\pi/3$, at distance $x\le\pi/3$ from its nearest endpoint every chord to a prevertex has length at least $a=2\sin(x/2)$. For six squared chords in $[a^2,4]$ summing to 12 the product is at least $16a^6(4-3a^2)$. This follows by pushing two interior entries apart at fixed sum until at most one is interior. For $`0<a\le1`$ the minimizing list can be taken as $4,4,4-3a^2,a^2,a^2,a^2$. Thus $w\ge2^{2/3}a$ on both end portions, giving length at least

```math
 8\cdot 2^{2/3}(1-\sqrt3/2)>1.69>2\pi(1-0.75575).
```

This is impossible for a tip.

The verifier starts with $[0,1/2]^3$, clips to the sorted order by propagating the lower and upper endpoints, and bisects a longest remaining interval. All boxes are closed. One may discard boxes of zero thickness after clipping because the finite union of the retained closed boxes covers the strictly ordered interior and hence its closure. This covers equal parameters too. Extra parameter triples that fail to define hexagons do no harm. Every rejection needs only to hold for valid shapes in its box.

## 4. Enclosing whole arcs and their interactions

There is a useful concavity property between consecutive prevertices. Put $`x_j=(\theta-\arg z_j)/2`$. Then $\sum\cos^2 x_j=3$ and $`\sum\sin x_j\cos x_j=0`$. Therefore

```math
 (\sum\cot x_j)^2=(\sum\cot x_j\cos^2 x_j)^2\le 3\sum\cot^2 x_j,
 \qquad \frac{w''}{w}=\frac{(\sum\cot x_j)^2}{36}
             -\frac{\sum\csc^2 x_j}{12}\le-\tfrac12 .
```

For a subcell known to belong to a single arc the average of $w$ lies between the average of the endpoint values and the midpoint value.

Use $N$ equal angular cells of width $h=2\pi/N$ and let $\Pi$ take cell averages. The central window consists of the $2\mathrm{round}(0.34/h)$ cells around $\pi$. The verifier requires the window to belong to broad side 2 throughout the box whenever (3) is used. It refines some cells into eight pieces for estimating their averages. Each factor in (4) before absolute values is enclosed between the extrema of its endpoint enclosures enlarged by the square of the subcell width divided by eight, using the second derivative bound one. A positive factor selects its tip. Outside the tips, on $[0,\pi]$ the broad side is 1 before $\theta_0$ and 2 after it. On $[\pi,2\pi]$ it is 2 before $\theta_1$ and 0 after it. All possible labels are kept. Where the label is uncertain each possible restricted density is bounded from zero to the full pointwise upper bound. Thus no quadrature across an unknown corner is presumed smooth.

The next steps apply to each restricted density, to $f_0$, and to the three translation sources. Write $`|\Pi X-a_X|\le e_X`$ componentwise. For step vectors, a sum without integration weights runs over cells. The code stores the integral $`m_X=h\sum a_X`$, radius $`r_X=h\sum e_X`$ and bounds

```math
 v_X\ge\|X-\Pi X\|_2,\qquad
 d_X\ge\max(\|X-\bar X\|_2,\|a_X-\bar a_X\|_2),
```

where bars are angular means. For a restricted density take $v_X^2=h\sum (\text{cell range})^2/4$ by the variance bound. For a positive sum on disjoint supports the squared residuals with the squared coefficients may be added, since the cross covariances are nonpositive. For signed sums group positive and negative coefficients and use twice that sum. One can take

```math
 d_X^2=h\sum(|a_X|+e_X)^2+v_X^2-
             (|m_X|-r_X)_+^2/(2\pi).
```

By Parseval $`\|(KY)'\|_2=\|Y-\bar Y\|_2`$. The mean-zero Poincaré inequality on each cell, self-adjointness and orthogonal projection now give

```math
 |\langle X,KY\rangle-\langle\Pi X,K\Pi Y\rangle|
 \le(h/\pi)(v_Xd_Y+d_Xv_Y).
 \tag{5}
```

To obtain (5), split the difference into $\langle (1-\Pi)X,(1-\Pi)KY\rangle$ and $\langle (1-\Pi)K\Pi X,(1-\Pi)Y\rangle$. On each cell the norm of a mean-subtracted function is at most $h/\pi$ times the norm of its derivative. This handles the diagonal logarithmic singularity without sampling it.

On step functions $\Pi K\Pi$ is circulant. Its multiplier at $k=0$ is zero. At $k=1,\ldots,N-1$ it is

```math
 -\frac{\sin^2(\pi k/N)}{N\pi^2}
       \sum_{j\in\mathbb Z}|j+k/N|^{-3}.
```

Indeed the $k$-th discrete mode has Fourier support $k+jN$, with coefficient modulus $|\sin(\pi k/N)/(\pi(j+k/N))|$. Projection back supplies the second such factor. Retain $|j|\le64$. The omitted multiplier magnitude is at most $`1/(63^2\pi^2 N)<0.000027/N`$ by integral comparison. Thus the computed potential $p_X$ of $a_X$ has cellwise truncation error bounded by $0.000027 d_X\sqrt{N/(2\pi)}/N$. Let $\epsilon_X$ include arithmetic error as well. The maximum absolute entry of the full circulant matrix divided by $h$ is bounded by $`k_*=`$ the sum of the retained multiplier magnitudes divided by $2\pi$, plus $0.001$.

For a trial value $z$ consider $\int X(KY-z)$. Its nominal value is $`h\sum a_X(p_Y-z)`$. In addition to (5) the error is bounded by

```math
 h\sum\big(e_X|p_Y-z|+e_Y|p_X|\big)+
 k_*r_Xr_Y+\epsilon_Y(m_X+r_X)+\epsilon_X r_Y.
 \tag{6}
```

Here the test $X$ is nonnegative. Expand both factors about their nominal step functions to obtain (6). For the tip use $z=0$. For a mean use $`z=h\sum a_Xp_Y/m_X`$, cancel the nominal residual and divide the error by a lower bound on the true mass. These are the entries used in (1)–(3).

## 5. Arithmetic details for the universal test

The universal test is a computer-assisted proof. The native loop in `verify_all.py` uses IEEE 754 binary64 with explicit margins. It requires round-to-nearest, no fast math, no contraction, and correctly rounded basic operations including square root. Here are details to audit the margins. The subdivision endpoints are dyadic. The comparison with the decimal target in $`(1-T_{\rm target})B-(1+T_{\rm target})S`$ has the interval multiplication padding below, including the rounding of the target. The test on $2\pi(1-T_{\rm target})$ has an extra $10^{-10}$.

* Interval endpoints from arithmetic operations are extended by $10^{-12}(1+|x|)$ at each end. For a division the reciprocal is padded first. When $`\max q_i<1/4`$ the cosine quotient in (4) increases in the opposite length and decreases in each adjacent length. For example the derivative in $a$ of $(d^2-a^2-b^2)/(2ab)$ has numerator $`b^2-a^2-d^2<0`$ for $a,b,d\in[3/4,1]$. Evaluating the two corners costs less than $10^{-14}$ absolute error. Otherwise ordinary interval operations suffice.
* The trigonometric table uses the sine Taylor polynomial through degree 31 after quadrant reduction. Its analytic remainder is below $1.58^{33}/33!$. The stored $\pi$ differs by less than $5\cdot10^{-16}$. The reduced argument error is below $10^{-14}$, and Horner rounding is below $10^{-13}$ (at most 65 roundings times $2^{-53}$ times the absolute series sum, below 3, allowing also for the squared argument). For $|x|=|\cos\theta_k|\le0.85$ throughout a box, the sine coordinate $\pm\sqrt{1-x^2}$ is enclosed by its first-order expansion in $x$ with remainder at most $4(\text{radius})^2$, since $`\tfrac12(1-0.85^2)^{-3/2}<4`$. The additional $10^{-10}$ covers evaluation at the center and trig errors. In the direct interval branch the trig errors are absorbed by the operation padding. Cell comparisons and the interpolation remainder also have $10^{-10}$ slack.
* The cube root routine checks its own result with cubes at $\pm 10^{-10}$ and relative slack $10^{-13}$, clamping the input at 8 because $w\le2$. Relative product errors before taking cube roots are below $10^{-14}$, and the final bounds have $2\cdot10^{-9}$ slack. Values below the normal range would contribute less than $10^{-90}$ after the root. The averages of up to eight pieces add $10^{-12}$ radius. Summed cell masses and residual norm bounds have $10^{-9}$ slack and squared energies have $10^{-8}$. In combining densities an extra $10^{-10}$ is used per cell.
* For more detail on sizes, the transform is only entered for $l_i\ge0.6$, $s_0\le0.8$, $l_c\ge0.3$ and a certified window. For the tested boxes $N\le2048$. Even without using a small box width, each input density enclosure stays within $[0,2]$ up to padding. Only one tip can have a strictly positive lower density per subcell. For a valid shape the remaining broad lengths exceed $2\sqrt3H-S$, and all actual tip ratios lie in $[-1,2]$ since $s_i\le2\sqrt3 H$. For binary64 summation of up to 2048 nonnegative terms one can use relative error $2.3\cdot10^{-13}$, from $nu/(1-nu)$ with $u=2^{-53}$. For signed sums use this factor on the absolute sum.
* A conservative bound for the normwise relative error of one unnormalized FFT, relative to $\sqrt{N}$ times the input norm, is $10^{-11}$. Indeed the normalized exact butterflies are unitary, the twiddle error is below $3\cdot10^{-13}$ in modulus, and the complex multiply and additions cost less than $10^{-14}$ per normalized stage in operator norm. Multiply the per-stage bounds over at most 11 stages. To bound the error in a retained multiplier use $`|\delta\sin|<4\cdot10^{-14}`$ from the Horner bound, giving absolute multiplier error below $6\cdot10^{-11}$ (the smallest nonzero sine is at least $0.00153$). The rational sum for this multiplier has 129 nonnegative terms and uses dyadic arguments $j+k/N$. The normwise error for the two transforms and multiplication is below $10^{-10}$ times the joint input norm. Two real arrays are packed in one complex transform. The full multipliers are even. Truncation of the alias sums need not be even, so the omitted-tail error for the packed transform merits special attention below.

For clarity, the following are more detailed size and packing checks for those margins.

1. The loop checks $`|t_i|<9`$, nominal source samples of magnitude below 9 and nominal magnitude plus radius below 30 before using them. Each restricted density itself is between 0 and 2. For the mass additions the absolute sum times $h$ is at most $60\pi$. For the squared-energy additions it is at most $1800\pi$. A single restricted residual squared is at most $2\pi$ up to padding, so even the positive combined residual squared is below 1600. This gives absolute summation errors below $5\cdot10^{-11}$ and $2\cdot10^{-9}$ respectively, smaller than the allowances above. Square roots and the few scalar operations after summation have extra room within these allowances.
2. Let $m_k$ denote the truncated real multiplier, and split it into its even and odd parts under $k\mapsto N-k$. The even part has the same tail bound as before. The odd part mixes the two real arrays. Its magnitude, for $x=k/N$ and $k\ne0$, is exactly

```math
 \frac{\sin^2(\pi x)}{2\pi^2 N}\left|(64+x)^{-3}-(65-x)^{-3}\right|.
```

The reflected sum runs over $-65,\ldots,63$ after reindexing, leaving only the two displayed terms in the difference. Since $`1-(64/65)^3<0.046`$, the leakage into one cell is at most the odd multiplier norm times the Euclidean norm of the other array. This gives

```math
 \frac{0.046\cdot9\sqrt N}{2\pi^2 N\,64^3}<1.1\cdot10^{-8}
 \qquad (64\le N\le2048).
```

The roundoff bound above contributes at most $`10^{-10}\cdot 9\sqrt{2N}<5.8\cdot10^{-8}`$. Their sum is covered by the $10^{-7}$ in `errpot`. For an alternative check on the multiplier rounding estimate, the Horner forward error at fixed argument is at most $`65u\sinh(1.58)/(1-65u)<1.8\cdot10^{-14}`$, before adding the argument error. The $0.001$ slack on $`k_*`$ dominates both multiplier tails and summation errors.
3. The remaining scalar products in (6) use an extra absolute $2\cdot10^{-8}$. For example the nominal $h$-weighted absolute product sum is below 114 by Cauchy–Schwarz since the operator norm is at most one up to rounding. The nominal divisor for a mean is at least $0.3$, so $`|z|<381`$. The $h$-weighted absolute sum for the two first-order error terms is below 6000 by the same bounds and $e_X\le 2$, $e_Y\le30$. The product of radii times $`k_*`$ is below 10000 using $`k_*<4`$ (sum the harmonic series up to $N$, then the inverse-cube tail). These nonnegative additions and the division of the nominal dot product fit the stated slack. For the final comparisons the computed lower bound on the coefficient of $G$ in the upper test must be at least $0.01$. The final upper and lower bounds are widened by $10^{-8}$. To see why cancellation here is harmless, on a candidate shape $`\|f_0\|_\infty\le4`$ and $`\|K f_0\|_\infty\le (\pi/\sqrt3)\,4<8`$ by Cauchy–Schwarz on the modes. Thus the possibly negative upper numerator term from the trace is bounded below by $-16s_0\ge-12.8$ and the possibly positive lower numerator term is bounded above by 16. In a comparison capable of rejecting a candidate, the lower ratio cannot exceed $16\cdot2\pi$ and the upper ratio must be below that or negative. Hence even allowing a factor two on these sizes, rounding the nonnegative products and quotients (including division by $\lambda$) costs far less than $10^{-8}$ in the compared ratios. The positive terms being subtracted in the lower numerator or first denominator cannot substantially exceed the terms from which they are subtracted in a successful positive comparison. A negative lower numerator is never used to reject a nonnegative upper bound.

## 6. A threefold construction with a positive resistance

Use the exterior primitive

```math
 \Phi'(z)=(1-2cz^{-3}+z^{-6})^{1/3},\qquad \Phi(z)=z+O(z^{-2}),
 \qquad c=0.78492 .
```

The branch is one at infinity, with no residue. The cubed boundary tangent is $-2i(\cos(3\theta)-c)$. The tangent is constant in direction on each of six arcs, turning by $\pi/3$ at each simple boundary zero of the radicand, by the exterior corner exponent. The closed polygon is convex and simple since its side directions turn in this order, all six lengths are positive, and projection onto each side normal decreases then increases on the other five sides. The argument principle between the unit circle and a large circle gives one preimage for exterior points and none for interior points. The required normals are obtained up to rotation. Rotation symmetry of order three and reflection symmetry follow from the derivative. Take $p=0$.

Put $\phi=3\theta$, $\alpha=\arccos c$, $\beta=\arccos(-13/25)$, and $w=(2|\cos\phi-c|)^{1/3}$ in this section. Write $`S_k,L_k,J_k`$ for the integrals of $w\cos(k\phi)$ over $[0,\alpha],[\alpha,\pi],[\beta,\pi]$ respectively, and abbreviate the zeroth moments by $s,l,j$. The full lengths are $2s/3,2l/3$, so $T=(l-s)/(l+s)$. After dividing by the broad support distance the tip speed is $t=(2l+s)/(l+2s)$ and the broad speed is one. Section 1 gives

```math
 U=\sum_{k\ge1}B_k\cos(k\phi),\qquad B_k=-\frac{2(tS_k+L_k)}{3\pi k}.
```

Take $b=10^{-8}$. For $`u_s=\sum B_kS_k/s`$, $`u_l=\sum B_kL_k/l`$, set

```math
 G=\frac{2sl}{3(l-s)}(u_s-u_l-b(t-1)),\qquad
 d=b+\frac{3G}{2l}-u_l.
```

These are exact definitions satisfying both endpoint equations. The actual field is the exterior harmonic extension from §1 with trace $H(U+d)$, and $\Gamma=HG$.

For reproducibility the initial $S_k$ can be obtained with $z=(1-c)/2$ and

```math
 A_m=\sqrt z(4z)^{1/3}\mathrm B(m+1/2,4/3)
 {}_2F_1(1/2,m+1/2;m+11/6;z).
```

Substitution $\sin^2(\phi/2)=zx$ gives $`S_0=A_0`$, $`S_1=A_0-2zA_1`$ and reflection gives $`L_k(c)=(-1)^k S_k(-c)`$. For $`J_0,J_1`$ use Arb integration with $x=\pi-\phi$ of $(2(c+\cos x))^{1/3}$ and its product with $-\cos x$. Integrating the derivative of $\sin(k\phi)(\cos\phi-c)w$ gives

```math
 (3k+4)I_{k+1}=6kcI_k-(3k-4)I_{k-1}
   +\mathbf1_{I=J}\,6(c-\cos\beta)w(\beta)\sin(k\beta).
```

Write $a=(2(1-c))^{1/3}$, $h_+=(2(1+c))^{1/3}$ and $`D_*=2(ta+h_+)/(3\pi)`$. Monotonicity and integration by parts give bounds $`a/k,h_+/k,2h_+/k`$ for the three absolute moments at $`k>0`$. Thus $`|B_k|\le D_*/k^2`$, the trace tail after $M$ is bounded by $`D_*/M`$, and in a product sum $`\sum B_k I_k`$ the tail is at most $`D_* C_I/(2M^2)`$ for the respective moment constant.

The new check uses the value at a cut near the minimum of

```math
 q(x)=G/2+\tfrac13\int_x^\pi (U+d-b)w\,d\phi .
```

This is the broad primitive at a point reached from the midpoint towards the vertex. The moment $J$ certifies $q(\beta)$ directly. Split $[0,\pi]$ into $N=65536$ cells, take $M=2048$, and enclose the trace on each entire cell using the DFT value at its midpoint enlarged by

```math
 D_*/M + \frac{\pi}{2N}\sum_{k=1}^M k|B_k| .
```

This proves $`U+d-bt>0`$ up to $`x_0=9\pi/16>\alpha`$, including the complete tip half. On $[x_0,\pi]$ put $g=U+d-b$. A uniform lower bound on $q$ is

```math
 q(\beta)-\tfrac13\left(\int_{x_0}^{\beta}(-g)_+w+
                                \int_\beta^\pi g_+ w\right).
```

An upper bound is $`G/2+\tfrac13\int_{x_0}^\pi g_+ w`$. The code charges full intersected cells, using $w\le h_+$. The first bound is strictly positive after a loss below $8.73\cdot10^{-7}$. The added part of the second is below $`0.00377<G/2`$. On the rest of the broad half the primitive increases towards its exact endpoint $G$. The two halves of each side have equal integrals by reflection, and the reflected primitive is $G-q$. This proves all the partial constraints and $`T>0.75079472`$.

## 7. Sharp check for the entire threefold family

For a threefold polygon one can average a solution over its three rotations, keeping $b,G$ fixed. This centers the dilation and preserves every primitive inequality by convexity. The tip prevertices then occur in three equal pairs related by rotation, giving precisely the family above up to rotation and scale. Labeling the shorter alternate group the tips corresponds to $`0\le c<1`$ by monotonicity of the two weights extended by zero. In particular $T$ increases in $c$.

For $`l>s`$ the budget decreases with $b$, and so does $q(\beta)$, since $d-b$ depends increasingly on $G$. Substituting $b=0$ into that cut test gives a necessary inequality $Z\le0$ with

```math
 Z=\sum_{k\ge1}
 \frac{((2l+s)S_k+(l+2s)L_k)
       ((l+j)S_k-(j+s)L_k+(l-s)J_k)}{k}.
```

Indeed $q(\beta)|_{b=0}=-2Z/[9\pi(l-s)(l+2s)]$. The tail after $M$ is at most

```math
 \frac{((2l+s)a+(l+2s)h_+)
        ((l+j)a+(j+s)h_++2(l-s)h_+)}{2M^2}.
```

For each parameter interval $[x,z]$ the verifier uses midpoint moments and enlarges each $S_k$ by the larger absolute change of $S_0$ from the midpoint to an endpoint. This works because the weight on the tip arc, extended by zero, decreases pointwise. The broad weight increases, so the analogous $L_0$ change bounds changes of both $L_k$ and $J_k$. At $c=1$, $S_0=0$ and $L_0=4^{1/3}\mathrm B(1/2,5/6)$. Adaptive bisection certifies $`Z>0`$ over $[0.78495,1]$, with that last point used only for the limiting estimates. The cutoff contrast is below $0.75082520$. The negative control $c=4/5$ has $`u_s-u_l>0`$ but $`Z>0`$, hence admits the averaged equations for small positive resistance and fails the primitive test.

## 8. Reproduction and scope

The single file [verify_all.py](verify_all.py) contains the Python driver, the Arb checks, and the C++17 loop for the three-dimensional subdivision. It has no data-file inputs. Use Python 3 with `python-flint==0.9.0` and an IEEE binary64 C++17 compiler (`c++`) on the path. Run

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1 \
  python3 -B -u verify_all.py > verification_output.txt
```

The driver builds a temporary executable in the current directory, checks each exit status and sets one Arb thread. It contains no Python `assert` statements (all checks raise `ArithmeticError` or abort explicitly). The symmetric calculation uses rational subdivision endpoints and Arb balls, working at $2M+180$ bits for the recurrence and 105 bits for the final tests. The general calculation uses the error bounds in §§4–5. The native loop stores $W_i$ at indices 0–2, $X_i$ at 3–5, the window at 6 and translations at 7–9. Its variable `field` is $f_0$. An unresolved parameter box at depth 48 fails the run.

The [verbatim output](verification_output.txt) includes the expected rejection of the control, the threefold cover, and the complete general subdivision. The latter tests 4,120,397 boxes with 2,060,199 terminal boxes. This is an interval result for the instantaneous problem. It leaves open whether unequal cuts improve the threefold supremum.
