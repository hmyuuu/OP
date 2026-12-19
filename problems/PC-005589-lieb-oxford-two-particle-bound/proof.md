# Two electrons in three dimensions — a radial enclosure and angular stability

## Result and scope

Write $I(\rho)=\int_{\mathbb R^3}\rho^{4/3}$, $`U(\rho)=\frac12\iint \rho(x)\rho(y)/|x-y|\,dx\,dy`$. Take $\rho\ge0$ of mass two with $`I<\infty`$. Let $V_2$ be the minimum expected inverse distance for two points with common law $\rho/2$. Symmetrization preserves the cost. Write $C_{\rm rad}$ for the supremum of $(U-V_2)/I$ on radial densities, and $C(2)$ for the unrestricted supremum.

**Theorem 1.** With the decimal endpoints interpreted as rationals,

```math
 1.256557188<C_{\rm rad}\le 1.256557197,\qquad
 1.256557188<C(2).
```

The upper estimate covers arbitrary radial profiles, including hollow or disconnected supports. Its proof uses a computer-assisted bound for a continuous control problem. The lower estimate comes from a realizable radial density. Neither estimate assumes the existence of a radial maximizer.

**Theorem 2.** Let $\sigma$ be the spherical average of $\rho$ about a chosen origin. Each of the following conditions suffices for

```math
 U(\rho)-V_2(\rho)\le C_{\rm rad} I(\rho)
   -(C_{\rm rad}-1.2564)\big[I(\rho)-I(\sigma)\big].
 \tag{1}
```

* $\rho\le (11/4)\sigma$ almost everywhere and the degree-one spherical harmonic of $\rho$ vanishes on almost every sphere. In particular the harmonic condition holds for inversion symmetry.
* $\rho\le(5/4)\sigma$ almost everywhere and the degree-one spherical harmonic of the Coulomb potential vanishes on a sphere enclosing mass one.

A further sufficient condition is that all angular variation be confined to shells of total mass at most $2/5$ with $\rho\le8\sigma$ there. This version requires no centering condition.

There always exists a center with the median-sphere condition. The bound on angular variation must hold at the same center. The theorem excludes a strict improvement over the radial constant by any of these perturbations and gives a strict deficit for nonradial densities in these classes. It does not bound arbitrary angular concentrations by the radial constant. The unrestricted optimum remains unresolved.

### Comparison

The radial transport construction is classical. See Seidl, Benyahia, Kooi and Gori-Giorgi, [arXiv:2202.10800](https://arxiv.org/abs/2202.10800), equations (1.21)–(1.23) and Tables 1.2 and 1.3, which report 1.256. In the earlier [Molecular Physics paper](https://doi.org/10.1080/00268976.2015.1136440), also [arXiv:1508.01715](https://arxiv.org/abs/1508.01715), equation (60) reports 1.701052 in exchange units. Multiplying this quoted number by $\frac34(3/\pi)^{1/3}$ gives about 1.25632687. Theorem 1 improves both quoted benchmarks. The second comparison uses the displayed digits of a numerical trial. The radial enclosure here has width $9\cdot10^{-9}$.

For the full problem, [Rosenzweig](https://arxiv.org/abs/2608.17155) proves attainment and strict increase with particle number and [Di Marino and Lelotte](https://arxiv.org/abs/2607.11440) prove compact support of minimizers. Neither property implies spherical symmetry. [Yang](https://doi.org/10.5281/zenodo.23990201) gives a convergent finite-cell hierarchy and solves its eight-cell case. The computation below retains continuous radial mass. The proposal quotes the universal bound 1.5342 reported in [Li’s abstract](https://doi.org/10.1103/mqsm-pwgn). The later preprint [Pálsson](https://arxiv.org/abs/2612.12980) reports a universal bound below the ion-sphere value $\frac9{10}(4\pi/3)^{1/3}$. No universal estimate is used or improved here.

## 1. Reduction to a free scalar control

Let $R(s)$ be the increasing quantile of the radius in mass units $`0<s<2`$, and put $w=1/R$. The radial formulas are

```math
 U=\int_0^2 s w(s)\,ds,\qquad
 V_2=\int_0^1\frac{dx}{R(x)+R(2-x)},\qquad
 I=(4\pi)^{-1/3}\int_0^2 w^{4/3}(-w')^{-1/3}\,ds .
 \tag{2}
```

The last identity will only be used for absolutely continuous quantiles on interior intervals with the indicated change of variables valid. Averaging $1/|r\omega-t\nu|$ over either direction gives $1/\max(r,t)$ by integration in the cosine, proving the first formula. For the second, the distance is at most the sum of radii. For positive radii $a,b$, the identity

```math
 (a+b)^{-1}=\int_a^\infty\int_b^\infty 2(u+v)^{-3}\,dv\,du
```

shows that opposite quantiles minimize the expectation. Indeed the probability of both lower events is at least the positive part of the sum of their probabilities minus one, simultaneously attained by opposite quantiles. Opposite directions with a uniform axis realize equality for radial data. For general data we still have $`V_2(\rho)\ge V_2(\sigma)`$. Finally $ds=4\pi R^2\rho(R)dR$ proves the power identity.

For the upper bound one may start with bounded radial densities supported on a ball and bounded below there by a positive constant. Truncation of density and radius, addition of a small positive floor on the ball, and mass normalization approximate any radial density in $L^1\cap L^{4/3}$. The near part of the kernel is in $L^2$, so the near bilinear form is bounded by the product of $L^{4/3}$ norms by Young's inequality. The far part is bounded. Thus $U,I$ converge. Radius quantiles converge at continuity points of the limiting quantile, by bracketing the distribution functions. The opposite-quantile integrands are uniformly bounded, since radii enclosing mass at least one are bounded away from zero by Hölder's inequality and bounded $I$. Hence $V_2$ also converges.

For $a=w(x)\ge b=w(2-x)$ we have

```math
 \frac{ab}{a+b}=\min_{0\le z\le1/2}\{z^2a+(1-z)^2b\}.
```

The minimum occurs at $b/(a+b)$. Therefore $U-V_2$ is the maximum over measurable $z:[0,1]\to[0,1/2]$ of

```math
 L_z=\int_0^1 [(x-z^2)w(x)+(2-x-(1-z)^2)w(2-x)]\,dx .
 \tag{3}
```

The main point is to control **all** such functions in the upper bound. For a lower bound any one control suffices.

## 2. Two scalar differential equations

For a candidate constant $C$ set

```math
 A=C(4\pi)^{-1/3},\qquad K=4(A/3)^{3/4},\qquad K^4=64 C^3/(27\pi).
```

Minimizing $A u^{-1/3}+P u$ for $`u>0`$ gives $K P^{1/4}$. With $u=-w'/w$ this says

```math
 A w^{4/3}(-w')^{-1/3}\ge K P^{1/4}w+P w',
 \qquad u_{\rm eq}=\frac K{4P^{3/4}}.
 \tag{4}
```

Use $P(s)=p(s)$ on the first half and $P(s)=q(2-s)$ on the second half. On $[\epsilon,1]$, $\epsilon=10^{-15}$, solve

```math
 \begin{split}
 p'&=K p^{1/4}-x+z^2,\\
 q'&=2-x-(1-z)^2-K q^{1/4}.
 \end{split}
 \tag{5}
```

The omitted strip is treated by explicit inequalities, without any numerical integration near zero.

**Upper certificate.** Use $C=1.256557197$. On $0\le x\le\epsilon$ take
$p=x^{4/3}/10,\ q=2x$. These values initialize (5). On the strip the first derivative is at most the corresponding right hand side and the second is at least its right hand side, for every control. This follows from $`1<K<2`$, $x^{2/3}\le10^{-10}$. Integration of (4) by parts on both halves gives

```math
 C I \ \ge\ L_z+[p(1)-q(1)]w(1).
 \tag{6}
```

Here $p(x)w(x)\to0$ by the initial bounded-density assumption and $q(x)w(2-x)\to0$. It suffices to certify $p(1)-q(1)\ge0$ uniformly.

**Lower certificate.** Use $C=1.256557188$. On the strip take $z=0,\ p=2x,\ q=x/10$. Now the two derivative inequalities reverse. Continue by (5) for the piecewise constant control specified in Section 4. The verifier proves strict positivity of both solutions on $[\epsilon,1]$ and $`p(1)-q(1)<0`$. Define

```math
 w(s)=\exp\left(-\int_1^s \frac{K}{4P(t)^{3/4}}\,dt\right),\qquad R=1/w .
 \tag{7}
```

This enforces equality in (4). The endpoint singularities in the exponent are integrable since the initial functions are linear. Thus $R$ increases from a positive radius to a finite one with $`R'>0`$ almost everywhere and bounded away from zero. Pushing $ds$ forward by $R$ with uniform directions gives the admissible density $1/(4\pi R^2 R')$ at radius $R$, zero outside the shell. It is bounded and has mass two. Integration now gives $`CI\le L_z+[p(1)-q(1)]w(1)<L_z\le U-V_2`$. The certificate defines a trial without needing sampled density values or numerical integration of (7).

## 3. Why a finite check covers arbitrary controls

Use the upper initial conditions and write $G(z)=p(1)-q(1)$. Scalar comparison follows by applying Grönwall's inequality to the positive part of the difference on intervals of strict positivity. For $q$ it holds even down to zero since the state-dependent term is decreasing.

The first forward pass bounds $p$ from below with $z=0$, independently of the $q$ calculation. The result stays positive with $p(1)\ge0.12$. Thus every control has this property. There is a unique nonnegative solution for $q$, positive before $1$, since its forcing is at least $1-x$. Indeed on any compact interval ending before $1$ the positive forcing excludes a first zero. One takes the limit at $1$. Both solutions and their derivatives are uniformly bounded on the truncated interval.

A minimizing control exists. Extract weak-star limits $z,v$ of $`z_n,z_n^2`$ in $L^\infty$ along a minimizing sequence. The limit $z$ is admissible and $v\ge z^2$ by testing $(z_n-z)^2$ against nonnegative integrable functions. Equicontinuity gives uniformly converging solutions along a subsequence. The limiting integral equations use $v$ in place of $z^2$. Replacing $v$ by $z^2$ can only decrease $p$ and increase $q$ by scalar comparison, so $z$ attains the minimum.

Suppose the minimum is nonpositive and write $`z_*`$ for a minimizer. Then $q(1)\ge0.12$, so both states along this path are bounded away from zero. Also $q'\le 7/4-x$ implies

```math
 q(y)\ge 0.12-(1-y)(5/4-y/2).
 \tag{8}
```

This bound applies to the hypothetical minimizer even if a comparison trajectory ends much lower.

Along this path let

```math
 a=\frac K{4p^{3/4}},\quad b=\frac K{4q^{3/4}},\quad
 A_x=\exp\int_x^1 a,\quad B_x=\exp\left(-\int_x^1 b\right).
```

For variations towards another admissible control the first variation of $G$ is
$`\int_\epsilon^1 2[A_x z_*-B_x(1-z_*)]\delta z\,dx`$.
This follows by solving the two linearized equations with zero initial variation. Nearby controls on the segment give uniformly close solutions by Grönwall's inequality. Uniform positivity and the continuous state derivatives there justify differentiation. The pointwise minimizer of the corresponding quadratic lies in $[0,1/2]$. Taking a variation towards it gives

```math
 z_*(x)=\frac{B_x}{A_x+B_x}
       =\frac{1}{1+\exp\int_x^1(a+b)}\quad\text{a.e.}
 \tag{9}
```

We only need this necessary condition. No uniqueness or convergence of an iterative solver is assumed.

Start with cell bounds $[0,1/2]$. Both equations are increasing in the control. Integrating with the lower and upper controls bounds every trajectory in the input box, with (8) additionally available for the minimizer. Bounds on $a,b$ give new cell bounds by (9). Repeat finitely many times. The first four passes apply (8) at grid nodes to the lower $q$ bound. The last pass uses no such correction, so it bounds every trajectory in its input box.

### A quadratic error estimate

Take the piecewise constant midpoint $m$ of the **input** box to the last pass, rounded down. Subtract (5) for $m$ from (5) for $`z_*`$. Use the secant slope of $K y^{1/4}$ between the two $p$ trajectories for $\widetilde a$, and likewise for $\widetilde b$ with the $q$ trajectories. Use the derivative when they coincide. Both slopes lie in the last pass's derivative bounds by the mean value theorem. Solving the difference equations with these slopes gives exactly

```math
 G(z_*)-G(m)=\int_\epsilon^1
 \left[\widetilde A_x(z_*^2-m^2)+
 \widetilde B_x((1-z_*)^2-(1-m)^2)\right]dx ,
```

with the corresponding tilded exponentials. Complete the square about $`\widetilde z=\widetilde B_x/(\widetilde A_x+\widetilde B_x)`$. The integrand is bounded below by
$`-(\widetilde A_x+\widetilde B_x)(m-\widetilde z)^2`$.
The **output** cell bounds $`[L_i,H_i]`$ of the last pass enclose $\widetilde z$ by construction. Hence

```math
 G(z_*)\ge G(m)-\sum_i h_i(A_i^++1)
       \max\{(m_i-L_i)^2,(H_i-m_i)^2\},
 \tag{10}
```

where $A_i^+$ bounds $\widetilde A_x$ throughout cell $i$ of length $h_i$. The verified right side is positive, contradicting the assumed minimum. The quadratic loss allows a finer bound on the quotient than the resolution of the control values.

## 4. Certificate details and reproduction

Run `python3 -IS verify_all.py` from the directory containing the verifier. Only standard-library integer and rational arithmetic is used. The exact output is in `verification_output.txt`. The program refuses optimized mode. It also verifies that the strict lower test fails when its candidate constant is replaced by the upper endpoint.

Integers represent multiples of $1/Z$, $Z=10^{48}$, with downward and upward divisions by floor and ceiling. Machin's identity $\pi=16\arctan(1/5)-4\arctan(1/239)$ follows by the tangent addition formula with the angles in the first quadrant. Two alternating sums for each arctangent enclose $\pi Z$ between consecutive integers. Nested integer square roots give lower fourth roots. The upper endpoint for $K$ is checked by a fourth power.

The grid starts at $1$ and steps backwards by the lesser of $x/90$ and $\sqrt{x}/12500$, rounded down in fixed point and clipped at $\epsilon$. Reverse the nodes. There are 27,026 intervals. Use eleven enclosure passes as in Section 3, then the same midpoint control $m$ for both endpoint tests.

The routine `scalar` integrates one comparison equation at a time. With left state $Y$ and local coordinate $0\le t\le h$, either equation is

```math
 y'=\eta K y^{1/4}+f-t,\qquad \eta\in\{+1,-1\}.
```

The code stores the downward rounding of $f$ and adds one unit for its upper bound. All the following bounds are rounded outwards.

* For $p$, while $`0<y<16`$, use
  $Y+h\min(0,f-h)\le y\le Y+h\max(0,2K+f)$.
  Verifying strict containment justifies this by first exit. Tighten the upper bound twice by substituting its fourth root for $2$.
* For $q$, $f-h\ge0$, so $y\le Y+hf$ and $y\ge Y-hK(Y+hf)^{1/4}$ while positive. Again strict positivity is checked.
* On these intervals enclose $y'$ by substitution and $D=\eta K/(4y^{3/4})$ by monotonicity. Then $y''=Dy'-1$. During enclosure passes use $`Y+h y'(0)+h^2 y''([0,h])/2`$ as an interval for the next state. The endpoint evaluations at $m$ instead use $y''(0)$ and add a third-order remainder using

```math
    \frac{h^3}{6}y'''([0,h]),\qquad y'''=D\left(y''-\frac{3(y')^2}{4y}\right).
```

  The bounds on $|D|$ for the lower and upper comparison solutions enclose the required derivatives in the intervening trajectories. Each step starts from the rounded comparison endpoint. Order preservation justifies propagation without treating that endpoint as exact data for the unknown path.
* For backward products use $1+t+t^2/2\le e^t\le1+t+t^2/(2-t)$ for $`0\le t<1`$, from the power series. Each cell exponent is bounded using the cell length and bounds on the integrand. The upper control bound uses the smaller integral from the right endpoint and the lower control bound the larger integral from the left endpoint. The upper weight in (10) uses the left endpoint as well.

The lower bound on $G(m)$ for the upper test exceeds $7.28\cdot10^{-9}$. The subtracted sum is below $5.99\cdot10^{-9}$. With the changed strip and smaller $C$, the upper bound on the trial gap is below $-1.27\cdot10^{-9}$. These are bounds on the pressure gaps. Both decimal endpoints in Theorem 1 already account for the errors.

## 5. Finite nonradial perturbations

Here is a separate analytic proof of Theorem 2. Put $g=\rho-\sigma$, and let $`\phi=g*|\cdot|^{-1}`$. The linear Hartree term vanishes by spherical averaging. Section 1 gives

```math
 U(\rho)-V_2(\rho)\le U(\sigma)-V_2(\sigma)+U(g).
 \tag{11}
```

Write $d\omega$ for probability measure on the unit sphere. At points where $\sigma=0$ take $g^2/\sigma^{2/3}=0$. For either cap $T$ in the theorem, Taylor's formula gives

```math
 I(\rho)-I(\sigma)\ge \beta\int g^2\sigma^{-2/3},\qquad
 \begin{array}{c|cc}
 T&5/4&11/4\\ \hline
 \beta&211/1000&106/625
 \end{array}
 \tag{12}
```

Indeed the remainder ratio
$(v^{4/3}-1-\frac43(v-1))/(v-1)^2$ is decreasing for $v\ge0$, since the integral remainder averages the decreasing second derivative on the segment from $1$ to $v$ with weight $1-t$. Use continuity at $0,1$. Evaluate at $T$ by cubing and use the vanishing angular average of $g$ to remove the linear term.

We show that

```math
 U(g)\le \left(\frac{8M^2}{27\pi\lambda^4}\right)^{1/3}
            \int g^2\sigma^{-2/3},
 \tag{13}
```

with $(M,\lambda)=(2,5/2)$ for the first condition of Theorem 2 and $(1,3/2)$ for the degree-one mode under the second condition. Higher modes always allow $(2,5/2)$. When the modes are combined, take the larger constant. Both constants are strictly below $`1.2564\,\beta`$ for the corresponding caps, as checked in the verifier. Equations (11)–(13) then imply (1).

### Proof of the angular estimate

The identity

```math
 \int|\nabla\phi|^2=4\pi\int g\phi=8\pi U(g)
 \tag{14}
```

follows from $-\Delta |x|^{-1}=4\pi\delta_0$ by integration by parts for smooth compactly supported data. The kernel identity follows from its flux on spheres. For general data approximate in $L^1\cap L^{4/3}$. The bilinear continuity in Section 1 makes the gradients Cauchy in $L^2$, and local $L^1$ convergence of potentials follows by integrating the absolute kernel on bounded sets. This yields (14) by passage to the limit.

Expand $\phi$ in real spherical harmonics orthonormal for $d\omega$. The constant harmonic vanishes since $g$ has mean zero on spheres. Radial convolution preserves degree, in particular any missing degree-one component. For a coefficient $f(r)$ of degree $\ell$, put $t=\log r,\ u(t)=r^{1/2}f(r)$. Its contribution to the gradient energy divided by $4\pi$ is

```math
 \int_0^\infty(r^2 |f'|^2+\ell(\ell+1) f^2)\,dr
   =\int_{\mathbb R}(|u'|^2+(\ell+1/2)^2u^2)\,dt .
```

Here one uses orthogonality and the spherical Laplacian eigenvalues $\ell(\ell+1)$ for the negative Laplacian, obtained by separating homogeneous harmonic polynomials. The cross term in $(u'-u/2)^2$ integrates to zero. Indeed for $\ell\ge1$ finite energy gives $u,u'\in L^2$ and hence vanishing at both ends. These mode identities extend by the gradient approximation above, or by first expanding on bounded annuli.

On the line, or on a half-line with zero trace at its finite endpoint, we have

```math
 \int(|u'|^2+\lambda^2 u^2)\,dt
 \ge 3(\pi/4)^{2/3}\lambda^{4/3}\left(\int |u|^6\,dt\right)^{1/3}.
 \tag{15}
```

To see this take $`B=\max |u|>0`$. Subtract $\lambda^2 B^{-4}\int |u|^6$ from the left. The remainder is at least

```math
 2\lambda\int |u'||u|\sqrt{1-|u|^4/B^4}\,dt
 \ \ge\ 4\lambda\int_0^B v\sqrt{1-v^4/B^4}\,dv
 =\lambda\pi B^2/2 .
```

The second step counts the ascent and descent from the maximum to zero. Minimizing the sum of the two bounds in $B$ gives (15). The zero function is immediate.

On any such interval with radial mass at most $M$, Hölder gives

```math
 \int r^2\sigma^{2/3}f^2\,dr
 =\int (r^3\sigma)^{2/3}u^2\,dt
 \le (M/(4\pi))^{2/3}\left(\int |u|^6\,dt\right)^{1/3}.
```

For degrees at least two use the full line with $M=2,\lambda=5/2$. In the median-sphere case, each degree-one coefficient vanishes at the dividing radius since $\sigma$ contributes only a radial potential. Split there and use $M=1,\lambda=3/2$ on each half-line. Summing by orthogonality gives

```math
 \int\sigma^{2/3}\phi^2\le
 \max_{M,\lambda}
 \frac{(M/(4\pi))^{2/3}}{3(\pi/4)^{2/3}\lambda^{4/3}}\int|\nabla\phi|^2
```

over the applicable pairs. Weighted Cauchy–Schwarz on $2U(g)=\int g\phi$ and (14) now give (13), including the factor $2\pi$ multiplying the last displayed coefficient.

### Angular variation on shells of small mass

The weight in (13) can be chosen to depend on the actual power cost on each sphere. This gives a criterion without a prescribed pointwise cap. At any center set

```math
 G(r)=\int g(r\omega)^2\,d\omega,\qquad
 J(r)=\int\rho(r\omega)^{4/3}\,d\omega-\sigma(r)^{4/3},\qquad
 W(r)=G(r)/J(r)
```

where $W=0$ if $J=0$. In that case strict convexity implies $g=0$ almost everywhere on the sphere. Define $`M_W=4\pi\int r^2 W(r)^{3/2}\,dr`$. If this is finite then the proof of (13) with $\sigma^{2/3}$ replaced by $W$, using all degrees $\ell\ge1$ on the full line, gives

```math
 U(g)\le
 \left(\frac{8M_W^2}{27\pi(3/2)^4}\right)^{1/3}
 [I(\rho)-I(\sigma)].
 \tag{16}
```

Indeed the weighted square integral of $g$ is exactly $`4\pi\int r^2J(r)\,dr`$, and the integral of $W^{3/2}$ supplies the mass in Hölder's inequality. Thus (1) follows whenever the coefficient in (16) is at most $1.2564$.

For example, let $S$ be a measurable set of radii with $`4\pi\int_S r^2\sigma\,dr\le 2/5`$, and suppose $\rho=\sigma$ off these shells and $\rho\le8\sigma$ on them. The argument of (12) at $T=8$ permits $\beta=23/200$. Hence $W\le\sigma^{2/3}/\beta$ on $S$ and is zero elsewhere. Substituting $M_W\le(2/5)\beta^{-3/2}$ into (16) gives (1), with the numerical comparison checked by the verifier. This result requires no degree-one cancellation.

### Choosing a median center

For a center $c$ and radius $`R>0`$, the degree-one condition is equivalent to

```math
 F(c,R)=\int \frac{R^2(x-c)}{\max(R,|x-c|)^3}\rho(x)\,dx=0 .
 \tag{17}
```

In fact integrating $\omega/|R\omega-y|$ with $d\omega$ gives $Ry/(3\max(R,|y|)^3)$ by integrating the cosine. This formula also proves continuity of the degree-one coefficients for positive radii, so their point values coincide with the traces used in (15).

First take a strictly positive density, so the mass-one radius $R(c)$ is unique and continuous by strict increase and continuity of the ball masses. For $|c|\to\infty$, $R(c)/|c|\to1$, by enclosing more than one unit of mass in a fixed ball about zero. The integrand vector in (17) before multiplying by the density has norm at most one. Its dot product with $c/|c|$ tends to $-1$ uniformly on each fixed bounded set. Hence $F(c,R(c))$ points inward on a sufficiently large sphere. It must have a zero in the ball. Otherwise the map sending $c$ to the normalized vector $F(c,R(c))$ times the ball radius would have a fixed point by Brouwer, contradicting the inward sign.

For a general density mix in a vanishing positive fraction of a fixed everywhere positive density of mass two. The inward estimate is uniform for this tight family, so the centers can be kept in a common compact ball. The radii are bounded above by tightness and away from zero by uniform absolute continuity of the integrals. Pass to a convergent subsequence of centers and radii. The ball boundaries are null for the limiting density and the vector kernel is bounded and continuous for positive radii. This gives both the median condition and (17) in the limit.

Thus centering is always possible. A density exceeding the radial supremum would have to violate the $5/4$ cap at every such center. Controlling that remaining class, or exhibiting a better nonradial density, is the missing step for the original problem.
