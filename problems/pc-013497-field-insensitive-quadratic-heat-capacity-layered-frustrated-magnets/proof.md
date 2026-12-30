# How much quadratic heat capacity can spiral and frozen-spin modes supply?

**PC-13497 · Partial Result**

## 1. Statement and scope

All energies, including exchange constants and normal-mode energies, are divided by $k_B$ and expressed in K. Write $h=g\mu_B B/k_B$ for a field normal to the layer. Write $V=C/T^2$ per mole of magnetic sites in $\mathrm{J\,mol^{-1}K^{-3}}$. Use $R_g=N_A k_B$ for the gas constant. All bounds below refer to specified quadratic theories in the two-dimensional thermodynamic limit.

**Theorem A (microscopic harmonic exclusion).** Take one triangular Bravais layer, one spin of length 1 per cell, any real isotropic exchanges through third neighbors, and a positive easy-plane single-ion term. Use the quantized harmonic expansion about the energy-minimizing single-$Q$ cone described below. Suppose

* $Q=(2\phi,0)$ minimizes the exchange transform, $c=\cos\phi\in[0.540,0.552]$, with $\phi\in(0,\pi/2)$ and nearest-neighbor distance 1.
* $H=J(0)-J(Q)\ge160$ K. Here $H$ is an exchange energy.
* The zero-field rotating-frame energy at momentum $Q$ is $\Delta\ge12$ K.

Then for **every** such exchange triple and $|h|\le10$ K,

$$
\begin{aligned}
V_{\rm sp}(T,h)&<0.0145 &&(0.35\le T\le0.50\ {\rm K}),\\
V_{\rm sp}(0.35,0)&<0.0135,\\
V_{\rm sp}(0.35,0)-V_{\rm sp}(0.35,h)&<0.00060 .
\end{aligned}
\tag{1}
$$

These are full Brillouin-zone bounds. They include the exchange boundary with a continuous curve of minima. Off that boundary the cone has one acoustic branch. Achieving a finite limiting $V_{\rm sp}(0^+,h)\ge0.026$ requires $0<2-J_2/J_3<0.005$. Even that tuning cannot achieve the same magnitude in the interval in (1). On the boundary the harmonic law becomes $C\sim{\rm const}\,T^{3/2}$ for the selected cone.

**Theorem B (frozen-spin test).** For the unpinned three-rotation Halperin–Saslow (HS) theory of §7, with isotropic inertia and arbitrary real symmetric positive gradient matrix of directional condition number at most $\kappa$, let $x=|h|/T$. Then

$$
\frac{V_{\rm HS}(T,h)-V_{\rm HS}(T,0)}{V_{\rm HS}(T,0)}
\ \ge\ \frac{\int_0^x (xy-y^2)[-f'(y)]\,dy}{12\zeta(3)(\kappa+2)},
\qquad f(y)=\left(\frac{y}{2\sinh(y/2)}\right)^2,\quad f(0)=1 .
\tag{2}
$$

The bound is sharp for each $x$ and $\kappa$. It exceeds 0.82 at $x\ge26$ if $\kappa\le4$. The denominator accounts for all three polarizations. Equation (2) applies to the ideal continuum and to its joint low-energy scaling limit under the conditions in §7.

**Corollary (conditional heat budget).** At $T=0.35$ K suppose the total magnetic $V$ is 0.026 in zero field and changes by at most 5% at a field with $9.1\le |h|\le10$ K. Assume additive nonnegative contributions with the spiral bounds (1) and the HS bound (2) for $\kappa\le4$. More than **17.5%** of the zero-field heat must be outside these two contributions. The lower bound rises to **39%** if the remaining contribution is field invariant. Section 8 gives the inequality for other tolerances.

### Physical inputs and prior work

The [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-013497/) includes both NiGa₂S₄ and SCGO. The quantitative example here is NiGa₂S₄. The [original experimental report](https://doi.org/10.1126/science.1114727) (Figs. 2–4) motivates a pitch near $(0.158,0.158)$ in reciprocal coordinates and calorimetry down to 0.35 K in fields up to 7 T. With primitive bonds $(1/2,\pm\sqrt3/2)$ the two reciprocal coordinates of $Q$ both equal $\phi/(2\pi)$. The [HS proposal](https://arxiv.org/pdf/0805.3347) after Eq. (5) quotes 0.026 for the low-temperature coefficient. Its field section already identifies a quadratic soft branch and an eventual linear heat capacity. The [ESR analysis](https://arxiv.org/pdf/1002.3068) §§4.2–4.4 already reports a large amplitude shortfall at one $J_2=0$ fit and a nearly field-independent acoustic slope. Its $g_\parallel=2.08$ gives $h\simeq9.78$ K at 7 T using the [CODATA constants](https://physics.nist.gov/cuu/Constants/Table/allascii.txt). The [triangular exchange phase diagram](https://arxiv.org/abs/2108.09120) already identifies the ring degeneracy at $J_2=2J_3$.

The new claims here concern the uniform finite-temperature exclusion, the bound on cancellation in field, and the sharp HS inequality with polarization mixing. The thresholds in Theorem A form a test region containing the ESR example (§4). They describe the model region tested here. In particular $\Delta$ refers only to the mode at $Q$ and allows other momenta to be gapless. The 5% tolerance and stiffness ratio 4 are illustrative hypotheses. No pointwise experimental error bars or stiffness ratio are inferred here.

## 2. Microscopic Hamiltonian and the oscillator count

Use the spin-one Hamiltonian

$$
\mathcal H/k_B=\tfrac12\sum_{i,\delta}J_\delta\,{\bf S}_i\cdot{\bf S}_{i+\delta}
+D\sum_i (S_i^z)^2-h\sum_i S_i^z,\qquad D>0.
$$

Each of the three shells has six directed bonds with value $J_1,J_2,J_3$ respectively. Set $J(k)=\sum_\delta J_\delta\cos(k\cdot\delta)$. We use the leading classical spin Hessian with unit spin length, a canonical pair of azimuth and $z$ component per site, and Bose quantization of that Hessian. No claim of a controlled small error at spin one is made. Parameters are held fixed during temperature differentiation.

For a classical texture with mean $z$ component $m$, Fourier orthogonality and the exchange minimum give a per-site lower bound $J(Q)/2+Hm^2/2+Dm^2-hm$. Indeed the uniform $z$ component costs an extra $Hm^2/2$ and the mean square exceeds the square of the mean. The cone with azimuth $Q\cdot i$ and uniform $m=h/(H+2D)$ attains the optimized bound. Here $|m|\le1/16$. For incommensurate $Q$ use the infinite lattice energy density, equivalently periodic wave vectors tending to $Q$ with boundary errors vanishing for finite-range couplings.

Set $G(k)=J(k)-J(Q)$ and

$$
 A=\tfrac12[G(k+Q)+G(k-Q)],\qquad d=\tfrac12[G(k+Q)-G(k-Q)],\qquad B_k=G(k)+2D .
$$

Write the fluctuations as $\theta_i,\eta_i$ in azimuth and $z$ component. With $\rho^2=1-m^2$, the in-plane radius is $\rho-m\eta_i/\rho-\eta_i^2/(2\rho^3)+O(\eta_i^3)$. Inserting this and expanding the bond cosine gives the azimuth energy $\rho^2\sum_{i,\delta}(-J_\delta\cos Q\delta)(\theta_{i+\delta}-\theta_i)^2/4$. The longitudinal Hessian is $J(k)+2D+[m^2(J(Q)+A)-J(Q)]/\rho^2$. The mixed energy is $m\sum_{i,\delta}J_\delta\sin(Q\delta)\eta_i\theta_{i+\delta}$, where $Q\delta$ denotes a dot product. Its Fourier multiplier is $-imd$ for the convention $\theta_i\propto e^{ik\cdot i}$.

The Hessian diagonals are therefore $\rho^2 A,B_k+m^2 A/\rho^2$. Hamilton's equations shift both dynamical eigenvalues by $-imd$ from $\pm i\sqrt{\rho^2 A B_k+m^2 A^2}$. The unordered positive energies at opposite momenta are

$$
 E_\pm=\sqrt{(1-m^2)A B_k+m^2 A^2}\ \pm |md|,\qquad E_0=\sqrt{A B_k}.
\tag{3}
$$

They are nonnegative since $A\ge |d|$. At zero field $\Delta^2=2D[H+G(2Q)]/2$. A single canonical pair gives one oscillator per momentum. Using both signs in (3) requires **averaging**. The geometric series for a harmonic oscillator gives heat $k_B f(E/T)$ by differentiating $E/(\exp(E/T)-1)$ in the chosen units. Hence with normalized reciprocal average $\langle\cdot\rangle$,

$$
 V_{\rm sp}(T,h)=\frac{R_g}{T^2}\left\langle\frac{f(E_-/T)+f(E_+/T)}2\right\rangle .
\tag{4}
$$

The continuous value of $f$ at zero is harmless for isolated zero modes. The three rotated choices of $Q$ label domains. Each domain contributes according to its volume fraction. Fixed volume-weighted mixtures of these cones obey the same bounds.

## 3. Exchange reduction to two nonnegative functions

Let $X=k_x/2,\ Y=\sqrt3\,k_y/2,\ z=\cos X,\ y=\cos Y$. Summing the three pairs of opposite bonds in each shell yields

$$
\begin{aligned}
 s&=2z^2-1+2zy,\qquad p=2y^2-1+2(4z^3-3z)y,\\
 t&=8z^4-8z^2+1+2(2z^2-1)(2y^2-1)=2s^2-2s-2p-3,\\
 J(k)&=2(J_1s+J_2p+J_3t).
\end{aligned}
$$

At $Q$, $z=c,y=1$. Write $u=s-s_Q,\ v=p-p_Q,\ w=c+1/2$. Along $y=1$, $s'=4c+2$ and $p'=24c^2-6$ at $z=c$, so $p'/s'=3(2c-1)=L$. Stationarity eliminates the term linear in $u$ after replacing $v$ by $(v-Lu)+Lu$. Thus

$$
 G=4J_3 u^2-2(2J_3-J_2)(v-Lu)=(4J_3-b)u^2+bF,\quad b=2(2J_3-J_2)/w .
$$

Direct expansion gives the crucial sum of squares

$$
 F=u^2-w(v-Lu)=
 [2(z^2-c^2)+(1-2c)(zy-c)+y^2-1]^2
 +(1-y^2)[y+(1-2c)z]^2.
\tag{5}
$$

Both coefficients are nonnegative. At $z=-1/2,y=1$, $F=0$ while $u\ne0$, forcing $4J_3-b\ge0$. On $u=0$ choose $y$ just below 1 and solve $z^2+zy=c^2+c$ by its positive root near $c$. The second square in (5) is strictly positive there, forcing $b\ge0$. Since $H>0$, $J_3>0$. Conversely these signs with stationarity suffice for a global minimum. Using $u(0)=2(1-c)(2+c)$ and $F(0)=9(1-c)^2$, define

$$
 R(k)=\frac{(z^2-c^2+zy-c)^2}{(1-c)^2(2+c)^2},\quad
 S(k)=\frac{F}{9(1-c)^2},\quad
 \lambda=\frac{9b(1-c)^2}{H}.
$$

Then
$$
 g(k)=G(k)/H=(1-\lambda)R(k)+\lambda S(k),\qquad 0\le\lambda\le1 .
\tag{6}
$$

Here $g(k)$ is unrelated to the magnetic $g$ factor. At $2Q$ the two values are $c^2(2c+1)^4/(2+c)^2$ and $(2c+1)^2(4c^2-1)^2/9$. Both increase on the pitch interval. Evaluation at $0.552$ gives $(1+R(2Q))/2<0.96$ and $(1+S(2Q))/2<0.52$. By the gap hypothesis and the tangent at zero to a reciprocal affine function,

$$
 2DH=\frac{\Delta^2}{(1+g(2Q))/2}
 \ge\frac{144}{0.96-0.44\lambda}\ge150+68\lambda .
\tag{7}
$$


## 4. Acoustic coefficient and its nonuniform limit

Only $k=0$ modulo reciprocal translations gives $A=0$. To see this first take $\lambda<1$. Both shifted $R$ values must vanish. Subtract their unsquared numerators to get $\sin X(2c\cos X+y)=0$. When $\sin X=0$, the original equations require $y=\cos X$, the origin modulo the periods. Otherwise substituting $y=-2c\cos X$ into their average gives $1-2c^2-c-\cos^2 X=0$, impossible for $c>1/2$. For $\lambda=1$, use the two shifted copies of (5). If $|y|<1$, they require $y=(2c-1)\cos(X\pm\phi)$ for both signs, so $\sin X=0$. By shifting $(X,Y)$ by $(\pi,\pi)$ if needed take $\cos X=1$. The first bracket becomes $2c^2-c-1\ne0$. For $|y|=1$ take $y=1$ by the same translation. The required shifted cosines each belong to $\{c,-1/2\}$. Equal cosines force $\sin X=0$ and then $\cos X=1$. Unequal ones would require $\cos(3\phi)=-1/2$, excluded since $4c^3-3c<-0.9$ throughout the interval. This proves the assertion. By (3) and $D>0$ all other modes have positive energy.

For $\lambda>0$, expansion of (6) about $Q$ gives

$$
 A/H=X_\lambda k_x^2+Y_\lambda k_y^2+O(|k|^4),\qquad d=O(|k|^3),
$$

$$
 X_\lambda=(1-\lambda)r_x+\lambda s_x,\quad Y_\lambda=\lambda s_y,\quad
 r_x=\frac{(1+2c)^2(1+c)}{4(1-c)(2+c)^2},\quad
 s_x=\frac{(1+2c)^2(1+c)}{36(1-c)},\quad
 s_y=\frac{(1+2c)^2}{12}.
$$

Indeed the linear changes of the unsquared real numerators of $R,S$ are both $-(2c+1)\sin\phi\, k_x/2$. The imaginary square of $S$ contributes $3[1+(1-2c)c]^2 k_y^2/4$ before division. Odd terms cancel in $A$. The squared principal energy slopes are $H(H+2D)(1-m^2)$ times $X_\lambda,Y_\lambda$. The reciprocal measure near zero is $(\sqrt3/2)d^2k/(2\pi)^2$ per spin. Rescaling momenta by the two slopes and by $T$ in (4) gives

$$
 \alpha(h)=\lim_{T\downarrow0}V_{\rm sp}(T,h)=
 \frac{P}{H(H+2D)(1-m^2)\sqrt{X_\lambda Y_\lambda}},
 \qquad P=\frac{3R_g\zeta(3)\sqrt3}{2\pi}.
\tag{8}
$$

Here $\int_0^\infty y f(y)dy=6\zeta(3)$ follows by integrating $f(y)=y^2\sum_{j\ge1} j e^{-jy}$ termwise. For fixed parameters the rescaled integrand is dominated near zero by $f(a|k|/T)$ before rescaling for some $a>0$, and the exterior is exponentially small by compactness. This justifies the limit. At fixed $\lambda>0$ the field ratio $1/(1-m^2)$ is at most $256/255$.

All three curvatures increase with $c$ (differentiate their logarithms), and $r_x>s_x$. They exceed $0.561,0.40,0.36$ respectively. If (8) reaches 0.026 then
$$
 \lambda X_\lambda s_y\le\left(\frac{P}{0.026\cdot160^2(255/256)}\right)^2.
$$
First this gives $\lambda<0.0011$, then $X_\lambda>0.56$, then $\lambda<0.00078$. Eliminating $b$ in (6) gives
$$
 2-J_2/J_3=\frac{(2c+1)\lambda}{\lambda+9(1-\lambda)/(4(2+c)^2)}<0.005 .
$$

This tuning is accessible within the assumed model. For example fix $c=0.545$, $H=180$, $D=1$. For any $0\le\lambda\le1$ set $b=\lambda H/[9(1-c)^2]$, $4J_3=b+(1-\lambda)H/u(0)^2$ and $J_2=2J_3-bw/2$. Choose $J_1$ by stationarity, possible uniquely since $s'\ne0$. The signs in (5) certify minimality and $\Delta^2\ge DH=180$. As $\lambda$ tends to zero from above, (8) diverges, while (1) holds uniformly.

For $\lambda=0$, averaging the two shifted squares gives
$$
 A/H=r_x k_x^2+\frac{9c^2 k_y^4}{64(1-c)^2(2+c)^2}+o(k_x^2+k_y^4).
$$
The $k_y^4$ term follows from $c(\cos Y-1)$ at $X=0$. The average is even in each coordinate. Now $|d|\le A$, so the shift in (3) is lower order than $\sqrt A$. Rescale $k_x=T u_1,\ k_y=\sqrt T u_2$. The limiting integral for $C/T^{3/2}$ has kernel $f$ evaluated at the square root of the displayed weighted polynomial in $u_1,u_2$ times $\sqrt{H(H+2D)(1-m^2)}$. It is positive and finite. The same compactness argument with a local lower bound proportional to $\sqrt{k_x^2+k_y^4}$ proves convergence. This shows why (8) fails to approximate the finite-temperature answer uniformly as the transverse velocity tends to zero.

**Calibration.** Take $(J_1,J_2,J_3,D)=(-4.56,0,22.8,0.8)$ K as in the ESR analysis, and solve for the exact pitch near $57^\circ$. Along $y=1$ stationarity becomes $32c^3-8c-(2+4c)/5=0$ with a root between 0.5458039891 and 0.5458039892 by opposite signs and positive derivative there. In this case $b=4J_3/w$, so both minimum tests hold. Substitution gives

| Quantity | Certified interval |
|---|---|
| $H$ in K | $(183.27,183.28)$ |
| $\lambda$ | $(0.8834,0.8835)$ |
| $\Delta$ in K | $(12.80,12.81)$ |
| $\alpha(0)$ | $(0.0006537,0.0006539)$ |

The field ratio here is below 1.003. This example explains why a weak field response alone can be misleading. The missing amplitude is large even though the acoustic velocity barely changes.

## 5. Lower energy bounds valid throughout the parameter region

For either endpoint function $j=R,S$ write $g_j=j(k)$, $p_j=j(k+Q)$, $q_j=j(k-Q)$, $a_j=(p_j+q_j)/2$, and
$$
 L_j=\frac{255}{256}(160^2g_j+\ell_j),\qquad (\ell_R,\ell_S)=(150,218).
$$
For mixtures use the same weights as (6) on all these quantities, dropping the subscript. Set $\beta=|m|H\in[0,10]$. From (3) and (7),
$$
 E_+\ge\sqrt{La},\qquad E_0\ge\sqrt{La},\qquad
 E_-\ge\sqrt{a(L+\beta^2a)}-\beta |p-q|/2 .
\tag{9}
$$
For fixed $\beta$ each right side is concave in the mixing weight. The geometric mean is concave on nonnegative inputs by Cauchy–Schwarz, and minus an absolute value is concave. Thus the smaller of the endpoint bounds is valid. This is essential because the extrema of the heat cannot in general be located by comparing just two integrated endpoint heats.

At an endpoint write the last expression as
$$
 \sqrt{La+\beta^2a^2}-\beta a+\beta\min(p,q).
$$
The first two terms together decrease with $\beta$ and increase with $L,a$ by direct differentiation or rationalization. Hence on $\beta\in[r-2,r]$ use the lower bound
$$
 \sqrt{La+r^2a^2}-ra+(r-2)\min(p,q),\quad r=2,4,6,8,10.
\tag{10}
$$
Take the minimum over the five intervals. Both (9) for the hard partner and (10) use only **lower** bounds for the three exchange values. This avoids subtracting a separately overestimated splitting from a small mode energy.

### A bound on compensation

One also needs a small upper bound on the possible **decrease** of (4). The function $t\mapsto f(\sqrt t)$ is convex. Indeed $F_0(t)=\sinh(\sqrt t/2)/(\sqrt t/2)$ has series coefficients $a_n=1/[4^n(2n+1)!]$. Its logarithmic derivative is the mean of $(n+1)a_{n+1}/a_n=1/[8(2n+3)]$ under weights proportional to $a_nt^n$. This mean decreases since its derivative with respect to $\log t$ is the covariance of a decreasing sequence with $n$, nonpositive by pairing two independent copies. Thus $F_0^{-2}$ is log convex and convex, with the endpoint covered by continuity.

By Jensen's inequality and (3), with $x=E_0/T$,
$$
 \tfrac12[f(E_+/T)+f(E_-/T)]\ge
 f\left(\sqrt{x^2+2\beta^2 a^2/T^2}\right).
$$
Here $|d|\le A$ and $f$ decreases. Also $0\le-(\log f)'(x)=\coth(x/2)-2/x\le1$ by $\tanh u\le u$ and $e^x-1\ge x$. Since $E_0^2\ge150a$, the increase in the argument is at most $\beta^2 a^2/(T^2x)\le100T^2 x^3/150^2$. Using $1-e^{-v}\le v$ and continuity at zero yields
$$
 V_{\rm sp}(T,0)-V_{\rm sp}(T,h)\le
 R_g\frac{100}{150^2}\left\langle x^3 f(x)\right\rangle .
\tag{11}
$$


## 6. Finite interval certificate for (1)

The finite part of the proof is executable in [verify_all.py](verify_all.py). The following specifies the enclosures and their connection to the integrals. Its [stdout](verification_output.txt) reports upper bounds rounded **up**.

1. **Domain.** The reciprocal phases are $X\pm Y$ modulo $2\pi$. The square of side $2\pi$ in $(X,Y)$ covers two reciprocal cells. The paired integrands are even in each variable and invariant under $(X,Y)\mapsto(X+\pi,Y+\pi)$. Consequently the average is the uniform probability average on $[0,\pi/2]\times[0,\pi]$ (combine reflection with translation to fold $X$). Begin with two squares of side $\pi/2$. At depth $d$ the side is $\pi/(2\cdot2^d)$ and the probability weight is $1/(2\cdot4^d)$.

2. **Fixed-point enclosures.** Endpoints are integers divided by $U=10^9$. Interval products take all four corners, rounding down and up. Squaring uses the distance from zero for the lower end. The integer square root gives a floor, with one extra unit for upper bounds. For dyadic endpoints, cosine is computed by reflection and $\cos v=\sqrt{(1+\cos 2v)/2}$ on $[0,\pi/2]$ starting from 0 and $\pi/2$. Monotonicity and the complementary angle enclose sine. Each interval calculation uses the **entire** interval of $c$.

3. **Cancellation near the origin.** In the code's row calculation let $x=\cos X$, $u=\sin X$, $\gamma=\sqrt{1-c^2}$. For $z=cx\mp\gamma u$ use
$$
 z-c=c(x-1)\mp\gamma u,\qquad
 z^2-c^2=(1-2c^2)u^2\mp2cx\gamma u.
$$
Intersect the bounds for $zy-c$ from direct evaluation and $z(y-1)+(z-c)$. For the unshifted case take $z=x$. Use (5)–(6), with $1-y^2=\sin^2Y$, bounding each square below and its denominator above. The resulting integer lower bounds are in units $1/U$. The function named **pair** uses (9)–(10) with $a$ first rounded down. It uses that same $a$ in the square root and subtraction, justified by the monotonicity of the combined expression. Products under roots are rounded down in units $1/U^2$.

4. **Heat kernel.** For a lower energy bound $e$ at upper temperature $t$ use $i=\lfloor64 e/t\rfloor$. At $s=i/64$, a lower bound for $1/f(s)$ is obtained from
$$
 \sum_{m=0}^{27}\frac{2s^{2m}}{(2m+2)!}.
$$
All omitted terms are nonnegative. Start at 1 and round each successive term down after multiplying by $s^2/[(2m+1)(2m+2)]$ for the new index $m$. Round the reciprocal of the sum up. This yields an upper bound $K_i$ for $f$ on $[i/64,\infty)$. For (11) take the maximum of $((j+1)/64)^3K_j$ for $i\le j<2560$ and $40^3 K_{2560}$, rounding up. The latter alone works for $i\ge2560$ since $x^3 f(x)$ decreases for $x\ge40$ by its logarithmic derivative $5/x-\coth(x/2)$. Use the hard bound of (9) for $E_0$ as well.

5. **Coverage.** Split a box into four children if $d<11$ and the soft lower energy in K is less than $0.50[8+2(11-d)]$. This rule affects cost only. Every unsplit box is integrated with the upper bounds above, including the high-energy region. At depth 11 the code checks total area in units of a finest box. Sum (4) with $R_g<8.315$, at upper endpoints $t$ of consecutive 0.010 K intervals from 0.35 to 0.50. Multiply each upper bound on $V(t,h)$ by $(t/(t-0.010))^2$ since each oscillator heat increases with $T$. This covers continuous temperatures. Evaluate the zero-field bound and (11) at 0.35 K separately.

The computation visits 199210 boxes including ancestors. The largest temperature-interval bound is at most 0.014483040. At 0.35 K the zero-field and loss bounds are at most 0.013461450 and 0.000599710 respectively. This proves (1) subject to the finite integer calculation.

For the smaller certificates the verifier uses rational arithmetic, including an exact tensor-grid identity test on five distinct values of each variable for polynomials of separate degrees at most four. This works by successive univariate interpolation. The calibration uses monotone endpoint bounds for each term in the exchange span and the curvatures. For constants it uses $R_g=1.380649\cdot6.02214076$ in SI units, brackets $\sqrt3$ by squaring, bounds the tail after 100 terms of $\zeta(3)$ by the integrals of $x^{-3}$ from 101 and 100, and uses the alternating arctangent series in $\pi=16\arctan(1/5)-4\arctan(1/239)$ (the tangent addition formula gives tangent 1 for the quarter angle in the first quadrant). As an independent check on the interval code, 30 rational points on pairs of unit circles test the shifted trigonometric enclosures, exchange bounds and energy bounds at three mixing weights. A separate kernel test bounds the exponential from above by a Taylor sum with a geometric remainder. Eight deliberately incorrect variants must each fail for the expected reason. The checks complement the analytic steps and do not validate any material assumptions.

## 7. A sharp field test for a different sector

Now consider a three-component rotation coordinate in a noncollinear frozen texture with zero remanence. Assume unpinned lossless harmonic dynamics, scalar inertia scaled to one, field-independent stiffness, and precisely the gyroscopic field coupling below. In the direction $\hat k$, the frequency equation is
$$
 [k^2 P-E^2 I-E |h|J]v=0,\quad
 J=i\begin{pmatrix}0&-1&0\\1&0&0\\0&0&0\end{pmatrix},\quad k=|{\bf k}|.
\tag{12}
$$
Here $P=P(\hat k)$ is real symmetric, even, measurable, uniformly positive and bounded, with largest to smallest eigenvalue ratio at most $\kappa$. In (12) the symbol $P$ is a matrix independent of the scalar prefactor in (8). This model follows from $\ddot\theta+|h|(\hat z\times\dot\theta)+k^2P\theta=0$ in energy-time units. It includes the isotropic spectrum $vk,\sqrt{v^2k^2+h^2/4}\pm |h|/2$ of the [HS application, field section](https://arxiv.org/pdf/0805.3347). We assume (12) here, including the coefficient of the gyroscopic term. We do not deduce it for an easy-plane spiral.

Let $N_h(E)$ count modes below $E$ per area with momentum measure $d^2k/(2\pi)^2$. For fixed $k>0$, divide (12) by $E>0$. The Hermitian matrix then decreases strictly from positive to negative definite with derivative $-k^2 P/E^2-I$. Each ordered eigenvalue crosses zero once by the min–max principle, counting multiplicities. Thus the number below $E$ equals the negative index at $E$. Congruence by $P^{-1/2}$ converts it into the number of eigenvalues of
$$
 M=P^{-1/2}(E^2 I+E|h|J)P^{-1/2}
$$
exceeding $k^2$. Integration of $k\,dk$ yields
$$
 N_h(E)=\frac{1}{4\pi}\overline{\operatorname{tr}(M_+)},\qquad
 N_0(E)=\frac{E^2}{4\pi}\overline{\operatorname{tr}(P^{-1})},
\tag{13}
$$
where the bar is angular average and $M_+$ replaces negative eigenvalues by zero. Since a real symmetric matrix has zero trace against $J$, $\operatorname{tr} M=E^2\operatorname{tr}(P^{-1})$. The excess count vanishes for $E\ge|h|$. Below that threshold there is one negative eigenvalue by congruence. Test its Rayleigh quotient on $P^{1/2}u$ where $u$ is a unit circular eigenvector of $J$ of eigenvalue $-1$. The magnitude of the negative eigenvalue is therefore at least
$$
 \frac{E(|h|-E)}{u^*P u},\qquad u^*P u=(P_{11}+P_{22})/2 .
$$

Normalize eigenvalues of $P$ to $1,b,d$ with $1\le b\le d\le\kappa$. The product $(u^*P u)\operatorname{tr}(P^{-1})$ is scale invariant. The omitted diagonal entry is at least 1, so this product is at most
$$
 (b+d)(1+1/b+1/d)/2\le d+2\le\kappa+2 .
$$
For the middle inequality the expression is convex in $b$ and the endpoint values are $d+3/2+1/(2d)$ and $d+2$. Equality throughout the count bound is attained for $P$ proportional to $\operatorname{diag}(\kappa,\kappa,1)$. This includes transverse degeneracy and gives the sharp factor even when the allowed class admits arbitrary off-diagonal mixing.

Now $C/k_B$ per area equals $\int f(E/T)dN_h(E)=\int_0^\infty N_h(Ty)[-f'(y)]dy$. The boundary terms vanish by (13) and exponential decay. The zero-field integral uses $\int y^2[-f'(y)]dy=12\zeta(3)$ over the positive axis. Inserting the excess from (13) proves (2) and sharpness. In particular the sign is positive for every nonzero field in this continuum, despite the removal of a low-energy branch. By integration by parts the numerator of (2) equals $\int_0^x(x-2y)f(y)dy$. Extending to infinity lowers it, giving $x\pi^2/3-12\zeta(3)$ by the exponential series and the Basel sum. Hence the relative increase exceeds
$$
 \frac{x\pi^2/(36\zeta(3))-1}{\kappa+2}.
\tag{14}
$$
For $x\ge26,\ \kappa\le4$ this exceeds 0.82.

Equations (2) and (14) assume the full continuum. With (12) restricted to a fixed disk about zero momentum, uniformly gapped remaining modes of finite density, and $T\to0$ at fixed $x$, the same relative limit holds. Indeed the full continuum exterior has $E\ge(\sqrt{h^2+4k^2\inf\lambda_{\min}(P)}-|h|)/2$ by (12). Its heat is exponentially small outside the disk, as is the contribution of the gapped modes. The same fractional lower bound survives positive mixtures of sectors satisfying the same bound, by summing their heat inequalities. This observation allows redistribution of weight across domains or a change of the overall stiffness scale between samples, provided each sample obeys (12) with its own fixed parameters. It does not predict that the zero-field coefficient survives dilution. This limit gives no automatic accuracy estimate at a fixed 7 T. A finite coherence length, pinning, anisotropic inertia with additional field masses, damping or stiffness changes may invalidate the finite-field test.

## 8. Combining the tests and remaining gap

Write $V=s+y+r$ for the spiral, HS and other terms, respectively, and use subscript 0 for zero field. Assume that these sectors count disjoint contributions and that their weights are fixed in the comparison. An allowance of up to one spiral oscillator per site suffices, including domain averages. This generous additive test does not require that spiral and glass order actually coexist. Assume $s_0\le S_*$, $s_h-s_0\ge-L_*$, $y_h-y_0\ge G_*y_0$ and $r_h,r_0\ge0$. If the observed increase is at most $\epsilon$, then
$$
 \epsilon\ge -L_*+G_*(V_0-S_*-r_0)-r_0,\qquad
 r_0\ge\frac{G_*(V_0-S_*)-L_*-\epsilon}{1+G_*}.
$$
When $r_h=r_0$ the denominator becomes $G_*$. An additive error in the lower bound on the HS increase can simply be added to $L_*$. At the stated temperature and field, take $S_*=0.0135$, $L_*=0.00060$, $G_*=0.82$, $V_0=0.026$, $\epsilon=0.0013$. The numerator is 0.00835. The two fractions of $V_0$ exceed 0.175 and 0.39, proving the corollary. In particular the two tested sectors alone would predict an increase greater than 0.00965, even allowing spiral compensation.

**Dependencies and limits.** Beyond the stated physical assumptions and the executable finite calculation, the argument uses standard Fourier orthogonality, the spectral theorem, Hermitian min–max and inertia under congruence, Cauchy–Schwarz, Jensen's inequality, monotone and dominated convergence, the Basel identity $\sum n^{-2}=\pi^2/6$, and elementary calculus. The harmonic prescription ignores interactions among modes, quantum renormalization at spin one and loss of coherence. A chosen cone is a classical energy minimizer. Its selection, the presence of frozen moments, and the survival of macroscopic rigidity are independent issues. No exclusion of all magnetic modes follows. In particular the residual need not be singlets, and pinned or interacting modes, quadrupolar fluctuations and further exchanges remain possible. The calculation neither identifies a positive microscopic source of the missing heat nor derives freezing. It provides no microscopic solution for SCGO or its dilution dependence. These are open parts of the card.

