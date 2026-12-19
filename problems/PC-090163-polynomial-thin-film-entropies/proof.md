# The order obstruction for all polynomial thin-film entropies

## Result and scope

Write $D=\partial_x$, $u_j=D^j u$, and

```math
 \Psi[u]=u^\alpha F(u_1/u,\ldots,u_m/u),\qquad S[u]=\int\Psi[u]\,dx .
```

Assume the homogeneity, coercivity and monotonicity in [PC-90163](https://github.com/OpenRSI-Foundation/physics-commons/issues/1848), with $`\alpha>0`$. The upper bound on $\alpha$ is only needed for the last implication below.

**Theorem.** For $9/4\le n\le 7/3$, each of the following hypotheses implies $\alpha\ge 2mn/3$.

* $F$ is polynomial, at **any order** $m$.
* $F$ is $C^1$ and $m\le4$.

In particular, imposing the exponent cap gives

```math
 n\ \ge\ n_m=\frac94+\frac9{4(4m-3)},\qquad
 m\ \ge\ \frac34+\frac9{16(n-9/4)}\quad(n>9/4).
```

Thus throughout the open interval in the question a polynomial entropy would require at least 16 derivatives. Existence at unbounded orders remains open. The order restriction is sharp at $m=15$ by Hilder and Jansen's construction, since $n_{15}=87/38$.

Two auxiliary results apply at arbitrary order to the full $C^1$ class. The dependence on the last jet is quadratic or affine (Section 7). If $`\alpha<2mn/3`$, the Euler derivative vanishes on the entire Hilder–Jansen wave (Section 3). In fact the quadratic coefficient must then vanish. After eliminating the last derivative, Section 8 also restricts which jets the next quadratic coefficient can depend on. Reflection averaging is used for the wave statements.

**Idea of the polynomial argument.** Below the claimed threshold, the wave has zero first variation. Take the first higher variation that survives. The linearized equation makes this variation nonincreasing, and solutions from a subspace of finite codimension decay. A negative value of the leading flat-end expression would then give too many independent negative directions by translation. After an exponential change of variables, a whole frequency interval grows under the forward equation. On these frequencies the nonnegative variation has to vanish, and polynomiality forces it to vanish identically. Sections 1–6 give this argument. Sections 7–8 use small rapid oscillations to reduce the low-order $C^1$ cases to it.

**Comparison and attribution.** [Hilder and Jansen, arXiv:2612.22845v1](https://arxiv.org/abs/2612.22845v1) (HJ), Theorem 4.2 and Corollary 4.3, obtained the order bound under a nonzero pure highest-jet square assumption on a larger mobility interval. Their Theorem 3.2 and [pinned verification repository](https://github.com/Bastian-Hilder/global-existence-thin-film-CAP/tree/2c68439255eafc9a3304a8bf570fb8dd7854be27) supply the existence comparison. The [proposal's bound by Zhang and Cui](https://github.com/DelicateNorman/pc-open-questions-20261216/blob/86bc5abfc1630deaaa47ed9e700b35a2c33683c1/thinfilm/bound.md) removes genericity for polynomials through order six by finite rank and sign checks. Here we restrict the mobility range to cover the question and remove the polynomial order cutoff. We use HJ's travelling wave, approximation and adjoint method (Appendix A, Proposition 4.6 and Corollary 4.9), and the proposal's idea of testing flat-end modes. We give the needed arguments below. The new steps include a bound on earlier excursions of the wave, a finite-codimension decay argument for its linearization, and a frequency test for the first nonzero variation. No existence certificates are recomputed.

## 1. Production and the wave

For a compactly supported variation write

```math
 S'[u]\phi=\int\sum_{j=0}^m\Psi_j[u]D^j\phi,\qquad
 E[u]=\sum_{j=0}^m(-D)^j\Psi_j[u],
```

where $\Psi_j$ denotes partial differentiation in $u_j$, $u_0=u$. This local notation also applies when the total integral diverges. Put $P(u)=D(u^n u_3)$. On every periodic domain,

```math
 S'[u]P(u)\ge0.                                                     \tag{1}
```

Indeed one can start a smooth positive solution at $u$, and changing the period by dilation gives a positive factor in (1). For clarity, short-time existence here follows by Fourier projection of the equation with mobility smoothly continued to a strictly positive bounded function off a neighborhood of the data range. In the $H^k$ energy, $k\ge6$, integration by parts once gives the principal term $`\int u_{k+1}a(u)u_{k+3}`$, hence $-\int a(u)u_{k+2}^2$ and a term bounded by $`C\|u_{k+1}\|_2\|u_{k+2}\|_2`$. The remaining commutator has $L^2$ norm before pairing with $u_{k+1}$ bounded by
$`C_k(\|u\|_{H^6})(1+\|u\|_{H^{k+2}})`$, by Leibniz and Sobolev interpolation. In detail, after differentiating the coefficient each product has at least two positive-order factors, total order $k+3$, and largest order $\le k+2$. Put a largest factor in $L^2$ and all others in $L^\infty$. For an order $j$ the required interpolation powers between $H^6$ and $H^{k+2}$ are $`(j-6)_+/(k-4)`$ and $`(j-5)_+/(k-4)`$ respectively, using $H^1\subset L^\infty$. They sum to at most one. Each separately is at most one since every other order is at most $(k+3)/2$, and with at least two positive powers their numerators sum to at most $k+3-10$. Projection drops out in the pairing. Interpolation and absorption give an upper bound $`C_k(\|u\|_{H^6})(1+\|u\|_{H^k}^2)`$ for the energy derivative, including lower orders. First use $k=6$, then all $k$, on one short interval. The equation bounds time derivatives in $H^{k-4}$, so compactness gives a smooth limit which stays in the chosen range by continuity. This suffices for (1).

We may replace $F$ by its average under $`\xi_j\mapsto(-1)^j\xi_j`$, by reflection invariance. Polynomials of even weight are already invariant. We use this average from here on for the wave argument. The direct tests in Section 7.1–7.2 do not require reflection symmetry.

Set

```math
 r=3/n,\quad \Phi(z)=(1-z)z^{-n},\quad A^{-n}=r(r-1)(2-r).
```

We use a positive nonconstant $H$ on the line satisfying

```math
 H'''=\Phi(H),\qquad H-1=O(e^{\gamma x})\ (x\to-\infty,\ 0<\gamma<1/2),
 \qquad H(x)\sim Ax^r\ (x\to+\infty).                              \tag{2}
```

The first estimate holds with all derivatives, and $R^{-r}H(Ry)\to Ay^r$ smoothly on compact subintervals of $`y>0`$. Its final ascent is increasing and convex.

Here are details of the shooting argument from HJ for these properties. Start at $H=2$, $`H'=k>0`$. On the increasing branch $\psi(z)=H'^2$, $z=H$, solves

```math
 \psi''=-2(z-1)z^{-n}/\sqrt{\psi},\quad \psi(2)=k^2,\quad\psi'(2)=2a .
```

Choose $a$ so that $`\psi'>0`$ decreases to zero. Indeed, too small a slope reaches zero derivative at finite height, and too large a slope keeps a positive limiting derivative. The latter is an open condition, since at $z_0$ a slope $`>2b`$ with
$`b^{3/2}>2\int_{z_0}^\infty (z-1)z^{-n}(z-z_0)^{-1/2}\,dz`$
stays above $b$ by integration, and this integral tends to zero as $z_0\to\infty$. The former is open by strict concavity. Connectedness gives the desired slope, unique because the difference for two ordered initial slopes has increasing positive derivative while both solutions increase. The same open alternatives give continuity in $k$ by bracketing. These $a(k)$ are bounded above uniformly by the large-slope test, and bounded below away from zero for $`0<k\le1`$ by integrating $-\psi''$ over $[2,3]$ using $\psi\le1+2\sup a$.

For the asymptotic, put $\theta=2(3-n)/3$. Concavity gives $\psi(2z)\le3\psi(z)$ for $z\ge4$. In

```math
 \psi'(z)=2\int_z^\infty (s-1)s^{-n}/\sqrt{\psi(s)}\,ds              \tag{3}
```

restrict first to $[z,2z]$ to get $(\psi^{3/2})'\gtrsim z^{2-n}$, hence $\psi\gtrsim z^\theta$. Inserting this back gives $\psi\lesssim z^\theta$. If $l,L$ are the positive finite lower and upper limits of $\psi/z^\theta$, then (3) and integration give
$l\ge K/\sqrt L,\ L\le K/\sqrt l$, $K=2/(\theta(1-\theta))$. Thus $L=l=K^{2/3}$. Integrating $dx/dz=1/\sqrt\psi$ gives (2) with the displayed $A$. Equation (3) gives the corresponding asymptotic for $H''=\psi'/2$ and the ODE gives all higher ones.

In reversed time $y(t)=H(-t)$ solves $y'''=(y-1)y^{-n}$ starting at $(2,-k,a(k))$. The two open regions with $y-1,y',y''$ all positive or all negative are forward invariant. Small $k$ enters the positive region by the lower bound on $a(k)$ while $`y>1`$. Large $k$ enters the negative one, since $y'''$ is bounded above and $y'\le-k/2$ up to $4/k$ or loss of positivity. If $y''$ stayed nonnegative after passing 1, the speed would be bounded, $y$ would reach zero at a finite $T$ with $y(t)\le C(T-t)$, and integrating $y'''$ would force $y''\to-\infty$. Thus by continuity some $k$ enters neither region. For this trajectory let $`G(z)=\int_1^z(s-1)s^{-n}\,ds`$. The quantity $G(y)-y'y''$ decreases with derivative $-(y'')^2$ and starts strictly below $G(\infty)$ by (3). Since $G(0+)=\infty$, first crossings of a sufficiently small or large level would force $`y'y''>0`$ and entry into a forbidden region. Thus $y$ stays in a compact positive interval. Bounded $y,y'''$ bound the two intermediate derivatives by Taylor differences on unit intervals, and continuation is global. By compactness of translates, every limit at infinity has $y''=0$ (finite integral of its square) and so is 1.

We record the flat-end expansion, including the analyticity used later. For $X=(H-1,H',H'')$ the linearized roots are $-1,\lambda_\pm=(1\pm i\sqrt3)/2$. In diagonal coordinates the nonlinear remainder $N(X)$ is analytic of order two. There is a convergent power series parameterization $`X=U(z_+,z_-)`$ tangent to the two positive-real-part eigenvectors, with $`z_\pm'=\lambda_\pm z_\pm`$. Indeed solve

```math
 (\lambda_+z_+\partial_++\lambda_-z_-\partial_- - M)U=N(U)
```

with $M$ the diagonal linear part. At each degree $j\ge2$ the inverse divisors are bounded by $2/(j-1)$ by real parts. Summing absolute coefficients by degree gives a majorant solving $Y=Ct+2\widehat N(Y)$ with $\widehat N$ the convergent absolute coefficient sum for $N$, so convergence follows by the implicit function theorem. Reality follows by conjugation. Every solution converging to the equilibrium backwards lies on this graph locally. Indeed match its two growing coordinates at a sufficiently negative time using the inverse function theorem. For the difference on the preceding half-line, integrate the two growing equations backwards from that time and the $-1$ equation forwards from $-\infty$. The sup norm is bounded by a fixed constant times the small Lipschitz constant of $N$ times itself. Hence the difference vanishes. Normalizing the eigenvectors by first component 1 gives

```math
 H=1+b e^{\lambda_+x}+\bar b e^{\lambda_-x}+O(e^x),\qquad b\ne0,      \tag{4}
```

with termwise differentiation, and a convergent series in the two exponentials. This finishes the wave construction.

## 2. A bound on the earlier maxima

Let $x_1$ be the last crossing $H=1$ and put $C=H''(x_1)$. There are infinitely many alternating extrema at the flat end by (4). Use the strictly increasing quantities

```math
 J=\tfrac12 H'^2-(H-1)H'',\quad J'=(H-1)^2H^{-n},\qquad
 G(H)+H'H'',\quad (G(H)+H'H'')'=H''^2 .
```

Both start at zero. Thus every stationary point is a strict maximum above 1 or a strict minimum below 1. Successive maxima increase in height by the second quantity. After $x_1$ the curvature decreases to zero, so is positive. We claim

```math
 C\le 11/10,\qquad H(x)<n/(n-1)\quad(x\le x_1).                     \tag{5}
```

On the final ascent compare $\psi(1+t)$ to $\psi(1)+V(t)$ where
$V=K t(1+c t)^{-1/2}$, $K=11/5$, $c=3/10$. Then
$-V''\ge 2t(1+t)^{-9/4}/\sqrt V$ for $`t>0`$. In fact after taking fourth powers this says

```math
 K^6c^4(1+ct/4)^4(1+t)^9-16t^2(1+ct)^{11}\ge0.
```

All fourteen coefficients are positive (the exact arithmetic is given in the verifier). If $`2C>K`$, the difference $\psi(1+t)-\psi(1)-V(t)$ starts increasing and while positive has nonnegative second derivative. This contradicts $\psi'(\infty)=0$.

Write $1-d$ for the last minimum, $`B>0`$ for its curvature, and $-s$ for the velocity on the preceding downward crossing of 1. From the minimum to $x_1$ the curvature increases to $C$, so the speed at height $z$ is at most $\sqrt{2C(z-1+d)}$. On the incoming part below 1 the absolute speed satisfies the same bound since the curvature is at most $B$ there (integrate $d(H'^2)/dz=2H''$). Integrate $H'''$ on the outgoing part and $J'$ on the incoming part. This gives

```math
 \begin{split}
 C-B &\ge \frac{(4/3)d^{3/2}}{\sqrt{2C}(1-4d/5)^n},\\
 Bd-s^2/2 &\ge \frac{(16/15)d^{5/2}}{\sqrt{2C}(1-6d/7)^n}.
 \end{split}
```

Indeed the weights in $t=(z-1+d)/d$ are $t^{-1/2}(1-t)^j$, $j=1,2$, of masses $4/3,16/15$ and mean $1-t$ equal to $4/5,6/7$. Apply Jensen to $z^{-n}$. Hence

```math
 s^2/2\le (11/10)d-g(d)<21/100,\qquad
 g(d)=\frac{8d^{5/2}}{5(1-4d/5)^2}.
```

For the strict inequality use convexity (positive power series times $d^{5/2}$) and the tangent at $d_0=(13/25)^2$, where $`g'(d_0)>11/10`$ and $`d_0g'(d_0)-g(d_0)<21/100`$.

At the preceding maximum $1+w$ let $`-a<0`$ be the curvature. On the preceding ascent above 1 the curvature is at least $-a$, so the speed is at most $\sqrt{2a(1+w-z)}$. Integrating $J'$ on this ascent and using the same Jensen estimate gives

```math
 s^2/2\ \ge\ aw\ \ge\
 \left(\frac{16}{15\sqrt2}\right)^{2/3}
 \frac{w^2}{(1+6w/7)^{2n/3}} .
```

The lower bound with exponent $14/9$ is increasing in $w$, and at $w=3/4$ exceeds $21/100$ (raise to the ninth power). Thus $`w<3/4\le1/(n-1)`$. This proves (5).

## 3. The relative production inequality and vanishing adjoint

Assume for contradiction throughout that $`\nu=r\alpha-2m<0`$. For every real $\phi\in C_c^\infty(\mathbb R)$ with $`H+\phi>0`$,

```math
 S'[H+\phi]\big(P(H+\phi)+(H+\phi)'\big)\ge0.                       \tag{6}
```

The direction here has compact support. To see this, keep $H$ on $[-R,R]$, interpolate smoothly to 1 on $[-2R,-R]$ and to $H(R)$ on $[R,2R]$ using convex cutoffs on scale $R$ constant near both ends, reflect evenly and periodize. The production of this periodic function tends to zero. Indeed the left strip contributes exponentially little. Under $u(x)=a v(x/R)$, $\Psi_j[u]$ scales by $a^{\alpha-1}R^{j-2m}$ and $D^jP(u)$ by $a^{n+1}R^{-4-j}$. On the right strip $a=R^r$ gives bounded rescaled jets and inverse height, so the integral is $O(R^\nu)$. On the unchanged part production is $-D\Psi[H]$ with boundary values tending to zero for $\Psi$. Reflection doubles the integral. Perturb only the original copy by $\phi$ and subtract the unperturbed production. Adding the translation direction costs zero on a period, and the difference is exactly the left side of (6). Now use (1) and pass to the limit.

The linearization of $P(u)+u'$ is

```math
 Lh=D(a h'''+b h),\quad a=H^n,\quad b=1-n+n/H,\quad b/a=-\Phi'(H).
```

By testing both signs of small perturbations in (6), $S'[H]Lh=0$. This only uses $C^1$ since the direction in (6) vanishes at zero perturbation. Therefore

```math
 Z=a D E[H],\qquad Z'''=-\Phi'(H)Z.                                \tag{7}
```

Distributional solutions are smooth, for example by writing the first-order system and multiplying by its inverse fundamental matrix. At the flat end $Z$ tends to zero distributionally on translated bounded intervals, by (2), continuity of the partials and their vanishing at constant jets (the weights $2m-j$ are positive). At $+\infty$,

```math
 Z(R\,\cdot)=O_{\mathcal D'}(R^{\nu+2-r})\quad\text{on }(1,2),       \tag{8}
```

by the scaling of $\Psi_j$, with derivatives interpreted by testing on that fixed interval.

Here is a useful fact about (7). Any nonzero real solution tending to zero distributionally on left translates has, after a sign choice, $`Z,Z',Z''>0`$ far to the left. To verify this, the jet $(Z,Z',Z'')$ must tend to zero there. Otherwise translate and divide by the jet norm along a sequence bounded away from zero in norm. ODE convergence gives a nonzero limit, contradicting distributional convergence. The asymptotic constant system has roots $1,(-1\pm i\sqrt3)/2$. On a sufficiently far left half-line the space of bounded solutions has dimension at most one, by the same sup-norm argument as for (4) with the growing coordinate matched at the endpoint. A solution asymptotic to $e^x(1,1,1)$ exists directly. Factor out $e^x$ from the system, leaving limiting matrix $M_0$ with a simple zero and two roots of negative real part. For the remaining vector solve

```math
 Y(x)=(1,1,1)^T+\int_{-\infty}^x e^{M_0(x-t)}R(t)Y(t)\,dt ,
```

where the coefficient error $R(t)=O(e^{t/2})$. The bounded forward matrix exponential gives a contraction on the far left.

By (5), $`-\Phi'(H)>0`$ up to $x_1$, so these signs persist to $x_1$. With $U=H'$ one has $U'''=\Phi'(H)U$, and

```math
 Z''U-Z'U'+ZU''=0
```

by differentiation and the zero limit at the left. On $`x>x_1`$ this gives
$`(Z'/U)'=-ZU''/U^2>0`$ while $`Z>0`$, since $`U''=H'''<0`$. Consequently $Z$ stays positive and $Z\gtrsim H$ at the right end. This contradicts (8), since $`\nu+2-r<r`$. Thus $Z=0$ and $E[H]$ is constant, necessarily zero by the flat-end limit. We have proved

```math
                              E[H]=0.                               \tag{9}
```

In particular **no nonzero solution of (7) decays at both ends**. We will use this separately for the linearized operator.

## 4. A finite-codimension decay lemma

We give details because monotonicity alone would not give a sign for the second or higher variations of an entropy on an unbounded wave.

Choose a smooth increasing coordinate $x=x(s)$ equal to $s$ on the far left and $e^s$ on the far right, with $\rho=x'(s)$ bounded below by a positive constant. Let $`w(s)>0`$ be smooth, equal to $e^{s/4}$ on the far left and $e^{cs}$ on the far right, now with $c=2/5$. Define

```math
 B f=\rho w^{-1}L(w f),\qquad T=\rho^{-1}B
```

using this coordinate. All Sobolev spaces in this section are on the $s$ line with Lebesgue measure.

**Lemma.** There is a real subspace of finite codimension in $C_c^\infty(\mathbb R)$ such that for every $f_0$ in it there is a real solution $f_t=-Tf$, $f(0)=f_0$, with $f(t)\to0$ in every fixed $H^k$ as $t\to\infty$. It is continuous for $t\ge0$ and continuously differentiable for $`t>0`$ with values in each such space.

**Proof.** The fourth-order differential operator $B$ has bounded smooth coefficients with bounded derivatives and uniformly positive leading coefficient. Its limiting symbols, in the variable $z$ replacing $\partial_s$, are

```math
 (z+1/4)^4+z+1/4,\qquad
 A^n p(z+c),\quad p(y)=y^2(y-1)(y-2)-b_* y,\quad
 b_*=(3-r)(r-1)(2-r).
```

Indeed at the right $`D^3=x^{-3}\partial_s(\partial_s-1)(\partial_s-2)`$ and $`(n-1)A^{-n}=b_*`$. The coefficients and their derivatives converge by (2). The real parts at $z=i\tau$ dominate a positive multiple of $1+\tau^4$. On the left the minimum is $`1/4-8(1/4)^4>0`$. On the right the coefficient of $\tau^2$ in $\Re p$ is $`-6c^2+9c-2>0`$, and $`p(c)>0`$. Indeed $d=r-1\in[2/7,1/3]$ and $`b_*=d(1-d)(2-d)\le10/27<c(1-c)(2-c)`$ by monotonicity on $[0,1/3]$.

Thus there is a nonnegative finite-rank form $K$ given by finitely many $L^2$ pairings with smooth compactly supported functions such that

```math
 \Re\langle(B+K)f,f\rangle\ge\delta\|f\|_{H^2}^2.                    \tag{10}
```

Here the pairing is sesquilinear, using complex spaces. To see this, use smooth cutoffs with squares summing to one on the two ends and a bounded middle. Integrate by parts to put at most two derivatives on each factor. On either end the error from the limiting operator has arbitrarily small $H^2$ form norm by coefficient convergence, and the constant operator estimate follows by Fourier transform. On the middle, the leading term controls the squared second derivative. All cutoff errors and lower-order middle terms are bounded by $`\epsilon\|f\|_{H^2}^2+C_\epsilon\|f\|_{H^1(I)}^2`$ on a fixed bounded interval $I$ containing the transitions. The last restriction map is compact by Sobolev compactness. Approximate it in operator norm by finite rank and approximate the defining functionals in $H^{-2}$ by smooth compactly supported ones. Absorbing the small error gives (10).

For $\Re\lambda\ge0$, $\lambda\ne0$, consider

```math
 (B+\lambda\rho)f=g
```

in $`V=H^2\cap L^2(\rho\,ds)`$ with norm squared $`\|f\|_{H^2}^2+\int\rho|f|^2`$. The operator with $K$ added is invertible $`V\to V^*`$ by coercivity after a rotation of the form. Indeed the imaginary part of the $B+K$ form is bounded by $`C\|f\|_{H^2}^2`$, so one can rotate by a small fixed angle toward the positive real axis for the $\lambda$ term, preserving (10) with a smaller constant and gaining a multiple of $|\lambda|\int\rho|f|^2$. This works in a slightly larger open sector $`|\arg\lambda|<\pi/2+\epsilon`$. In particular

```math
 \|f\|_{H^2}^2+|\lambda|\int\rho|f|^2
 \le C\left(\|g\|_{H^{-2}}^2+\langle Kf,f\rangle\right).             \tag{11}
```

For large $|\lambda|$ the finite-rank term is absorbed using $\rho\gtrsim1$. The small- $|\lambda|$ case needs a different argument because of translations.

For clarity about invertibility, the inverse with $K$ added is holomorphic locally in this sector by the Neumann series on the fixed spaces $`V^*\to V`$. Subtracting $K$ amounts to a finite matrix inversion on its range, with analytic determinant nonzero for large $|\lambda|$ by (11). Thus the inverse without $K$ is meromorphic with finite-rank polar parts. Injectivity suffices for invertibility, and holds at large modulus by (11).

**Control near zero.** The limiting right weight was chosen for positivity of the Fourier form. Since $`d<c`$, $H'/w$ lies in $H^2$ on the right, so at zero we must explicitly account for translation of the wave. The next argument estimates the part transverse to translations on compact sets, then uses the scale $x\asymp|\lambda|^{-1}$ to bound the translation component.

We prove that for $g$ supported in any fixed compact interval and all sufficiently small nonzero $\lambda$ in the closed right half-plane, every solution satisfies

```math
 \|f\|_{H^2}+|\lambda|^{1/2}\|\rho^{1/2}f\|_2
 \le C|\lambda|^{-3/4}\|g\|_2.                                       \tag{12a}
```

This also excludes kernels by taking $g=0$. We use below that a weak solution for smooth compact $g$ belongs to $H^k$ for all finite $k$, justified by the difference-quotient argument following this estimate, which does not require (12a). For $L^2$ compact $g$ only $H^3$ is needed and the first difference quotient of $g$ is bounded in $H^{-1}$.

Let $u=w f$ and $U=H'$, with $x=x(s)$ understood. In the original variable
$(L+\lambda)u=w g/\rho$ and $LU=0$. Fix a point $`x_*>x_1`$ and write $u=\ell U+v$ where $`v(x_*)=0`$. We first show, for a fixed sufficiently large bounded interval $I$ of $s$ containing this point in coordinates, the support interval, the pairings for $K$, and the transitions specified below, that

```math
 \|v\|_{L^2(I)}\le C\big(\|g\|_2+|\lambda\ell|\big).                  \tag{12b}
```

On compact sets the fourth-order ODE bounds the local $H^4$ norm by the right side plus $`\|v\|_{L^2(I)}`$. Indeed variation of constants controls the forced part on bounded intervals, and the homogeneous solution's four initial values are controlled by its $L^2(I)$ norm by uniqueness and compactness for bounded $\lambda$. On the far left, apply the coercive left-end estimate to a cutoff of $v/w$, equal to one far out and zero before leaving that end. The forcing from the subtraction is $-\lambda\ell\rho U/w$, square integrable there by (4). The cutoff commutator is controlled by the local estimate. Thus the same bound controls the left $H^2$ norm of $v/w$.

On the far right $x=e^s$, put $\partial=\partial_s$ and $k=(\partial U)/U\to d$. There $xL=Q_3(\partial-k)$ for a third-order operator $Q_3$ with smooth bounded coefficients converging with derivatives. Right division by this monic first-order factor leaves a multiplication remainder which vanishes since $LU=0$ and $`U>0`$. Put

```math
 Y=(\partial-k)u=(\partial-k)v .
```

Beyond the support of $g$ the equation is $Q_3 Y+\lambda e^s u=0$. Apply $\partial-1-k$ to obtain

```math
 \left((\partial-1-k)Q_3+\lambda e^s\right)Y=0 .
```

The limiting polynomial of the differential part divided by $A^n$ is

```math
 q(z)=(z-1-d)p(z)/(z-d)
     =z(z-1-d)\left(z^2+(d-3)z+(1-d)(2-d)\right).
```

Since $\Re q(1+i\tau)=\tau^4+(1+d)\tau^2+d^2(2-d)$, conjugation by $e^s$ gives a coercive operator on that end, by exactly the Fourier and small coefficient error estimate used for (10). Apply it to a right cutoff of $e^{-s}Y$. This is in $H^2\cap L^2(e^s ds)$ there since $f\in H^3$ and $`c<1/2`$. The real part of the $\lambda$ term is nonnegative, and the commutator is supported in a fixed transition strip and bounded in $H^{-2}$ by the local $H^4$ bound for $v$. Hence, with $S$ sufficiently large and fixed,

```math
 \|e^{-s}Y\|_{H^2(s>S)}
 \le C\big(\|v\|_{L^2(I)}+\|g\|_2+|\lambda\ell|\big).                \tag{12c}
```

Cutoff tests extending to infinity are legitimate by density in the indicated form spaces.

If (12b) failed arbitrarily near zero, take a sequence $\lambda\to0$, normalize $`\|v\|_{L^2(I)}=1`$ and let $`\|g\|_2+|\lambda\ell|\to0`$. Local compactness gives a limit $v_0$ of norm one on $I$ with $Lv_0=0$, $`v_0(x_*)=0`$. The left estimate shows $v_0/w\in H^2$ on the left. The flux $`a v_0'''+b v_0`$ is constant and must vanish by the left decay, for instance by testing on translates there. Thus $`v_0'''=\Phi'(H)v_0`$. Its Wronskian $`W=Uv_0'-U'v_0`$ solves (7) and decays at the left. Indeed $`W''=U'v_0''-U''v_0'`$ as $U'''=\Phi'(H)U$, and then $W'''=-\Phi'(H)W$. On the right $W=U e^{-s}(\partial-k)v_0=O(x^d)$ by (12c) and Sobolev embedding. Section 3 requires growth at least of order $x^r$ for any nonzero such solution (apply to real and imaginary parts). Thus $W=0$, and $v_0$ is proportional to $U$ on the final ascent and hence everywhere. This contradicts its normalization and proves (12b).

To prove (12a), if it failed, take a sequence $\lambda\to0$ normalized with left side 1 and $`\|g\|_2=o(|\lambda|^{3/4})`$. The numbers $\ell$ are bounded by local embedding. By (11) and (12b) they are bounded away from zero after passing to a subsequence, since otherwise the $K$ term would tend to zero. Equations (12b,c) imply
$|Y(s)|\le o(|\lambda|^{3/4}) e^s$ uniformly for $`s>S`$. Integrating
$\partial(v/U)=Y/U$ and using $U\asymp e^{ds}$ and the local estimate gives

```math
 |v/U|\le o(|\lambda|^{3/4})(1+e^{(1-d)s}).
```

At $s=\log(1/|\lambda|)+t$ this tends to zero locally uniformly in $t$ since $`1-d\le5/7<3/4`$. In particular $u(x(\log(1/|\lambda|)+t))/(\ell|\lambda|^{-d})$ converges locally uniformly to $rA e^{dt}$. Yet the rescaled equation $(xL+\lambda e^s)u=0$ passes distributionally to

```math
 \left(A^n p(\partial_t)+\eta e^t\right)(rA e^{dt})=0,\qquad
 \eta=\lim \lambda/|\lambda|,
```

after taking a subsequence. This is impossible since $p(d)=0$ and $|\eta|=1$. This proves (12a).

Only finitely many poles now remain in the closed right half-plane away from zero by compactness of the intermediate annulus. Impose on $f_0$ the finitely many real linear conditions cancelling the polar parts for $g=\rho f_0$. Write the resulting solution as $`R_\lambda f_0`$. It is holomorphic across all those points.

We detail the regularity estimates used in inversion. For smooth compactly supported $g$, the $H^k$ norms of $f$ are $O(|\lambda|^{-3/4})$ for small $|\lambda|$, bounded for large $|\lambda|$, and bounded on compact annuli for the pole-cancelled family. The $H^2$ bounds follow from (12a), (11) or local holomorphy. For higher derivatives commute $\partial_s^j$ through the equation. For each induction step, terms from $B$ have $H^{-2}$ norm bounded by $`C_j\|f\|_{H^{j+1}}`$ since the commutator has order at most $j+3$. Terms from $\lambda\rho$ paired with $\partial_s^j f$ are bounded by

```math
 C_j\sum_{l<j} \big\||\lambda|^{1/2}\rho^{1/2}\partial_s^l f\big\|_2
                  \big\||\lambda|^{1/2}\rho^{1/2}\partial_s^j f\big\|_2 ,
```

since all derivatives of $\rho$ are $O(\rho)$. Apply the rotated form estimate before Young's inequality in (11), absorb a small part, and use induction. The $K$ pairing for $\partial_s^j f$ is bounded by $`C_j\|f\|_2^2`$ by integration by parts. These estimates are justified first with iterated difference quotients of step $|h|\le1$ in place of derivatives. The discrete product rule gives the same bounds with bounded shifts, using $\rho(s+h)/\rho(s)$ uniformly bounded above and below, and a difference quotient costs at most one Sobolev derivative. Passing weakly to the limit proves the assertion. Continuity in each $H^k$ away from zero follows by interpolation from continuity in $V$.

Finally, for $|\lambda|$ large uniformly in the closed right half-plane,

```math
 R_\lambda f_0=\lambda^{-1} f_0-\lambda^{-2} T f_0+
                  \lambda^{-2}R_\lambda(T^2 f_0)
              =\lambda^{-1}f_0+O_{H^k}(|\lambda|^{-2}).
```

Here $T^j f_0$ is smooth and compactly supported and the estimates at large modulus require no pole conditions. Define on the whole time line

```math
 f(t)={\bf1}_{t\ge0}e^{-t} f_0+
 \frac1{2\pi}\int_\mathbb R e^{i\tau t}
 \left(R_{i\tau} f_0-\frac{f_0}{1+i\tau}\right)\,d\tau .
```

The integral converges absolutely in each $H^k$, is continuous and tends to zero at infinity by Fourier approximation in $L^1$. It vanishes for $t\le0$ by closing the contour to the right, with the small semicircle at zero negligible by the integrable power bound and the large one by quadratic decay. One can first do this in $H^2$. Thus the right initial value is $f_0$. Fourier transformation in time gives $`(\partial_t+T)f=\delta_0 f_0`$ distributionally by the resolvent equation. Since $T:H^{k+4}\to H^k$ is bounded, the claimed classical time regularity on $`t>0`$ follows. Conjugation symmetry gives reality. This proves the lemma. $\square$

## 5. Polynomial entropy variations

Assume $F$ polynomial. For $j\ge1$ let $J_j(h)$ be the coefficient of $\epsilon^j$ in the integral of $\Psi[H+\epsilon h]-\Psi[H]$ for real compactly supported $h$. These are homogeneous differential polynomials in $h$ with analytic coefficients. By (9), $J_1=0$. Some $J_j$ is nonzero. In fact if all vanished, translation of the tests to the flat end would give vanishing of every Taylor coefficient at the constant film on compact tests. Take a nonzero compact bump and a period containing its support in the interior. The expansion converges uniformly there for small amplitude, contradicting coercivity.

Take $p\ge2$ least with $J_p\ne0$. Polarization of vanishing functionals shows all their multilinear evaluations vanish. Hence (6), applied to $\epsilon h$, gives

```math
 J_p'(h)[Lh]\ge0,\qquad
 J_p'(h)[Lh]=0\ \text{if }p\text{ is odd}.                          \tag{12}
```

Indeed the direction starts with $\epsilon Lh$ and all coefficients of order below $p$ in the functional vanish even on different compact arguments. These statements concern integrated variations.

We first show that the coefficient of order $p$ **at the constant film** vanishes as a functional. Write its polarized form as $\mathcal A$ (with the Taylor factorial included). Translate the $p-1$ compact arguments of the identically zero polarized $J_{p-1}$ to the far left. Taking the limit gives zero for the constant term. By (4) the next term, after division by $e^{x/2}$ where $x$ is the translation, is $p$ times $\mathcal A$ with one extra argument
$`b e^{i\omega x}e^{\lambda_+\,\cdot}+\bar b e^{-i\omega x} e^{\lambda_-\,\cdot}`$, where $\omega=\sqrt3/2$. Taking sequences with fixed phase and complexifying gives

```math
 \mathcal A(e^{\lambda_+\,\cdot},h_2,\ldots,h_p)=0.
```

The constant-coefficient symbol $`Q(k_1,\ldots,k_p)`$ is obtained by replacing $D^j$ on slot $i$ by $k_i^j$. It is homogeneous of degree $2m$ since the background is constant. Integrate the last slot's derivatives by parts and choose the middle slots locally equal to exponentials with arbitrary exponents on the support of the last test. This gives

```math
 Q(\lambda_+,k_2,\ldots,k_{p-1},-\lambda_+-\textstyle\sum_{j=2}^{p-1} k_j)=0 .
```

By homogeneity it vanishes on the full hyperplane $\sum k_j=0$, including for $p=2$. This means the integrated form vanishes, since division by $\sum k_j$ expresses the density as a total derivative.

Now put $h(x(s))=w(s) f(s)$ as in Section 4. The form $J_p(w f)$ extends continuously to $H^m$ and (12) to $H^{m+4}$ in this coordinate. Indeed on the right its polarized integrand including the measure is a sum of products of derivatives of the $f_i$ of orders at most $m$ with coefficients

```math
 O\big(x^{1+\nu-p(r-c)}\big).
```

This follows by scaling the density, since each input jet of order $j$ costs $x^{c-j}$ instead of $x^{r-j}$. The exponent is negative as $p\ge2$ and $`2(r-c)>1`$. At the left the coefficients are $O(w^p)$. In each product at most two derivatives can have order $m$ by weight $2m$. Put these and if necessary other factors (two total) in $L^2$ and the rest in $L^\infty$ by one-dimensional embedding. The same bounds apply for the differentiated form with $T f$ in one slot. Compact approximation proves the extension.

By (12), $J_p(w f(t))$ is nonincreasing along the solutions of the lemma and tends to zero. Hence $J_p$ is nonnegative on a finite-codimensional real subspace of compact tests. For odd $p$ it vanishes there. We explain why odd $p$ is impossible. Write the Euler derivative in the test variable of $J_p$ as an ordinary jet polynomial with analytic coefficients. It is nonzero, since otherwise $pJ_p(h)$, its pairing with $h$, would vanish. On every open interval some coefficient is nonzero somewhere by analyticity, so there exists a test supported there with $J_p(h)\ne0$ (arbitrary jets can be prescribed at a point, and a zero functional would have zero Euler derivative). On $N$ such disjoint tests the functional is $`\sum_i d_i t_i^p`$, $d_i\ne0$. It cannot vanish on a subspace of codimension at most $k$ for $`N>2k`$ and odd $p\ge3$. Discard coordinates identically zero on the subspace and choose a point in it with all retained coordinates nonzero. The Hessian there is a nonsingular diagonal bilinear form on the retained coordinates, identically zero on pairs of subspace vectors. Its totally isotropic subspace has dimension at most half the retained number by inclusion in the orthogonal complement. This contradicts dimension at least $N-k$. Thus $p$ is even.

## 6. The obstruction at the flat end

Let $\mathcal E_p(x,h,\ldots,D^{2m}h)$ be the Euler derivative just used. Represent $J_p$ by $\int h\mathcal E_p/p$ so that total derivatives have already disappeared. At $-\infty$ its coefficients have convergent series by (4) and analyticity, including all fixed derivatives. The constant part is zero by Section 5. Some term is nonzero, since otherwise the analytic coefficients would vanish everywhere. Thus for some integer $q\ge1$ the leading coefficient vector is $e^{q x/2}$ times a nonzero trigonometric polynomial vector of period $T_0=2\pi/\omega$. Indeed the terms of total degree $q$ have frequencies $(2j-q)\omega$.

Translate a compact test to $`x_N=-NT_0`$ and multiply the functional by $e^{-q x_N/2}$. The limit is a homogeneous degree- $p$ functional $`J_*`$ whose coefficients are $e^{q x/2}$ times periodic functions. This functional is nonzero. Its Euler derivative is the corresponding limit of $\mathcal E_p$, since convergence with derivatives permits passage through variation and integration by parts. A nonzero polynomial in arbitrary jets cannot vanish on all tests. Also

```math
 J_*(h)\ge0,\qquad J_*'(h)[(D^4+D)h]\ge0.                            \tag{13}
```

For the first inequality, a strictly negative value would give arbitrarily many disjoint left translates with negative $J_p$. As $p$ is even, their span is strictly negative away from zero, contradicting the finite-codimension sign. The second follows by translating (12) since $L$ converges to $D^4+D$ at that end.

Set $`\sigma=q/(2p)>0`$ and $h=e^{-\sigma x}v$. Now $`J_*`$ becomes a differential polynomial functional $I$ with periodic coefficients and the operator becomes

```math
 M=(D-\sigma)^4+D-\sigma .
```

Average the two inequalities over translations of $v$ by one coefficient period. This gives a constant-coefficient functional $I_0$ with

```math
 I_0(v)\ge0,\qquad I_0'(v)[Mv]\ge0 .
```

It is still nonzero, since a positive value of $I$ stays positive for an interval of translates. By cutting off many periods with bounded end strips and dividing by the number of periods, the inequalities hold on every period for the per-period integrals.

The real part of the Fourier multiplier is

```math
 \tau^4-6\sigma^2\tau^2+\sigma^4-\sigma .
```

At $`\tau=\sqrt3\,\sigma`$ it equals $`-8\sigma^4-\sigma<0`$. Take a small open interval there and its negative. For any real trigonometric polynomial $v$ with frequencies in this union, $e^{-tM}v$ tends to zero with all derivatives as $t\to-\infty$. Its $I_0$ is nonnegative and nonincreasing in $t$, so $I_0(v)=0$.

Polarize and complexify on that real frequency space. For every zero-sum $p$-tuple of rational frequencies in the union, a common period exists, so the symbol of $I_0$ vanishes there (with the Fourier factor $i$ in each argument). Such tuples are dense in a relatively open nonempty part of the real zero-sum hyperplane, since $p$ is even and one may start with half at each center. The symbol therefore vanishes on the whole hyperplane. As before this makes the functional a total derivative, a contradiction. This proves the polynomial assertion.

## 7. Highest-jet rigidity for $C^1$ densities

We include the passage to lower regularity carefully, since integration by parts can leave just a continuous representative.

### 7.1 Freezing the lower derivatives

Suppose locally the entropy density is equivalent modulo a total derivative to a continuous function $`R(u_0,\ldots,u_k)`$, $1\le k\le m$, on a region specified by the jets below $k$, with no restriction on $u_k$. Equivalence here means that differences of the two integrals agree for compact changes staying in this region. For any fixed lower jet in it with $`u_0>0`$, put $`g(t)=R(u_0,\ldots,u_{k-1},t)`$. Then

```math
 \int_{\mathbb T} g(e^{-tD^4}v)\le \int_{\mathbb T}g(v) \quad (t\ge0) \tag{14}
```

for every smooth real periodic $v$. The heat operator here means the Fourier multiplier $e^{-t j^4}$.

Here are details establishing (14) directly from the original $C^1$ production. Choose a smooth positive periodic base $u$ with prescribed jet through order $k$ at a point, using a local Taylor polynomial and cutoff. Let $b(x,y)$ be smooth, periodic in both variables and supported in the first variable inside a small interval of validity. Start a two-scale path at
$u(x)+\epsilon^k b(x,x/\epsilon)$ for $\epsilon=1/N$ and integer $N$. For bounded rescaled times $\tau$ it can be chosen in the form

```math
 U_\epsilon(\tau,x)=u(x)+\sum_{j=1}^J\epsilon^j b_j(\tau,x,x/\epsilon),
 \qquad
 \partial_\tau U_\epsilon+\epsilon^4 P(U_\epsilon)=O(\epsilon^{J+1})
                                                                    \tag{15}
```

where each $x$ derivative of the error costs at most $\epsilon^{-1}$. Indeed before evaluation replace $\epsilon D$ by $`\partial_y+\epsilon\partial_x`$. The coefficient equation at order $j$ has left side
$`(\partial_\tau+u(x)^n\partial_y^4)b_j`$ and right side determined by previous coefficients, since $\partial_y u=0$. Give zero initial data except $b_k(0)=b$. Fourier series in $y$ with the integrating factor give smooth coefficients for fixed bounded times (all differentiated series converge by rapid decay). Taylor's formula on a compact positive range proves the residual statement. Compare to the identical construction with $b=0$. All its terms are independent of $y$, its first correction is of order four, and the two paths agree outside the support interval. Their difference begins at order $k$ with
$e^{-\tau u(x)^n\partial_y^4}b$. In particular the lower jets remain close to the prescribed base jets.

The error in the integrated entropy inequality for the perturbed path is $o(1)$ by (1), for example with $J=4m+8$. Indeed all jets through order $m$ are $O(\epsilon^{-j})$ at order $j$, so $\Psi_j=O(\epsilon^{-(2m-j)})$ by weighted homogeneity and compactness, while $D^j$ of the residual is $O(\epsilon^{J+1-j})$. The unperturbed path changes its entropy by $o(1)$ by smooth convergence. Subtract its change and use the continuous representative on the interval. The limit is the integrated inequality with the $k$-th jet

```math
 u_k(x)+ e^{-\tau u(x)^n\partial_y^4}\partial_y^k b(x,y)
```

in place of $`u_k(x)+\partial_y^k b(x,y)`$, averaged in $y$. This averaging follows from uniform continuity by partition into cells of length $2\pi/N$. Take $b$ to be a fixed function of $y$ times a cutoff equal to 1 except near the ends of the interval. First pass to the limit in $N$, then let the transition fraction go to zero (the averaged integrands are uniformly bounded), and shrink the interval to the point. Choose $u_k$ there to be the mean of $v$ and $\partial_y^k b$ on the plateau to be its mean-zero part. Rescaling time by $u_0^n$ proves (14).

### 7.2 A scalar rigidity lemma

Every continuous $g$ satisfying (14) is a polynomial of degree at most two. Mollify by translations in its argument, which preserve (14), and work first with smooth $g$. Differentiating at zero time yields

```math
 \int g'(v)v''''=\int a(v)v''^2-\tfrac13 a''(v)v'^4\ge0,\qquad a=g'' .
```

Small sinusoids about each constant give $a\ge0$. Add a positive quadratic so that $a\ge1$.

On a monotone branch use $z=v$ and $f(z)=|v'|^{3/2}$. The resulting inequality is

```math
 \int_{\mathbb R} 4a f'^2-3a'' f^2\ge0                              \tag{16}
```

for smooth nonnegative compactly supported $f$. To justify this, on a bounded interval $(l,h)$ strictly containing the support first add $\delta((z-l)(h-z))^{3/4}$ to $f$. Take the increasing branch with speed equal to this new function to the power $2/3$, then reflect to make a smooth periodic function. The travel time is finite and the ends are cosine arcs since the speed there is proportional to $\sqrt{(z-l)(h-z)}$. The two branches contribute equally, and $v''=(2/3)f^{1/3} f'$ on the increasing one with the modified $f$. Passing to the limit in $H^1(l,h)$ gives (16).

Integrate the $a''$ term once and complete the square. With $f=a^{-3/4}\chi$, $\chi\ge0$ a smooth cutoff, this reads

```math
 \tfrac94\int (a')^2 a^{-5/2}\chi^2\le 4\int a^{-1/2}(\chi')^2 .
```

Take $\chi=1$ on $[-R,R]$ supported on $[-2R,2R]$ with derivative $O(1/R)$. The right side tends to zero, forcing $a$ constant. Undo the added quadratic and take the local uniform limit of mollifications (degree at most two is closed by interpolation). This proves the lemma.

For $k=m$ we obtain

```math
 F=\beta \xi_m^2+B(\xi_{<m})\xi_m+C(\xi_{<m}),                       \tag{17}
```

where the coefficients are $C^1$ by evaluation at three values and $\beta$ is constant by weight zero and continuity. Under $`\nu<0`$, (9) forces $\beta=0$. To check it, translate $H$ to the left by points $x_j\to-\infty$ of fixed phase in (4), and write the translates as $1+s v_j$ with $s=e^{x_j/2}$ and $v_j\to v$ smoothly locally, $v$ a nonzero combination of the two modes. Under the weighted dilation with scale $s^{1/m}$ the rescaled normalized jets tend to $(0,\ldots,0,D^m v)$. Thus $\Psi_l/s\to0$ for $`l<m`$ (orders $O(s^{2-l/m})$ before division) and $\Psi_m/s\to2\beta D^m v$. Equation (9) gives $2\beta(-1)^m D^{2m}v=0$, as claimed. This is the flat-end test of HJ in the present setting.

## 8. Restrictions at arbitrary order and reduction through order four

For $m=1$ the conclusion already follows from (17) and coercivity. For $m\ge2$ eliminate the affine top term of (17). If $Q$ is the primitive of $B$ in $\xi_{m-1}$ from zero, subtract $D(u^\alpha Q)$ from the density using

```math
 D(u^\alpha Q)=u^\alpha\left(\alpha\xi_1 Q+
                   \sum_j Q_j(\xi_{j+1}-\xi_1\xi_j)\right).          \tag{18}
```

This gives an equivalent continuous density $`u^\alpha R(\xi_1,\ldots,\xi_{m-1})`$ of the same weight and reflection symmetry. For $m=2$ it is polynomial by homogeneity and reflection. For $m=3$, Section 7 shows $R$ is quadratic or affine in $\xi_2$. Each coefficient is continuous homogeneous in $\xi_1$ of even integer weight and even by reflection, hence polynomial. In both cases Section 6 gives the contradiction.

### 8.1 A restriction on the next quadratic coefficient

For **every** $m\ge4$, put $k=m-1$. Section 7 gives

```math
 R=U(\xi_{<k})\xi_k^2+V(\xi_{<k})\xi_k+W(\xi_{<k})
```

with continuous coefficients of weights $2,m+1,2m$. We claim that $U$ is independent of the last $\lfloor(m+1)/3\rfloor$ of its arguments. In particular for both $m=4$ and $m=5$ it equals $`u_* \xi_1^2`$ with $`u_*\ge0`$.

Induct on $l=1,\ldots,\lfloor(m+1)/3\rfloor$, taking $j=k-l\ge2$. By the prior steps $U$ depends only on jets through $j$. Fix the lower normalized jets, and write $M(v)$ for $U$ with $\xi_j=v$. Then $|M(v)|\le C(1+|v|^{2/j})$ by weighted homogeneity. We show that

```math
 \int M(v)(D^l v)^2\quad\text{is nonincreasing under}\quad v_t=-D^4v. \tag{18a}
```

Use (15) at oscillation amplitude $N^{-j}$ and divide the integrated inequality by $N^{2l}$ before taking the limit. As in Section 7.1 the limiting normalized $j$-th jet is a freely chosen periodic $v$ at initial time and evolves by the indicated linear equation after rescaling time. Indeed choose the oscillation and its mean multiplied by the fixed height to account for normalization. For $1\le i\le l$, $\xi_{j+i}/N^i$ tends in the two-scale expression to $\partial_y^i v$. This follows by differentiating the leading difference in (15), whose remaining terms are smaller by a factor $N^{-1}$. All limits are taken first for fixed spatial cutoffs and then localized as in Section 7.1.

For $l=1$ both lower terms disappear after division. For $l\ge2$ set $\gamma=(l-1)/(m-2)$. Among the arguments of $V,W$ only $\xi_{m-2}$ can have a nonzero limit after weighted dilation by $N^{-\gamma}$, since $(i-j)/i$ strictly increases with $i\ge j$. That limit is $\partial_y^{l-1}v$. Now

```math
 2m\gamma<2l,\qquad (m+1)\gamma\le l,
```

since $`m\ge3l-1>2l`$ for $l\ge2$. Thus $W$ disappears. The only possible contribution from $V$ in the equality case integrates to zero in $y$, being a continuous function of $\partial_y^{l-1}v$ times its derivative. The common positive height factor can be cancelled. This proves (18a).

It follows that $M\ge0$ by testing a small sinusoid about a constant and letting time tend to infinity. Mollify $M$ by translations as before, retaining (18a), nonnegativity and at most linear growth. We keep the letter $M$ for this smooth function. Production is nonnegative on every period by spatial scaling. Use a periodic function $`v_R=R v_1(x/R)`$ equal to $x$ on $[-R,R]$ and smoothly cut off to zero beyond $2R$ in a period of length $6R$. Its production equals

```math
 \int M'(v_R)(D^l v_R)^2 v_R'''' + 2M(v_R)D^l v_R D^{l+4}v_R .
```

For $l=1$, integrating the first term by parts using $`M'(v_R)v_R'=D M(v_R)`$ leaves total production
$`\int M(v_R)(v_R'v_R'''''-v_R''v_R'''')=O(R^{-2})`$.
For $l\ge2$, $M'$ is of at most linear growth by mollification, so the two integrals are $O(R^{1-2l})$ and $O(R^{-2l})$ respectively. Thus the cost always tends to zero.

Perturb on the affine part by $\epsilon h$ for an arbitrary fixed compact test. First send $R\to\infty$. For $l=1$ the linear term must vanish, giving $`\int -M'(x)h''''(x)\,dx=0`$. Hence $M$ is polynomial of degree at most four, and linear growth and nonnegativity make it constant. For $l\ge2$ the first surviving term is quadratic, giving

```math
 \int M(x)D^l h\,D^{l+4}h\ge0 .
```

In this quadratic inequality take $h$ equal to $x^l/l!$ cut off on scale $R$ plus a fixed compact perturbation $\epsilon\varphi$. The unperturbed cost is $O(R^{-2})$ by linear growth, since $D^l h$ is bounded and $D^{l+4}h=O(R^{-4})$ for the unperturbed test. Passing to the limit and taking the linear term gives $\int M(x)D^{l+4}\varphi=0$. Again $M$ is polynomial and hence constant. Passing to the limit in mollification proves the induction. When just $\xi_1$ remains, weight two and reflection give the asserted form.

### 8.2 Completing order four

For $m=4$ write $`a=\xi_1,b=\xi_2,c=\xi_3`$. We have now proved $`R=u_*a^2c^2+V(a,b)c+W(a,b)`$.

**The remaining square.** Define $`Q(a,b)=\int_0^b V(a,t)\,dt`$. This is continuous of weight 7, odd under reflection of $a$, and $C^1$ for $a\ne0$, because there it is $a^7 Q(1,b/a^2)$ by homogeneity and parity. On this open set another use of (18) gives the equivalent expression

```math
 u^\alpha\big[u_* a^2 c^2 + a^8 f(b/a^2)\big]                       \tag{19}
```

with $f$ continuous. We show $`u_*=0`$ using (9) near zeros of $H''$.

By (4) take zeros $x_j\to-\infty$ of $H''$ where $`s=H'(x_j)>0`$ tends to zero. Indeed the leading sinusoid for $H''$ has simple zeros with alternating nonzero signs of the leading $H'$ there. Translating through whole periods and normalizing in (4) gives

```math
 H(x_j+x)=1+s v(x)+o(s),\quad v'''=-v,\quad
 v'(0)=1,\ v''(0)=0,\ v(0)=1
```

smoothly locally, since $v''=v'-v$. On $x=x_j+s y$ for bounded $y$, $a/s\to1$ and $b/s^2\to-y$ smoothly in $y$, by Taylor's formula at the exact zero. In particular $a$ is nonzero there.

Take a test variation $h(x)=\varphi((x-x_j)/s)$ for a fixed smooth function supported in $(-1,1)$ with nonzero integral. The first variation of the second term of (19) is $O(s^5)$, even for continuous $f$. Indeed vary by $\delta s^4 h$. In the $y$ coordinate the quantities $u$, $a/s$ and $b/s^2$ and their derivatives in $y,\delta$ are uniformly bounded for small fixed $|\delta|$ and $a/s$ stays away from zero. The map $y\mapsto (b/s^2)/(a/s)^2$ stays a smooth diffeomorphism on $[-1,1]$ with derivative bounded away from zero and endpoints independent of $\delta$. Change variables by this map. The resulting integral has factor $s^9$ and integrates the fixed continuous $f$ against a weight with uniformly bounded $\delta$ derivative, including the Jacobian. Dividing the derivative by $s^4$ proves the bound.

For the square term, the Euler derivative of $`u^\alpha a^2 c^2=u^{\alpha-4}u_1^2u_3^2`$ divided by $s^3$ tends uniformly there to

```math
 -2D(v'(v''')^2)(0)-2D^3((v')^2v''')(0)=-22 .
```

Indeed the first six derivatives of $v$ at zero are $1,0,-1,-1,0,1$. Thus (9) divided after testing by $s^4$ gives $`-22u_*\int\varphi=0`$. Consequently $`u_*=0`$.

By (14) on the open region $a\ne0$, the remaining function in (19) is quadratic or affine in $b$. Therefore $f$ has degree at most two and $P(a,b)=a^8 f(b/a^2)$ extends polynomially over $a=0$. To check that no singular boundary term was lost, the identity before (19) reads

```math
 P=W-\alpha a Q-(b-a^2)Q_a + ab V .
```

For $a=0,b\ne0$ this determines a continuous extension of $Q_a$ by division near the point. At $(0,0)$ it extends by zero, since it is of positive weight 6 and bounded on a compact weighted unit sphere by the extensions just obtained. The continuous $Q$ with $Q_b=V$ is now $C^1$ everywhere by the one-variable mean value theorem across $a=0$. Thus (18) holds globally, and the original entropy has a polynomial representative of weight 8. Again Section 6 rules it out. This completes the theorem.

## 9. Consequences and verification

Combining $\alpha\ge 2mn/3$ with the cap gives $(4m-3)n\ge(9/2)(2m-1)$, as asserted. In the requested interval a putative entropy below the order bound must therefore be nonpolynomial even modulo total derivatives, have order at least five, and after reflection averaging have no pure highest-jet square. The result leaves two possibilities open. High-order polynomial families might still cover the interval while obeying the order bound. A nonpolynomial $C^1$ entropy of order at least five might also evade that bound. Thus the quantified existence question remains unresolved.

The accompanying standalone Python verifier checks the finite arithmetic in the proof, including the excursion bound, the limiting coercivity margins before and after removing the translation mode, the unstable band, the next quadratic coefficient's scaling inequalities, the order-four variation and the threshold arithmetic. It includes deliberately false controls. The analytic arguments, including the functional-analytic decay lemma, are proved above and are not machine-verified. The program uses only integer and rational operations and can be run with Python 3.
