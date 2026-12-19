# Surface and interior obstructions to energy stability in PC-846

**Partial result.** I use the admissible stars, energy and smooth trials of [Mingzhe Li's PC-846 proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/8), with $P=K\rho^{5/3}$. All negative directions below are supported strictly inside the fluid. They work already in the Cowling form. Index means the supremum of the dimensions of real negative definite subspaces of smooth trials.

## Results and limits

1. **Confined fields.** Every nonzero completely confined axisymmetric Grad–Shafranov solution with regular free functions as specified in §4 has infinite index. This includes arbitrary mixed fields of that class, with no smallness, sign, flux topology, toroidal fraction or stellar shape restriction. It suffices that the toroidal function be locally Lipschitz with the usual classical equations and the force function be Lipschitz at zero. The precise weaker alternatives are given below. This is an implication for exact equilibria. No existence assertion for the overdetermined confined problem is needed or made.
2. **Without symmetry.** For a confined field, stability requires $D^2(h+\Phi)=0$ on the entire boundary. Also, if the normal component carries asymptotically negligible energy in thin collars, stability forces

```math
   \int_{0<d<t}|B|^2\,dx=O(t^\beta)
   \quad\text{for every }\beta<5+\sqrt6,\qquad d=\mathrm{dist}(x,\partial\Omega).
```

   Where the magnetic direction approaches a continuous tangent line, stability forces collar energy to vanish faster than every power locally. In particular **any nonzero continuous leading vector profile of finite power order on any open surface patch forces infinite index**. A nonzero continuous surface trace of $(\mathrm{curl}B)/\rho$ is excluded, even with an added bounded multiple of $B$ in the current law.
3. **Either exterior condition.** A single interior magnetic zero where $DB$ has a nonreal eigenvalue forces infinite index, in three dimensions without symmetry. In particular, a nondegenerate poloidal extremum off the axis cannot have zero toroidal field in a stable star. The toroidal field need not vanish in a neighborhood.
4. **Nonvacuous mixed examples.** Section 6 constructs exact vacuum-extending mixed equilibria of the specified polytrope. One family has infinite index, with toroidal field arbitrarily close to the neutral circle. In another, the toroidal field is nonzero even on that circle of poloidal zeros and on every level above the maximum surface flux. Its index is at least $c/|\tau|$ for small nonzero relative toroidal amplitude $\tau$, uniformly for sufficiently small nonzero overall amplitude.
5. **An open instability criterion without symmetry.** Section 7 extends the vacuum result to a neighborhood defined by local $L^2$ norms of the field and a $C^2$ norm of the density, even for three-dimensional perturbations of the equilibrium. It implies instability for all near-reference GS stars with sufficiently small slopes of $k-k(0)$ and $I I'$ relative to flux, without controlling $I'$ separately.

The proposal does not require regular single-valued Grad–Shafranov free functions. The results leave open general confined fields, including possible fields separated from the surface, and general vacuum-extending fields, including the strong mixed case without an elliptic null. They do not decide the full existence question or assert a dynamical spectral theorem.

## 1. Interior tests

We spell out the setting. The fluid occupies a bounded $C^{2,1/2}$ ball-like domain in $\mathbb R^3$. The enthalpy $h=(5K/2)\rho^{2/3}$ is $C^{2,1/2}$ on the closed star, positive inside, zero with strictly negative outward derivative on its boundary. The density is extended by zero, with positive finite mass. The potential $`\Phi(x)=-G\int\rho(y)/|x-y|\,dy`$ is $C^{3,1/2}$. The solenoidal field $B$ is continuous across the boundary, $C^{1,1/2}$ up to it on each side, curl free in vacuum, $O(|x|^{-3})$ at infinity and of positive finite energy. Confinement means the exterior field vanishes. The star is static and the force equation is given below. The same pressure law is used on perturbation. Stability means nonnegativity of half the second derivative of the sum of internal, self-gravitational and magnetic energies under all smooth displacements, transporting mass and interior flux and matching the exterior harmonic normal flux. We only need displacements vanishing near the interface, for which that exterior problem never changes.

Set $s=3/2,\ U=h+\Phi,\ J=\mathrm{curl}B,\ g=\nabla\log\rho$, and $T=B\otimes B-|B|^2 I/2$. Thus $\mathrm{div}T=J\times B=4\pi\rho\nabla U$. Use $D_v w=(v\cdot\nabla)w$. For compactly supported $C^2$ trials satisfying $\mathrm{div}(\rho\xi)=0$, write $Q=8\pi\delta^2 W$. Directly from the specified form,

```math
 Q=\int \bigl(|b|^2-J\cdot(b\times\xi)\bigr)\,dx,\qquad
 b=D_B\xi-D_\xi B+(g\cdot\xi)B.                                      \tag{1}
```

The perturbed exterior field and both density terms vanish. An alternative formula involving no derivatives of $B$ is

```math
 Q=\int \left\{|D_B\xi|^2+2(g\cdot\xi) B\cdot D_B\xi+
 \tfrac12 |B|^2\,\frac{D^2\rho[\xi,\xi]}{\rho}
 +B\cdot D_B a+\tfrac12 |B|^2 g\cdot a\right\}dx,\qquad a=D_\xi\xi.       \tag{2}
```

Indeed the autonomous flow preserves the density pointwise in Eulerian variables since $`\rho(\varphi_t)\det D\varphi_t=\rho`$. Only the interior magnetic energy changes. Expand
$`\int |D\varphi_t B|^2\rho(\varphi_t)/\rho\,dx`$ to order two using $\varphi_t=x+t\xi+t^2a/2+o(t^2)$ in $C^1$. This gives (2). Equivalently, (1) follows for these flows by differentiating the magnetic energy once as $`-2\int\xi\cdot(J_t\times B_t)\,dx`$ in the $8\pi$ normalization and integrating the varied curl by parts. Smooth approximation of the initial field locally gives that identity at $C^1$ by the material expansion.

For a general compact interior trial use $b=\mathrm{curl}(\xi\times B)$ in the magnetic integral in (1). The additional Cowling terms in this normalization are

```math
 4\pi\int \delta\rho\,(\delta h+\xi\cdot\nabla U)\,dx,\quad
 \delta\rho=-\mathrm{div}(\rho\xi),\quad
 \delta h=-\xi\cdot\nabla h-\tfrac23 h\mathrm{div}\xi .
```

Indeed differentiating the fluid first variation $`\int\rho\,\xi\cdot\nabla U`$ gives these terms after integration by parts, together with $`4\pi\int\delta\rho\,\delta\Phi=-G^{-1}\int|\nabla\delta\Phi|^2`$ in the full form, where $\Delta\delta\Phi=4\pi G\delta\rho$ and $\delta\Phi$ decays. Thus the full form is bounded above by Cowling. On each compact interior set the Cowling form is continuous under $C^1$ approximation of trials, with no constraint required of the approximants. Strict negativity passes to compactly supported smooth mollifications. Disjoint supports give additivity in Cowling, so arbitrarily many disjoint negative trials give infinite index. We use these observations also for finite negative subspaces by continuity on their unit spheres.

## 2. A collar inequality in three dimensions

Assume confinement. Write $\Sigma=\partial\Omega$, $p(x)$ for nearest point in a sufficiently small inner collar and $n$ for the inward unit normal. The collar is parameterized by $p+d n(p)$. Uniformly,

```math
 \rho=c(p)d^s(1+O(d)),\qquad c(p)=\left(2\partial_n h(p)/(5K)\right)^s>0.
```

First $B=DB=0$ on $\Sigma$ on the inside. Indeed $DB=v\otimes n$ there by the zero trace and $v\perp n$ by solenoidality. Along the normal, $J\times B=-d|v|^2n+o(d)$, whereas force balance gives $O(d^s)$. Consequently

```math
 |B|\le C d^{3/2},\quad |J|\le C d^{1/2},\quad \nabla U|_\Sigma=0.       \tag{3}
```

The last claim follows by division by $\rho$. In particular $D^2 U|_\Sigma=\kappa(p)n\otimes n$.

For a fixed nonnegative Lipschitz weight $w$ on $\Sigma$, let

```math
 M_w(t)=\int_{0<d<t}w(p)|B|^2dx,\qquad
 N_w(t)=\int_{0<d<t}w(p)|B\cdot n(p)|^2dx,\qquad M=M_1.
```

Here $M(t)=O(t^4)$. We prove the following more local statement.

**Collar lemma.** Suppose $`M_w>0`$ at all small scales, $`N_w=o(M_w)`$, and $M_w(t)$ is not $O(t^\beta)$ for some $`4<\beta<5+\sqrt6`$. Take $w=1$ or $w=\lambda^b$ with $\lambda\ge0$ Lipschitz and integer $`b>\beta-4`$. Then every interior collar $`0<d<\delta`$ contains a compactly supported negative trial. In particular the index is infinite. Section 2.4 removes the upper restriction on $\beta$ under an alignment hypothesis.

### 2.1. Selection of scales

There exist $r_j\downarrow0$ with $`M_w(r_j)/r_j^\beta\to\infty`$ and

```math
 \frac{M_w(r_j L)}{M_w(r_j)}\le
 \begin{cases}
 L^3&0<L\le1,\\
 L^\beta&1\le L\le t_0/r_j
 \end{cases}                                                         \tag{4}
```

for a fixed small $`t_0>0`$. First take record scales $u_j\to0$ maximizing $M_w(t)/t^\beta$ on $`[\epsilon_j,t_0]`$ with the maxima tending to infinity. Next maximize $M_w(t)/t^3$ on $(0,u_j]$, obtaining $r_j$, since the ratio vanishes at zero. Between $r_j$ and $u_j$ the power 3 suffices. Above $u_j$ use the first maximum and $`M_w(r_j)/r_j^\beta\ge M_w(u_j)/u_j^\beta`$. Pass to a decreasing subsequence.

Push $`w(p)|B|^2dx/M_w(r_j)`$ in the collar forward under $x\mapsto d/r_j$. A subsequence converges vaguely on $`0<z<\infty`$ to a nonzero positive measure $\mu$, by local boundedness and (4). Indeed a continuous cutoff equal to one on $[1/2,1]$ captures at least $7/8$. The bounds (4) pass to $\mu((0,L])$ by enlargement and continuity of the powers. The corresponding normal measures tend to zero on compact intervals.

### 2.2. Reduction to a plane

Suppose a fixed collar admits no negative smooth trial. We show

```math
 \int_0^\infty
 \left\{\left(f'+\frac{s}{z}f\right)^2-\frac{s}{z^2} f^2\right\}\,d\mu(z)
 \ \ge 0\qquad (f\in C_c^\infty(0,\infty)).                            \tag{5}
```

Here is the localization argument including how the magnetic directions are averaged.

Use any compactly supported smooth vector field $X$ in $`y=(y_1,y_2,z)`$, $`z>0`$, with $\mathrm{div}(z^s X)=0$. At $p_0\in\Sigma$ take an orthonormal frame $E$ with third axis $n(p_0)$. At scale $r=r_j$ set

```math
 x=p_0+r E y,\qquad \xi(x)= E X(y)\,\frac{c(p_0) r^s z^s}{\rho(x)}.
```

This is a compact interior $C^2$ trial with exact weighted divergence zero. Its support has $`a_0r<d<b_0r`$ for fixed positive constants. Uniformly in the center, $\rho(x)/(c(p_0)r^s)\to z^s$ in $C^2$ on the test compactum. This follows by scaling $h$ first, using $h\in C^2$ and $`\min_\Sigma\partial_n h>0`$. In $r^2 Q$ the integrand with respect to $dx$ is therefore (2) in the $y$ variables for density $z^s$, trial $X$ and vector $E^T B(x)$, up to $o(1)|B(x)|^2$ uniformly. Denote the planar integrand by $F_X(y;b)$, quadratic in $b$.

Average this inequality over centers with $`w(p_0)dS(p_0)/r^2`$, using a finite partition of unity in continuous local frames. Also average over the two choices of frame differing by a right angle about the third axis. Divide by $M_w(r)$. To see the resulting kernel at a fixed $x$, write nearby centers in a graph over the tangent plane at $p=p(x)$ with tangential coordinate $r u$. On bounded $u$-sets, $dS/r^2=(1+o(1))du$ and in the limiting frame $y=(-u,d/r)+o(1)$. All contributing $u$ are uniformly bounded. To freeze the weight at $p$, use $|\lambda(p_0)-\lambda(p)|=O(r)$. For each $`\delta>0`$,

```math
 |w(p_0)-w(p)|\le\delta w(p)+C_\delta r^b
```

by expanding the power and using Young's inequality. The integrated cost before division is $`O(\delta M_w(b_0r))+O_\delta(r^{4+b})`$, negligible by (4) and $`4+b>\beta`$, taking $\delta$ to zero last. The kernel is continuous and compactly supported, so freezing the frame, partition factors and kernel at $p$ in the indicated coordinates costs $o(1)w(p)|B|^2$, negligible by (4). Use partition factors supported strictly in each frame patch. The normal component of $B$ can be discarded by Cauchy–Schwarz and $`N_w(b_0r)=o(M_w(r))`$.

In the horizontal plane the average of a quadratic form on a vector and its quarter turn is half the trace times the squared length. The integral over all $u$ permits rotating the integration coordinates in each frame. Thus the limiting inequality is exactly

```math
 0\le \int \int_{\mathbb R^2}\frac12
 \sum_{i=1}^2 F_X((y',z);e_i)\,dy'\,d\mu(z).                          \tag{6}
```

No convergence of derivatives of $B$, or pointwise alignment with a particular tangential direction, was used.

### 2.3. Test fields and contradiction

Fix a horizontal frequency $`k>0`$, write $g_0=s/z$, and put $D=f'+g_0 f$. Use the real and imaginary parts of

```math
 X=e^{ik y_1}(iD/k,0,f).
```

To make these legitimate in (6), take $`z^s X=(-\partial_z A,0,\partial_1 A)`$ with
$A=z^s f e^{ik y_1}\eta(y'/L)/(ik)$, where $\eta$ is smooth, compactly supported and nonzero. Add the two real inequalities and divide by $L^2\int\eta^2$. Terms in which a horizontal derivative hits $\eta$ give $O_k(L^{-1})$ after normalization, since the $z$-support is fixed. All other quadratic terms are the stated plane wave calculation in the limit $L\to\infty$.

For clarity, summing the two phases gives $a=(0,0,ff'+Df)$ in (2), so its horizontal derivative vanishes. The first term averaged over the two horizontal field directions is $(D^2+k^2 f^2)/2$, and the cross term is $-g_0 fD$. The remaining terms give $`(g_0'+g_0^2)f^2/2+g_0(ff'+Df)/2`$. Adding gives

```math
 \tfrac12\left[(f'+g_0 f)^2+(k^2+g_0')f^2\right].
```

Now $k\downarrow0$ proves (5).

Let $t=\log z$, let $\nu$ be the image of $z^{-2s-2}d\mu(z)$ under this map, and put $f=z^{-s}v(\log z)$. Then (5) says

```math
 \int (v'^2-sv^2)\,d\nu\ge0\qquad(v\in C_c^\infty(\mathbb R)).
```

By (4) the masses of unit intervals starting at integer $m$ are $O(e^{(\beta-5)m})$ for $m\ge0$ and $O(e^{-2m})$ for $`m<0`$. Pick

```math
 \max(1,(\beta-5)/2)<q<\sqrt{s}.
```

The positive function $v=\exp(-q\sqrt{1+t^2})$ and its derivative are square integrable for $\nu$, with $|v'|\le qv$. Multiply by smooth cutoffs equal to one on $[-L,L]$, supported on $[-2L,2L]$ with derivative $O(1/L)$, and pass to the limit. This contradicts $`q^2<s`$ and $\nu\ne0$. This proves the collar lemma. Choosing each successive collar thinner than the distance of all earlier supports to the boundary gives disjoint negative trials.

Taking $w=1$ gives the decay assertion in the results, also trivially if there is a field-free collar. The exponent $5+\sqrt6$ is sharp **for the limiting inequality (5) on power measures**. For $d\mu=z^{\beta-1}dz$, $d\nu=e^{(\beta-5)t}dt$. Conjugating $v=e^{-(\beta-5)t/2}u$ and integrating the cross term gives $\int (u'^2+((\beta-5)^2/4-s)u^2)dt$. Long dilates of a fixed bump show sharpness. This does not claim existence or stability of a star at the endpoint.

### 2.4. Continuous limiting direction

Suppose the support of the weight lies in a patch with a continuous unit tangent vector $e(p)$ and

```math
 \int_{0<d<t} w(p)\,|B-(B\cdot e)e|^2dx=o(M_w(t)).
```

Only the line matters, so local choices of sign suffice. For this case take **any** $`\beta>4`$ in the lemma, still using $`b>\beta-4`$ for nonconstant weights. All arguments up to (5) apply without the upper bound on $\beta$. There is also an inequality with the single horizontal direction $e_2$ in place of the half trace in (6). Indeed choose the second frame vector equal to $e(p_0)$, omit the frame rotation average and discard the perpendicular component by the displayed estimate. This works for merely continuous frames because the trial at each center uses a constant matrix.

For the same two plane-wave phases the $e_2$ direction has zero field derivative, leaving

```math
 0\le\int \left[\frac{s}{z}ff'+\frac{s^2-s/2}{z^2}f^2\right]d\mu
    =\frac{s}{2}\int (z^{2s-1}f^2)'\,z^{-2s}d\mu.
```

It follows that $\int \varphi' z^{-2s}d\mu\ge0$ for every nonnegative smooth compactly supported $\varphi$. Use $f=z^{1/2-s}\chi\sqrt{\varphi+\epsilon}$ with a compact smooth cutoff $\chi=1$ near the support and let $\epsilon\downarrow0$. Thus $z^{-2s}\mu$ has nonpositive distributional derivative. In particular its mass on $[1,L]$ is $O(L)$. To see this, mollify that measure on $`z>1/4`$ with a nonnegative smooth kernel of radius less than $1/8$. The resulting nonincreasing functions are uniformly bounded on $z\ge1$ by twice their integrals on $[1/2,1]$, bounded by local finiteness. Pass to the limit on compact sets, using the same estimate starting slightly to the left of 1.

Consequently $\mu((0,L])=O(L^{2s+1})=O(L^4)$ for large $L$, whatever the original $\beta$. Now the positive tail in §2.3 has the stronger bound $O(e^{-m})$, and the negative tail is unchanged. Taking $`1<q<\sqrt s`$ in (5) again gives a contradiction. This proves the strengthened lemma. If a direction converges uniformly up to sign wherever $B\ne0$ on a patch, apply the result with arbitrarily large powers of a cutoff equal to one on a smaller patch. Stability forces the energy there to be $O(t^\beta)$ for every $`\beta>0`$.

For example, suppose locally uniformly on an open patch

```math
 B(p+dn)=d^\alpha(A(p)+o(1)),\qquad A\text{ continuous and nonzero somewhere},
```

for any finite exponent $\alpha$. By (3), $\alpha\ge3/2$. At a point of the patch, rescaling space by $r$ and the zero-extended field by $r^{-\alpha}$ gives the local limit $z_+^\alpha A(p)$ in normal coordinates with frozen frame. Distributional solenoidality implies $A(p)\cdot n(p)=0$. On a smaller patch where $|A|$ is bounded below we have alignment and energy comparable to $t^{2\alpha+1}$. This contradicts stability in every collar.

## 3. Consequences for confined fields without symmetry

### 3.1. Surface Hessian

If $\kappa\ne0$ anywhere, choose a small open patch where it has constant sign and magnitude bounded below. There

```math
 \nabla U(p+dn)=d\kappa(p)n+O(d^{3/2}).
```

Since $B\cdot\nabla U=0$, one has $|B\cdot n|\le C d^{1/2}|B|$. Choose $w$ supported in the patch and identically one on a smaller patch. Test $\mathrm{div}T=4\pi\rho\nabla U$ against $n(p)\lambda(p)\zeta(d/t)$ with nonnegative nonzero smooth-in-charts cutoffs supported in the smaller patch and $`1/2<d/t<1`$. The absolute right hand integral is bounded below by $c_1t^{s+2}$ from the expansion. Integration by parts bounds the left by $C M_w(t)/t$, since the normal and projection are $C^1$ in the collar. Thus $`M_w(t)\ge c_2 t^{9/2}`$. The collar lemma applies with $\beta=19/4$, proving infinite index. Together with (3) this proves the surface Hessian obstruction.

The same argument excludes a locally uniform expansion
$\nabla U(p+dn)=d^\lambda(A(p)n+o(1))$ with continuous scalar $A$ nonzero somewhere and $`1\le\lambda<3/2+\sqrt6`$. Indeed $`N_w=o(M_w)`$, and now $`M_w(t)\ge c_2t^{s+\lambda+2}`$. Choose $`s+\lambda+2<\beta<5+\sqrt6`$ and a sufficiently high cutoff power. This includes orders beyond the second derivative of $U$ when additional regularity is available.

### 3.2. A current condition and the leading field

Suppose in the inner collar

```math
 J=\lambda B+\rho V+o(\rho),                                         \tag{7}
```

with $\lambda$ bounded, $V$ continuous up to the surface, and the remainder uniform. If $V$ is nonzero anywhere on $\Sigma$, then the index is infinite. We prove the uniform expansion

```math
 B(p+dn)=-\frac{c(p)}{s+1}\,n(p)\times V(p)\ d^{s+1}+o(d^{s+1}),
 \qquad V(p)\cdot n(p)=0.                                            \tag{8}
```

Here are details of the compactness argument. Extend the field by zero. Its distributional divergence is zero and its curl is the zero extension of $J$, since the trace vanishes. Locally uniformly bounded fields with bounded divergence and curl are precompact in $C^0$ on smaller balls for continuous representatives. Indeed multiply by a fixed cutoff. The identity $-\Delta B=\mathrm{curl}\mathrm{curl}B-\nabla\mathrm{div}B$ represents the product using first derivatives of the Newtonian kernel convolved with bounded, uniformly compactly supported data. Translation continuity of those kernels in local $L^1$ gives equicontinuity. This representation follows by applying the fundamental solution to the compactly supported product, or first mollifying it.

By (3) and (7), $J=O(d^s)$. In fact $B=O(d^{s+1})$. Otherwise, with $H(t)=\sup_{d\le t,\ x\in\Omega}|B|$, take record scales $r\to0$ maximizing $H(t)/t^{s+1}$ on $[\epsilon,t_0]$ with ratios tending to infinity. Center at the foot of a maximizing point for $H(r)$, rotate to the inward normal and divide the field at spatial scale $r$ by $H(r)$. These fields are bounded on each fixed ball by the record property, and their curls there are $O(r^{s+1}/H(r))$. On a subsequence the limit is curl free and divergence free on all space, hence harmonic, and vanishes on the open lower half-space. It must vanish everywhere, contradicting norm one at some point of the closed unit ball.

Now at arbitrary surface centers tending to $p$ use scale $r$ and divide by $r^{s+1}$, with frames converging to one at $p$. In that frame the limiting curl is $c(p)z_+^s V(p)$, by (7) and the improved bound. Its divergence is zero, giving $V(p)\cdot e_3=0$. The limiting field is uniquely
$`-c(p) z_+^{s+1}e_3\times V(p)/(s+1)`$. This has the required curl, divergence and zero lower half-space values, and differences are harmonic as above. Compactness over all centers gives (8).

It follows that $`M(t)\sim C_* t^6`$ with $`C_*>0`$, and $N_1(t)=o(M(t))$. The collar lemma with $\beta=7$ applies. The limiting power measure has exponent 6 and the coefficient after conjugation is $(6-5)^2/4-s=-5/4$.

## 4. Confined Grad–Shafranov equilibria

Use cylindrical coordinates $R,\phi,Z$ and write, off the axis,

```math
 B=\frac{\nabla\psi\times e_\phi+I(\psi)e_\phi}{R},\qquad
 \Delta_*\psi=\psi_{RR}-R^{-1}\psi_R+\psi_{ZZ},\qquad
 -\Delta_*\psi=I I'(\psi)+4\pi R^2\rho\, k(\psi).                     \tag{9}
```

Here $I I'(\psi)$ means $I(\psi)I'(\psi)$. Our signs give

```math
 J=I'(\psi)B+4\pi R\rho k(\psi)e_\phi,\qquad
 J\times B=4\pi\rho k(\psi)\nabla\psi.
```

Indeed the poloidal curl is $I' B_{\rm pol}$ and the toroidal curl is $`-\Delta_*\psi/R`$. We require the classical GS equations (or the displayed current identity and scalar equation almost everywhere), with a single flux and functions as indicated. In confinement the flux is constant on the boundary by $\nabla\psi=0$ there and is normalized to zero, so $I(0)=0$. Equivalently use the zero-exterior flux obtained by integrating the poloidal field. The boundary value is single since the smooth axisymmetric ball boundary is connected, with the flux extending continuously across the axis. For example $`\psi(R,Z)=\int_0^R rB_Z(r,Z)\,dr`$ using the global zero extension has $`\psi_Z=-RB_R`$ by solenoidality and is zero on the connected exterior. A shift of flux simply shifts the free functions.

* If $k$ is continuous at zero with $k(0)\ne0$ and $I'$ is bounded near zero, (7) holds with $`V=4\pi k(0)(-x_2,x_1,0)`$. This is nonzero off the axis on the surface, so §3.2 applies. Nothing more about the functions at other fluxes is used in this case.
* If $k(0)=0$ and $|k(u)|+|I(u)I'(u)|\le C|u|$ near zero, nontrivial confinement is impossible. This includes Lipschitz $k$ at zero and locally Lipschitz $I$ with the indicated equations. For clarity, near points where the derivative of a Lipschitz $I$ is undefined the formulation requires bounded choices for the coefficient in the current identity, and the a.e. equations in space.

To prove the second statement, in the open meridional half-plane $`R>0`$ extend $\psi$ by zero. It is locally $W^{2,\infty}$, using the first derivative formulas for the extended $C^1$ field. On any sufficiently small disk about a zero of $\psi$, $v=\psi/\sqrt R$ satisfies

```math
 |\Delta v|\le C_{\rm disk}|v|,
```

since $`\Delta_*(\sqrt R\,v)=\sqrt R(\Delta v-3v/(4R^2))`$. The equation holds also across the surface with no measure term. We give the continuation argument to specify the needed strength of this estimate.

About a center with a zero neighborhood in such a disk, write $r=e^t$ for polar distance. For a compactly supported $W^{2,2}$ function $b$ away from the center and positive half-integer $l\in\mathbb N+1/2$,

```math
 (l/2)\|r^{-l}b\|_{L^2(dt\,d\theta)}
 \le \|r^{2-l}\Delta b\|_{L^2(dt\,d\theta)}.
```

Indeed the conjugated symbol is $(l+i\sigma)^2-m^2$, whose modulus is at least $`|l-|m||\,(l+|m|)\ge l/2`$ for $m\in\mathbb Z$. Apply this with $b=\chi v$ in a centered ball of radius $a$ in the disk, $\chi=1$ on $`r<a/2`$, cutting off before $a$. Absorb $`C_{\rm disk}a^2\|r^{-l}b\|`$ for large $l$. The cutoff errors are $O((a/2)^{-l})$, hence $v=0$ on $`r<a/4`$ by letting $l\to\infty$. At any limit point of centers with zero neighborhoods, continuity gives a zero and thus a fixed disk for the estimate. Taking a nearby center and a fixed admissible radius shows that the limit point also has a zero neighborhood. The open set of such centers is therefore closed in the connected half-plane and contains the exterior. This gives $\psi=0$ everywhere, and then $B=0$, a contradiction.

This completes the confined result for regular free functions. The two cases need only the stated control near the exterior flux. A sublinear non-Lipschitz source at zero, for instance, need not admit the continuation argument.

## 5. A three-dimensional interior criterion

Let $`x_*`$ be an interior zero of $B$, $`A=DB(x_*)`$ and $`j=J(x_*)`$. We have $\mathrm{tr} A=0$. Differentiating the force at this point needs only continuity of $J$, since $`B(x_*)=0`$. Thus

```math
 4\pi\rho(x_*)D^2 U(x_*)=[j]_\times A,\qquad [j]_\times v=j\times v.
```

Symmetry implies $A j=0$. Indeed the curl of $j\times Ay$ is $j\mathrm{tr}A-Aj$. If $A$ has a nonreal eigenvalue, then $j\ne0$ since $A-A^T=[j]_\times$. Consequently the spectrum is $0,\pm i\omega$, $`\omega>0`$. The real plane $`P_*=\mathrm{im} A`$ satisfies $`A^2|_{P_*}=-\omega^2 I`$.

First work with the linear field $Ay$ and constant density. Take a unit vector $`\ell\perp P_*`$ and a nonzero $`v\in P_*`$. There is a nonzero smooth compactly supported function $F$ in an annulus with $D_{Ay}F=0$. In fact choose a basis formed by $v,Av/\omega$ and a kernel vector, and take a bump in the sum of squares of the three coordinates in this basis. The phase $\ell\cdot y$ is also invariant. Use

```math
 X_k=\mathrm{curl}_y\left[\frac{F(y)\sin(k\ell\cdot y)}{k}
 (-\ell\times v)\right]
   =Fv\cos(k\ell\cdot y)+O(k^{-1}).
```

This has zero divergence. The remainder and its derivative along $Ay$ are both $O(k^{-1})$ since the phase is invariant. Hence its $b$ in (1) is $-FAv\cos(k\ell\cdot y)+O(k^{-1})$. The coefficient of $F^2\cos^2$ is

```math
 |Av|^2-j\cdot(v\times Av)=v\cdot A^2v=-\omega^2|v|^2.
```

The integral tends to $-\omega^2|v|^2\int F^2/2$, by integration by parts in the oscillatory term. Fix a sufficiently large finite $k$.

Set $`x=x_*+r y`$ and $`\xi(x)=\rho(x_*)X_k(y)/\rho(x)`$. The weighted divergence is zero. In (1), $B(x)/r\to Ay$ in $C^1_y$, the density ratio tends to one in $C^1_y$, and $r g(x)\to0$ uniformly on the fixed support. Thus $r^{-3}Q$ tends to the strictly negative linear-model integral. Annuli on a decreasing sequence of scales can be made disjoint. This proves infinite index and also shows why no assumption on a whole curve of zeros is necessary.

For an axisymmetric field at an off-axis critical point of $\psi$ with $B_\phi=0$, the azimuthal column of $DB$ is zero, since the full field vanishes on the circle. The meridional block is a quarter turn times $D^2_{R,Z}\psi/R$, of trace zero and determinant $\det(D^2_{R,Z}\psi)/R^2$. At a nondegenerate extremum the determinant is positive, as required.

## 6. Exact mixed examples extending into vacuum

We give the construction because instability of a prescribed approximate field would not check the equilibrium requirement. We use the scalar flux and five-dimensional potential idea also used by [Jang, Strauss and Wu, §§1–2](https://arxiv.org/abs/2306.12553), with a second, nonlinear toroidal source and two adjustable flux levels. The following argument includes the needed invertibility proof.

### 6.1. Reference star and flux

Set $G=K=1$, $`p_+(H)=(2/5)^s(H_+)^s`$ (a density), and take $`H_c>0`$. Let $H_0$ solve

```math
 (r^2 H_0')'=-4\pi r^2 p_+(H_0),\qquad H_0(0)=H_c,\quad H_0'(0)=0 .
```

The regular solution follows by contraction of the twice-integrated equation on a short interval, with Lipschitz factor $O(r^2)$, then ordinary continuation. It decreases as long as positive and has a finite first zero $a$. Indeed if positive for all $r$, monotonicity would give $`-H_0'\ge C r H_0^s`$, hence $H_0=O(r^{-4})$. The mass inside a fixed positive radius would also give $-H_0'\ge C'/r^2$ for large $r$, contradicting that decay by integration to infinity. The derivative at $a$ is negative. Continue by the same equation with zero source outside. Write $`\rho_0=p_+(H_0)`$.

Denote the decaying Newton operator for $-\Delta$ in dimension $d=3,5$ by

```math
 {\cal N}_d f(x)=\int \frac{|x-y|^{2-d}}{(d-2)|S^{d-1}|} f(y)\,dy.
```

Then $`H_0=H_c+4\pi({\cal N}_3\rho_0-{\cal N}_3\rho_0(0))`$. Identify axisymmetric profiles in 3 and 5 dimensions by the same $(R,Z)$, with $R$ the norm of the first 2 or 4 coordinates respectively and $r^2=R^2+Z^2$. Put $`v_0={\cal N}_5\rho_0,\ P_0=R^2 v_0`$. The symbols $P_0$ and $P_{\rm f}$ here denote scalar fluxes, distinct from gas pressure. Radial integration gives

```math
 v_0(r)=\frac13\left(\frac{A_0(r)}{r^3}+D_0(r)\right),\quad
 A_0=\int_0^r t^4\rho_0(t)\,dt,\qquad D_0=\int_r^\infty t\rho_0(t)\,dt.
```

Thus the maximum surface flux is $`\sigma_0=a^2v_0(a)>0`$, with the exterior flux strictly decreasing along each nonaxial ray. The equatorial function $p(r)=r^2 v_0(r)$ has derivative $`r(2D_0-A_0/r^3)/3`$.

There is a unique nondegenerate maximum of $P_0$ in the meridional half-plane, at $`(r_*,0)`$, $`0<r_*<a`$, of value $`b_0>\sigma_0`$. To see strictness, the slope $`u=-rH_0'/H_0`$ increases on $(0,a)$. In fact

```math
 r u'=u^2-u+L,\quad L=4\pi r^2\rho_0/H_0,\quad rL'=(2-u/2)L .
```

Initially $`u'>0`$ by the center expansion. At a first zero of $u'$, $`0<u<1`$, so differentiating gives $`r u''=L'>0`$, which is impossible at a first zero from above. The logarithmic density slope is therefore strictly decreasing. Now

```math
 \frac{A_0}{r^5\rho_0}=\int_0^1 t^4\frac{\rho_0(rt)}{\rho_0(r)}\,dt,\qquad
 \frac{D_0}{r^2\rho_0}=\int_1^\infty t\frac{\rho_0(rt)}{\rho_0(r)}\,dt .
```

The first has strictly positive derivative and the second strictly negative derivative, by logarithmic differentiation on the positive support. The endpoint contributes zero. Hence $p'$, positive near zero and negative at $a$, changes sign with strictly negative derivative at its only zero. At fixed $r$ the angular factor is $\sin^2\theta$, with $\theta$ the polar angle, giving the other negative second derivative.

### 6.2. Two free functions and the fixed-domain equations

Let $b(t)=e^{-1/t}$ for $`t>0`$ and zero otherwise. Use either

```math
 F(u)=b(u-\sigma) \quad\text{or}\quad F(u)=b(u-\sigma)(B_c-u),
 \qquad (\sigma,B_c)\ \text{near }(\sigma_0,b_0).
```

We will tune the levels. Take small real amplitudes $\epsilon,\tau$. The desired scalar flux is $\psi=\epsilon P_{\rm f}$ with $P_{\rm f}=R^2 v$. In (9) take $I(\psi)=\epsilon\tau F(\psi/\epsilon)$ for $\epsilon\ne0$, and $k=\epsilon/(4\pi)$.

On the closed ball of radius $2a$ solve

```math
 \begin{split}
 H&=H_c+4\pi\bigl({\cal N}_3\rho-({\cal N}_3\rho)(0)\bigr)
             +\epsilon^2 P_{\rm f}/(4\pi),\qquad \rho=p_+(H),\\
 v&={\cal N}_5\left[\rho+\tau^2\,\frac{F(P_{\rm f})F'(P_{\rm f})}{R^2}\right].
 \end{split}\tag{10}
```

Extend the sources by zero outside that ball when taking potentials. Work in two copies of the Banach space of continuous profiles, even in $Z$, with the sup norm (equivalently rotation-invariant in the first coordinates). Near the reference solution the sources vanish in a fixed annulus at the outer boundary. The quotient is zero in a fixed neighborhood of the axis since $\sigma$ stays positive and $v$ stays bounded. These maps are $C^1$ including their parameters because $p_+$ is $C^1$, the flux nonlinearities are smooth on this neighborhood, and the potential maps are bounded. At $\epsilon=\tau=0$ the derivative of left minus right is triangular with lower diagonal block the identity and upper block

```math
 D w=w-4\pi\bigl({\cal N}_3(qw)-({\cal N}_3(qw))(0)\bigr),\qquad
 q=p_+'(H_0).
```

The subtracted operator is compact by equicontinuity of potentials of bounded sources. We verify injectivity, which gives invertibility by the compact Fredholm alternative.

For $Dw=0$ extend $w$ to all space by its potential formula. Then $-\Delta w=4\pi q w$, $w(0)=0$, and $w$ tends to a constant. The spherical mean vanishes by the homogeneous radial integral equation with zero central value. Degree one is absent by symmetry. Any nonzero spherical harmonic coefficient $y$ of degree $l\ge2$ satisfies

```math
 (r^2 y')'=(l(l+1)-4\pi r^2 q)y,\qquad y'(a)=-(l+1)y(a)/a .
```

It can be taken positive near zero with leading term $r^l$ after normalization. Indeed inserting $y=r^l z$ gives $(r^{2l+2}z')'=-4\pi q r^{2l+2}z$ with a regular solution $z(0)=1$ by the same local contraction. Reduction of order gives a second solution growing like $r^{-l-1}$, excluded by boundedness. The positive function $`u_1=-H_0'`$ solves the degree-one equation by differentiation and has $`u_1'(a)=-2u_1(a)/a`$. Now

```math
 (r^2(y'u_1-yu_1'))'=(l(l+1)-2)yu_1 .
```

The bracket starts at zero, so $y/u_1$ is strictly increasing while positive and cannot have a first zero. The boundary condition makes the bracket negative at $a$, a contradiction. Completeness of spherical harmonics proves $w=0$.

The Banach implicit function theorem gives a nearby solution, continuous in all parameters and uniform on a sufficiently small closed rectangle of levels as $(\epsilon,\tau)\to(0,0)$. Here and below only standard basic potential regularity is needed. For bounded sources in a fixed ball, first derivatives are bounded and continuous by the locally integrable differentiated kernel, with convergence in $C^1$ for uniform convergence of sources. The resulting sources are then uniformly Lipschitz, so convergence also holds in $C^{0,1/2}$ by interpolation, giving $C^{2,1/2}$ convergence of potentials on compact sets. To recall the potential estimate, a second derivative is a constant times the source plus a principal value integral against a kernel of order $-d$ with zero spherical mean. Subtract the source value at the center in the near integral. For points at distance $\delta$, the two near parts at radius $O(\delta)$ are $O(\delta^\alpha)$ for $C^{0,\alpha}$ data. In the far part the differentiated kernel bound gives $O(\delta\int_{2\delta}^{C} t^{\alpha-2}dt)$, also $O(\delta^\alpha)$ for $`0<\alpha<1`$, with the constant subtraction controlled by spherical cancellation (shifting the excluded ball changes it only in a comparable annulus). The smooth outer part costs $O(\delta)$. The estimate also applies after differentiating the source.

In particular $H$ is $C^{2,1/2}$ and $\rho$ is $C^{1,1/2}$ across its zero surface. Lifting this axisymmetric density to five dimensions preserves $C^{1,1/2}$. For the radial gradient this follows from $\rho_R(0,Z)=0$ and the formula $\rho_R x'/R$ for the first coordinates. At comparable radii the change of the unit vector costs $O(\min(1,|\Delta x'|/R))$ multiplied by $O(R^{1/2})$, and at widely separated radii the larger radius is bounded by twice the separation. The other derivative is scalar. Thus $v$ and the gravitational potential are $C^{3,1/2}$. Further interior smoothness where needed follows by the same differentiation away from the axis and from the zero-density surface.

### 6.3. Matching, level choice and admissibility

The positivity set of $H$ in the ball is a small $C^2$ radial graph deformation of $`r<a`$, by the strict derivative at the reference surface and the strict signs away from it. More precisely its boundary is $C^{2,1/2}$ with $`\partial_{\rm out}H<0`$. Denote this star by $\Omega$. The functions

```math
 S=\max_{\partial\Omega} P_{\rm f},\qquad L_*=\max_{\overline\Omega} P_{\rm f}
```

are continuous in the trial levels and tend uniformly to $`\sigma_0,b_0`$, respectively. The latter maximum occurs at a unique nondegenerate meridional critical point near $`(r_*,0)`$ by strict concavity there, the gap elsewhere and $C^2$ convergence. Choose the rectangle small with positive separated level intervals. For sufficiently small amplitudes the map $`(\sigma,B_c)\mapsto(S,L_*)`$ sends it into itself. Brouwer's fixed point theorem gives simultaneous equality. In the first family only the surface level matters.

With this choice $P_{\rm f}\le\sigma$ throughout the exterior within the ball. Indeed the radial derivative is strictly negative in a fixed small band around $r=a$ in a belt about the equator, by reference strictness and $C^1$ convergence. Outside that belt the reference values have a strict gap below $\sigma_0$ for $r\ge a$, which remains true down to $a-\delta$ for small $\delta$. At $r\ge a+\delta$ there is a uniform gap in all directions. Use radial monotonicity from the actual boundary in the remaining belt. Hence both sources in (10) vanish in vacuum. Extend $v$ by its global potential formula. Outside the ball the flux solves $`\Delta_*P_{\rm f}=0`$, vanishes at the axis and is $O(1/r)$ at infinity, so it also stays below $\sigma$ there by the maximum principle (a higher maximum would be attained off axis).

Now set

```math
 \Phi=-4\pi{\cal N}_3\rho,\qquad h=H|_{\overline\Omega},\qquad
 B=\frac{\epsilon}{R}\left(\nabla P_{\rm f}\times e_\phi+
                       \tau F(P_{\rm f})e_\phi\right).
```

The identity $`\Delta_*(R^2 v)=R^2\Delta_5 v`$ proves (9) inside via (10), and $\nabla(h+\Phi)=\epsilon^2\nabla P_{\rm f}/(4\pi)$. Hence the force equation holds exactly. The poloidal part is $`\epsilon\mathrm{curl}((-x_2v,x_1v,0))`$ on the three-dimensional slice, so there is no axis singularity. The toroidal part vanishes near the axis and matches to zero smoothly as a function of the flux at the surface threshold. Both parts are solenoidal, and the exterior curl vanishes. The global field has at least $C^{1,1/2}$ regularity. Kernel decay gives $v=O(r^{-3})$, $\nabla v=O(r^{-4})$ and hence $B=O(r^{-3})$. The nonzero surface flux maximum and zero axial flux imply a nonzero exterior field. For $\epsilon\tau\ne0$ both constructions have nonzero toroidal field on $`\sigma<P_{\rm f}<L_*`$. The graphs, density, potential, enthalpy, positive finite mass and magnetic energy therefore meet all stated conditions. If unit mass is desired, the rescaling

```math
 \rho_b(x)=b\,\rho(b^{1/6}x),\quad (h_b,\Phi_b)(x)=b^{2/3}(h,\Phi)(b^{1/6}x),
 \quad B_b(x)=b^{5/6} B(b^{1/6}x)
```

multiplies mass by $b^{1/2}$ at unchanged $G,K$ and preserves the signs of the tested forms by change of variables.

### 6.4. Instability and number of directions

For $F(u)=b(u-\sigma)(B_c-u)$ the field vanishes on the circle of poloidal maxima, and is genuinely mixed arbitrarily close to it. Section 5 proves infinite index.

For $F(u)=b(u-\sigma)$, the full field is nonzero on that circle. Write $\widehat B=B/\epsilon$. It converges locally in $C^1$ to the reference poloidal field $`B_0=\nabla P_0\times e_\phi/R`$, and its toroidal part is $O(|\tau|)$ in $C^1$ near the circle. We give a uniform range of unstable harmonics.

Use a fixed smooth compactly supported two-component meridional vector $`V=(V_R,V_Z)`$ near $`(r_*,0)`$. For integer $m\ge1$ take cylindrical components of the complex trial to be

```math
 \xi=e^{im\phi}\left(V_R e_R+\frac{i}{m\rho}
       [\partial_R(R\rho V_R)+\partial_Z(R\rho V_Z)]e_\phi+V_Z e_Z\right).
                                                                         \tag{11}
```

The real and imaginary parts are mass preserving by direct divergence. Their energies sum to the Hermitian version of (1). Divide that sum by $\epsilon^2$, i.e. use $\widehat B$ in (1). For the limiting pure reference coefficients and $m\to\infty$ the phase drops out, the azimuthal trial component contributes $O(1/m)$, and the integral is the meridional expression

```math
 2\pi\int \bigl[|b_V|^2-(\mathrm{curl}B_0)\cdot(b_V\times V)\bigr] R\,dR\,dZ,\quad
 b_V=D_{B_0}V-D_V B_0+(V\cdot\nabla\log\rho_0)B_0.                     \tag{12}
```

Here $V$ is embedded with zero azimuthal component. No $\phi$-derivative of the oscillation occurs in $`D_{B_0}`$.

Choose $V$ making (12) strictly negative. In meridional coordinates $`Y=(R-r_*,Z)`$, let $A_2$ be the meridional derivative of $B_0$ at the center. It has trace zero and positive determinant $\omega^2$. As in §5, take a nonzero annular bump $F_2(y)$ constant along $A_2y$ and set $`V=F_2(Y/\delta)v_2`$ for a fixed nonzero plane vector $v_2$. Under $Y=\delta y$, $`D_{B_0}V\to0`$, $`D_V B_0\to F_2 A_2 v_2`$, and the density term tends to zero. The azimuthal column of the reference derivative vanishes at the center. Thus (12) divided by $\delta^2$ tends to
$`-2\pi r_*\omega^2 |v_2|^2\int F_2^2\,dy<0`$.
Fix this test at a sufficiently small positive $\delta$.

For this fixed support the error of the normalized two-phase energy from (12) is bounded by

```math
 C\bigl(m^{-1}+m|\tau|+\eta(\epsilon,\tau)\bigr)
 \quad\text{if }m|\tau|\le1,\qquad \eta\longrightarrow0 .
```

Indeed the density has uniform $C^2$ bounds and a positive lower bound there. After removing the phase the azimuthal trial component and its meridional derivatives are $O(1/m)$. The only derivative of the phase in (1) is multiplied by $\widehat B_\phi/R$ in $D_{\widehat B}$, costing $O(m|\tau|)$. Unit-vector derivatives are bounded, and all other coefficient changes are bounded by uniform local $C^1$ differences of field and density, absorbed in $\eta$. The vectors in the quadratic products are uniformly bounded in this range.

Consequently there are $m_0$ and $`c_0>0`$ such that every $`m_0\le m\le c_0/|\tau|`$ has negative two-phase energy for all sufficiently small nonzero amplitudes. By axial invariance the two phases have equal energy, and different positive frequencies are orthogonal for the Cowling form by integration over $\phi$. Taking one real trial per frequency gives at least $c/|\tau|$ independent negative directions after decreasing the allowed amplitudes. All supports stay strictly interior. This count is a lower bound, with no assertion of a stability transition at larger amplitudes.

## 7. An open vacuum-extending regime

The test in §6.4 has a useful robustness property. Use the units and reference star of §6. Fix a compact solid region $D$ of revolution strictly inside $`r<a,\ R>0`$ containing the supports of the fixed $V$ of §6.4 in its interior. All $L^2(D)$ norms below use three-dimensional volume.

**Local criterion.** There exist $`d_0,c>0`$ depending on the reference test and region such that the following holds for any admissible equilibrium with $D\subset\Omega$, without symmetry. In these coordinates write $`B_{\rm pol}=B_R e_R+B_Z e_Z`$ even for a field depending on $\phi$. For some scalar $A\ne0$ put

```math
 e=\|\rho-\rho_0\|_{C^2(D)}+\|B_{\rm pol}/A-B_0\|_{L^2(D)},\qquad
 b=\|B_\phi/A\|_{L^2(D)} .
```

If $`e+b<d_0`$, the index is at least $c/b$ when $`b>0`$ and infinite when $b=0$. No derivative of the magnetic field appears in these bounds.

Take a nonzero real $F\in C_c^\infty(0,1)$, $f=F'$, and divide the circle into $N$ intervals of length $L=2\pi/N\le1$. On an interval starting at $\phi_j$, put $t=(\phi-\phi_j)/L$ and

```math
 C_V=\frac{\partial_R(R\rho_0 V_R)+\partial_Z(R\rho_0 V_Z)}{\rho_0},\qquad
 X=Vf(t)-L C_V F(t)e_\phi,\qquad \xi=(\rho_0/\rho)X,                    \tag{13}
```

extended by zero off the sector. This gives exact weighted divergence zero. At the reference pair $`(\rho_0,B_0)`$, formula (1) on $X$, divided by $L$, tends as $L\downarrow0$ to (12) multiplied by $\int_0^1 f^2dt/(2\pi)$. Indeed $`D_{B_0}`$ does not differentiate the angular factors and the azimuthal correction contributes $O(L)$ to the rescaled integral. This is a strictly negative limit independent of the sector. The identity between the two magnetic expressions (1) and (2) at fixed density does not require the reference pair itself to be in equilibrium.

In the portion $D_j$ of $D$ in this sector set

```math
 e_j=\|\rho-\rho_0\|_{C^2(D)}+L^{-1/2}\|B_{\rm pol}/A-B_0\|_{L^2(D_j)},\qquad
 b_j=L^{-1/2}\|B_\phi/A\|_{L^2(D_j)} .
```

By (2), the difference between $`Q[\xi]/(A^2L)`$ and the reference integral divided by $L$ is bounded by $`C(e_j+b_j/L)`$ when $`e_j+b_j/L\le1`$ and $e$ is sufficiently small. To verify this bound, set $W=\rho_0/\rho$. The trial $WX$ and its meridional derivatives through order two are uniformly bounded, with azimuthal component $O(L)$ in this norm. Each angular derivative up to total order two costs at most $L^{-1}$. The differences from $X$ obey the same bounds multiplied by $Ce$, since $`\|W-1\|_{C^2}\le Ce`$. In $a=D_\xi\xi$ the factor $L^{-1}$ of an angular derivative is paired with the $O(L)$ azimuthal component of the differentiating vector. Thus $a$ and its first meridional derivatives are $O(1)$, and $\partial_\phi a=O(1/L)$, with the corresponding difference bounds again multiplied by $Ce$. The frame derivatives are bounded since $R$ stays away from zero.

With measure $dx/L$ on $D_j$, it follows that $D_{B/A}\xi$ and $D_{B/A}a$ each differ from their reference counterparts by $`O(e_j+b_j/L)`$ in $L^2$. Their norms are bounded. The density coefficients in (2) change by $O(e)$ uniformly. Cauchy–Schwarz in each product proves the claimed estimate.

There are at least $N/2$ sectors with both $`e_j\le C_1 e`$ and $`b_j\le C_1 b`$ for an absolute $C_1$, since the averages of their squares are bounded by constants times $e^2,b^2$. On all those sectors negativity follows if $L$ is sufficiently small and $e+b/L$ sufficiently small. For $`b>0`$ choose $N=\lfloor c_1/b\rfloor$ with $`c_1>0`$ sufficiently small, then choose $d_0$ sufficiently small to ensure large $N$. For $b=0$ take arbitrarily large $N$. The disjoint sectors give the asserted index.

**Free-function consequence.** In (9) suppose $`\Omega\subset\{r<2a\}`$, $D\subset\Omega$, and

```math
 \|\rho-\rho_0\|_{C^0(\mathbb R^3)}+\|\rho-\rho_0\|_{C^2(D)}\le\eta,\qquad
 |k(u)-k(0)|+|I(u)I'(u)|\le\eta |u|                                   \tag{14}
```

throughout the interior flux range. Here use $C^1$ functions on that range and $I(0)=0$, with flux zero on the axis. For sufficiently small $`\eta>0`$ every such nonzero equilibrium is unstable, with index at least $c'/\sqrt{\eta}$. The conclusion allows functions that depend on the star. It needs no prescribed small value of $k(0)$.

Indeed the flux defined by the integral in §4 extends globally, and the exterior toroidal component is zero by the vacuum equations and regularity on the exterior axis. Set $v=\psi/R^2$. This is bounded and decays at infinity by the integral formula for $\psi$ and the given field decay (for large $R$, integrate $C r(1+r)^{-3}$ in cylindrical radius, and for large $|Z|$ bound $B_Z$ uniformly by $`O(|Z|^{-3})`$). Off the axis the flux and its first derivatives match by continuity of $B$. In five dimensions

```math
 v={\cal N}_5\left[4\pi\rho k(\psi)+{\bf1}_\Omega I(\psi)I'(\psi)/R^2\right],
```

with both terms taken as zero in vacuum and all profiles lifted as in §6. Indeed the lifted equation holds distributionally off the axis, and its right hand side is bounded by (14). In testing it, cutting out $`R<\epsilon`$ costs $O(\epsilon^2)$ on compact sets, since $v$ is bounded, the volume is $O(\epsilon^4)$ and cutoff derivatives cost at most $O(\epsilon^{-2})$. Decay eliminates the harmonic difference. Consequently, with $A=4\pi k(0)$,

```math
 \|v\|_\infty\le C|A|+C\eta\|v\|_\infty .
```

If $A=0$, absorption gives zero field, excluded. Otherwise the source divided by $A$ differs from $\rho_0$ by $O(\eta)$ in sup norm. The potential and first derivative estimates give $v/A-v_0=O(\eta)$ in $C^1(D)$, hence $e=O(\eta)$. The flux range is an interval containing zero, so integration of $(I^2)'=2I I'$ gives $I^2(u)\le\eta u^2$. Therefore $b=O(\sqrt\eta)$ as claimed. The families of §6 meet (14) for parameters tending to zero since $F F'$ vanishes below a fixed positive normalized flux threshold and is bounded on the realized normalized range.

## 8. Comparison and reproducibility

The [proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/8) distinguishes the general conjecture of [Reisenegger](https://doi.org/10.1051/0004-6361/200810895) from the axisymmetric target. [Lander and Jones, §§4–5](https://arxiv.org/abs/1202.2339) tested selected mixed configurations by time evolution, including a confined type. [Becerra et al., §4](https://arxiv.org/abs/2209.01042) discuss the limits of simulations. The confined implication here covers regular GS laws without a finite model survey. The thin-layer mechanism is related to classical magnetic buoyancy and interchange tests for planar fields, reviewed in [Wilczyński et al., §1](https://doi.org/10.1017/jfm.2022.325). Sections 2–3 derive the necessary inequality for a curved physical vacuum even when only a limiting measure of the magnetic energy is available.

The local displacement near a poloidal zero is related to the pinch mechanism of [Wright](https://doi.org/10.1093/mnras/162.4.339) and [Markey and Tayler](https://doi.org/10.1093/mnras/163.1.77). The proposal already treats purely poloidal instability as known. The points here are the nonsymmetric single-zero criterion, the exact mixed examples, and the index bound. [Jang, Strauss and Wu, Theorem 1.1](https://arxiv.org/abs/2306.12553) gives a pure poloidal construction. Section 6 proves the mixed construction separately. The toroidal energy fractions studied by [Armaza, Reisenegger and Valdivia](https://doi.org/10.1088/0004-637X/802/2/121) are not used as stability criteria.

The accompanying Python 3 verifier checks finite algebraic parts of the proof with exact rational arithmetic, including deliberately corrupted cases that must fail. It also checks an explicit compact profile for the limiting power measures in §2.3. In the conjugated variable take $u(t)=x^3(1-x)^3$ for $`x=(t+16)/16\in[0,1]`$, zero otherwise, and $k=1/4$. The cutoff is $C^2$ and can be smoothed in the limiting integral. Since $k^2 e^{2t}\le1/16$ on this support, twice the plane-wave energy divided by $\int u^2dt$ is at most

```math
 \frac{\int u'^2dt}{\int u^2dt}+\frac{(\beta-5)^2}{4}-s+\frac1{16}.
```

The exact bounds are $-841/640$ at $\beta=9/2$ and $-721/640$ at $\beta=6$. The general measure proof does not assume one of these two powers. The arguments involving regularity, compactness, limits, continuation, existence and choice of small parameters are analytic. The verifier does not formalize those arguments or certify a numerical stellar model.
