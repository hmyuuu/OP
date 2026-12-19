# PC-10692 | How much localization can a cosmological collapse operator buy?

**Partial solution.** I obtain a sharp localization inequality, solve the smeared comoving-energy entry problem in the de Sitter mode approximation, and derive a restriction on tensor collapse from flat-space graviton heating. I also classify a restricted family of geometric channels with the same laboratory limit. The latter gives explicit examples with different tensor predictions even after imposing strong localization.

The question of a fundamental relativistic law remains open. I use quantum scalar and tensor perturbations, a physical slicing, Hermitian white-noise CSL, and the power of conditional means for the classical primordial signal. There is no assertion of foliation independence, a nonlinear theory of gravity with conserved stochastic sources, or an empirical fit. All numerical budgets below are **conditional examples**.

## 1. Results and relation to earlier work

* For a linear measurement of a real Gaussian mode, let $A$ measure the integrated squared coupling to the desired quadrature and $B$ the corresponding coupling to its conjugate, in the normalization below. The latter is exactly the extra unconditional power in the target. The residual conditional variance in vacuum units satisfies

```math
       \frac1{1+A}\ \le S_{\rm res}\ \le\ \frac1{1+A}+c_* B,\qquad
       c_*=1.43922883\ldots .
```

  Both constants are optimal uniformly over time histories. Section 2.3 also gives the best coefficient of $B$ for each fixed $A$. The classical power in the same units is $1+B-S_{\rm res}$. This gives a uniform error bar on an explicit spectrum even when $A$ is enormous.
* For a Gaussian of fixed proper radius $r_C$, $b=Hr_C$, comoving energy density gives, over the full de Sitter mode history,

```math
      A,B=\frac{\sqrt\pi\,g_d}{2b}(1\ \pm e^{-1/b^2}),\qquad
      g_d=\frac{2\epsilon\gamma M^2 H^2}{m_0^2}.
```

  The upper sign gives $A$. Sections 3–4 give the exact finite-time answer, including the distinction between frozen and instantaneous fields. A scalar channel alone misses both tensor polarizations.
* For linear tensor measurements with the **same physical response functions** in flat space and during inflation, let $\mathcal P$ be the flat-space energy injected per volume per time into both graviton polarizations. With $`p_*=k/a_{\rm end}>0`$, every normalized quadrature has

```math
  S_{\rm res}\ \ge\ \left[1+
     \frac{4\pi^2 H\mathcal P}{p_*^6}\big(1+2p_*^2/H^2\big)\right]^{-1}.
```

  Section 5 proves a stronger matrix bound and the sharp cost at zero extra unconditional target power. In particular a vacuum-stable flat limit excludes tensor localization in this class. An explicit background dependence can evade the restriction.
* Section 6 derives the remaining freedom in local monitoring of intrinsic spatial curvature. Section 7 gives finite-window examples, an obstruction persisting through an ideal radiation era, and two ways of passing the same flat-limit and primordial localization tests. Section 8 specifies the resulting conditional CMB predictions and their limitations.

### What is already known

The [OpenRSI problem PC-10692](https://openrsi.foundation/openrsi-physics/#commons/p/PC-10692) asks for a physical derivation or selection. The supplied statement identifies no separate proposal text. [Carlesso et al., Eq. (1) and §2.6](https://doi.org/10.1038/s41567-021-01489-5) give the laboratory prescription and describe the sensitivity of cosmological tests to its extension. [Piccirilli et al., Eqs. (31), (35), (44) and Appendix B](https://arxiv.org/abs/2510.26378v2) use rescaled inflaton modes in semiclassical gravity and a rate $\lambda_0 k^{1+\alpha}/(\beta+k)^\alpha$. They already subtract the quantum width in constructing power. No reinterpretation of their data analysis is made here.

[Martin and Vennin, main text and supplement, especially Eqs. (75)–(77)](https://arxiv.org/abs/1906.04405) and [their response](https://arxiv.org/abs/2010.04067) already singled out the comoving density $\delta_m$ as exceptional. They analyzed a different density in detail, including radiation domination. Their [operator study](https://arxiv.org/abs/2103.01697) treats even-operator failure, linear Gaussian outcomes and phase-space dynamics. [León and Bengochea](https://arxiv.org/abs/2107.05470) investigate stress-tensor scalars and curvature-dependent parameters. Vacuum excitation in relativistic collapse is an old issue, e.g. [Pearle](https://arxiv.org/abs/quant-ph/9902046). The contributions claimed here are the inequalities, their sharpness, the explicit comoving calculation and the restricted geometric classification and tests below. No priority claim is needed. These results do not reverse an exclusion obtained for another slicing or with different post-inflationary dynamics.

## 2. A sharp bound on the power in individual realizations

### 2.1 Normalization and exact evolution

Work first with a finite set of real orthonormal Fourier modes. Use both sine and cosine for each independent wave vector pair. In the interaction picture let $X=(Q,P)^T$, $`[X_i,X_j]=iJ_{ij}`$, $`J_{12}=-J_{21}=1`$, $J_{ii}=0$. The initial Bunch–Davies (BD) state has zero mean and symmetrized covariance $I/2$. For independent real Brownian motions in increasing time $s$, take

```math
 d\psi=\sum_j\left(\Delta L_j\,dW_j-\tfrac12(\Delta L_j)^2ds\right)\psi,
 \quad L_j=n_j^T X/\sqrt2,\qquad
 \Delta L_j=L_j-\langle L_j\rangle .
```

The frame change has removed the free Hamiltonian. The real deterministic $n_j$ are square integrable over the interval. Write

```math
 K=\sum_j n_j n_j^T,\quad N=\int K\,ds,\quad
 S=2\,{\rm Cov}_\psi X,\quad U=2\,{\rm Cov}_{\rm ensemble} X .
```

Here the ensemble includes the within-state variance. With $m=\langle X\rangle$,

```math
 \begin{aligned}
 dm&=S\sum_j n_j\,dW_j/\sqrt2,\qquad
 S'=J K J^T-S K S,\qquad S(0)=I,\\
 U&=I+J N J^T,\qquad 2\,{\mathbb E} mm^T=U-S .
 \end{aligned}\tag{1}
```

Indeed Itô multiplication gives the drift $`-[L_j,[L_j,O]]/2`$ and stochastic coefficient $`\langle\{\Delta L_j,O\}\rangle`$ for an observable's expectation. Equivalently the Wigner density has diffusion $\frac14(J n_j\cdot\nabla)^2$ and noise multiplier $\sqrt2 n_j^T(X-m)$ per channel. A Gaussian with the moments in (1) solves this equation by differentiation. In particular the centered third moments vanish and subtracting $`2\,dm\,dm^T`$ gives the negative term in $S'$. The covariance stays positive, since $\det S=1$ by differentiating the determinant ($`(\det S)'=(1-\det S){\rm tr}(SK)`$) and $S\preceq U$ by integration. This also precludes finite-interval blowup. The means are jointly Gaussian with deterministic covariance. These formulas apply to multiple independent mode blocks and survive orthogonal mixing of the white noises.

For any unit target rotate the canonical axes so it is $Q$. Write $`n_j=(a_j,d_j)^T`$ and $a,d$ for the vectors in noise space. Set

```math
 A=\int |a|^2ds,\quad B=\int |d|^2ds,\quad
 S_{\rm res}=S_{11},\quad R=2\,{\mathbb E}\langle Q\rangle^2=1+B-S_{\rm res}.
```

A small $S_{\rm res}/R$ with nonzero $R$ describes narrow states centered on different outcomes. The conditional width is the same for every trajectory. Unconditional power alone cannot certify this.

### 2.2 Theorem and proof

Let $`c_*=z^2`$, where $`z>1`$ solves ${\rm artanh}(1/z)=z$. The left side decreases from infinity to zero, giving a unique root. Then

```math
 \boxed{\quad \frac1{1+A}\le S_{\rm res}\le\frac1{1+A}+c_* B,\qquad
 \frac{A}{1+A}-(c_*-1)B\le R\le\frac{A}{1+A}+B.\quad} \tag{2}
```

One may also take the lower bound $R\ge0$. The lower width bound follows from $`S_{11}S_{22}\ge1`$ and $S_{22}\le1+A$.

For the upper bound take any deterministic vector of weights $\ell$ and define
$`r(s)=e_1-\int_s^T\sum_j\ell_j n_j\,dv`$ with $T$ the final time. Differentiating $r^TSr$ in (1) gives the exact identity

```math
 S_{11}(T)=|r(0)|^2+\int_0^T\!\left[
 \sum_j(r^TJn_j)^2+|\ell|^2-
 \sum_j(\ell_j-r^TSn_j)^2\right]ds.                 \tag{3}
```

Choose $`D=1+A,\ \ell=a/D,\ t=(1+\int_0^s|a|^2dv)/D,\ Z=\int_s^T a\cdot d\,dv/D`$.
Then $r=(t,-Z)^T,\ t'=|a|^2/D,\ Z'=-a\cdot d/D$.
Dropping the last squares gives $S_{11}\le D^{-1}+E$, with

```math
 E=Z(0)^2+\int|t d+Z a|^2 ds
   =2Z(0)^2+\int t^2|d|^2 ds+2D\int t' Z^2ds .       \tag{4}
```

The boundary term in this integration by parts uses $t(0)=1/D$.

For $`c>c_*`$, put $`y=t/\sqrt c,\ w(t)=1-y\,{\rm artanh}\,y>0`$ on $[0,1]$.
Direct differentiation gives

```math
 ((c-t^2)w_t)_t+2w=0,\qquad
 h=-(c-t^2)w_t/w,\qquad h_t=2+h^2/(c-t^2),\quad h(0)=0 .
```

Thus $h(t)\ge2t$. Expand the nonnegative integral

```math
 \int(c-t^2)\left|d-\frac{h Z}{c-t^2}a\right|^2ds
 =\int(c-t^2)|d|^2ds-D h(1/D)Z(0)^2-2D\int t' Z^2ds .
```

This proves $E\le cB$, hence (2) by taking $`c\downarrow c_*`$.

**Sharpness.** If $d=0$, $S_{11}=1/D$ exactly. For the other side use the function $w$ at $`c=c_*`$, so $w(1)=0$. On $s\in[1/D,1]$ (shift the initial time), use one channel $`a=\sqrt D,\ d=-\delta\sqrt D\, w_s(s)`$, with $`D>1`$. Then $t=s,\ Z=\delta w(s)$. At $\delta=0$, $S={\rm diag}((Ds)^{-1},Ds)$, and the last square in (3) vanishes. For fixed $D$, its argument is smooth and even in $\delta$ by (1) and reflection of the second coordinate. The integral of that square is $O_D(\delta^4)$. Thus as $\delta\to0$ the ratio $(S_{11}-1/D)/B$ tends to

```math
 \frac{2w(1/D)^2/D+\int_{1/D}^1(s^2 w_s^2+2w^2)\,ds}
      {\int_{1/D}^1 w_s^2ds}.
```

Letting $D\to\infty$ now gives $`c_*`$ by integrating the equation for $w$ against $w$, since $w_s(0)=w(1)=0$. The order of these limits matters. Sharpness here concerns general linear histories, without restricting the spatial kernel.

### 2.3 Optimal refinement for a fixed exposure

For given $`A>0`$, put $t_0=(1+A)^{-1}$. The least possible coefficient of $B$ in the upper width bound (2), uniformly over $B$ and all histories with this $A$, is $c(A)=1/y_0^2$. Here $`0<y_0<1`$ solves

```math
 {\rm artanh}\,y_0-{\rm artanh}(t_0 y_0)
       +\frac{t_0 y_0}{1+t_0^2 y_0^2}=\frac1{y_0}.
```

The left side increases from zero to infinity. Indeed the difference of the two inverse hyperbolic tangents has positive derivative, and so does the rational term. Moreover $`{\rm artanh}(t_0y)>t_0y/(1+t_0^2y^2)`$, so $`1<c(A)<c_*`$. At $A=0$, (1) gives $S_{11}=1+B$ directly.

To prove the refinement, use $`c>c(A),\ y=1/\sqrt c`$ and replace the function in the square completion by

```math
 w(t)=1+ty\left[{\rm artanh}(t_0y)-\frac{t_0y}{1+t_0^2y^2}
                             -{\rm artanh}(ty)\right].
```

Adding a multiple of $t$ preserves the differential equation. Now $`w(t_0)=1/(1+t_0^2 y^2)`$ and $`h(t_0)=2t_0`$ exactly. The bracket is negative and decreasing for $t\ge t_0$, and the root equation gives $`w(1)>0`$. Thus the same square completion on $[t_0,1]$ proves the improved bound by continuity. At equality $c=c(A)$, $w(1)=0$. Use this $w$ in the small- $\delta$ example above at the specified $D=1+A$. Integration by parts gives

```math
 \int_{t_0}^1(c-t^2) w_t^2\,dt
      =2\int_{t_0}^1 w^2\,dt+2t_0 w(t_0)^2 .
```

This is precisely the boundary contribution needed for the limiting quotient to be $c(A)$, proving optimality. For example $`1.37435069<c(1)<1.37435070`$.

### 2.4 Exact evolution as a linear system

For an exact spectrum even when (2) is wide, use

```math
 Y'=JKJ^T V,\qquad V'=K Y,\qquad Y(0)=V(0)=I,\quad S=Y V^{-1}. \tag{5}
```

This is also a convergent integral prescription. The ordered series for its block propagator after degree $m$ has norm error at most $e^L L^{m+1}/(m+1)!$, $`L=\int\|K\|ds`$, by the ordered simplex volumes. Invertibility follows from $V'=KSV$.

## 3. Inflationary modes, rate and laboratory calibration

Use $\hbar=c=1$, reduced Planck mass $M$, $a_{\rm FLRW}=a=-1/(H\eta)$, $x=-k\eta=p/H$, $p=k/a$, $`k>0`$. Here $a$ denotes the scale factor. Use the de Sitter **mode approximation** to a rolling canonical single clock. Keep a positive constant slow-roll normalization $\epsilon$ while freezing $H$ in the mode equations. In an exactly empty de Sitter solution there is no such scalar clock. Theorems about the scalar are exact for the specified quadratic approximation.

Take the comoving spatial metric $`a^2[(1+2\zeta)\delta_{ij}+h_{ij}]`$, with transverse traceless (TT) $h$, polarization matrices of Frobenius norm one. For each real scalar or polarization $q$ the action is

```math
 \tfrac12\int d\eta\, a^2 Z_q(q'^2-k^2q^2),\qquad
 Z_\zeta=2\epsilon M^2,\quad Z_h=M^2/4 .
```

These are the customary quadratic actions in [Maldacena, §2](https://arxiv.org/abs/astro-ph/0210603), with the indicated polarization convention. The scalar Mukhanov–Sasaki variable is $v=a\sqrt{Z_\zeta}\zeta$. Define

```math
 F=\cos x+x\sin x,\quad G=\sin x-x\cos x,\quad
 l=(F,-G)^T,\quad d_0=(\cos x,-\sin x)^T,\quad C_q=\frac{H}{\sqrt{Z_q} k^{3/2}} .
```

Then

```math
 q=C_q l^T X,\qquad \dot q=-H C_q x^2 d_0^T X.         \tag{6}
```

Here and below a dot is the free proper-time derivative in the interaction picture. Indeed $`l_x=x d_0,\ l_{xx}-2l_x/x+l=0,\ FG_x-GF_x=x^2`$. These identities give $[q,a^2Z_q q']=i$, and the annihilation coefficient is proportional to $F+iG=(1-ix)e^{ix}$, the BD solution. The frozen growing-mode amplitude under free extrapolation is $C_q Q$. The actual field at $x=u$ uses target $l(u)/\sqrt{1+u^2}$. Both are legitimate tests and will be distinguished.

Use white noise per proper volume and proper time with a normalized spatial Gaussian of variance $r_C^2$ per direction. A local real channel density $\mathcal C$ has per-mode Lindblad operator in proper time

```math
 L=a^{3/2}\frac{\sqrt\gamma}{m_0}
        e^{-r_C^2p^2/2}\mathcal C_k,\qquad
 \gamma=(4\pi)^{3/2}\lambda r_C^3 .                   \tag{7}
```

The $a^{3/2}$ is from the square root of the spatial volume Jacobian for comoving orthonormal modes. The convolution of two normalized Gaussians is $`(4\pi r_C^2)^{-3/2}\exp[-|\Delta{\bf r}|^2/(4r_C^2)]`$. Thus for mass density the noise kernel in the double commutator with prefactor $-1/2$ is precisely $`\lambda e^{-|\Delta{\bf r}|^2/(4r_C^2)}/m_0^2`$, as in [Carlesso et al., §1](https://arxiv.org/abs/2203.04231). This fixes all volume and rate conventions. A scalar density of the form $T_{\mu\nu}n^\mu n^\nu$ uses a physical unit slice normal $n$. For slowly moving massive matter in a weak field the leading term is the rest-mass density, since each particle's local energy is $m+O(mv^2)$. The laboratory slicing must approach the inertial laboratory frame in this limit. A spatially constant background drops out of $\Delta L$.

## 4. Entry problem solved for comoving energy

On uniform-inflaton slices $\delta\phi=0$. Writing the lapse as $1+\alpha$, the linear scalar momentum constraint gives $\partial_i(H\alpha-\dot\zeta)=0$. Indeed the scalar shift Hessian cancels its trace gradient in the divergence of $`K^i{}_j-\delta^i_j K`$, and the inflaton momentum density vanishes. For $k\ne0$ this fixes $\alpha$. Perturbing the kinetic energy $`\dot{\bar\phi}^{\,2}/[2(1+\alpha)^2]`$ and using $`\dot{\bar\phi}^{\,2}=2\epsilon M^2 H^2`$ gives

```math
 \mathcal C_k=\delta\rho_{\rm com}
 =-2\epsilon M^2 H\dot\zeta
 =2\epsilon M^2 H^2 C_\zeta x^2 d_0^T X .               \tag{8}
```

This specifies the slicing, sign and perturbative order. A density quadratic in free perturbations is a different channel.

Set $b=Hr_C$, $`D_0=\gamma M^2 H^2/m_0^2`$, $`g_d=2\epsilon D_0`$.
Evolve from $x_i$ down to $u$, with positive integration measure $|dx|$ in that order. From (7)–(8), $a^3|dt_{\rm proper}|=k^3|dx|/(H^4 x^4)$ cancels both the mode volume and $x^4$. In (1),

```math
 K\,ds=2g_d e^{-b^2x^2}d_0 d_0^T |dx|,\qquad
 A=2g_d\int_u^{x_i} e^{-b^2x^2}\cos^2 x\,dx,\quad
 B=2g_d\int_u^{x_i} e^{-b^2x^2}\sin^2 x\,dx .            \tag{9}
```

Consequently the exact frozen unconditional fractional correction is $+B$, and the **realization** power is

```math
 \mathcal P_\zeta^{\rm means}
 =\frac{H^2}{8\pi^2\epsilon M^2}
       \big[1+B-(YV^{-1})_{11}\big].                    \tag{10}
```

Use (5) with (9) in chronological order. Equivalently the factor in brackets is $A/(1+A)+\Delta$ with $`-(c_*-1)B\le\Delta\le B`$. At zero coupling the power of means vanishes. At weak coupling it is $A+O((A+B)^2)$ in standard power units, by (1). The weak expansion is unnecessary for large $A$.

Over $u=0,\ x_i=\infty$, the integrals converge for $`b>0`$. Integrating the cosine transform of the Gaussian (differentiate in frequency and integrate by parts) gives

```math
 A=\frac{\sqrt\pi g_d}{2b}(1+e^{-1/b^2}),\qquad
 B=\frac{\sqrt\pi g_d}{2b}(1-e^{-1/b^2}).
```

There is no explicit $k$-dependence in this limit. At finite endpoints $`A+B=(\sqrt\pi g_d/b)[{\rm erf}(b x_i)-{\rm erf}(bu)]`$.
In particular, if $`u>0`$, $A+B\le g_d e^{-b^2u^2}/(b^2u)$, by bounding the tail with $x/u$ times its integrand. An arbitrarily early start need not ensure a collapse by the end.

For the instantaneous scalar or $v$, let $e=l(u)/\sqrt{1+u^2}$, $e_\perp=-J e$. Replace $A,B$ by $`e^TN e,e_\perp^TN e_\perp`$, and $S_{11}$ by $e^T S e$. This gives the exact ratio to the instantaneous free power. In particular the unconditional fractional correction for $v$ is

```math
 B_e=\frac{2g_d}{1+u^2}\int_u^{x_i} e^{-b^2x^2}
       [G(u)\cos x-F(u)\sin x]^2 dx ,
```

multiplying the free variance $(1+u^{-2})/(2k)$ as $1+B_e$. The variance across realization means uses $1+B_e-e^TS e$ instead. A useful general estimate is

```math
 B_e\le2B+\tfrac29u^6 A,\qquad A_e=A+B-B_e,             \tag{11}
```

since $G(0)=0,\ |G_x|\le x^2$. This bound applies to any $N$.

**Tensor obstruction.** Any isotropic scalar linear in a TT perturbation or its time derivatives has zero tensor response. In Fourier space the available symmetric rank-two contractions are built from $\delta_{ij}$ and $`k_i k_j`$. An antisymmetric contraction vanishes as well. Isotropic smearing does not change this. With a product BD state and block-diagonal quadratic evolution, a scalar-only CSL thus gives $R_h=0$, $S_h=I$. More generally if the whole dynamics commutes with the tensor sign flip, every realization stays even by the stochastic equation, so all tensor means vanish. This last argument does not exclude interactions that break the sign symmetry.

## 5. A cost of tensor localization independent of the shape of the smear

Assume real, homogeneous, polarization-independent, mode-diagonal linear tensor channels. Allow arbitrary physical filters in

```math
 L_j=a^{3/2}\,[\alpha_j(p)h+\beta_j(p)\dot h]              \tag{12}
```

per polarization in proper time. The coefficients include all coupling constants and windows. Crucially assume these same functions of $p$ apply to flat free gravitons. This is a restriction on the **response after reduction to the physical modes**. A covariant expression involving the expansion or a curvature-dependent rate can violate it. The argument uses only the double-commutator evolution for the lower bounds, even if the chosen stochastic representation is changed.

### Theorem

Write $Z_h=M^2/4$, $`w_j=(\alpha_j,p\beta_j)^T,\ W=\sum_j w_j w_j^T`$. In Minkowski space, per unit physical volume the two polarizations receive power

```math
 d\mathcal P(p)=\frac{p^2}{2\pi^2 Z_h}{\rm tr}(W)\,dp.    \tag{13}
```

For a mode swept from $p_i$ down to $`p_*=H u>0`$, let $\mathcal P_I$ be the integral over this band. Put

```math
 T(x)=[\,l(x),-x d_0(x)\,],\quad
 D(x)=T T^T=l l^T+x^2 d_0d_0^T,\quad
 C=\frac{4\pi^2 H\mathcal P_I}{p_*^6}.
```

In vacuum units the mean within-state covariance $\bar S$ satisfies

```math
 N\preceq C D(u),\qquad
 \bar S\succeq(I+N)^{-1}\succeq(I+C D(u))^{-1}.          \tag{14}
```

In particular set $\delta=C(1+2u^2)$. Then $S_{\rm res}\ge1/(1+\delta)$ in every direction and $U\preceq(1+\delta)I$. The fraction of total power in the means is at most $1-(1+\delta)^{-2}$. Thus every such filter has a necessary heating cost for a specified accuracy. The total heating can replace the band heating in the inequalities.

**Proof.** In flat space the Hamiltonian for a real mode is $`\Pi^2/(2Z_h)+Z_h p^2 h^2/2`$, $\dot h=\Pi/Z_h$. The double commutator injects $`(\alpha_j^2+p^2\beta_j^2)/(2Z_h)`$ per time, independent of state. Multiplying by two polarizations and $4\pi p^2dp/(2\pi)^3$ proves (13). In de Sitter, (6) gives

```math
 N=\frac{2H}{Z_h}\int_{p_*}^{p_i}T W T^T\frac{dp}{p^4}
 \preceq4\pi^2H\int_{p_*}^{p_i}\frac{D(p/H)}{p^6}\,d\mathcal P(p).
```

Use $W\preceq{\rm tr}(W) I$. The decisive monotonicity follows from

```math
 D_x=4x d_0d_0^T,\qquad 6D-xD_x=6l l^T+2x^2 d_0d_0^T\succeq0,       \tag{15}
```

where $`l=d_0-x(d_0)_x`$. This gives the first part of (14). For any conditional state, the uncertainty inequality for quadratures $v^TX,w^TX$ gives $(v^TSv)(w^TSw)\ge(v^TJw)^2$ by Cauchy–Schwarz on centered operators. Averaging and using Cauchy–Schwarz again gives the same for $\bar S$. Use $\bar S\preceq U$ in the second factor and maximize over $w$. This gives $\bar S\succeq JU^{-1}J^T=(I+N)^{-1}$. Finally ${\rm tr}D=1+2x^2$. For (1) the bound is trajectory-wise since $S$ is deterministic.

**Sharp form at zero added unconditional power.** Fix a unit target $e$. Require no additional unconditional power along it, so $e^T J N J^T e=0$. Positivity forces $T w_j$ parallel to $e$ almost everywhere on the band. Thus $N=A_e e e^T$ and

```math
 A_e\le\frac{C}{e^T D(u)^{-1}e},\qquad
 \inf S_{\rm res}=\left(1+\frac{C}{e^T D(u)^{-1}e}\right)^{-1}.       \tag{16}
```

Indeed the inequality follows from (14) by congruence. At $`x>0`$, $\det T=x^2$, so choose a single $w$ pointing along $T(p/H)^{-1}e$, normalized to any smooth heating profile concentrated just above $`p_*`$ in the nonempty band. Then $A_e$ integrates $`4\pi^2 H/[p^6 e^TD(p/H)^{-1}e]`$ against that profile. Thin shells approach the bound by continuity. Gaussian CSL attains the corresponding width $1/(1+A_e)$ exactly. This sharpness uses unrestricted filters at a fixed inflationary scale and for the target mode, without assuming spatial compactness or simultaneous optimality at all $k$. For $e=e_1$ the efficiency $1/(e^TD^{-1}e)=u^4/(G(u)^2+u^2\sin^2 u)$ tends to one. Vanishing flat heating makes (12) vanish almost everywhere. It cannot even start the required tensor reduction.

**Restriction for finitely many spatial derivatives.** Suppose that for each channel the two coefficients in (12) are polynomials in $p$ times a common window nonzero on an open subinterval of the swept band. This includes finite spatial derivatives followed by a Gaussian smear. Call the polynomials $`a_0,b_0`$. To have $B=0$ for the frozen target, positivity forces

```math
 a_0(Hx)(\sin x-x\cos x)=H x^2 b_0(Hx)\sin x .
```

The identity holds almost everywhere on the subinterval, hence everywhere by real analyticity of these two expressions after dividing out the window. Evaluating at all positive integer multiples of $\pi$ first forces $a_0\equiv0$, and then $b_0\equiv0$. Thus (16)'s exact zero-disturbance construction needs a more general response. This does not preclude arbitrarily small disturbance or an accidental cancellation between $B$ and $S_{\rm res}$ in the power of means. The same proof applies to (6) for the scalar.

**Beyond the de Sitter stage.** For free tensors in any continuing flat FLRW expansion, use a fixed initial BD normalization $`H_{\rm in}/(\sqrt{Z_h} k^{3/2})`$, and write the row of field solutions as $l^T$. Replace the second column of $T$ by $v=dl/d(k\eta)$. In logarithmic scale factor time, $dl/d\ln a=(p/H)v,\ dv/d\ln a=-2v-(p/H)l$. Hence $dD/d\ln a=-4vv^T$. The integrand bound becomes $`4\pi^2 H_{\rm in}^2 D\,d\mathcal P/(H p^6)`$, by the same change of variables. The matrix factor increases in the positive semidefinite order if $-d\ln H/d\ln a\ge-2$, since its derivative is proportional to $(6-d\ln H/d\ln a) D-4vv^T$. An endpoint bound continues to hold with these replacements. A late endpoint can greatly weaken it.

## 6. What laboratory calibration actually selects in an intrinsic curvature model

Consider a restricted physical hypothesis. There is a preferred clock (the comoving clock during inflation) and collapse monitors **intrinsic spatial geometry**, via a local linear perturbation of the spatial metric before the common spatial smoothing (7). Require invariance under infinitesimal spatial coordinate changes, no external spatial directions, at most two spatial derivatives, no time derivatives of the perturbation, and an isotropic positive noise norm with no further momentum dependence. This makes the channel sensitive to differences of spatial geometry that cannot be removed by a local choice of spatial coordinates. It is an additional postulate. It avoids having to continue an inflaton as a massive laboratory particle.

### Classification

At a point one may use spatial normal coordinates, removing changes to the metric and its first derivatives. In those coordinates the quadratic Taylor term is $-{}^{(3)}R_{ikjl}y^k y^l/3$, as follows by differentiating the radial geodesic condition $\Gamma^i_{jk}y^jy^k=0$ and antisymmetrizing connection derivatives for the curvature. Thus the linear data available are the spatial Riemann tensor. In three dimensions antisymmetric pairs dualize to single indices, giving a symmetric matrix with six components, equivalently the spatial Ricci tensor $R_{ij}$ (the double dual is proportional, up to sign convention, to the spatial Einstein tensor). With orthonormal indices write $\mathscr R={\rm tr}R,\ R^\circ=R-\mathscr R I/3$. An isotropic quadratic form on symmetric matrices is a combination of squared trace and squared traceless norm. Indeed diagonalize and use symmetry in the three eigenvalues. Positivity on all local curvature data requires both coefficients nonnegative. Thus, up to noise rotations and null channels, the squared channel strength has form

```math
 \sum_j|\mathcal C_j|^2=M^4\big[c_0|\mathscr R|^2+c_2\|R^\circ\|^2\big],\qquad c_i\ge0.       \tag{17}
```

The notation means linear channels with the square roots of these weights, using an orthonormal basis of traceless matrices. No quadratic collapse generator is used.

The linearized Ricci expression for a metric perturbation $`s_{ij}=2\zeta\delta_{ij}+h_{ij}`$ is

```math
 R_{ij}=\frac{\partial_k\partial_i s_{kj}+\partial_k\partial_j s_{ki}
                 -\nabla^2s_{ij}-\partial_i\partial_j{\rm tr}s}{2a^2}
 =p^2[(\delta_{ij}+\hat k_i\hat k_j)\zeta+h_{ij}/2].
```

Thus $`\mathscr R=4p^2\zeta,\ \|R^\circ_{\rm scalar}\|^2=2p^4|\zeta|^2/3`$. The TT and scalar images are orthogonal.

In the Newtonian limit assume the weak-field constraint as an **operator** on the reduced matter sector, with negligible anisotropic stress and no incident waves. The spatial metric is $(1-2\Phi)I$, and $2M^2\nabla^2\Phi=\rho_{\rm mass}$. This follows also from $M^2\mathscr R/2=\rho_{\rm mass}$ at linear order about a static flat slice, since the extrinsic terms in the Hamiltonian constraint are quadratic. Thus $p^2\zeta=\rho_{\rm mass}/(2M^2)$ in that limit. Substitution in (17) gives the **necessary and sufficient** normalization $`4c_0+c_2/6=1`$. For each nonzero wave vector the vector of channels is then a unit real vector times the mass-density mode. Rotation of the Brownian noises proves equivalence of the stochastic state law, including the centered term. The homogeneous mode is immaterial in a fixed total mass sector. Using only a classical expectation-value Newton potential would invalidate this derivation.

Impose the same normalization on every background to avoid introducing an extra scalar rate. The full remaining family is

```math
 c_0=(1-f)/4,\qquad c_2=6f,\qquad 0\le f\le1.             \tag{18}
```

Even if the coefficients are constants the laboratory test leaves an interval. The choice $f=1/3$ measures $`\sqrt2 M^2(R_{ij}-\mathscr R\delta_{ij}/2)`$ with the Frobenius norm. The trace alone, $f=0$, cannot produce tensor means. The laboratory proof is in the Newtonian matter sector, and by itself does not test independent graviton production.

### Spectrum and heating

Per real mode the strengths before (7) are $2M^2 p^2\zeta$ for the scalar and $`\sqrt{3f/2}\,M^2p^2 h`$ for either polarization. Equations (1), (5) now use

```math
 K\,ds=2g\,e^{-b^2x^2}l l^T|dx|,\qquad
 g_s=2D_0/\epsilon,\qquad g_t=6 f D_0 .                 \tag{19}
```

In particular $`g_t/g_s=3f\epsilon`$ ranges over the sharp interval $[0,3\epsilon]$. The curvature scalar channel in (19) differs from the comoving energy channel (8). The laboratory condition alone cannot distinguish them. Using $F^2+G^2=1+x^2$ and $|G|\le x^3/3$ gives the full-window formulas

```math
 A+B=\frac{\sqrt\pi g}{b}\left(1+\frac1{2b^2}\right),\qquad
 B\le\frac{5\sqrt\pi g}{24 b^7}.                       \tag{20}
```

These also give upper bounds for any subinterval. For (9) the analogous bound is $B\le\sqrt\pi g_d/(2b^3)$. All follow by Gaussian integration, with successive even moments in ratio $(2n-1)/(2b^2)$.

For constant $f$, insert $`\alpha^2=(3f/2)\gamma M^4 p^4 e^{-r_C^2p^2}/m_0^2,\ \beta=0`$ in (13). One obtains

```math
 \mathcal P=\frac{45}{2}\,f\lambda\frac{M^2}{m_0^2 r_C^4},\qquad
 A_t+B_t\le\frac{32\pi^2}{15}\mathcal P H r_C^6
                 \left(1+\frac1{2b^2}\right).           \tag{21}
```

The latter is equality for the full inflation window. Thus any **constant** $`f>0`$ incurs a precisely calculable flat vacuum cost.

## 7. Quantitative consequences and the remaining ambiguity

### 7.1 Finite-window tests

To test the bounds numerically, take illustrative inputs in GeV units without attempting a laboratory or cosmological parameter fit. Set

```math
 M=2.4\,10^{18},\quad m_0=1,\quad H=10^{13},\quad
 r_C=5\,10^8\ {\rm GeV}^{-1},\quad \lambda=10^{-40}\ {\rm GeV},
 \qquad \epsilon=10^{-4}.
```

Thus $`b=5\,10^{21}`$. Assume $bu\le1/2$ and $b x_i\ge1$. On $`[1/(2b),1/b]`$ the squared first component of either $d_0$ or $l$ exceeds $1/2$ and the Gaussian weight exceeds $1/3$. This gives $A\ge g/(6b)$ for all the following cases. Using (2), (9), (20) gives the rigorous bounds for the **frozen** target in the table.

| Channel | Lower bound on $A$ | Upper bound on $B$ | Upper bound on $S_{\rm res}$ |
|---|---:|---:|---:|
| Comoving energy, scalar | $`2\,10^{24}`$ | $`5\,10^{-19}`$ | $`8\,10^{-19}`$ |
| Intrinsic, scalar | $`2\,10^{32}`$ | $`4\,10^{-98}`$ | $`6\,10^{-33}`$ |
| Intrinsic, tensor, $f=1/3$ | $`2\,10^{28}`$ | $`4\,10^{-102}`$ | $`6\,10^{-29}`$ |

For example the comoving-energy mean power differs fractionally from free frozen power by less than $`6\,10^{-19}`$. Its instantaneous end-field residual is below $`2\,10^{-18}`$ by (11). These small errors measure the collapse contribution **within** the frozen-background approximation. They are not estimates of slow-roll errors. Modes with $bu\gg1$ require a separate calculation.

### 7.2 A conditional exclusion, including continued radiation-era monitoring

The last row comes at a cost, $`\mathcal P=6.912\,10^{-38}\ {\rm GeV}^5`$. To make the tradeoff concrete, assume an illustrative budget $\mathcal P\le10^{-89}\ {\rm GeV}^5$. One scale for such a test is $12M^2H_L^3$, from balancing a constant source against redshifting of a radiation bath of density $3M^2 H_L^2$ at expansion rate $H_L$. Applying a flat-space injection rate to such a bath requires a separate physical assumption.

* For any common response (12) and $`p_*\ge10^{-10}\ {\rm GeV}`$, (14) gives $`\delta<4\,10^{-15}`$ at this $H$, since $`p_*^{-6}(1+2p_*^2/H^2)`$ decreases.
* For the Gaussian curvature family with constant $f$, (21) gives $`A_t+B_t<3.3\,10^{-23}`$ **at every end momentum** under that budget. Neither assertion requires a perturbation expansion in the rate.

For the second assertion one can rule out strong localization even if the monitoring continues indefinitely through an idealized radiation universe. Match $a,a'$ at $\eta_e=-u/k$ to $`a=a_e y/u,\ y=k(\eta-2\eta_e)`$. Assume no TT surface source, so $h,h'$ are continuous. The radiation free solution vector is

```math
 l_r(y)=\frac{u\,l(u)\cos(y-u)+[l(u)-u l_x(u)]\sin(y-u)}{y},\qquad y\ge u,
```

as follows from $`(y l_r)_{yy}+y l_r=0`$. The proper-time factor $`a^3dt_{\rm proper}\,p^4=k^4d\eta`$ in (7) cancels the scale factor. The additional trace is therefore

```math
 2g_t\int_u^\infty e^{-(bu^2/y)^2}|l_r(y)|^2dy .
```

For $`0<u\le0.01`$, $|l(u)|=\sqrt{1+u^2},\ |l_x(u)|=u$. Using $|\sin(y-u)|\le y-u$ up to $y=1$, and $\le1$ thereafter, gives $|l_r|\le1.02\min(1,1/y)$. The additional trace is below $4.2g_t$, with $`g_t=(32\pi^{3/2}/15)\mathcal P H^2 r_C^7<0.093`$ from (21). Thus the total trace is below $0.4$, giving $`S_{\rm res}>5/7`$ and $`S_{\rm res}/R>1`$ whenever $`R>0`$, in any quadrature at any time in this toy history. No extrapolation to an actual multicomponent late universe is implicit.

### 7.3 Two explicit alternatives passing the flat and inflation tests

Let the preferred clock have background expansion $\theta=3H$ during inflation, and put $`X_b=(r_C\theta/3)^2`$. Keep the same (7) and (18). Consider

```math
       f_1=\frac{X_b}{3(1+X_b)},\qquad
       f_2=\frac{X_b}{3(1+X_b)^{3/2}} .                 \tag{22}
```

These examples illustrate the freedom in the rate. They have identical laboratory mass CSL, zero linear flat TT heating, and the same scalar law. A preferred clock with vanishing background expansion in the flat limit is assumed. At linear order the weights act on a curvature perturbation about zero intrinsic curvature, so only the background values enter. These examples evade (14)'s flat comparison by changing the response. The stochastic equations still obey (2).

With the inputs and finite window in §7.1, the two tensor **mean-power factors** obey disjoint bounds

```math
 1-6\,10^{-29}<R_{t,1}<1+4\,10^{-102},\qquad
 1-3\,10^{-7}<R_{t,2}<1-2\,10^{-8}.                     \tag{23}
```

For the second, $`4\,10^6<A_{t,2}<4.6\,10^7`$, $`B_{t,2}<7\,10^{-124}`$ by (19)–(20). Both residuals are below $`3\,10^{-7}`$. Inequality (11) also ensures strong localization of the actual end fields. These differences establish mathematical non-uniqueness under the specified tests. They do not establish observational distinguishability or late-time viability. The rates in (22) need further tests at nonzero late expansion and for nonlinear backreaction.

## 8. What is predicted

With the prescription that the free growing amplitudes of the conditional means seed subsequent **linear classical transfer**, the primordial powers are

```math
 \mathcal P_s(k)=\frac{H^2}{8\pi^2\epsilon M^2}R_s(k),\qquad
 \mathcal P_t(k)=\frac{2H^2}{\pi^2 M^2}R_t(k),\qquad
 r(k)=16\epsilon R_t(k)/R_s(k)
```

when $`R_s>0`$. This uses $k^3/(2\pi^2)$ times the mode variance and sums two tensor polarizations. For the intrinsic family use (19) in (5) and (1). For density alone use (9) and $R_t=0$. With transfer functions normalized to these powers, a specified linear cosmology gives

```math
 C_\ell^{XY}=4\pi\int d\ln k\,
 [\mathcal P_s\,\Delta_{\ell,s}^X\Delta_{\ell,s}^{Y*}
  +\mathcal P_t\,\Delta_{\ell,t}^X\Delta_{\ell,t}^{Y*}].
```

Here the tensor transfer product is understood as the equal helicity average. There is no scalar-tensor cross power. The mean fields are jointly Gaussian by (1), so every connected cumulant above two, including the primordial bispectrum and trispectrum, vanishes in this linear Gaussian model. This remains true under linear transfer. If the collapse stays active one must propagate (1) further with the relevant free solutions, as illustrated in §7.2. The transfer formula with a single initial amplitude assumes subsequent sources and decaying modes can be neglected.

A complete answer would have to justify the clock and the response from a relativistic dynamics, control energy exchange, select the rate law also outside inflation, and compute nonlinear statistics and transfer. None of the inequalities establishes that (22) is fundamental. They identify a sharp cost for a large class of alternatives and show why laboratory calibration plus localization alone leaves physically consequential freedom.

### Verification scope

The accompanying Python program uses rational arithmetic for algebraic checks, enclosures, a near-extremizer and the numerical inequalities. It separately checks smooth evolution by floating-point integration. Negative controls must be rejected. The analytic arguments above carry the continuum and optimality claims. The program does not test the physical postulates.
