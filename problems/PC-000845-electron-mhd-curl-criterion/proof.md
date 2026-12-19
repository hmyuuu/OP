# A curl-of-current continuation criterion for resistive electron-MHD

## Result and scope

Let $\Omega=\mathbb R^3$ or $\mathbb T^3$ (period $2\pi$ for convenience), $`0<T<\infty`$, and $`\eta>0`$. Consider

```math
 B_t+\mathrm{curl}(J\times B)=\eta\Delta B,\qquad
 J=\mathrm{curl} B,\qquad \mathrm{div}B=0.
```

Use the smooth solution class of [PC-845](https://openrsi.foundation/openrsi-physics/#commons/p/PC-845), with continuity in every $H^m$, $m\ge4$, on compact time intervals in $[0,T)$. Write $P_j$ for smooth dyadic annular projections, defined below.

**Theorem 1.** The solution continues smoothly through $T$ if

```math
 \int_0^T d(t)\,dt<\infty,\qquad
 d(t)=\sup_{j\in\mathbb Z}2^{2j}\|P_j B(t)\|_\infty .                 \tag{1}
```

Equivalently one can use the homogeneous $\dot B^0_{\infty,\infty}$ seminorm of $\mathrm{curl}J$. In particular it suffices that

```math
 \displaystyle\int_0^T\|\mathrm{curl}J(t)\|_\infty\,dt<\infty.
```

Under (1) we obtain both $`\int_0^T\|\nabla^2B\|_\infty\,dt<\infty`$ and a uniform $H^4$ bound. The criterion is necessary as well, by Sobolev embedding for a continuing solution.

This answers the E-MHD question in Remark 3 following Theorem 1.1 of [Dai and Oh, arXiv:2407.04314v2](https://arxiv.org/abs/2407.04314v2) ([published version](https://doi.org/10.1007/s00021-026-01066-x)), the second partial target in [Mingzhe Li's proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/14). Their hypothesis controls the time integral of $`\|\nabla J\|_\infty`$. We retain their maximum-principle idea. The extra estimate here tracks a spatial radius using local fourth-derivative energy and Ohmic dissipation. The number of dyadic bands needed between the low and high cutoffs grows only logarithmically in the running field maximum. The integrated inverse square radius controls both tails. Section 6 exhibits a static obstruction.

Sections 7 and 8 give two further partial results. Theorem 2 allows arbitrarily large vertical amplitude and arbitrarily large initial vertical current norm in a restricted class of $2\frac12$-dimensional data. Theorem 3 gives global Schwartz-data solutions on $\mathbb R^3$ from planar profiles that vary sufficiently slowly in the third direction, with small three-dimensional perturbations.

Theorem 1 is conditional. It leaves open unconditional global regularity versus finite-time breakdown, including for general axisymmetric and $2\frac12$-dimensional data. No result about the coupled fluid equation or zero resistivity is asserted.

## 1. Notation and the two quantities to estimate

Replacing $B(t,x)$ by $\eta^{-1}B(t/\eta,x)$ and $T$ by $\eta T$ reduces to $\eta=1$ and preserves the integral in (1). For periodic functions all spatially weighted integrals and convolutions below use periodic lifts to $\mathbb R^3$. Unweighted global energies use $\Omega$. Tensor norms are Euclidean, and $\nabla^k$ includes all ordered partial derivatives. Constants $`C,c>0`$ can change from line to line and are independent of the solution and time unless specified.

Choose a radial smooth nonincreasing cutoff $\chi$ equal to one for $|\xi|\le1$ and zero for $|\xi|\ge2$. Set $\varphi(\xi)=\chi(\xi)-\chi(2\xi)$ and $P_j=\varphi(2^{-j}D)$ in Fourier multiplier notation. These symbols sum to one off the origin. A smooth compactly supported symbol at scale $\lambda=2^j$ acts by convolution with $\lambda^3 K(\lambda x)$ for a Schwartz kernel $K$, with identical bounds on periodic lifts. Using a slightly larger annular cutoff equal to one on the support of $\varphi$, we may differentiate a band at cost $C\lambda$ per derivative or invert $-\Delta$ at cost $C\lambda^{-2}$ in $L^\infty$. Thus

```math
 d\asymp \sup_j\|P_j\mathrm{curl}J\|_\infty
 \le C\|\mathrm{curl}J\|_\infty,\qquad
 \mathrm{curl}J=-\Delta B .
```

For derivatives the sum reconstructs the entire function, since the constant mode drops out. Convergence here also follows by Fourier inversion and Cauchy–Schwarz with $H^4$ for derivatives up to order two.

Define

```math
 M(t)=1+\max_{0\le s\le t}\|B(s)\|_\infty,\qquad G(t)=\|\nabla B(t)\|_\infty.
```

$M$ is nondecreasing and locally Lipschitz by smoothness. Splitting the geometric series $\sum_j\min(M2^j,d2^{-j})$ at $2^j=\sqrt{d/M}$ gives

```math
 G^2\le C M d .                                                       \tag{2}
```

When $d=0$, all derivatives vanish. The pointwise equation

```math
 (\partial_t-\Delta-J\cdot\nabla)|B|^2
 =-2|\nabla B|^2-2B\cdot(B\cdot\nabla)J
```

implies

```math
 \log M(t)\le\log M(0)+C\int_0^t\|\nabla^2 B(s)\|_\infty\,ds .          \tag{3}
```

Indeed multiply by $`\exp(-2\int_0^t\|\nabla J\|_\infty)`$ and use the scalar maximum principle. On $\mathbb R^3$ the field tends to zero at infinity uniformly on each compact time interval by continuity into $H^4$ and Sobolev embedding.

We will construct $`0<r(t)\le 1`$ so that

```math
 \int_0^t r^{-2}\,ds \le t+C\log(1/r(0))+C\int_0^t d\,ds,\qquad
 \|\nabla^2B\|_\infty \le C r^{-2}+C d(1+\log M).                     \tag{4}
```

These bounds close (3) by ordinary Gronwall. The radius is chosen *before* using (3).

## 2. Choosing the radius and estimating the frequency sums

Let $w(y)=(1+|y|^2)^{-4}$. At fixed $t,x,r$, set $f(y)=B(t,x+ry)$ and

```math
 E(t,x,r)=\int_{\mathbb R^3}w(y)|\nabla_y^4 f|^2\,dy
 = r^5\int_{\mathbb R^3}w((z-x)/r)|\nabla^4 B(t,z)|^2\,dz.
```

Write $S(t,r)=\max_{x\in\Omega}E(t,x,r)$. On $\mathbb R^3$ the integral is continuous and tends to zero as $|x|\to\infty$, by integrability of $|\nabla^4B|^2$. On the torus take $x$ modulo periods. The exact radius derivative satisfies

```math
 5E\le r\partial_r E\le 13 E,                                        \tag{5}
```

since the extra logarithmic derivative of the weight is $8|y|^2/(1+|y|^2)$. Put

```math
 A(t)=K M(t)^5
```

with an absolute $K\ge1$ to be fixed. Use $r=1$ when $S(t,1)\le A^2$. Otherwise take the unique $`0<r<1`$ such that $S(t,r)=A^2$. Indeed $S$ tends to zero as $r\downarrow0$ by bounded fourth derivatives on compact time intervals, and (5) passes to two-sided power bounds for $S$ by taking maxima.

At every center the chosen scale therefore gives $`\|\nabla_y^4 f\|_{L^2(w\,dy)}\le A`$. For $k=1,2$ and $\lambda=2^j\ge 1/r$, we claim

```math
 \|\nabla^k P_j B\|_\infty \le C A r^{-k}(\lambda r)^{k-5/2}.          \tag{6}
```

In the $y$ variables use $\Delta_y^2 f$ as input with annular multiplier $(i\xi)^{\otimes k}|\xi|^{-4}\varphi(\xi/(\lambda r))$. Its kernel is $L^{k-4}L^3 K_k(Ly)$ for $L=\lambda r$, where $K_k$ is Schwartz. The $L^2(w^{-1}dy)$ norm of this kernel is at most $C L^{k-4+3/2}$ for $L\ge1$ by substitution. Pair at $y=0$ by Cauchy–Schwarz and convert derivatives back to physical variables. This proves (6) uniformly in $x$.

For $k=1$, summing (6) and using $C\lambda M$ below $1/r$ gives

```math
 rG\le C A.                                                         \tag{7}
```

For $k=2$, split into three ranges.

* For $\lambda r\le M^{-1/2}$ the sum of $C\lambda^2 M$ is at most $Cr^{-2}$.
* For $\lambda r\ge A^2$ the sum of (6) is at most $C A r^{-2}(A^2)^{-1/2}=Cr^{-2}$.
* In between each band costs at most $Cd$, and there are at most $C(1+\log K+\log M)$ bands.

With $K$ fixed this proves the second bound in (4). It remains to control the time spent at small radii.

## 3. Two weighted interpolation estimates

We give the elementary argument because powers of $M$ matter. We use $`L^p(w)=L^p(\mathbb R^3,w\,dy)`$. For a smooth tensor $v$ and $`a_j=\|\nabla^j v\|_{L^{p_j}(w)}`$ with $2\le p_j\le\infty$, $p_j$ nonincreasing and $1/p_j$ affine in $j$, at interior indices with $`p_j<\infty`$ we have

```math
 a_j^2\le C a_{j-1}(a_{j+1}+a_j).                                    \tag{8}
```

Integrate one derivative off one factor in $\int w|\nabla^j v|^{p_j}$. Since $|\nabla w|\le 4 w$, the resulting absolute bound is

```math
 C\int w|\nabla^{j-1}v|\,|\nabla^j v|^{p_j-2}
          (|\nabla^{j+1}v|+|\nabla^j v|).
```

Hölder and $`\|h\|_{L^{p_{j+1}}(w)}\le C\|h\|_{L^{p_j}(w)}`$ when $`p_{j+1}\le p_j`$ give (8) for the nonincreasing exponents used here. Integration by parts follows by cutoff and passage to the limit, as all derivatives in this application are bounded and $w$ is integrable.

For $`b_j=\max_{0\le i\le j}a_i`$, (8) gives $`b_j^2\le C b_{j-1}b_{j+1}`$, also when $`b_j=b_{j-1}`$. Thus for $0\le j\le n$

```math
 b_j\le C_n b_0^{1-j/n} b_n^{j/n},\qquad b_n\le C_n(a_0+a_n).          \tag{9}
```

For the first inequality subtract $(\log C)j(n-j)/2$ from $\log b_j$ and use discrete convexity. For the second, if the maximum occurs at $`j<n`$, apply the first inequality there and divide out $b_n^{j/n}$. Zero norms follow directly.

At an active center ($`r<1`$, $E=A^2$), put $`F=\|\nabla_y^5 f\|_{L^2(w)}`$. Apply (9) with $v=f$, $n=5$ and all $p_j=2$. We obtain

```math
 A\le C M^{1/5}(F+M)^{4/5},
 \qquad F^2\ge c A^{5/2} M^{-1/2}-C M^2.                             \tag{10}
```

Next let $`j_f=\mathrm{curl}_y f`$ and, for each ordered fourth derivative $D^4$, write

```math
 R=D^4(j_f\times f)-(D^4 j_f)\times f .
```

The terms in $R$ have derivative orders $(1,4)$ or $(2,3)$ up to order of factors. Apply (9) with $v=\nabla_y f$, $n=3$, $p_j=6/j$ and $p_0=\infty$. Then $a_0=rG$, $a_3=A$, and by (7), $b_3\le C A$. Therefore

```math
 \|R\|_{L^2(w)}\le C\big(rG A+\|\nabla_y^2 f\|_{L^6(w)}
                                    \|\nabla_y^3 f\|_{L^3(w)}\big)
 \le C rG A.                                                        \tag{11}
```

## 4. Differentiating at the active scale

First take the **partial** time derivative at fixed $x,r$. In the scaled variables,

```math
 r^2\partial_t f=\Delta_y f-\mathrm{curl}_y(j_f\times f).
```

Test its fourth derivatives against $wD^4 f$ and sum. Diffusion contributes $-F^2$ and an error bounded by $C AF$. In the Hall term move the curl to $wD^4 f$. Its part with $wD^4 j_f$ paired against $(D^4 j_f)\times f$ vanishes identically. The part with $\nabla w\times D^4 f$ against that same product costs at most $C M A F$. The terms with $R$ cost at most $C(F+A)rG A$ by (11). Hence by Young's inequality

```math
 \frac{r^2}{2}\partial_t E
 \le -\tfrac12 F^2+C(M^2+r^2G^2)A^2.                                \tag{12}
```

By (10), $F^2/A^2\ge c K^{1/2}M^2-C M^2/A^2$. Thus a sufficiently large absolute $K$, chosen once for all, gives at every active center

```math
 \frac{\partial_t E}{E}\le C G^2-c M^2 r^{-2}.                       \tag{13}
```

Crucially the boundary term proportional to $M A F$ has been absorbed by diffusion even when the field is large.

Here are details justifying the moving radius. On any compact time interval in $[0,T)$, $r$ stays bounded away from zero. On that compact range of radii $E$ and its first derivatives in $t,r$ are bounded uniformly in the center by smoothness and the weight formula. Thus $S/A^2$ is locally Lipschitz in $t$ uniformly in those radii. If $`r(t_1)<r(t_2)`$ then $`S(t_1,r(t_2))/A(t_1)^2\ge (r(t_2)/r(t_1))^5`$ by (5), while $`S(t_2,r(t_2))/A(t_2)^2\le1`$. This proves local Lipschitz continuity of $r$, including the cap.

Write $Y=\log(1/r)\ge0$. At a time of differentiability of $r,A$ with $`r<1`$, freeze any maximizing center $x$. The function $s\mapsto E(s,x,r(s))/A(s)^2$ is at most one everywhere and equals one at $s=t$. Its derivative there is zero. Consequently

```math
 \frac{r\partial_r E}{E}\,Y'
 =\frac{\partial_t E}{E}-2\frac{A'}{A}
 \le C G^2-c M^2 r^{-2}.
```

There is no derivative of a maximizing center. Use (5) separately on the positive and negative terms and $A'\ge0$. At differentiability points with $r=1$, $Y'=0$ since $Y$ is at a minimum. Combining the two cases and using (2) gives almost everywhere

```math
 M^{-2}Y'+c\,\mathbf{1}_{\{r<1\}}r^{-2}\le C M^{-2}G^2\le C d/M.
```

Indeed $M^{-2}Y'=(M^{-2}Y)'+2M^{-3}M'Y\ge(M^{-2}Y)'$. Thus the integral of the first term is at least $-Y(0)$. This proves the first bound in (4).

## 5. Closing the estimate and continuing the solution

For $`D_t=\int_0^t d(s)\,ds`$, (3) and (4) yield

```math
 1+\log M(t)\le 1+\log M(0)+C(t+Y(0)+D_t)
           + C\int_0^t d(s)(1+\log M(s))\,ds .
```

Thus

```math
 1+\log M(t)\le [1+\log M(0)+C(T+Y(0)+D_T)]\,e^{C D_T}.
```

The initial value $Y(0)$ is bounded in terms of the initial data. For example on $\mathbb R^3$, $`S(0,r)\le r^5\|\nabla^4 B(0)\|_2^2`$. On the torus the same bound holds up to a constant for $r\le1$ by summing the decaying weight over translates of a fundamental cube. Now (4) gives the asserted integrability of the full Hessian, and (2) gives $`\int_0^T G^2<\infty`$.

For completeness, a direct continuation argument follows. Unweighted integration by parts gives

```math
 \frac12\frac{d}{dt}\|\nabla^m B\|_2^2+\frac12\|\nabla^{m+1}B\|_2^2
 \le C_m G^2\|\nabla^m B\|_2^2\qquad(m\ge1).                         \tag{14}
```

Indeed the leading Hall term cancels as in (12), with no boundary terms. Each commutator product has factors of orders $1+i,1+k$ on $B$, $i+k=m-1$. For $m\ge2$ apply the unweighted version of (8) to $v=\nabla B$ with $n=m-1,\ p_j=2n/j$, $p_0=\infty$. The weight derivative is absent, so $`a_j^2\le C a_{j-1}a_{j+1}`$ directly, and $`a_i a_k\le C_m G\|\nabla^m B\|_2`$ by discrete convexity and Hölder. For $m=1$ use $`G\|\nabla B\|_2`$ directly. Pair with the differentiated curl and use Young's inequality. At $m=0$ the Hall term cancels completely and one has the magnetic energy identity. This proves uniform bounds in every $H^m$ by Gronwall. The equation then bounds $\partial_t B$ in each $H^m$ using higher norms and the product rule, so $B$ has a common limit $B_T$ in all of them.

Here is a short construction of the restart, to specify the local theory used. Project the equation and initial value $B_T$ to $|\xi|\le N$ by the orthogonal Fourier projector $Q_N$, including $Q_N$ on the Hall nonlinearity. This gives a locally Lipschitz ODE on the band-limited solenoidal $L^2$ subspace, since derivatives there are bounded and the Fourier support gives an $L^2$ to $L^\infty$ bound. The energy identity and (14) hold uniformly since $Q_N$ commutes with derivatives and drops out of the tests. The $H^4$ energy $X$ (squared norm including lower derivatives) satisfies $X'\le C X^2$ by Sobolev embedding, giving a common positive lifespan. On this interval (14) bounds all higher norms uniformly as well.

Regard the projected solutions as solving the full equation with residual $`(I-Q_N)\mathrm{curl}(J_N\times B_N)`$, uniformly $O(N^{-1})$ in $L^2$ by the $H^1$ bound on the nonlinear term. For two such solutions $U,V$, the difference $W=U-V$ has Hall flux difference $(\mathrm{curl}W)\times U+(\mathrm{curl}V)\times W$. The first term cancels in the $L^2$ test, the second costs at most $`C\|\nabla V\|_\infty\|W\|_2\|\nabla W\|_2`$. Hence Young and Gronwall give a Cauchy sequence in $C_tL^2$, and interpolation with the uniform higher bounds gives convergence in every $C_tH^m$. Passing to the time-integrated equation constructs the smooth restart. The same difference estimate with zero residual proves uniqueness. Gluing at $B_T$ completes the proof.

## 6. What is gained over a static estimate

The hypotheses are compared as norms on fields. On smooth solutions the finite-time continuation tests necessarily agree on whether continuation is possible.

For a concrete obstruction to $`\|\nabla J\|_\infty\lesssim\|\mathrm{curl}J\|_\infty`$, take a smooth radial cutoff $\rho$ equal to one on $|x|\le1/2$ and zero on $|x|\ge1$. Write coordinates $(x,y,z)$ and set

```math
 \psi=\rho(x,y,z)(x^2-y^2)z,\quad
 b=(\partial_y\psi,-\partial_x\psi,0),\quad
 B_N(X)=\sum_{k=1}^N 4^{-2k} b(4^k X).
```

The fields are solenoidal and compactly supported and also fit inside a periodic chart. In the core $b=(-2yz,-2xz,0)$ is harmonic and $\mathrm{curl}b=(2x,-2y,0)$. Thus $`\partial_x J_N^1(0)=2N`$ while $-\Delta B_N$ is a sum of disjoint shell contributions, uniformly bounded in $L^\infty$. Even $`\|B_N\|_\infty`$ is uniformly bounded. This explains the need for a time-dependent argument in passing from curl to gradient.

For a second comparison on the torus take $`B_N=e_2\sum_{k=1}^N 8^{-2k}\cos(8^k x)`$, where $e_2$ is the second coordinate vector. Each dyadic annulus meets at most one pair of frequencies, giving $d\le4$, whereas $`\|-\Delta B_N\|_\infty=N`$. Thus (1) also removes the requirement to sum frequencies in the curl norm. These are examples of spatial norm gaps, with no claim of singular evolution.

## 7. A large-data class in two spatial variables

Here and below use unit resistivity, i.e. apply all data conditions to $B_0/\eta$ in physical variables. In this section $\Omega=\mathbb R^2$ or $\mathbb T^2$, with three-component fields and $\partial_3=0$. Use the same projections in the spatial dimension at hand, and write

```math
 L_a(u)=\sum_j 2^{aj}\|P_j u\|_\infty,\qquad a=0,1,2.
```

These seminorms omit constants. For smooth data in all $H^m$ they are finite and continuous in time on compact solution intervals. Indeed the low-frequency sum on Euclidean space converges by the $L^2$ Bernstein bound $`C2^{nj/2}\|u\|_2`$ in dimension $n$, from the kernel $L^2$ norm. At high frequency apply that bound after inverting powers of the Laplacian on each annulus. On the torus there are no arbitrarily low nonzero frequencies and the same high-frequency bound follows by counting Fourier modes. The local theory and (14) apply verbatim in two variables.

**Theorem 2.** Let $`B_0=(b_0,c_0)`$ belong to every $H^m$, with $b_0$ a solenoidal horizontal vector and $c_0$ a scalar. Set

```math
 m_0=\|b_0\|_\infty,\qquad H=m_0+L_0(b_0),\qquad Z=L_0(c_0).
```

There exist absolute $`C_*,\delta_*>0`$ such that the smooth solution is global if

```math
                  m_0 H\,\exp(C_* Z)\le\delta_* .                    \tag{15}
```

In that case $`\int_0^\infty \|\nabla B\|_\infty^2\,dt`$ is bounded in terms of $m_0,H,Z$. There is no restriction on the vertical mean on the torus. The horizontal mean is included in $m_0$.

### Heat and product bounds

We record bounds valid also in dimension three. If $u_t-\Delta u=F$, then

```math
 \sup_{s\le t} L_0(u(s))+\int_0^t L_2(u(s))\,ds
 \le C\left(L_0(u(0))+\int_0^t L_0(F(s))\,ds\right).                 \tag{16}
```

On a band of radius $\lambda$, the heat semigroup has $L^\infty$ operator bound $C e^{-c\lambda^2 t}$ on inputs supported there. Indeed put a smooth enlarged annular cutoff on the multiplier, rescale, and integrate by parts up to $n+1$ times in a largest coordinate of the kernel argument. The derivatives of the cutoff times $\exp(-\lambda^2t|\xi|^2)$ are bounded on the annulus by $C e^{-c\lambda^2t}$ with a reduced $c$. This gives an integrable kernel majorant times that exponential. Duhamel, time integration with weight $\lambda^2$, and summation prove (16). Also

```math
 L_1(u)^2\le C\|u\|_\infty L_2(u)                                    \tag{17}
```

by splitting at $`\lambda^2=L_2(u)/\|u\|_\infty`$ as in (2), with constant fields immediate.

Put $Q(B)=\mathrm{curl}((\mathrm{curl}B)\times B)$. For solenoidal $B$,

```math
 Q(B)=\mathrm{curl}\mathrm{div}(B\otimes B),
```

because the omitted term is the gradient of $-|B|^2/2$. In two variables this gives $Q_h=\nabla^\perp(b\cdot\nabla c)$, where $`\nabla^\perp=(\partial_2,-\partial_1)`$, and $Q_3$ is the scalar curl of $\mathrm{div}_h(b\otimes b)$. In particular

```math
 L_0(Q_3)\le C\|b\|_\infty L_2(b),\qquad
 L_0(Q_h)\le C\left(\|b\|_\infty L_2(c)+L_1(b)L_1(c)\right).         \tag{18}
```

To see the first inequality, let $S_j$ now denote the low pass with symbol $\chi(2^{-j}\xi)$, so $`S_j-S_{j-1}=P_j`$. Telescope $`S_j b\otimes S_j b`$ in $j$. Each difference is a sum of two products, each with one factor $P_j b$ and another factor bounded by $`C\|b\|_\infty`$. A product with Fourier support in $|\xi|\le C2^j$ costs at most $C2^{kj}$ times its sup norm in $L_0$ after $`k>0`$ derivatives, by summing a geometric series of output bands. Take $k=2$. The constant at the bottom of the telescoping sum disappears under derivatives. This argument gives in three dimensions as well

```math
 L_0(Q(B))\le C\|B\|_\infty L_2(B).                                  \tag{19}
```

For $Q_h$, telescope $`(S_j b)\cdot\nabla S_j c`$. The piece with $\nabla P_j c$ costs $`C\|b\|_\infty 2^{2j}\|P_j c\|_\infty`$ including the outer derivative. The piece with $P_j b$ costs $`C2^j\|P_j b\|_\infty \sum_{k<j}2^k\|P_k c\|_\infty`$. This proves (18).

### Closing the horizontal estimate

Let $v=\nabla^\perp c$. The horizontal equation is

```math
 b_t-\Delta b-v\cdot\nabla b=-b\cdot\nabla v.
```

By the maximum principle,

```math
 m=\sup_{s\le t}\|b(s)\|_\infty\le m_0 e^{C Y},\qquad
 Y=\sup_{s\le t}L_0(c(s))+\int_0^t L_2(c)\,ds ,
```

since $`\|\nabla v\|_\infty\le C L_2(c)`$. Write $`X=\int_0^t L_2(b)\,ds`$. Equations (16) and (18) yield

```math
 Y\le C(Z+mX),\qquad
 X\le C(H+mY)+C\int_0^t L_1(b)L_1(c)\,ds .
```

Here $`L_1(c)^2\le L_0(c)L_2(c)`$ by Cauchy–Schwarz, and (17) applies to $b$. Thus the last term is at most $`C\sqrt{mX}\,Y\le X/2+C mY^2`$. Consequently for a fixed $C_0\ge1$,

```math
 X\le C_0[H+m(Y+Y^2)],\quad Y\le C_0(Z+mX),\quad m\le m_0e^{C_0 Y}.
```

While $Y\le R=2C_0(1+Z)$,

```math
 Y\le C_0 Z+C_0^2 m_0 H
        [e^{C_0R}+e^{2C_0R}(R+R^2)] ,
```

using $m_0\le H$. The bracket is bounded by $`C e^{C_*Z}`$ for an absolute $`C_*`$ large enough. Choose $`\delta_*`$ so the second term is at most $1/2$. Since $Y(0)=Z$, continuity prevents reaching $R$. This bounds $m,X,Y$ throughout the lifespan. Equations (17) and the estimate for $L_1(c)$ give $`\int_0^t\|\nabla B\|_\infty^2\le C(mX+Y^2)`$. Continuation follows by (14).

### Comparison with the small vertical current condition

[Theorem 1.3 and (1.20) of Bae, Kang and Shin](https://arxiv.org/abs/2409.15847v1) ([published version](https://doi.org/10.1088/1361-6544/adf16c)) allow large $H^2(\mathbb R^2)$ data with a smallness condition on $`\|J_0^3\|_2`$ involving initial Sobolev norms. The norms in (15) are exactly invariant under dyadic spatial dilations on $\mathbb R^2$ and change by at most fixed factors under general dilations, since rescaled annuli have bounded overlap with the original annuli. Condition (15) gives a different sufficient class, including data with arbitrarily large $`\|J_0^3\|_2`$ even for fixed large $c_0$. We make no inclusion claim in the reverse direction.

For example, take a nonzero smooth compactly supported planar solenoidal field $p$. Sum $N$ translates with disjoint supports and multiply by $`a>0`$ to form $b_0$. Both $`\|b_0\|_\infty`$ and $`\|\Delta b_0\|_\infty`$ are bounded by $C_p a$. To ensure a uniform low-frequency sum as well, take $p=\nabla^\perp\phi$ with $\phi$ smooth compactly supported and separate the translates of the entire support of $\phi$. Then $`\|P_j b_0\|_\infty\le C_p a\min(2^j,2^{-2j})`$ by the bounded stream function and the Laplacian bound. For any fixed $c_0$ one can choose a fixed positive $a$ satisfying (15) for all $N$, yet $`\|J_0^3\|_2=a\sqrt N\|\Delta\phi\|_2`$. On the torus the single field $`b_0=(0,a\sin(Nx_1))`$ gives the analogous separation by frequency.

## 8. Global three-dimensional solutions for a family of Schwartz data

We give an application that allows variation in all three coordinates and arbitrarily large vertical amplitude. Keep $\eta=1$.

**Theorem 3.** Take two planar vector profiles $p,a\in C_c^\infty(\mathbb R^2\times\mathbb R;\mathbb R^2)$ with $\mathrm{div}_h p=0$, and set $q=\mathrm{div}_h a$. Suppose each slice $(p,q)(\cdot,s)$ satisfies (15) with the same absolute constants. For all sufficiently small $`\varepsilon>0`$, there is a global smooth solution on $\mathbb R^3$ for solenoidal data of the form

```math
 B_0^\varepsilon(x_h,z)=
 \big(p-\varepsilon\partial_s a,\ q\big)(x_h,\varepsilon z)+W_0(x_h,z), \tag{20}
```

where $W_0$ is any solenoidal Schwartz perturbation sufficiently small in $H^4$. Both smallness thresholds can be chosen depending only on the profiles. Indeed the horizontal divergence of the correction cancels $`\partial_z q(x_h,\varepsilon z)`$.

For instance choose $a$ with nonzero horizontal divergence and multiply it by any large constant. One can then choose a nonzero horizontal profile $p=\alpha\nabla_h^\perp\phi$ with fixed smooth compactly supported $\phi$ and sufficiently small $`\alpha>0`$. This allows arbitrarily large $L^\infty$ amplitude in (20), and even at fixed profiles with $q\ne0$ and $W_0=0$ the energy grows at least as $`\varepsilon^{-1}\|q\|_2^2`$ in squared norm. The dependence of $\varepsilon$ on the profiles is essential to the argument.

### Small-data step

For a smooth solenoidal field on $\mathbb R^3$ there is a fixed $`\delta>0`$ such that $`L_0(B_0)\le\delta`$ implies global existence. Indeed $`\|B\|_\infty\le L_0(B)`$ by reconstruction, so (16) and (19) give

```math
 P(t)\le C L_0(B_0)+C P(t)^2,\qquad
 P(t)=\sup_{s\le t}L_0(B(s))+\int_0^t L_2(B)\,ds.
```

Continuity keeps $P$ small for $\delta$ sufficiently small, and $`L_1^2\le L_0 L_2`$ gives continuation via (14).

### Planar evolution and its dependence on the parameter

Let $U(t,x_h,s)$ be the planar solution at parameter $s$ with data $(p,q)(\cdot,s)$. It vanishes outside a fixed compact set of parameters. By Theorem 2 and compactness of the initial profiles,

```math
 \sup_s\int_0^\infty\|\nabla_h U(t,\cdot,s)\|_\infty^2\,dt<\infty.
```

Here the supremum is outside the integral. By (14) every horizontal Sobolev norm is uniformly bounded in $s,t$. We also have

```math
 \sup_s\|\nabla_h^4 U(t,\cdot,s)\|_2^2\le C t^{-4}\quad(t>0).          \tag{21}
```

In fact if $`D=\|\nabla_h^4 U\|_2^2`$, Fourier interpolation and the uniform $L^2$ bound give $`\|\nabla_h^5 U\|_2^2\ge c D^{5/4}`$. Multiply $`D'+cD^{5/4}\le C\|\nabla_h U\|_\infty^2D`$ by the integrating factor $`\exp(-C\int_0^t\|\nabla_h U\|_\infty^2)`$. The resulting quantity $V$ satisfies $V'\le-c V^{5/4}$, and the factor is bounded below uniformly. This proves (21). Splitting the horizontal Fourier integral at $|\xi|=t^{-1/2}$ and using Cauchy–Schwarz with $L^2$ below and $\nabla_h^4$ above gives

```math
          \sup_s\|\nabla_h U(t,\cdot,s)\|_\infty\le C t^{-1}.         \tag{22}
```

On each fixed $[0,T]$, all parameter derivatives have uniform horizontal $H^k$ bounds. We detail a justification. For $h\ne0$ write $\delta_h f(s)=(f(s+h)-f(s))/h$, with the shift denoted by $\tau_h$. Induct on $\ell$ to bound $\delta_h^\ell U$ uniformly for $`0<|h|\le1`$ in every horizontal $H^k$, $k\ge4$. At order $\ell\ge1$ write $V=\delta_h^\ell U$. Applying the difference product rule to the Hall flux gives the two endpoint terms

```math
 (\mathrm{curl}_h V)\times\tau_h^\ell U
       +(\mathrm{curl}_h U)\times V ,
```

and products of lower differences (possibly shifted) bounded in $H^k$ by induction using $H^{k+1}$. Here $\mathrm{curl}_h$ is the three-component curl with third derivative zero. In the $H^k$ energy test move the outer curl as in (14). The highest derivative of the first term cancels, and the remaining flux terms have $L^2$ norms after differentiation bounded by $`C_{k,\ell,T}(1+\|V\|_{H^k})`$, using the uniform higher norms of $U$. Absorb by diffusion and use Gronwall, since the initial differences are uniformly bounded by smoothness. This proves the induction. Passing to distributional derivatives in $s$ gives the same bounds by weak compactness (or testing against $L^1_s H^{-k}$ functions). The first difference bound gives continuity in $s$, and the bounds at all orders give smooth representatives in space and parameter by Sobolev embedding. The equation gives the corresponding time regularity on finite intervals.

### Comparison in three dimensions

Set $`U^\varepsilon(t,x_h,z)=U(t,x_h,\varepsilon z)`$. For any fixed $T$ and $`0<\varepsilon\le1`$,

```math
 \|U^\varepsilon\|_{L^\infty([0,T];W^{5,\infty})}\le C_T,\qquad
 \|R^\varepsilon\|_{L^\infty([0,T];H^4)}\le C_T\sqrt\varepsilon,
 \quad R^\varepsilon=(\partial_t-\Delta)U^\varepsilon+Q(U^\varepsilon).
                                                                        \tag{23}
```

Use the original curl-cross-product formula for $Q$ here, since $U^\varepsilon$ need not be solenoidal. All terms without a vertical derivative cancel by the planar equation. Each remaining term gains at least one $\varepsilon$, and the $L^2$ norm costs $\varepsilon^{-1/2}$ under $s=\varepsilon z$. The mixed derivative bounds and compact parameter support justify these estimates, including for products.

For the genuine solution let $W=B^\varepsilon-U^\varepsilon$ and $`X=\|W\|_{H^4}^2`$. Its initial size satisfies $`X(0)\le C(\varepsilon+\|W_0\|_{H^4}^2)`$. Up to $T$ and within the lifespan,

```math
                       X'\le C_T(X+X^2+\varepsilon).                 \tag{24}
```

Indeed the flux difference consists of $(\mathrm{curl}W)\times W$, $(\mathrm{curl}W)\times U^\varepsilon$, and $(\mathrm{curl}U^\varepsilon)\times W$. For the first use exactly the cancellation and interpolation in (14), which require no divergence constraint on $W$, and $`\|\nabla W\|_\infty^2\le C X`$. For the second the term with all derivatives on $\mathrm{curl}W$ cancels. All remaining mixed flux derivatives up to order four cost $C_T\sqrt X$ in $L^2$ by (23). Pair them with the differentiated curl of $W$, absorbing by diffusion. Bound the residual by $C_T\sqrt{\varepsilon X}$. This gives (24). While $X\le1$ Gronwall gives

```math
 \sup_{t\le T}X(t)\le C_T(\varepsilon+\|W_0\|_{H^4}^2)
```

with times restricted to the lifespan. For sufficiently small parameters the right side is less than $1/2$, so by continuity the bound persists. For each fixed $\varepsilon$ the approximate field has finite $H^4$ norm on this interval, and the bound on $W$ and (14) ensure existence through $T$.

It remains to choose $T$ independently of $\varepsilon$. At time $T$, a three-dimensional band of radius $\lambda$ satisfies

```math
 \|P_j U^\varepsilon(T)\|_\infty
 \le C\min\{\lambda\,\sup_s\|U(T,\cdot,s)\|_{L_h^2},
                     \lambda^{-1}\|\nabla U^\varepsilon(T)\|_\infty\}.
```

The first estimate uses the $`L_z^1 L_h^2`$ norm of the convolution kernel, equal to $C\lambda$ by scaling. The second follows by inverting a derivative on the annulus, for example using $-\Delta$ and the gradient. Summing the geometric series and using (22) gives

```math
 L_0(U^\varepsilon(T))\le C\big(C/T+\varepsilon C_T\big)^{1/2},
```

where the outer constant and the numerator of $C/T$ are independent of $T,\varepsilon$. Also $`L_0(W(T))\le C\|W(T)\|_{H^4}`$ by the Bernstein bounds above. First fix $T$ large enough and then take $\varepsilon$ and $`\|W_0\|_{H^4}`$ small enough to make $L_0(B^\varepsilon(T))\le\delta$. The small-data step proves Theorem 3.

This is a sufficient family for the whole-space problem. It places a restriction on the planar profiles and the rate of variation in $z$. The result is independent of the coupled Hall-MHD small-data theorems in the proposal, and no claim of priority over all large-data constructions is intended.

## 9. Verification scope

The accompanying Python verifier checks algebra used in the proof, including the differentiated Hall cancellation, the interpolation and scaling exponents, the weight derivative, the signs in the moving-radius estimate, the explicit norm-gap examples, the planar reduction, and the scaling powers for slow variation. It uses exact arithmetic and rejects deliberately corrupted identities. Run `python3 verify_all.py` with `OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1`. It does not formalize the analysis or infer regularity by numerical simulation.
