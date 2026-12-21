# Finite-band scattering in three dimensions — squared X-rays and one-potential uniqueness

**Partial solution to PC-90509.** Fix $`0<k_-<K`$, put $R=2K$, and suppose two real Schwartz potentials on $\mathbb R^3$ have the same complex far field in the question. Write $`q=V_1-V_2`$. For a unit vector $e$ let $P=e^\perp$ and set

```math
 X_e V(y)=\int_{\mathbb R}V(y+te)\,dt,\qquad y\in P.
```

More explicitly, $\langle x\rangle=(1+|x|^2)^{1/2}$, and each $V$ is smooth, independent of $k$, with $\langle x\rangle^N\partial^\alpha V$ bounded for all $N,\alpha$. The field satisfies

```math
 (-\Delta+V-k^2)u=0,\qquad u=e^{ikd\cdot x}+u^s,\qquad
 u^s(\rho\theta)=\rho^{-1}e^{ik\rho}A_V(k,\theta,d)+O(\rho^{-2})
```

with $\rho(\partial_\rho-ik)u^s(\rho\theta)\to0$ uniformly in $\theta$ as $\rho\to\infty$. The data hypothesis is $`A_{V_1}=A_{V_2}`$ throughout $[k_-,K]\times S^2\times S^2$. The Fourier transform denoted by a hat uses $e^{-ix\cdot \xi}$ and no prefactor. A transform on $P$ uses its Euclidean area measure, so Fubini gives $`\widehat{X_eV}=\widehat V|_P`$.

## Results

1. At **every sufficiently large** $k$ the two physical far fields coincide whenever $k|\theta-d|\le R$. The threshold can depend on both potentials and the band.
2. For every $e$, every $\xi\in P$ with $|\xi|\le R$, and $j=1,2$,

```math
      \widehat{(X_e V_1)^j}(\xi)=\widehat{(X_e V_2)^j}(\xi).                 \tag{1}
```

   The case $j=1$ is the known Fourier ball. The case $j=2$ gives the low frequencies and all polynomial moments of the nonnegative function $(X_e V)^2$. Together they determine the high-frequency energy on **each ray** with measure $`r\,dr`$.
3. **One potential suffices for a decay hypothesis.** On each of a collection of planes $P$ whose union is dense in $\mathbb R^3$, suppose at least one of the two potentials $V_i$ satisfies

```math
   \sum_{j\ge1}
   \left\|\Delta_P^j(\widehat V_i|_P)\right\|_{L^2(P\cap\{|\xi|>R\})}^{-1/(2j)}
   =\infty.                                                            \tag{2}
```

   The choice may depend on the plane. A zero norm counts as divergence. Then $`V_1=V_2`$. In particular a potential satisfying (2) on these planes is uniquely determined **among all real Schwartz potentials**. Such unique potentials contain a dense $G_\delta$ in the real Schwartz space, even simultaneously for all bands. The result includes arbitrary additions supported in the measured Fourier ball to a potential with exponential spatial decay.
4. The proposal's spatial hypothesis can be weakened. For each of three linearly independent unit vectors $a$, one may choose $U_a$ separately from $`V_1,V_2,q`$ and require

```math
     \sum_{j\ge1}\big\||a\cdot x|^{2j} U_a\big\|_2^{-1/(2j)}=\infty .
```

   This implies uniqueness, in particular if just **one** potential satisfies the source's radial moment divergence.
5. For each odd $m\ge3$ there is an explicit family of potentials with a Fourier gap for which distinct phases give identical first $m-1$ Born terms on the band. The $m$-th terms differ on the band, and the **exact** data distinguish the phases at every nonzero strength. In particular there is no local pairwise Hölder estimate at zero even on the compact Schwartz set constructed below.
6. **A Fourier sign result without moment or size assumptions.** If $\widehat V_1\le0$ is real and the Fourier moduli are equal, the data force $`V_1=V_2`$. In particular $V$ and $-V$ are distinguishable for every nonzero real Schwartz $V$ with Fourier transform of one sign, including arbitrarily disconnected spectra outside the measured ball. The same conclusions hold after a common spatial translation.
7. For arbitrary potentials in the problem the data determine whether the bottom of the spectrum is negative. When it is, the data determine its value $-a^2$ and the full function $e\mapsto\lim_{\rho\to\infty}\rho e^{a\rho}\varphi(\rho e)$ of the positive, $L^2$-normalized ground state.

The source [Qiu, Xu and Zhao, §5](https://arxiv.org/pdf/2610.14978#page=12) combines [Novikov and Henkin, Corollary 2.5a](https://doi.org/10.1070/RM1987v042n03ABEH001419) with quasi-analyticity, assuming divergence for the spatial moments of the **difference** $q$. We retain that conclusion and give separate criteria that exclude competitors with no a priori moment-growth bound. The argument uses the complex longitudinal parameter of Novikov and Henkin (§2.4, in particular the discussion around Theorem 2.5) and the high-frequency half-ray idea of [Qiu, Xu and Zhao, Lemma 2.1 and Proposition 3.1](https://arxiv.org/abs/2610.14978). Below we give the continuation, the passage back to physical amplitudes, and the limits explicitly. No assertion of unrestricted injectivity or noninjectivity is made.

## 1. Physical normalization and a high-frequency estimate

Use momenta $\alpha=kd,\ \beta=k\theta$ and write

```math
 T_V(\beta,\alpha)=-4\pi A_V(k,\theta,d).
```

The outgoing kernel is $G_k(x)=e^{ik|x|}/(4\pi|x|)$, and $G_k$ also denotes convolution. Thus

```math
 u=e^{i\alpha\cdot x}-G_k(Vu),\qquad
 T_V(\beta,\alpha)=\int e^{-i\beta\cdot x}V(x)u(x)\,dx.                 \tag{3}
```

Indeed $Vu$ is rapidly decreasing in value by the given asymptotic and local regularity. Convolution with $G_k$ gives the outgoing free solution with that source, by $`(-\Delta-k^2)G_k=\delta_0`$. Expanding for $|y|\le |x|/2$ gives leading coefficient $\widehat{Vu}(k\theta)/(4\pi)$ and error $O(|x|^{-2})$, bounded using the first two absolute moments. The complementary integral is rapidly small by decay and local integrability of $|x-y|^{-1}$ and its first derivatives. The same estimates give the uniform Sommerfeld condition. Any entire free outgoing remainder of size $O(1/|x|)$ vanishes by Green's formula on expanding spheres, where the two $ik$ terms cancel and the remaining boundary integral tends to zero. This gives (3) with the sign of [equation (1.6) of the source](https://arxiv.org/pdf/2610.14978#page=3).

Set $w(x)=\langle x\rangle^{-4},\ v=V/w^2$, and work on $L^2(\mathbb R^3)$ with inner product linear in its second slot. Write $f_\alpha=w e^{i\alpha\cdot x}$ for real momenta and $`B_k=wG_kw`$. Whenever the inverse exists,

```math
 T_V(\beta,\alpha)=\langle f_\beta,v(I+B_kv)^{-1}f_\alpha\rangle .     \tag{4}
```

The operator $B_k$ is Hilbert–Schmidt since the square singularity $|x-y|^{-2}$ is locally integrable and $w\in L^2\cap L^\infty$.

For real $`k>0`$ one has $`\|B_k\|\le C/k`$. To see this, the kernel of $\sin(t|D|)/|D|$ for $`t>0`$ is $\delta(t-|x-y|)/(4\pi |x-y|)$, as follows by Fourier transformation of sphere measure. Its $t$-derivative $\cos(t|D|)$ has the same support and $L^2$ norm at most one as an operator. In $w\cos(t|D|)w$ the two factors restricted to $`|x|<t/4`$ give zero together. Splitting off the two remaining exterior contributions gives norm at most $2\langle t/4\rangle^{-4}$. For $`{\rm Im}\,z>0`$, integrate the weighted sine kernel against $e^{izt}$ over positive times and integrate by parts to obtain

```math
 B_z=-\frac{1}{iz}\int_0^\infty e^{izt}w\cos(t|D|)w\,dt .
```

The boundary term vanishes since $`\|\sin(t|D|)/|D|\|\le t`$. Dominated convergence on the right and Hilbert–Schmidt continuity on the left give the bound. In particular (4) is uniformly bounded for all sufficiently large $k$, independently of either direction.

## 2. A continuation that only uses measured momenta

Fix $e$, write $x=y+te$ and fix $`0\le r<K`$. For $a,b\in P$ of length $r$, the momenta $a+se,b+se$ for real $`s>0`$ have wavenumber $k=(s^2+r^2)^{1/2}$. We continue a modified kernel in $s$. The modification is essential because removing $e^{ist}$ from the usual outgoing kernel at complex $s$ could create exponential growth.

For $`{\rm Re}\,s,{\rm Im}\,s>0`$ put

```math
 h=h_s(\eta)=\sqrt{s^2+r^2-|\eta|^2},\quad \eta\in P,
```

with positive real and imaginary parts. For $`s>0`$ take limits from above. Define a convolution $L_{s,r}$ by its transverse Fourier transform, with $t$ denoting the longitudinal displacement,

```math
 \widetilde L_{s,r}(\eta,t)=
 \frac{i}{2h}
 \begin{cases}
 {\bf1}_{|\eta|>r} e^{i(h-s)t},&t>0,\\
 e^{-i(h+s)t}-{\bf1}_{|\eta|<r}e^{i(h-s)t},&t<0.
 \end{cases}                                                          \tag{5}
```

Values on integration null sets are immaterial. The imaginary part of $h$ increases with $|\eta|^2$ and equals $`{\rm Im}\,s`$ at $|\eta|=r$, by differentiation of the square root. Every exponential used in (5) has modulus at most one.

Here are details ensuring that $B(s)=wL_{s,r}w$ is compact, holomorphic in the quadrant and continuous up to every real $`s>0`$ in operator norm.

* Cut the transverse frequencies at $|\eta|\le M$. On any bounded parameter neighborhood of a positive real point the integral of $|h|^{-1}$ on this disk is uniformly bounded. In polar coordinates the singular factor in $u=|\eta|^2$ is bounded by $|u-{\rm Re}(s^2+r^2)|^{-1/2}$, with integral $O(\sqrt\delta)$ on intervals of length $\delta$. Splitting near the limiting singular circle gives pointwise convergence of the inverse transform for $t\ne0$. Its uniform boundedness gives Hilbert–Schmidt continuity after weighting. On compact subsets of the open quadrant the cutoff kernel is holomorphic by integration, also after weighting, by the same bounds or Morera's theorem.
* The norm of the weighted operator for any portion of frequencies on which the multiplier in (5) is bounded by $H$, uniformly in $t$, is at most $`H\|\langle t\rangle^{-4}\|_2^2`$. Apply transverse Plancherel between each pair of slices, use $w(y,t)\le\langle t\rangle^{-4}$, then Cauchy–Schwarz in the two longitudinal variables. For $`|\eta|>M`$ this gives $O(1/M)$ locally uniformly in $s$, proving the assertions by norm limits. For $s=1+i\tau$, $\tau$ sufficiently large, $|h|\ge(\tau^2-1-r^2)^{1/2}$ throughout the plane. Hence $`\|B(1+i\tau)\|=O(1/\tau)`$.

For positive real $s$, the outgoing kernel in transverse Fourier variables is $i e^{ih|t|}/(2h)$ by the one-dimensional Green function for $-\partial_t^2-h^2$ with outgoing or decaying conditions. This also follows by taking the upper limit in $k$, justified by the same cutoff bounds. Let $M_s$ multiply by $e^{ist}$. Equation (5) now reads

```math
 B(s)=M_s^{-1} B_k M_s
       -\int_{|\eta|<r} |g_\eta\rangle\langle g_\eta|\,d\mu_s(\eta),
 \quad
 g_\eta=w e^{i\eta\cdot y+i(h_s(\eta)-s)t},\quad
 d\mu_s=\frac{i\,d\eta}{2(2\pi)^2 h_s(\eta)} .                         \tag{6}
```

Here $|g\rangle\langle g|$ sends $f$ to $g\langle g,f\rangle$. The momenta $`\lambda_\eta=\eta+h_s(\eta)e`$ parametrize the open spherical cap above height $s$. Use the same notation on the rim, where $g_a=w e^{ia\cdot y}$ is independent of $s$.

Define

```math
 H_V(s;b,a)=\langle g_b,v(I+B(s)v)^{-1}g_a\rangle                    \tag{7}
```

with the rim vectors fixed also for complex $s$. It is meromorphic in the quadrant. Moreover the inverse in (7) exists on an open dense subset of the positive real line. The same boundary assertion holds for $I+B_k v$ in $`k>0`$, since $B_z$ is compact holomorphic for $`{\rm Im}\,z>0`$, continuous up to the boundary and small at large imaginary $z$.

For clarity, these Fredholm assertions follow locally by approximating the compact perturbation at a point by a fixed finite-rank operator $F$, so the operator is $I+E(z)+F$ with $`\|E(z)\|<1`$ throughout a neighborhood. Invertibility reduces to that of $I+F(I+E(z))^{-1}$ on the range of $F$, by factoring on the right. Its determinant is holomorphic in the interior and continuous to any boundary segment in the neighborhood. Starting at an invertible point and proceeding through overlapping neighborhoods in the connected interior gives a meromorphic inverse by the finite matrix adjugate formula, since zeros of each nontrivial determinant are isolated. No boundary interval can be singular throughout, as reflection of a determinant with zero boundary values would force it to vanish inside. Invertibility is open. This proof requires no hypothesis on pole multiplicities or exceptional points in the band.

For real $s$ where both inverses exist, write $`T(\zeta,\eta)=T_V(\lambda_\zeta,\lambda_\eta)`$ temporarily for cap and rim arguments. Equation (6) gives

```math
 H(\zeta,a)=T(\zeta,a)+\int_{|\eta|<r}T(\zeta,\eta)H(\eta,a)\,d\mu_s(\eta), \tag{8}
```

where $H(\zeta,a)$ uses $g_\zeta$ in (7). This equation is unique for continuous cap functions including the boundary. Indeed, for a homogeneous solution $h_0$, set

```math
 u_0=(I+M_s^{-1}B_k M_s v)^{-1}\int g_\eta h_0(\eta)\,d\mu_s(\eta).
```

Then $`\langle g_\zeta,v u_0\rangle=h_0(\zeta)`$ and (6) gives $(I+B(s)v)u_0=0$. Thus $`u_0=h_0=0`$.

Since $`r<K`$, the set of $`s>0`$ with $`k_-<\sqrt{s^2+r^2}<K`$ contains an interval. It has a subinterval where all four inverses exist, by the open dense assertions and strict monotonicity of $k(s)$. On this subinterval the measured $T$'s coincide and (8) forces equality of (7). The difference is holomorphic just above this interval with continuous zero boundary values. Schwarz reflection and the meromorphic identity theorem give equality throughout the quadrant and at every regular real boundary point. This continues the modified rim values only.

## 3. Returning to the physical far field

Fix a large real $`k>K`$. Uniformly over $`0\le r<K`$ and $s=\sqrt{k^2-r^2}$, the cap measure satisfies

```math
 \|\mu_s\|_{\rm TV}=\frac{k-s}{4\pi}
 =\frac{r^2}{4\pi(k+s)}\le \frac{K^2}{4\pi k}.                         \tag{9}
```

This is direct integration in polar coordinates. By (6), $`\|g_\eta\|=\|w\|_2`$, and Section 1, all inverses above exist at such parameters once $k$ is sufficiently large. Choose a common bound $`M>0`$ for both physical kernels at these wavenumbers and let $z_k=MK^2/(4\pi k)$.

Write $D_k$ for the supremum of $`|T_1-T_2|`$ over pairs on the $k$-sphere with chord length $`<2K`$. Each such pair lies on a rim of radius $r$ equal to half its chord length, with axis along its midpoint. Every chord within this closed cap has length at most $2r$, since the polar angle is at most $`\arcsin(r/k)<\pi/2`$. Consequently all factors in (8) have arguments in the set defining $D_k$.

For $`z_k<1`$, iterate (8) in the supremum norm. The terms with $n\ge1$ integrations contain $n+1$ factors of $T$. Their differences are bounded by $`(n+1)z_k^n D_k`$ by telescoping. The left sides on the rim are equal by Section 2, so

```math
 D_k\le \big((1-z_k)^{-2}-1\big)D_k .
```

For example $z_k\le1/4$ makes the factor at most $7/9$. Thus $D_k=0$. Continuity gives the endpoint $2K$, proving result 1. This argument does not iterate the transfer radius past $2K$.

## 4. Scattering orders and the squared line integrals

Write $T_{V,n}$ for the term of degree $n$ in (4) obtained by replacing the inverse with $(-B_kv)^{n-1}$. For large $k$, truncation after $n$ has remainder $O(k^{-n})$ uniformly in both momenta by Section 1.

We need the following strong operator limit on $L^2$ as $k\to+\infty$, where the multiplication $M_k$ uses the chosen axis $e$,

```math
 (-2ik) M_k^{-1}B_k M_k\ \longrightarrow\ wJ_e w,\qquad
 J_e f(x)=\int_0^\infty f(x-\rho e)\,d\rho.                             \tag{10}
```

Both weighted operators are uniformly bounded, the second by Cauchy–Schwarz on each line. For smooth compactly supported input $f$, take $F=wf$. In spherical coordinates around $x$ the left hand side is

```math
 \frac{-2ik\,w(x)}{4\pi}\int_0^\infty \rho\,d\rho
 \int_0^2 e^{ik\rho u} C(x,\rho,u)\,du,\qquad
 C=\int_0^{2\pi} F(x-\rho\omega(u,\phi))\,d\phi ,
```

where $`\omega=(1-u)e+\sqrt{u(2-u)}\,\omega_\perp(\phi)`$ and $\omega_\perp$ parametrizes the unit circle in $P$. Integrating by parts in $u$ gives $w(x)/(2\pi)$ times the integral in $\rho$ of

```math
 C(x,\rho,0)-e^{2ik\rho}C(x,\rho,2)+
       \int_0^2 e^{ik\rho u}\partial_u C(x,\rho,u)\,du.
```

The derivative is bounded by $`2\pi\rho\|\nabla F\|_\infty/\sqrt{u(2-u)}`$. If the support radius is $L$, only $\rho\ge0$ with $|\rho-|x||\le L$ contribute. The oscillatory terms vanish for fixed $x$ by the Riemann–Lebesgue lemma, first in $\rho$ for the endpoint and in $u$ for the derivative, with dominated convergence. The whole expression is bounded by $C_F w(x)(1+|x|)\in L^2$. The first endpoint is $2\pi F(x-\rho e)$, proving (10) by density.

For fixed $a,b\in P$ of the same length $r$, put $\alpha=a+se,\ \beta=b+se,\ s=\sqrt{k^2-r^2}$ and $p=b-a$. Then

```math
 \lim_{k\to\infty}(2ik)^{n-1}T_{V,n}(\beta,\alpha)
       =\frac1{n!}\widehat{(X_e V)^n}(p).                              \tag{11}
```

Indeed after conjugation by $M_k$ the end vectors converge in $L^2$ to $w e^{ia\cdot y}$ and $w e^{ib\cdot y}$ because $s-k\to0$. Uniform boundedness in (10) allows finite products to converge strongly. Each adjacent pair of weights combines with $v$ to give $V$. The $n$ longitudinal variables are ordered by the $n-1$ half-ray integrals, so permutation symmetry gives $1/n!$ by absolute integrability.

For $`|p|<2K`$ take $a=-p/2,\ b=p/2$. Result 1, the first-order remainder bound and (11) first give $`\widehat V_1(p)=\widehat V_2(p)`$. These first terms are then exactly equal for **every** such pair of momenta. Subtract them, multiply by $2ik$ and take the limit again. This proves (1) for $j=2$, with endpoints by continuity. More generally, if the lower terms through degree $n-1$ already coincide at these momenta for all large $k$, equal band data force equality of the right side of (11) at order $n$. No separation of arbitrary higher orders is presumed.

### Energy on individual rays

Let $`f_i=\widehat V_i`$ and

```math
 F(\omega)=\int_R^\infty (|f_1(r\omega)|^2-|f_2(r\omega)|^2)r\,dr,
 \qquad \omega\in S^2 .
```

This is continuous and even by reality. By (1) at zero for $j=2$, plane Plancherel and the first identity of (1), its integral over every great circle is zero. Here is a direct injectivity argument. Multiply the circle integrals by $(e\cdot a)^{2l}$ for unit $a$ and integrate over the normals $e$. Rotation invariance interchanges the two orthogonal unit vectors in this double integral, since the uniform measure on orthogonal pairs is symmetric. The inner average at $\omega$ is $c_l(1-(\omega\cdot a)^2)^l$ with $`c_l>0`$ the circle average of $\cos^{2l}$. Induction gives zero integral of $F(\omega)(\omega\cdot a)^{2l}$ for every $a,l$. Polarization, evenness and polynomial density on the sphere imply $F=0$. For example, the data exclude any high-frequency component along a ray on which the other potential has none.

## 5. One-potential uniqueness and generic uniqueness

On a plane $P$ write $`f_i=\widehat V_i|_P`$, $`Q=f_1-f_2`$, $`g_i=X_e V_i`$ and $`E=P\cap\{|\xi|>R\}`$. Differentiating (1) at zero gives

```math
 \int_P y^\nu g_1(y)^2\,dy=\int_P y^\nu g_2(y)^2\,dy
```

for every multi-index. These are real line integrals, hence the squares are nonnegative. For any constant-coefficient differential operator $D$ on the plane, Plancherel applied to its polynomial multiplier gives $`\|D f_1\|_2=\|D f_2\|_2`$. Since $Q=0$ on the disk, the interior contributions agree separately. Thus

```math
 \|D f_1\|_{L^2(E)}=\|D f_2\|_{L^2(E)},\qquad
 \|D Q\|_{L^2(P)}\le 2\min_{i=1,2}\|D f_i\|_{L^2(E)}.                   \tag{12}
```

More generally, for any constants $`c_1,c_2`$ with $`|c_1|\ne |c_2|`$, the right side of the bound can be replaced by

```math
 \frac{2\|D(c_1 f_1+c_2 f_2)\|_{L^2(E)}}{\big||c_1|-|c_2|\big|}
```

by the reverse triangle inequality.

Taking $D=\Delta_P^j$ in (12) gives (2) as a sufficient condition by the following quasi-analyticity fact in dimension two. A zero norm for $Q$ or a Laplacian iterate gives $Q=0$ by Plancherel. Otherwise $Q$ vanishes on an open disk and
$`\sum_{j\ge1}\|\Delta_P^j Q\|_2^{-1/(2j)}=\infty`$, so $Q=0$ on the plane. The dense union of planes finishes the proof.

**Quasi-analyticity detail.** This fact is the $p=2$ case of [Bhowmik, Pusti and Ray, Theorem 1.3](https://arxiv.org/pdf/2103.07667#page=3). We include a proof for functions vanishing on a ball, which works in any dimension. Let $Q$ be Schwartz and $`M_n=\||\xi|^n\widehat Q(\xi)\|_2/\|\widehat Q\|_2`$ if $Q\ne0$. The positive sequence is log convex by Cauchy–Schwarz, $M_0=1$, and $`m_n=M_n/M_{n-1}`$ is nondecreasing. The hypothesis implies $\sum M_n^{-1/n}=\infty$ from its even terms. Consequently $\sum 1/m_n=\infty$. Indeed, AM–GM for $j/m_j$, $1\le j\le n$, and $n!^{1/n}\ge n/\exp(1)$ give

```math
 M_n^{-1/n}\le \frac{\exp(1)}{n^2}\sum_{j\le n}j/m_j,
```

and summing this inequality proves the implication since $j\sum_{n\ge j}n^{-2}\le 2$.

For a smooth test function $\psi$ supported inside the ball and a direction $\omega$, consider $`h(t)=\langle\psi,Q(\cdot+t\omega)\rangle/(\|\psi\|_2\|Q\|_2)`$ with $\psi\ne0$. All derivatives vanish at zero and $|h^{(n)}|\le M_n$ by Plancherel. Define the continuous function $`B(t)=\sup_{j\ge0}|h^{(j)}(t)|/(\exp(j) M_j)`$, continuous because the tail is uniformly small. For $n\ge1$, Taylor's formula up to derivative $n$ gives

```math
 B(t+u)\le \max(B(t),e^{-n})\exp(\exp(1)m_n|u|).
```

For $`j<n`$ this uses $`M_{j+l}/M_j\le m_n^l`$ up to the remainder, where $|h^{(n)}|\le M_n$. For $j\ge n$ use $e^{-j}$. If $B$ rose from zero to a positive value in finite distance, the successive first crossings of levels $e^{-n}$ and $e^{-(n-1)}$ for all large $n$ would each require at least $1/(\exp(1)m_n)$ of distance. The divergent sum forbids this. Thus every such translated pairing is zero in all directions, which forces $Q=0$. In dimension three the same proof applied directly to $\widehat q$ recovers the source's difference criterion.

### Independent spatial directions

Here is a proof of result 4, with a little extra flexibility. For each direction $a$ in a basis one may take

```math
 U_a=c_1V_1+c_2V_2-B,
```

where the real coefficients satisfy $`c_1\ne c_2`$ and the Schwartz function $B$ has Fourier support in $|\xi|\le R$. Both the coefficients and $B$ may depend on $a$. For each plane containing $a$, take $D=\partial_a^n$ in (12). If $`c_1=-c_2`$, the combination is a nonzero multiple of $q$ outside the Fourier ball. Otherwise the reverse triangle bound above applies. In both cases

```math
 \|\partial_a^n Q\|_{L^2(P)}\le C\|\partial_a^n(\widehat U_a|_P)\|_{L^2(P)}
 \le C'\big\||a\cdot x|^{2n} U_a\big\|_2^{1/2}
           \big\|\langle x\rangle^2 U_a\big\|_2^{1/2}.
```

Indeed, plane Plancherel gives the middle norm as $`2\pi\|(a\cdot y)^n X_e U_a\|_2`$. Cauchy–Schwarz along $e$ with $\langle t\rangle^{-1}$ bounds it by a constant times $`\|(a\cdot x)^n\langle x\rangle U_a\|_2`$, then apply Cauchy–Schwarz again. All constants are independent of $n$.

Thus $`\sum_{n\ge1}\|\partial_a^n Q\|_2^{-1/n}=\infty`$ by the hypothesis of result 4. If $Q\ne0$, the normalized directional derivative norms are positive and log convex by the same Plancherel argument with $|a\cdot \xi|$ in place of $|\xi|$. The translated test-function proof above now shows that on each such plane, every open zero set of $Q$ remains a zero set under every translation along $a$. In three dimensions, each point of an open zero set belongs to a plane through the origin containing both that point and $a$. Intersect with that plane and apply this conclusion. The union of the translates of the open set is again open. Starting from the Fourier ball and repeating for the three basis directions covers all of $\mathbb R^3$.

### Scope of (2)

* If $V_1=W+B$ with $W,B$ real Schwartz, $|W(x)|\le C e^{-c|x|}$ and $\widehat B$ supported in the closed ball of radius $R$, only $W$ enters (2). Indeed $|X_e W(y)|\le C' e^{-c'|y|}$ by $|y+te|\ge(|y|+|t|)/\sqrt2$. Bounding $|y|^{2j}e^{-c'|y|/2}$ by $(2j)!(2/c')^{2j}$ and using Plancherel gives divergence. The second potential is completely unrestricted within the problem. This includes nonzero smooth real even bumps $\widehat B$ inside the ball. Such $B$ alone cannot satisfy the spatial moment divergence, by quasi-analyticity on an open ball outside its spectrum.
* To compare directly with the gap test, take a reference $V_1$ as above and $`V_2=V_1+H`$ where $\widehat H$ is any nonzero real even smooth bump in $`3K<|\xi|<4K`$. They pass the linear Fourier-ball test, and the source's difference divergence fails for $H$. Result 3 separates them. In contrast, taking $`V_1=-V_2`$ with a gap makes both identities in (1) automatic. Section 6 addresses a class of those pairs.
* For a band-independent generic statement choose countably many planes $P_l$ with dense union, for instance with normals dense in a great circle. For each $l$, require divergence as in (2) for the **whole** plane norm. The set is a $G_\delta$, since each norm is continuous in the Schwartz topology and divergence is the intersection over integers $`N>0`$ of the open sets where some finite partial sum exceeds $N$, with $0^{-1/(2j)}=+\infty$. These sets all contain the real smooth compactly supported functions by the exponential estimate. Those functions are dense by smooth cutoff. The countable intersection therefore contains that dense subset and consists of potentials uniquely determined among all real Schwartz potentials for every band.

## 6. Exact visibility at arbitrarily high odd orders

This section treats a family where even the squared line data cannot distinguish phases. It also gives a sharp obstruction to using any fixed finite number of Born terms.

Fix an odd $m\ge3$, a unit vector $u$, and set

```math
 C=7K/2,\qquad b=\frac{3K}{2(m-1)},\qquad
 \widehat V_z(\xi)=z\,\phi(\xi-Cu)+\overline z\,\phi(\xi+Cu),              \tag{13}
```

where $\phi$ is a real radial smooth bump strictly positive in $`|\xi|<b`$ and zero elsewhere, for example $\exp(-1/(1-|\xi|^2/b^2))$ inside. Here $z$ is a complex scalar. These are real Schwartz potentials. Both balls are outside $|\xi|\le2K$, and for $m\ge5$ are entirely in the proposal's annulus $`3K<|\xi|<4K`$.

**Support accounting.** For any $`k>0`$, the term $`T_{V_z,n}(\beta,\alpha)`$ is a sum over strings of $n$ choices of signs. A string with $l$ plus signs has scalar factor $z^l\bar z^{n-l}$ and can contribute only when

```math
    |(\beta-\alpha)-(2l-n)Cu|\le nb .                                   \tag{14}
```

To justify this also on the continuous spectrum, begin with a plane wave of Fourier support $`\{\alpha\}`$. Multiplication by each selected potential component convolves with its smooth compact Fourier profile, adding the corresponding closed ball. The intervening outgoing resolvent is a Fourier multiplier, the distributional limit of $(|\xi|^2-(k+i\epsilon)^2)^{-1}$. At each such step it multiplies a smooth compactly supported function and cannot enlarge support. Convolution with the next bump restores smoothness and compact support. These operations coincide with the kernel iterates in (4) by the outgoing kernel limit on Schwartz sources. Evaluation after the last multiplication at $\beta$ proves (14).

For $`n<m`$ odd, $nb\le(m-2)b=C-2K-b$, excluding all strings on $|\beta-\alpha|\le2K$. For $`n<m`$ even, the nonzero imbalances have magnitude at least two and $`(m-1)b=3K/2<2C-2K`$. Thus only balanced strings survive and their factors depend solely on $|z|$. For equal moduli the first $m-1$ terms coincide at **all** transfers up to $2K$, at every physical wavenumber.

Take $e\perp u$, $p=(2K-b/2)u$, and the symmetric rim $a=-p/2,\ a'=p/2$ in $P=e^\perp$. At order $m$,

```math
 |p-Cu|=3K/2+b/2<mb=3K/2+b<C.
```

Only imbalance $+1$ is possible. Since $`\widehat{X_eV_z}=\widehat V_z|_P`$, the plane convolution rule gives

```math
 \widehat{(X_eV_z)^m}(p)=
 \binom{m}{(m+1)/2}\,
 \frac{(\phi|_P)^{*m}(p-Cu)}{(2\pi)^{2(m-1)}}\,z|z|^{m-1}.             \tag{15}
```

The convolution is positive, as all $m$ arguments can lie in a small neighborhood of $(p-Cu)/m$ inside the positive disk. The other factor $z|z|^{m-1}$ is injective as a function of $z$. If exact band data agree for $`V_z,V_{z'}`$, equation (1) at zero for the square on this plane gives equal moduli by Plancherel and disjointness of the two bumps. Subtracting all the identical lower terms, result 1 and (11) now force equality in (15). Thus $z=z'$. In particular there is no smallness restriction here.

In fact if a real Schwartz competitor $W$ has the same Fourier modulus as $V_z$, the same band data force $W=V_z$. For $z\ne0$ write $\widehat W=|\widehat V_z|\chi$ on each open ball, with smooth $|\chi|=1$. On each plane the squared gradient of $\widehat W|_P$ exceeds that of $`\widehat V_z|_P`$ by $`|\widehat V_z|^2|\nabla_P\chi|^2`$ there, since $`{\rm Re}(\bar\chi\,\partial\chi)=0`$. Outside the balls both gradients vanish almost everywhere. Equation (12) for the two first derivatives makes the excess integral zero. On each plane through an interior point the projected gradient of $\chi$ vanishes at that point. The planes through that point and the origin together span all directions. Thus $\chi$ is constant on each ball, and reality makes the constants conjugate. This reduces to (13). The zero case follows directly from the modulus.

### The first differing order on the measured band

For $z\ne z'$ of equal modulus we show that the degree $m$ terms themselves differ somewhere **in the band**. The limit (11) alone initially gives this only at large $k$. For the rim just used, replace $v$ in (7) by $t v$ and take the coefficient of $t^m$ at zero, namely

```math
       \langle g_{a'},v(-B(s)v)^{m-1}g_a\rangle .
```

This is holomorphic in the quadrant and continuous down to $`s>0`$. In (8) the same coefficient on the right is the physical degree $m$ term plus products of physical terms of strictly lower positive degrees integrated over the cap. This follows by convergent Neumann expansion near $t=0$ at each fixed real $s$, regardless of invertibility at $t=1$. All the lower terms coincide on the cap by (14). Hence equality of the degree $m$ physical terms throughout the band would give equality of the two displayed coefficients on an interval, then everywhere by reflection. Using (8) at large $s$ would contradict (11) and (15). This proves the claim.

For the sup norm over the measured band and both spheres, it follows that

```math
 \|A_{tV_z}-A_{tV_{z'}}\|_\infty=c_m |t|^m+O(|t|^{m+1}),\qquad c_m>0,  \tag{16}
```

because the small- $t$ Neumann series in (4) converges uniformly there by the uniform Hilbert–Schmidt bound. The $L^2$ distance of the potentials is $`|t|\|V_z-V_{z'}\|_2`$. This excludes any estimate $`\|V-W\|_2\le C_0\|A_V-A_W\|_\infty^\gamma`$, $`\gamma>0`$, valid for all pairs in a neighborhood of zero in Schwartz space, by taking $`m\gamma>1`$.

One can even use a single compact subset consisting solely of unique potentials. For successive odd $m\ge5$ use $z=1,z'=-1$ in (13) with profiles denoted by $`U_m=V_1`$ and $-U_m$ in that family. Choose $`t_m>0`$ so small that $`t_m U_m`$ has its first $m$ seminorms in a defining enumeration of Schwartz seminorms below $1/m$, and that

```math
 0<\delta_m=\|A_{t_mU_m}-A_{-t_mU_m}\|_\infty<1/4,\qquad
 2t_m\|U_m\|_2>4m(2\delta_m)^{2/m}.
```

This is possible by (16), since the right hand side is $`O_m(t_m^2)`$. Replace $`t_mU_m`$ by a real smooth spatial cutoff $W_m$ so close in Schwartz space that those seminorms are below $2/m$, $`2\|W_m\|_2>2m(2\delta_m)^{2/m}`$ and the new data distance for $\pm W_m$ lies between $\delta_m/2$ and $2\delta_m$. Continuity here follows from (4) in the uniform Neumann regime, imposed also when choosing $t_m$. Then $`\{0\}\cup\{\pm W_m\}`$ is compact, all its elements satisfy (2), and for each fixed $`\gamma>0`$ the Hölder ratio exceeds $2m$ whenever $`2/m<\gamma`$. No common radius of spatial support is claimed.

## 7. Fourier phase comparison at arbitrary strength

We prove result 6. This also treats the sign pair for a class of spectral gaps not covered by (2). The forward amplitude is useful here, as in the zero-potential result of [Grinevich and Novikov](https://arxiv.org/abs/solv-int/9410003). We compare two possibly nonzero potentials. All operator reductions used in this comparison are detailed below.

Write $`V_1=-U,\ V_2=-W`$, where $F=\widehat U\ge0,\ |\widehat W|=F$. In fact it is enough that along each ray outside the measured ball one Fourier modulus be pointwise at most the other, with the choice allowed to vary by ray. The ray identity in Section 4 and continuity then imply equality of moduli everywhere. Common translations preserve equality of data by (3), introducing the same factor $e^{-i(\beta-\alpha)\cdot x_0}$. Assume $U\ne0$.

On $`\Omega=\{F>0\}`$, put $c=\widehat W/F$. As in Section 6, (12) for first derivatives forces $c$ to be constant on each connected component of $\Omega$. Indeed on every plane the difference of the squared gradient norms of the two profiles is $F^2|\nabla_P c|^2$ on $\Omega$, and is nonnegative elsewhere since $\nabla_P F=0$ at a zero of the smooth nonnegative $F$. The integral of that difference vanishes. We show that every constant is one.

### 7.1. Comparison in Fourier space

Use $D$ here for either $U$ or $W$, and write $v_D=D/w^2$. For $\kappa\ge0$ let $m_\kappa(\xi)=(|\xi|^2+\kappa^2)^{-1/2}$, let $\mathcal F$ be the unitary Fourier transform and set

```math
 A_\kappa=w\mathcal F^{-1}m_\kappa,\quad
 L_D(\kappa)=A_\kappa^*v_D A_\kappa,\qquad A_\kappa A_\kappa^*=B_{i\kappa}.
```

In the first formula $m_\kappa$ acts by multiplication. On bounded frequency balls $A_\kappa$ is Hilbert–Schmidt because $w\in L^2$ and $|\xi|^{-1}$ is locally square integrable in three dimensions. The complement outside radius $N$ has norm at most $1/N$. Thus $A_\kappa$ is compact and norm continuous even at zero by dominated convergence. The last identity is the free resolvent formula for $`\kappa>0`$, extended by continuity.

The compact self-adjoint $L_D$ has kernel

```math
 (2\pi)^{-3}m_\kappa(\xi)\widehat D(\xi-\eta)m_\kappa(\eta).
```

This follows first on test functions away from zero, then by approximation. All comparison integrals are absolutely bounded by the corresponding nonnegative kernel form of $L_U$ on absolute values, using truncation and monotone convergence. In particular

```math
 |\langle f,L_D f\rangle|\le\langle |f|,L_U|f|\rangle\le
 \lambda(\kappa)\|f\|_2^2,\qquad \lambda(\kappa)=\|L_U(\kappa)\|>0.        \tag{17}
```

By compact self-adjoint spectral theory and the first inequality, $\lambda$ is a positive eigenvalue with a nonnegative eigenfunction. Any nonzero nonnegative eigenfunction at $\lambda$ is positive almost everywhere. In fact $\Omega$ is open and symmetric, so it contains balls about some $a_0$ and $-a_0$ of the same positive radius. The twice iterated nonnegative kernel is strictly positive for almost every pair of frequencies whose difference lies in a fixed ball around zero, by integrating over the overlap of the translated balls. Iterating covers differences of any bounded size, proving the assertion. The same reasoning gives strict positivity for $`\sum_{j\ge0}L_U^j b`$ if $`\lambda<1`$ and $b\ge0$ is nonzero in $L^2$.

The eigenvalue $\lambda$ is simple. Indeed if $f$ is an eigenvector there, $|f|$ attains the maximum in (17) and is positive almost everywhere. Equality in the real part of the first comparison for $D=U$ makes its phase invariant under translation by almost every $h\in\Omega$. Such a phase is constant almost everywhere. More generally, if $`|f|>0`$ almost everywhere and

```math
 \langle f,L_W f\rangle=\langle |f|,L_U|f|\rangle,                       \tag{18}
```

then for $\sigma=f/|f|$ we have

```math
 \sigma(\eta+h)=c(h)\sigma(\eta)
 \quad\text{for a.e. }(\eta,h)\in\mathbb R^3\times\Omega .
```

This follows by integrating the nonnegative difference of the two real integrands. Translations are continuous in local $L^2$ for bounded measurable functions, so the identity holds in local $L^2$ for every $h\in\Omega$ by continuity of $c$. Taking differences of shifts in a ball on which $c$ is constant yields invariance under every sufficiently small shift and hence every shift. Convolving with a smooth approximate identity shows that $\sigma$ is constant almost everywhere, whence $c=1$ on $\Omega$. For $D=U$ this constant-phase argument rules out two orthogonal top eigenvectors, proving simplicity. For $D=W$ it proves that (18) implies $W=U$.

The continuous function $\lambda(\kappa)$ tends to zero as $\kappa\to\infty$, since $`\|A_\kappa\|\le1/\kappa`$. It decreases strictly, by testing at a smaller $\kappa$ on a positive normalized maximizing eigenfunction for a larger $\kappa$ in the nonnegative kernel form.

### 7.2. What the forward data continue

For a fixed unit $e$ use the compact operator with kernel

```math
 C_D(z;x,y)=w(x)\frac{\exp(iz(|x-y|-e\cdot(x-y)))}{4\pi |x-y|}w(y)v_D(y).
```

It is holomorphic for $`{\rm Im}\,z>0`$ and continuous on the closed half-plane in Hilbert–Schmidt norm by the nonnegative delay. It tends to zero at $z=i\kappa$ as $\kappa\to\infty$ by dominated convergence, since the zero-delay set has measure zero. By (4) and the finite-rank argument of Section 2,

```math
 J_D(z)=\langle w,v_D(I-C_D(z))^{-1}w\rangle
```

is meromorphic and equals $-T_{-D}(ke,ke)$ at regular real $`z=k>0`$. Equal band data give $`J_U=J_W`$ throughout the upper half-plane by reflection on a common regular interval.

At $z=i\kappa$, $C_D(i\kappa)$ has the same nonzero eigenvalues with the same algebraic multiplicities as $L_D(\kappa)$. To see this, first compare with $`B_{i\kappa}v_D`$. Compress both kernels to $|x|,|y|\le N$. The compressions are similar on that ball by multiplication by $e^{\kappa e\cdot x}$. They converge in Hilbert–Schmidt norm to the respective operators, so equality of nonzero spectra with multiplicities passes to the limit. Explicitly, surround an isolated nonzero eigenvalue of either limit by a small circle enclosing no other spectral point of either limit and avoiding zero. Resolvents on the circle converge uniformly by the Neumann series, so their contour projections converge in norm and their ranks stabilize, since projections at distance less than one are injective on each other's ranges. Here the contour projection is the integral of $(\zeta I-C)^{-1}d\zeta/(2\pi i)$ on the circle. The resolvent identity gives a commuting projection onto the enclosed generalized eigenspaces, of finite rank by compactness away from zero. This also follows by the finite-dimensional reduction in Section 2. Finally $`B_{i\kappa}v_D=A_\kappa(A_\kappa^*v_D)`$ and $`L_D=(A_\kappa^*v_D)A_\kappa`$ have equal nonzero eigenvalues with multiplicities, as the factors intertwine the generalized eigenspaces and are injective on them. No unbounded similarity on the whole space is used.

### 7.3. When $`\lambda(0)<1`$

Both forward functions are continuous at zero. With $`b_D=A_0^*v_D w=(2\pi)^{-3/2}m_0\widehat D`$, expansion or the product inverse identity gives

```math
 J_D(0)=\widehat D(0)+\langle b_D,(I-L_D(0))^{-1}b_D\rangle .
```

The first terms agree by (1). The quadratic term equals the maximum over $f\in L^2$ of

```math
 2\,{\rm Re}\langle b_D,f\rangle-\|f\|_2^2+\langle f,L_D(0)f\rangle,
```

by completing the square, with unique maximizer $`(I-L_D(0))^{-1}b_D`$. The expression for $W$ at $f$ is at most the expression for $U$ at $|f|$ because $`|b_W|=b_U`$ and (17) holds. Equality of the maxima forces equality term by term at the maximizer for $W$, and its modulus is the maximizer for $U$, strictly positive almost everywhere by Section 7.1. Thus (18) proves $W=U$.

### 7.4. When $\lambda(0)\ge1$

There is a unique $`\kappa_*\ge0`$ with $`\lambda(\kappa_*)=1`$. For every $`\kappa>\kappa_*`$ both forward inverses exist by (17) and Section 7.2. We show that $J_U(i\kappa)$ becomes unbounded as $`\kappa\downarrow\kappa_*`$. Write $`\kappa_*=a`$ in this paragraph. The simple eigenvalue one of $C_U(ia)$ has a rank-one projection $\Pi$. By norm continuity the nearby projection $\Pi_\kappa$ tends to $\Pi$, with eigenvalue $\lambda(\kappa)$ by spectral equality. Therefore

```math
 J_U(i\kappa)=
 \frac{\langle w,v_U\Pi_\kappa w\rangle}{1-\lambda(\kappa)}+O(1).
```

The complement is bounded because $`I-C_U(i\kappa)+\Pi_\kappa`$ is invertible with bounded inverse near $a$, and agrees with $I-C_U(i\kappa)$ on that complement.

If $a=0$, take a normalized positive top eigenvector $f$ of $L_U(0)$. The right and left eigenvectors of $C_U(0)$ are $A_0f$ and $`v_U A_0f`$, with pairing one. The numerator at the limit is $`|\langle b_U,f\rangle|^2>0`$.

If $`a>0`$, there is a positive ground state $\varphi$ solving $(-\Delta+a^2)\varphi=U\varphi$. Here are details including the decay needed to couple to the forward wave. The form

```math
 \int (|\nabla\psi|^2+a^2|\psi|^2-U|\psi|^2)
```

is nonnegative on $H^1$ by (17) with $f=m_a^{-1}\mathcal F\psi$. It vanishes for $\psi=\mathcal F^{-1}(m_a f)$ from a top eigenvector. Taking absolute values cannot increase the gradient norm, hence $\varphi=|\psi|$ also minimizes at zero and satisfies the equation by variation. The free resolvent improves Sobolev order by two and $U$ has bounded derivatives, giving smoothness and decay to zero by iteration and Sobolev embedding. For $`M>\|U\|_\infty`$ the identity $\varphi=G_{i\sqrt{a^2+M}}((U+M)\varphi)$ gives strict positivity.

For large $\rho=|x|$, the functions $e^{-a\rho}(1\pm1/\rho)/\rho$ are respectively a subsolution and a supersolution of $(-\Delta+a^2-U)\varphi=0$. Applying $-\Delta+a^2$ gives $\mp(e^{-a\rho}/\rho)(2/\rho^3+2a/\rho^2)$, which dominates the Schwartz tail of $U$. Multiply by positive constants to order the functions on a large sphere. The exterior maximum principle applies since $`a^2-U>0`$ there and all functions tend to zero. Consequently $\varphi$ is bounded above and below by positive multiples of $e^{-a\rho}/\rho$ at infinity. In particular,

```math
 \int e^{\pm a e\cdot y} U(y)\varphi(y)\,dy
   =\lim_{\rho\to\infty}4\pi\rho e^{a\rho}\varphi(\pm\rho e)>0.            \tag{19}
```

Indeed insert $\varphi=G_{ia}(U\varphi)$. For $|y|\le\rho/2$ use dominated convergence with $2e^{a|y|}|U\varphi|$. On the complement $e^{a|y|}|U\varphi|$ is rapidly small and the factor $\rho/|\pm\rho e-y|$ costs only polynomial growth, by splitting at distance one from the singularity. The lower barrier gives the strict sign of the limit.

Now $w e^{a e\cdot x}\varphi$ and $v_U w e^{-a e\cdot x}\varphi$ are right and left eigenvectors of $C_U(ia)$ by the kernel equation, both in $L^2$ by the upper bound. Their pairing is $`\int U\varphi^2=\|\nabla\varphi\|_2^2+a^2\|\varphi\|_2^2>0`$. The limiting numerator is the product of the two positive integrals in (19) divided by this pairing. This proves unboundedness in both cases.

Since $`J_W(i\kappa)=J_U(i\kappa)`$, continuity of $C_W(i\kappa)$ now forces $I-C_W(ia)$ to be singular. Thus $L_W(a)$ has eigenvalue one. Any corresponding eigenvector attains equality in (17), its modulus is a positive top eigenvector for $L_U(a)$, and (18) gives $W=U$. This completes the comparison, including the zero-energy threshold.

## 8. Ground-state data for unrestricted pairs

Keep the notation of Section 7.2, with $-D$ now any real Schwartz potential. No Fourier sign or modulus comparison is used here. Let

```math
 E_0=\inf_{\|\psi\|_2=1,\ \psi\in H^1}\int(|\nabla\psi|^2-D|\psi|^2).
```

For $`\kappa>0`$, using $f=m_\kappa^{-1}\mathcal F\psi$ identifies the form shifted by $\kappa^2$ with $\langle f,(I-L_D(\kappa))f\rangle$. Thus when $`E_0<0`$, put $a=\sqrt{-E_0}$. At $a$ the form is nonnegative and $L_D(a)$ must have eigenvalue one. Otherwise compact self-adjointness would bound $I-L_D(a)$ below by a positive constant times the identity, contradicting the infimum since $`\|f\|_2^2\ge a^2\|\psi\|_2^2`$. For $`\kappa>a`$ there is no eigenvalue one by strict positivity of the shifted form. If $E_0\ge0$ there is no such eigenvalue for any $`\kappa>0`$.

In the negative case every nonzero real minimizer has constant strict sign, since its modulus is a strictly positive minimizer by the spatial argument in Section 7.4. This proves simplicity, as two orthogonal real minimizers would be impossible and the equation is real. Let $\varphi$ denote the positive normalized minimizer. The barriers and (19) hold with $U=D$. Put

```math
 b(e)=\int e^{a e\cdot x}D(x)\varphi(x)\,dx>0,\qquad
 S=\int D\varphi^2,\qquad f_a=m_a^{-1}\mathcal F\varphi/\sqrt S.
```

Then $`S=\|\nabla\varphi\|_2^2+a^2`$, and $f_a$ is a unit eigenvector at one. The simple eigenvalue branch $\ell(\kappa)$ of $L_D$ is differentiable near $`a>0`$ by norm differentiation of the multipliers and contour projection, which supplies a differentiable normalized eigenvector by projecting $f_a$ and normalizing. Since $`m_\kappa'=-\kappa m_\kappa^3`$, differentiation of the eigenvalue equation gives

```math
 \ell'(a)=\langle f_a,L_D'(a) f_a\rangle
       =-2a\|m_a f_a\|_2^2=-2a/S.
```

Section 7.2 transfers this eigenvalue to $C_D(i\kappa)$. The rank-one calculation of Section 7.4 gives limiting numerator $b(e)b(-e)/S$, and hence

```math
 \lim_{\kappa\downarrow a}(\kappa-a)J_D(i\kappa)=
                    b(e)b(-e)/(2a)>0.                                  \tag{20}
```

In particular the largest positive $\kappa$ giving a pole on the positive imaginary axis is $a$, with no such poles when $E_0\ge0$. This identifies the energy from the common continuation.

To separate the two factors in (20), take any tangent vector $h\perp e$ and differentiate the **outgoing direction alone** at $\theta=e$ in $-T_{-D}(k\theta,ke)$, keeping incidence fixed. By (4) the result at regular real $k$ continues to

```math
 J_{D,h}(z)=\langle w,(-iz)(h\cdot x)v_D(I-C_D(z))^{-1}w\rangle .
```

Here $(h\cdot x)v_D$ is bounded and the expression continues a derivative evaluated at the forward direction. There is no complex off-forward plane wave. Reflection as before gives equality for both candidates. The same rank-one projection now yields

```math
 \lim_{\kappa\downarrow a}\frac{J_{D,h}(i\kappa)}{J_D(i\kappa)}
  =\frac{a\int(h\cdot x)e^{a e\cdot x}D(x)\varphi(x)\,dx}{b(e)}
  =\partial_h\log b(e).
```

Differentiation along the sphere is dominated by the upper barrier and Schwartz decay. The two positive functions $b$ therefore have the same logarithmic derivative on the connected sphere. Their constant ratio must be one by (20). Finally (19) gives the claimed directional coefficient $b(e)/(4\pi)$.

## 9. Remaining gap and verification scope

Equation (12) controls exterior derivative norms but offers no universal divergence of the series. In particular a pair $V,-V$ with $\widehat V$ supported away from the measured ball passes (1) for every plane. The argument at order $m$ works when lower orders have separately matched. In general, subleading asymptotics of lower terms mix with leading higher terms, and equality of the full amplitude has not been shown to separate those terms. Thus the proof does not decide PC-90509 for arbitrary Schwartz pairs.

The accompanying standard-library verifier checks finite algebraic ingredients with rational arithmetic, including the cap estimate, the normalization of the ordered integrals, the support and phase calculations, radial barriers and a matrix instance of the residue calculation. It rejects three deliberately incorrect alternatives. The functional analysis and all infinite-parameter implications are proved above and are outside the scope of those finite checks.
