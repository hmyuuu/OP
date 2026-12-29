# Strong coupling in the massive plane sine–Gordon model

**PC-10083 (PC-010083) · Partial Result**

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## 1. Statements and conventions

Write $A=m^2-\Delta$, $d=\beta^2/(4\pi)$, and take $\beta>0$ by evenness of the interaction. Put

$$
 C_r=\int_{r^2}^{\infty}e^{-sA}\,ds,\qquad
 w_r=\exp(\beta^2 C_r(0)/2).
$$

Here $C_r(0)$ denotes the diagonal kernel value. At $a=T^{-1/2}$ the law in the question is the centered Gaussian of covariance $C_a$, weighted by

$$
 \exp\left(-\lambda w_a\int\rho(x)\cos(\beta\phi(x))\,dx\right)
 \tag{1}
$$

and normalized. This follows from (1.4), (2.3)–(2.4), (3.15) and Remark 3.11, (3.39), of [the construction, v3](https://arxiv.org/pdf/2401.13648v3), denoted by [GM] below. The extra vacuum counterterms are independent of the field and cancel. We use its Corollary 1.2 for tightness and existence of the fixed-volume continuum laws $\nu_\rho$ in the space of the question. We use its convention of pointwise convergence $\rho\to1$. In fact local $L^1$ convergence suffices in the negative-sign argument.

**Theorem A.** For every $0<d<3/2$, $m>0$ and $\lambda<0$, the joint limit in the question is unique. It is translation invariant. For a real smooth compactly supported $f$ its characteristic functional is

$$
 \chi(f)=\sup_{0\le\rho\le1,\ \rho\in C_c^\infty}
 \nu_\rho\big(\cos\phi(f)\big).
 \tag{2}
$$

For $d<1$ this is the sine–Gordon representative of the free-space thermodynamic two-component Yukawa gas with activity $-\lambda/2$ per sign, in the precise sense of (19) below. No uniqueness assertion about arbitrary Gibbs specifications is needed.

**Theorem B.** Set $\kappa=2^{-12}$, $b_0=m^{-1}\sqrt{\kappa/1024}$. Suppose

$$
 0<\beta^2\le 2^{-28},\qquad
 \lambda\ge\frac{\kappa}{\beta^2 b_0^2 w_{b_0}}.
 \tag{3}
$$

For the positive sign there is symmetry breaking in the following senses.

* For squares $\Lambda$ with side tending to infinity and smooth cutoffs equal to one there and zero outside a unit collar, the continuum log Laplace transform per area of $\phi(\rho)$ has lower limit at least $|h|/(2\beta)$ at every real field $h$. The thermodynamic pressure difference exists and has a cusp at zero.
* There is a **common** sequence of smooth cutoffs tending to one for which, after UV removal at fixed volume, the laws tilted by $\exp(h\phi(\rho))$ have infinite-volume limits for every $|h|\le 2\pi m^2/\beta$. One sequence of finite UV cutoffs can also realize all these limits jointly with volume removal. Their two limits as $h\to0^\pm$ exist and are different. For a fixed nonnegative smooth test of integral one their means are at least $1/(4\beta)$ and at most $-1/(4\beta)$ respectively. The sequence may use translated boxes. The opposite sign convention for the field interchanges the limits.

We prove convergence of the field laws in the weighted negative Sobolev topology of the question. In Theorem B the limits need not be canonical. We do not prove field selection for every exhaustion or translation invariance of the selected states. We leave open the positive-sign zero-field cutoff uniqueness question, even in (3), and do not determine the strong positive-coupling phase diagram outside (3). In particular the two selected states are not presented as different accumulation points of the even cutoff family.

The main step for Theorem A is a uniform comparison for an **extensive** probe. It lets us use association only after removing the UV cutoff in a fixed volume. Smoothing the Gaussian by heat flow at positive cutoff need not preserve the required association after weighting. The proof of Theorem B uses a block estimate with unbounded microscopic spins. Clipping the block magnetization before the final use of association avoids a uniform bound on the size of a spin in a wrong-sign droplet.

## 2. A uniform estimate for log Laplace transforms

We supply the details, also to justify changing regulators. All constants in this section may depend on fixed $m,\beta,\lambda$ and probe bounds. They are independent of the support size. We use the plane with UV length $a$ and, separately, the infinite square lattice of mesh $a$ with **no** heat cutoff, counting measure times $a^2$, and nearest-neighbor Laplacian $\Delta_a$ with rates $a^{-2}$ to each neighbor. In lattice formulas use $A_a=m^2-\Delta_a$, $C_r^a,w_r^a$ defined by the same integrals, starting at $r^2$, with $C_0^a=A_a^{-1}$. All kernels act against the indicated spatial measure. In either case all interactions have bounded support and the Wick weight uses the free-space covariance of that regulator.

Write $M$ for the measure of a region containing the interaction and probe supports, or an upper bound on this measure. The probe $g$ will be a linear functional with bounded compactly supported density, or a bounded multiple of
$$
 H(\phi)=\int_B \cos\phi(f_x)\,dx,\qquad f_x(y)=f(y-x).
 \tag{4}
$$
Fixed finite sums are allowed. In the lattice version integrals may be Riemann sums. We use
$\|Dg\|_\infty\le B_*$ and total variation $\|D^2g\|_{\rm TV}\le B_*M$, uniformly in the field, with $Dg$ a density. For (4) these follow from $\|f\|_1$ and $\|f\|_1^2|B|$. For uniform estimates we fix bounds on $\|f\|_1$ and $\|f\|_\infty$ in (4), the number of probes and their multipliers. A linear source needs only a uniform density bound on its support, which can grow in area. The derivative support is included in the region. We allow fixed bounded Riemann integrable spatial coefficients with compact support in comparisons involving meshes, using regular boxes for indicators. Let $L_a(\rho,g)$ denote the log expectation of $e^g$ under the normalized heat law (1), and $L_a^{\rm lat}$ its lattice counterpart.

**Comparison lemma.** For $d<3/2$ the following hold.

1. For the heat regularization, $L_a(\rho,g)$ is Cauchy as $a\downarrow0$ with error $o(1)M$ uniform over the stated bounds, including $0\le \rho\le1$. The estimate between two cutoffs uses the very same $\rho,g$. On fixed bounded supports the limit is continuous under $L^1$ convergence of uniformly bounded profiles.
2. In fixed volume the lattice log expectations converge to the same answers for the probes above with the indicated Riemann approximations. This includes all real linear sources. Thus the joint laws of finitely many smeared fields converge, including under a fixed such tilt.
3. For $d<1$ either regulator can be replaced by its first-order interaction at length $r$, $a\le r\le1$, with error at most $C M r^{2-2d}$ in the log expectation. This estimate also holds for the unnormalized log integral, with the corresponding Gaussian probability as reference.

Here and below a normalized log expectation is a difference of two log integrals. No volume-uniform estimate on the total variation distance of field laws is asserted.

### 2.1 Heat kernel estimates

Use $u$ increasing from $a$ on the plane or from $0$ on the lattice. For $u\le1$ put $\ell_u=u\vee a$,
$$
 d\mu(u)=(u/\ell_u)^2\,du/u,\qquad
 K_u=2\ell_u^2 e^{-u^2 A},\qquad -d C_u=K_u\,d\mu(u).
$$
Here and in the proof of the lemma lattice superscripts are suppressed. For either kernel, with any fixed polynomial weight exponent $p\ge0$, derivatives of orders $j=0,1,2$ obey
$$
 |\nabla^j K_u(z)|\le C_p\ell_u^{-j}(1+|z|/\ell_u)^{-p}.
 \tag{5}
$$
Use mesh difference quotients on the lattice. The kernels are nonnegative by the random walk representation, or the Gaussian formula on the plane. Also,
$$
 C_u(0)=\frac{1}{2\pi}\log(1/\ell_u)+O_m(1),
 \qquad w_u\asymp\ell_u^{-d}.
 \tag{6}
$$

Here are details on uniformity. The lattice symbol is
$\omega_a(k)=4a^{-2}\sum_j\sin^2(ak_j/2)$ on $[-\pi/a,\pi/a]^2$, between $4|k|^2/\pi^2$ and $|k|^2$. Rescale the Fourier variable by $\ell_u$. If $u\ge a$, the rescaled exponential and any fixed number of its derivatives are bounded by a polynomial times a fixed Gaussian, since the first derivative of the rescaled symbol is $O(|\ell_u k|)$ and higher derivatives are bounded. The rescaled difference multipliers have at most polynomial growth with their derivatives. If $u<a$, the rescaled domain is fixed and all these bounds on it are uniform. Integration by parts has no boundary terms by periodicity at lattice points. This proves (5). For $s\ge a^2$ the diagonal massless heat kernel differs from $1/(4\pi s)$ by $O(a^2/s^2)$ by the symbol error $O(a^2|k|^4)$, the lower bound on $\omega_a$ and the Gaussian tail outside the frequency square. For $s<a^2$ it is at most $a^{-2}$. Integration gives (6). At each fixed positive scale the lattice kernels converge locally uniformly at converging points by Fourier domination. This also holds for $C_u$ by the mass bound. Estimates for $C_r$ and its differences at fixed $r>0$ follow by integration, including finite $L^1$ norms through order two, uniformly for meshes $a\le r$. For the large-time part use (5) with $\ell_u=u$ and retain $e^{-m^2u^2}$.

### 2.2 Three terms of the heat flow

Use the sign of the log density. Let $P_{v,u}$ add independent centered Gaussian noise of covariance $C_v-C_u$ in the argument of a functional. Define
$$
 \begin{split}
 U_1(u)&=-\lambda w_u\int\rho\cos(\beta\phi),\\
 U_n(u)&=\frac12\sum_{i+j=n}\int_{\rm start}^{u}
 P_{v,u}\big[DU_i(v)K_v DU_j(v)\big]\,d\mu(v),\qquad n=2,3.
 \end{split} \tag{7}
$$
Indices are positive. This is the degree-three truncation of the Gaussian flow as in [GM, §3] with signs appropriate to (1). We give bounds directly. In a Fourier monomial with charges $\sigma_i=\pm1$ and positions $x_i$, factor out $\prod\rho(x_i)$ and the phase $\exp(i\beta\sum\sigma_i\phi(x_i))$. A joining of lists $I,J$ gives the factor
$$
 -\beta^2 B_u(I,J),\quad
 B_u(I,J)=\sum_{i\in I,j\in J}\sigma_i\sigma_j K_u(x_i-x_j).
$$
Propagation from $v$ to $u$ multiplies by
$$
 D_{v,u}=\exp\left(-\frac{\beta^2}2
 \int_v^u\sum_{i,j}\sigma_i\sigma_j K_s(x_i-x_j)\,d\mu(s)\right)\le1.
 \tag{8}
$$
All bounds below sum absolute coefficients, retaining cancellations **inside** each $B$. A rooted integral fixes any one position and integrates all others. Before inserting $\rho$ the coefficients are translation invariant, so integrating relative coordinates with any chosen root has the same Jacobian. We can add a weight $(1+\operatorname{diam}/\ell_u)^p$ for any fixed $p\ge0$.

For a list $I$, put $q_u(I)=1$ except for a neutral pair, for which $q_u(I)=\min(1,|x_1-x_2|/\ell_u)$. With this factor included, the rooted absolute integrals at scale $u$ of terms of degree $n$ are bounded by
$$
 C_p\ell_u^{e_n},\qquad e_n=2(n-1)-nd,\quad n=1,2,3.
 \tag{9}
$$
For a neutral pair the truncated distance in this bound is essential. The unweighted integral can diverge.

To see the joining rule, integrate $|B_u|$ over relative translation of the two lists, keeping their internal coordinates fixed. With a polynomial weight on the distance between chosen roots divided by $\ell_u$, the result is at most
$$
 C_p\ell_u^2 q_u(I)q_u(J)
 (1+\operatorname{diam} I/\ell_u)^p(1+\operatorname{diam} J/\ell_u)^p.
 \tag{10}
$$
Indeed a short neutral pair gives a first difference, two short neutral pairs give a mixed second difference, and long pairs use the sum of translates. Bound the differences by (5) along coordinate paths of length at most a constant times the displacement. Integrate the translated decay bound and absorb the offsets into the weights. This argument works also for the weight on the full diameter, by bounding it in terms of the two internal diameters and the displacement of the kernel translate. A coincident neutral pair contributes zero in a joining.

For $n=1$ use (6). A pair born at $v$ costs $C\ell_v^{2-2d}d\mu(v)$ with all polynomial moments on scale $\ell_v$. For equal signs (8) is bounded by $(w_u/w_v)^2\le C(\ell_v/\ell_u)^{2d}$, by nonnegativity of the kernel. For opposite signs $q_u$ gives a factor $\ell_v/\ell_u$ using one more moment. The resulting powers of $\ell_v$ at the lower endpoint are $2$ and $3-2d$, both positive. Here we use
$\int_{\rm start}^u\ell_v^\gamma d\mu(v)\le C_\gamma\ell_u^\gamma$ for $\gamma>0$, including the lattice part below the mesh.

A triple born at $v$ costs $C_p\ell_v^{4-3d}d\mu(v)$ by (10) and the pair bound, including moments on scale $\ell_v$. Its total charge is odd. For diameter $D$,
$$
 D_{v,u}\le C(\ell_v/\ell_u)^d(1+D/\ell_v)^d .
 \tag{11}
$$
In fact for $s\ge\max(\ell_v,D)$ the quadratic form in (8) is at least $K_s(0)-C D/s$, by (5) and the squared total charge. The integrated error is bounded. Below this scale discard the nonnegative form. Apply (6) to the remaining diagonal integral, or use $D_{v,u}\le1$ if the interval is empty. This gives (11). The remaining birth power $4-2d$ is positive. This proves (9).

We record a uniform tail property used below. At fixed $u=r>0$, deleting contributions with **any** birth scale below $\eta$ in (7) changes the weighted coefficients in (9) by $o_\eta(1)$, uniformly for $a\le\eta<r$. For pairs this follows from the two positive powers just computed. For triples, first discard triple births below $\sqrt\eta$ at cost $O_r((\sqrt\eta)^{4-2d})$. Above $\sqrt\eta$ the inner pair bound acquires a relative factor at most $C(\eta/\ell_v)^{\min(2,3-2d)}$ by the pair integrals. This also proves the property with the polynomial moment needed in (11).

### 2.3 Logarithmic error bound

Set $U=U_1+U_2+U_3$ and $Z_u(g)=\mathbb E_{C_u} e^{U(u)+g}$. With derivative in $\mu$-time and $\Delta_K$ denoting the covariance contraction of the second derivative, (7) yields
$$
 \partial_\mu U-\tfrac12\Delta_{K_u}U
 =\tfrac12\sum_{i+j\le3}DU_i K_u DU_j .
$$
Differentiating the Gaussian log integral therefore gives the tilted expectation of
$$
 -\tfrac12\sum_{i+j\ge4}DU_i K_u DU_j
 -DU K_u Dg-\tfrac12 Dg K_u Dg-\tfrac12\Delta_{K_u}g ,
 \tag{12}
$$
where $i,j\le3$. For fixed regulators this differentiation is ordinary Gaussian integration by parts. One justification in the plane is to use finite spatial quadratures at fixed positive cutoff. The derivatives of the phase monomials insert finite sums of point masses. Kernel contractions converge by Riemann integration and Gaussian continuity, with finite coefficient integrals for fixed cutoff. Bounded phases and Gaussian exponential moments of the linear probes dominate the integrated identity on the fixed scale interval. Alternatively it follows by adding an independent infinitesimal Gaussian increment and Taylor expanding. On the lattice only finitely many coordinates enter.

A joining of total degree $n$ in (12) is bounded by $CM\ell_u^{2+e_i+e_j}=CM\ell_u^{e_n}$ by (9)–(10), rooting once in the support. The cross term with $g$ is at most $CM\sum_i\ell_u^{2+e_i}$ by the same first-difference estimate against a bounded density. Both remaining terms cost $CM\ell_u^2$. For the quadratic gradient term use $\|K_u\|_1\le 2\ell_u^2$. For the Hessian in (4), bound $\|K_u*|f|\|_\infty\le 2\ell_u^2\|f\|_\infty$ and integrate $|f(y-x)|$ over $x\in B$ and $y$ in the support region of measure $M$. This gives a bound $2M\ell_u^2\|f\|_\infty\|f\|_1$. A linear probe has zero Hessian. The smallest exponent among the omitted joinings is $6-4d>0$. Thus
$$
 \left|\log Z_{\rm start}(g)-\log Z_r(g)\right|
 \le C M r^{\min(1,\,6-4d,\,2-d)} .
 \tag{13}
$$
For $d<1$ using only $U_1$ gives the first omitted exponent $2-2d$. All the other exponents are at least $2-2d$. This proves part 3, also for $g=0$. In particular for $d<1$ and bounded interactions the unnormalized log integral at zero probe is bounded above by $CM$ by taking $r=1$.

### 2.4 Comparing at a fixed positive scale

The unweighted neutral coefficient may diverge. At scale $r$ subtract the field-independent value of its phase at zero, replacing $\exp(i\beta(\phi(x)-\phi(y)))$ by that expression minus one. This changes neither normalized answers nor tilted laws. We show that deleting the small births in §2.2 now costs $o_\eta(1)M$ in the normalized log integral, for fixed $r$.

Interpolate linearly between the two subtracted potentials at scale $r$, calling the interpolant $V$. Uniformly in that interpolation, including both regulators, and for $Y=\phi(x)-\phi(y)$, put $h_{xy}=C_r(\cdot-x)-C_r(\cdot-y)$. Then
$$
 |D_{h_{xy}}(V+g)|\le C_r' |x-y| .
 \tag{14}
$$
Indeed $\|h_{xy}\|_1+\|\nabla h_{xy}\|_1\le C_r'|x-y|$ by the integrated kernel estimates. Rooting each list and integrating its translation bounds the directional insertion by a constant times $\|h_{xy}\|_1$ for a single charge, a charged pair or a triple. For a neutral pair of displacement $z$ the insertion uses a difference of translates of $h_{xy}$ with $L^1$ norm bounded by $\min(2\|h_{xy}\|_1,C|z|\|\nabla h_{xy}\|_1)$. This recovers $q_r$ up to a fixed constant. Use (9) and the density bound for $g$. Constants here do not grow with the volume. The variance of $Y$ in the Gaussian reference is at most $C_r'|x-y|^2$ by the smooth kernel bound, or by Fourier integration. With brackets for the tilted law, Gaussian integration by parts gives
$$
 \langle Y^2\rangle=\mathbb E_{C_r}Y^2+
 \langle Y D_{h_{xy}}(V+g)\rangle .
$$
Consequently $\langle |Y|\rangle\le C_r''|x-y|$. The expected absolute value of the subtracted phase is at most $C_r'''\min(1,|x-y|/r)$. Differentiating the interpolated log integral and using the tail property proves the claimed deletion estimate, for the numerator and denominator after subtraction. All interpolants are real by charge conjugation.

For the plane the truncated expression at fixed $r,\eta$ is literally independent of $a\le\eta$, since $w_v$ uses the covariance **above** $v$. First choosing $r$ small in (13), then $\eta$ small at this $r$, proves the uniform Cauchy claim. Bounded-support $L^1$ continuity follows by using one fixed positive cutoff, where the potential difference is bounded by $|\lambda| w_a\|\rho-\rho'\|_1$. At fixed $r,\eta$ and bounded volume the lattice expressions converge to the plane expressions by Riemann integration. More explicitly, each truncated coefficient uses only scales at least $\eta$, with bounded kernels converging on compacts, and the spatial variables are in fixed bounded sets. Expand exponentials of bounded potentials and bounded probes into their absolutely convergent series. Each finite term integrates Gaussian characteristic functions with converging covariances, including any linear tilt by Gaussian completion of the square. At these fixed scales the absolute series bounds and the exponential moments of the linear tilt are uniform in mesh. The subtraction constants converge as well. This proves part 2 after the two error estimates. Convergence of all real finite-dimensional Laplace transforms here gives convergence of distributions, by tightness from the two signs of each source and uniqueness of the Laplace transform. At fixed smooth volume the limits agree with the laws of [GM] by uniform integrability from doubled linear sources. This finishes the comparison lemma.

## 3. Negative sign

### 3.1 Two orders and an extensive bound

Put $z=-\lambda>0$. At positive cutoff the expectation of any $\cos\phi(f)$ increases when the nonnegative cosine coefficient increases pointwise. Here and below “increases” allows equality. For clarity, the Gaussian replica proof is as follows. For independent replicas $X,Y$ of the reference field write $U=(X+Y)/2$, $V=(X-Y)/2$, independent with equal law. The product weight is the exponential of $2zw_a\int\rho\cos(\beta U)\cos(\beta V)$. The product of the two replica differences of cosines with arguments $f,g$ is
$4\sin U(f)\sin U(g)\sin V(f)\sin V(g)$. Expanding the product weight gives a sum of integrals of squares with nonnegative coefficients. This proves nonnegative covariance of cosines, also for arbitrary point insertions and any real linear arguments. Integrating the derivative in the coefficient proves the order. Absolute convergence is immediate at fixed cutoff and volume. This is the cosine version of the Ginibre inequality.

A second bound, for any real source $J$, is
$$
 \mathbb E_{\rho,a} e^{\phi(J)}\le
 \exp\big(\tfrac12(J,C_a J)\big).
 \tag{15}
$$
Completing the square shifts each phase by a deterministic angle. In the expansion in charges, the unshifted coefficients after Gaussian integration are nonnegative and the shift adds only phases of modulus one. The same proof works on the lattice. Both bounds pass to fixed-volume limits. In particular the variance bound from (15) also gives continuity in $f$.

For the continuum law in fixed volume we have positive association of smeared coordinates with nonnegative smearings. Indeed on a finite Dirichlet lattice box containing the interaction, the Gaussian log density has nonnegative mixed derivatives between different sites, and the potential and any linear tilt add only single-site terms. Thus the FKG inequality applies. It follows, for instance, by restriction to finite grids on compact intervals, the finite lattice FKG inequality, and passage to the limit. Increasing the Dirichlet box gives the free-space lattice covariance by the killed random walk formula, and the weights converge in all needed finite-dimensional integrals at fixed mesh. Now use part 2 of the lemma. We can also apply association on the lattice before taking the limit as follows.

Let $H$ be (4), and $S=\phi(s)$ with $s(y)=\int_B |f(y-x)|dx$. Then $S\pm H$ are increasing functions of lattice coordinates in the discretization. For any increasing $F$ with $G-F$ increasing, positive association implies
$$
 \mathbb E e^{t(F-\mathbb EF)}\le
 \mathbb E e^{t(G-\mathbb EG)},\qquad t\ge0.
$$
Differentiate along $F+v(G-F)$, $0\le v\le1$. The derivative is $t$ times a covariance of increasing functions, times a positive deterministic factor. In the applications all needed exponential moments are finite. Taking $F=S+H$, $G=2S$, then using Cauchy–Schwarz on $H=(S+H)-S$ and (15) gives
$$
 \log\nu_\rho e^{t(H-\nu_\rho H)}
 \le 5t^2 m^{-2}\|s\|_2^2
 \le 5t^2 m^{-2}|B|\|f\|_1^2 .
 \tag{16}
$$
Indeed the two Gaussian log bounds before halving are $8t^2$ and $2t^2$ times the variance proxy. We used the lattice operator norm bound $m^{-2}$ and took the fixed-volume limit by the lemma (bounded $H$ and its log transforms, or integration of the individual cosine expectations). The same bound follows for $-H$. In particular no FKG property at a positive **heat** cutoff has been presumed.

### 3.2 Exchanging the two cutoffs

Let $b_a(f)$ be the supremum of heat expectations of $\cos\phi(f)$ over all smooth admissible cutoffs. Write $b_*(f)$ for the right side of (2). Let $\rho_L$ equal one on the square $B_L$ of side $L$, with support in its unit collar. For each fixed $a$,
$$
 \lim_{L\to\infty}|B_L|^{-1}\mathbb E_{\rho_L,a}H_{B_L}=b_a(f).
 \tag{17}
$$
The upper bound is translation invariance of the free reference and the definition of the supremum. For any fixed competitor, each translate whose support lies inside $B_L$ is dominated by $\rho_L$. These translates occupy a fraction tending to one. Use the cosine order and the uniform bound one on the remaining fraction. The same reasoning gives the continuum version, and in particular $\nu_{\rho_L}H_{B_L}\le |B_L|b_*(f)$.

For fixed $t>0$ Jensen's inequality, the uniform comparison and (16) give
$$
 \frac{\mathbb E_{\rho_L,a}H_{B_L}}{|B_L|}
 \le b_*(f)+5t m^{-2}\|f\|_1^2+o_{a\downarrow0}(1)/t,
 \qquad L\ge1.
$$
The supports including the probe fit in area at most $C_f |B_L|$. Take $L\to\infty$ **first**, then $a\downarrow0$, then $t\downarrow0$. Thus $\limsup b_a(f)\le b_*(f)$. For the reverse lower bound along any requested sequence $(a_j,\rho_j)$, fix a compact smooth competitor $\sigma$ and use $\rho_j\ge\rho_j\sigma$. Its product with $\sigma$ converges to $\sigma$ in $L^1$ on fixed support. By the uniform log expectation estimate and continuity on fixed supports, the Laplace transforms of $\phi(f)$ for these product cutoffs converge to those for $\nu_\sigma$. Hence the lower comparison converges to $\nu_\sigma\cos\phi(f)$. Take the supremum.

Every law is even. Real smooth compactly supported tests determine the law on the separable distribution space under consideration, and [GM] gives tightness. This proves Theorem A including translation invariance by (2).

### 3.3 Identifying the Yukawa state below the first threshold

Here $d<1$. We detail the identification so no uniqueness of general DLR states is assumed. Use a bounded region $\Lambda$ and the activity $z/2$ for each sign with free-space pair kernel $C_0$. The weight for $n$ labeled charges, integrated and summed over signs, is
$$
 \frac{(z/2)^n}{n!}\prod_i{\bf1}_\Lambda(x_i)
 \exp\left(-\beta^2\sum_{i<j}\sigma_i\sigma_j C_0(x_i-x_j)\right).
 \tag{18}
$$
At heat cutoff the same formula holds with $C_a$ by expanding (1). The diagonal factors cancel exactly. We use square boxes or regular bounded regions, with indicator interactions obtained by the comparison lemma.

For fixed $n$ let $r_i$ be the minimum of one and the nearest other particle distance (one for a singleton). For $0<a\le1$ the Boltzmann factor with $C_a$ is bounded by $C_n\prod r_i^{-d}$. To verify it, at scale $u\le1$ in the quadratic form of (8) separate particles with $r_i>u$ from the rest. The rest have nonnegative quadratic form. The full quadratic form from scales larger than one can also be discarded in a lower bound. Every interaction involving a separated particle $i$ is bounded in total absolute value for that $i$ by $C\sum_{j\ne i}e^{-|x_i-x_j|^2/(4u^2)}$. For each ordered pair the integral up to $r_i$ with measure $du/u$ is bounded by a numerical constant by the change of variable $v=|x_i-x_j|/u$. We allow an $O(n^2)$ error at this fixed $n$. Specifically the retained diagonals integrate to at least $\sum_i(2\pi)^{-1}\log^+(r_i/a)-O_m(n)$, and the Wick factors supply $a^{-nd}$ up to a constant depending on $n,m,\beta$. This proves the stated fixed-$n$ estimate with $C_n$. The product is integrable on bounded regions. Expand each nearest-distance majorant into one plus a sum of truncated inverse distance powers. The resulting directed graphs have outdegree at most one. Integrate tree leaves first. On each cycle integrate one vertex with two incident factors by Cauchy–Schwarz using $2d<2$, also for a two-cycle, then finish the resulting path.

The tails of the series are uniform in the heat cutoff because the same partition function at any larger activity is bounded by $\exp(C|\Lambda|)$ by §2.3. This also permits fixed-volume exponential moments of the count. We can therefore take the cutoff to zero in (18). Writing $Q=\sum_i\sigma_i\delta_{x_i}$, Gaussian integration with $f=Ag$ for real $g\in C_c^\infty$ gives
$$
 \chi(Ag)=e^{-(g,Ag)/2}
 \lim_{\Lambda\uparrow\mathbb R^2}\mathbb E_{\Lambda}^{\rm gas}
                   e^{-\beta Q(g)} .
 \tag{19}
$$
Indeed at finite cutoff the shift in the charge exponent uses $C_aAg=e^{-a^2 A}g\to g$ uniformly. First remove the UV cutoff at fixed box. Then the continuum box expectation converges to (2) by exactly the order sandwich of §3.2, with indicators approximated above and below by smooth cutoffs. The image $A C_c^\infty$ is dense in Schwartz space because $A$ is an automorphism there, so (19) characterizes the field law.

For completeness the gas limit here can be taken on actual local particle configurations. At fixed heat cutoff the log partition increment from increasing activity on a bounded square $D$ is increasing with the background activity by the cosine covariance inequality. For a square containing $D$, pack disjoint translates of that square on a fixed grid inside a much larger box, taking only translates for which a translate of the original finite background also fits. By adding all the translated increments successively above a constant background filling the larger box, the sum dominates the number of translates times the original increment. It is bounded by $C$ times the larger area by §2.3 and the lower bound one on the partition function. The translate density as the larger box grows is a positive constant depending only on the packing square. Taking the increment that multiplies the constant activity on $D$ by $e^t$, $t>0$, proves a volume-uniform bound on $\mathbb E e^{tN_D}$ for boxes containing $D$. It passes to (18). A surrounding square then gives the local count bound on any bounded set.

The local marked factorial moment measures increase with box inclusion. At fixed heat cutoff their densities at specified marked points in the smaller box are the product of activities and Wick factors times the field expectation of the cosine of the sum of the inserted signed phases, by direct expansion. Apply the cosine order, then pass to the continuum at fixed boxes by the preceding fixed-$n$ argument and exponential tails. Thus each restricted factorial measure converges in total variation by monotonicity and bounded mass. These determine the local laws with convergence in total variation. Indeed for a bounded test of the configuration on $D$, expand by inclusion-exclusion over subsets of its points, using the alternating subset sum of the test as the coefficient of a subset. The coefficient for $k$ points has absolute value at most $2^k$ times the test bound, and the tail is controlled by $\mathbb E[3^{N_D}{\bf1}_{N_D>K}]$ after truncating at $K$. Consistency follows by restriction. This is the free-space thermodynamic gas of (18), the convention for the [classical two-component Yukawa limit](https://doi.org/10.1007/BF01609843). Formula (19) identifies every joint accumulation point with its field representative.

## 4. Positive sign at small $\beta$

We first work on lattice tori, with the **plane lattice** Wick factor. Throughout this part assume (3). There exists $0<b\le b_0$ with
$$
 \beta^2\lambda b^2 w_b=\kappa
$$
by continuity and (6) as $b\downarrow0$. Use meshes $a=b/n$ with $n$ a large integer, and abbreviate
$$
 W=w_b^a,\qquad k=\beta^2\lambda b^2 W\in[\kappa/2,2\kappa],\qquad c=mb .
$$
The inclusion holds eventually by fixed-scale convergence. Take a square torus of side $L=Nb$, $N$ dyadic tending to infinity for each fixed mesh. Put $J=N^2$, $V=Jb^2$. Take the free torus covariance $(m^2-\Delta_a^{\rm tor})^{-1}$ and the log weight
$$
 F=-\lambda w_0^a\int\cos(\beta\phi).
$$
Let $Z=\mathbb E e^F$ under this Gaussian and $\mathbb P_*$ be the normalized interacting probability. Integrals and norms use the lattice area measure. The basic massless plane lattice heat kernel satisfies
$$
 p_s^a(0)\le\int_{\mathbb R^2} e^{-4s|q|^2/\pi^2}\frac{d^2q}{(2\pi)^2}
 =\frac{\pi}{16s}<\frac{1}{4s}.
 \tag{20}
$$
For fixed mesh and fixed positive mass the torus heat and resolvent diagonals converge to their plane values by Fourier sums. All estimates stated for large $N$ below allow the starting $N$ to depend on the mesh and fixed parameters.

### 4.1 Lower bound on $Z$

Use as trial probability the Gaussian of mean $\pi/\beta$ and precision $A_{\rm tor}+b^{-2}$ where $A_{\rm tor}=m^2-\Delta_a^{\rm tor}$. Its mean contribution to relative entropy is $V\pi^2m^2/(2\beta^2)$. The covariance contribution per area is
$$
 \frac{1}{2V}\int_0^{b^{-2}} t\,{\rm Tr}(A_{\rm tor}+t)^{-2}\,dt .
$$
This is the Gaussian entropy formula integrated in the added mass squared. In the plane limit the normalized trace is at most $1/(4(m^2+t))$ by integrating $s e^{-s(m^2+t)}p_s^a(0)$. Thus for large $N$ the covariance cost is at most $J$. The trial variance minus the plane variance integrated over $0<s<b^2$ with the original mass is at most one for large $N$. Indeed at infinite volume the excess is at most $\int_{b^2}^\infty e^{-s/b^2}ds/(4s)\le1/4$. The trial spin has phase mean $\pi$, so its expected log weight is at least $\lambda W V e^{-\beta^2/2}$. Jensen's inequality after changing measure now gives
$$
 J^{-1}\log Z\ge
 \frac{k(1-\beta^2/2)-5c^2}{\beta^2}-1 .
 \tag{21}
$$

### 4.2 Upper bound retaining the coarse field

Write $\phi=X+\xi$, independent Gaussian pieces from heat times $[b^2,\infty)$ and $[0,b^2]$, respectively, under the torus reference. Set
$$
 D=V^{-1}\int(1+\cos(\beta X)),\qquad
 F_0=\mathbb E[F\mid X]=\frac{kJ}{\beta^2}q(1-D).
$$
Here $q\le1$ is the exponential of $-\beta^2/2$ times the excess torus over plane diagonal integrated over the short times, nonnegative excess by periodization. In particular $q>0$.

Reveal the short times in descending order from $b^2$ to zero by independent Gaussian increments. Conditional expectation of $F$ is a continuous martingale whose current cosine coefficient at remaining cutoff time $s$ has modulus at most $\lambda w_{\sqrt{s}}^a$, by the same periodization. Its spatial derivative density with respect to the current field is bounded by $\beta\lambda w_{\sqrt{s}}^a$. Since the heat increment operator has $L^2$ norm at most one per unit time, its quadratic variation is bounded by
$$
 \beta^2\lambda^2 V\int_0^{b^2} (w_{\sqrt{s}}^a)^2 ds
 \le 2\beta^2\lambda^2 V W^2 b^2
 =2k^2 J/\beta^2 .
$$
Indeed (20) bounds the squared Wick ratio by $(b^2/s)^{\beta^2/4}$. The exponential martingale inequality at parameter two and Cauchy–Schwarz give for **any** event $E$ of the full field
$$
 \mathbb E[e^F{\bf1}_E]\le
 e^{2k^2J/\beta^2}
 \big(\mathbb E[e^{2F_0}{\bf1}_E]\big)^{1/2}.
 \tag{22}
$$
Everything here is finite-dimensional at each mesh. This bound retains a useful penalty on coarse configurations even though the bare interaction density diverges as the mesh goes to zero.

### 4.3 Two events on a tiling

Tile by squares of side $b$. Let $P$ be orthogonal projection onto block constants, $\theta=\beta\phi$, and $u_B$ the block average of $\theta$. Consider the following disseminated events, meaning the stated test holds on *every* tile of the corresponding tiling.

* $E_0$ has $|u_B|\le1$ on every block.
* $E_1$ has opposite signs with both absolute values at least one on each pair of a tiling by adjacent double blocks. Allow both orientations and either parity of the pairing in that direction.

We will show
$$
 \mathbb P_*(E_i)\le \exp(-\kappa J/(8\beta^2)),\quad i=0,1 .
 \tag{23}
$$

We use a Gaussian tail estimate. If a centered Gaussian vector $Y$ in the area norm has covariance operator norm at most $4b^2$ and trace at most $4V$, then
$$
 \mathbb P(\|\beta Y\|\ge\sqrt V/3)
 \le \exp(-J/(144\beta^2)+J/2).
 \tag{24}
$$
Use the exponential of $\|Y\|^2/(16b^2)$, diagonalize, and use $-\log(1-x)\le2x$ on $[0,1/2]$.

For $E_0$ and $D<1/2$, the inequality $1+\cos t\ge 2-t^2/2$ gives $\|\beta X\|>\sqrt{3V}$. But $\|P\theta\|\le\sqrt V$, so either $\|\beta(I-P)X\|$ or $\|\beta P\xi\|$ exceeds $\sqrt V/3$. Both vectors without $\beta$ satisfy (24). For $P\xi$ this follows from the heat time length $b^2$ and rank $J$. For $(I-P)X$ use the block Poincaré inequality
$$
 \|(I-P)v\|^2\le b^2 (v,-\Delta_a^{\rm tor}v).
$$
For a rectangle of longest side $l$ the constant $l^2$ works by the one-dimensional path graph eigenvalue $4a^{-2}\sin^2(\pi/(2n'))$ on $n'$ sites and tensorization, with singleton directions omitted. The inequality gives operator norm at most $b^2$ for the projected coarse covariance and trace at most $b^2{\rm Tr}(e^{-b^2 A_{\rm tor}})\le V$ for large $N$, by (20).

For $E_1$, write $R$ for projection onto constants on the double blocks. Then $\|(P-R)\theta\|^2\ge V$ by the two means differing by at least two on each pair. The vector $(P-R)\phi$ has covariance norm at most $4b^2$ by the rectangle inequality and rank at most $J$, hence satisfies (24). Thus for both events
$$
 \mathbb P(E_i,\ D<1/2)\le 2\exp(-J/(144\beta^2)+J/2)
$$
under the reference. On $D\ge1/2$ we have $F_0\le kJ/(2\beta^2)$, and always $F_0\le kJ/\beta^2$. Using (22), the log numerator per block is at most
$$
 \frac{2k^2}{\beta^2}
 +\max\left\{\frac{k}{2\beta^2},
              \frac{k}{\beta^2}-\frac{1}{288\beta^2}+\frac14\right\}
 +\frac{\log3}{2J}.
$$
The first branch dominates since $k\le 2\kappa$. Subtract (21). The loss from $k/2$ in units of $\beta^{-2}$ is at most
$8\kappa^2+5\kappa/1024+(2+\kappa)\beta^2$, less than $\kappa/8$. Since $k/2\ge\kappa/4$, (23) follows.

### 4.4 From the two events to order

We include the reflection and contour details. The zero-field torus measure is reflection positive across cuts between sites with the opposite parallel cut half a torus away. Indeed all site factors split, and the crossing bonds have factors $\exp(\phi_x\phi_{\vartheta x})$ for reflection $\vartheta$ after assigning the squares to the halves. Expanding each crossing exponential in powers gives a sum of squares for a function times its reflected copy. Absolute interchange follows from $|uv|\le(u^2+v^2)/2$, the positive mass, and the bounded site potential at fixed mesh. This yields the reflection Cauchy–Schwarz inequality.

For either rectangular tiling the test on an individual tile is invariant under both coordinate reflections, including interchange of the two blocks in a double tile. If the full tiling probability is $p$ and there are $M'$ tiles, the intersection on any $s$ distinct tiles has probability at most $p^{s/M'}$. For a proof normalize the test by $p^{1/M'}$ and maximize the expectation over assignments of that test or one to every tile. Here $p>0$ since the Gaussian has full support and each disseminated event contains an open set. Reflecting either half of a maximizing assignment gives another maximizer by Cauchy–Schwarz and maximality. Among maximizers take one with the longest cyclic run of identical columns. If the run is shorter than half the width, reflecting a half containing it at its endpoint doubles the run. Otherwise a constant half can fill the torus. Hence we may take all columns identical. Repeat with rows preserving this property. A constant assignment has expectation one. This proves the bound, since the grid sizes in both directions are even for $N\ge8$. In particular for both tilings the probability is at most $\delta^s$, where
$$
 \delta=\exp(-\kappa/(8\beta^2)).
$$

Assign each block the sign of $u_B$ (ties have probability zero). For any prescribed $\ell$ distinct edges between neighboring blocks, the probability that all are disagreements is at most $3^\ell\delta^{\ell/20}$. On each such edge choose a small endpoint or the double-block test, at most three choices. For a fixed choice pattern, one of five tilings (single, or four double) accounts for at least $\ell/5$ choices. A given tile is used at most four times. Use the preceding bound on distinct tiles of that tiling.

Dual edges of disagreements have even degrees and decompose into simple cycles by splitting repeated vertices. If two blocks differ in sign, a primal path between them crosses this set an odd number of times. Either there is a cycle of length at least $N$, or a shorter cycle separates the two. A shorter cycle lifts to a closed planar polygon since a winding needs at least $N$ steps. Its coordinate spans are at most half its length, so its interior projects injectively and it surrounds one of the two blocks in a suitable lift. For each length $\ell$ there are at most $100(\ell+1)^2 4^\ell$ candidate cycles of the relevant kind. For long ones start at any of $N^2\le\ell^2$ dual sites, and for short ones start within $\ell+1$ of one of the two centers in coordinate distance and count walks. Thus the disagreement probability between any two blocks is less than $1/16$, since
$$
 \sum_{\ell\ge1}100(\ell+1)^2(12\delta^{1/20})^\ell<1/16 .
 \tag{25}
$$
For example $\kappa/(8\beta^2)\ge8192$, $e>2$, and $(\ell+1)^2\le4^\ell$ for $\ell\ge1$.

Let $Y_B=\max(-1,\min(1,u_B))$. Each block is small with probability at most $\delta$. Thus $\mathbb E_* Y_BY_{B'}\ge1-2(1/16+2\delta)\ge1/2$. The average of the $Y_B$ lies in $[-1,1]$, is symmetric, and has second moment at least $1/2$. It is at least $1/2$ with probability at least $1/6$. Apply the increasing-function interpolation of §3.1, now with
$$
 F_{\rm clip}=\frac{b^2}{\beta}\sum_B Y_B,\qquad
 G=\int\phi .
$$
Both $F_{\rm clip}$ and $G-F_{\rm clip}$ are increasing and both means vanish. The torus FKG property follows from the same single-site argument as before for **either** sign of the cosine. Consequently
$$
 V^{-1}\log\mathbb E_* e^{h\int\phi}
 \ \ge\ |h|/(2\beta)-(\log6)/V .
 \tag{26}
$$
This step turns sign order into a lower bound for the actual linear field without subtracting the possibly large amplitude of rare oppositely signed blocks.

### 4.5 The pressure for smooth cutoffs on the plane

We justify the order of limits in transferring (26). Write $p_L(h)$ for the continuum normalized log expectation divided by $L^2$, with the indicator of the plane square of side $L$ for both $\rho$ and the source profile. This notation uses the limit in §2, which is defined also for indicators. The same pressure limit holds for smooth unit collars.

Here is the Gaussian comparison used repeatedly. At fixed coarse length and bounded coefficient, for a local log weight $\int_D v_x(\phi(x))\,dx$ with first and second derivatives bounded by $B$, changing the centered Gaussian covariance from $C$ to $\widetilde C$ changes the log integral by at most
$$
 \tfrac12 B\int_D |(C-\widetilde C)(x,x)|\,dx+
 \tfrac12 B^2\int_{D^2}|(C-\widetilde C)(x,y)|\,dx\,dy .
 \tag{27}
$$
Interpolate covariances and integrate by parts as in (12). This allows linear sources. The finite lattice version includes the area factors as displayed. For piecewise constant kernels the formula follows from finite-dimensional interpolation, and for continuous kernels on boxes from quadrature. A change of a bounded cosine coefficient contributes at most its integrated absolute change. For a bounded source change supported in a collar the cost is also at most a constant times its area, since the tilted mean at $x$ equals the expectation of $\int C(x,y)v'_y(\phi(y))\,dy$ and the absolute row integrals are bounded. Use these bounds twice for a normalized log expectation.

At fixed $r>0$ on the plane the coarse first-order pressure per area has a limit. Tile a large square by squares of side $l$ and discard leftover strips, at cost $O_r(l/L)$ per area by the preceding bounds. Compare to independent Gaussian copies in the tiles by (27). The diagonal difference is zero and the cross integral per area is at most
$$
 \int C_r(z)\min(1,(|z_1|+|z_2|)/l)\,dz .
$$
This follows by measuring the fraction crossing a tile boundary at displacement $z$. It tends to zero by integrability. Thus limsup and liminf agree by taking $l$ large. The collar costs $O_r(1/L)$ per area. Part 3 of the comparison lemma and $d<1$ give the asserted existence, for sharp and smooth profiles, as $r\downarrow0$. Denote the common limit by $p(h)$.

At fixed lattice mesh compare the torus to the plane lattice square, **before** changing mesh. The torus covariance is the periodization of the massive lattice kernel. The difference is nonnegative entrywise. Its diagonal tends to zero and its double integral divided by area tends to zero, because the row sum on the torus is $m^{-2}$ and the average row sum restricted to the plane square tends to $m^{-2}$ by summability. Apply (27) with the finite coefficient $\lambda w_0^a$. Thus (26) holds in the lower limit on the plane lattice squares for fixed $a=b/n$ as $N\to\infty$.

Finally fix $0<r\le1$ and take $a\le r$. Part 3 of the lemma allows both lattice and continuum plane square pressures to be compared at scale $r$ at cost $O(r^{2-2d})$ per area uniformly in the sides $L=Nb$. The two coarse pressures differ by $o_{a\downarrow0}(1)$ uniformly in $L$. To see this, realize the lattice field as constant on cells tiling the square, change $w_r^a$ to $w_r$, and apply (27). The diagonal converges. For a row with $x$ in a given cell, the $L^1$ difference of the step kernel and $C_r(x-\cdot)$ tends to zero uniformly in the offset of $x$ in that cell, by local uniform convergence and the integrable tails from §2.1. The comparison holds for all such squares. Taking $N\to\infty$, then $n\to\infty$, then $r\downarrow0$ gives
$$
 p(h)\ge |h|/(2\beta).
 \tag{28}
$$
The finite, convex, even function $p$ has $p(0)=0$. Its right and left derivatives differ by at least $1/\beta$.

### 4.6 Extracting a common exhaustion with two field limits

We provide the compactness and selection details because a pressure cusp alone need not identify the laws for any given sequence of windows. Write $\nu_{\rho,j}$ for the fixed-volume continuum law tilted by $\exp\phi(j)$, with $j$ a smooth compact source. Let $P_0=2\pi/\beta$ and $h_0=m^2P_0$. Ordering of distributions means nonnegative pairing of their difference with every nonnegative smooth compact test. For $0\le j\le qh_0$, $q$ a positive integer, we have stochastic order
$$
 \nu_{\rho,0}\ \preceq\ \nu_{\rho,j}\ \preceq\ {\rm Law}_{\nu_{\rho,0}}(\phi+qP_0).
 \tag{29}
$$
More generally sources are ordered pointwise. Indeed FKG at fixed mesh gives source monotonicity by tilting by the exponential of a nonnegative linear functional in the sense of its coefficients. Compare from above to the source $qh_0{\bf1}_{B_R}$ with $B_R$ increasing to the plane and containing the supports. Its free shift is $C_0^a(qh_0{\bf1}_{B_R})\to qP_0$ pointwise by the row sum. At fixed mesh the finitely many site interactions return to their original values in the limit by periodicity, and bounded convergence after the Gaussian shift proves the upper bound on every finite set of coordinates. Pass to the continuum on finite families of nonnegative smearings by §2. Negative sources follow by reflection. In particular for every signed source between $-qh_0$ and $qh_0$ the mean distribution is a density between $-qP_0$ and $qP_0$. This follows by testing nonnegative functions and evenness at zero. For each fixed smooth compact $f$, all exponential moments of $\phi(f)$ at any fixed real parameter are uniformly bounded for $\|j\|_\infty\le h_0$, independently of volume. Integrate the mean bound along $j+tf$ with an integer $q$ large enough for this finite segment, using $qP_0\|f\|_1$ as derivative bound.

Here are details for the topology in (29). Finite-vector stochastic order gives ordered couplings, for instance by rounding coordinates to a finite ordered grid with truncated tails, using the finite transport criterion on upper sets, and passing to the limit. The grid order follows by approximation of upper-set indicators by bounded increasing continuous functions with thresholds at continuity points. Lift a coupling of the first $n$ tests to field laws by their conditional distributions and take a weak subsequential limit, possible since both marginals are fixed. A countable dense family of nonnegative tests suffices. The order constraints are closed, so the limit is ordered. Two such couplings can be glued over the middle variable. This argument uses only the standard finite max-flow min-cut theorem (edges allowed from each grid point to all greater ones) and regular conditional laws on Polish spaces.

The family of middle laws in (29), for fixed $q$, is tight. The two outer families are tight by [GM] and fixed translation. We explain why order intervals with compact endpoints are relatively compact in the weighted $H^{-\epsilon}$ space. Use the convention $\|w u\|_{H^{-\epsilon}}$, $w=\langle x\rangle^{-2}$, with $\epsilon>0$. Equivalently one can use $\|w(1-\Delta)^{-\epsilon/2}u\|_2$. For this weight the equivalence follows by commuting the multiplier through $w^{-1}=1+|x|^2$ twice at most. More explicitly, $w(1-\Delta)^{-\epsilon/2} w^{-1}(1-\Delta)^{\epsilon/2}$ and the same operator with exponents reversed are bounded on $L^2$ by expanding the polynomial commutator, since derivatives of the Fourier symbol divided by the symbol are bounded through order two and $w x_i$ is bounded. These two operators are inverses. Constants belong to this weighted space.

After subtracting the lower endpoint and multiplying by $w$ it suffices to consider $0\le y_i\le z_i$ with $z_i$ convergent in $H^{-\epsilon}$. The norm squared is the positive integral of
$\|e^{t\Delta/2}y_i\|_2^2$ against $t^{\epsilon-1}e^{-t}dt/\Gamma(\epsilon)$. By heat positivity this gives a uniform norm bound and uniformly small tails at $0,\infty$, since the corresponding transforms of the $z_i$ converge in that space-time $L^2$. Take a weakly convergent subsequence of the $y_i$. At every $t>0,x$ the smoothed functions converge by weak convergence against the Gaussian kernel. They are bounded between zero and the corresponding smoothed $z_i$, whose squares are uniformly integrable with tight spatial tails by strong $L^2$ convergence. Thus the smoothed functions converge strongly in the indicated space-time norm (truncate to bounded sets, then use the tails). This proves compactness and the tightness assertion. It suffices to work at a fixed small $\epsilon$ or diagonalize over $\epsilon\downarrow0$.

Fix $f\ge0$ smooth supported in a unit disk with integral one. Take $h_i\downarrow0$ in $(0,h_0]$. For each $i$ choose a smooth square profile $\rho_{L_i}$ as above, $L_i\to\infty$, sufficiently large that the mean of $\phi(\rho_{L_i})$ under source $h_i\rho_{L_i}$ is at least $L_i^2/(3\beta)$. Indeed convexity bounds this derivative below by the secant slope from zero, and (28) applies for each fixed $h_i$. We may require $L_i$ arbitrarily large relative to $i$. Average $\phi(f_x)$ over centers at distance at least $i+2$ inside the square. The distributional mean can be paired with the averaged test by linearity and continuity. Equivalently, use Riemann sums of the tests and the mean density bound. The integral of these means differs from that of $\phi(\rho_{L_i})$ by at most $C P_0 (i+3)L_i$ by (29), since the integrated test equals one except in a boundary strip and is bounded by one. There is therefore a center with mean at least $1/(4\beta)$ for sufficiently large $L_i$. Translate that center to the origin and call the resulting cutoff $\sigma_i$. It equals one on a disk of radius at least $i$. Monotonicity gives
$$
 \nu_{\sigma_i,h\sigma_i}(\phi(f))\ge1/(4\beta),
 \qquad h_i\le h\le h_0 .
 \tag{30}
$$

For simultaneous convergence take a countable dense family of nonnegative smooth compact tests closed under positive rational sums. For each such test $g$, use the bounded increasing functions $x\mapsto\arctan(k(x-r))$ of $\phi(g)$ with positive integer $k$ and rational $r$. Diagonal selection for bounded monotone functions on the field interval gives a common subsequence with convergence at every $h$ (first a countable dense set and endpoints, then the countable possible jumps of each of the countably many functions). These expectations determine the one-dimensional distributions by taking $k\to\infty$ and approximating thresholds from above or below. Laws of positive linear combinations determine the finite vectors here. They have exponential moments of all orders by the preceding bounds, so their joint moment generating functions agree on the positive orthant by continuity and hence everywhere by analyticity. These vectors determine the field law. Together with tightness this gives limits for all $|h|\le h_0$. The same monotonicity, tightness and determining family give existence of the two one-sided weak limits at zero. Uniform integrability passes (30) to the positive limit, and reflection gives the negative bound. At each fixed volume the tilted laws used here are the limits of the heat-cutoff tilts by §2 and exponential integrability.

For clarity, the same conclusions hold along a single chosen sequence of finite heat cutoffs. For each fixed $i$, convergence of the tilted laws as $T\to\infty$ is uniform for $|h|\le h_0$ in the bounded Lipschitz metric on probability laws. In fact, for any $h_T\to h$ in that interval, the tilted expectations of bounded continuous tests converge by weak convergence of the untilted laws, continuity on compact sets, and uniform integrability from the two linear sources $\pm 2h_0\sigma_i$. The fixed-volume continuum tilt depends continuously on $h$ by the same argument. Compactness of the parameter interval proves uniform convergence. Choose $T_i\ge i$ so the metric error is below $1/i$ on the entire interval. This proves Theorem B.

## 5. Scope and dependencies

The two proofs use the heat normalization and the tightness theorem of [GM](https://arxiv.org/abs/2401.13648). The degree-three expansion is built on the Gaussian flow in that work. The uniform *normalized* comparison, the association argument for the joint limit, and the small-$\beta$ block estimates are given above to make their extra content and hypotheses checkable. The gas identification is by its finite-volume weights, without importing uniqueness of gas phases. Other standard inputs include finite FKG, Gaussian integration by parts, elementary martingale calculus, and the usual weak compactness and disintegration theorems. The proof uses neither an all-volume logarithmic Sobolev inequality nor an extrapolation of a weak-coupling semiclassical result.

The exact-arithmetic companion checks specific algebraic and numerical parts, not the analytic argument as a whole. In particular it does not prove tightness, pass a limit of measures, or adjudicate novelty. The zero-field positive-sign question and the remaining positive-sign parameter range in §1 are unresolved here.

