# Two-mode corrections to the acoustic counting law on the P1 tile graph

**PC-7505 (PC-007505) · Partial Result**

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## 1. Statement and scope

Use the unweighted $D-A$ of the [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-007505/), counting a neighbor just once, with counting measure on whole tiles. Write $\nu$ for the probability measure of states per tile and $N(E)=\nu((-\infty,E])$. This is [Question 8.6 in the source paper](https://arxiv.org/pdf/2209.01443). The paper's §1 fixes the positive sign used here.

**Theorem.** Set $L(E)=1+|\log E|$. There is a $c_*>0$ such that, as $E\downarrow0$,

$$
 \begin{aligned}
 N(E)&=c_* E+O(E^{7/4}L(E)^3),\\
 N(E+h)-N(E)&=c_*h+
 O\left(E^{1/8}|h|+E^{57/32}L(E)^6\right),\qquad |h|\le E/8 .
 \end{aligned} \tag{1}
$$

Each value of the distribution function can independently be taken from the left. In particular jumps are $O(E^{57/32}L(E)^6)$, as are lengths of gaps with small positive left endpoint $E$. For gaps use first $h=E/8$ and then approach the right endpoint from inside. All intervals in this range of length at least $E^{57/32}L(E)^6$ satisfy a uniform Lipschitz upper estimate. If length divided by this scale tends to infinity, the quotient tends uniformly to $c_*$. For instance lengths $E^{16/9}$ qualify. The proof gives an explicit, energy-dependent sum of two-mode contributions in (24).

The related [PC-7500 submission](https://github.com/OpenRSI-Foundation/physics-commons/issues/14181) reports an $E^{3/2}$ remainder. The [PC-7501 submission](https://github.com/OpenRSI-Foundation/physics-commons/issues/14190) reports an $E^{7/4}L^4$ short-interval error plus $O(E^{1/4}|h|)$. We use the cell and penalized-resolvent approach in [its proof, §§2–7](https://github.com/hmyuuu/OP/blob/17c7f0e134eac08856bf0f148bd1fa2fda248a61/problems/pc-007501-spectral-intervals-edges-penrose-boat-star-laplacian/proof.md). We supply the needed arguments below. The new steps include a dual estimate on low frequencies of both stationary fields, a weighted inertia comparison that retains isolated pairs, and evaluation and control of their combined counting profile. The gain in the additive power in the short-interval estimate is $1/32$. Subtracting two estimates from zero alone would lose this gain.

There is a finer result for typical starting energies. By (27) in §12, outside a set of relative length $O(L(E)^{-3})$ in $[15E/16,17E/16]$, all difference quotients from that starting energy with $E^2 L(E)^{11}\le |h|\le E/32$ are within $1/L(E)$ of $c_*$. At the upper edge §11 gives a lower mass estimate and a bound on concentration other than a single atom. **Neither edge's all-pairs Hölder or Lipschitz question is decided.**

**Proof strategy.** Work at energy $\lambda r^2$ with $r=\sqrt E$. In rescaled momentum the zeroth approximation counts a disk. To compare signs of quadratic forms we can weight each off-diagonal entry by the inverse square roots of the distances of its two diagonal entries from zero. For transverse intersections the resulting squared error has an integrable scale loss up to logarithms. Nearly tangent circles can instead cost an inverse square root of the detuning. We keep the strongest such interactions as exact two-by-two matrices. They have a common counting profile whose variation, even at a saddle, is small enough to compare two energies much closer than the size of that profile. The remaining high-frequency tangencies are controlled by removing small subsets of momenta. All these comparisons are in trace dimension.

Throughout, constants may depend on the fixed coding and graph. Write $\lesssim$ for an inequality up to such a constant. We use complex Hilbert spaces, taking real parts in real quadratic identities. Square averages in space use the root mean square norm $\|\,\cdot\,\|_{\rm av,Q}$.

## 2. Coding and trace

The geometric inputs are the [pentagrid construction, parts I and II](https://www.math.brown.edu/reschwar/M272/pentagrid.pdf), finite-radius local derivability from Penrose rhombs and the common patch language of the regular models, and linear repetitivity. See the [P1 catalogue entry](https://tilings.math.uni-bielefeld.de/substitution/penrose-pentagon-boat-star/), [local derivability class](https://tilings.math.uni-bielefeld.de/glossary/mld-class-penrose/), and [source §§1, 3](https://arxiv.org/pdf/2209.01443). These are external tiling facts. We use a fixed overall scale and orientation. Local derivability is used only to locate tiles and read adjacencies. The operator always lives on P1 tiles.

Here are details of the realization. Let $v_j$ be the unit directions $2\pi j/5$, $\alpha=(\sqrt5-1)/2$, $u_i=v_i\cdot y$ for $i=0,1$. The grids are the integer levels of $v_j\cdot y+\gamma_j$ with
$\gamma=(0,0,\theta_1,-\theta_1-\theta_2,\theta_2)$.
The last three linear forms are $-u_0+\alpha u_1,-\alpha(u_0+u_1),\alpha u_0-u_1$. Use Haar probability on the two-torus of $\theta$. Exceptional triple intersections lie in a countable union of lines. The dual vertex of a mesh, given by the sum of the five ceilings times $v_j$, is a bounded distance from
$(5/2)y+\sum\gamma_j v_j$, since $\sum v_j v_j^t=(5/2)I$.

Use the images under this affine frame of the half-open $u$-squares $L_0(n+[0,1)^2)$ for a large fixed integer $L_0$. Order tiles in a cell by lexicographic order of their fixed interior marks. Each cell contains between 1 and $J$ tiles by uniform diameter and area bounds. Recentering on cell $n$ gives the action
$$
 T_n\theta=\theta+L_0\alpha(n_2,n_1)\pmod 1,\qquad
 \omega_l=2\pi L_0\alpha(l_2,l_1)\pmod {2\pi}. \tag{2}
$$
Indeed the integer parts removed from the shifts can be chosen with sum zero, translating the frame with the vertices. We use principal momentum representatives in $[-\pi,\pi)^2$. Cell contents and incident edges are piecewise constant in phase on a finite polygonal partition. The frame bound restricts inspection to a bounded grid region with finitely many labels, including the local derivation radius. Orders of intersections are affine tests. Relative to a labeled vertex the derived patches have finitely many possibilities, and mark positions relative to the frame on each piece are affine. Cell and order tests thus add finitely many cuts. Null boundaries and their translates may be suppressed.

Use site variables $U=(a,b)$ consisting of a scalar and $J-1$ internal coordinates per cell. The site map $S$ takes these to the first value $a$, the other actual values $a+b_i$, and unused slots $b_i$ carrying the independent operator $I$. Both $S$ and its inverse are bounded. Put $e=(1,0,\ldots,0)$, $M=S^*S$, $m=\int e^*Me$, and
$$
 DU=(d_1a,d_2a,b),\quad d_i a(n)=a(n+e_i)-a(n),\qquad
 A=S^*(\Delta\oplus I)S=D^*BD,\quad
 \langle U,AU\rangle\asymp\|DU\|^2. \tag{3}
$$
Here and below $D$ in formulas after the introduction is this reference gradient. Indeed express each edge difference by internal coordinates and a fixed bounded coordinate path between cells. Summing squares gives a real symmetric finite-range $B$ with polygonal coefficients. Conversely, tiles in equal or adjacent cells can be joined through a bounded number of edge neighbors in a bounded enlargement, by arcs transverse to sides and avoiding vertices. Area bounds give bounded overlap. This proves the reverse estimate, also locally with a fixed enlargement. We need positivity only on gradients and on their affine extensions.

For $l\ne0$, $|\omega_l|\gtrsim |l|^{-1}$, by taking the integer norm $p^2+L_0jp-(L_0j)^2$ for a nonzero component $j$ and nearest integer $p$ to $L_0j\alpha$. The conjugate factor is $O(|j|)$. Consequently a square of side $s\ge1$ visits any fixed finite list of phase strips of width $h$ about segments at most $C(s^2h+s)$ times, uniformly in their positions. Pack disks of radius $c/s$ about the separated orbit points. For a nonnegative function $F$ with sup and piecewise Lipschitz bounds $K$ on a fixed polygonal partition this also gives
$$
 \operatorname{avg}_{Q_s} F(T_n\theta)\lesssim \int F + K/s. \tag{4}
$$
Compare with averages on the disks, paying $K$ on the $O(s)$ disks meeting cuts. The same strip count bounds overlap of translated squares centered on visits.

Lattice shifts on the torus act by $T_n$. Their twists carry the additional phase $\exp(i k\cdot n)$. We use a subscript $k$ for this representation. It comes from replacing a family $U(n,\theta)$ by $U(n,T_{-n}\theta)$ and Fourier transforming in $n$. On the character indexed by $l$, translation multipliers have momentum $k+\omega_l$. In particular (3) holds in these fibers by continuity, or by averaging truncated twisted fields.

The trace per cell $\mathcal T$ is the integral over phase of the component trace at site zero. It cycles on bounded covariant operators by summation over intermediate sites and phase invariance, with absolute convergence by Cauchy–Schwarz. In fibers it integrates the component trace of the $00$ character entry against $dk/(2\pi)^2$. The formula follows by transforming a lattice delta constant in phase. We will also use covariant measurable fiber matrices whose simultaneous index shifts are compensated by momentum shifts, i.e. $K(k)_{i+j,l+j}=K(k+\omega_j)_{il}$. The same integral is a finite normal trace there, by the same summation with momentum translations. Functional calculus and polar decomposition preserve the covariance.

The actual-site trace divided by $m$ gives $\nu$. Indeed fixed path counts for polynomials are piecewise constant and their square averages converge uniformly to the phase integral by character sums and continuous approximation from above and below. Dropping boundary paths costs a vanishing fraction. Filling growing physical disks by large fixed cell squares and then enlarging the squares gives the same limit. The common language transfers these uniform disk limits to the hull, with the usual negligible bounded boundary layer. Polynomial approximation on a common spectral bound identifies measures, including their atoms. Unused sites add no low energies.

For a self-adjoint matrix family the trace of its strictly negative projection bounds the trace dimension of every covariant closed subspace on which its form is strictly negative on nonzero vectors. Indeed projection into the negative space is injective there, so polar decomposition gives the bound. Likewise for nonpositive forms. Thus invertible congruence preserves both counts. Discarding a subspace of trace $d$ changes either count by at most $d$ upon compression, since intersection with its orthogonal complement loses at most $d$ by the same argument. These facts apply also to the full phase-averaged operators.

## 3. Correctors and a pointwise estimate

On the phase torus let $\Pi$ project onto the closed space of untwisted gradients. It allows all internal coordinates and, for the first two components, the span of $d(\omega_l)=(e^{i\omega_{l,j}}-1)_{j=1,2}$, zero at $l=0$. For a real slope $p$, set
$$
 \widehat p=(p,0),\quad F_p=\widehat p+g_p,\quad
 \Pi g_p=g_p,\quad q_p=BF_p,\quad \Pi q_p=0,\qquad
 p^t H p=\langle F_p,BF_p\rangle . \tag{5}
$$
These are the normal equations of a strictly convex quadratic minimization. The path estimate (3) extends to $\widehat p+\operatorname{ran}\Pi$ by using the affine scalar $p\cdot n$ plus a sampled potential, integrating in phase over growing boxes and taking closure. Hence $H>0$. The fields are real, linear in $p$, and the flux has internal part zero and mean $(Hp,0)$ by polarization.

We detail the local estimate needed to sample sparse strips. For $Q_s(x)$ a square of radius $s$ centered at $x$, the estimate is
$$
 |DU(x)|\lesssim \|DU\|_{\rm av,Q_R}+
 \sum_{s\le R}\big(s\|f\|_{\rm av,Q_s}+\|h\|_{\rm av,Q_s}\big),
 \qquad AU=f+D^*h. \tag{6}
$$
Use dyadic radii starting at 1, including $R$ and allowing fixed enlargements of the outer square. Uniformity is over the regular phases.

**Preparation.** For some $\sigma>0$ the fields in (5) have phase $H^\sigma$ norm $\lesssim |p|$. To see this, multiplication by a polygon indicator is bounded on $H^{1/4}$. An input in frequency block $2^j$ has squared mass in a width $u$ strip bounded by $C\min(1,2^ju)$ times its squared norm, by slicing in the more transverse coordinate and Fourier Cauchy–Schwarz there. The product's change under displacement $\le 2^{-k}$ for $k>j$ thus costs $O(2^{(j-k)/2})$ in norm relative to the input, including the smooth input change. Averaging its square over that disk bounds output block $k$ by Parseval since the mean squared character change on the block is bounded below. For $k\le j$ use the $L^2$ bound. Weighting by $2^{(k-j)/4}$ gives a summable convolution in both directions, including a lowest block. Thus $B$ acts on $H^{1/4}$. The operator $\Pi(I-\epsilon B)\Pi$ is a strict $L^2$ contraction for small $\epsilon>0$ by (3). Interpolation of weighted Fourier spaces gives contraction on some $H^\sigma$, $0<\sigma<1/4$. Solve for $g_p$ by the Neumann series with right side $-\epsilon\Pi B\widehat p$.

For $K=\lfloor R^{1/10}\rfloor$ truncate $g_p,q_p$ to $|l|\le K$. The former integrates to a site field by division along $d(\omega_l)$, with scalar mean zero. The primitive's sup norm is $O(K^2|p|)$ by separation from zero and Cauchy–Schwarz. Sample it and add the affine function $((n-x)\cdot p)e$ to obtain $V$. Write $Q$ for the sampled truncated flux. Then $D^*Q=0$, and on squares of radius comparable to $R$,
$$
 R^{-1}\|V-((n-x)\cdot p)e\|_\infty+\|BDV-Q\|_{\rm av}
 \lesssim R^{-\sigma/10}|p|,\qquad
 \|DV\|_{\rm av}+\|Q\|_{\rm av}\lesssim |p|. \tag{7}
$$
Indeed the squared residual for a unit slope has phase mean $O(K^{-2\sigma})$ and piecewise sup and Lipschitz bounds $O(K^3)$ by the $O(K)$ sup and $O(K^2)$ derivative bounds on truncated fields. Apply (4), also to the individual squared norms. Under rescaling by $R$ the flux converges weakly to $(Hp,0)$ even along varying phases. Fixed nonzero modes average out against rectangles by (2), and the sampled squared tail above any fixed frequency $K_0$ costs $O(K_0^{-2\sigma}+K^3/R)$ for a unit slope.

**Compactness and iteration.** On each fixed inner fraction $\rho$ of a large square we have
$$
 \|DU\|_{\rm av,Q_{\rho R}}\lesssim_\rho
 R^{-1}\|U-ce\|_{\rm av,Q_R}+R\|f\|_{\rm av,Q_R}+\|h\|_{\rm av,Q_R}.
$$
Test with $\zeta^2(U-ce)$ for a cell cutoff equal to one on an enlargement of the inner square, supported inside the outer square with gradient $O(1/R)$. In site values $w=S(U-ce)$ the real edge term is
$|\zeta_i w_i-\zeta_j w_j|^2-(\zeta_i-\zeta_j)^2\operatorname{Re}(\bar w_i w_j)$.
The unused slots give exact squares. Apply (3) to $\zeta(U-ce)$, bound the test gradient by its cutoff gradient norm plus $C R^{-1}\|U-ce\|_2$, and absorb by Cauchy–Schwarz.

Suppose $\|U\|_{\rm av,Q_R}\le R$, $R\to\infty$ and $R\|f\|_{\rm av}+\|h\|_{\rm av}\to0$. On compact inner squares a subsequence of $U/R$ converges strongly in rescaled $L^2$ to $ue$. This follows by piecewise linear interpolation on mesh triangles, the interior estimate and compactness of bounded $H^1$ sets there in $L^2$. The step interpolation differs by $O(1/R)$ in that norm, and $b/R$ vanishes. Scalar differences converge weakly to $\nabla u$. The internal part of $J=BDU$ tends to zero by the equation and the weak limit $j$ of its scalar-gradient part has zero divergence by testing against smooth functions on the rescaled domain.

In fact $j=H\nabla u$. For real fields and compactly supported smooth rescaled $\psi$, averages of $\psi(DV\cdot J-DU\cdot Q)$ tend to zero by (7), symmetry, and the $O(1/R)$ commutator of $B$ with $\psi$. Sum by parts using $\psi V$ and $\psi U$ respectively. In the first term the sources vanish in the limit by (7) and the smallness assumption, while $D^*Q=0$ in the second. The remaining terms tend to $-\int(p\cdot y)\nabla\psi\cdot j$ and $-\int u\nabla\psi\cdot Hp$ in common rescaled normalization. The forward shifts of scalar values in the product rule do not affect strong convergence. Integration by parts identifies the two components as claimed. Complex fields follow by splitting into real and imaginary parts.

Interior estimates for the resulting constant-coefficient harmonic equation give a fixed $0<\rho<1/4$ such that for all large $R$ and $R\|f\|_{\rm av}+\|h\|_{\rm av}$ smaller than a fixed positive constant, under the same size bound there is a scalar affine fit $\ell$ of bounded slope with
$(\rho R)^{-1}\|U-\ell e\|_{\rm av,Q_{\rho R}}\le1/4$.
Otherwise take a sequence with sources tending to zero and use the first-order Taylor polynomial of the limit, choosing $\rho$ so its normalized error is below $1/8$.

At radius $s$ write $p_s$ for the fitted slope and $E_s$ for the rms error divided by $s$. Start with a constant on $Q_{R/2}$, using discrete Poincaré and control of $b$. Subtract the fitted intercept and (7) at slope $p_s$. This costs $O(s^{-\sigma/10}|p_s|)$ both in normalized error and extra divergence source. Divide by $E_s+C_1 Z_s$ with $C_1$ large, where
$Z_s=s^{-\sigma/10}|p_s|+s\|f\|_{\rm av,Q_s}+\|h\|_{\rm av,Q_s}$.
Apply the fit and restore the affine part, with the zero divisor case immediate. This gives
$$
 E_{\rho s}\le E_s/4+C Z_s,\qquad
 |p_{\rho s}-p_s|\le C(E_s+Z_s).
$$
For a sufficiently large fixed $K'$ the quantity $|p_s|+K'E_s$ grows by at most a factor $1+C's^{-\sigma/10}$ plus $C'$ times the source terms. The product is bounded down to a fixed stopping radius. There the fit and error bound the center differences, giving (6) by rounding radii upwards to dyadic scales. In particular $\|F_p\|_\infty\lesssim|p|$. Indeed almost every lift of (5) has a scalar primitive by the curl relation, and is harmonic. Use (6) with zero sources and take growing square averages of $|F_p|^2$, which converge in $L^1$ by approximation by characters, hence along a subsequence almost everywhere.

## 4. An improved low-frequency estimate by duality

For $Z$ equal to the first two components of $g_p$ or $q_p$ with $|p|\le1$, or the scalar $e^*Me$, we claim
$$
 \sum_{0<|\omega_l|\le s}|Z_l|^2\lesssim s^2,\qquad
 \sum_{|\omega_l|>s}|Z_l|^2/|\omega_l|^2\lesssim 1+|\log s|. \tag{8}
$$
Here $Z_l$ are phase coefficients. The second follows dyadically. The first improves the estimate obtained by measuring the area of the changed phase strips alone. The range here is $0<s<1/2$.

Let $\mathcal S$ be a fixed finite strip system of width $u$, allowing any translates, and $v$ have phase Fourier support $|\omega_l|\le s$, $0<s\ll1$. Then
$$
 \|1_{\mathcal S}v\|_2\lesssim (u+s)^{1/2}\|v\|_2 . \tag{9}
$$
Indeed reproduce $v$ by averaging translates $v\circ T_n$ with coefficients bounded by $C_k s^2(1+s|n|)^{-k}$, using the Fourier series of a smooth periodic momentum cutoff equal to one on the $s$-ball and supported on the $2s$-ball. Cauchy–Schwarz, changing phase variables and the strip count on dyadic squares prove (9). The estimate applies to every fixed difference $v\circ T_n-v$, whose norm is $\le s|n|\|v\|_2$.

For $B'$ a phase translate of $B$, let $G\in\operatorname{ran}\Pi$ solve
$\Pi B'G=\Pi w$ for $w=v$ or $w=B'v$, with $v$ now in the first two gradient slots. We claim the same bound (9) for $G$ on the left, keeping $v$ on the right. Coercivity bounds $\|G\|_2\lesssim\|v\|_2$. Lift $G$ to a gradient as above, and use (6) at radius $R\asymp1/s$. The outer rms term restricted to $\mathcal S$ costs $O(\sqrt{u+s}\|v\|_2)$ in phase norm by overlap. For $w=v$, subtract the constant $v(\theta)$ in the source at a lift centered at phase $\theta$, since it is divergence free. For $w=B'v$, subtract from the primitive the affine function of slope $v(\theta)$, leaving divergence data $B'(v-v(\theta))$ on the lift. The subtracted constant gradient costs (9). In both cases the restricted rms source at radius $a$ costs $O((a+C)s\sqrt{u+s}\|v\|_2)$ by applying (9) to each difference with offset at most $C(a+1)$, including the finite range of $B'$. The dyadic sum proves the claim.

More explicitly, for the outer term the squared phase integral is bounded using
$$
 \int 1_{\mathcal S}(\theta)\operatorname{avg}_{n\in Q_R}|G(T_n\theta)|^2\,d\theta
 \le \sup_{\xi}\big(\operatorname{avg}_{n\in Q_R}1_{\mathcal S}(T_{-n}\xi)\big)\|G\|_2^2
 \lesssim (u+s)\|G\|_2^2 .
$$
No spatial primitive needs to be integrable as a function of phase. On almost every orbit the vanishing curl, a countable collection of identities, permits summation from the center of the square. The projected equation gives the required divergence equation there since $\ker\Pi=\ker D^*$.

Translate phase by a vector of length $u$ and write primes for translated objects. We have
$\Pi B'(g'_p-g_p)=-\Pi(B'-B)F_p$.
Test against the dual solution $G$ just constructed. The difference $B'-B$ is supported at output in finitely many strips, and $F_p$ is bounded. Thus pairing $g'_p-g_p$ with $v$ or $B'v$ costs $\lesssim\sqrt{u(u+s)}\|v\|_2$. Since
$q'_p-q_p=B'(g'_p-g_p)+(B'-B)F_p$,
(9) gives the same bound for the flux against $v$ and directly for the scalar mass change. Take the supremum over unit low-frequency tests. Average the squared bound over displacements of length at most $s$. For each nonzero mode in question $s|l|\gtrsim1$, so its squared character change has mean bounded below. This proves (8).

## 5. Penalization and diagonal approximation

Take $r=\sqrt E$, $\lambda\in[7/8,9/8]$, $\Lambda=1+|\log r|$, and put
$$
 z=H^{1/2}k/(\sqrt m\,r),\quad
 P U=\chi(z)a\ \text{in lattice Fourier variables},\qquad
 L=A-\lambda r^2 M+b_*r^2P^*P,\quad X=rL^{-1}P^*,\quad W=b_*rPX. \tag{10}
$$
Here $b_*>2\|M\|+2m$, and $\chi$ is a real even cutoff between zero and one, one for $|z|\le Z_0$ and zero for $|z|\ge2Z_0$, with $Z_0\ge6$ sufficiently large. Use derivative bounds $C^{j+1}(j!)^2$, obtained for example by integrating a normalized bump $\exp(-1/t-1/(1-t))$ on $(0,1)$ extended by zero and composing with an affine function of $|z|^2$. Cauchy's estimate on disks of radius a small multiple of $\min(t,1-t)$ and $\sup_{x>0}x^j e^{-cx}\le C^j j!$ give these bounds.

Uniformly on lattice and fibers,
$$
 \langle U,LU\rangle\asymp\|U\|_r^2:=\|DU\|^2+r^2\|U\|^2,\qquad
 mN(\lambda r^2)=\mathcal T(1_{[1,\infty)}(W)). \tag{11}
$$
Use (3), absorbing internal mass and the scalar mass off the inner ellipse by $|d(k)|\gtrsim|k|$ there, and using the penalty inside. For the trace pass by congruence to $I-Z^*Z$ with $Z=\sqrt{b_*}r P L^{-1/2}$ and then by polar decomposition to $ZZ^*=W$. Strict thresholds give left limits.

On a fiber let $w(k)=W(k)_{00}$, so the diagonals are $w(k+\omega_l)$. On the support of $\chi$ we have
$$
 w(k)=\frac{b_*\chi(z)^2}{m(|z|^2-\lambda)+b_*\chi(z)^2}
       +O(r^2\Lambda). \tag{12}
$$
To prove this, take slope $k$ in (5) and integrate the first two components of $g_k$ only on $|\omega_l|>r$, by dividing along $d(\omega_l)$. Take scalar mean zero and keep all internal components. The resulting real site field $V$ satisfies
$\|V\|_2\lesssim r\sqrt\Lambda$, $\|DV-g_k\|_2\lesssim r^2$ by (8). Here $g_k,q_k$ denote untwisted fields of slope $k$. For $U=e+iV$,
$$
 D_k U=i F_k+R,\quad \|R\|_2\lesssim r^2\sqrt\Lambda,\quad
 \operatorname{Im} R=DV-g_k+O_{L^2}(r^3\sqrt\Lambda).
$$
This is the sine and cosine expansion of the forward shifts. Since $DV-g_k$ pairs to zero with $q_k$ and the linear term of $B_k-B$ is purely imaginary on real inputs, the real quadratic energy differs from $k^t H k$ by $O(r^4\Lambda)$. Specifically the term linear in the twist on $iF_k$ has zero real part, and all mixed terms with $B_k-B$ and $R$ cost at most $C r\|F_k\|\|R\|$. Reality eliminates the mass cross term and the scalar mean eliminates the penalty cross term. Consequently
$$
 \langle U,L_k U\rangle=k^t H k+r^2(b_*\chi^2-\lambda m)+O(r^4\Lambda).
$$
For any test $Y$ of scalar mean zero and twisted energy norm $\|Y\|_{r,k}\le1$, the residual pairing $|\langle Y,L_k U\rangle|$ is $O(r^2\sqrt\Lambda)$. Indeed $B_kD_k U=i q_k+O_{L^2}(r^2\sqrt\Lambda)$. Subtract $DY$ in the flux pairing by (5). The remaining shifted scalar test comes with a factor $O(r)$ and pairs with the nonconstant flux at cost $O(r\sqrt\Lambda)$ before that factor, by (8) and
$\sum_l (r^2+|\omega_l|^2)|Y_{a,l}|^2\lesssim1$.
The scalar mass pairing against $Me$ costs $O(\sqrt\Lambda)$ before its factor $r^2$, and the internal test is bounded. All terms from $r^2 V$ cost $O(r\|V\|_2)$. Completing the square by (11) now changes the trial energy by at most $O(r^4\Lambda)$ when minimizing at scalar mean one. This minimum equals $1/\langle e,L_k^{-1}e\rangle$, proving (12).

The column $W(k)_{\cdot 0}$ has derivatives in $z$ of order $j$ bounded in $\ell^2$ by $C^{j+1}(j!)^2$, and its first $\lambda$ derivative is uniformly bounded. Indeed fix the energy norm at the point of differentiation. Positive derivatives of $D_k$ cost $\lesssim C^j r$ on site $L^2$, those of $B_k$ cost $C^{j+1}$, and those of $rP_k$ cost $C^{j+1}(j!)^2$ from the energy norm. Apply (11) and differentiate the inverse in this norm. Ordered positive block sizes $j_i$ summing to $j$ cost a combinatorial factor $j!/\prod j_i!$ times $\prod(j_i!)^2\le (j!)^2$ after incorporating that factor, and there are at most $2^j$ compositions. The mass derivative $r^2M$ is bounded as a form. These arguments hold on any fixed bounded $z$ region and the column vanishes outside the cutoff on the principal square.

## 6. Off-diagonal estimates

Write $b_l(z)=W(k)_{l0}$ for $l\ne0$, and $t_l=H^{1/2}\omega_l/(\sqrt m\,r)$. Activity requires $|t_l|\le4Z_0$, so $r|l|\ge c_0$ for some fixed $c_0>0$. Use dyadic shells $J_0\le r|l|/c_0<2J_0$, $J_0=1,2,4,\ldots$. Then
$$
 |t_l|\gtrsim J_0^{-1},\quad |t_l-t_{l'}|\gtrsim J_0^{-1},\qquad
 \sum_{\rm shell} B_l^2\lesssim \frac{r^2}{J_0}(1+\log(J_0/r))^4,\quad
 B_l=\sup_z |b_l(z)| . \tag{13}
$$
Separation holds also over all active shells up to $J_0$, by (2) applied to differences.

For completeness, on the lattice $U=Xv$ satisfies
$$
 \|DU\|_2+r\|U\|_2\lesssim\|v\|_2,\qquad
 AU=f=rP^*v+r^2(\lambda M-b_*P^*P)U,\quad \|f\|_2\lesssim r\|v\|_2 .
$$
For $Y=(DX,rX)$ and sites $\mathcal S_u$ visiting width $u$ strips,
$$
 \|1_{\mathcal S_u}Y\|^2\lesssim u+r,\qquad
 \|Y(n,\cdot)\|_{\rm HS}^2\lesssim r^2. \tag{14}
$$
Apply (6) at $R\asymp1/r$ and use the overlap estimate from §2 in summing squares over strip centers. The bound for the gradient norm is
$C[(\sqrt u+R^{-1/2})\|DU\|_2+\sum_{s\le R}(s\sqrt u+\sqrt s)\|f\|_2]$.
For $ra$ telescope scalar averages on dyadic squares using Poincaré, giving the same bound with $r\|a\|_2,r\|da\|_2$ replacing $\|DU\|_2,\|f\|_2$ respectively. For the row estimate take unit input. Then $\|U\|_4\lesssim r^{-1/2}$ by $\|a\|_4^2\lesssim\|a\|_2\|da\|_2$ and the internal bound. This scalar inequality follows by bounding $|a|^2$ by the sum of its absolute differences along each coordinate line, multiplying and summing. The cutoff maps $\ell^2$ to $\ell^\infty$ at cost $O(r)$ by support area and to $\ell^4$ at cost $O(\sqrt r)$. Thus $\|f\|_4\lesssim r^{3/2}$. In (6) the source sum is $\lesssim\sqrt R\|f\|_4$, giving $\|DU\|_\infty\lesssim r$. The mean on a square of radius $R$ and this gradient bound give $\|a\|_\infty\lesssim1$. The finite number of row components proves (14).

Under a phase displacement $h$, $W'-W=-b_*X'^*(L'-L)X$. This is a bounded finite-range pairing of the two $Y$'s restricted to strips of width $O(|h|)$ on both sides, including translates to account for offsets. Use (14) on one factor and the squared tracial $L^2$ norm $\mathcal T(Y^*1_{\mathcal S}Y)\lesssim r^2|h|$ on the other, obtained by cycling and integrating the row bound. Hence
$$
 \int\sum_{l\ne0}|e^{2\pi i l\cdot h}-1|^2 |b_l(z)|^2\,\frac{dk}{(2\pi)^2}
 =\mathcal T((W'-W)^*(W'-W))\lesssim (|h|+r)r^2|h|.
$$
Translation conjugates fibers by phase translation, giving the equality. Average on the disk of radius $r/J_0$ and change variables. This gives $\int\sum_{\rm shell}|b_l|^2 dz\lesssim r^2/J_0$. Periodize the zero-extended column on a fixed larger $z$ square. By the derivative bound after (12), its vector Fourier coefficients have norm $\lesssim\exp(-c\sqrt{|j|})$, by integrating by parts $\lfloor c'\sqrt{|j|}\rfloor$ times in a largest coordinate. Retain frequencies through $C(1+\log(J_0/r))^2$ so the squared sum-of-norms tail is at most $r^2/J_0$. Cauchy–Schwarz and Parseval on the retained terms prove (13). In particular $\sup_{l\ne0}B_l\lesssim r\Lambda^2$, and interpolation with bounded derivatives of order 10 gives $\sup_l\|\nabla b_l\|_\infty\lesssim r^{9/10}\Lambda^2$ (use a finite difference formula with step $r^{1/10}$ and ninth-degree exactness).

## 7. Circle intersections and the two-mode integral

Put $d(z)=|z|^2-\lambda$ (from here $d(z)$ denotes this scalar), $d'=d(z+t)$, $T=|t|$ and $D_0=T^2/4-\lambda$. All planar areas below use $dz$. For $0<u\le v$ bounded and $t$ bounded,
$$
 |\{|d|\le u,\ |d'|\le v\}|\lesssim
 \begin{cases}
 u\min(1,v/T), &0<T<1,\\
 u\sqrt v,&T\ge1 .
 \end{cases} \tag{15}
$$
In the second case if $|D_0|\ge S_0$ and $v\le c S_0$ with $c$ sufficiently small, the bound improves to $Cuv/\sqrt{S_0}$ for $0<S_0\le1$. Indeed on a circle of squared radius $\lambda+O(u)$ the other condition confines the directional cosine to an interval of length $O(v/T)$ centered within $O(v/T)$ of $-T/(2\sqrt\lambda)$. For $T<1$ and $v/T$ small this stays away from the endpoints. For $T\ge1$ use the square-root bound for inverse cosine, or the derivative bound away from the endpoint by $\gtrsim S_0$ in the improved case (or the intersection is empty). Integrate in squared radius. Large $v$ uses the one-annulus area bound. Interchanging the points is allowed.

Here are details for the more delicate nearly antipodal case. Write $z=-t/2+x\,t/T+y\,t^\perp/T$. A real nonnegative coupling magnitude $b$ between the two momenta gives eigenvalues
$$
 D_0+y^2+x^2\ \pm \sqrt{T^2x^2+b^2}. \tag{16}
$$
The uncoupled pair has $b=0$. For $1\le T\le3$, define
$$
 \mathcal P_T(D_0,b)=2\int_{\mathbb R}\sum_{\epsilon=\pm1}
 \left[\sqrt{(\epsilon\sqrt{T^2x^2+b^2}-D_0)_+}
       -\sqrt{(\epsilon T|x|-D_0)_+}\right]\,dx. \tag{17}
$$
This is the change in negative count integrated over the plane after omitting $x^2$ in (16). In particular it is $b^{3/2}\mathcal P_1(D_0/b,1)/T$ for $b>0$, and zero for $b=0$. We use:

* $|\mathcal P_T(D_0,b)|\lesssim b^{3/2}$. If $|D_0|\ge R\gg b$, the bound is $C b^2(1+\log(|D_0|/b))/\sqrt{|D_0|}$.
* Changing either $D_0$ or $b$ by at most $h>0$ changes the profile by at most
$$
 C h\sqrt{b_{\max}}\,[1+\log_+(b_{\max}/h)], \tag{18}
$$
where $b_{\max}$ is the larger coupling and $\log_+ a=\max(0,\log a)$, with zero bound when both couplings vanish.
* In the lens $|d|,|d'|\le S_0$, for $|D_0|\le S_0\ll1$ and $0\le b\ll S_0$, the change of the actual integrated count (16) from the uncoupled one equals (17) up to
$$
 O\big(b^{5/3}+b^2/\sqrt{S_0}\big). \tag{19}
$$
In the lens the area where $dd'$ is between $(1-\epsilon)b^2$ and $(1+\epsilon)b^2$ is $\lesssim \epsilon b^{3/2}(1+|\log\epsilon|)$ for $0<\epsilon<1/2$.

**Proof of the integral estimates.** We include details to account for the possible saddle singularity. Let $f(q)=\sqrt{q_+}$. If a monotone argument on a length $X$ interval has absolute derivative comparable to $a>0$, changing it by at most $v$ costs at most $C v\sqrt{X/a}$ in the integral of the absolute difference, and always at most $X\sqrt v$. For the first estimate sandwich by shifts $\pm v$, integrate $f'(q)=1_{q>0}/(2\sqrt q)$ and change variables, using its integral bound on any interval of length $O(aX)$.

On $|x|\asymp X\gtrsim b$, changing from zero coupling shifts each argument by $O(b^2/X)$, with original derivative bounded away from zero. This holds also with $-x^2$ included when $|x|$ is sufficiently small. Thus the absolute difference after $y$ integration costs $O(b^2/\sqrt X)$ per dyadic interval, including the integral of the absolute difference of the corresponding indicators for each sign. On $|x|\lesssim b$ use $O(\sqrt b)$ pointwise after $y$ integration. This proves convergence and the first bound. For large detuning, restrict first to $|x|\le c|D_0|$. Here arguments of (17) stay away from zero and the cost is bounded by integrating $C\min(b,b^2/|x|)/\sqrt{|D_0|}$. Use the dyadic tail outside.

For a coupling change, put $B=b_{\max}>0$. If $h\gtrsim B$ the size estimate suffices. Otherwise on $X\gtrsim B$ the argument shift is $O(Bh/X)$, giving total cost $O(h\sqrt B)$. On $X\le B$ use the argument with coupling $B$, whose absolute derivative is comparable to $X/B$ there, also with $-x^2$ included for small $B$. Each dyadic cost is at most $C\min(X\sqrt h,h\sqrt B)$. Summation gives (18). With $-x^2$ included this proves the last area assertion as well: increase the coupling from $b\sqrt{1-\epsilon}$ to $b\sqrt{1+\epsilon}$ and count each eigenvalue crossing separately. The determinant changes sign in exactly that layer up to null curves. The lens is within $|x|\lesssim S_0$.

For a detuning change use the same small-$X$ estimates, including the zero-coupling argument (derivative $T$). For $|x|>B$ differentiate the **difference** in (17) in detuning, integrating absolute values of the derivative difference before integrating in the detuning parameter. The two arguments differ by at most $CB$ and both have derivatives bounded above and away from zero on each half. Where either is within $2CB$ of zero the integral of both absolute derivatives of $f$ is $O(\sqrt B)$. Else the positive side costs the integral of $CB q^{-3/2}$ from $CB$ upwards, also $O(\sqrt B)$, and the negative side contributes zero. Absolute continuity of $f$ on bounded intervals and integration of these bounds justify the argument.

Finally the change of count is supported on $0\le dd'\le b^2$. In a fixed small strip $|x|\le c$ but outside the lens this forces $|x|\gtrsim S_0$, since $|d-d'|=2T|x|$. The dyadic tail thus pays $O(b^2/\sqrt{S_0})$ to extend (16)'s correction to that strip. Compare it there to (17). For $|x|\le b$ dropping $x^2$ costs $O(b^2)$ by the square-root bound. On $b\le |x|\le b^{2/3}$ the argument estimate with shift $O(X^2)$ costs $O(X^{5/2})$ per dyadic interval for each term. Beyond $b^{2/3}$ use the dyadic correction tails for both formulas, including the infinite tail of (17). This proves (19), also trivially at $b=0$.

## 8. A reference operator with disjoint pairs

For fixed $r$ use the parameters
$$
 K=r^{-5/16},\quad S_0=c_1 K^{-2},\quad
 \tau=r^{1/16},\quad \eta=r^{25/16}, \tag{20}
$$
where $c_1>0$ is sufficiently small. Call shells $J_0\le K$ low. On $|z|\le 2Z_0$ multiply $I-W$ on both sides by the scalar diagonal
$g(z)=(|z|^2-\lambda+(b_*/m)\chi^2)^{1/2}$,
extended by one off that disk. It is bounded and bounded away from zero. Outside the disk there are only positive identity rows, which we omit. The new diagonal is $d(z)+O(r^2\Lambda)$ by (12). Its entry from $z$ to $z+t_l$ is $c_l(z)=-g(z)g(z+t_l)b_l(z)$, with
$|c_l|\lesssim B_l$. There is no wrapping ambiguity on active pairs for sufficiently small $r$. Define
$$
 \beta_l=|c_l(-t_l/2)|\quad(1\le |t_l|\le3).
$$
It is the same for $-l$ by self-adjointness and covariance, and is uniformly Lipschitz in $\lambda$ by §5. Here and below these coefficients also depend on $r,\lambda$.

The reference operator has diagonal $d(z)$ and just the following off-diagonal entries. For low labels with $1\le T_l=|t_l|\le3$, $|D_l|=|T_l^2/4-\lambda|\le S_0$, keep the constant $c_l(-t_l/2)$ on the lens $|d|,|d'|\le S_0$, where $t=t_l$. These are disjoint pairs in every fiber. Indeed (16) at $b=0$ shows $|x|\lesssim S_0$, $|y|\lesssim\sqrt{S_0}$, hence $|2z+t_l|\lesssim\sqrt{S_0}$. Two candidates at the same point contradict separation (13) if $c_1$ is small. The reverse orientation gives the conjugate entry. These matrices are bounded measurable covariant families. At each low shell there are $O(J_0)$ candidate labels satisfying the detuning condition, by packing separated disks in an annulus of thickness $O(S_0+1/J_0)$.

We measure trace errors in units of planar area, dividing trace by
$\mathfrak j=m r^2/((2\pi)^2\sqrt{\det H})$.
The reference negative count in these units is
$$
 \pi\lambda+
 \frac12\sum_{\substack{\rm low,\ 1\le T_l\le3\\|D_l|\le S_0}}
 \mathcal P_{T_l}(D_l,\beta_l)
 +O(r^{25/16}\Lambda^6). \tag{21}
$$
Indeed paired contributions are counted by integrating the full two-dimensional matrix trace with half weight, since changing the root to the partner translates momentum and reverses the label. Uncoupled diagonal count is the disk area. Null curves of zero eigenvalues have area zero (the determinant is a nonzero polynomial). For the errors in (19) use
$$
 \sum_{\rm candidates\ in\ shell} B_l^p
 \lesssim r^p\Lambda^{2p}J_0^{1-p},\qquad 0<p\le2 , \tag{22}
$$
by (13) and the label count. Thus $\sum B_l^{5/3}\lesssim r^{5/3}\Lambda^{10/3}$ and $\sum B_l^2/\sqrt{S_0}\lesssim r^2 K\Lambda^4$. Both are within the error in (21).

## 9. Inertia error for the discarded couplings

Compare the actual count from (11) with (21). Discard the diagonal set $|d|<\eta$ of area $O(\eta)$. For shells $J_0>K$ with $T_l\ge1$ set
$$
 a_J=\frac{r}{\tau J_0}.
$$
If $a_J\ge\eta$, discard both endpoints precisely for the intersections satisfying **both** $|d|,|d'|\le a_J$ **and** $|D_l|\le C a_J$, with $C$ a fixed sufficiently large constant. Only $O(J_0)$ labels per shell meet this detuning condition by packing, since $a_J\lesssim1/J_0$. The total area of this second discard is at most
$$
 C\sum_{J_0>K} J_0 a_J^{3/2}
 \lesssim (r/\tau)^{3/2}K^{-1/2}=r^{25/16} \tag{23}
$$
by (15). This second removal leaves transverse intersections in place even when both endpoints are small. Compression costs at most the discarded trace for each operator.

On the remainder multiply both matrices by $|d|^{-1/2}$ on both sides. The normalized reference has isolated entries $\pm1$ and pairs with diagonals $\pm1$ and off-diagonal magnitude $\beta_l/\sqrt{|dd'|}$. Opposite signs give a gap of at least one from zero. For equal signs, absolute eigenvalues $\le 3\tau$ require $dd'$ between $(1-C\tau)\beta_l^2$ and $(1+C\tau)\beta_l^2$ for small $r$. By §7 and (22) their trace in area units is $O(\tau r^{3/2}\Lambda^4)$. Compression can turn a pair into isolated entries without introducing any additional small eigenvalues.

The normalized diagonal error is $O(r^2\Lambda/\eta)=o(\tau)$. For the normalized off-diagonal difference $V$, the trace of $1_{(\tau,\infty)}(|V|)$ is at most $\mathcal T(V^*V)/\tau^2$. Away from that projection the quadratic error is at most $2\tau$ including the diagonal. Intersecting with the reference spaces below $-3\tau$ and above $3\tau$ therefore sandwiches both actual counts by the reference count up to the sum of the two exceptional traces. This uses §2 and does not assume the perturbation commutes with the reference.

It remains to bound $\mathcal T(V^*V)/(\mathfrak j\tau^2)$. It is the sum of integrals of the squared entry errors divided by $\tau^2|dd'|$ over surviving endpoints. Split $|d|,|d'|$ dyadically between $\eta$ and a fixed upper bound, writing $u\le v$ for the two scales, in either order. There are $O(\Lambda^2)$ scale pairs. The following bounds on area divided by $uv$ apply on each.

1. For $T_l<1$ the cost is $O(\min(J_0,\eta^{-1}))$ by (15). Using (13), after summing shells, scales and dividing by $\tau^2$, the result is $O(r^2\tau^{-2}\Lambda^7)$. For the infinite tail $J_0>\eta^{-1}$ sum the geometric factor $1/(\eta J_0)$ with its logarithms.
2. For $T_l\ge1$ in low shells outside the retained lenses the cost is $O(S_0^{-1/2})$. Indeed either $v\gtrsim S_0$ or $|D_l|>S_0$ and the improved part of (15) applies (labels $T_l>3$ are separated). This contributes $O(r^2\tau^{-2}K\Lambda^6)$.
3. For $T_l\ge1$ in high shells the cost is $O(a_J^{-1/2})$. When $a_J<\eta$ or $v\gtrsim a_J$ this follows directly. Otherwise the second discard or $|D_l|>C a_J$ gives the result. Thus the total is bounded by
$$
 C r^2\tau^{-2}\Lambda^2\sum_{J_0>K}
 \frac{(1+\log(J_0/r))^4}{J_0\sqrt{a_J}}
 \lesssim (r/\tau)^{3/2}K^{-1/2}\Lambda^6 .
$$
4. Inside a retained lens the squared error of freezing a coupling is $\lesssim r^{9/5}\Lambda^4 |z+t_l/2|^2$ by (13) and the derivative estimate. The position factor is at most $C(v+|D_l|)$ since $(d+d')/2=|z+t_l/2|^2+D_l$. After multiplying by the area bound divided by $uv$ the resulting position and area factor is $O(\sqrt{S_0})$. Use (15) directly when $v\gtrsim |D_l|$ and its improved version with scale $|D_l|$ otherwise. There are $O(K)$ labels and $K\sqrt{S_0}=O(1)$. The cost is $O(r^{9/5}\tau^{-2}\Lambda^6)$.

The three leading costs explain the choice of parameters. For $K=r^{-k}$ and $\tau=r^t$, the powers before logs from the small eigenvalues of pairs, the low-shell intersections and the high-shell terms are respectively
$$
 3/2+t,\qquad 2-k-2t,\qquad (3/2)(1-t)+k/2.
$$
Equating the three gives $k=5/16$, $t=1/16$ and the common power $25/16$. The diagonal deletion takes this same power, leaving $2-25/16>1/16$ for absorption of its normalized error.

By (20) each of these bounds is $O(r^{25/16}\Lambda^6)$, absorbing the extra log in case 1 by the strict power margin. Combining (11), (21) and the comparison, and dividing by $m$, proves the expansion
$$
 \boxed{\displaystyle N(\lambda r^2)=
 \frac{r^2}{(2\pi)^2\sqrt{\det H}}
 \left(\pi\lambda+
 \frac12\sum_{\substack{\rm low,\ 1\le T_l\le3\\ |D_l|\le S_0}}
 \mathcal P_{T_l}(D_l,\beta_l)\right)
 +O(r^{57/16}\Lambda^6).} \tag{24}
$$
It holds separately for either endpoint convention. The sum uses entries of the coercive inverse defined in (10). We need no nonvanishing assumption on them.

## 10. Short intervals

By (22) and §7 the sum in (24) is $O(r^{3/2}\Lambda^3)$. This proves the first line of (1) with $c_*=1/(4\pi\sqrt{\det H})$.

To compare two values of $\lambda$ keep $r$ fixed. Include in both sums the union of their candidate sets. The newly inserted terms have $|D_l|>S_0$ at that endpoint. By the detuned bound after (17) their total is $O(r^2 K\Lambda^5)$ using (13). Indeed for $\beta_l\ge r^4$ the logarithm costs $O(\Lambda)$ and for smaller values use $\beta_l^2(1+|\log\beta_l|)\lesssim r^7$ and $O(K)$ labels. Formula (22) still holds on the union at either energy by its cardinality and (13).

Let $\delta$ be the absolute change of $\lambda$. Both detuning and coupling vary by at most $C\delta$. By (18), with $h$ there taken as $C\max(\delta,\eta)$, the variation of the sum on this union is at most
$$
 C(\delta+\eta)\Lambda\sum_{\rm union}\sqrt{\max(\beta_l^{\rm old},\beta_l^{\rm new})}
 \lesssim (\delta+\eta)\Lambda^2 r^{1/2}K^{1/2}
 \lesssim \delta r^{1/4}+\eta .
$$
The last step uses $1/2-5/32=11/32>1/4$. Apply (24) at $1$ and $1+h/E$ to obtain (1). In particular the theorem bounds the full two-point oscillation including possible atoms, down to a specified resolution. Its additive term at a fixed positive $E$ does not vanish with $h$.

## 11. What can be said here at the upper edge

Let $E_+=\sup\sigma(\Delta)$. The following complementary estimates are included to separate the two edge questions. They use general principles, and we do not claim them as the main advance.

For small $s>0$,
$$
 \nu((E_+-s,E_+])\gtrsim s. \tag{25}
$$
Indeed take a finitely supported unit vector with Rayleigh quotient above $E_+-s/4$. Multiply at the tile marks by translates of a real smooth compactly supported bump scaled to radius $R$ with planar $L^2$ norm one. Integrating the squared norms over translates gives one. The integrated energy changes by at most $C R^{-2}$, since on each edge the error is the real product of endpoint amplitudes times the integral of the squared difference of the two bump translates. This integral is at most the squared edge length times the squared gradient norm of the bump, and degrees are bounded. Take $R=C'/\sqrt s$ large enough to obtain a localized vector of quotient above $E_+-s/2$. Its patch including a neighbor layer repeats in every disk of radius $C''R$ by linear repetitivity. Place mutually nonadjacent copies at density $\gtrsim R^{-2}$ in large disks. Their span has the same strict lower Rayleigh bound for the compressed graph. Min-max and weak convergence on the closed interval $[E_+-s/2,E_+]$ give (25), using principal compressions, whose normalized polynomial traces have the same limit.

For any closed interval $I$ of length $0<s<1$, put $a_I=\sup_{x\in I}\nu(\{x\})$. Then
$$
 \nu(I)(\nu(I)-a_I)\le \frac{\log B}{\log(B/s)}
 \qquad (B>1\ \text{a common upper spectral bound}). \tag{26}
$$
For finite principal compressions the monic integer characteristic polynomial factors over the integers into the product of the square-free layers consisting of roots of multiplicity at least $j$, one layer for each $j$. Each layer has nonzero integer discriminant. For two different layers, one divides the other. The product of absolute differences between their roots excluding equal roots is at least one, by the smaller layer's absolute discriminant times the absolute resultant with the quotient, both nonzero integers. Multiplication over ordered layer pairs shows that the double integral of $\log(B/|x-y|)$ off the diagonal for the empirical measure is at most $\log B$. Give the kernel value zero on the diagonal. It is nonnegative and lower semicontinuous on $[0,B]^2$, so the bound passes to the weak product limit. Restrict to $I^2$ and use $\sum_{x\in I}\nu(\{x\})^2\le a_I\nu(I)$. This proves (26). In particular the mass in excess of a largest atom is $O(1/\sqrt{\log(B/s)})$, which supplies no positive power modulus.

At the upper edge (25) is a lower bound on mass, and (26) leaves the largest atom uncontrolled. At the lower edge we obtain a derivative at zero and a linear bound between points on the indicated scales. At neither edge do we rule out arbitrarily close distinct endpoints violating every proposed power bound. No conclusion about existence or absence of such violations follows from the verifier.

## 12. A finer resolution for most starting energies

Here is another consequence of the weighted comparison. This one does not require estimating the two-mode profile. For any sufficiently small scale $E$ and $0<\epsilon\le1$, $0<H_0\le E/32$, the fraction by Lebesgue length of starting energies $a\in[15E/16,17E/16]$ for which **some** $H_0\le |h|\le E/32$ or either endpoint convention violates
$$
 |N(a+h)-N(a)-c_*h|\le \epsilon |h|
$$
is at most
$$
 C\epsilon^{-3}\left(\frac{E^2 L(E)^8}{H_0}\right)^2. \tag{27}
$$
For example $H_0=E^2 L(E)^{11}$, $\epsilon=1/L(E)$ gives exceptional fraction $O(L(E)^{-3})$. Along $E=2^{-j}$ this means that for almost every fixed relative starting point in $[15/16,17/16]$ the estimate holds for every allowed shift for all sufficiently large $j$, by summability. For $H_0$ above the uniform resolution one can instead use (1).

**Proof.** Put $E=r^2$ as before. We need (13) with the supremum taken also over $\lambda\in[7/8,9/8]$. This costs just two more log powers. Indeed the coercivity, strip estimates and derivative bounds of §§5–6 hold on $[3/4,5/4]$ by the same choice of sufficiently large $Z_0$. The derivative proof applies to mixed $z,\lambda$ derivatives since $\lambda$ occurs linearly in $L$ with bounded relative form. Multiply by a cutoff in $\lambda$ of the same derivative class supported in this larger interval and equal to one on the smaller. Integrate the pre-supremum squared bound of §6 in $\lambda$, then use the three-dimensional Fourier argument there. The number of frequencies retained now costs $C(1+\log(J_0/r))^6$. Thus with $\widetilde B_l=\sup_{\lambda,z}|b_l(z)|$ on the smaller parameter interval,
$$
 \sum_{\rm shell}\widetilde B_l^2\lesssim
 r^2 J_0^{-1}(1+\log(J_0/r))^6 .
$$

Use the diagonal alone as reference in §9. Delete $|d|\le r^2\Lambda^2$ and weight the rest by $|d|^{-1/2}$ on both sides. The normalized diagonal error is $o(1)$ by (12). The reference gap is one, so a fixed threshold $1/2$ suffices for the normalized off-diagonal error. Define
$F(\lambda)=r^{-2}N(\lambda r^2)-c_*\lambda$.
For $T_l<1$ the contribution to $|F|$ is $O(r^2\Lambda^7)$ by case 1 of §9 using the original (13) at the chosen $\lambda$. For $T_l\ge1$ use (15) with the actual detuning $|D_l|$ on scales $v\ll |D_l|$, and the square-root bound on the rest. The cost per size pair is $O(|D_l|^{-1/2})$ on the bounded active range, interpreting a zero denominator as infinity. Therefore for either convention,
$$
 |F(\lambda)|\lesssim r^2\Lambda^7+
 \Lambda^2\sum_{1\le T_l\le4Z_0}
 \widetilde B_l^2 |\lambda-T_l^2/4|^{-1/2}.
$$
For any measurable subset $A_0$ of the parameter interval the integral of a translated inverse square root over it is at most $C|A_0|^{1/2}$ by rearrangement around the singularity. The shell sum is geometric. Thus
$$
 \int_{A_0}|F|\lesssim r^2\Lambda^8 |A_0|^{1/2},\qquad
 |\{|F|>s\}|\lesssim (r^2\Lambda^8/s)^2. \tag{28}
$$

For clarity on the quantifier over shifts, group the rescaled lengths $|h|/E$ in bins $[b,2b]$ with $b=2^j H_0/E\le1/32$. A violation forces $|F|>\epsilon b/2$ at the starting parameter or within $2b$ of it. Monotonicity of $N$ implies $|F|>\epsilon b/4$ throughout an interval of length $c\epsilon b$ to the right for a positive error or to the left for a negative error, with $c$ sufficiently small depending on $c_*$. This is true starting from either one-sided value, ignoring the point itself. The interval fits in $[7/8,9/8]$ by the margins and is within $3b$ of the start. Integrate the indicator of the latter superlevel set over these $3b$ neighborhoods and then over starts. Fubini and (28) bound the bad length in this bin by $C\epsilon^{-1}(r^2\Lambda^8/(\epsilon b))^2$. Summing the geometric series gives (27). The same argument bounds outer measure by measurable supersets if the starts are defined via arbitrary witnesses.

This almost-everywhere statement varies the energy as the scale decreases. It does not control all arbitrarily short shifts at any fixed positive energy.

