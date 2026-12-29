# Small gaps at the acoustic edge of the Penrose boat–star Laplacian

**Partial Result for PC-7501 (PC-007501)**

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## 1. Result and method

Let $\Delta$ act on square-summable functions of the tiles of the full-plane Penrose P1 substitution tiling by boats, stars, diamonds and three decorated pentagons. We take $(\Delta f)(x)=\sum_{y\sim x}(f(x)-f(y))$, counting each distinct neighbor sharing an edge once. The question asks for intervals of positive length in the spectrum starting at zero and ending at its maximum. Below, $D$ denotes a reference gradient and $A$ an energy operator in new coordinates. Write $\Sigma=\sigma(\Delta)$ and let $N$ be the integrated density of states (IDS), normalized per tile, counting through the indicated energy.

**Theorem.** There are constants $C,E_0>0$ and a positive definite real $2\times 2$ matrix $H$ defined below such that for $0<E<E_0$,

$$
 \boxed{\operatorname{dist}(E,\Sigma)
 \ \le\ C E^{7/4}(1+|\log E|)^{5/2}},\qquad
 N(E)=\frac{E}{4\pi\sqrt{\det H}}+O(E^{3/2}).
 \tag{1}
$$

In particular every open interval disjoint from $\Sigma$ in $[0,t]$ has length at most $C' t^{7/4}(1+|\log t|)^{5/2}$ for small $t$. Apply (1) to its midpoint and use eventual monotonicity.

**Short-interval theorem.** Uniformly for $|h|\le E/8$, with either inclusion convention at each endpoint,

$$
 N(E+h)-N(E)=\frac{h}{4\pi\sqrt{\det H}}+
 O\!\left(E^{1/4}|h|+E^{7/4}(1+|\log E|)^4\right).
$$

Thus any jump has size at most $C E^{7/4}(1+|\log E|)^4$. The proof is in §9.

These estimates leave open the existence of arbitrarily small gaps at zero and the question at the upper edge. The problem is [Question 8.2 of the source paper](https://arxiv.org/abs/2209.01443). The related [PC-7500 submission, issue 14181](https://github.com/OpenRSI-Foundation/physics-commons/issues/14181) reports a linear IDS asymptotic with remainder $O(E^{3/2})$ and gap and atom bounds of that order. We derive the counting estimate independently below. The new claims are the smaller gap bound and the short-interval theorem, including its smaller atom bound.

**Idea.** We work on the infinite graph. A coarse cell contains a variable number of tiles. Keeping their internal differences makes the energy uniformly comparable to a square-lattice gradient plus a positive local term. The coefficient functions on a two-torus have jumps along line segments. We first obtain a large-scale gradient estimate, using only a small positive power of corrector approximation. This controls the energy in the narrow strips where a phase change affects the graph.

At energy $r^2$ we add a smooth low-frequency penalty and invert. Its removal amounts to testing for the spectral value one of a bounded operator. In the momentum representation the diagonal has a nearly elliptical level curve. The other entries have operator norm $O(r)$ collectively, with a stronger square-sum estimate at large phase frequencies. We discard small arcs of the curve, then make **one** correction in the remaining directions. Averaging the error in angle gives the extra power in (1). For counting, we instead integrate the projection error over the entire annulus, including the crossing directions.

All constants below are uniform in sufficiently small $r$ and in regular phases, unless qualified by almost everywhere. The constants are existential. No numerical estimate of $E_0$ is needed.

## 2. A lattice of cells

### 2.1. Geometry used

We use two classical facts about Penrose tilings.

* The dual of a regular pentagrid with shifts summing to zero is a Penrose rhomb tiling, in the common local isomorphism class. See [the pentagrid construction, parts I and II](https://research.tue.nl/en/publications/algebraic-theory-of-penroses-non-periodic-tilings-of-the-plane-i-/), in particular the mesh labels and dualization in part I.
* The P1 boat–star tiling, after a fixed choice of scale and orientation, is locally derivable from the rhomb tiling. See [the source, §1 and Definition 3.1](https://arxiv.org/pdf/2209.01443), [the P1 entry](https://tilings.math.uni-bielefeld.de/substitution/penrose-pentagon-boat-star/) and [the Penrose local derivability class](https://tilings.math.uni-bielefeld.de/glossary/mld-class-penrose/). Decorations used only for substitution may be forgotten.

Only finite-radius derivation and the common finite patch language are used. Equality of the full-plane spectra follows by transferring finitely supported approximate eigenvectors with one extra neighbor layer in both directions. Such vectors suffice by bounded self-adjointness and density. Thus it suffices to work with regular pentagrids. No equivalence between the **operators** of the different tilings is assumed.

Let $v_j$ be the unit vectors at angles $2\pi j/5$, and $\alpha=(\sqrt5-1)/2$. Use coordinates $u=(v_0\cdot y,v_1\cdot y)$ in the grid plane. The five grid functions are $v_j\cdot y+\gamma_j$, with

$$
 (\gamma_0,\ldots,\gamma_4)=(0,0,\theta_2,-\theta_2-\theta_4,\theta_4).
$$

The last three linear parts are $-u_0+\alpha u_1,-\alpha(u_0+u_1),\alpha u_0-u_1$. The lines are the integer levels. Triple intersections are excluded, with exceptional set of measure zero in $\theta=(\theta_2,\theta_4)\in\mathbb T^2=\mathbb R^2/\mathbb Z^2$ (the exceptional set is a countable union of lines). A mesh has dual vertex $\sum_j\lceil v_j\cdot y+\gamma_j\rceil v_j$ for $y$ inside it. This differs by a bounded vector from

$$
 t_\gamma(y)=(5/2)y+\sum_j\gamma_j v_j
$$

by the tight-frame identity for the five directions.

Use the images by $t_\gamma$ of the half-open $u$-squares $L(n+[0,1)^2)$, $n\in\mathbb Z^2$, for a fixed sufficiently large integer $L$. Each P1 tile gets one fixed interior mark relative to its oriented shape and belongs to the cell of its mark. Each cell contains between 1 and $J<\infty$ tiles by bounded diameters and a positive lower area bound. Order the marks lexicographically. In these coordinates the phase at cell $n$ is

$$
 T_n\theta=\theta+\beta(n_2,n_1)\pmod1,\qquad \beta=L\alpha,
 \tag{2}
$$

where the first and second cell indices correspond to $u_0,u_1$. Indeed, recentering adds the five linear parts at the cell corner to the shifts. Removing integers of sum zero merely translates the dual and its frame together.

All cell counts, site indices and edges incident on a given cell are piecewise constant on a **finite polygonal partition** of its phase torus. To see this, the dual vertex bound and the fixed derivation radius restrict the inspection to a bounded grid region, hence finitely many grid lines and labels. Their order and incidences are obtained by affine comparisons of intersections. Relative to a labeled vertex, the local rhomb patch takes finitely many values, and so does its derived marked patch. Within each case the positions relative to the cell frame are affine functions of phase. Further linear cuts suffice for cell membership and ordering. This argument also works across the seams of a phase square by cutting there. We may omit a null set and all its lattice translates.

Edges span bounded cell distances. Any two sites in the same or neighboring cells are linked by a uniformly bounded edge path in a fixed enlargement. Join interior points by a bounded polygonal arc avoiding vertices and transverse to sides. All the tiles visited lie in a bounded region and their count is bounded by area. Erase loops. This works for nonconvex tiles and repeated contacts.

### 2.2. Energy and mass

Use $U=(a,b)$ with one scalar $a$ and $J-1$ differences $b$ per cell. Actual values are $a$ at the first site and $a+b_j$ at the others. On each unused slot put the independent value $b_j$ with energy and mass $|b_j|^2$. These dummies add only energy 1 to the possible spectral values. Denote the invertible site map by $S$, the mass by $M=S^*S$ and the pulled-back energy operator by $A=S^*(\Delta\oplus I)S$. All site maps and inverses are uniformly bounded. Write

$$
 d_j a(n)=a(n+e_j)-a(n),\quad DU=(d_1 a,d_2 a,b),\quad
 A=D^*B D,\qquad c\|DU\|^2\le (U,AU)\le C\|DU\|^2 .
 \tag{3}
$$

Here $B$ is real, self-adjoint, bounded, finite range, with polygonal coefficients as above. Expand each actual edge difference by a fixed coordinate path between its two cells and its endpoint differences, then take the sum of squares. This constructs $B$ and proves the upper bound. For the lower bound express each reference difference by the bounded paths above and use bounded overlap. The latter argument is local with a fixed boundary enlargement. $B$ need only be coercive on the indicated gradients. We suppress $\theta$ when harmless. Put $e=(1,0,\ldots,0)$ in site coordinates $(a,b)$ and

$$
 m=\int_{\mathbb T^2} e^*M(\theta)e\,d\theta ,
$$

the mean actual number of tiles per cell. Haar measure has mass one.

### 2.3. Arithmetic and sampling

Use angular momenta in $[-\pi,\pi)^2$, with opposite sides identified, and write
$\omega_l=2\pi\beta(l_2,l_1)\pmod {2\pi}$ for $l\in\mathbb Z^2$. For $l\ne0$,

$$
 |\omega_l|\ge c/|l| .
 \tag{4}
$$

Indeed for an integer $a\ne0$ and the nearest integer $p$ to $a\beta$, the norm of $La\alpha-p$ is the nonzero integer $p^2+Lap-(La)^2$, and the conjugate has size $O(|a|)$.

In any lattice square of side $s\ge1$ the number of orbit points in a width $h$ neighborhood of any fixed finite union of segments in phase space is at most

$$
 C(s^2h+s).
 \tag{5}
$$

The two coordinates are independent lists of points spaced at least $c/s$ by (4). Pack disks and enlarge the strips by $O(1/s)$.

We also use the following upper sampling estimate for nonnegative $F$ on a fixed polygonal partition. With $K$ bounding its sup norm and the Lipschitz constants on the pieces, its mean on such a square is at most $C\int F+CK/s$. Enclose the index square in one of Fibonacci side $q\asymp s$. Replace $\alpha$ in the successive steps, starting at the corner phase, by $F_{j-1}/F_j$ with $q=F_j$. The displaced points move by at most $C/q$ since $F_j\alpha-F_{j-1}=(-1)^{j-1}\alpha^j$. The rational grid has multiplicity at most $L^2$ on a translated $q$ by $q$ mesh, by coprimality. Compare each mesh value with the average on its mesh square, allowing the sup bound on the $O(q)$ squares near cuts. This proves the claim. Ordinary equidistribution on large squares follows also by geometric sums on characters and approximation of Riemann integrable functions.

## 3. Correctors with a preliminary power estimate

On the phase torus a lattice translate by $n$ acts by composition with $T_n$. Use the same letters for the resulting operators. We also use the twist $k$, which multiplies each such translate by $\exp(i k\cdot n)$, with subscript $k$ on the operators. The bounds (3) hold on this torus at every twist. For example, apply the lattice bounds to a large square truncation of $\exp(i k\cdot n)U(T_n\theta)$, integrate over phase and divide by the square's size. The boundary terms vanish. Equivalently the change of variables $U(n,\theta)\mapsto U(n,T_{-n}\theta)$ followed by lattice Fourier transformation gives exactly these fibers on the phase-averaged Hilbert space. The twist on $D$ affects only the two forward shifts.

Let $\mathcal P$ be the closure of the untwisted gradients in $L^2(\mathbb T^2;\mathbb C^{J+1})$, with projection $\Pi$. At character $l$ this allows arbitrary internal components and the span of
$d(\omega_l)=(\exp(i\omega_{l,j})-1)_{j=1,2}$
in the first two components (zero span at $l=0$). For $p\in\mathbb R^2$ write $\widehat p=(p,0)$ in gradient space. There is a unique minimizer

$$
 F_p=\widehat p+g_p,\quad g_p\in\mathcal P,\qquad
 q_p=B F_p,\quad \Pi q_p=0,\qquad
 p^t H p=\langle F_p,B F_p\rangle .
 \tag{6}
$$

This minimizes the displayed energy over $\widehat p+\mathcal P$. The fields are real and linear in $p$. The internal part of $q_p$ vanishes and its first two components have mean $Hp$ by polarization. Coercivity extends to $\widehat p+\mathcal P$ by using $a(n)=p\cdot n+a_0(T_n\theta)$ and $b(n)=b_0(T_n\theta)$ in the local path comparison, taking averages in phase over squares with the fixed enlargement, then passing to the closure. In particular $H>0$.

**Preliminary regularity.** For some $\sigma>0$, $F_p,q_p$ belong to the ordinary phase Sobolev space $H^\sigma$ with norm $\le C|p|$. Here are details that allow even discontinuous coefficients. Polygon indicators act boundedly on $H^{1/4}$. Indeed, for input $f_j$ in a dyadic Fourier shell of radius $2^j$ (including a bottom block), its squared mass on a width $h$ strip is at most $C\min(1,2^jh)\|f_j\|_2^2$. Slice in the coordinate more transverse to the line and apply the one-dimensional Fourier Cauchy–Schwarz inequality. A translate difference of the product by a polygon indicator, for displacement at most $2^{-k}$ with $k>j$, thus has norm at most $C2^{(j-k)/2}\|f_j\|_2$. This uses also the usual translate bound $C2^{j-k}$ on the input. Averaging squared differences over that displacement ball bounds the squared output norm in shell $k$, since the averaged character difference squared there is bounded below. For $k\le j$ use the trivial bound. After weighting by $2^{(k-j)/4}$ both bounds are summable in $k-j$, proving the assertion by sequence convolution.

Consequently $B$ is bounded on $H^{1/4}$, while $\Pi$ is a Fourier projection of norm at most one there. For sufficiently small $\eta>0$, $\Pi(I-\eta B)\Pi$ has $L^2$ norm strictly below one by (3). Interpolation on the weighted Fourier $\ell^2$ scale gives norm below one on some $H^\sigma$, $0<\sigma<1/4$. The Neumann series with right side $-\eta\Pi B\widehat p$ gives $g_p$ there, proving the assertion.

**Approximate affine solutions.** Write $Q_R(x)$ for a lattice square of radius $R$ in the sup norm, and use $\|\,\cdot\,\|_{\underline{2},Q}$ for root mean square. There exist $\nu>0$ and fields $V_{p,R}$ in site coordinates, with affine part $((n-x)\cdot p,0)$, and fields $q_{p,R}$ with $D^*q_{p,R}=0$, such that on $Q_{2R}(x)$

$$
 R^{-1}\|V_{p,R}-((n-x)\cdot p,0)\|_\infty+
 \|B D V_{p,R}-q_{p,R}\|_{\underline{2}}
 \le C |p|R^{-\nu},\qquad
 \|D V_{p,R}\|_{\underline{2}}+\|q_{p,R}\|_{\underline{2}}\le C|p|.
 \tag{7}
$$

Also $q_{p,R}$ converges weakly on the rescaled square to $(Hp,0)$, uniformly with respect to sequences of phases and centers.

In fact truncate $g_p,q_p$ to $|l|\le N=\lfloor R^{1/10}\rfloor$ and sample on the orbit. The first truncated field is a gradient, with scalar potential of mean zero obtained by division by $d(\omega_l)$ on its span. By (4) the site primitive has sup norm $O(N^2|p|)$ (sum by Cauchy–Schwarz). Add it to the affine part. The truncated flux is still divergence free. For $|p|=1$ the two truncated fields are $O(N)$ in sup norm with Lipschitz constants $O(N^2)$. The squared error in the flux relation has integral $O(N^{-2\sigma})$ and piecewise sup and Lipschitz bounds $O(N^3)$. The sampling estimate proves (7), for example with $\nu=\sigma/10$. It bounds the sampled norms in the same way. For weak convergence first keep a fixed number of modes, which converge weakly by (4) and geometric sums against boxes. The remaining tail above fixed radius $K$ has sampled mean square at most $C K^{-2\sigma}+C N^3/R$. This also proves the claim against general $L^2$ tests under piecewise constant rescaling.

## 4. A local gradient bound

We give the regularity argument because control at single sites, including sites on rare phase strips, matters for the exponent. We will use

$$
 |DU(x)|\le C\left(\|DU\|_{\underline{2},Q_R(x)}
       +\sum_{s} s\,\|f\|_{\underline{2},Q_s(x)}\right)
       \qquad (AU=f).
 \tag{8}
$$

Here $s$ runs over dyadic radii from 1 through $R$, including $R$ itself. Taking $R$ above a fixed constant suffices. Changing the radii by fixed factors inside $Q_R$ changes the bound only by a constant.

### 4.1. Interior compactness

If $AU=f+D^*h$ on $Q_R$, the interior energy bound for any fixed $0<\rho<1$ is

$$
 \|DU\|_{\underline{2},Q_{\rho R}}\le C_\rho
 \left(R^{-1}\|U-ce\|_{\underline{2},Q_R}
       +R\|f\|_{\underline{2},Q_R}+\|h\|_{\underline{2},Q_R}\right)
 \tag{9}
$$

for large $R$ and any scalar $c$. For clarity, take a cell cutoff $\zeta$ equal to one on a fixed enlargement of $Q_{\rho R}$, supported strictly inside $Q_R$, with differences $O(1/R)$. Test by $\zeta^2(U-ce)$. In actual values $w=S(U-ce)$ each edge gives, taking real parts,

$$
 \operatorname{Re}[(\bar w_i-\bar w_j)(\zeta_i^2 w_i-\zeta_j^2 w_j)]
 =|\zeta_i w_i-\zeta_j w_j|^2-(\zeta_i-\zeta_j)^2\operatorname{Re}(\bar w_i w_j).
$$

Dummies give the exact cutoff square. Use (3) on $\zeta(U-ce)$ and the product bound on $D(\zeta^2(U-ce))$ by $C(\|D(\zeta(U-ce))\|_2+R^{-1}\|U-ce\|_{2,Q_R})$ in norm. Absorption proves (9).

Suppose $R\to\infty$, $\|U\|_{\underline{2},Q_R}\le R$ and $R\|f\|_{\underline{2},Q_R}+\|h\|_{\underline{2},Q_R}\to0$. On compact subsquares, after extraction, the rescaled $U/R$ converges strongly in $L^2$ to $(u,0)$ with

$$
 \operatorname{div} H\nabla u=0 .
 \tag{10}
$$

Indeed (9) bounds the rescaled scalar gradients and forces $b/R\to0$. Interpolate the scalar linearly on the two triangles of each mesh square. Its $H^1$ bound gives compactness and its difference from the step function is $O(1/R)$ in local $L^2$. The weak limit of $d a$ is $\nabla u$. Let $j$ be the weak limit of the first two components of $J=B DU$. Its internal components tend to zero by the equation, and $\operatorname{div}j=0$ by scalar tests.

Here are details of the identification $j=H\nabla u$. For a smooth compactly supported rescaled test $\psi$, the averages of
$\psi[D V_{p,R}\cdot J - DU\cdot q_{p,R}]$
tend to zero. We work with real solutions, taking real and imaginary parts separately if needed. This follows from (7), symmetry and the $O(1/R)$ commutator of the finite-range $B$ with $\psi$. In the first product move the difference onto $\psi V_{p,R}$ and use the equation for $U$. The resulting source terms tend to zero by the hypotheses and (7), leaving in the limit $-\int(p\cdot y)\nabla\psi\cdot j$ with Lebesgue normalization on the rescaled box. In the second use $D^*q_{p,R}=0$ to obtain $-\int u\nabla\psi\cdot Hp$. In both products the extra term is a scalar site value at the forward neighbor times $d_i\psi$, and strong convergence also holds at that neighbor by the gradient bound. Integration by parts gives the claimed identification for both coordinate vectors. This proves (10).

### 4.2. Iterating the affine approximation

There are fixed $0<\tau<1/4,\ C_0,\varepsilon_0>0$ and $R_0$ with the following consequence. If $\|U\|_{\underline{2},Q_R}\le R$ and $R\|f\|_{\underline{2}}+\|h\|_{\underline{2}}\le\varepsilon_0$ on $Q_R$, $R\ge R_0$, then for some affine scalar $\ell$ of slope at most $C_0$,

$$
 (\tau R)^{-1}\|U-\ell e\|_{\underline{2},Q_{\tau R}}\le 1/4 .
 \tag{11}
$$

Indeed the unit-scale limits in (10) have bounded interior first and second derivatives by the constant-coefficient harmonic estimates (make a linear coordinate change). Choose $\tau$ so the first-order Taylor remainder divided by $\tau$ is below $1/8$. Failure along $R\to\infty$, source norms tending to zero, contradicts strong convergence. All squares here can be centered at any site.

For $AU=f$ start on $Q_{R/2}$ with a constant fit from discrete Poincaré applied to $a$ and the bound on $b$ by $DU$. Its normalized error is at most $C\|DU\|_{\underline{2},Q_R}$. At scale $s$ let the current affine fit have slope $p_s$, normalized error $E_s=s^{-1}\|U-\ell_s e\|_{\underline{2},Q_s}$. Subtract its intercept and $V_{p_s,s}$ centered at the same point. By (7) the new normalized error is at most $E_s+Cs^{-\nu}|p_s|$, and the divergence source has rms at most $Cs^{-\nu}|p_s|$. Apply (11) after division by
$E_s+C_1(s^{-\nu}|p_s|+s\|f\|_{\underline{2},Q_s})$
with $C_1$ large enough (the zero case is immediate). Restore the affine fit, using (7) again on $Q_{\tau s}$. This gives

$$
 E_{\tau s}\le E_s/4+C_2 z_s,\qquad
 |p_{\tau s}-p_s|\le C_2(E_s+z_s),\qquad
 z_s=s^{-\nu}|p_s|+s\|f\|_{\underline{2},Q_s}.
$$

Thus $|p_s|+K E_s$ with $K\ge 2C_2+1$ grows by a factor at most $1+C_Ks^{-\nu}$ plus $C_K s\|f\|_{\underline{2},Q_s}$. The product is bounded down to the fixed stopping scale since the radii decrease geometrically. Stop with a radius between $R_0$ and $R_0/\tau$, where the affine fit and rms bound control each center difference by a fixed factor. Enlarging radii to the nearest available dyadic sizes proves (8).

## 5. Phase regularity at the required scale

For almost every phase the stationary $F_p$ is an actual gradient on the lattice, allowing non-square-summable primitives. Its first two components are curl free by closure, so sum them along lattice paths, and use the internal components directly as $b$. The lifted equation is $D^* B F_p=0$ at all sites, by (6) and countability. Estimate (8) with $f=0$ implies

$$
 \|F_p\|_{L^\infty(\mathbb T^2)}\le C|p|.
$$

For instance the square averages of $|F_p|^2$ converge in $L^1$ to their mean by character approximation and (4). Take an almost everywhere converging subsequence.

Write $\delta_h$ for a phase translate minus identity. Translating (6) changes $B$ by a finite sum of shifts with coefficients supported in strips of area $O(|h|)$. The projection commutes with translation, so testing the difference of the equations with $\delta_h g_p\in\mathcal P$ gives by (3)

$$
 \|\delta_h g_p\|_2+\|\delta_h q_p\|_2\le C |p|\, |h|^{1/2}.
 \tag{12}
$$

The same bound with $|p|$ replaced by one holds for $M e$. In particular for any of $g_p,q_p$ with $|p|\le1$, or $M e$, denoted here by $Z$,

$$
 \sum_{|l|\ge K}|Z_l|^2\le C/K,\qquad
 \sum_{0<|\omega_l|\le s}|Z_l|^2\le C s,\qquad
 \sum_{|\omega_l|>s}|Z_l|^2/|\omega_l|^2\le C/s .
 \tag{13}
$$

Subscripts here are phase Fourier coefficients. Average (12) squared over the disk of radius $1/K$ and use Parseval (the averaged squared character difference is bounded below away from the origin). Then use (4) and dyadic summation for the other two bounds.

## 6. Testing spectrum by removing a low-frequency penalty

Set $E=r^2$, fix $b_*>2\|M\|+2m$ and put $z=H^{1/2}k/(\sqrt m\,r)$. Choose a real even cutoff $\chi(z)$ in $[0,1]$, one on $|z|\le Z_0$ and zero for $|z|\ge 2Z_0$, $Z_0\ge 6$ a sufficiently large fixed constant. Choose it of Gevrey order two, meaning derivative bounds $C^{j+1}(j!)^2$ at order $j$. For example, integrate and normalize the bump $\exp(-1/t-1/(1-t))$ on $(0,1)$, extended by zero, to make a descending cutoff in the affine rescaling of $|z|^2$ between the squared radii. The derivative bounds follow by Cauchy estimates on complex disks of radius a small constant times $\min(t,1-t)$, using $\sup_{x>0} x^j e^{-cx}\le C^j j!$, and composition with the quadratic on a compact set.

Write $P$ for the scalar Fourier multiplier $\chi(z)$ applied to the first coordinate $a$ of $U$. It depends on $r$, with support inside the momentum square for small $r$. Define

$$
 L_r=A-r^2M+b_*r^2 P^*P,\quad X=r L_r^{-1}P^*,\qquad
 W=b_*r^2 P L_r^{-1}P^* .
 \tag{14}
$$

Then

$$
 c\|U\|_r^2\le (U,L_r U)\le C\|U\|_r^2,\qquad
 \|U\|_r^2=\|DU\|_2^2+r^2\|U\|_2^2 .
 \tag{15}
$$

Indeed (3) absorbs the internal mass and the scalar mass outside the inner ellipse for sufficiently large $Z_0$, since $|d(k)|\ge c|k|$ in the momentum square. Inside, the penalty suffices. This proof applies also in the phase fibers, where $P_k$ uses the multiplier evaluated at $k+\omega_l$ on mode $l$.

If the distance from $r^2$ to the physical spectrum is $d>0$, then on the phase-averaged lattice space

$$
 (I-W)^{-1}=I+b_*r^2 P(A-r^2 M)^{-1}P^*,\qquad
 \|(I-W)^{-1}\|\le 1+Cr^2/d .
 \tag{16}
$$

This follows by multiplication and the site map $S$ (the added energy 1 is harmless). The same bound applies on every momentum fiber by continuity at fixed $r$ of $W(k)$ in operator norm and the lower bound on $I-W$ almost everywhere. In particular a unit test vector with residual $\epsilon<1/2$ in a single fiber implies $d\le C r^2\epsilon$.

### 6.1. Diagonal approximation

In a momentum fiber use phase character indices and put $w(k)=W(k)_{00}$, a scalar. We claim uniformly on the cutoff support that

$$
 w(k)=\frac{b_*\chi(z)^2}{m(|z|^2-1)+b_*\chi(z)^2}+O(r).
 \tag{17}
$$

Outside the support $w=0$. All diagonal entries are $w(k+\omega_l)$ by shifting character indices.

To prove (17) take the corrector in (6) with $p=k$, thus of size $O(r)$. In its first two components retain frequencies $|\omega_l|>r$ and integrate them by division by $d(\omega_l)$ on its span. Use this scalar primitive of mean zero together with **all** the internal components of $g_k$ as a site field $V$. Here $g_k$ denotes the real untwisted corrector for the slope $k$. By (13),

$$
 \|V\|_2\le C\sqrt r,\qquad
 \|D V-g_k\|_2\le C r^{3/2}.
$$

With $U=e+iV$ on the phase torus, where $e$ is constant, the twisted gradient satisfies

$$
 D_k U=i F_k+R,\qquad \|R\|_2\le Cr^{3/2},\qquad
 R=i(DV-g_k)+(D_k e-i\widehat k)+i(D_k-D)V.
$$

For the energy we need the sharper fact that the omitted term $i(DV-g_k)$ pairs to zero with $i q_k$ by (6). The remaining imaginary part after subtracting that term is $O(r^3+r^2\|V\|_2)$, by the sine and cosine expansions and reality of $V$. Also $B_k-B$ is $O(r)$ in norm. Thus

$$
 (U,L_{r,k}U)=p_0+O(r^3),\qquad
 p_0=k^t H k+r^2(b_*\chi(z)^2-m).
 \tag{18}
$$

In the mass the cross term vanishes by reality, and in the penalty it vanishes by the mean-zero scalar primitive. Here $L_{r,k}$ denotes the twist of (14).

For any test $Y$ with mean-zero scalar component and $\|Y\|_{r,k}\le1$ we have

$$
 |\langle Y,L_{r,k} U\rangle|\le C r^{3/2}.
 \tag{19}
$$

In fact $B_k D_k U=i q_k+O_{L^2}(r^{3/2})$. In the pairing with $q_k$ subtract $D Y$ by (6), leaving a forward shift of the scalar test times factors $O(r)$. Its pairing with $q_k$ before those factors is $O(\sqrt r)$ by (13) with slope of size $O(r)$, since

$$
 \sum_l(r^2+|\omega_l|^2)|Y_{a,l}|^2\le C,\qquad Y_{a,0}=0
$$

by $|k|\le Cr$. Explicitly the weighted dual squared sum for the nonconstant flux is at most $C r^2/r$. For $M e$ the analogous squared sum is at most $C/r$, and the internal test is bounded in $L^2$. The mass factor $r^2$ gives (19). The penalty on $e$ pairs to zero and all terms from $r^2 V$ cost at most $C r\|V\|_2$.

The minimum of the quadratic form with mean scalar component equal to one is $\langle e,L_{r,k}^{-1}e\rangle^{-1}$. Equations (15) and (19) show that optimizing the trial (18) can lower its energy by at most $C r^3$, by completing the square. Since $p_0\ge c r^2$, (17) follows.

### 6.2. Smoothness in rescaled momentum

On bounded $z$-sets the entire column $W(k)_{\cdot 0}$ has derivatives of order $j$ in $z$ of $\ell^2$ norm at most $C^{j+1}(j!)^2$, uniformly in $r$. Indeed, at any base point fix the energy norm in (15). A positive-order derivative of $D_k$ costs at most $C^j r$ from site $L^2$ to gradient $L^2$, hence at most $C^j$ from that energy norm. Derivatives of $B_k$ cost $C^{j+1}$ and those of $rP_k$ cost $C^{j+1}(j!)^2$ from the energy norm. Thus the form derivatives of $L_{r,k}$ have the stated bounds. Apply the inverse derivative rule with (15). More explicitly, along a coordinate the order $j$ terms in the inverse have positive block orders $j_1+\cdots+j_s=j$, multinomial coefficient $j!/\prod j_i!$, and $s+1$ undifferentiated inverses between and around the differentiated factors. The product of derivative factorials with that coefficient is at most $(j!)^2$, and there are at most $2^j$ compositions. The same argument works along any unit direction, or for mixed derivatives by polarization at exponential cost. The outer factors in (14) preserve the estimate.

In particular (17) converges in $C^2$ on fixed rescaled compact sets by interpolation or compactness. Extend the column by zero outside the fixed support in $z$, and periodize on a fixed larger square, in the rest of the proof.

## 7. Off-diagonal operator and column bounds

The two estimates needed in the momentum fibers are

$$
 \|W(k)-\operatorname{diag}W(k)\|\le C r ,
 \tag{20}
$$

and, writing $b_l(z)=W(k)_{l0}$ for $l\ne0$, for each dyadic $M_0\ge1$,

$$
 \sum_{\substack{l\ne0\\ M_0/2<c_0^{-1}r|l|\le M_0}}
          \sup_z |b_l(z)|^2
 \le C\,\frac{r^2}{M_0}\,[1+\log(M_0/r)]^4 .
 \tag{21}
$$

Here $c_0>0$ is a sufficiently small fixed constant. In this section and the next $M_0$ is a scale, distinct from the mass operator $M$. All active nonzero column entries belong to these shells. Indeed $P$ on both ends of (14) requires $|\omega_l|\le C r$, hence $r|l|\ge c_0$ by (4).

### 7.1. Concentration on the changed cells

Return to physical lattice space at fixed phase. For $U=Xv$, (15) gives

$$
 \|DU\|_2+r\|U\|_2\le C\|v\|_2,\qquad
 AU=f=rP^*v+r^2(M-b_*P^*P)U,\quad \|f\|_2\le Cr\|v\|_2 .
 \tag{22}
$$

Let $Y=(DX,rX)$ (stack the two maps). For $\mathcal S_h$ the sites where an orbit point is in a width $h$ strip system as in (5), we have

$$
 \|1_{\mathcal S_h}Y\|^2\le C(h+r),\qquad
 \|Y(n,\cdot)\|_{\mathrm{HS}}^2\le C r^2 .
 \tag{23}
$$

The second estimate is the squared Hilbert–Schmidt norm of a single output row with its fixed finite number of components.

For the first estimate take $R\asymp r^{-1}$ in (8), square-sum on the indicated sites by the triangle inequality in $\ell^2$, and use (5) to bound overlaps. For the gradient the bound on the norm is

$$
 C\left((\sqrt h+R^{-1/2})\|DU\|_2+
       \sum_{s\le R\ \mathrm{dyadic}}(s\sqrt h+\sqrt s)\|f\|_2\right)
 \le C\sqrt{h+r}\,\|v\|_2 .
$$

For the scalar site value telescope averages on dyadic squares, using discrete Poincaré at each step. The pointwise bound is $C(\|a\|_{\underline{2},Q_R}+\sum_s s\|d a\|_{\underline{2},Q_s})$. Multiply by $r$ and use the same overlaps. Internal coordinates are already in $DU$.

For the row bound normalize $\|v\|_2=1$. Then $\|U\|_4\le Cr^{-1/2}$. For the scalar part this follows from $\|a\|_4^2\le C\|a\|_2\|da\|_2$, obtained by bounding $|a|^2$ by the sum of absolute differences of $|a|^2$ along each coordinate line, multiplying the two bounds and summing. The internal part has bounded $\ell^2$ norm. The multiplier $P$ on a scalar input has $\ell^2$ to $\ell^\infty$ norm $O(r)$ by support area, hence $\ell^2$ to $\ell^4$ norm $O(\sqrt r)$. Thus $\|f\|_4\le C r^{3/2}$. In (8) the source sum is at most $C\sqrt R\|f\|_4$, so $\|DU\|_\infty\le Cr$. Averaging $a$ on $Q_R$ and using this gradient bound gives $\|a\|_\infty\le C$. This proves the row bound by finite output dimension.

### 7.2. Phase translation and the trace

On covariant lattice operators use the trace per cell
$\mathcal T(K)=\int\operatorname{tr} K_\theta(0,0)\,d\theta$,
including the finite component trace. We use it also for scalar operators. It is tracial by expanding the diagonal of a product, shifting phase by (2) and interchanging indices, with absolute convergence by row and column Cauchy–Schwarz. It is finite, normal and faithful on bounded covariant measurable families modulo null sets, as seen directly on positive operators by monotone convergence and covariance. Use $\|K\|_{2,\mathcal T}^2=\mathcal T(K^*K)$.

For a phase displacement $h$ write $\delta_h W=W_{\theta+h}-W_\theta$. Then

$$
 \|\delta_h W\|\le C(|h|+r),\qquad
 \|\delta_h W\|_{2,\mathcal T}^2\le C(|h|+r)r^2 |h|.
 \tag{24}
$$

Indeed the inverse difference in (14) factors as $-b_* X_{\theta+h}^*(L_{r,\theta+h}-L_{r,\theta})X_\theta$. This is a bounded finite-range pairing between the two $Y$'s restricted on both sides to changed strips of width $C|h|$. Enlarge the fixed segment list by the finitely many phase translations for the offsets of the coefficients. The first bound follows by (23). Each restricted $Y$ has squared $L^2(\mathcal T)$ norm at most $Cr^2 |h|$ by cycling to its output rows and integrating the second part of (23). Bound the other factor in operator norm. This proves (24) also for widths comparable to one after increasing constants.

For (20), expand the physical family in phase Fourier coefficients in weak matrix elements. By covariance the $l$-th coefficient is modulation by $\exp(i n\cdot\omega_l)$ times a convolution. It vanishes for $l\ne0$ with $|l|< c_0/r$ by the two outer cutoffs. Average the family over displacements with a probability kernel whose Fourier support is $|l|<c_0/r$ and whose first absolute moment is $O(r)$. One can periodize the rescaled squared modulus of the inverse Fourier transform of a smooth bump supported in a sufficiently small disk, normalizing the integral. The result is the phase mean, and (24) bounds the difference by $Cr$ in operator norm. In the fiber representation the phase mean is the diagonal, since multiplication by a phase character changes the character index by that amount. This gives (20) almost everywhere, then everywhere by norm continuity.

For the column estimate note the exact identity

$$
 \|\delta_h W\|_{2,\mathcal T}^2=
 \int_{[-\pi,\pi)^2}\sum_{l\ne0}|e^{2\pi i l\cdot h}-1|^2
              |W(k)_{l0}|^2\,\frac{dk}{(2\pi)^2}.
 \tag{25}
$$

Apply the fiber transform to the lattice delta at zero with constant phase dependence. Translation of the coefficients conjugates the fiber by phase translation. Average (25) over $|h|\le c r/M_0$ with a fixed $c>0$. The character factors averaged on the shell are bounded below by a positive constant. The Jacobian to $z$ costs $C/r^2$, so (24) gives

$$
 \int\sum_{\mathrm{shell}} |b_l(z)|^2\,dz\le C r^2/M_0 .
$$

To pass to (21), expand in Fourier series on the larger fixed $z$-square of §6.2. The $\ell^2_l$ norm of its vector coefficient of index $j$ is $\le C\exp(-c\sqrt{|j|})$ by integrating by parts $n$ times in a largest coordinate and taking $n=\lfloor c'\sqrt{|j|}\rfloor$ small enough. The sum of these norms for $|j|>K$ is $\le C\exp(-c''\sqrt K)$. Take $K=C'[1+\log(M_0/r)]^2$ so that the squared tail is at most $Cr^2/M_0$. For indices through $K$, Cauchy–Schwarz and Parseval cost $O(K^2)$ in the sum of squared componentwise suprema. This proves (21).

### 7.3. IDS consequence

For completeness the trace counts the physical IDS as follows. On actual sites the expected local diagonal trace per cell of the spectral projection through $E$, divided by $m$, is the per-tile IDS. For polynomials this follows by averaging over growing cell squares. Each fixed path-length statistic is piecewise constant in phase, with a vanishing relative boundary error, so the limit agrees with the trace and the tile count per cell tends to $m$. The averaging is uniform in phase by uniform character averages and continuous upper and lower approximation of the partition indicators. Large physical disks give the same limit by filling with large fixed cell squares, then taking their side to infinity. Common patches transfer these uniform limits to the hull. Uniform polynomial approximation on a common spectral bound identifies the limiting measure, whose distribution function defines $N$. Dummies contribute nothing near zero.

We recall briefly the inertia argument for this trace. For a self-adjoint covariant operator the trace of its negative spectral projection bounds the trace dimension of any covariant closed subspace on which the form is strictly negative on nonzero vectors. Projection to the negative subspace is injective there, and the polar decomposition of this restricted projection equates the domain trace to the trace of its closed image. The same holds for nonpositive forms and nonpositive spectral projections. Thus invertible covariant congruences preserve both counts, by applying the bound in each direction. All projections and partial isometries used here are covariant by functional calculus, including polar decomposition by strong limits.

Use the congruence by $S$ and then $L_r^{-1/2}$ on $A-r^2 M$. The result is $I-Z^*Z$ for $Z=\sqrt{b_*}\,r P L_r^{-1/2}$. The projection for $Z^*Z\ge1$ has the same trace as that for $ZZ^*=W\ge1$ by polar decomposition. Hence $mN(r^2)=\mathcal T(1_{[1,\infty)}(W))$. By (20) this lies between the momentum fractions with $w(k)>1+Cr$ and $w(k)\ge 1-Cr$ (enlarge the constant), by the same dimension argument. Equation (17) places the two boundaries within $O(r)$ of the unit circle in $z$, the inner disk included and outer region excluded. The fractions are therefore

$$
 \frac{\pi m r^2}{(2\pi)^2\sqrt{\det H}}+O(r^3),
$$

which gives the second assertion of (1).

## 8. Angular selection and one correction

We now use the two-dimensional level curve to improve on the operator norm error alone. Let $u(\varphi)=(\cos\varphi,\sin\varphi)$ with angular probability measure. Near $|z|=1$ define

$$
 F_r(z)=\frac{b_*}{m}\left(\frac1{w(k)}-1\right),
 \qquad k=\sqrt m\,r H^{-1/2}z .
$$

On $|z|\le 5$ it equals $|z|^2-1+O(r)$ and converges in $C^2$ by (17) and §6.2. The equation $w(k)=1$ has the curve
$z_r(\varphi)=\rho_r(\varphi)u(\varphi)$,
where $\rho_r=1+O(r)$ and $\rho_r\to1$ in $C^2$ by the implicit function theorem. Use $k=k(\varphi)$ on this curve. For label $l\ne0$ write

$$
 t_l=H^{1/2}\omega_l/(\sqrt m\,r),\qquad
 d_l(\varphi)=|w(k+\omega_l)-1|.
$$

Take the principal representative of $\omega_l$. Only $|t_l|\le C$ can be active in the column. For entries with $|t_l|>3$, $d_l$ is bounded below for small $r$ by (17) and periodic distance from the cutoff center. In each shell of (21), the translations satisfy

$$
 |t_l|\ge c/M_0,\qquad |t_l-t_{l'}|\ge c/M_0\quad(l\ne l')
 \tag{26}
$$

by (4) also applied to differences.

### 8.1. Two angular estimates

Write $\mu$ for angular probability. Uniformly for $0<a\le1$,

$$
 \mu\{d_l\le a\}\le
 \begin{cases}
 C\min(1,a/|t_l|),&0<|t_l|\le1,\\
 C\sqrt a,&|t_l|>1 .
 \end{cases}
 \tag{27}
$$

For $|t|=|t_l|\le3$, $d_l$ is comparable to $|F_r(z_r+t)-F_r(z_r)|$. Dividing the signed difference by $|t|$ gives
$2u(\varphi)\cdot t/|t|+|t|+o(1)$
in $C^1$, uniformly even as $t\to0$, by integrating the gradient. For $|t|\le1$ the zero neighborhoods have first derivative bounded away from zero on two fixed monotonic arcs relative to the direction of $t$. For $1<|t|\le3$ the approximation holds in $C^2$ directly. Split the circle into a bounded number of arcs with first derivative bounded away from zero or second derivative of fixed sign bounded away from zero. On the latter, the set where the first derivative has magnitude below $\sqrt a$ has length $O(\sqrt a)$ and the remaining monotone pieces give the same bound. This proves (27), increasing constants for large $a$ and for the separated case.

For $r\le a$ sufficiently small and $a M_0$ sufficiently small, there is also a shell bound

$$
 \sum_{\mathrm{shell},\, |t_l|\le 3}\mu\{d_l\le a\}
   \le C(M_0^2 a+M_0\sqrt a).
 \tag{28}
$$

For $|t|\le1$ use (27) and (26), summing $1/|t|$ by annuli to get $O(M_0^2)$. For $1<|t|\le3$ the event requires
$|2u\cdot t/|t|+|t||\le C a$
by the $O(r)$ approximation. There are at most $CM_0$ centers per radial bin of width $1/M_0$ by packing. Within $C'/M_0$ of radius 2 use (27), and above that band there is no event. Below it, at distance comparable to $j/M_0$ from 2, $j\ge1$, the cosine sublevel set has length at most $C a\sqrt{M_0/j}$. This follows from the sine derivative there, taking $C'$ large enough. Sum over $j\le C M_0$ to obtain (28).

### 8.2. Excluding the stronger crossings

Fix a sufficiently small constant $\kappa>0$. On each dyadic shell $M_0\le\kappa r^{-1/2}$ discard the angles with some $d_l\le a_{M_0}=\sqrt r/M_0$ among the active labels. Here $a_{M_0}\ge r$ and $M_0 a_{M_0}=\sqrt r$. By (28) the total discarded measure is at most
$C(\kappa+\sqrt\kappa)<1/2$,
summing geometric series. Denote the remaining set by $\mathcal G$. Throughout, an active label can be taken to mean one for which the column entry is nonzero somewhere on the support, a condition independent of angle.

Set $J_l=\int_{\mathcal G}\min(1,r^2/d_l^2)\,d\mu$ with integrand one at zero. On the shells just treated, (27) implies

$$
 J_l\le C r^2(M_0/a_{M_0}+a_{M_0}^{-3/2}).
 \tag{29}
$$

On larger shells it gives

$$
 J_l\le C(\min(1,r M_0)+\sqrt r).
 \tag{30}
$$

Indeed split into successive dyadic ranges of $d_l$ above $a_{M_0}$ or $r$, respectively, using (26) for small $|t_l|$. For (30) include also $d_l\le r$. The estimates from (27) are of powers one and one half, both less than two, so the series are controlled by their first terms. For the small-translation part of (30) one may always use the trivial bound one.

With $\Lambda=1+\log(1/r)$ these imply

$$
 \int_{\mathcal G}\sum_{l\ne0}|b_l(z_r(\varphi))|^2
                  \min(1,r^2/d_l(\varphi)^2)\,d\mu
 \le C r^3\Lambda^5 .
 \tag{31}
$$

Here is the summation explicitly. Multiply (29) by (21). Each lower shell costs at most
$C\Lambda^4(r^{7/2}M_0+r^{13/4}\sqrt{M_0})$,
summing to $O(r^3\Lambda^4)$. On $\kappa r^{-1/2}<M_0\le r^{-1}$, (30) costs at most $C\Lambda^4(r^3+r^{5/2}/M_0)$ per shell, giving the extra logarithm. For $M_0>r^{-1}$ use (21) alone and sum the geometrically decreasing factor times the fourth power of the logarithm, giving $O(r^3\Lambda^4)$.

### 8.3. Test vector

Choose an angle in $\mathcal G$ for which the sum in (31) is at most twice its displayed upper bound. In this fiber write $W=D_w+V_w$ with $D_w$ its diagonal. The zeroth diagonal entry is one. Put

$$
 y_0=0,\qquad
 y_l=\begin{cases}
 -b_l(z_r)/(w(k+\omega_l)-1),& d_l>r,\\
 0,&d_l\le r
 \end{cases}
 \quad(l\ne0).
$$

Then $\|y\|^2\le C r\Lambda^5$, and $(D_w-I)y$ cancels the entries of $V_w\delta_0$ with $d_l>r$. The remaining column has squared norm at most $C r^3\Lambda^5$ by the same sum. By (20),

$$
 \|(W-I)(\delta_0+y)\|\le C r^{3/2}\Lambda^{5/2},
 \qquad \|\delta_0+y\|\ge1 .
$$

Apply (16) to obtain $\operatorname{dist}(r^2,\Sigma)\le C r^{7/2}\Lambda^{5/2}$. This proves (1).

## 9. Counting in short intervals

The angular method also improves what one can deduce about the **amount** of spectrum near a given energy. We prove

$$
 N(E+h)-N(E)=\frac{h}{4\pi\sqrt{\det H}}+
 O\!\left(E^{1/4}|h|+E^{7/4}(1+|\log E|)^4\right),\qquad |h|\le E/8 .
 \tag{32}
$$

Either distribution function value may independently use a left limit. In particular the mass at a single low energy is $O(E^{7/4}(1+|\log E|)^4)$, and the leading linear law holds uniformly when $E^{7/4}(1+|\log E|)^4=o(|h|)$ in this range. A proof by just subtracting the two estimates for $N$ in (1) would lose this scale.

### 9.1. Varying the energy with the scale fixed

Fix $r$ and replace $-r^2 M$ in (14) by $-\lambda r^2 M$ for $3/4\le\lambda\le5/4$, leaving $P$, $b_*$ and $z$ unchanged. Take $Z_0$ sufficiently large uniformly. The estimates through (25) are uniform with (17) replaced by

$$
 w_\lambda(k)=
 \frac{b_*\chi(z)^2}{m(|z|^2-\lambda)+b_*\chi(z)^2}+O(r).
 \tag{33}
$$

Indeed (15) still holds, the mass terms estimated in (18), (19), (22), (24) acquire a bounded factor, and the mean mass term in (18) is now $-\lambda m r^2$. The $\lambda$ derivatives up to any fixed order are uniformly bounded by the same inverse rule as in §6.2 since $r^2 M$ is bounded as a form in the energy norm. On $7/8\le\lambda\le9/8$ the error in (33) has first derivatives in $z$ and $\lambda$ of size $O(\sqrt r)$ by differences of step $\sqrt r$ and bounded second derivatives.

Let $V_r(\lambda)$ be the momentum fraction with $w_\lambda>1$. Its radial boundary in $z$ coordinates is $\rho(\varphi,\lambda)=\sqrt\lambda+O(r)$ and $\partial_\lambda\rho=1/(2\sqrt\lambda)+O(\sqrt r)$ by (33). Thus

$$
 V_r'(\lambda)=\frac{m r^2}{(2\pi)^2\sqrt{\det H}}
             \int_0^{2\pi}\rho\,\partial_\lambda\rho\,d\varphi
   =\frac{m r^2}{4\pi\sqrt{\det H}}+O(r^{5/2}).
 \tag{34}
$$

Estimates (27) and (28) on this boundary hold uniformly. To see this use $z/\sqrt\lambda,t_l/\sqrt\lambda$ in §8.1 and divide the defining function by $\lambda$ to restore the unit circle limit. All packing and scale constants change by bounded factors.

### 9.2. Projection error near the boundary

We show, for either endpoint convention,

$$
 |mN(\lambda r^2)-V_r(\lambda)|\le C r^{7/2}\Lambda^4 .
 \tag{35}
$$

Suppress $\lambda$ from the notation. By the inertia argument and the transform in (25), the trace in question integrates $\langle\delta_0,1_{[1,\infty)}(W(k))\delta_0\rangle$ against normalized momentum. Its absolute integrand difference from the diagonal count is $\|\mathcal Q\delta_0\|^2$, where $\mathcal Q$ projects onto the opposite side of 1 from $w(k)$, with the appropriate endpoint convention. The curve itself has area zero. Outside the cutoff the difference vanishes. On the support with $s=|w(k)-1|$ above a small fixed constant the difference is at most $C r^2$ by (20) applied to $(W(k)-w(k))\delta_0$ and the spectral theorem.

In the remaining annulus use angle and the two branches of $s>0$. The normalized momentum measure is bounded by $Cr^2\,ds\,d\mu$ by (33) and the nonzero radial derivative. Use $d_l^*$ for $d_l$ evaluated on the boundary at that angle, always at the chosen $\lambda$. Put $B_l=\sup_z |b_l(z)|$, and for $0<u\le1$ define

$$
 R_u(\varphi)^2=\sum_{l\ne0}B_l^2\min(1,u^2/(d_l^*)^2).
$$

Uniform rescaled derivative bounds give $\big|\,|w(k+\omega_l)-1|-d_l^*\big|\le C s$. With $u=\max(s,r)$ we claim

$$
 \|\mathcal Q\delta_0\|^2\le\min(1,C R_u^2/s^2).
 \tag{36}
$$

Indeed use the correction of §8.3 with denominator $w(k+\omega_l)-w(k)$ only for $d_l^*>K u$ with a fixed sufficiently large $K$. On these indices the denominator has magnitude at least $d_l^*/2$. The correction has norm $\le C R_u/u$, and the uncanceled column has norm $\le K R_u$. By (20) the residual of $\delta_0+y$ at $w(k)$ is $\le C R_u$ since $r\le u$. The opposite projection of this vector has norm $\le C R_u/s$ by the spectral theorem. Subtracting $y$ proves (36).

For $s\ge r$ we have

$$
 \int R_s^2\,d\mu\le C r^2\Lambda^4\sqrt s .
 \tag{37}
$$

Indeed use (30) with $s$ as threshold, now on all shells without exclusions, and multiply by (21). The $\sqrt s$ term sums geometrically. The term $\min(1,sM_0)$ through $M_0\le1/s$ costs at most $C r^2\Lambda^4 s(1+\log(1/s))$, and the higher tail costs at most $C r^2\Lambda^4 s$. This proves (37) since $s(1+\log(1/s))\le C\sqrt s$. Integrating (36) in $s$ from $r$ to the fixed constant gives at most $C r^{3/2}\Lambda^4$ before the momentum Jacobian.

### 9.3. First angular moment in the inner annulus

For $s<r$, integrating $\min(1,C R_r^2/s^2)$ in $s$ at fixed angle costs at most $C R_r$. We need

$$
 \int R_r\,d\mu\le C r^{3/2}\Lambda^3 .
 \tag{38}
$$

For one shell let $D=(\sum B_l^2)^{1/2}$ on it and let
$U_a=(\sum B_l^2 1_{\{d_l^*\le a\}})^{1/2}$ there. For $r\le a\le1$,

$$
 \int U_a\,d\mu\le C D\,\min(1,\sqrt{M_0 a}).
 \tag{39}
$$

When $M_0a$ exceeds a fixed small constant use the trivial estimate, with adjusted constant. Otherwise (27) gives $\int U_a^2\le C D^2(M_0a+\sqrt a)$. If $M_0\sqrt a\ge1$, Cauchy–Schwarz already gives (39). If $M_0\sqrt a<1$, (28) bounds the measure of the support by $C M_0\sqrt a$, while the second moment is $\le C D^2\sqrt a$. Cauchy–Schwarz on that support gives (39). Separated translations have no event for sufficiently small $a$.

For $M_0\le1/r$ split the shell contribution to $R_r$ by dyadic thresholds $a=2^j r\le1$ and use the triangle inequality. It has integral bounded by

$$
 C\sum_{j\ge0:\,2^j r\le1}2^{-j}\int U_{2^j r}\,d\mu+C r D
 \ \le\ C D\sqrt{M_0 r}.
$$

By (21) this is $O(r^{3/2}\Lambda^2)$ per shell. For $M_0>1/r$ sum $D$ directly, giving $O(r^{3/2}\Lambda^2)$ in total by geometric decay. This proves (38). Multiplying the two annular bounds by $C r^2$ and including the separated region proves (35). Finally integrate (34) between $1$ and $1+h/r^2$ and apply (35) at both ends to obtain (32).

## 10. Scope and comparison

The estimates concern the unweighted graph on entire tiles. Local derivability enters at the coding stage and the form comparison keeps all short-distance degrees of freedom. The angular argument uses the planar dimension and the arithmetic separation (4), so a qualitative diffusion limit alone would leave a substantial step missing. Related methods include [homogenization of Penrose tilings](https://doi.org/10.1016/j.crma.2009.03.019), [approximate correctors for almost-periodic media](https://arxiv.org/abs/1603.03139) and [large-scale dispersive estimates for acoustic operators](https://arxiv.org/abs/2304.14046). The proof above supplies the estimates used here directly. [Finite-patch spectral enclosure methods](https://arxiv.org/abs/2403.19055) concern a different limit, the accuracy of approximating a spectrum at fixed energies.

The extra gain over the IDS remainder comes from (21) and (28) together. In particular we only suppress the effect of close resonances in a weighted sum. At fixed positive energy the residual obtained in §8.3 need not tend to zero. No claim of an interval, of a spectral type, or of a result at the upper edge follows from this argument.

