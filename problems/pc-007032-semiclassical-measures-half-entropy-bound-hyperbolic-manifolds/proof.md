# Joint Hecke spectral laws and the half-entropy threshold

**Partial Result for [PC-7032](https://openrsi.foundation/openrsi-physics/commons/p/PC-007032/)**

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## Abstract

On a class of closed arithmetic hyperbolic surfaces, take arbitrary high-frequency Laplace eigenfunctions. Use their squared coefficients in a simultaneous eigenbasis to form the joint spectral law of the even Hecke operators. If a weak limit of these laws has singular mass $s$ relative to product tree Plancherel measure, the associated semiclassical measure decomposes exactly as $\mu=sL+(1-s)\mu_a$ and has entropy at least $(1+s)/2$. The result covers any fixed finite set of good primes and also the countable product.

The strict inequality $h_{\mathrm{KS}}(\mu)>1/2$ is not new here. Cohen and Dyatlov announced a bound $1/2+c$ with a universal $c>0$ on compact hyperbolic surfaces [CD]. Peng and Wu posted a preprint that claims a strict gap on all closed Anosov surfaces [PW1]. A second preprint by them claims an explicit gap on closed real hyperbolic manifolds of every dimension $d\ge3$ [PW2]. The public records of these claims show no peer review, and we have not checked their proofs. Our increment is quantitative and arithmetic. The excess $s/2$ in our bound is explicit and linear in the singular Hecke mass $s$. It reaches $1/2$ at $s=1$, where $\mu=L$. It is not a uniform gap, and it gives nothing beyond $1/2$ when $s=0$.

The key estimate is square summability over the integer indexing the even Hecke spheres. A phase-space restriction to a uniformly low-complexity set has absolutely continuous Hecke law. Spectral orthogonality then rules out zero-entropy components for a singular law. An analogous argument gives Hecke recurrence. We combine these facts with measure rigidity and separate the singular part by spectral filtering. We also give a realization theorem for shrinking-window quasimodes.

## 1. The statement

Let $D$ be a quaternion division algebra over $\mathbb Q$ split at infinity, $R$ a maximal order, and $\Gamma$ the projective image of $R^1$, the reduced norm-one group of $R$. Assume $\Gamma$ is torsion-free. Write

$$
M=\Gamma\backslash\mathbb H,\qquad
X=S^*M=\Gamma\backslash{\rm PSL}_2(\mathbb R),\qquad L=\text{normalized Liouville measure on }X .
$$

Use curvature $-1$, natural logarithms and entropy of the time-one map. In particular $h(L)=1$. These surfaces are compact by the division algebra hypothesis. For example take $D=(-2,13)_{\mathbb Q}$. It splits over $\mathbb R$ and is division at 13 since $-2$ is a nonsquare mod 13 and 13 is not a norm from the unramified quadratic extension there. A noncentral finite-order norm-one element would have integral trace $0$ or $\pm1$ and generate $\mathbb Q(i)$ or $\mathbb Q(\sqrt{-3})$. Both split at 13, which precludes embedding in the local division algebra. This also rules out projective torsion.

Fix a nonempty set $P$ of split finite primes, possibly all of them. Let $\mathcal N$ comprise the positive integers supported on $P$, including 1. For $m\in\mathcal N$ let $S_m$ be the **sum** over the product of spheres of radii $2v_p(m)$ on the Hecke trees. The convention is that $S_p$ uses distance **two**. Set

$$
 d_m=m^2\prod_{p\mid m}(1+1/p),\qquad
 B_m=S_m/m,\qquad H_m=d_m/m^2,\qquad B_1=I.
$$

In the usual notation with $T_p$ the distance-one sum divided by $\sqrt p$, $B_p=T_p^2-(1+1/p)I$. Section 2 constructs the operators directly using only even distances.

Let $\Omega=\prod_{p\in P}[-(p+1),p+1]$. Write $\Pi_p$ for the spectral law at a tree root of the distance-two sum divided by $p$, and $\Pi=\bigotimes_{p\in P}\Pi_p$. For a unit vector $u\in L^2(M)$ let $\nu_u$ be the joint law of $(B_p)_{p\in P}$, so

$$
 \int f\,d\nu_u = \langle f((B_p)_p)u,u\rangle .
$$

Inner products are linear in the first variable. On any Laplace eigenspace this puts the squared norms of the joint projections at the corresponding tuples. The order of operations matters. We take limits first, then the Lebesgue decomposition.

**Theorem 1.** Let $u_j$ be unit vectors supported in the spectral windows $[r_j-\epsilon_j,r_j+\epsilon_j]$ of $\sqrt{-\Delta_M}$, where $r_j\to\infty$ and $\epsilon_j\to0$. On a common subsequence let the phase-space limit be $\mu$ and let $\nu_{u_j}\Rightarrow\nu$. Write $\nu=\nu_s+\nu_a$ with $\nu_s\perp\Pi$ and $\nu_a\ll\Pi$, and put $s=\nu_s(\Omega)$. Then

$$
 \mu=sL+(1-s)\mu_a . \tag{1}
$$

For $s<1$, $\mu_a$ is a phase-space limit of unit vectors in a subsequence of the same windows with limiting law $\nu_a/(1-s)$. For exact Laplace eigenfunctions the remainder vectors can be taken in the corresponding eigenspaces. For every sequence of exact eigenfunctions, including the case $s=1$,

$$
 \boxed{\displaystyle h(\mu)\ \ge\ \tfrac12+\tfrac{s}{2}.} \tag{2}
$$

The pure singular assertion $s=1\Rightarrow\mu=L$ for finite $P$ uses the published finite-place rigidity theorem directly. Section 6 supplies a separate argument for infinite $P$. No lower bound of $1/2$ is assumed for general shrinking windows.

**Relation to public gap claims.** The strict inequality $h(\mu)>1/2$ for exact eigenfunctions on these surfaces is claimed unconditionally in [CD] and [PW1], whatever the value of $s$. We therefore do not present strictness for $s>0$ as new. The increment of Theorem 1 is the exact decomposition (1) and the explicit excess $s/2$ in (2). Section 8 compares the statements in detail and gives a conditional combined bound.

**Consequences for exact eigenfunctions.** The next three items are contrapositive forms of (2). Their proofs do not use [CD], [PW1] or [PW2]. If the surface claim of [CD] or [PW1] is correct, no sequence of exact eigenfunctions on these surfaces has entropy $1/2$, and the statements about equality are vacuous.

* Half entropy implies $\nu\ll\Pi$ for **every** joint-law limit along the phase-space subsequence. A positive amount $s$ of limiting weight on a $\Pi$-null Borel set gives the explicit excess $s/2$. A single atom, an uncountable null set at one prime, or a relation between primes can all contribute.
* Enumerate all split primes. At equality the marginal law on primes after the first $k$ approaches the corresponding infinite product marginal in total variation as $k\to\infty$. Indeed approximate $d\nu/d\Pi$ in $L^1(\Pi)$ by its conditional expectations on the first $k$ coordinates. These have product tails, and projection contracts total variation.
* If the joint spectra of a sequence of entire Laplace eigenspaces converge in Hausdorff distance in $\Omega$ to a $\Pi$-null compact set, **every** choice of unit vectors in them equidistributes. Every simultaneous subsequential law is supported on that set. Thus along a half-entropy sequence, each such Hausdorff limit must have positive product measure. Compactness here uses any compatible metric on the countable product.

The first two conclusions concern limits at fixed coordinates followed by passage to the tail. They give no uniformity for a moving prime chosen before the spectral limit.

## 2. Hecke geometry and the reference law

For clarity, use $G={\rm SL}_2(\mathbb R)$ and keep $-I$ in the lattice when using $G$. Put

$$
 J=\prod_{p\in P}'{\rm SL}_2(\mathbb Q_p),\quad
 K=\prod_{p\in P}{\rm SL}_2(\mathbb Z_p),\quad
 \Lambda=R[1/p:p\in P]^1 .
$$

Choose local identifications carrying the maximal order to the matrix order. The quotient $\Lambda\backslash(G\times J)/K$ is $X$. Indeed strong approximation for $D^1$ away from infinity [V, Main Theorem 28.5.3] makes the projection of $\Lambda$ dense in $J$ by imposing integrality at all remaining places. The cosets of $K$ are open and the stabilizer at $K$ in $\Lambda$ is $R^1$. Discreteness follows by restricting to $K$ near the identity and using the additive lattice $R$ in the real quaternion algebra. Projection of $\Lambda$ to $G$ is injective.

The space $T=J/K$ consists of tuples of even vertices in the $(p+1)$-regular trees, based at the standard lattices, with finite support. This follows from elementary divisors for homothety classes of local lattices. Give it the invariant metric $\sum_p(\log p)\operatorname{dist}_p/2$, with $\operatorname{dist}_p$ tree distance. Balls are finite. The $T$-leaf through $[g,K]$ is parametrized injectively by $t\mapsto[g,t]$, by injectivity of the real projection. A change of lift acts by a leaf isometry. The sphere at distance $\log m$ has $d_m$ points, since the local sphere of radius $2k>0$ has $(p+1)p^{2k-1}$ vertices.

Each such sphere correspondence on $X$ descends to $M$ and is given by two degree-$d_m$ finite Riemannian covers $a,b:Y_m\to M$, allowing a disjoint union. In detail, decompose the finite sphere into $R^1$-orbits. For a representative $t=\gamma_f^{-1}K$, $\gamma\in\Lambda$, the stabilizer is $R^1\cap\gamma^{-1}R^1\gamma$. Its quotient of $\mathbb H$ maps by the identity and by $\gamma_\infty$, respectively. Inversion preserves the double coset data (each local Cartan parameter is unchanged), or equivalently the leaf-distance relation is symmetric. Both coverings have the same degree, also by area. The cotangent lifts give the corresponding two maps on unit covectors. Use Riemannian volume on each covering space and on $M$. Thus $S_m=a_* b^*$, with $a_*$ summing over the fibre. It is self-adjoint, commutes with the Laplacian and has norm at most $d_m$. For fixed $x=\Gamma g\in X$ the endpoints are represented by

$$
 \Gamma (\alpha/m)g,\qquad \alpha\in R,\quad {\rm nrd}(\alpha)=m^2 . \tag{3}
$$

Indeed $\gamma_\infty$ above has rational quaternion coordinates and $m\gamma\in R$ by the local elementary divisors $(-v_p(m),v_p(m))$ and integrality elsewhere. Left multiplication by a lattice element keeps (3) valid.

On each leaf the radial algebra is the product tree algebra. With $A$ adjacency of a single tree and $D_j$ its distance-$j$ sum, $D_0=1$, $D_1=A$,

$$
 D_2=A^2-(p+1),\qquad D_{j+1}=A D_j-pD_{j-1}\quad(j\ge2).
$$

These identities count the predecessor and successors on a geodesic. Consequently the $B_p$ commute and $B_m=b_m((B_p)_p)$ for a product of polynomials, with the local factor at $p^k$ given by $D_{2k}/p^k$ as a monic polynomial of degree $k$ in $D_2/p$. This calculation only uses the even subalgebra on the quotient. It applies first on $X$ and then on functions from $M$.

At a root, distinct spheres are orthogonal and their indicator functions have squared norms equal to their cardinalities. Hence

$$
 \int b_m b_n\,d\Pi=\mathbf1_{m=n} H_m. \tag{4}
$$

Their span is the cylinder polynomials, uniformly dense on $\Omega$. In particular for **any** finite positive measure $\sigma$ on $\Omega$,

$$
 \sum_{m\in\mathcal N} H_m^{-1}\left|\int b_m\,d\sigma\right|^2<\infty
 \quad\Longrightarrow\quad \sigma=f\Pi,\quad f\in L^2(\Pi). \tag{5}
$$

The orthogonal series gives $f$ with all the required moments. Density identifies the measures even if initially $\sigma$ might have charged points outside $\operatorname{supp}\Pi$.

For orientation, $\Pi_p$ is the pushforward by $z\mapsto(z^2-p-1)/p$ of

$$
 \frac{(p+1)\sqrt{4p-z^2}}{2\pi((p+1)^2-z^2)}
 \mathbf1_{|z|\le2\sqrt p}\,dz .
$$

Indeed the branch resolvent satisfies $g=1/(w-pg)$ with $g\sim1/w$ and the root resolvent is $1/(w-(p+1)g)$ by deleting the root. Stieltjes inversion gives the displayed density, with no poles off the interval or atoms at the endpoints. In particular the marginals are nonatomic and equivalent to Lebesgue measure on $[-1-1/p,3-1/p]$.

## 3. Two spectral resolutions in the same Hilbert space

We give the construction because phase restriction and Hecke operators need not commute.

For each compact manifold $Y$ used here take bounded weakly null sequences in $L^2(Y)$, with inner product the limit of component inner products along a fixed free ultrafilter on the common subsequence. Quotient by zero norm and complete to $\mathcal H_Y$. Fixed bounded operators act between these spaces with no increase of norm, adjoints are preserved and compact operators vanish. Every ordinary limit already specified is unchanged.

The classical order-zero pseudodifferential calculus gives a unital representation of $C(S^*Y)$ on $\mathcal H_Y$ with projection-valued measure $E_Y$. Indeed two quantizations of the same smooth principal symbol differ by a compact operator, and products and adjoints agree modulo compacts. For $C>\|f\|_\infty$ quantizing $(C^2-|f|^2)^{1/2}$ proves the norm bound by positivity, giving the extension. For a vector $v$ write $\mu_v(U)=\|E_Y(U)v\|^2$. For unit vectors in the windows of Theorem 1 this agrees with the usual semiclassical measure. With $h=1/r_j$ insert a smooth spectral cutoff $\chi(h\sqrt{-\Delta})$ equal to one near 1 and supported away from zero. The principal symbol of the cut-down classical operator in semiclassical coordinates is $\chi(|\xi|)^2 f(x,\xi/|\xi|)$, with an $O(h)$ operator error by standard functional and symbol calculus [Z, Chapters 4, 14]. Energy localization gives support on the unit shell. These limits are flow invariant by the commutator identity since $\|(-h^2\Delta-1)u_j\|=o(h)$.

Write $\mathcal H=\mathcal H_M$, $E=E_M$. The commuting bounded operators $B_p$ also act on $\mathcal H$, with joint resolution $F$ on $\Omega$. Write $\sigma_v(D')=\|F(D')v\|^2$. For $u=[u_j]$, $\sigma_u=\nu$ by polynomial approximation, and $\mu_u=\mu$. **No commutation of $E$ with $F$ is used.**

For Borel $U\subset X$ let $q_m(U)$ be the supremum over $x\in U$ of the number of endpoints of its $m$-sphere in $U$ (zero for the empty set). Then for $v=E(U)v$,

$$
 |\langle B_m v,v\rangle|\le \frac{q_m(U)}m\,\|v\|^2 . \tag{6}
$$

To verify this, denote the covector covering maps again by $a,b$. The pullback $a^*$ intertwines the phase resolutions for $E(U)$ and $E_{Y_m}(a^{-1}U)$, and for bounded Borel $f$ on $S^*Y_m$ one has

$$
 (a^*)^* E_{Y_m}(f)a^*=E\Big(x\mapsto\sum_{a(y)=x}f(y)\Big).
$$

For smooth functions these facts follow by local isometry covariance of principal symbols, using a partition of unity in evenly covered charts. Off-diagonal smooth kernels contribute compact operators. Continuous approximation and then uniqueness of scalar Borel measures obtained by testing matrix entries give the Borel identities. The same holds for $b$. In $\langle b^*v,a^*v\rangle$ both vectors can be projected to $a^{-1}U\cap b^{-1}U$. Each projected squared norm is at most $q_m(U)\|v\|^2$ by the formula and symmetry. This proves (6) with a single counting factor. We work with each fixed $m$ in the limiting Hilbert space, requiring no semiclassical uniformity in $m$.

We use the following observation twice. If $\sigma_u\perp\Pi$ and $\sigma_{E(U)u}\ll\Pi$, then $\mu_u(U)=0$. Indeed the two vectors belong to orthogonal $F$-spectral subspaces, whereas their inner product is $\|E(U)u\|^2$.

## 4. Recurrence and an arithmetic tube count

**Lemma 2.** If $\sigma_u\perp\Pi$, then $\mu_u$ is $T$-recurrent. For every positive-measure Borel set $A$, almost every $x\in A$ has returns in $A$ at arbitrarily large leaf distance.

**Proof.** Otherwise for some integer $N$ the subset $U\subset A$ with no returns in $A$ for $m>N$ has positive measure. This is Borel by the countable family of finite correspondences. For $v=E(U)u$ all moments in (6) with $m>N$ vanish. Apply (5) and the observation after (6). This is a contradiction. Passing to Borel subsets of full relative measure handles the completed measure. $\square$

Let $a_t=\operatorname{diag}(e^{t/2},e^{-t/2})$. Right translation by $a_t$ gives the unit-speed geodesic flow, up to orientation convention. Fix a sufficiently fine finite Borel partition $\mathcal Q$ of $X$. An atom of the partition by names at times $-n,\ldots,n$ lies in a set of the form

$$
 \{\Gamma y h:\ h\text{ in a fixed small identity neighborhood},
 \ |h_{12}|, |h_{21}|\le C e^{-n}\}. \tag{7}
$$

Use a left-invariant metric upstairs. For two points in the atom the unique small relative displacement at consecutive integer times changes by conjugation by $a_1$, since the diameter times the fixed conjugation Lipschitz bound is within the uniform injectivity scale. At times $\pm n$ this bounds both off-diagonals at time zero. We take the identity neighborhood so small that the trace of any $h_i^{-1}h_j$ in it lies in $(1,3)$, using the lifts near $I$.

**Lemma 3.** For $m\ge2$ put $n=\lceil5\log m\rceil$. Uniformly in $x\in X$, at most $C_0\tau(m^4)$ endpoints of its $m$-sphere belong to any one set (7), where $\tau$ counts positive divisors.

**Proof.** With $x=\Gamma g$, choose distinct such endpoints, using (3) and adjusting the left lattice elements and signs so that

$$
 (\alpha_i/m)g=y h_i,\qquad \beta_i=\bar\alpha_1\alpha_i\in R,\qquad
 g^{-1}(\beta_i/m^2)g=h_1^{-1}h_i .
$$

Here the bar denotes quaternion conjugation, preserving $R$ since reduced traces are integral. We have $\operatorname{nrd}(\beta_i)=m^4$. The matrices on the right have bounded entries and off-diagonals $O(e^{-n})$. Their additive commutators have all entries $O(e^{-n})$, since diagonal matrices commute. Therefore

$$
 |\operatorname{nrd}(\beta_i\beta_j-\beta_j\beta_i)|\le C_1m^8 e^{-2n}
 \le C_1 m^{-2}.
$$

The left side is integral. For all sufficiently large $m$ it vanishes and the division property forces the commutator itself to vanish. The use of the **norm** here is essential.

If there are two or more endpoints some $\beta_i$ is noncentral. All the $\beta_j$ then belong to its quadratic field $K_0$ by the centralizer theorem (also immediate by centralizing a nonscalar two-by-two matrix after scalar extension). They are algebraic integers, with field norm $m^4$. Two equal principal ideals in $\mathcal O_{K_0}$ would give a norm-one unit $\beta_i^{-1}\beta_j$ whose trace is the trace of $h_i^{-1}h_j$, hence is the integer 2. Its polynomial $(z-1)^2$ forces the unit to be 1. Thus the endpoints inject into ideals of norm $m^4$. At a rational prime of exponent $e$ there are at most $e+1$ ideal choices, by splitting, ramification or inertia. This proves the claim, absorbing the finitely many smaller $m$ by the degree bound. $\square$

This is a multi-prime version of the tube argument of [BL, §4]. Keeping the exact norm of the sphere fixed lets us count ideals without summing over a ball.

## 5. The low-entropy obstruction

**Proposition 4.** Suppose $\mu_u$ is a flow-invariant probability and $\sigma_u\perp\Pi$. Almost every ergodic component of $\mu_u$ for the flow has positive entropy.

**Proof.** Suppose the zero-entropy components have positive total mass. Restrict to their invariant union $Z$ modulo null sets, and normalize to a probability $\eta$. By affinity $h_\eta(a_1)=0$, whether or not the flow components are time-one ergodic.

Apply the nonergodic Shannon–McMillan–Breiman theorem to $\eta$, $\mathcal Q$ and both time directions. The information rates are nonnegative with zero mean, so both vanish almost surely. Fix $\delta=1/40$. For some $n_0$ there is a positive-$\eta$ Borel set $U\subset Z$ on which, **for every $n\ge n_0$**, both the forward and backward names from time zero through time $\pm n$ have $\eta$-probability at least $e^{-\delta n}$. This follows by taking the increasing union over starting indices. Each direction has at most $e^{\delta n}$ such names. Hence $U$ is covered by at most $e^{2\delta n}$ sets (7).

Take $v=E(U)u$. For all sufficiently large $m\in\mathcal N$, use $n=\lceil5\log m\rceil$ in (6) and Lemma 3. We obtain

$$
 |\langle B_m v,v\rangle|\le C\|v\|^2 m^{-1+10\delta}\tau(m^4)
 \le C'\|v\|^2 m^{-5/8}. \tag{8}
$$

Indeed $\tau(m^4)\ll m^{1/8}$. For $p\ge5^8$ use $4k+1\le5^k\le p^{k/8}$, and for the finitely many smaller primes absorb the finite suprema of $(4k+1)p^{-k/8}$ into the constant. The square of (8) is summable even over **all** positive integers, and $H_m\ge1$. Equations (4)–(5) give $\sigma_v\ll\Pi$, contradicting $\mu_u(U)>0$ by spectral orthogonality. $\square$

The argument needs a single positive-measure restriction with estimates at every large scale. Estimates on different restrictions at each scale would not give (5).

## 6. Rigidity, including a countable set of places

**Lemma 5.** On $X$ as above, a flow-invariant probability $\lambda$ with positive entropy on almost every flow component and recurrence along $T$ equals $L$.

For **finite** $P$ this is [Li, Theorem 1.1], using §2, trivial intersection with $J$, and transitivity of $G$ on $X$. The diagonal parameter there differs by a sign and a factor of two, immaterial to positivity. This proves the finite-prime case independently of the extension below.

For **infinite** $P$ the hypothesis does not assert recurrence along a fixed finite factor. We give the extra argument. It uses the leafwise results of [Li] for one real direction and for each finite set of places, and a time selection in the real group. In particular we do not invoke Theorem 1.1 for an infinite product.

Write $n_s=\left(\begin{smallmatrix}1&s\\0&1\end{smallmatrix}\right)$ and $N=\{n_s\}$. We detail the inputs from [Li] to specify where the countability matters. Use leafwise measures $\ell_x$ in the $s$ coordinate, up to positive scalar, normalized by a fixed nonnegative continuous compactly supported test function positive near 0. They are Radon, with 0 in their support.

1. By [Li, Theorem 3.6 and §5] these measures are Borel, transform by translation along a leaf on a common conull set (for every pair there on a leaf), and satisfy $\ell_{xa_t}\propto(s\mapsto e^{-t}s)_*\ell_x$ almost surely for each $t$. The scaling follows by transporting the plaque disintegrations in [Li, Theorem 3.6(2)] under $a_t$, using $n_s a_t=a_t n_{e^{-t}s}$ and uniqueness up to scale. The support assertion follows from the same plaque disintegration, since almost every point of a conditional measure belongs to its support. For an invariant restriction the leaf measures are unchanged almost everywhere on it [Li, Corollary 5.4(2)], using the expanding map $a_{-1}$.
2. The real horocycle leaves are free. In fact, for every finite $P_0\subset P$ even the $N\times T_{P_0}$ leaves are injectively parametrized. An identification would conjugate a rational norm-one quaternion at infinity to a unipotent up to sign. Trace $\pm2$ forces the quaternion to be $\pm1$ since $D$ has no nonzero nilpotents. The central sign acts trivially on the tree coordinates. Thus the horocycle parameters and tree coordinates must coincide.
3. For each finite $P_0$ use the presentation of §2 with that set of primes. Right $a_1$ acts isometrically on $T_{P_0}$ and contracts $N$ by $e^{-1}$. These are product leaf charts, with changes of tree lift acting trivially on the real displacement coordinate. The product property [Li, Proposition 6.4 and Corollary 6.5] gives $\ell_x=\ell_y$ for every pair on a common $T_{P_0}$-leaf in a conull set, with our normalization. Intersect these sets for the countably many finite $P_0$. Every pair on a $T$-leaf is related at finitely many places. Thus on one conull set,

$$
 x\sim_T y\ \Longrightarrow\ \ell_x=\ell_y. \tag{9}
$$

This step uses invariance under $a_1$ alone.

4. Positive component entropy implies $N$-recurrence [Li, Theorem 7.6, applied on the ordinary single-place presentation of this same $X$], hence $\ell_x(\mathbb R)=\infty$ almost surely [Li, Proposition 4.1]. Either horocycle direction is allowed by conjugating with the Weyl element. The ratio $\ell_{xa_k}(\{0\})/\ell_{xa_k}((-1,1))$ tends to zero along positive integers $k$, by scaling and infinite total mass. Its distribution is stationary, so $\ell_x(\{0\})=0$ almost surely.
5. By [Li, Lemma 7.3], almost surely a nonzero translation preserving the projective class of $\ell_x$ implies that $\ell_x$ is proportional to Lebesgue measure. This lemma uses diagonal invariance alone. In brief, the closed group of projective periods scales under $a_t$, so recurrence precludes a nonzero discrete group. In the full-group case the multipliers are an exponential character whose exponent must vanish by the same scaling and recurrence.

Suppose the non-Lebesgue locus has positive mass. It is invariant modulo null sets by scaling. Restrict to it and normalize, retaining the notation $\lambda$. All the preceding properties persist by item 1, invariance and restriction, and $T$-recurrence persists because it is tested on all measurable subsets. In particular we can assume almost every $\ell_x$ has no nonzero projective period.

Choose a compact $C$ of arbitrarily large measure where the normalized $\ell_x$ vary continuously in the vague topology, have no nonzero projective period, and the conull-set assertions on pairs in items 1 and 3 hold. This uses Lusin's theorem. By the leafwise maximal inequality [Li, Theorem A.1] for the real line, expanding map $a_{-1}$ and function $\mathbf1_{X\setminus C}$, we can arrange that outside a set of measure less than $1/20000$ one has

$$
 \ell_x\{s\in(-r,r):xn_s\notin C\}\le\tfrac18\ell_x((-r,r))
 \qquad(r>0).
$$

By item 4 choose $0<\rho<1/4$ so that except on another set of measure less than $1/20000$,

$$
 \ell_x([-\rho,\rho])\le\tfrac14\ell_x((-1,1)).
$$

Let $Y$ be the set where both estimates and (9) hold, with $\lambda(Y)>1-1/10000$. By the pointwise ergodic theorem and Markov's inequality there are $B_0$ and a positive-measure set $W$ such that for **all** $x\in W$ and $q\ge B_0$,

$$
 |\{t\in[0,q]:xa_t\notin Y\}|\le q/100 .
$$

Indeed the limiting bad-time fraction has mean at most $1/10000$, so a positive set has limit below $1/200$ and one can take a uniform starting time on a positive subset. By Fubini also arrange that each $x\in W$ obeys the scaling rule for almost every real $t$.

By covering $W$ by small balls and using recurrence in a positive-measure piece, take distinct $x,x'\in W$ with $x\sim_T x'$ arbitrarily close. Write

$$
 x'=xh,\qquad
 h=\begin{pmatrix}a&b\\c&d\end{pmatrix}\longrightarrow I,\qquad
 D_0=|a-d|,\quad C_0=|c|.
$$

They cannot be on the same $N$-leaf by item 2, so at least one of $D_0,C_0$ is positive. With a zero denominator interpreted as infinity, put

$$
 R(t)=\min(D_0^{-1},(C_0 e^t)^{-1/2}),\quad B=\log R(0),\qquad v(t)=t+\log R(t).
$$

Here $B\to\infty$. For $0\le t\le B/2$, $R(t)\ge e^{3B/4}$ and $v(t)$ has slopes 1 and $1/2$ with range in $[B,3B/2]$.

For large $B$ choose $t$ in this interval with $xa_t,x'a_t,xa_{v(t)}\in Y$, the scaling rule valid for $x$ at $t,v(t)$, and, if both terms are present,

$$
 C_0 e^t / D_0^2 \notin [1/4,4/\rho^2]. \tag{10}
$$

Indeed the first two time exclusions cost at most $B/100$ together, the third at most $3B/100$ by the slope bound, and (10) costs a bounded length $\log(16/\rho^2)$. Pullback of the scaling exceptions costs zero length.

Set $R=R(t)$. The two measures at $xa_t,x'a_t$ coincide by (9), as the flow preserves the relation. Relative to this common measure on $(-R,R)$, the central $[-\rho R,\rho R]$ costs at most $1/4$ by scaling to $xa_{v(t)}$. The two failures to land in $C$ cost at most $1/8$ each. We can therefore take $\rho R<|s|<R$ with both $y=xa_t n_s$ and $y'=x'a_t n_s$ in $C$. Again $\ell_y=\ell_{y'}$ by (9).

Finally $y'=y n_{-s}a_{-t}h a_t n_s$, with relative matrix

$$
 \begin{pmatrix}
 a-sce^t & be^{-t}+(a-d)s-ce^ts^2\\
 ce^t & d+sce^t
 \end{pmatrix}. \tag{11}
$$

The diagonal tends to 1 and the lower left tends to zero since $C_0e^t R^2\le1$. When $R=D_0^{-1}$, (10) makes the quadratic term at most $1/4$ of the linear term in magnitude. When $R=(C_0 e^t)^{-1/2}$, the linear term is at most half the quadratic term for $|s|>\rho R$. If a term is absent the corresponding dominance is immediate. Thus the sum of the two shear terms has magnitude between $\rho^2/2$ and 2. Since $be^{-t}\to0$, compactness gives limit points $z,z'=zn_\ell$ in $C$ with $\ell\ne0$ and $\ell_z=\ell_{z'}$. Translation covariance contradicts the absence of a projective period on $C$.

Hence almost all leaf measures are Lebesgue up to scale. This gives $N$-invariance [Li, Proposition 4.3]. The same argument in Weyl-conjugated coordinates gives invariance under the opposite horocycle group, so the measure is $G$-invariant and equals $L$. This proves Lemma 5. $\square$

## 7. Separating the singular law

For $\nu\perp\Pi$, Lemma 2, Proposition 4 and Lemma 5 applied to $u=[u_j]$ give $\mu=L$. In fact this implication holds for any unit vector of $\mathcal H$ with invariant phase law and singular Hecke law.

For general $\nu$, choose a Borel $\Pi$-null carrier $D_s$ of $\nu_s$, and put $u_s=F(D_s)u$, $u_a=u-u_s$. They are orthogonal with squared norms $s,1-s$ and laws $\nu_s,\nu_a$. They belong to the closed subspace generated by polynomial Hecke filters of $u$. Every vector in this subspace has invariant phase law, first by commutation of each polynomial with the Laplacian and the window assumption, then by norm continuity of matrix entries. If $s>0$, the preceding implication gives $\mu_{u_s}=sL$.

The complex measure $A\mapsto\langle E(A)u_s,u_a\rangle$ is invariant by polarization. It is absolutely continuous with respect to $L$ by Cauchy–Schwarz and has total mass zero. Ergodicity of $L$ makes it identically zero. This proves (1) including the endpoint cases.

For precision, the normalized law of $u_a$ when $s<1$ is attained by a sequence of window vectors. Choose cylinder polynomials $f_k$ converging to $\mathbf1_{\Omega\setminus D_s}$ in $L^2(\nu)$. Then $f_k(B)u\to u_a$ in $\mathcal H$. For each $k$, approximate the limiting matrix entries of $f_k(B)u$ for the first $k$ tests of countable dense families of smooth phase symbols and cylinder polynomials, including the constant 1, within $1/k$ by $f_k(B)u_{j(k)}$, with $j(k)$ increasing. Such indices exist by the defining ultralimit. Normalize the resulting sequence. The symbol norm bound modulo compacts and the spectral norm bound on continuous functions extend convergence to all tests. This uses only vectors in the original windows or eigenspaces. For exact eigenfunctions apply [AN, Theorem 1.2, (1.3)] to this remainder. Affinity of entropy gives $s+(1-s)/2$, proving (2). $\square$

### An observable form of the entropy bound

Along the common subsequence in Theorem 1, let $f_k$ range over sequences of continuous cylinder functions on $\Omega$ with $|f_k|\le1$ and $\int |f_k|\,d\Pi\to0$. Then

$$
 s=\sup_{(f_k)}\limsup_{k\to\infty}
 \left|\lim_{j\to\infty}\langle f_k(B)u_j,u_j\rangle\right| . \tag{12}
$$

Indeed the part integrated against $\nu_a$ tends to zero by truncating its density. The singular contribution is bounded by $s$. For the opposite inequality take compact subsets of $D_s$ of $\nu_s$-mass tending to $s$, surround them by open sets of arbitrarily small $\Pi$-mass, and choose continuous cutoffs equal to one on those compact sets and zero off the open sets. Approximate uniformly by real cylinder polynomials with errors tending to zero and clip to $[0,1]$.

For a concrete test take distinct primes $p_i$ and put $g(z)=\max(-1,\min(1,z/3))$. Under $\Pi$ each $g(z_{p_i})$ is centered by the support formula and (4). Thus for any signs $\varepsilon_i$ the averages $k^{-1}\sum_{i\le k}\varepsilon_i g(z_{p_i})$ have $L^2(\Pi)$ norm at most $k^{-1/2}$. Taking signs of the limiting expectations and passing to a subsequence of primes approaching the limsup in magnitude gives, for exact eigenfunctions,

$$
 h(\mu)\ge \frac12+\frac12\limsup_{p\to\infty,\ p\in P}
 \left|\lim_j \langle g(B_p)u_j,u_j\rangle\right| \qquad (P\text{ infinite}).
$$

The limits are ordered as in (12). A persistent bias in these bounded observables gives an explicit excess over $1/2$, without an assumption on multiplicities.

### Stability of equality under Hecke filters

This corollary concerns a hypothetical equality case. If the surface claim of [CD] or [PW1] is correct, its hypothesis never holds on these surfaces. Its proof does not use those claims.

**Corollary.** Suppose the $u_j$ are exact eigenfunctions and their phase limit has entropy $1/2$. Let $f$ be any fixed continuous function on $\Omega$ for which $\liminf_j\|f(B)u_j\|>0$. Then **every** phase limit of the normalized $f(B)u_j$ also has entropy $1/2$.

**Proof.** Pass to any subsequence giving the chosen filtered limit and a joint-law limit. Use the Hilbert space of §3 and the closed cyclic subspace $\mathcal C=\overline{\{p(B)u:p\text{ a cylinder polynomial}\}}$. Every unit vector $v\in\mathcal C$ has an invariant phase law with entropy at least $1/2$, by the diagonal selection of §7 applied to polynomial approximations to $v$. This uses the exact eigenfunction hypothesis.

Let $X_0$ consist of points whose forward empirical measures under the time-one map converge. On $X_0$ define $H(x)$ as the entropy of that empirical limit, and extend by zero elsewhere. This is a bounded Borel function. Indeed convergence and the limit map are Borel in the weak topology. On invariant measures entropy is the supremum of the rates for an increasing sequence of finite Borel partitions generating the Borel sets, each rate given by an infimum of normalized block entropies. The topological entropy is 1. For every invariant probability $\eta$, $X_0$ has full measure and $\int H\,d\eta=h(\eta)$ by the pointwise ergodic theorem and ergodic decomposition.

If $x,x'\in X_0$ correspond at a Hecke sphere then $H(x)=H(x')$. Lift the pair to a unit covector on the common finite cover in §2. Any subsequential empirical limit upstairs is invariant and projects to the two empirical limits. Both factors preserve entropy because the maps have finite fibres and intertwine the time-one maps. Explicitly, conditional on the entire base point there are at most $d_m$ possible lifted names of any length. Their conditional entropy is at most $\log d_m$, giving relative entropy zero by the factor entropy formula.

Put $A=P_{\mathcal C}E(H)|_{\mathcal C}$, using orthogonal projection. We claim $A$ commutes with every $B_p$ on $\mathcal C$. Indeed for $v,w\in\mathcal C$,

$$
 \langle E(H)v,S_p w\rangle
 =\langle E_{Y_p}(H\circ a)a^*v,b^*w\rangle
 =\langle a^*v,E_{Y_p}(H\circ b)b^*w\rangle
 =\langle S_p v,E(H)w\rangle .
$$

For the middle equality, $a^*v$ is phase-supported over $a^{-1}X_0$ and $b^*w$ over $b^{-1}X_0$, by invariance of the original phase laws and the intertwining in §3. The two functions agree on this intersection. This proves the claim since $S_p=pB_p$ preserves $\mathcal C$.

Now $A-\tfrac12 I$ is positive on $\mathcal C$ and its quadratic form vanishes at $u$, so it kills $u$. Commutation and cyclicity make it zero on all of $\mathcal C$. In particular it kills the normalized $f(B)u$, whose phase law is the chosen limit by uniform approximation. $\square$

## 8. Scope, public gap claims and a realization result

### Comparison with public gap claims

Three public records claim strict gaps above the half-entropy bound. We read the Yale event page, the two Zenodo records, and the theorem statements in the two `main.tex` source files attached to those records. We did not check the proofs. None of the three records shows peer review or a journal.

* [CD] is a colloquium abstract. The talk was at Yale on Monday, 7 December 2026. The speaker is Alex Cohen (New York University), joint with Semyon Dyatlov. The abstract states an improvement of the Anantharaman–Nonnenmacher bound $1/2$ to $1/2+c$ for some universal $c>0$, for semiclassical measures on compact hyperbolic surfaces. The stated method is projection theory, in particular Shmerkin's nonlinear version of Bourgain's projection theorem. The page links no paper.
* [PW1] is a Zenodo preprint by Qian Peng and Peiwei Wu, version 1.2.0, dated 27 December 2026. It claims $h_{\mathrm{KS}}(\mu,G^1)\ge(\tfrac12+e_g)D_\mu\ge\tfrac12D_\mu+\varepsilon_g$ on every smooth closed surface with Anosov geodesic flow. It covers eigenfunctions and $o(h/\log(1/h))$ quasimodes. The constants $e_g,\varepsilon_g>0$ depend only on the metric, and no numerical value is given. There $D_\mu$ is the mean positive Lyapunov exponent. In curvature $-1$ with our time normalization $D_\mu=1$, so the claim reads $h(\mu)\ge\tfrac12+\varepsilon_g$ on our surfaces.
* [PW2] is a Zenodo preprint by the same authors, version 2.0.0, dated 27 December 2026. It claims $h_{\mathrm{KS}}(\mu)\ge(d-1)/2+\epsilon_d$ with an explicit positive rational $\epsilon_d$ on every closed real hyperbolic $d$-manifold with $d\ge3$. It covers eigenfunctions and $o(h/|\log h|)$ quasimodes. It does not treat surfaces.

The claims of [CD] and [PW1] each cover all surfaces of Theorem 1. If either is correct, $h(\mu)>1/2$ for every sequence of exact eigenfunctions there, whatever the value of $s$. Strictness for $s>0$ is then a special case, and we do not claim it as new.

Theorem 1 adds the following.

1. The decomposition (1) gives a Liouville component of mass at least $s$. It holds for all windows with $\epsilon_j\to0$ and uses no entropy input.
2. The excess $s/2$ in (2) is explicit. It is linear in $s$ and reaches $1/2$ at $s=1$, where $\mu=L$. The constants $c$ in [CD] and $\varepsilon_g$ in [PW1] have no stated value. So (2) is stronger than these claims exactly when $s/2$ exceeds the relevant constant. It is weaker for small $s$, and it gives nothing beyond $1/2$ at $s=0$.
3. The input is arithmetic. The parameter $s$ is read from Hecke spectral data, for example through the observable formula (12).

The two kinds of bound combine. Let $s<1$. By Theorem 1, $\mu_a$ is a semiclassical measure of exact eigenfunctions in the same eigenspaces. If the claim of [CD] is correct, apply it to $\mu_a$. Affinity of entropy then gives

$$
 h(\mu)\ \ge\ s+(1-s)\big(\tfrac12+c\big)\ =\ \tfrac{1+s}{2}+(1-s)c .
$$

The same holds with $\varepsilon_g$ in place of $c$ under the claim of [PW1]. This combined bound is conditional on those claims. It is not part of Theorem 1.

### Scope

The single-prime quasimode theorem [BL, Corollary 1.4] covers concentration near one Hecke eigenvalue. Finite combinations can also be treated by orthogonality and ergodicity. The criterion here allows continuous singular laws with no atoms, dependence across places with absolutely continuous marginals, and singularity undetectable by any finite projection.

For example, group an infinite enumeration of $P$ into consecutive pairs. At each $p$ let $g_p$ be a sign taking each value with $\Pi_p$-probability $1/2$, using a median cut. Replace the product on each pair $p,q$ by the probability with relative density

$$
 1+\tfrac12 g_p g_q ,
$$

independently across pairs. Call the resulting law $\nu_*$. Every single coordinate is unchanged, and every finite marginal is equivalent to its product reference. But the average of the sign products over the first $n$ pairs converges almost surely to $1/2$ under $\nu_*$ and to 0 under $\Pi$, by the strong law. Thus $\nu_*\perp\Pi$. A mixture $s\nu_*+(1-s)\Pi$ has exactly the singular mass in Theorem 1.

**Proposition 6.** Every probability $\zeta$ on $\operatorname{supp}\Pi$ occurs as the limiting Hecke law of some unit vectors in shrinking frequency windows as in Theorem 1. In particular the preceding pure singular example is realized by equidistributing quasimodes.

**Proof.** First construct window vectors with limiting law $\Pi$. Choose an oriented geodesic upstairs with trivial projective stabilizer among the countably many elements of $\Lambda$. This is possible by taking its forward endpoint outside the countable set of boundary fixed points of noncentral elements. Work in upper half-plane coordinates adapted to this geodesic, with metric $dt^2+e^{2t}dy^2$, where the central orbit has $y=0$ and positive covector $dt$. Such coordinates follow by setting the usual height to $e^{-t}$ and directing the central orbit downward.

For each integer $j\ge2$ use the compact central segment $|t|\le j$ in the unit cotangent bundle upstairs. Its nonidentity projective lattice translates miss it, and the projected segment in $X$ has no pair related by any $1<m\le j$ in $\mathcal N$. Indeed any such coincidence would give an element preserving the oriented geodesic, since a unit tangent determines the full oriented geodesic. A central element can only occur at $m=1$. By proper discontinuity and compactness the projection is injective on a neighborhood of the lifted segment. By closedness of the finitely many finite correspondences the projected neighborhood can also be taken disjoint from its indicated Hecke images. Choose $w_j>0$ so that the whole strip $|t|\le j, |y|\le w_j$ with covector $dt$ lies therein.

Take smooth cutoffs $\chi,\psi$ compactly supported in $(-1,1)$ of unit $L^2(\mathbb R)$ norm. Use the wave

$$
 f_{j,r}=(jw_j)^{-1/2}\chi(t/j)\psi(y/w_j)e^{-t/2}e^{irt}
$$

upstairs, pushed to $M$ by summing on the fibres, with $j$ fixed while $r\to\infty$. Its squared norm upstairs is one by the volume form. Downstairs the norm tends to one. Indeed there are finitely many overlapping translates for fixed $j$ and distinct sheets have different phase differentials on overlaps by injectivity on the lifted phase strip. Off-diagonal integrals are $O_j(r^{-N})$ for every $N$ by nonstationary phase with a finite chart partition. The same reasoning on the correspondence covers makes $\langle S_m f_{j,r},f_{j,r}\rangle=o_j(1)$ for the indicated nonidentity spheres, using the pushed functions.

In these coordinates $-\Delta=-\partial_t^2-\partial_t-e^{-2t}\partial_y^2$. After subtracting $r^2$, the only term growing with $r$ has amplitude $-2ir\,\chi'(t/j)/j$ in place of $\chi(t/j)$. Its pushed norm divided by $r$ tends to $2\|\chi'\|_2/j$ by the same calculation. The remaining terms are bounded for fixed $j$. Since $|\lambda-r|\le|\lambda^2-r^2|/r$ for $\lambda\ge0$, we can choose $r_j\to\infty$ so that the normalized pushed functions have frequency residual at most $(2\|\chi'\|_2+1)/j$ and their first indicated nonidentity $B_m$ moments have magnitude at most $1/j$. Project to the window of radius $j^{-1/2}$ and normalize. By the spectral theorem this costs $O(j^{-1/2})$ in norm. Thus each fixed nonidentity moment tends to zero. By (4) and density, the resulting laws tend to $\Pi$.

Finally probabilities of the form $|f|^2\Pi/\int |f|^2\,d\Pi$ for cylinder polynomials $f$ are weakly dense in probabilities on $\operatorname{supp}\Pi$. Approximate finite atomic probabilities by mixtures of normalized restrictions to small positive-measure neighborhoods, then approximate the square roots of their densities in $L^2(\Pi)$. For each fixed polynomial applying the normalized filter to the preceding window sequence gives that limiting law by continuous functional calculus. Diagonal selection over the filters realizes $\zeta$, preserving the shrinking windows. $\square$

This construction allows windows much wider than a single eigenspace. It does not give singular continuous limiting laws in exact eigenspaces. It also shows that the spectral test alone gives no uniform gap. The unfiltered construction has law $\Pi$, and the argument does not bound the singular mass away from zero for arbitrary exact eigenfunctions. The uniform gaps claimed in [CD] and [PW1] come from other methods.

## 9. References and verification boundary

* [AN] [Half-delocalization of eigenfunctions for the Laplacian on an Anosov manifold](https://arxiv.org/abs/math-ph/0610019), Theorem 1.2.
* [CD] A. Cohen (New York University), joint with S. Dyatlov, [An improved entropy bound for compact hyperbolic surfaces](https://calendar.math.yale.edu/event/improved-entropy-bound-compact-hyperbolic-surfaces), Yale Mathematics Colloquium, Monday 7 December 2026, KT 101. Talk abstract only.
* [PW1] Q. Peng and P. Wu, [A strict half-Ruelle entropy gap on closed Anosov surfaces](https://doi.org/10.5281/zenodo.25700789), Zenodo preprint, version 1.2.0, 27 December 2026, DOI 10.5281/zenodo.25700789.
* [PW2] Q. Peng and P. Wu, [A uniform gap above half entropy for quantum limits on closed hyperbolic manifolds](https://zenodo.org/records/25679080), Zenodo preprint, version 2.0.0, 27 December 2026, DOI 10.5281/zenodo.25679080.
* [BL] [Joint quasimodes, positive entropy, and quantum unique ergodicity](https://arxiv.org/abs/1112.5311), especially §§1, 3–4.
* [Li] [Invariant measures and arithmetic quantum unique ergodicity](https://annals.math.princeton.edu/wp-content/uploads/annals-v163-n1-p03.pdf), Annals of Mathematics 163 (2006), 165–219, especially §§3–7 and the Appendix.
* [V] [Quaternion Algebras](https://jvoight.github.io/quat-book.pdf), Chapter 28 on strong approximation.
* [Z] [Semiclassical Analysis](https://math.jhu.edu/~lindblad/633/Zworski_final.pdf), Chapters 4 and 14.
* For context see [Macroscopic limits of chaotic eigenfunctions](https://arxiv.org/abs/2109.09053) and [Quantum ergodicity and semiclassical measures](https://arxiv.org/abs/2606.12098).

The accompanying exact checks exercise the finite algebra, bounds and examples in this argument. The infinite-dimensional steps, measure rigidity, ergodic theorems and cited analytic inputs require mathematical review. The checks do not test [CD], [PW1] or [PW2].

Status relative to PC-7032. The card lists the problem as open, last checked 2026-12-02. That date is before the talk date of [CD] and the posting dates of [PW1] and [PW2]. [CD] and [PW1] claim the strict inequality on every closed hyperbolic surface. [PW2] claims it on every closed real hyperbolic manifold of dimension $d\ge3$. If correct, these claims together show that equality $h_{\mathrm{KS}}(\mu)=(n-1)/2$ cannot occur for any $n\ge2$. For surfaces, the gap constants are not explicit. The public records show no peer review, and we have not checked the proofs. Theorem 1 does not depend on these claims and does not settle the question by itself. With our method alone, the case $s=0$ stays open. This is the case in which every limiting joint law is absolutely continuous. Our method also says nothing about non-arithmetic surfaces.
