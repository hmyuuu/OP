# Hecke spectral singularity forces Liouville mass

**Partial Result for [PC-7033](https://openrsi.foundation/openrsi-physics/commons/p/PC-007033/)**

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

**Abstract.** On a compact quaternionic hyperbolic surface we bound the Liouville component of a Laplace quantum limit from below by the singular mass of a limiting joint Hecke spectral measure. The reference measure is a product of tree Plancherel laws. We prove that localizing a wave to a set with sufficiently few Hecke returns yields square-summable spherical moments. This excludes such sets for a singular joint law. Applied to finite-return sets and to a low-complexity part of a putative zero-entropy component, the same estimate supplies both hypotheses of measure rigidity. For quasimodes of frequency error tending to zero we determine the possible Liouville weights at each law in the tempered box.

## 1. Statement

Let $D$ be a quaternion division algebra over $\mathbb Q$ split over $\mathbb R$, with maximal order $R$. Use a real splitting to form the image $\Gamma$ of $R^1$ (reduced norm one) in $G=\mathrm{PSL}_2(\mathbb R)$. Assume $\Gamma$ is torsion free. Then $M=\Gamma\backslash\mathbb H$ is a closed hyperbolic surface, with $X=S^*M=\Gamma\backslash G$ and Haar probability $L=\mu_L$. We take curvature $-1$. Write $g_t$ for geodesic flow and $P=-\Delta_M\ge 0$.

Fix **any nonempty finite set** $S$ of split finite primes of $D$. Use the **unnormalized** self-adjoint Hecke operators
$$
 A_p u(z)=\sum_{\alpha\in R^1\backslash R(p)} u(\alpha z),\qquad
 R(m)=\{\alpha\in R:\operatorname{nrd}\alpha=m\}.
$$
Here and below prime products without explicit ranges use $p\in S$, and positive-norm elements act projectively. Each $A_p$ has degree $p+1$. Put $I=\prod_{p\in S}[-p-1,p+1]$. For a unit vector $u$ let $\sigma_u$ be its joint spectral probability on $I$, so that
$$
 \int F\,d\sigma_u=\langle F(A)u,u\rangle .
$$
The reference probability $\pi=\bigotimes_{p\in S}\pi_p$ uses the adjacency spectral law at a vertex of the $(p+1)$-regular tree,
$$
 d\pi_p(x)=\mathbf1_{\{|x|\le 2\sqrt p\}}
 \frac{(p+1)\sqrt{4p-x^2}}{2\pi_{\rm circ}((p+1)^2-x^2)}\,dx ,
$$
where $\pi_{\rm circ}$ is the circular constant. Write $s(\sigma)$ for the mass of the singular part of $\sigma$ relative to $\pi$, and $w(\mu)=\max\{a:\mu\ge aL\}$.

**Theorem 1.** Suppose $\|u_j\|_2=1$, $h_j\downarrow0$ and
$$
 \|(h_j^2 P-1)u_j\|_2=o(h_j).                                      \tag{1}
$$
Along any subsequence with semiclassical limit $\mu$ and weak spectral limit $\sigma_{u_j}\to\sigma$,
$$
                         \boxed{w(\mu)\ \ge\ s(\sigma).}             \tag{2}
$$
In particular this holds for **exact** eigenfunctions with $h_j^{-2}$ their eigenvalues. Within each eigenspace, $\sigma_{u_j}$ simply assigns to each joint Hecke eigenvalue tuple the squared norm of the orthogonal projection onto its joint eigenspace. It is the **weak limit** of these measures whose singular mass enters (2). A wholly singular joint law forces $\mu=L$. No rate of spectral concentration and no upper bound on the number of distinct Hecke eigenvalues is required.

**Theorem 2.** For the larger class (1) the entire possible range of $w$ at a prescribed joint law $\sigma$ supported on $J=\prod_p[-2\sqrt p,2\sqrt p]$ is
$$
                              [s(\sigma),1].
$$
This realization theorem only concerns quasimodes. Its lower endpoint construction uses waves concentrating near a closed geodesic and does not produce exact eigenfunctions.

**Consequences.**

* If $B$ is a closed $\pi$-null set and $\epsilon_j\to0^+$, then
  $w(\mu)\ge\limsup_j\sigma_{u_j}(B_{\epsilon_j})$ along the sequence defining $\mu$. Pass to a subsequence realizing the limsup and a spectral limit, then use the closed-set inequality on every fixed closed neighborhood. For example, $\|Q(A)u_j\|\to0$ for any one fixed nonzero polynomial $Q$ implies equidistribution, since $Q^{-1}(0)$ is Lebesgue null. This includes $A_p/\sqrt p-A_q/\sqrt q$ for distinct primes. A concrete law on that diagonal with two absolutely continuous marginals is the law of $(\sqrt p\,t,\sqrt q\,t)$ for $t$ uniform on $[-1,1]$. Section 7 realizes such laws under (1).
* If an exact eigenfunction limit has $w(\mu)=0$, **every** corresponding finite-prime joint limit is absolutely continuous with respect to its product tree law. Section 6 gives a further consequence inside the very same Laplace eigenspaces.
* For one prime, a joint $o(1)$ Hecke quasimode as in [Brooks–Lindenstrauss, Corollary 1.4](https://arxiv.org/pdf/1112.5311) gives point masses upon taking subsequences of the Hecke laws. The new step here is to handle arbitrary singular spectral type, including atomless measures, by proving absolute continuity of the spectra seen on sets of small orbit complexity. We use their tube-counting idea and [Lindenstrauss's measure classification, Theorem 1.1](https://annals.math.princeton.edu/wp-content/uploads/annals-v163-n1-p03.pdf). We give the product-prime count and the spectral argument below.

The method gives no positive lower bound when all tested limits are absolutely continuous. It requires the arithmetic correspondences. The general [Liouville-weight question, Conjecture 4.4](https://arxiv.org/pdf/2109.09053) remains open.

## 2. Arithmetic leaves and the polynomial basis

We spell out the arithmetic model to check the hypotheses of measure classification. We use the standard compact quaternionic surface construction as in [Brooks–Lindenstrauss, §1](https://arxiv.org/pdf/1112.5311) and the local maximal-order description, norm theorem and strong approximation in [Voight, *Quaternion Algebras*, Chapters 13–14 and Theorems 14.7.4, 28.2.10](https://jvoight.github.io/quat-book.pdf). As a concrete example, take ramification exactly at $2,13$ (existence by Theorem 14.1.3 there). A nontrivial projective elliptic element would have integral trace $0$ or $\pm1$ in $R^1$. It would generate $\mathbb Q(i)$ or $\mathbb Q(\sqrt{-3})$. Both split at 13 and hence cannot embed in the division algebra at 13.

Let $H=\prod_{p\in S}\mathrm{PGL}_2(\mathbb Q_p)$ and $K=\prod_{p\in S}\mathrm{PGL}_2(\mathbb Z_p)$ using splittings taking $R_p$ to the integral matrices. The vertices $H/K$ are tuples of homothety classes of lattices, with root $o$ given by the standard lattices. In one coordinate neighbors are the $p+1$ index-$p$ sublattices up to homothety. By elementary divisors a vertex at distance $n$ has a unique representative inside the standard lattice with invariants $(1,p^n)$. Indeed, of its neighbors for $n>0$ exactly one moves toward the root (the intermediate superlattice of index $p$ in the cyclic quotient), the other $p$ move out. This gives the regular tree.

Write $R[1/S]$ for the order with all primes in $S$ inverted. Let $\Lambda$ be the projective image in $G\times H$ of the positive-norm units of $R[1/S]$. The real projection is injective, since a rational quaternion scalar over $\mathbb R$ is rational scalar. Multiply a representative by a product of integral powers of primes in $S$ to make it integral and primitive at the primes in $S$. Its norm then equals $m=\prod p^{n_p}$ where $\mathbf n$ is the distance tuple from $o$ to its translate. In particular the stabilizer of $o$ projects to $\Gamma$. This also proves discreteness since $K$ is open and $\Gamma$ discrete.

The action on vertices is transitive. For a tuple at distances $\mathbf n$, choose local integral matrices of determinant $m$ giving the chosen lattices, adjusting bases by units. At all other finite places choose units of norm $m$ by local norm surjectivity on maximal-order units. Take a rational quaternion $b$ of norm $m$ by Hasse–Schilling. The resulting finite adelic tuple multiplied on the left by $b^{-1}$ has norm one. Approximate it by a rational norm-one element $c$ by strong approximation, closely enough that $bc$ gives the chosen lattices at $S$ and is a unit outside $S$. These are open conditions in the finite adelic norm-one group after translation. Thus $bc$ represents the required element.

Consequently
$$
 X\simeq \Lambda\backslash(G\times H)/K .
$$
The leaf through $x=\Gamma g$ is parametrized injectively by vertices $\lambda^{-1}o\mapsto\Gamma\lambda_\infty g$. This follows from the stabilizer and real injectivity just proved. The distance-$\mathbf n$ correspondence $C_{\mathbf n}$ on $X$ consists of the primitive norm-$m$ translates, once each. It is symmetric, with constant degree
$$
 d_{\mathbf n}=\prod_p d_{p,n_p},\qquad d_{p,0}=1,\quad
 d_{p,n}=(p+1)p^{n-1}\quad(n\ge1).
$$
On the base use the same branches with multiplicities. For the covering description compare [Zelditch, §6.3](https://arxiv.org/pdf/1308.1117). Each correspondence comes from a finite union of diagrams of local-isometry coverings $M\xleftarrow{r_1}Y\xrightarrow{r_2}M$. In fact for a double coset $\Gamma\alpha\Gamma$ take $Y=(\Gamma\cap\alpha^{-1}\Gamma\alpha)\backslash\mathbb H$, with maps $z,\alpha z$. The degrees are finite by the orbit counts for $\alpha$ and its inverse. On cospheres these maps give the ordered pairs of $C_{\mathbf n}$. Thus the sum operator $H_{\mathbf n}=(r_1)_*r_2^*$ is self-adjoint and commutes with $P$, where pushforward sums over fibers. The degree bound gives $\|H_{\mathbf n}\|\le d_{\mathbf n}$.

The product-tree path identities, first on $X$ and then on functions from $M$, give commuting $A_p$ and
$$
 H_{\mathbf n}=\prod_{p}P_{p,n_p}(A_p),\qquad
 P_{p,0}=1,\quad P_{p,1}=x,\quad P_{p,2}=x^2-(p+1),\quad
 P_{p,n+1}=xP_{p,n}-pP_{p,n-1}\quad(n\ge2).                         \tag{3}
$$
The notation $P_{p,n}$ denotes polynomials, distinguished by the indices from the Laplacian $P$. Put $b_{\mathbf n}=(\prod_p P_{p,n_p})/\sqrt{d_{\mathbf n}}$. These form an orthonormal polynomial basis in $L^2(\pi)$, because on the trees they send the root vector to normalized sphere indicators and their span is all polynomials. For the density displayed in §1, the forward branch resolvent satisfies $f=(z-pf)^{-1}$ by removing its root, with $f\sim1/z$. The root resolvent is $(z-(p+1)f)^{-1}$. Substitution of $f=(z-\sqrt{z^2-4p})/(2p)$ and Stieltjes inversion give the stated density (no poles off the cut or at its endpoints).

**Moment test.** If a finite positive measure $\tau$ on $I$ has $\sum_{\mathbf n}|\int b_{\mathbf n}\,d\tau|^2<\infty$, then $\tau\ll\pi$. The coefficients define $f\in L^2(\pi)$, and $f\pi$ agrees with $\tau$ on all polynomials, hence on $C(I)$. This also rules out mass outside $J$.

## 3. A spectral measure for a Borel piece of phase space

Suppose $\mu,\sigma$ are as in Theorem 1. We will need the following statement for **arbitrary Borel** $E\subset X$. Let
$$
 D_{\mathbf n}(E)=\sup_{x\in X}\#(C_{\mathbf n}(x)\cap E).
$$
There is a positive measure $\tau_E$ on $I$ of mass $\mu(E)$ with
$$
 \left|\int b_{\mathbf n}\,d\tau_E\right|
 \le \frac{D_{\mathbf n}(E)}{\sqrt{d_{\mathbf n}}}\,\mu(E),\qquad
 \mu(E)\le\sqrt{\sigma(B)\tau_E(B)}
             +\sqrt{\sigma(I\setminus B)\tau_E(I\setminus B)}         \tag{4}
$$
for every Borel $B\subset I$. In particular, when $\sigma\perp\pi$,
$$
 \sum_{\mathbf n}D_{\mathbf n}(E)^2/d_{\mathbf n}<\infty
 \quad\Longrightarrow\quad \mu(E)=0.                                \tag{5}
$$

Here are details establishing (4). We use the standard semiclassical calculus for compact manifolds (e.g. [Dyatlov, §2](https://arxiv.org/pdf/2109.09053) and [Zworski, *Semiclassical Analysis*, Chapters 5, 9 and 14](https://math.jhu.edu/~lindblad/633/Zworski_final.pdf)). Condition (1) implies characteristic support, no loss of mass by ellipticity, and flow invariance by the commutator identity divided by $h_j$. The symbol $|\xi|^2$ generates twice unit-speed flow on $X$. Polarization gives the corresponding cross measures for bounded families at the same energies, invariant if both residuals are $o(h_j)$. The matrix of measures is positive by testing all constant linear combinations. In particular a cross measure $\eta$ with diagonal measures $\nu_1,\nu_2$ satisfies
$$
 |\eta|(U)\le\sqrt{\nu_1(U)\nu_2(U)}
$$
on Borel sets, by positivity and Cauchy–Schwarz over finite partitions.

On every covering diagram in §2 take the pair $r_i^*u_j$ and pass to one common subsequence for all the countably many diagrams. Write $\eta_{\mathbf n}$ for the cross measure with $r_2$ in the first slot and $r_1$ in the second (inner products linear in the first slot). Write $\rho_i:S^*Y\to X$ for the induced maps. The diagonal measures are $\rho_i^*\mu$, using **counting** pullback. Indeed on a single sheet one can use identical coordinates on source and target and then sum by partition of unity. With the same argument, for a fixed smooth compactly supported symbol $a$ on $T^*M$, $v_j=\operatorname{Op}_{h_j}(a)u_j$ satisfies
$$
 \lim_j\langle H_{\mathbf n}v_j,v_j\rangle
 =\int (a\circ\rho_2)\overline{(a\circ\rho_1)}\,d\eta_{\mathbf n}.   \tag{6}
$$
In this formula symbols are restricted to the unit shell. To see the identity, unfold the left side as the pairing of the two pullbacks of $v_j$ on $Y$. In each chart the pullback applies the same operator with pulled-back symbol, modulo $o(1)$ on bounded vectors by pseudolocality and change of coordinates. Composition gives the displayed symbol. Only fixed finite coverings and fixed symbols occur in this step.

Choose real smooth symbols $a_k$ bounded by one with restrictions tending to $\mathbf1_E$ in $L^2(\mu)$, by regularity, smooth approximation and extension from the shell. For $v_j=\operatorname{Op}_{h_j}(a_k)u_j$ the spectral measures (defined without renormalizing) converge at fixed $k$ by (6), polynomial density and convergence of the masses. As $k\to\infty$ the right side of (6) tends to $\eta_{\mathbf n}(\rho_1^{-1}E\cap\rho_2^{-1}E)$. Indeed the error in either factor is bounded using the matrix Cauchy–Schwarz inequality with the corresponding diagonal pullback, and each degree is fixed. Explicitly that inequality for a product $f_2\overline f_1$ bounds the integral by $\prod_i\|f_i\|_{L^2(\rho_i^*\mu)}$, by taking densities relative to the sum of the diagonals. No regularity of $\partial E$ is needed. We obtain $\tau_E$ by a second weak limit, of mass $\mu(E)$. Each diagonal pullback gives the intersection mass at most $D_{\mathbf n}(E)\mu(E)$ by counting fibers and symmetry. Division by $\sqrt{d_{\mathbf n}}$ proves the first bound in (4).

For the second bound, keep the pair $(u_j,v_j)$ in the two limits. Its matrix of joint spectral measures is positive, with bounded masses, so after subselection it has diagonals $\sigma,\tau_E$ and cross mass $\lim_k\int a_k\,d\mu=\mu(E)$. Split this limiting cross measure over $B$ and its complement and use positivity. This proves (4). For (5), the moment test gives $\tau_E\ll\pi$ and one takes $B$ carrying $\sigma$ with $\pi(B)=0$. In particular $E$ can be tested even when it is dense and Haar null.

## 4. A singular spectral law implies recurrence and positive entropy on almost every component

Throughout this section let $\sigma\perp\pi$.

### 4.1. Recurrence

A Borel set meeting each leaf in at most one point satisfies (5) since $\sum_{\mathbf n}1/d_{\mathbf n}<\infty$. Now let $U\subset X$ be Borel. The points of $U$ on whose leaves $U$ is finite form a countable union of sets of this kind. To see this, first restrict to $x\in U$ such that all returns to $U$ lie in the finite ball of radius $r$ about $x$, with $r$ a positive integer and distance the sum of tree distances. This is Borel by the countable family of finite covering correspondences. The finitely many nonidentity correspondences of radius at most $r$ are compact and disjoint from the diagonal in $X^2$. Intersect the restricted set with a countable cover by open sets of small enough diameter to avoid those pairs. Each intersection meets any leaf at most once. Taking all $r$ proves the assertion. Thus almost every point of $U$ returns arbitrarily far in its leaf, which is $H/K$-recurrence in [Lindenstrauss, Definition 2.3](https://annals.math.princeton.edu/wp-content/uploads/annals-v163-n1-p03.pdf). Completed measurable sets follow by taking Borel subsets of full relative measure.

### 4.2. Counting translates in a thin tube

Write $a_t=\operatorname{diag}(e^{t/2},e^{-t/2})$, so $g_t x=xa_t$. Fix a small identity neighborhood $V$ in $G$, lifted near $1$ in $\mathrm{SL}_2(\mathbb R)$, and put
$$
 V(\epsilon)=\{v\in V: |v_{12}|,|v_{21}|\le\epsilon\}.
$$
There is $c>0$ such that uniformly for $x,z\in X$ and $m=\prod p^{n_p}$,
$$
 \#(C_{\mathbf n}(x)\cap zV(c m^{-2}))\le\prod_p(2n_p+1).             \tag{7}
$$
This is a fixed-norm product version of the tube bound in [Brooks–Lindenstrauss, Lemma 4.1](https://arxiv.org/pdf/1112.5311). We detail the discreteness argument using the **matrix** commutator.

Lift $x,z$ in a fixed compact set of representatives. If there are hits, choose distinct representatives $\alpha_i\in R(m)$ for them, absorbing left units and signs, so that
$$
 m^{-1/2}\alpha_i x=zv_i,\qquad v_i\in V(c m^{-2}).
$$
We identify real quaternions with matrices. Put $\beta_i=\bar\alpha_1\alpha_i\in R$, of norm $m^2$, so $\beta_i/m=xv_1^{-1}v_i x^{-1}$. The matrices $v_1^{-1}v_i$ have bounded entries and off-diagonals $O(c m^{-2})$. Their additive commutators are $O(c m^{-2})$ because the diagonal parts commute. Hence $\beta_i\beta_j-\beta_j\beta_i$ lies in the fixed lattice $R$ and has norm as a matrix $O(c)$, uniformly by compactness. Choose $c$ small enough that all such differences vanish.

If every $\beta_i$ is scalar, there is one projective point. Otherwise all lie in a common quadratic field $F$, the centralizer of any nonscalar one. Indeed a nonscalar quaternion in a division algebra has irreducible quadratic minimal polynomial and its centralizer has dimension two, as also seen after splitting over $\mathbb C$. They are integral in $F$. The ideals $(\beta_i)$ have absolute norm $m^2$, giving at most $\prod_p(2n_p+1)$ choices by prime ideal factorization. If two ideals agree, $\beta_i^{-1}\beta_j$ is a norm-one algebraic unit with integral trace. It is conjugate to $v_i^{-1}v_j$, so by choosing $V$ small its trace is within $1/2$ of $2$. It must equal $2$ and the unit must be $1$, since its difference from $1$ squares to zero in a field. This proves (7).

### 4.3. Excluding the zero-entropy part

We give the orbit covering argument since a lower bound on **total** entropy alone would not control every component. Choose a finite Borel partition $\mathcal P$ into sets of sufficiently small diameter. Points with the same $\mathcal P$-name at all integer times $-N,\ldots,N$ lie in a common
$$
                              zV(C e^{-N}).                           \tag{8}
$$
Indeed write one point as $zv$ with $v$ near the identity. At each sampled time the small relative element is unique by uniform injectivity on the compact quotient. Choose the diameter so small that conjugating any such small element by $a_{\pm1}$ keeps it in the injectivity neighborhood. By induction the relative elements are $a_{-k}v a_k$ for $|k|\le N$. The two end times bound both off-diagonals as claimed. The same conclusion holds if the names extend through $N-1$ instead of $N$, with a changed constant.

Suppose a positive part of the flow ergodic decomposition of $\mu$ has zero entropy for $g_1$. Let $\nu$ be the normalized integral over these components. Then $\nu\ll\mu$. We claim that for all sufficiently large $N$ there is a cover of **one fixed** Borel set $E$ of positive $\nu$-mass by at most $C_0 e^{N/8}$ names on $[-N,N-1]$.

Here is an elementary block argument for this claim. On the alphabet of $\ell$-blocks for $\mathcal P$, take empirical frequencies of consecutive disjoint blocks starting at $0,\ell,2\ell,\ldots$ and separately at $-\ell,-2\ell,\ldots$, reading each block forward. By Birkhoff applied to $g_{\pm\ell}$ they converge almost surely under each component $\xi$ to random distributions $q_\ell^\pm$. Their expectations are the $\xi$ distribution of the forward $\ell$-block. With natural logarithms and Shannon entropy $\mathcal H$, concavity gives
$$
 \int \mathcal H(q_\ell^\pm)\,d\xi
 \le \mathcal H_\xi\left(\bigvee_{i=0}^{\ell-1}g_i^{-1}\mathcal P\right).
$$
Divided by $\ell$ the right side tends to zero on the chosen components, and is bounded by $\log\#\mathcal P$. Integrate over components. For some fixed $\ell$ both limiting entropies are less than $\ell/64$ on a common positive-$\nu$ set. By convergence, on a positive-$\nu$ Borel subset $E$ the two empirical entropies are at most $\ell/32$ for every block count $k\ge k_0$, with one fixed $k_0$.

For $k=\lfloor N/\ell\rfloor$, each half-name has at most $(k+1)^{(\#\mathcal P)^\ell}$ empirical types, and at most $\exp(k\ell/32)$ block strings per allowed type. The latter follows by giving the letters their empirical probabilities, under which each such string has probability $\exp(-k\mathcal H)$. The leftover positions cost at most $(\#\mathcal P)^{2\ell}$ for the two halves. Absorb the fixed-degree polynomial into the slack between $e^{N/16}$ and $e^{N/8}$ to obtain the claim.

Now take $N=\lceil 2\log m+C_1\rceil$ with $C_1$ large enough for (7) and (8). Therefore
$$
 D_{\mathbf n}(E)\le C_2 m^{1/4}\prod_p(2n_p+1),\qquad
 \sum_{\mathbf n}\frac{D_{\mathbf n}(E)^2}{d_{\mathbf n}}
 \le C_2^2\prod_{p\in S}\sum_{n\ge0}(2n+1)^2 p^{-n/2}<\infty ,        \tag{9}
$$
using $d_{\mathbf n}\ge m$. This contradicts (5) because $\nu(E)>0$. Thus almost every flow component has positive entropy. All estimates in this subsection are for the limiting measures. There is no exchange between an increasing Hecke radius and the semiclassical limit.

## 5. Rigidity and the singular mass inequality

Apply [Lindenstrauss, Theorem 1.1](https://annals.math.princeton.edu/wp-content/uploads/annals-v163-n1-p03.pdf) in the presentation of §2, taking the inverse image of $\Lambda$ under $\mathrm{SL}_2(\mathbb R)\to G$ on the first factor. It is discrete with trivial intersection with the finite-place factor, which is a finite product of algebraic groups over local fields. The diagonal action is the geodesic flow up to parametrization, $K$ is compact, and §4 gives precisely recurrence and positive entropy on almost every ergodic component. The resulting measure is invariant under the real factor, whose action on $X$ is transitive. Thus $\mu=L$ whenever $\sigma\perp\pi$.

Let now $s=s(\sigma)\in(0,1)$, and let $B$ be a $\pi$-null carrier of the singular part. There are joint spectral projections $E_j=\mathbf1_{B_j}(A)$ such that
$$
 \sigma_{E_j u_j}\ \longrightarrow\ \mathbf1_B\sigma,\qquad
 \sigma_{(1-E_j)u_j}\ \longrightarrow\ \mathbf1_{I\setminus B}\sigma.     \tag{10}
$$
Indeed approximate $B$ in $\sigma$-measure by continuity sets $F_k$ for $\sigma$. These exist by taking small open neighborhoods of compact inner approximations, avoiding the countably many radii with positive boundary mass. For fixed $k$ weak convergence holds after restriction to $F_k$. Diagonalize on a countable dense family in $C(I)$ using $B_j=F_{k(j)}$ with $k(j)$ increasing sufficiently slowly. Direct projection onto $B$ at finite $j$ need not work.

The two projected vectors are orthogonal and obey (1) after normalization since the projections commute with $P$ and both limiting norms are positive. The first has normalized phase limit $L$ by the singular case. Pass to limits for the second and for the cross measure. The cross measure is flow invariant and absolutely continuous relative to $L$ by the matrix inequality in §3. By geodesic-flow ergodicity of $L$ on a closed hyperbolic surface it is a constant times $L$, and orthogonality makes the constant zero. Hence
$$
                         \mu=sL+(1-s)\mu'
$$
with $\mu'$ a probability measure. The cases $s=0,1$ are immediate or already proved. This proves Theorem 1.

## 6. An obstruction inside exact eigenspaces

Assume now $u_j$ are exact eigenfunctions and $w(\mu)=0$. The Lebesgue decomposition relative to $L$ is invariant, so by ergodicity its absolutely continuous density is constant. Thus $\mu\perp L$. Choose an $L$-null Borel carrier and saturate it by the Hecke leaves for $S$, obtaining a common $L$-null Borel set $Z$. This is a countable union of images through finite local-isometry correspondences, with Borel images by splitting into sheets.

For every fixed integer $r\ge1$ and $p\in S$, eventually
$$
 V_{j,r}=\operatorname{span}\{u_j,A_pu_j,\ldots,A_p^{r-1}u_j\}
$$
has dimension $r$ in the same Laplace eigenspace, and **every** phase limit of unit vectors from these subspaces gives $Z$ full mass. Indeed every subsequential spectral limit is absolutely continuous relative to $\pi$ by (2). Its $p$-marginal gives a positive definite moment matrix on polynomials of degree $<r$, since a nonzero such polynomial has finitely many roots. By compactness the finite-$j$ Gram matrices have a uniform positive lower bound for fixed $r$. Thus the coefficients of any unit vector in the indicated basis remain bounded. More generally the same conclusion holds with the powers replaced by **any fixed linearly independent family of polynomials in all the operators**. Indeed a nonzero polynomial has a Lebesgue-null zero set, and the joint limit is absolutely continuous with respect to Lebesgue measure.

For clarity, a fixed polynomial transform of a sequence with phase limit $\nu$ has all its limiting phase mass on the Hecke saturation of any Borel carrier of $\nu$. For a single $H_{\mathbf n}$, localize the output by a test operator of symbol $a$. On sheets, localization commutes with $(r_1)_*$ up to $o(1)$ if one pulls the symbol back by $\rho_1$. Fiberwise Cauchy–Schwarz then bounds the limiting squared norm by
$$
 d_{\mathbf n}\int |a\circ\rho_1|^2\,d(\rho_2^*\nu).
$$
This is domination by a measure, extending from continuous squares to Borel sets by regularity. Finite sums with bounded coefficients satisfy the corresponding finite-sum bound. Applying this with $\nu=\mu$ proves the assertion about $Z$. In particular a counterexample here would require arbitrarily large families in a single eigenspace whose fixed-dimensional superpositions remain singular in the limit.

## 7. Sharpness for quasimodes

We prove Theorem 2 by building a seed with spectral law $\pi$ and a periodic orbit as phase limit, then applying polynomial filters. The seed and all its fixed filters use the same $h_j$.

### 7.1. A seed without short Hecke coincidences

Take an oriented simple closed geodesic with lifted axis $x=0$ in upper half-plane coordinates $(x,y)=(x,e^t)$ after conjugation. Orient it toward infinity. Its primitive translation is dilation by $e^{\ell_0}$ for some $\ell_0>0$. A small collar of the axis injects modulo this cyclic stabilizer, by the tubular neighborhood theorem. Choose $c>0$ sufficiently small that the ray $(c,e^t)$, $t\ge0$, lies inside the collar. Require moreover that no nonidentity element of the real projection of $\Lambda$ fixes both $c$ and $\infty$. This omits at most countably many values, since each nonidentity element fixing infinity has at most one additional fixed boundary point.

For any fixed $T>1$ a thin strip $|x-c|<\delta$, $0<t<T$ projects injectively to $M$. Indeed choose $\delta<c$ small enough that the ratio $(c+\delta)/(c-\delta)$ is less than $e^{\ell_0}$ and the strip stays inside the collar. No two points are then related by a nontrivial stabilizing dilation. Let $f,\chi$ be smooth compactly supported unit $L^2$ functions on $(-1,1)$ and $(0,1)$, respectively. In this strip put
$$
 v_{T,r}=\delta^{-1/2} f((x-c)/\delta)\ T^{-1/2}\chi(t/T)
                  e^{(1/2+ir)t},\qquad \delta=r^{-1/4},\qquad
 h=(r^2+1/4)^{-1/2}.
$$
Extend by zero. The measure is $e^{-t}dx\,dt$, so the norm is one. Since $P=-\partial_t^2+\partial_t-e^{2t}\partial_x^2$,
$$
 \frac{\|(h^2P-1)v_{T,r}\|}{h}
 \le 2hr\,\|\chi'\|/T+h\|\chi''\|/T^2+
                  h e^{2T}\delta^{-2}\|f''\| .                       \tag{11}
$$
For fixed $T$, as $r\to\infty$ its phase measure is the probability on the oriented ray segment with density $T^{-1}|\chi(t/T)|^2dt$ and covector $dt$. Indeed its position density has that limit at $x=c$, while the norms of $hD_x v_{T,r}$ and $(hD_t-1)v_{T,r}$ tend to zero, with $D=-i\partial$. The ray segment in phase space has no pair in any $C_{\mathbf n}$ for $\mathbf n\ne0$. An isometry identifying oriented tangent vectors would identify both ideal endpoints, contrary to the choice of $c$ and the injective vertex parametrization. By unfolding as in (6) the nonidentity sphere moments therefore tend to zero. More explicitly for each nonidentity correspondence the two pulled-back diagonal phase measures are mutually singular, so every cross measure vanishes. Only characteristic localization is needed here, which holds at fixed $T$ by (11). The spectral law tends to $\pi$ by (3).

Let $T\to\infty$. The ray in phase space approaches the axis orbit at the same times, since after dilation by $e^{-t}$ the horizontal displacement is $ce^{-t}$. The weighted averages of a continuous periodic function with weight $T^{-1}|\chi(t/T)|^2$ converge to its period mean by subdivision into periods. The phase measures therefore tend to the normalized oriented closed-orbit measure $\nu_0$. Choose $T_j\to\infty$ and then $r_j$ sufficiently large for (11) to tend to zero and both weak limits to hold, by a countable test family. This gives the claimed seed $v_j$.

### 7.2. Filters and realization of the full interval

For a nonzero fixed polynomial $F$, the normalized vectors $F(A)v_j/\|F(A)v_j\|$ satisfy (1) and their limiting spectral law is
$$
                      |F|^2\pi/\|F\|_{L^2(\pi)}^2 .                 \tag{12}
$$
By the carrier estimate of §6 their phase limits all give full mass to the same $L$-null set $Z_0$, the $S$-Hecke saturation of the closed orbit.

First realize any probability $\lambda\ll\pi$ with zero Liouville weight. Take real polynomials $F_k$ of unit $L^2(\pi)$ norm tending in that norm to $\sqrt{d\lambda/d\pi}$. Along a common subsequence take the phase limits $\nu_k$ for the normalized filters. The distance between the normalized vectors for $k,l$ tends, as $j\to\infty$, to $\|F_k-F_l\|_{L^2(\pi)}$. Thus
$$
                    \|\nu_k-\nu_l\|_{\rm TV}
                       \le 2\|F_k-F_l\|_{L^2(\pi)}
$$
with the total variation norm of a signed measure. This follows by pairing their difference and sum against test symbols bounded by one, using the semiclassical squared-norm limit for each filtered vector, and passing to continuous tests. The limiting probability in total variation is still carried by $Z_0$. This step matters because $Z_0$ need not be closed. Now diagonalize slowly in $k$ along $j$, preserving (1) and both weak limits. Equation (12) gives $\lambda$.

Next realize **any** probability $\lambda$ supported on $J$ with phase limit $L$. Laws (12) are weakly dense there, since $\pi$ has full support on $J$, small neighborhoods approximate point masses after restriction and normalization, and square-root densities can be approximated by polynomials. For each finitely supported target first diagonalize in the filters and the seed index to obtain that spectral limit with residual (1). Its phase limit is necessarily $L$ by Theorem 1, because $\pi$ is atomless. For a general target approximate by finitely supported laws and diagonalize again. All these selections can be made on a subsequence of **any** prescribed subsequence of the seed indices. Each filter is held fixed while taking the inner limit, so no uniform operator norm for a varying family of polynomials is needed.

Finally, for $a\in[s(\sigma),1]$ write $\sigma=(1-a)\lambda_0+a\lambda_1$, with $\lambda_0\ll\pi$ the normalized absolutely continuous part when $1-a>0$. Subtracting $(1-a)\lambda_0$ leaves a positive measure of mass $a$. Omit zero-weight terms. Construct unit sequences $w_{0,j},w_{1,j}$ for these laws with phase limits carried by $Z_0$ and equal to $L$, respectively, selecting the second on a subsequence of the first. Their cross phase measures vanish by mutual singularity. Also $\langle F(A)w_{0,j},w_{1,j}\rangle\to0$ for each polynomial $F$, since every phase limit of the first transformed vector is still carried by $Z_0$ by §6. This proves vanishing of the cross spectral terms by polynomial density. The normalized sum with coefficients $\sqrt{1-a},\sqrt a$ now has the desired residual, spectral law and exact limiting Liouville weight $a$. This finishes the proof.

## 8. Scope of the verification

The proof is analytic. The accompanying verifier tests finite instances of the identities and estimates used here, including the tree normalization, product moments, a finite model of (4), commutator scaling, entropy counting, summability, filtering and the differential identity in (11). It does not verify the general theorems by finite sampling. The principal external rigidity input is [Lindenstrauss, Theorem 1.1](https://annals.math.princeton.edu/wp-content/uploads/annals-v163-n1-p03.pdf). Neither quantum unique ergodicity for arbitrary Laplace eigenfunctions nor the existence of exact eigenfunctions with diffuse limiting Hecke law is assumed or proved.

