# Derivative placement, the Gaffnian and charge response in a planar hierarchy

**PC-3598 · Partial Result**

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## 1. What is proved

For the positive two-level series at filling $2/(2k+1)$, $k\ge2$ even, I classify the **electronic rays** obtained by moving the one derivative of the second electron into fixed exponential factors. The classification uses one scalar $t$. At $2/5$ a particular real point splitting of the original fusion gives **exactly the fermionic Gaffnian for every even particle number**. It is distinct from the left derivative for every $N\ge4$ in the balanced planar sequence. An independent result below proves the common bulk filling directly in the normalized electronic measure.

The argument gives three levels of comparison.

* Equal $t$ gives identical electronic rays even with the specified second-type quasiholes, hence identical normalized density and Berry data at every size. This includes an explicit common-factor placement equivalent to the left derivative in a fixed redundant realization.
* For arbitrary $t$, including the Gaffnian value, I prove charge deficit $1/(2k+1)$ per second-type hole and a mutual winding coefficient $(k+1)/(2k+1)$ **in a growing-packet limit**. The same coefficients hold on average for two growing arrays of separated unit holes, with all physical separations diverging (§8.3). Both follow from the electronic norm after antisymmetrization. A single ordinary flux probe also has a common leading area response.
* Under the stated scale conditions the error in the packet theorem is small relative to packet size for charge and to the product of packet sizes for mutual winding. It gives no order-one braid phase for two elementary holes. No gap or gaplessness theorem is assumed. The Gaffnian identity reduces a necessary test of the conjecture to a concrete comparison, without deciding its outcome.

The main steps are the removal of a whole family of derivative terms (§2), independent coefficient extractions at pairs and triples (§3), the Gaffnian identification (§4), a two-sided norm bound uniform on the resulting growing linear space (§§5–6), and the observable consequences (§§7–8).

## 2. Fixed fusion and a normal form

### 2.1 Conventions and scope

Use chiral free fields with two-point function $-\delta_{ij}\log(z-w)$, write $V_p={:}\exp(i p\cdot\phi){:}$, and keep the planar Gaussian outside the derivatives. The holomorphic rule for primaries is a product of differences raised to pairwise scalar products. This is the convention of [arXiv:1601.01697, §V.A, (51)–(55)](https://arxiv.org/pdf/1601.01697#page=35). All electrons are finally antisymmetrized into one component.

Fix two electron charges $P,Q$ with Gram matrix and parameters
$$
 K=\begin{pmatrix}k+1&k\\ k&k+1\end{pmatrix},\qquad
 q=2k+1,\qquad g=q/2,\qquad \nu=2/q .
$$
The two groups $A,B$ have $a=n+M,\ b=n$ electrons, respectively, so $N=2n+M$, $n\ge1$. Take $M=0$ in the ground-state comparison. For probes take $M$ second-type holes at coordinates $w_s$ of multiplicities $m_s\ge1,\ \sum m_s=M$. This occupation choice makes $K(a,b)^T+(0,M)^T$ constant across groups. It is held fixed across all placements in any comparison. Write
$$
 H=(-kP+(k+1)Q)/q,\qquad
 (P\cdot H,Q\cdot H)=(0,1),\qquad
 f(z)=\prod_s(z-w_s)^{m_s}.
$$
These are insertions $V_{m_s H}$, with the hole-only scalar stripped off. This specifies a single-valued polynomial gauge, also at coincident holes. The dual-charge construction is described in [arXiv:0704.0570, §III.B](https://arxiv.org/pdf/0704.0570#page=9). Its interpretation as a physical localized excitation requires a separate argument.

The first electron is $V_P$. The second is
$$
 D_r={:}e^{i(Q-r)\cdot\phi}\,\partial e^{ir\cdot\phi}{:}
     ={:}i r\cdot\partial\phi\,e^{iQ\cdot\phi}{:}.
 \tag{1}
$$
The left derivative is $r=Q$. For a given comparison the two factors can be fixed once, with the derivative either outside both or on the second. Nonzero rescaling of $r$ rescales the local descendant, hence preserves the electronic ray. A derivative on any subproduct of normally ordered exponentials has the form (1), with $r$ their charge sum. The classification covers a uniform choice on $B$. Only those directions actually realized by the allowed factors need be retained if a factorization is prescribed.

There is a concrete same-fusion interpretation in the minimal two-boson plane. Put $L=Q-P$. Then $P\cdot L=-1,\ L^2=2$. In the triangular coordinates at $k=2$,
$$
 P=(\sqrt3,0),\qquad L=(-1/\sqrt3,\sqrt{5/3}).
$$
Thus $L$ is the dressed inverse hole in the parent construction, with the auxiliary charge already included. See [arXiv:1601.01697, §§V.C–D, especially (69)–(71)](https://arxiv.org/pdf/1601.01697#page=41). For fixed real $s$, the expansion of the **same** pole-subtracted product is
$$
 \epsilon V_P(z+(1+s)\epsilon)V_L(z+s\epsilon)
   = V_Q(z)+\epsilon D_{P+sQ}(z)+O(\epsilon^2).
 \tag{2}
$$
This follows by Taylor expansion inside the joint normal ordering. Changing the expansion point adds a multiple of $\partial V_Q$ to its first coefficient. The left prescription differentiates the leading fused field. The internal prescription uses the first coefficient. Equivalently, for $Q\cdot r\ne0$ choose once the orthogonal factors of $Q$ along $r$ and perpendicular to it. Differentiating the parallel exponential gives $(Q\cdot r/r^2)D_r$. This realizes the literal placement in (54) of the review with fixed axes for both prescriptions. No additional isolated vertex with the projected charge has to belong to the compactification lattice. The local field in (2) lies in the charge-$Q$ module. I allow the point about which one expands to lie outside the segment between the split points. A restriction to a particular preassigned set of axes or split points would restrict the examples, as detailed in §4.

### 2.2 The matching formula

Set $\Delta_T=\prod_{i<j\in T}(z_i-z_j)$, $\Delta=\Delta_{[N]}$, $S_i=\sum_{j\ne i}(z_i-z_j)^{-1}$. Write $\operatorname{Alt}_{A,B}$ for the sum over partitions with the sign of the concatenated sorted lists $A,B$. On within-group alternating expressions this equals full alternation divided by $a!b!$. Let
$$
 \alpha=r\cdot P,\quad d=r\cdot(Q-P),\quad
 \gamma=r^2,\quad h=\gamma-d^2 .
$$
For a disjoint partial matching $E$ of $B$, let $U(E)$ be its uncovered vertices. The electronic polynomial is
$$
 \boxed{\displaystyle
 \Psi_r=\Delta^k\operatorname{Alt}_{A,B}
 \left[\Delta_A\Delta_B\prod_{i\in B}f(z_i)
 \sum_E\ \prod_{i\in U(E)}(\alpha S_i)
 \prod_{\{i,j\}\in E}\frac{h}{(z_i-z_j)^2}\right].}
 \tag{3}
$$
The global normalization here and below uses the shuffle sum. Each expanded term is polynomial. A pair of sites can contribute at most two denominator powers on their edge. The even $k\ge2$ clears them, including at multiple coincidences. The electronic Gaussians then give normalizable lowest-Landau-level states whenever the polynomial is nonzero.

**Proof.** Use commuting square-zero variables $\epsilon_i,\ i\in B$, to select one shift per site of the charge-$r$ part. Work at distinct coordinates away from holes and extract $\prod_{i\in B}\epsilon_i$. Relative to the primary product the logarithm of the generating function is
$$
 \sum_{i\in B}\epsilon_i
 \left(\alpha S_i+d S_i^B+\eta f'(z_i)/f(z_i)\right)
 +\sum_{i<j\in B}\epsilon_i\epsilon_j\frac{\gamma}{(z_i-z_j)^2},
 \quad
 S_i^B=\sum_{j\in B\setminus\{i\}}\frac1{z_i-z_j},\quad \eta=r\cdot H .
$$
In particular the mixed term has positive sign from the mixed derivative of $\log(z_i-z_j)$. Terms involving three different variables cannot occur in this logarithm. Split off
$$
 \frac{\Delta_B(z+d\epsilon)}{\Delta_B(z)}
 \prod_{i\in B}\frac{f(z_i+\eta\epsilon_i)}{f(z_i)}.
$$
Its mixed logarithmic coefficient is $d^2/(z_i-z_j)^2$. What remains exponentiates to the matching sum with singles $\alpha S_i$ and edge coefficient $h$.

To justify dropping the split-off factor, combine it first with $\Delta_B\prod_B f$. If an $\epsilon_i$ is supplied by this part, its determinant row, up to an overall Vandermonde sign, consists of polynomials
$$
 d\,l z_i^{l-1}f(z_i)+\eta z_i^l f'(z_i),\qquad 0\le l<n .
$$
Their degrees are at most $n+M-2<a$. Expand the row. Each term outside this row, apart from $\Delta_A$, is invariant under permutations of $A\cup\{i\}$. In particular any $S_j$ still used has $j\notin A\cup\{i\}$ and sums over all other sites. Alternation on these $a+1$ sites kills the row because $\Delta_A$ already uses all powers $0,\ldots,a-1$. Formally one applies full alternation to each marked term before returning to shuffles. This kills every term using even one such row. Polynomial continuation handles collisions. This proves (3). The duplicate-row observation has a ground-state precedent in [arXiv:0704.0570, Appendix B](https://arxiv.org/pdf/0704.0570#page=23). Here the two shift coefficients may differ and the residual current contraction is essential.

### 2.3 Parameters and exact equivalences

For $\alpha\ne0$, put $t=h/\alpha^2$ and let $W(t)$ denote (3) with singles $S_i$ and edges $t/(z_i-z_j)^2$. Then $\Psi_r=\alpha^n W(t)$. For $r=uP+vQ+r_\perp$, with $r_\perp$ perpendicular to both,
$$
 \alpha=(k+1)u+kv,\qquad d=v-u,\qquad
 k h=\alpha^2-q u^2+k\|r_\perp\|^2 .
 \tag{4}
$$
This follows by expanding the Gram form. In the minimal plane the left value $t=1/k$ forces $u=0$, while two opposite values of $u/\alpha$ give the same $t$. For example the internal derivative on the projection of $Q$ along $P$ has $t=k/(k+1)^2$. The other triangular projection has $\alpha=0$.

An explicit left-equivalent internal placement uses a fixed realization $P=C+e_A,\ Q=C+e_B$, where $C^2=k$, and the two unit vectors and $C$ are mutually orthogonal. Use $V_{e_B}V_C$ with joint normal ordering, and differentiate just $V_C$. Both $r=C$ and $r=Q$ give $\alpha=k,\ h=k$. This uses the same fusion with the $e_A$ factor canceled by $L=e_B-e_A$. The example uses a redundant field representation throughout. It makes no assertion that a third independent field is available in a minimal realization.

The proportionalities are constant in all hole coordinates. Here and below a ray means the electronic vector modulo multiplication by a nonzero complex scalar. They imply equality of all observables of these normalized electronic rays, including Berry holonomies wherever the rays exist. This conclusion needs no screening assumption. Section 3 proves necessity of the parameter test as well.

## 3. Extracting independent coefficients despite antisymmetrization

Let $D=\lfloor n/2\rfloor$ and write
$$
 W(t)=\sum_{j=0}^D(t+3)^j R_j .
 \tag{5}
$$
For each $0\le j\le D$ use consecutive clusters of the following sizes, in order. Their forced numbers of $A,B$ at the order of interest are shown on the right.

| Number | Size | $(a_c,b_c)$ |
|---|---|---|
| $j$ | 3 | $(1,2)$ |
| $n-2j$ | 2 | $(1,1)$ |
| $M+j$ | 1 | $(1,0)$ |

In cluster $c$ use positions $x_c+\delta l$, $l=0,\ldots,a_c+b_c-1$, with distinct centers away from holes. Put $v_c=(a_c,b_c)^T$ and
$$
 d_j=j(3k-1)+(n-2j)(k-1).
$$
Every lower power of $\delta$ vanishes. At order $d_j$ the coefficient of $W(t)$ is
$$
 (-1)^{\sum_{c<e} b_c a_e}
 (-3\,2^{k-1})^j 2^{n-2j}(t+3)^j
 \prod_c f(x_c)^{b_c}
 \prod_{c<e}(x_c-x_e)^{v_c^T K v_e}.
 \tag{6}
$$

**Proof.** Strip $\Delta^k$ temporarily. The internal order of a cluster with $a',b'$ is bounded below by $\binom{a'}2+\binom{b'}2-b'$ because each $B$ site supplies at most one inverse power internally. A singleton has actual order at least zero. A triple attains the bound $-1$ only as $ABB$. A pair can attain $-1$ as $AB$ or $BB$. There are exactly enough $B$'s for all triples and the $AB$ choices. This forces the table. All matched edges and all singleton sums for these $B$'s must use internal leading terms.

In a pair the two orientations give $1+1=2$. In a triple the internal $S$'s at offsets $0,1,2$ are $-3/2,0,3/2$. With the $A$ at successive offsets the three signed terms including $\Delta_B$ are
$$
 -t,\qquad -9/2+t/2,\qquad -t .
$$
Their sum is $-3(t+3)/2$. The internal $\Delta^k$ restores $2^k$ per triple, and 1 per pair, along with the powers of $\delta$. Cross factors and shuffle inversions give (6).

Thus the extraction for index $j$ kills every $R_l$ with $l\ne j$, and takes $R_j$ to a nonzero explicit product. Consequences include the following.

1. The $R_j$ are independent for any fixed hole coordinates. The span of the finite-$t$ family has dimension $D+1$, by polynomial interpolation. Already the minimal plane supplies infinitely many parameter values. For $n\ge2$ two finite parameters give the same ray exactly when they agree, by indices 0 and 1. Every finite $t$ gives a nonzero state.
2. If $\alpha=0$, only perfect matchings survive. For odd $n$ the state vanishes. For even $n$ it equals $h^{n/2}R_D$ and survives exactly for $h\ne0$. This is a further ray, denoted $t=\infty$. For $n=1$ all surviving states coincide.
3. This construction tests amplitudes at true collisions in the plane via Taylor coefficients. It does not require a thin-cylinder limit. Equation (6) will also yield a norm lower bound for **every linear combination** of the $R_j$.

## 4. An exact Gaffnian placement

In the minimal plane choose $u/\alpha=\pm\sqrt{(1+3k)/q}$. Equation (4) gives $t=-3$. For example (2) gives this with
$$
 s=\frac{\pm\sqrt{q/(1+3k)}-(k+1)}{k}.
$$
At $k=2$, $s=(\pm\sqrt{5/7}-3)/2$. Both have $Q\cdot r\ne0$ and are also realized by the orthogonal factors described after (2). Both have $s<-1$. In particular a rule requiring $-1\le s\le0$, or allowing only the original two triangular axes, would exclude these special choices. The classification (3)–(6) still applies within such a restriction.

With $M=0$, the exact identity in our sign convention is
$$
 W(-3)=\Delta^k\operatorname{Alt}_{A,B}
 \left[\Delta_A\Delta_B\,
 \operatorname{per}\left(\frac{1}{z_i-z_j}\right)_{i\in B,j\in A}\right].
 \tag{7}
$$
At $k=2$ the right hand side is the fermionic Gaffnian up to global normalization. See [arXiv:cond-mat/0608376](https://arxiv.org/abs/cond-mat/0608376) and the paired expression in [arXiv:2111.01076, (1)](https://arxiv.org/pdf/2111.01076#page=2). Internal permutations of the two sets convert a fixed pairing into the permanent under full alternation. For larger even $k$ the answer acquires $\Delta^{k-2}$.

**Proof.** Divide both sides by $\Delta^{k-1}$. The results are symmetric polynomials of degree
$\binom{2n}2+n(n-1)-n=3n(n-1)$.
For (3) one remaining global $\Delta$ suffices because any double pole lies on a $BB$ edge, which has another factor from $\Delta_B$. In the permanent each pole is simple.

Both polynomials vanish to order at least three when any triple coalesces. For (3) the bound of §3 gives order at least two after the division. Only $ABB$ can contribute at order two. At that order the two $B$'s use internal terms, and the exterior contribution is independent of the position of the $A$ within the triple, up to the local shuffle sign already included. The degree-two relative Taylor polynomial is symmetric and translation invariant in the three offsets. Such polynomials are multiples of the sum of squared pair differences, since in centered variables their sum is zero. Evaluating at $0,1,2$ suffices. The triple calculation of §3 gives zero at $-3$. For the permanent there is at most one internal matched edge of a triple and at least one same-group difference, so the remaining global $\Delta$ already ensures order three.

For completeness the space of such symmetric polynomials of degree at most $3n(n-1)$ has dimension at most one, and none occur in lower degree. Induct from $n=1$. Setting two coordinates to $x,x$ is injective on this space, since a symmetric kernel element is divisible by $\Delta^2$ of strictly greater degree. On restriction, every remaining $z_i$ contributes a factor $(x-z_i)^3$ by triple vanishing. The quotient has total degree at most $3(n-1)(n-2)$ and retains the triple condition on remaining particles, first at generic $x$, then identically. Apply induction to each coefficient in $x$. Positive powers are excluded by the strict lower-degree bound. This proves the dimension and degree assertions. Finally the all-pair coefficient $j=0$ agrees and is nonzero on both sides, since each internal $AB$ must be matched in the permanent. This fixes the scalar in (7).

In particular the balanced left derivative has a nonzero triple coefficient at order $3k-1$ whenever $n\ge2$, as witnessed by (6) at $j=1$. The exceptional placement removes it identically. These are balanced planar polynomials. One should not replace them with finite spherical states with other occupations or projection rules.

## 5. The electronic norm and the equilibrium problem

Hereafter use coordinates $x=z_{\rm phys}/(\sqrt{2N}\ell_B)$ and the same scaling for the holes. Write $R_j(x;w)$ for the polynomials in these variables. The common scaling power is immaterial. Normalize the coefficient vector by $\max_j|c_j|=1$ and put
$$
 F_c=\sum_{j=0}^D c_j R_j,\qquad
 Z_c(w)=\int_{\mathbb C^N}|F_c(x;w)|^2 e^{-N\sum_i |x_i|^2}\prod_i d^2x_i .
 \tag{8}
$$
For derivatives with respect to holes, $c$ is always held fixed. The normalization of $c$ only subtracts a position-independent constant from the log norm. It covers $W(t)$, $R_D$ and even size-dependent superpositions.

Let $\beta_s=m_s/N,\ \beta=M/N\le1/2$, and let $D_0$ be the disk about zero with radius squared $g+\beta/2$. Require the disks $D_s$ with centers $w_s$ and radii squared $(k+1)\beta_s$ to have disjoint closures strictly inside $D_0$. Write $\rho_D=1_D\,d^2x/\pi$, $E=D_0\setminus\bigcup_s D_s$. Define the two measures and their sum
$$
 \mu_A^*=\rho_E/q+\sum_s \rho_{D_s}/(k+1),\qquad
 \mu_B^*=\rho_E/q,\qquad
 \mu^*=\nu\rho_{D_0}-\sum_s\frac{\rho_{D_s}}{q(k+1)} .
 \tag{9}
$$
The vector $\boldsymbol\mu^*=(\mu_A^*,\mu_B^*)$ has masses $a/N,b/N$, since $\rho_E(E)=qn/N$. Its components are auxiliary, and only the sum is used as the electronic density.

**Norm theorem.** With constants uniform in $c$, $N$, and the allowed positions, for fixed $k$,
$$
 \log Z_c(w)=C_{N,k,(m_s)}
 +\frac Nq\sum_s m_s |w_s|^2
 -\frac{2(k+1)}q\sum_{s<l}m_s m_l\log|w_s-w_l|
 +O_k(N\log N).
 \tag{10}
$$
Moreover let $\widehat\mu=N^{-1}\sum_i\delta_{x_i}$, and smear each atom on a circle of radius $\epsilon=N^{-2}$ to obtain $\widehat\mu^\epsilon$. With expectation in the normalized measure (8),
$$
 \mathbb E\,{\cal D}(\widehat\mu^\epsilon-\mu^*)\le C_k\frac{\log N}N,\qquad
 {\cal D}(\sigma)=-\iint\log|x-y|\,d\sigma(x)d\sigma(y).
 \tag{11}
$$
The bound (11) holds also if we multiply $F_c$ by one additional flux factor $\prod_i(x_i-w)$ for $w$ in a fixed bounded set, using the same $\mu^*$. For this extra factor the constant may depend on the set. One cannot differentiate the remainder in (10) freely. Section 8 uses convexity and a separate one-flux argument.

### 5.1 Energy and an explicit optimizer

Use $U_\sigma(x)=\int\log|x-y|\,d\sigma(y)$. For compactly supported positive measures $\boldsymbol\mu=(\mu_A,\mu_B)$ with the prescribed masses consider
$$
 {\cal F}(\boldsymbol\mu)=
 \sum_{u,v=A,B} K_{uv}\int U_{\mu_v}\,d\mu_u
 -\int |x|^2\,d(\mu_A+\mu_B)
 +2\sum_s\beta_s U_{\mu_B}(w_s).
 \tag{12}
$$
It suffices to work with bounded densities on disks and regions cut out of disks, and finite sums of uniform circle measures. For their zero-mass signed differences the elementary identities are
$$
 {\cal D}(\sigma)=\frac1{2\pi}\int |\nabla U_\sigma|^2,\qquad
 \left|\int\varphi\,d\sigma\right|
 \le \frac{\|\nabla\varphi\|_2}{\sqrt{2\pi}}\sqrt{{\cal D}(\sigma)}.
 \tag{13}
$$
Indeed $\nabla^2\log|x|=2\pi\delta_0$ by the flux integral on a circle. A uniform circle of radius $r$ centered at $w$ with unit mass has potential $\log\max(|x-w|,r)$ by angular averaging. The potentials here are continuous and piecewise smooth with locally bounded gradients. Integrate by parts in the weak equation, or smooth first on a containing disk and pass to the limit in the local gradient integral. The zero-mass potential is $O(|x|^{-1})$ with gradient $O(|x|^{-2})$ at infinity, so no boundary term remains. The inequality follows by Cauchy–Schwarz, initially for compactly supported smooth tests and then for Lipschitz cutoffs by approximation.

For $\rho_D$ on a disk of radius $R$ and center $w$, integration over concentric circles gives
$$
 U_{\rho_D}(x)=
 \begin{cases}
 R^2\log R+(|x-w|^2-R^2)/2,&|x-w|\le R,\\
 R^2\log|x-w|,&|x-w|\ge R .
 \end{cases}
 \tag{14}
$$
Now $K\boldsymbol\mu^*=(\rho_{D_0},\,\rho_{D_0}-\sum_s\rho_{D_s}/(k+1))^T$. The first variation for component $u$ is
$$
 V_u(x)=2U_{(K\boldsymbol\mu^*)_u}(x)-|x|^2+
 2\,1_{u=B}\sum_s\beta_s\log|x-w_s|.
$$
By (14), $V_A$ is constant on $D_0$ and strictly smaller outside. For $V_B$ the additional terms cancel outside the hole disks and are nonpositive inside them by $\log y\le y-1$ applied to the squared radius ratio. Thus both attain their common maximum $L_0$ on the respective supports, up to null sets. Write $G_u=L_0-V_u\ge0$. Uniformly in these configurations,
$$
 |x|^2\le C_k(1+G_u(x)).
 \tag{15}
$$
This follows from the quadratic dominance over the logarithm outside $D_0$, whose radius stays bounded.

Expanding (12) about $\boldsymbol\mu^*$, with $\sigma_u=\mu_u-\mu_u^*$, gives exactly
$$
 {\cal F}^*-{\cal F}(\boldsymbol\mu)=
 \sum_u\int G_u\,d\mu_u+
 {\cal D}(\sigma_A)+{\cal D}(\sigma_B)+k{\cal D}(\sigma_A+\sigma_B),
 \qquad {\cal F}^*={\cal F}(\boldsymbol\mu^*).
 \tag{16}
$$
Every term is nonnegative. In particular the optimization controls total charge even if a different coloring is chosen for each configuration.

### 5.2 Dependence on the hole positions

There is a direct way to evaluate the position dependence without assuming that the admissible configuration region is connected. Set $\boldsymbol b=(1,1)^T\rho_{D_0}/q$, $y=K^{-1}(0,1)^T=(-k,k+1)^T/q$, $\tau_s=\rho_{D_s}/(k+1)$. Then $\boldsymbol\mu^*=\boldsymbol b-y\sum_s\tau_s$. Each $\tau_s$ has mass $\beta_s$.

The cross term against $\boldsymbol b$ and the trap contribution linear in $\tau_s$ together give $-\int(2U_{\rho_{D_0}}-|x|^2)d\tau_s/q$, independent of position. Here $y_A+y_B=1/q$. The explicit sources against $b_B$ give $\sum_s\beta_s |w_s|^2/q$ plus a constant. Self terms of each translated disk are constant. For an unordered distinct pair $s,l$, the quadratic disk term contributes $2 y_B\beta_s\beta_l\log|w_s-w_l|$ and the two source-disk terms together contribute $-4y_B\beta_s\beta_l\log|w_s-w_l|$ by (14) and harmonic averaging. Hence $N^2{\cal F}^*$ has exactly the position-dependent terms of (10).

## 6. Proof of the norm theorem

### 6.1 Upper bound

Let $p(x)$ be the integrand in (8), possibly with the extra flux. Expand (3), (5), including each $S_i$. The sum of absolute coefficient weights is at most $\exp(CN\log N)$. Indeed there are at most $2^N$ colorings, at most $(n+1)^n$ choices of partners or singletons, at most $N^n$ choices from the singles, and the absolute coefficient sum of $((t+3)-3)^j$ in $t+3$ is $4^j$. Keep $f$ unexpanded.

In any term a pair distance has exponent $K_{uv}-d_{ij}\ge0$, with $\sum_{i<j}d_{ij}=n$ and $0\le d_{ij}\le2$. Replace distances by their maximum with $\epsilon=N^{-2}$, then bound inverse powers by $\epsilon^{-n}$. For a coloring let $\mu_u^\epsilon$ put mass $1/N$ uniformly on each corresponding circle. The double circle average of $\log|x-y|$ for different sites is at least the truncated logarithm of their center distance. This follows by averaging once to get the truncated logarithm and again using subharmonicity, or by retaining its two separate lower bounds $\log\epsilon$ and the untruncated circle average. Self terms add only $O(N|\log\epsilon|)$ after scaling by $N^2$. The source logarithms likewise only increase on smearing. The quadratic trap changes by $N^2\epsilon^2$ in the exponent.

Consequently, up to $C N\log N$, $\log p(x)$ is bounded above by the maximum over colorings of $N^2{\cal F}(\boldsymbol\mu^\epsilon)$. An optional extra flux adds at most $C N+\sum_i|x_i|^2$ using the boundedness of $w$. By (15), $N^2\sum_u\int G_u\,d\mu_u^\epsilon$ absorbs this extra quadratic bound and leaves at least $\sum_i|x_i|^2-C' N$ for all sufficiently large $N$. In detail the sum of squared center radii is at most $C_k N(1+\sum_u\int G_u\,d\mu_u^\epsilon)$, and we use that estimate for twice this sum. Dropping the two component energies in (16) now gives a **color-independent** bound
$$
 p(x)\le
 \exp\!\left(N^2{\cal F}^*+C N\log N
       -kN^2{\cal D}(\widehat\mu^\epsilon-\mu^*)-\sum_i|x_i|^2\right).
 \tag{17}
$$
This step uses no positivity of individual interference terms.

### 6.2 Lower bound

Choose $j$ with $|c_j|=1$ and use the cluster arrangement of §3. Write $X_c$ for its centers. The coefficient of $\delta^{d_j}$ in $F_c$ is (6) with $(t+3)^j$ replaced by $c_j$. With an extra flux the coefficient is multiplied by $\prod_c (X_c-w)^{a_c+b_c}$, since all lower coefficients vanish. Call the resulting coefficient $T$.

Choose the centers independently as follows.

* All $j$ triples, the $n-2j$ pairs, and $j$ of the singletons are uniform in $E$. Together their vector counts are $(n,n)$.
* For each $s$, place $m_s$ of the remaining singletons uniformly in $D_s$.

The expected vector counting measure of centers weighted by $v_c/N$ is exactly $\boldsymbol\mu^*$. Almost surely centers are distinct and avoid the marked points. Taking the logarithm of the squared coefficient product gives
$$
 \mathbb E_X\!\left[\log |T|^2-N\sum_c(a_c+b_c)|X_c|^2\right]
 \ \ge\ N^2{\cal F}^*-C N\log N .
 \tag{18}
$$
To see the error explicitly, distinct-center interactions give the double integral in (12) with only the same-center-index terms omitted, by independence. Each omitted term uses two independent draws from the same region and has bounded vector weights. The density of any center is bounded by $C_k N$ in a fixed bounded disk since every nonempty hole disk has area at least $\pi(k+1)/N$ and $E$ has area $\pi qn/N$. For such a draw $X$ and any bounded $y$, $\mathbb E|\log|X-y||\le C_k(1+\log N)$, by splitting at $N^{-1}$ and integrating the logarithm there. Thus at most $N$ omissions cost $O(N\log N)$. The source and trap terms agree by linearity. Local numerical factors cost $O_k(N)$, and any additional unit flux costs $O(N\log N)$. This proves (18).

Pick centers attaining at least the bound in (18) up to 1. On $|\delta|=N^{-2}$ Cauchy's coefficient bound gives some point of modulus of the restricted polynomial at least $|T|N^{-2d_j}$. Since $d_j=O_k(N)$ and the centers are bounded, the loss in log squared modulus is $O(N\log N)$ and the trap changes by $O(1)$. Finally every holomorphic polynomial $P_0$ has
$$
 |P_0(x)|^2 e^{-N\sum_i |x_i|^2}
 \le (N/\pi)^N \int |P_0|^2 e^{-N\sum_i |x_i|^2}\prod_i d^2x_i .
 \tag{19}
$$
Expand in the orthogonal monomials of squared one-variable norms $\pi l!/N^{l+1}$ and sum their pointwise kernel by the exponential series. This proves (19) by Cauchy–Schwarz. We conclude $\log Z_c\ge N^2{\cal F}^*-C N\log N$, also with the optional factor.

Together (17)–(19) prove (10). They also bound the probability that the energy in (11) exceeds $s$ by
$\min(1,\exp(C N\log N-kN^2s))$, on integrating the residual Gaussian. Integrating this tail proves (11). The lower bound is the reason a mean-field estimate on the absolute values of pre-antisymmetrized terms suffices here. Such an upper estimate by itself would not control the normalized state.

## 7. Bulk density and measured charge

Set $e_N=\sqrt{\log N/N}$. For a compactly supported Lipschitz test $\varphi$, (11)–(13) give
$$
 \mathbb E\left|\int\varphi\,d(\widehat\mu-\mu^*)\right|
 \le C_k e_N\|\nabla\varphi\|_2+N^{-2}\operatorname{Lip}(\varphi).
 \tag{20}
$$
This compares the empirical measure of **all electrons** to (9). No group label is observed. In particular with $M=0$ the limit is $2/q$ times $d^2x/\pi$ in the disk of radius $\sqrt g$. Since $d^2z_{\rm phys}=2N\ell_B^2 d^2x$, the physical number density there on these scales is $\nu/(2\pi\ell_B^2)$.

More locally, a disk of scaled radius $r_N$ satisfying $r_N^2\gg e_N$ has expected absolute discrepancy $o(Nr_N^2)$ in particle number from the prediction (9), uniformly for bounded centers and radii. Here and below $\gg$ means the ratio tends to infinity. Sandwich its indicator between radial cutoffs with relative transition width $\xi=(e_N/r_N^2)^{1/2}$. The boundary mass of (9) is $O(\xi r_N^2)$, the gradient norm is $O(\xi^{-1/2})$ and the Lipschitz constant is $O(1/(\xi r_N))$. All terms in (20) and the boundary error are $o(r_N^2)$. This proves a bulk filling estimate even in windows shrinking relative to the droplet, with physical radius much larger than $\ell_B(N\log N)^{1/4}$.

For a hole packet $m_s\gg\sqrt{N\log N}$, take a disk centered at $w_s$ with radius a fixed factor larger than $\sqrt{(k+1)m_s/N}$, still contained in $D_0$ and missing every other core. The deficit relative to the uniform bulk, in electron numbers, obeys
$$
 \nu N r_N^2-\#\{x_i\text{ in disk}\}
 = m_s/q+o_{L^1}(m_s) .
 \tag{21}
$$
Indeed the missing mass of (9) is $\rho_{D_s}(D_s)/[q(k+1)]=m_s/(Nq)$. The remainder divided by $m_s$ goes to zero in expected absolute value. For $m_s=o(N)$ and centers in a fixed interior compact set of the unperturbed disk, the same reference density is obtained directly in the ground state on such windows. The positive electric deficit per inserted hole tends to $1/q$ in units of the magnitude of the electron charge. The controlled experiment involves many holes per packet.

## 8. Geometric phases from the electronic inner product

### 8.1 Two packets of the second type

Take the single-valued gauge (8), positive mathematical orientation $w=r e^{i\theta}$, and Berry connection $i\langle\psi,d\psi\rangle$ for the unit vector $\psi$. For a holomorphic unnormalized state the angular connection is $-\tfrac12\partial_{\log r}\log Z$, by direct differentiation and normalization. With the other packet at the origin the norm is radial. The **real lift** of the full winding integral in this gauge is
$$
 \frac{\Gamma(r)}{2\pi}=-\tfrac12\,\partial_{\log r}\log Z_c(r).
 \tag{22}
$$
The actual geometric phase is defined modulo $2\pi$. Multiplication by a multivalued hole-hole power would move a contribution between connection and monodromy.

Let the moving packet have size $m$, the packet at zero size $l$, and assume the disk conditions of §5 hold throughout a fixed log-radius neighborhood of $r$. Here $M=m+l$ and $l=0$ is allowed. Write $L_N=N\log N$, $A_N=Nm r^2$, and suppose $A_N\gg L_N$. Then
$$
 \boxed{\displaystyle
 \frac{\Gamma(r)}{2\pi}=
 -\frac{Nm r^2}{q}+\frac{k+1}{q}ml
 +O_k\!\left(\sqrt{A_N L_N}\right) .}
 \tag{23}
$$
To prove this, the terms $w^p$ in $F_c$ have electron polynomials of differing homogeneous degrees, since the complete polynomial in electrons and holes is homogeneous. The Gaussian inner product makes those degrees orthogonal. Thus $Z_c(r)=\sum_p b_p r^{2p}$ with $b_p\ge0$ and the log norm is convex in $s=\log r$ by the variance formula. In this variable the explicit part of (10) has second derivative $4Nm e^{2s}/q$. Bound the first derivative of the actual log norm by its two secants at distances $\pm\sqrt{L_N/A_N}$. The uniform error in each secant is $O(\sqrt{A_N L_N})$, as is the Taylor error relative to the explicit first derivative. Equation (22) now gives (23).

For example take equal packets $l=m$, $m=o(N)$, $m\gg\sqrt{N\log N}$, and $r=\lambda_N\sqrt{m/N}$. One may take **diverging relative separation**
$$
 1\ll\lambda_N\ll\min\left\{\sqrt{N/m},\,m/\sqrt{N\log N}\right\}.
$$
Use the subsequence $N-2m$ even. The cores are disjoint, $r=o(1)$, and
$$
 \lim \frac{1}{m^2}
 \left(\frac{\Gamma(r)}{2\pi}+\frac{Nm r^2}{q}\right)=\frac{k+1}{q}.
 \tag{24}
$$
The term subtracted is the signed area response of (21), with physical loop area $2\pi N\ell_B^2 r^2$. It can alternatively be calibrated by (23) with the central packet absent and $m$ even so the same $N$ is allowed. At $2/5$ these measurements give $1/5$ and $3/5$. They are derived from a positive electronic norm. In particular (24) is a statement about the specified lift divided by $m^2$. Taking its exponential would not establish the holonomy of two elementary holes.

### 8.2 A single flux probe

The moving probe can have fixed strength. For an ordinary unit flux the polynomial is multiplied **after** the electron derivatives by $\prod_i(x_i-w)$. This is a distinct probe from $V_H$. Put a single central packet of $l$ second-type holes at zero, allowing $l=0$, $M=l$. For a circle in the uniform annulus
$\sqrt{(k+1)l/N}<r<\sqrt{g+l/(2N)}$,
$$
 \frac{\Gamma_{\rm flux}(r)}{2\pi}
 =-\nu N r^2+\frac{l}{q}+O_k(N r\sqrt{e_N}).
 \tag{25}
$$
The leading area coefficient holds even at $l=0$ and fixed bulk radius. If $\sqrt{N\log N}\ll l\ll N$, choose $r=\lambda_N\sqrt{l/N}$ with $1\ll\lambda_N\ll\min\{\sqrt{N/l},\sqrt{l/(N e_N)}\}$. The area-subtracted winding divided by $2\pi l$ then tends to $1/q$.

**Proof.** Let $\bar\mu_w=\mathbb E_w\widehat\mu$ in the presence of this additional probe. The radially invariant norm and its logarithmic derivative give
$$
 \frac{\Gamma_{\rm flux}}{2\pi}
   =-N\operatorname{Re}\int\frac{w}{w-x}\,d\bar\mu_w(x).
$$
This follows by differentiating the finite polynomial integral. Its apparent pole is locally integrable. In fact $\bar\mu_w$ has density bounded by $1/\pi$. In the one-electron Gaussian holomorphic space the squared norm of evaluation at $x$, including the Gaussian weight, is $N/\pi$ by (19) in one variable. Expanding an antisymmetric normalized vector in Slater determinants in an orthonormal basis starting with this normalized evaluation vector shows that the number density there is $N/\pi$ times its occupation probability, at most $N/\pi$. Divide by $N$.

Cut off $1/(w-x)$ smoothly to zero inside distance $d$ and retain it outside $2d$. The omitted integrals against $\bar\mu_w$ and $\mu^*$ cost $O(d)$ by their density bounds. The cut kernel has gradient norm $O(1/d)$ and Lipschitz constant $O(d^{-2})$. A further cutoff at infinity may be removed since the kernel decays and the gradient estimates are uniform. Apply (20) with the extra flux to real and imaginary parts and take $d=\sqrt{e_N}$. The replacement of $\bar\mu_w$ by $\mu^*$ in the kernel integral costs $O(\sqrt{e_N})$ before multiplication by $w$. Finally angular averaging of $w/(w-x)$ against a radial measure counts its mass inside radius $r$, here $\nu r^2-l/(Nq)$. This proves (25).

### 8.3 A dilute array of separated elementary holes

There is a collective test in which **no holes coincide** and every pair separation in magnetic lengths tends to infinity. Take an even square $m=L^2$ with $m\gg\sqrt{N\log N}$, $m=o(N)$, $N$ even. Choose
$$
 1\ll\lambda\ll\min\left\{\sqrt{N/m},m/\sqrt{N\log N}\right\},
 \qquad R=\lambda\sqrt{m/N}.
$$
Use a centered $L$-by-$L$ square grid of spacing $\lambda/\sqrt N$ as the inner array. It lies within radius $R$. A translated copy centered at $4R$ on the real axis gives outer coordinates $u_i$, $3R\le |u_i|\le5R$. Rotate just this copy through $w_i=e^{i\theta}u_i$, leaving the inner array fixed. Each hole has multiplicity one. Compare with the same rotation of the outer array alone. Let $\Gamma_{\rm both},\Gamma_{\rm outer}$ be their Berry integrals with the polynomial gauges (8) at the same $N$, using $M=2m,m$ respectively and occupations as in §2. Either experiment can use any fixed placement with a surviving ray, or a coefficient vector fixed along that loop.

Then
$$
 \frac{\Gamma_{\rm both}-\Gamma_{\rm outer}}{2\pi m^2}
 =\frac{k+1}{q}+O_k\left(\frac{\lambda\sqrt{N\log N}}m\right).
 \tag{26}
$$
For instance one can take $L$ the nearest even integer to $N^{3/8}$, $\lambda=N^{1/16}$. Every moving probe winds once around every inner probe. The subtraction removes the common leading area and the internal windings of the outer array.

**Proof.** Allow $w_i=\zeta u_i$, $\zeta=e^{s+i\theta}$, with $|s|\le\log(6/5)$. All hole disks remain disjoint in the outer bulk disk for sufficiently large $N$, uniformly in both variables. Finite polynomial holomorphy in $\zeta$ gives the angular connection $-\tfrac12\partial_s\log Z$ even when $Z$ depends on $\theta$. The mean $J(s)=(2\pi)^{-1}\int_0^{2\pi}\log Z\,d\theta$ is convex. Indeed $\partial_{\bar\zeta}\partial_\zeta\log\|F\|^2$ is
$$
 \frac{\|F\|^2\|F'\|^2-|\langle F,F'\rangle|^2}{\|F\|^4}\ge0
$$
by Cauchy–Schwarz, and averaging $(\partial_s^2+\partial_\theta^2)\log Z$ kills the angular second derivative. Nonvanishing follows from (6).

In (10) each outer-outer log distance has slope 1 in $s$. Each outer-inner log distance has **angular mean** $s+\log|u_i|$, from the circle formula since the inner radius is smaller. The mean of the explicit terms has second derivative $O_k(N\sum_i|u_i|^2)=O_k(\lambda^2m^2)$. Apply the secant argument of §8.1 at zero with step $\sqrt{N\log N}/(\lambda m)$. For each experiment the derivative error is $O_k(\lambda m\sqrt{N\log N})$. The difference of the two explicit derivatives is $-2(k+1)m^2/q$. Multiplying by $-1/2$ proves (26).

There is also a charge measurement for the separated inner array. The disk of radius $2R$ encloses all its cores and no outer cores. Compared with uniform filling its expected absolute error about a deficit $m/q$ is $o(m)$. Use the sandwich in §7 with relative width $\xi=e_N/[(m/N)\lambda]$. The scaled boundary error is $O(\lambda e_N)=o(m/N)$ and the gradient error is $O(\sqrt{\lambda e_N m/N})=o(m/N)$. The smearing term $O(N^{-2}/(\xi R))$ is smaller still. Thus the same charge and winding coefficients hold on average for widely separated unit probes. Equation (26) controls a difference of collective Berry integrals per cross pair. It does not bound the individual contributions or the change of the spectators' response at order one.

### 8.4 Finite-size check at $2/5$

Take $N=5,\ n=2,\ M=1$, one $B$-type hole. For this subsection use unscaled Gaussian units $y=z_{\rm phys}/(\sqrt{2}\ell_B)$ with squared weight $e^{-\sum|y_i|^2}$ and a hole of radius 1 in the same units. If $C_{I,p}$ is the coefficient of $\det[y_i^{I_j}]\,w^p$ for an increasing exponent list $I$, put $b_p=\sum_I|C_{I,p}|^2\prod_{j} I_j!$. The factor $N!\pi^N$ cancels. Direct expansion and (22) give

| Placement | $t$ | $\Gamma/(2\pi)=-\sum p b_p/\sum b_p$ |
|---|---|---|
| Left | $1/2$ | $-8622316/14422109$ |
| Projection along $P$ | $2/9$ | $-13761437/23436313$ |
| Direction of (7) | $-3$ | $-202892/483439$ |

At $N=6,\ a=4,\ b=2$ the moving hole at radius 1 has a second hole either at zero or taken to infinity first. The latter means taking the leading coefficient with respect to that hole, holding occupations fixed. Equivalently the extra factor in $f$ changes from $z$ to 1. The degree bound for dropping rows continues to hold. The verifier gives these strict rational enclosures for $(\Gamma_{\rm center}-\Gamma_{\rm infinity})/(2\pi)$.

| $t$ | Lower | Upper |
|---|---|---|
| $1/2$ | $221/1000$ | $222/1000$ |
| $2/9$ | $216/1000$ | $217/1000$ |
| $-3$ | $148/1000$ | $149/1000$ |

For an independent expansion let $u,v$ be the two $B$ coordinates, $d=u-v$, $C=\prod_{i\in A}(u-z_i)^2(v-z_i)^2$. In (3) the part $d^3 C(S_uS_v+t/d^2)$ equals
$$
 d^3\partial_u\partial_v C/4+d^2(\partial_v-\partial_u)C/2+(t-1)d C .
$$
Indeed $\partial_u C/(2C)$ sums the $A$ poles at $u$, and similarly at $v$. The verifier multiplies this expression by $\Delta_A^3 f(u)f(v)$, alternates and uses the same factorial weights as above. The complete fractions are in the verification transcript.

The verifier computes both tables from scratch. The inequality of these results precludes a general finite-size identity of normalized Berry connections in this gauge, even though the large-packet coefficients agree.

## 9. Relation to prior results and exact open boundary

* [The review, §V.A and §V.E](https://arxiv.org/pdf/1601.01697#page=35) poses the placement ambiguity and explains the obstacle to applying a positive plasma argument after alternation. [The displaced-derivative result, Appendix A](https://arxiv.org/pdf/2002.08711#page=23) redistributes full coordinate derivatives between groups. Formula (3) treats changes of the differentiated charge **within** a vertex and retains the mixed current term.
* [The original projected construction, Appendix B](https://arxiv.org/pdf/0704.0570#page=23) uses duplicate rows. [The clustering study](https://arxiv.org/abs/0901.2121) and [the local Hamiltonian analysis](https://arxiv.org/abs/1809.06325) address projected states and clustering constraints. [The quasielectron construction](https://arxiv.org/abs/0810.2366) also produces a Gaffnian by a hierarchy route. [The paired decomposition](https://arxiv.org/pdf/2111.01076#page=2) relates a paired term to a composite-fermion expression. My claimed additional results are the parameter classification with quasiholes, the coefficient extractions, the **full** paired polynomial from the specified same-fusion change, and the uniform norm and response estimates. I do not claim novelty for the Gaffnian, its paired expression, or the expected response constants.
* [ArXiv:1106.3267, §§IV–VI](https://arxiv.org/pdf/1106.3267) discusses an obstruction for nonunitary topological theories and draws a conclusion about the Gaffnian under locality hypotheses. Applying an obstruction involving a particular topological theory, a protected family of states or local conjugacy requires identifying the relevant structures here. Equality (7) of planar ground polynomials alone does not establish that the physical quasiholes realize the nonunitary braid representation. Nor have I proved the left sequence is gapped. I do not use this obstruction as a gap theorem for the present comparison.
* Apart from the stated free-boson and lowest-Landau-level conventions the proofs use elementary polynomial algebra, complex analysis, Gaussian integration and logarithmic potential identities derived above. They invoke no external screening, gap, adiabatic continuity, or monodromy-to-holonomy theorem. Berry phases here are geometric phases of specified normalized trial vectors. Dynamical adiabatic transport would require additional physical hypotheses.

**What remains.** Even for the balanced $2/5$ left and exceptional rays one needs control of the physical localized sectors, or a direct bulk-phase criterion. For instance a fixed-number comparison by (22) would require control of the **derivative** of the residual log norm at order $o(1)$ after area and pair terms are removed, on suitable well-separated bulk paths. It would also require identifying a complete set of physical sectors and excluding extra neutral or gapless degrees of freedom. The bounds here allow differences much larger than one radian. Polynomial inequivalence, enhanced local vanishing, and a description by a nonunitary conformal block do not by themselves distinguish the physical phases. General hierarchy data and higher descendants are outside this classification. Thus the result is partial.
