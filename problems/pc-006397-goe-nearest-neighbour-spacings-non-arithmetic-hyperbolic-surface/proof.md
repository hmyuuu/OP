# Forced zero spacings on asymmetric non-arithmetic hyperbolic surfaces

**Partial Result for [Physics Commons PC-6397](https://openrsi.foundation/openrsi-physics/commons/p/PC-006397/)**

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## 1. Statement and scope

Consider the positive scalar Laplacian in curvature $-1$ on a fixed closed connected orientable surface $X$ of genus $g\ge 3$. Write $c_X=\operatorname{area}(X)/(4\pi)=g-1$ and $x_j=c_X\lambda_j$ in nondecreasing order with multiplicities. Let $J_R=\{j:R\le x_j\le 2R\}$. Set

$$
\mu_R=|J_R|^{-1}\sum_{j\in J_R}\delta_{x_{j+1}-x_j},
\qquad Z_h(R)=\frac{\#\{j\in J_R:x_{j+h}=x_j\}}{|J_R|}\quad (h=1,2,\ldots).
$$

Thus $Z_1(R)=\mu_R(\{0\})$ and $Z_h$ counts starting indices of runs of at least $h$ zero spacings. All limits in the main results take $R\to\infty$ **with the metric, group and covering degree fixed**.

**Theorem A.** Suppose $X=\Gamma\backslash\mathbb H^2$ is non-arithmetic. Take its geometric commensurator $L$ in the **full** isometry group of the plane. The transitive action on $\Omega=L/\Gamma$ has finite degree $n$. If $\mu_R$ converges weakly to the unit-density GOE bulk gap law, then for every two sheets $u,v\in\Omega$ some element of $L$ exchanges them. Equivalently, each double coset $\Gamma a\Gamma$ in $L$ equals $\Gamma a^{-1}\Gamma$.

More precisely, §2 gives an explicit number $b=D/n$ from the finite action with

$$
\liminf_{R\to\infty} Z_1(R)\ \ge\ 1-b.
\tag{1}
$$

The right side is positive exactly when the exchange condition fails. We give bounds for all $Z_h$, a uniform estimate over covers of a fixed orbifold, and a sharpness statement for the information supplied by the finite symmetry alone.

**Theorem B.** Each of the following surfaces is non-arithmetic and has **trivial full isometry group**. All are smooth and satisfy the geometric hypotheses of the card.

* There is a genus-14 example with $\liminf Z_1\ge 3/7$. Its complex permutation representation is multiplicity free. The algebra of equivariant endomorphisms is commutative.
* For $q=3^{6j}$, $j\ge1$, there are examples of degree $n=q(q-1)/6$ over one fixed orbifold with $g=1+13n/7$ and
  $$
  b=\frac{5q-1}{4n}.
  $$
  In particular $b=\Theta(g^{-1/2})$. This is the best possible **order of the coefficient $b$** for this method over the whole class, by §3. We claim no matching lower bound on actual positive-gap frequency.
* For each prime $p\ge11$ there is an example of degree $n=(p-2)!$ over that same orbifold with $g=1+13n/7$. Its only proper hyperbolic orbifold quotient by a covering is the base, up to isometry. In particular it admits no nontrivial Riemannian covering onto a smaller smooth surface, even a nonorientable one. Here
  $$
  b\le I_p/n<1,\qquad b\sim I_p/n=n^{-1/2+o(1)},
  $$
  where $I_p$ counts permutations squaring to the identity in $S_p$. In this family the forced proportion of exact zero spacings can be made arbitrarily close to one even after ruling out all smaller smooth quotients.

**Boundary.** The card is existential. These are exclusions and a necessary condition. A genus-three surface specified in §4 has $L=\Gamma$, so it passes the test. The spacing limit on that surface is unknown here. We neither prove GOE convergence on any member of the class nor exclude it throughout the class.

## 2. From the real representation on a cover to consecutive gaps

### 2.1. Finite data

Use the commensurator theorem for non-arithmetic lattices. In the orientation-preserving group the commensurator is discrete and contains $\Gamma$ with finite index. Allowing orientation reversal at most doubles that index. Here commensurability means intersection of finite index in both groups, and $a$ commensurates $\Gamma$ when $a\Gamma a^{-1}$ is commensurable with it.

The argument works also for any discrete overgroup $L$ of finite index over $\Gamma$. Put

$$
K=\bigcap_{a\in L} a\Gamma a^{-1},\qquad G=L/K,\qquad H=\Gamma/K,\qquad
Y=K\backslash\mathbb H^2,\qquad B=L\backslash\mathbb H^2 .
$$

The core $K$ is the kernel of the coset action. Thus $G$ is finite, $\Omega=G/H$, $Y$ is a smooth closed surface, $X=H\backslash Y$ and $B=G\backslash Y$ may have orbifold singularities. The $H$-action on $Y$ is free. We can use any smaller finite-index normal subgroup of $L$ contained in $K$ in this argument. Only representations factoring through the action on $\Omega$ will contribute.

For each irreducible **real** $G$-module $U$ define

$$
r_U=\dim_{\mathbb R} U,\qquad e_U=\dim_{\mathbb R}\operatorname{End}_G U,\qquad
k_U=r_U/e_U,\qquad s_U=\dim_{\mathbb R} U^H .
$$

Schur's lemma and the real division algebra theorem give $e_U\in\{1,2,4\}$. By evaluation on the identity coset, the real dimension of $\operatorname{Hom}_G(\mathbb R[G/H],U)$ is $s_U$. Hence the permutation multiplicity is $s_U/e_U$. The regular representation multiplicity is $k_U$. In particular

$$
n=\sum_U k_U s_U,\qquad
D=\sum_{s_U>0}k_U,\qquad
b=D/n,\qquad
A_h=\frac{1}{n}\sum_U k_U(s_U-h)_+ .
\tag{2}
$$

Here $y_+=\max(y,0)$. In particular $A_1=1-b$. One real irreducible copy in an eigenspace upstairs gives a block of exactly $s_U$ copies of that eigenvalue downstairs. There can be many blocks at the same value.

### 2.2. Window counts with a common error estimate

Use a compact fundamental polygon $P$ of $L$ with geodesic sides, for instance a Dirichlet domain at a point with trivial stabilizer. Its area is that of $B$. Denote the scalar Dirichlet and Neumann counts on $P$ by $N_D,N_N$, with superscripts indicating strict or inclusive cutoff. Define

$$
W_-(T)=N_D^{\le}(2T)-N_N^{<}(T),\qquad
W_+(T)=N_N^{\le}(2T)-N_D^{<}(T).
$$

Both are $c_B T+o(T)$ for $c_B=\operatorname{area}(B)/(4\pi)$ by the ordinary two-dimensional Weyl law with boundary. For clarity, one may use the Euclidean polygon version alone. In Klein coordinates triangulate $P$ into small straight triangles and bracket with Dirichlet and Neumann cuts. Freeze the smooth metric on each triangle. Uniform continuity on the compact polygon bounds Rayleigh quotients above and below by factors tending to one with the mesh. A linear coordinate change reduces each frozen metric to the Euclidean law. Take large energy for fixed mesh and then refine. The strict count has the same leading term by comparison at $(1-\epsilon)T$ and $T$.

Let $M_U(T)$ be the number of real copies of $U$ in the direct sum of eigenspaces of $Y$ for $\lambda\in[T,2T]$. Then

$$
k_U W_-(T)\ \le\ M_U(T)\ \le\ k_U W_+(T).
\tag{3}
$$

Indeed $Y$ is tiled up to edges by $|G|$ copies of $P$ indexed regularly by $G$. On the disjoint interiors the group permutes the copies in their pulled-back coordinates. The direct sum of the Dirichlet form domains extends by zero into $H^1(Y)$, which restricts into the direct sum of the Neumann domains. The maps preserve form and norm, and commute with $G$. These inclusions restrict to each real isotypic subspace by the finite-group orthogonal projections. The cut Laplacians have one regular representation per scalar mode on $P$, including each repetition. Apply min-max to the cumulative counts on the isotypic subspaces, divide dimensions by $r_U$, and subtract with opposite bounds at the two endpoints. This proves (3), even when the tiling has vertices with nontrivial stabilizers or mirror edges.

Now $T=R/(n c_B)$ gives exactly the card's window. Pullback identifies functions on $X$ with $H$-invariant functions on $Y$ up to constant norm scaling. Thus
$|J_R|=\sum_U s_U M_U(T)$ lies between $nW_-$ and $nW_+$. An eigenvalue of multiplicity $m$ gives exactly one positive gap with left endpoint there, including at the right edge of the window. It gives $(m-h)_+$ starts of $h$ consecutive zeros. Adding multiplicities cannot decrease the latter count below the sum of the separate counts. Consequently, whenever $W_->0$,

$$
1-Z_1(R)\le b\frac{W_+}{W_-},\qquad
Z_h(R)\ge A_h\frac{W_-}{W_+}.
\tag{4}
$$

This proves (1) and $\liminf Z_h\ge A_h\ge 1-hb$. The error ratios depend on $B,P,T$ only. For example, along any sequence of the covers below with $n\to\infty$, $b\to0$ and $R/n\to\infty$, the measures converge even in total variation to $\delta_0$, since their mass off zero tends to zero. This auxiliary varying-surface statement follows from the same inequalities. The fixed-surface exclusions use (1) alone.

The mean gap in the fixed-surface window still tends to one. Weyl's law gives $x_j\sim j$, $|J_R|\sim R$, the first level in the window is $R+o(R)$ and the first above it is $2R+o(R)$. Telescope. By Cauchy-Schwarz on the positive gaps,
$\liminf\int t^2\,d\mu_R(t)\ge 1/b$.
Large atoms are compatible with the mean because the remaining gaps must carry the span of the window.

### 2.3. The exchange criterion and its meaning

The unit-density GOE bulk law is the forward gap from a typical point of the rescaled $\mathrm{Sine}_1$ process. It has no atom at zero by simplicity and local finiteness, which hold also when seen from a typical point by the Palm counting identity. Equivalently one can count points with a coincident successor in a unit interval, whose expected number is zero. The closed-set bound in the Portmanteau theorem now forces $\limsup Z_1=0$ under the proposed GOE convergence. This uses no approximation by a two-level surmise.

By (2), $A_1=0$ iff every contributing $U$ has $s_U=1$. This happens iff every equivariant real endomorphism of $\mathbb R[\Omega]$ is self-adjoint in the sheet basis. Indeed if $s_U=1$, then $e_U=1$ and $U$ occurs once, with scalar endomorphisms. If some $s_U>1$, either there are at least two copies, allowing a nonzero skew interchange between orthogonal equivalent copies, or the division algebra has dimension greater than one. In the latter case a nonscalar equivariant endomorphism on an irreducible cannot be self-adjoint, since its distinct real eigenspaces would be invariant. Extend by zero on the orthogonal complement.

Equivariant matrices are constant on orbits of ordered pairs. The indicator of each such orbit is symmetric precisely when that orbit is invariant under reversing the two entries. This is exactly the stated exchange property, known as generous transitivity. At the sheet $H$ the pair-orbits are indexed by $H\backslash G/H$, with reversal given by inversion. This proves Theorem A. In particular the use of real modules detects conjugate non-real sectors even when the complex permutation representation has no repeated irreducible.

**One-matrix certificate.** Even without an irreducible decomposition, any real matrix $Q$ on the sheets commuting with the sheet permutations gives
$$
\liminf Z_1(R)\ \ge\ 1-b\ \ge\ \frac{\operatorname{rank}(Q-Q^{\mathsf T})}{2n}.
$$
Indeed the skew part vanishes on each isotypic summand with $s_U=1$ and cannot mix inequivalent summands. Its rank is at most the sum of the dimensions $k_U s_U$ over $s_U\ge2$. Each is at most $2k_U(s_U-1)$. This is useful for a cover specified only by its monodromy generators. A nonsymmetric orbit matrix alone yields at least $1/n$, since a nonzero real skew matrix has rank at least two.

### 2.4. Sharpness within the information supplied by the symmetry

For clarity about what (2) can detect, all bounds $A_h$ are attained simultaneously for **exact ties** by an arbitrarily small real $G$-equivariant smoothing perturbation upstairs, descended to $X$. Here the perturbation is only a test of the information supplied by symmetry. The card concerns the unperturbed Laplacian.

To see this, split each eigenspace upstairs orthogonally into real irreducible copies. Shift the eigenvalue on each copy by a different positive number less than $\epsilon e^{-\lambda}$ and less than one third of the distance to the next distinct eigenvalue. Leave the constant space unchanged. This defines a self-adjoint equivariant operator added to the Laplacian, with norm at most $\epsilon$. It is smoothing since the shifts decay faster than every power, so it maps $H^{-m}$ to $H^m$ for every $m$ by spectral calculus. Restriction to invariants descends it to $X$. Distinct blocks no longer coincide. For fixed $Y$ the number of copies affected at either endpoint by a shift across it is $o(T)$, by the scalar Weyl law in bounded-width strips. Hence the exact proportions tend to $A_h$. This argument gives no upper bound on the atom of a weak limit, since nonzero spacings may also tend to zero.

## 3. How large can this obstruction be?

Use the full $L$ and assume $\operatorname{Isom}(X)=1$. The normalizer of $\Gamma$ is exactly $\Gamma$, since normalizing isometries descend and all isometries lift. Thus $N_G(H)=H$. The sole singleton $H$-orbit on $G/H$ is $H$ itself, since a fixed coset would give a conjugate of $H$ containing $H$. The number $\rho$ of ordered-pair orbits satisfies

$$
\rho=\dim_{\mathbb R}\operatorname{End}_G(\mathbb R[\Omega])
=\sum_U s_U^2/e_U\le 1+(n-1)/2.
$$

The dimension follows by taking a matrix algebra of size $s_U/e_U$ over a division algebra of dimension $e_U$. The trivial summand accounts for one. Thus $s_U\le \sqrt{2(n-1)}$ for each nontrivial summand, and $n-1\le\sqrt{2(n-1)}(D-1)$. For $n>1$,

$$
b\ \ge\ \frac{1+\sqrt{(n-1)/2}}{n}\ \ge\ \frac{1}{\sqrt{2n}}.
\tag{5}
$$

For $n=1$ we have $b=1$. The least orientable compact hyperbolic orbifold area is $\pi/21$, by orbifold Gauss-Bonnet. Indeed for the sphere with three cone orders $a\le b'\le c$ the largest reciprocal sum strictly below one is $1/2+1/3+1/7$ by considering $a=2,3,\ge4$. Four cone points give deficit at least $1/6$ when positive, and more cone points or positive genus give larger minima. A possible orientation-reversing extension divides area by at most two. Therefore $n\le 168(g-1)$ and $b\ge 1/\sqrt{336(g-1)}$. The examples of §6 match the power of $g$. Inequality (5) limits the strength of the finite representation bound. Extra spectral coincidences could still make $1-Z_1$ smaller than $b$.

## 4. Fixing the geometry and excluding hidden isometries

We construct a base orbifold $B_7$ and separately a smooth candidate $X_3$. The following proof of their full commensurators is needed to handle possible isometries of covers that might otherwise fail to descend.

### 4.1. Lengths and gluing

Use four oriented hyperbolic pairs of pants labelled $A,B,C,D$. The table specifies a cuff shared by each listed pair, of length $\ell_e=2\log a_e$.

| Edge $e$ | $AB$ | $AC$ | $AD$ | $BC$ | $BD$ | $CD$ |
|---|---:|---:|---:|---:|---:|---:|
| $100a_e$ | 101 | 103 | 107 | 109 | 113 | 127 |

For $X_3$ use all six edges. For $B_7$ omit $CD$ and replace the remaining free end at each of $C,D$ by one cone point of angle $2\pi/7$. We use the standard existence of ordinary and generalized hyperbolic pants with these boundary parameters. An ordinary pair is obtained by doubling a right-angled hexagon across alternating edges. The two-cuff cone version uses a pentagon with four right angles and one angle $\pi/7$. See the generalized pants and gluing construction in [the cone-surface coordinate reference, §§2–3](https://arxiv.org/pdf/1703.01779).

On each cuff take the positive boundary coordinate $s$ in turns, with zero at the foot of the shortest seam to the lexicographically first **other geodesic cuff** of that piece. For the cone pieces this is the seam to the sole other cuff, as in the doubled pentagon. Glue by
$s'\equiv t_e-s\pmod{1}$ with $t_{AB}=1/3$ and all other $t_e=0$. This gluing is orientation reversing along the boundary. The closed objects are orientable and connected. The ordinary genus is the cycle rank of the gluing graph, respectively three and two. Orbifold Gauss-Bonnet gives $c_{X_3}=2$ and $c_{B_7}=1+2(1-1/7)/2=13/7$.

Write $\Lambda$ for the uniformizing group of either object. The absolute trace of a lift of each cuff holonomy is $a_e+a_e^{-1}$, rational and strictly between 2 and 3. An arithmetic Fuchsian group has algebraic-integer traces. For this necessary direction one can also take a positive power in a group derived from the norm-one elements of a quaternion order. The powered trace is integral over $\mathbb Z$, and is a monic integer polynomial in the original trace up to sign by the two-term trace recurrence. Integrality is transitive. Thus $\Lambda$ is non-arithmetic. A finite-index subgroup stays non-arithmetic by commensurability. The different lengths have irrational ratios by unique prime factorization, since $(p_e/100)^u=(p_f/100)^v$ is impossible for distinct listed primes and positive integers $u,v$.

### 4.2. A small-axis lemma

In any discrete subgroup of plane isometries, axes of two orientation-preserving hyperbolic elements of lengths at most $2\log(127/100)$ cannot cross transversally. Here is a direct matrix proof.

If the axes cross, conjugate their intersection to $i$ in the upper half-plane, the first axis to the vertical, and choose positive-trace lifts $A_0,B_0$ in $\mathrm{SL}_2(\mathbb R)$. Each is an orthogonal conjugate of a diagonal matrix with entries $e^{\ell/2},e^{-\ell/2}$. Thus their distances from the identity in Euclidean operator norm are at most $\delta=27/100$. Set $B_{j+1}=[A_0,B_j]$. Whenever $\|B_j-I\|\le\delta$, the identity
$$
B_{j+1}-I=(A_0B_j-B_jA_0)A_0^{-1}B_j^{-1}
$$
and the commutator of $A_0-I,B_j-I$ give
$$
\|B_{j+1}-I\|\le 2\delta(1+\delta)^2\|B_j-I\|.
$$
Indeed the norm of the inverse equals the norm for a real determinant-one two-by-two matrix by its singular values. The factor is $435483/500000<1$. In the discrete preimage of the orientation-preserving subgroup we must have $B_j=I$ eventually. If $B_{j+1}$ is diagonal then $B_j A_0^{-1} B_j^{-1}=A_0^{-1} B_{j+1}$ is diagonal with distinct eigenvalues. So $B_j$ permutes the coordinate lines, and the distance bound excludes an anti-diagonal matrix. Induction backwards forces $B_0$ diagonal, contrary to crossing.

### 4.3. The full commensurator equals $\Lambda$

Let $M=\operatorname{Comm}(\Lambda)$ in the full plane isometry group. It is discrete with $\Lambda$ of finite index by non-arithmeticity. Consider the collection of all lifts of all cuffs. For $a\in M$ and a lifted cuff line $l$, the line $al$ is the axis of a short translation in $M$ obtained by conjugation. No such image line crosses a cuff lift or another such image line, by §4.2. Also a positive power of its translation is in $\Lambda$. The projection of the image line to the base is a simple closed geodesic as a set, for the following reasons.

* It cannot pass through a lift of a cone point. Rotation by $2\pi/7$ about that point would produce a transverse crossing.
* Its stabilizer in $\Lambda$ contains a nonzero translation and acts by translations on the line. An endpoint exchange by an orientation-preserving plane isometry would require an order-two elliptic, which is absent. Distinct translates of the line have no transverse intersection, so the quotient by its line stabilizer embeds as a circle.

Every such geodesic must coincide with a cuff. Otherwise, having no transverse crossings with cuffs, it lies entirely in one open piece. In a single pair of pants a simple circle is contractible or peripheral, treating a cone as a marked point. A geodesic cannot represent the trivial or a finite-order class. A curve parallel to a cuff has the same hyperbolic axis up to deck transformation. Thus $a$ preserves the collection of lifted cuffs, using the same argument for $a^{-1}$. It preserves each edge label as well. If it sends a lift of $e$ to a lift of $f$, two translations along the same line in the discrete group $M$ have lengths $\ell_e,\ell_f$, necessarily commensurable. This implies $e=f$.

A complementary region upstairs has exactly the incident edge labels of its projected piece. These four sets differ, so every $a\in M$ preserves region types. Fix a lift of the ordinary pants $A$. By multiplying $a$ on the left by an element of $\Lambda$, arrange that it preserves this lift. Its action preserves boundary lines by label. A shortest seam in $A$ between $AB$ and $AC$ lifts to a segment realizing the minimum distance between lines of those two types in the region. Conversely any such minimum projects to the unique shortest seam between these two cuffs. For the uniqueness, a shortest path is simple and perpendicular at its ends. In ordinary pants there is just one simple arc class between distinct boundary circles with freely sliding ends, and its perpendicular is unique by the common perpendicular of the lifted lines. This also follows from the right-angled hexagons.

The stabilizer in $\Lambda$ of the region is transitive on lifts of that seam, by lifting an interior point and its incident segment. Thus a further multiplication by a deck element makes $a$ fix a seam with its endpoints. If orientation preserving it is the identity. This proves $M^+=\Lambda$.

Any remaining orientation-reversing element must normalize $M^+$ and descend to a label-preserving isometry of the base. On both ordinary pieces $A,B$ it fixes the chosen seam foot on $AB$ and reverses the boundary coordinate, so $s\mapsto -s$ on each side. Compatibility would require $2t_{AB}=0$ in $\mathbb R/\mathbb Z$, which fails. Hence $M=\Lambda$ for both constructions.

It follows that $X_3$ has trivial full isometry group, genus three, and no nonidentity geometric commensurator coset. Its inclusion here isolates a specific remaining test case, with no prediction proved about its gap law.

### 4.4. All covers below

From now on $\Lambda$ uniformizes $B_7$. Choose a standard marking of the orbifold group
$$
\langle a_1,b_1,a_2,b_2,c,d\mid c^7=d^7=1,\ [a_1,b_1][a_2,b_2]cd=1\rangle.
$$
Every such marking works. The two cone generators are $c,d$. For a finite group generated by $u,v$ and an order-seven element $w$ in it, use the epimorphism $\pi$ sending $a_1,a_2$ to $u,v$, both $b_i$ to the identity, and $c,d$ to $w,w^{-1}$. Given $H<G$, put $\Gamma=\pi^{-1}(H)$. If $H$ meets no conjugate of any $w^i$, $1\le i\le6$, the group $\Gamma$ is torsion free. Indeed a nonidentity finite-order element fixes a point and hence is conjugate in $\Lambda$ to a nontrivial cone power. The resulting $X$ is a smooth closed orientable connected surface with $g=1+13[G:H]/7$.

Since commensurators agree for commensurable groups, $\operatorname{Comm}(\Gamma)=\Lambda$. Therefore
$$
\operatorname{Isom}(X)=N_\Lambda(\Gamma)/\Gamma\simeq N_G(H)/H .
\tag{6}
$$
Also any Riemannian covering of $X$ onto a connected hyperbolic orbifold identifies the target group, after conjugation by a lift, with a discrete overgroup of $\Gamma$. Its index over $\Gamma$ is finite by area, so it lies in $\Lambda$. All such overgroups correspond to subgroups between $H$ and $G$ because $\ker\pi\subseteq\Gamma$. Thus maximality of $H$ rules out any intermediate quotient, including one coming from a different proposed covering map. The base itself has cone points.

## 5. Genus fourteen and a commutative algebra

Take the group of maps $x\mapsto ax+b$ on $\mathbb F_7$ with $a\in\{1,2,4\}$, and let $H$ be the stabilizer of 0. Choose $u=w$ equal to translation by 1 and $v$ multiplication by 2. These generate the group of order 21. The nonidentity translations have no fixed points. The stabilizer $H$ fixes only 0, so it is self-normalizing. Its index seven makes it maximal. Section 4 gives $g=14$ and trivial isometry group.

On complex functions on seven letters the translation eigenvectors are the seven Fourier modes. The multiplier permutes the six nonconstant frequencies in two orbits $\{1,2,4\}$ and $\{3,5,6\}$. Each orbit spans an irreducible since translation has distinct eigenvalues and the multiplier acts transitively there. The two irreducibles are inequivalent and complex conjugate. Together with the constants this gives a multiplicity-free complex representation, hence a commutative equivariant endomorphism algebra.

Over the reals the two orbits combine into one irreducible of dimension six. Indeed a complexified real submodule must be closed under conjugation. Its real endomorphism division algebra is $\mathbb C$, by taking conjugate scalars on the two components. The real dimension of its $H$-fixed space is two, one orbit sum per complex component after complexification. Thus the nonconstant contribution has $(k_U,s_U)=(3,2)$ and the constants give $(1,1)$. It follows that $D=4$ and $A_1=3/7$. Geometrically the two off-diagonal pair-orbits are transposes of each other, so the exchange criterion fails despite commutativity.

The one-matrix certificate is sharp here as a bound on $1-b$. Set $Q_{ij}=1$ when $j-i\in\{1,2,4\}$ modulo seven and zero otherwise. It commutes with the affine permutations above. With $S=Q-Q^{\mathsf T}$ one has $SS^{\mathsf T}=7I-\mathbf1\mathbf1^{\mathsf T}$. The diagonal is six, and the off-diagonal entries are all equal by symmetry and the affine action on unordered pairs. The row sums vanish. Thus $S$ has rank six, recovering $3/7$ without characters.

## 6. A family attaining the square-root order

Let $q=3^{6j}$ for $j\ge1$, $G=\operatorname{AGL}_1(\mathbb F_q)$, and let $H$ consist of $x\mapsto\pm x+b$ with $b\in\mathbb F_3$. For a generator $\alpha$ of $\mathbb F_q^\times$ use
$$
u(x)=x+1,\qquad v(x)=\alpha x,\qquad w=v^{(q-1)/7}.
$$
This is valid since $3^6\equiv1\bmod 7$, and conjugating $u$ by powers of $v$ supplies all translations. The subgroup $H$ has order six, so cone avoidance holds. If $f(x)=ax+b$ normalizes $H$, it preserves its translation subgroup, giving $a\in\mathbb F_3^\times$. Conjugating $x\mapsto-x$ gives $x\mapsto -x+2b$, so $b\in\mathbb F_3$. Thus $N_G(H)=H$. Use (6) and $n=q(q-1)/6$.

There are $q-1$ complex one-dimensional characters pulled back from the multiplier group. The degree $q-1$ augmentation module $V$ on the $q$ field elements is absolutely irreducible. The action is doubly transitive, so the complex endomorphism space of the permutation module has dimension two by its two pair-orbits. Removing the constants leaves one irreducible. It has a real form. The displayed characters and $V$ exhaust the list since $(q-1)+(q-1)^2=|G|$.

The $H$-orbits in the field consist of $\mathbb F_3$ and pairs of opposite nonzero cosets modulo $\mathbb F_3$, each pair of size six. Hence $s_V=(q-3)/6=:m$ and $k_V=q-1$. The characters trivial on $H$ factor through the cyclic group of order $l=(q-1)/2$. This is even. Its two real characters have $(k,s)=(1,1)$ each. The $(l-2)/2$ conjugate pairs give real modules of type $(1,2)$, since a non-real unitary character and its conjugate yield a rotation plane with endomorphism algebra $\mathbb C$. Therefore
$$
n=(q-1)m+l,\qquad D=(q-1)+2+(l-2)/2=(5q-1)/4,
$$
$$
A_h=\frac{(q-1)(m-h)_++\tfrac{l-2}{2}(2-h)_+}{n}\quad(h\ge1).
$$

In particular, a fraction tending to $(q-1)m/n=1-3/q$ of all indexed levels lies in copies of $V^H$, in the sense of orthogonally decomposing the eigenspaces first. Every eigenvalue represented there has multiplicity at least $m$. Even without choosing a decomposition, the liminf fraction of indices at eigenvalues of multiplicity at least $m$ is consequently at least $1-3/q$. For $q=729$, $m=121$, $D=911$, $n=88452$ and $\liminf Z_{10}\ge74/81$. As $q$ increases, $b=D/n$ has the order in §3 at every member of this sequence.

## 7. Almost all gaps forced to vanish without a smooth quotient

For a prime $p\ge11$ take $G=S_p$ on $\mathbb F_p$ and $H=\operatorname{AGL}_1(\mathbb F_p)$ in this permutation action. In the construction of §4.4 set

$$
u=(0\ 1\ \ldots\ p-1),\qquad v=(0\ 1),\qquad w=(0\ 1\ 2\ 3\ 4\ 5\ 6).
$$

The conjugates of $v$ by powers of $u$ include the adjacent transpositions. Each nonidentity element of $H$ fixes at most one letter. Each of the six nonidentity cone powers fixes $p-7>1$ letters. This proves surjectivity and torsion avoidance.

### 7.1. No intermediate quotient

For trivial isometry group alone no classification is needed. The translations $P_0$ are the unique Sylow $p$-subgroup of $H$ (they are normal). Its normalizer in $S_p$ is exactly $H$, since a normalizing permutation $f$ satisfies $f(x+1)=f(x)+a$ for some $a\ne0$. Thus $N_G(H)=H$.

For the assertion about all quotients we use [the primitive cycle classification, Theorem 1.2(2)](https://arxiv.org/pdf/1209.5169). Suppose $H\le J<S_p$. Then $J$ is primitive by transitivity in prime degree. It contains a $(p-1)$-cycle, multiplication by a primitive root, which is odd, so $J$ cannot contain $A_p$. The classification for a cycle fixing one point gives an affine case of degree $q_0^d$, a projective case of degree a prime plus one with that prime at least five, or degrees 12 and 24. The latter alternatives are even. In the affine case $d=1$, $q_0=p$ and the semilinear upper bound is of order $p(p-1)$ since the prime field has no nontrivial automorphisms. Hence $J=H$. By §4.4 the sole proper quotient is $B_7$. The classification input, which uses the classification of finite simple groups, is confined to this strengthening.

### 7.2. Counting distinct levels

Index the complex irreducibles by partitions $\nu\vdash p$. Their Specht models are defined over $\mathbb R$ and absolutely irreducible. Write $f_\nu$ for degree, $\chi_\nu$ for character, and
$$
m_\nu=\frac{1}{p(p-1)}\sum_{a\in\mathbb F_p^\times,\ b'\in\mathbb F_p}
\chi_\nu(x\mapsto ax+b').
$$
This is the trace of the orthogonal projection onto the $H$-invariants, hence equals $s_U$. In this case $k_U=f_\nu$. Thus
$$
n=(p-2)!,\qquad D=\sum_{m_\nu>0} f_\nu,\qquad
A_h=\frac{\sum_\nu f_\nu(m_\nu-h)_+}{(p-2)!}.
\tag{7}
$$

The sum of **all** $f_\nu$ is $I_p$. For example, inversion on the real group algebra has trace $I_p$ in the group basis. In orthogonal irreducible models the algebra is the direct sum of real full matrix algebras and inversion acts linearly by transpose on each, with trace $f_\nu$. Therefore $D\le I_p$. The image of the last letter in a permutation squaring to the identity gives
$$
I_0=I_1=1,\qquad I_a=I_{a-1}+(a-1)I_{a-2}.
$$
Here $I_{11}=35696<9!$, $I_{12}=140152<10!$. Induction gives $I_a<(a-2)!$ for $a\ge11$, since $(a-3)!+(a-1)(a-4)!<(a-2)!$ for $a\ge13$.

We also show that the degree sum bound is asymptotically tight for $D$. In $H$ a nonidentity translation is a $p$-cycle with centralizer of size $p$ in $S_p$. An affine map of slope of order $d>1$ is conjugate to multiplication by that slope and has type $1^1d^t$, $t=(p-1)/d$. The centralizer size is $d^t t!\le (p-1)^t\le p^{(p-1)/2}$. By column orthogonality all the corresponding character values have absolute value at most $p^{(p-1)/4}$. If $m_\nu=0$, cancellation of the identity term implies
$$
f_\nu\ \le\ (p(p-1)-1)p^{(p-1)/4}.
$$
There are at most $2^{p-1}$ partitions by counting ordered compositions. As $\sum f_\nu^2=p!$,
$$
0\le I_p-D\le 2^{p-1}p^2 p^{(p-1)/4}=o(\sqrt{p!}),\qquad
\sqrt{p!}\le I_p\le\sqrt{2^{p-1}p!}.
$$
The little-oh follows by taking logs and using $\log(p!)=p\log p-p+O(\log p)$. This proves $D\sim I_p$ and $b=n^{-1/2+o(1)}$. In particular for any $\epsilon>0$ one can choose **one** such surface with $\liminf Z_1>1-\epsilon$. In fact for any fixed $h$ the same assertion holds for $Z_h$ by $A_h\ge 1-hb$. This completes Theorem B.

### 7.3. Finite instances

The columns give the degree over $B_7$, the genus, the exact numerator of $b$, and a lower bound on the liminf frequency of zero gaps. The exact positive-gap frequencies need not be $D/n$.

| Action | $n$ | $g$ | $D$ | Bound $1-D/n$ |
|---|---:|---:|---:|---:|
| order 21 on 7 letters | 7 | 14 | 4 | $3/7$ |
| affine $q=729$ on cosets | 88452 | 164269 | 911 | $87541/88452$ |
| $S_{11}$ on cosets | 362880 | 673921 | 35542 | $163669/181440$ |
| $S_{13}$ on cosets | 39916800 | 74131201 | 568282 | $1788569/1814400$ |
| $S_{17}$ on cosets | 1307674368000 | 2428538112001 | 211798920 | $10895521409/10897286400$ |

The order-21 and symmetric examples have no proper smooth quotient. No such assertion is needed for the affine family of §6.

## 8. Exact verification and dependencies

### 8.1. Finite computations

The standalone verifier uses integer and rational arithmetic. The geometric test checks the prime supports of the lengths, rational traces, vertex labels, normalized areas, twist incompatibility and the contraction factor in §4.2. It uses $e^{\ell_e/2}=a_e$ exactly, without computing logarithms. The small example enumerates the affine action, its ordered-pair orbits, its centralizer in $S_7$ and the pairing of the two Fourier orbits.

In §6 at $q=729$ the residue of $X$ in $\mathbb F_3[X]/(X^6+X^5+2)$ is a particular choice of $\alpha$. The verifier multiplies successively by $X$ and checks that the powers visit all 728 nonzero elements and return to 1. This certifies the field property as well, since every nonzero element is then a unit. It checks the normalizer conditions, order-seven inertia, $H$-orbit sizes, the cyclic character pairing and the double-coset count. The term $4\cdot729$ in the latter comes from two nonzero translations in $H$ in one $G$-class, the term $9\cdot728$ from three slope $-1$ elements in another.

For $p=11,13,17,19,23$ the verifier enumerates all $p(p-1)$ affine permutations and all partitions of $p$. It uses the [Frobenius coefficient formula](https://encyclopediaofmath.org/wiki/Frobenius_formula). For $\delta=(p-1,\ldots,0)$ it takes the coefficient of $x^{\nu+\delta}$ in
$$
\det(x_i^{p-j})_{i,j=1}^{p}\ \prod_{d\ \mathrm{in\ cycle\ list}}\left(\sum_i x_i^d\right).
$$
To remove a factor, subtract $d$ in each possible position and sort the exponent vector in descending order, with the sign of the sorting permutation. Negative exponents are absent and repetitions vanish by alternation. The terminal sorted vector is $\delta$ with coefficient one. This recurrence evaluates only the relevant character columns. They are checked against hook dimensions and column orthogonality. As further cross-checks we use the involution count, the exact index in (7), and
$$
|H|^2\rho=\sum_C |C\cap H|^2 |C_G(c_C)|,
$$
where $C$ runs over conjugacy classes with representative $c_C$. This is the orbit count for left and right multiplication on $G$ by $H\times H$, since a pair fixes an element precisely when its components are conjugate, with a centralizer's worth of choices. For $S_p$, $\rho=\sum_\nu m_\nu^2$.

A separate finite window includes ties at both endpoints, two blocks at one level and a successor outside the window. Ten intentional mutations must each fail at a specified check. The finite computations verify parameters and consequences of the lemmas. They do not compute Laplace eigenvalues, formally verify the analysis, or establish a positive spacing limit.

### 8.2. Inputs to the proofs

* For the finite-index commensurator theorem in the Fuchsian setting see [Some Studies on Arithmetical Chaos, §3.5](https://arxiv.org/pdf/chao-dyn/9305005#page=37). The arithmetic trace condition is in [A characterization of arithmetic Fuchsian groups, Theorem 1](https://doi.org/10.2969/jmsj/02740600). We use ordinary hyperbolic uniformization, orbifold coverings and Gauss-Bonnet, and the pants construction linked in §4.1.
* For the Euclidean Weyl input in §2.2 see [the Dirichlet and Neumann asymptotics on rough domains](https://arxiv.org/abs/math/0310093), applied just to Lipschitz polygons. We also use standard compact elliptic spectral theory and min-max.
* For the GOE target use [the Gaussian bulk limit](https://arxiv.org/abs/0712.2000) and [The Sine beta operator, Theorems 25–26](https://arxiv.org/pdf/1604.04381#page=36). The intensity conversion is an overall positive rescaling, irrelevant to an atom at zero.
* For finite representation theory we use complete reducibility, real Schur theory with the classification of associative real division algebras, and the ordinary representation theory of $S_p$ including the real Specht models. See [Introduction to representation theory, Chapters 4–5, especially §5.15](https://math.mit.edu/~etingof/representationtheorybook.pdf). The permutation classification used for §7.1 is cited there in the argument. No conjecture on simple spectrum, genericity of metrics or independence of spectral sectors is used.

### 8.3. Relation to earlier work

The [card](https://openrsi.foundation/openrsi-physics/commons/p/PC-006397/) concerns a fixed-system form of the question discussed in [Some open questions in wave chaos](https://arxiv.org/abs/0805.4137). The [high-genus variance theorem](https://arxiv.org/abs/2301.05964) and the [random-cover statistics theorem](https://arxiv.org/abs/2408.02808) take ensemble limits and concern smoothed statistics. Neither such limit enters the proof.

The underlying mechanisms have precedents. Sections 3.5 and 4.1 of [the study of arithmetical chaos](https://arxiv.org/abs/chao-dyn/9305005) discuss geometric correspondences. [Length and eigenvalue equivalence](https://arxiv.org/abs/math/0606343) uses fixed vectors to control spectral support, including via affine groups, and constructs covers with the same set of eigenvalues and large volume ratios. Indeed, such a ratio by itself already implies many ties on the larger manifold via Weyl counting. [Spectral statistics of cellular billiards](https://arxiv.org/abs/1010.0276) examines representation sectors even in nonsymmetric billiards. On the public tracker [issue 2664](https://github.com/OpenRSI-Foundation/physics-commons/issues/2664) uses a non-normal cover with trivial isometry group for a quantum-variance problem, and [issue 6053](https://github.com/OpenRSI-Foundation/physics-commons/issues/6053) points out the double-coset mechanism for multiplicity.

The proposed contribution here is the quantitative fixed-window obstruction for all zero runs from the **real** full commensurator action, its exchange test and genus scale, and the explicit realizations in Theorem B. In particular §7 derives a vanishing upper bound on positive-gap frequency across a family where every member has only a singular proper quotient and the energy limit is taken separately on that member. None of these arguments supplies the positive direction required to settle PC-6397.

