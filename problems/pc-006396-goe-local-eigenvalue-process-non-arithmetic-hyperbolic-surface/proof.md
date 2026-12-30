# How sparse can the distinct spectrum be without isometries?

**PC-006396 · Partial Result**

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## 1. Results

The question is existential. We prove exclusions, including exclusions on individual surfaces, and leave the existence question open.

The key distinction is between the number of eigenfunctions and the number of energies they occupy. On a finite cover a function can be viewed as a vector with one component per sheet. Following loops on the base permutes those components. Repeated irreducible summands of that permutation action give repeated copies of a spectral problem even if no isometry of the surface exchanges any sheets. A random interval can hit a repeated energy only once as an event. Counting possible hits makes the obstruction visible in the topology of the question.

Write $a_X=\operatorname{area}(X)/(4\pi)=g_X-1$, $x_j=a_X\lambda_j$ with multiplicities, and
$$
 \Xi_{X,R}=\sum_j\delta_{x_j-U},\qquad U\sim\operatorname{Unif}[R,2R].
$$
Use vague convergence of locally finite counting measures. Write $D_X(J)$ for the number of **distinct** unfolded values in $J$. An admissible surface means precisely a closed connected orientable hyperbolic surface of genus at least three, non-arithmetic and with trivial full isometry group.

**Theorem A (fixed surface test).** For a closed orientable non-arithmetic hyperbolic surface $X=\Gamma\backslash\mathbb H^2$, let $\Delta$ be the full commensurator in the full isometry group of the plane. Put $n=[\Delta:\Gamma]$. Form the finite permutation group $G$ on the $n$ cosets, with point stabilizer $H$. Section 2 defines a computable rational $c=c(G,H)$ such that
$$
 \frac1{2\sqrt n}\le c\le1,\qquad
 D_X([R+b,2R+b'])\le(c+o(1))R,\qquad
 \limsup_{R\to\infty}\Pr(\Xi_{X,R}(I)>0)\le c|I|
 \tag{1}
$$
for fixed real $b,b'$ and bounded intervals $I$. Every subsequential limit has expected number of distinct locations per unit length at most $c$. For convergence even along a subsequence to any simple unit-intensity process it is necessary that

> For each pair of cosets there is a single group element interchanging them.

Equivalently $HgH=Hg^{-1}H$ for every $g\in G$. If this fails, $c<1$, and on an interval of length $(1-c)/2$ the limiting upper hit probability falls short of the Sine₁ hit probability by at least $(1-c)^2/4$.

**Theorem B (primitive covers with a gap).** For every odd prime $d\ge5$ there is a fixed closed hyperbolic base $B$ and an infinite sequence of admissible $n$-sheeted covers $X\to B$, $n\to\infty$, with the following simultaneous properties. Constants can depend on $d,B$ and the chosen representation. Write $\alpha=d/(2(d+1))$.

* The full commensurator is the base group. There is no intermediate hyperbolic orbifold strictly between $X$ and $B$.
* The systole is $\gg\log n$, and the first positive eigenvalue is bounded below uniformly.
* $c\asymp n^{-\alpha}$. For every $T>0$,
  $$
      D_X((0,T])\ll T n^{-\alpha}.
      \tag{2}
  $$
  Thus for every fixed bounded interval $I$ and $R>1+\sup_{t\in I}|t|$, the hit probability is $\ll |I| n^{-\alpha}$, uniformly in $R$.
* Each eigenvalue in the orthogonal complement of the pullbacks from $B$ has multiplicity there $\gg n^{1/(d+1)}$. In the full spectrum the upper fraction of simple levels at high energy is at most $1/n$, counting levels with multiplicity.

In particular the exponent $1/2$ for the **representation bound** in (1) can be approached arbitrarily closely even under these geometric restrictions. There is no claimed lower bound of this order on the actual number of distinct eigenvalues.

**Theorem C (explicit square-root family).** On the genus-three base of Section 3, for every $q=3^k,\ k\ge3$, Section 6 gives an admissible cover of degree
$$
 n=q(q-1)/6,\qquad L=(q-1)/2,\qquad m=(q-3)/6.
$$
One real representation forces $m$ copies of the same twisted spectrum, accounting for a fraction $1-3/q$ of all levels in the high-energy Weyl law on each fixed cover. Here
$$
 c=\frac{q-1+(L+\gcd(2,L))/2}{n}\asymp n^{-1/2}.
$$
For $q=27$ this gives a fixed genus-235 surface with $c=11/39$. The Sine₁ exclusion already holds on that one surface. Uniformly over the family,
$$
 D_X([0,T])\ll 1+\sqrt T+T/\sqrt n,\qquad
 \Pr(\Xi_{X,R}(I)>0)\ll |I|(R^{-1/2}+n^{-1/2})
 \tag{3}
$$
with the same restriction on $I,R$ as in Theorem B. The first term in the probability bound has an exact asymptotic in the joint regime $R\to\infty,\ R/n\to0$:
$$
 \Pr(\Xi_{X,R}(I)>0)
   =\frac{|I|}{\sqrt R}\left[(\sqrt2-1)
        \sqrt{\frac{3}{2a_B\kappa}}+o(1)\right],
 \tag{4}
$$
where $\kappa>0$ is specified in Section 7. This last regime concerns low physical energies on growing surfaces. It is separate from the fixed-surface assertion.

In both families, for each sufficiently large **fixed** member, no subsequence of the card's laws can approach Sine₁. Also, in any joint limit $n,R\to\infty$, these laws tend to the empty measure by the hit bounds on compact intervals. In particular this happens even for $R/n\to\infty$, when physical energies go to infinity. In that regime the mean local count still tends to the length of the interval, and its variance diverges at least as a power of the degree (Section 8). There is no interchange of limits in the fixed-member conclusions.

## 2. A finite obstruction for the actual probability law

By the commensurator theorem for non-arithmetic lattices, $\Delta^+$ is discrete and contains $\Gamma$ with finite index. Allowing orientation reversal at most doubles that index. Take the normal core $K=\bigcap_{\delta\in\Delta}\delta\Gamma\delta^{-1}$, so $Y=K\backslash\mathbb H^2$ is a closed surface, $G=\Delta/K,\ H=\Gamma/K$, and $X=H\backslash Y$. The base $G\backslash Y$ may have singularities or mirrors. The following calculation also works for any such finite isometric action, assumed effective.

Decompose the **real** permutation module into irreducibles $V_i$ of real dimension $d_i$ with positive multiplicities $m_i$. Write $\delta_i=\dim_{\mathbb R}\operatorname{End}_G(V_i)\in\{1,2,4\}$. By reciprocity,
$$
 h_i=\dim_{\mathbb R}V_i^H=m_i\delta_i,\qquad
 n=\sum_i m_i d_i,\qquad
 c=\frac1n\sum_i\frac{d_i}{\delta_i}.
 \tag{5}
$$
Indeed the dimension of the space of equivariant maps out of the permutation module into $V_i$ is $h_i$. Since $m_i\le d_i/\delta_i$,
$n\le\sum_i\delta_i(d_i/\delta_i)^2\le4(nc)^2$. Also $c\le1$, with equality exactly when every $h_i=1$.

If $t_i(\lambda)$ is the number of copies of $V_i$ in the real eigenspace on $Y$, its contribution on $X$ is $h_i t_i(\lambda)$. The real isotypic projector is
$$
 P_i=\frac{d_i}{\delta_i |G|}\sum_{g\in G}\chi_i(g^{-1})g,
$$
where $\chi_i$ is the real trace. This follows from character orthogonality after complexification. Real type stays irreducible, complex type splits into a conjugate pair, and quaternionic type doubles one complex irreducible.

For completeness, put $T_i(E)=\sum_{\lambda\le E}t_i(\lambda)$. The heat trace of $g\ne1$ is $o(t^{-1})$ as $t\downarrow0$. In fact it integrates the scalar heat kernel at $(y,gy)$, the fixed set has area zero, and after multiplication by $t$ the integrand is uniformly bounded and tends to zero off the fixed set. Use the usual compact heat kernel asymptotics, or Cauchy–Schwarz and the diagonal bound for domination. For the identity the leading term is $a_Y/t$. Taking the trace with $P_i$, dividing by $d_i$, and applying the positive heat Tauberian theorem gives
$$
 T_i(E)\sim \frac{d_i}{\delta_i}\frac{a_Y}{|G|}E
           =\frac{d_i}{\delta_i}\frac{a_X}{n}E .
 \tag{6}
$$
This derivation is for fixed $G$. In unfolded coordinates the fraction of levels contributed by $i$ is $m_i d_i/n$. Each distinct location costs at least one copy in some contributing $T_i$. Subtracting (6) at the two endpoints, enlarging the interval by constants if needed, proves the first counting bound in (1). For a location $x$, the possible centers lie in $(x-I)\cap[R,2R]$, of length at most $|I|$. Only locations from $[R+\inf I,2R+\sup I]$ need be considered. This proves the hit bound without any moment convergence.

For any vague subsequential limit the hit bound on open intervals passes by the open-set inequality. The law is stationary since shifting the center distribution by a fixed distance changes it by $o(1)$ in total variation. A fixed endpoint is almost surely unoccupied by the bound on arbitrarily small open intervals. Subdivide a unit interval dyadically, counting occupied cells. Their expectations are at most $c$ in total and their counts increase almost surely to the number of distinct locations. This proves the assertion about simple unit-intensity limits. In particular a vanishing probability of very large clusters cannot invalidate the test.

The real matrices commuting with the action on $G/H$ have as basis the indicator matrices of the orbits on ordered pairs. All such matrices are symmetric exactly when every orbit is invariant under reversal, equivalently the double-coset condition. In an orthogonal isotypic splitting the commutant consists of blocks of matrices over $\mathbb R,\mathbb C,\mathbb H$, with adjoint the conjugate transpose in suitable bases. All are symmetric exactly when $m_i=\delta_i=1$ for all $i$. This is precisely $c=1$.

For the numerical Sine₁ comparison use the [orthogonal sine kernel near (1.8)](https://arxiv.org/pdf/1810.09223). With $S(t)=\sin(\pi t)/(\pi t)$, the two-point density at separation $0<t\le1/2$ is
$$
 1-S(t)^2+S'(t)\left(\int_0^t S(v)\,dv-1/2\right)\le 2 .
$$
Indeed $|S'|\le\pi/2$ by the cosine integral representation on $[0,1]$, and $0\le \int_0^t S\le1/2$. The hit probability on length $s\le1/2$ is at least $s-s^2$ by $1_{N>0}\ge N-N(N-1)/2$. Subtract $cs$ and set $s=(1-c)/2$. Endpoints have zero Sine₁ mass. This proves Theorem A.

## 3. A base with no extra commensurations

Here is a metric prescription for any $g\ge3$. Put $W=84(g-1)$. Use the cycle on vertices $1,\ldots,2g-2$ in that order with the additional matching joining opposite vertices. This connected simple cubic graph prescribes $2g-2$ oriented hyperbolic pairs of pants. In lexicographic order of the unordered edges take the first $3g-3$ primes $u_e>W$, and give cuff $e$ length
$$
 \ell_e=\frac{u_e}{10 W\max_f u_f}.
$$
On each boundary take as origin the foot of the perpendicular seam to the smaller-labelled of the other two boundaries of that pair of pants, using edge order. In arclength with induced boundary orientations glue the two circles by $s\mapsto -s+\ell_e/3$ modulo $\ell_e$. This specifies a closed orientable hyperbolic $B$ of genus $g$. Denote its group by $\Lambda$.

It is non-arithmetic. A cuff has nonzero rational length and every positive power of its holonomy has transcendental absolute trace. Indeed $e^{j\ell_e/2}$ is transcendental and would satisfy a quadratic over the algebraic numbers if its sum with its inverse were algebraic. In an arithmetic Fuchsian lattice some positive power belongs, up to conjugation and sign, to the norm-one group of a quaternion order over a number field, with algebraic trace.

By the commensurator theorem $D=\operatorname{Comm}^+(\Lambda)$ is discrete. A compact orientable hyperbolic orbifold has area at least $\pi/21$ by the signature formula (the extremal sphere has cone orders $2,3,7$). Hence $[D:\Lambda]\le W$. For $z\in D$ and a primitive cuff translation $\gamma$, the action of $z\gamma z^{-1}$ on cosets gives a power $1\le j\le W$ in $\Lambda$. Its length is $\le1/10$. By the surface thin-part/collar theorem any such closed geodesic is an iterate of a cuff. Indeed its primitive image is simple, it cannot cross any of the short cuffs, and a simple closed geodesic in a pair of pants is peripheral. Thus $j u_e=b u_f$ for a positive integer $b$. Primality and $u_f>W$ force $e=f$.

Consequently $z$ preserves each labelled family of lifted cuff lines, and the label triple of each complementary component. These triples distinguish the vertices. In a lifted pair of pants the shortest segments between lines of two specified distinct labels project exactly to the unique common shortest seam between those boundaries in the pants. This follows by projection and by lifting that seam, which attains the minimum in every lifted component of that type. So $z$ carries an ordered lift of one seam to another lift of the same ordered seam. Some element of $\Lambda$ does this as well, and an orientation-preserving plane isometry is determined by the ordered endpoints. Thus $D=\Lambda$.

A reversing commensuration would now normalize $\Lambda$ and descend to $B$. It would fix every cuff by length and every pair of pants by its label triple. On each boundary it would act by $s\mapsto-s$, since the labelled seam foot is fixed. Compatibility with the gluing would give $2\ell_e/3=0\bmod\ell_e$, which is false. We have proved
$$
               \operatorname{Comm}(\Lambda)=\Lambda .
 \tag{7}
$$
For a surjection $\Lambda\to G$ and subgroup $H<G$, the preimage $\Gamma$ gives a connected cover. Its commensurator is still $\Lambda$ by finite index. Its full isometry group is $N_\Lambda(\Gamma)/\Gamma=N_G(H)/H$. The cover remains non-arithmetic. Thus a self-normalizing $H$ suffices for admissibility. A maximal $H$ also rules out strict intermediate orbifolds. These arguments use the standard existence and seam theorems for hyperbolic pants, the collar theorem, transcendence of the exponential at nonzero algebraic arguments, and the [non-arithmetic commensurator theorem, chapter 8, Theorem 3.1 and Lemma 3.2](https://flab.perso.math.cnrs.fr/preprints/HypGeom.pdf). The geometric ingredients apply to actual hyperbolic metrics throughout.

## 4. Finite groups for the primitive family

Fix an odd prime $d\ge5$. Use large primes $p\equiv1\bmod d^2$, an infinite set by the prime progression theorem. Set $G=\operatorname{PSL}_d(\mathbb F_p)$, $D=d^2-1$. We first establish the particular subgroup fact needed here.

**Lemma.** There is a maximal proper subgroup $H<G$ of order bounded solely in terms of $d$ for all sufficiently large such primes.

**Proof.** On a basis $e_j$ indexed by $\mathbb F_d$, let
$$
 X e_j=e_{j+1},\quad Z e_j=\omega^j e_j,\quad
 F e_j=\sum_i\omega^{ij}e_i,\quad Q e_j=\omega^{j(j-1)/2}e_j ,
$$
where $\omega\in\mathbb F_p$ has order $d$. The four matrices define projective elements of $G$. In fact $X,Z,Q$ have determinant one (use the sums of the first and second powers modulo $d$). Also $F^2=dJ$ for the permutation $J:j\mapsto-j$. Thus $(\det F)^2=d^d\det J$ is a $d$-th power in $\mathbb F_p^\times$, and so is $\det F$ since $d$ is odd. A scalar adjustment gives determinant one.

The projective subgroup $P=\langle X,Z\rangle$ has order $d^2$ and is normalized by all four matrices. Their conjugations on exponent pairs of $X^a Z^b$ include
$$
 (a,b)\mapsto(-b,a),\qquad (a,b)\mapsto(a,b+a).
$$
These generate $\operatorname{SL}_2(\mathbb F_d)$ by elementary row operations, transitive on nonzero pairs. The centralizer of $P$ in the projective group is just $P$. Indeed the $d^2$ matrices $X^a Z^b$ are simultaneous eigenvectors for conjugations by $X,Z$, with different eigenvalue pairs $(\omega^{-b},\omega^a)$. A projective centralizer representative is a simultaneous eigenvector. The subgroup generated by the four projective elements has order at most $d^2|\operatorname{GL}_2(\mathbb F_d)|$, hence is proper for large $p$. Its adjoint action on trace-zero matrices is absolutely irreducible. The nonidentity pairs give a basis of that space, and any invariant subspace is a sum of these joint lines and must be stable under the transitive action.

Choose any maximal proper overgroup $H$ of this subgroup in $G$, allowing equality, and let $K_0$ be its full preimage in $\operatorname{SL}_d(\mathbb F_p)$. We show $p\nmid |K_0|$ for large $p$. Otherwise $K_0$ contains a nonidentity element $u$ of order $p$, necessarily unipotent. For $p>d$ the truncated logarithm $N=\log u$ is nonzero nilpotent, and $\exp(tN)$ is a power of $u$ for every $t\in\mathbb F_p$ by the polynomial identities modulo degree $d$. The conjugates of $N$ span the trace-zero space by the irreducibility above. Pick a basis $N_1,\ldots,N_D$ from them. The map
$$
 \Phi(t)=\prod_{j=1}^D\exp(t_j N_j)
$$
takes values in $K_0$ on $\mathbb F_p^D$. Its derivative at zero has rank $D$. Select $D$ entries with independent differentials and subtract their constant terms. The resulting polynomials $f_j$ have degree at most $b=D(d-1)$. Their monomials $f^\nu$ of total exponent $|\nu|\le s=\lfloor(p-1)/b\rfloor$ are linearly independent as functions on $\mathbb F_p^D$. A nonzero relation as polynomials is impossible by taking the lowest homogeneous part and substituting the invertible linear part. A relation as functions would be one as polynomials because degree in each variable is below $p$. All these functions factor through $\Phi$, so
$$
 |K_0|\ge {s+D\choose D}\gg_d p^D .
$$
This would bound $[G:H]$ independently of $p$. Simplicity gives a faithful coset action of $G$ on this bounded number of letters, impossible since $|G|\to\infty$.

By the prime-to-characteristic Jordan theorem (also [Finite subgroups of algebraic groups, Theorem 0.2 and the discussion on p. 1105](https://people.math.ethz.ch/~pink/ftp/LP5.pdf)), $K_0$ now has an abelian normal subgroup $A$ of bounded index depending only on $d$. Its commuting matrices diagonalize simultaneously over the algebraic closure. If $A$ contains a nonscalar, the trace-zero centralizer of $A$ is nonzero (it contains the traceless diagonals in that basis), proper, and invariant under $K_0$. This contradicts absolute irreducibility. Thus $A$ consists of scalars of determinant one, of order in total at most $d$. This proves the lemma. $\square$

The maximal $H$ is self-normalizing and core-free by simplicity. In particular
$$
 |G|\asymp_d n\asymp_d p^D,\qquad n=[G:H].
$$
For a nontrivial complex irreducible representation of degree $r$, the character ratio bound for simple groups of Lie type gives $\max_{g\ne1}|\chi(g)|/r=O(p^{-1/2})$. See [Character ratios for finite groups of Lie type, Theorem 2.4](https://www.ma.imperial.ac.uk/~mwl/princeton-survey-final.pdf) and the [survey on character estimates, Section 3](https://ems.press/content/book-chapter-files/33173). It applies to the simple projective group, with no central exceptions. Since $|H|=O_d(1)$,
$$
 \dim V^H=\frac{r}{|H|}(1+O_d(p^{-1/2}))\gg_d r.
 \tag{8}
$$
Also $r\ge p^{d-1}-1$. The subgroup with arbitrary first row above the diagonal and otherwise identity is an elementary abelian group of order $p^{d-1}$ injecting into $G$. Some nontrivial weight occurs by simplicity and faithfulness, and the lower $\operatorname{SL}_{d-1}$ block permutes all nontrivial weights transitively. Hence all of them occur.

We give both orders of magnitude for (5). The number of conjugacy classes of $G$ is $O_d(p^{d-1})$. Indeed a characteristic polynomial with fixed determinant has $p^{d-1}$ possibilities. The partitions of its irreducible factor multiplicities give boundedly many rational canonical forms for fixed $d$. Each general linear class of determinant one splits into at most $d$ special linear classes, since scalar matrices in the centralizer realize every $d$-th power determinant. Passing to the projective quotient cannot increase the count. The degree-square sum and Cauchy–Schwarz therefore give
$$
 \sum_{\chi\in\operatorname{Irr}_{\mathbb C}G}\chi(1)
 \ll_d p^{(D+d-1)/2}.
 \tag{9}
$$
For a matching lower estimate let $B_0$ be the projective upper triangular subgroup and $T_0$ its diagonal quotient. There are $(p-1)^{d-1}/d$ complex characters of $T_0$. Put $M=p-1$. These are exponent tuples modulo $M$, modulo simultaneous constant shifts, whose sum is zero modulo $d$ (trivial on the scalar center). All but $O_d(M^{d-2})$ have trivial permutation stabilizer in $S_d$. Indeed a fixed tuple class under $w\ne1$ must change by a constant shift $a$ with $da=0\bmod M$. For each of at most $d$ shifts there is at most one free coordinate per cycle of $w$, and constant shifts of the whole tuple divide the count by $M$.

Inflate these characters to $B_0$. The Bruhat decomposition and the double-coset inner product formula for induction give
$$
 \langle\operatorname{Ind}_{B_0}^G\theta,\operatorname{Ind}_{B_0}^G\eta\rangle
     =\#\{w\in S_d:\theta=w\eta\}.
$$
Indeed upper triangular double cosets are indexed by permutations, using determinant-corrected monomial representatives. Each intersection contains the diagonal and the two characters there depend only on the two permuted diagonals. Thus a free orbit yields one irreducible of degree
$$
 [G:B_0]=\prod_{j=2}^d\frac{p^j-1}{p-1}
 \asymp_d p^{d(d-1)/2}.
$$
The $\gg_d p^{d-1}$ free orbits give the lower estimate matching (9).

By (8) every complex type occurs in the permutation module. Comparing real and complex types as in Section 2, $\sum d_i/\delta_i$ is between one half and one times the complex degree sum. Consequently
$$
 c\asymp_d p^{-d(d-1)/2}\asymp_d n^{-d/(2(d+1))}.
 \tag{10}
$$

## 5. Passage to surfaces and uniform estimates

Use [Zariski dense surface groups in odd-dimensional integral special linear groups, Theorem 1.1](https://doi.org/10.2140/gt.2024.28.1153) to choose an injective homomorphism of a closed surface group into $\operatorname{SL}_d(\mathbb Z)$ with Zariski dense image. We may pass to a fixed finite-index subgroup to have orientable genus at least three. Finite index preserves density since the algebraic group is connected. Give that topological surface the metric of Section 3. This integral representation is auxiliary, unrelated to the hyperbolic holonomy. By [Expansion in integral special linear groups, Theorem 1](https://arxiv.org/pdf/1006.3365), for a fixed finite symmetric generating set, reduction is onto $\operatorname{SL}_d(\mathbb F_p)$ for all sufficiently large primes and the Cayley graphs expand uniformly. Compose with projectivization and take $X$ from the preimage of the maximal $H$ of Section 4. The coset graphs expand as well by lifting functions. Equation (7) proves admissibility and the assertion about quotients.

To check the systole, fix a word metric of the base group. Any conjugacy class of geodesic length $\ell$ has a representative of word length at most $C(1+\ell)$. Move a point on the axis into a compact fundamental polygon and apply the orbit quasi-isometry for a cocompact action. A nontrivial element coming from the cover then reduces projectively into a conjugate of $H$. Some power $1\le j\le |H|$ of its integral matrix becomes scalar modulo $p$. In characteristic zero this power is nonscalar by injectivity, torsion-freeness and finiteness of the scalar center. Some nonzero off-diagonal entry or diagonal difference is divisible by $p$ and has absolute value at most $\exp(C_d'(1+\ell))$ by the word bound and the bounded order of $H$. This proves the systolic estimate.

Here are two uniform tools, also useful for the explicit examples.

1. For any finite-image unitary representation $\rho$ of the base group, realize twisted sections as equivariant functions on the plane. On a fixed compact fundamental polygon let $v$ be the average and $\mathcal E(f)=\int\|\nabla f\|^2$ its energy. For each fixed finite list $S$ of group elements,
   $$
    \|f\|^2-\operatorname{area}(B)\|v\|^2\le C\mathcal E(f),\qquad
    \sum_{s\in S}\|\rho(s)v-v\|^2\le C_S\mathcal E(f).
    \tag{11}
   $$
   The first estimate is the polygon Poincaré inequality component by component. For the second, join the polygon to each indicated translate by a finite chain of edge-adjacent translates. Bound the difference of averages on neighbors by Poincaré on their joined interior including the common open edge, then sum along the chain. Each translated polygon has the same energy. The constants are independent of dimension. For the permutation representation on sheets this is the scalar Laplacian of the cover, by writing one component per sheet. A mean-zero function has $v$ orthogonal to the constants, so coset expansion and (11) give the asserted uniform positive gap.

2. In (6) with $G\backslash Y=B$, uniformly in the cover,
   $$
      T_i(E)\le C_B\frac{d_i}{\delta_i}(1+E),\quad E\ge0.
      \tag{12}
   $$
   Use the projector trace divided by $d_i$. Each scalar trace of $g e^{-t\Delta_Y}$ is nonnegative by positivity of the kernel, $|\chi_i(g)|\le d_i$, and averaging these traces without character weights gives the heat trace on $B$. Apply $1_{\lambda\le E}\le e\,e^{-\lambda/(1+E)}$ and the fixed-base heat bound. This avoids any uniform Weyl remainder assumption.

For $E=T/a_X$ below the uniform gap there is no positive value to count. Above it, $1+E\ll E$. Summing (12) gives $D_X((0,T])\ll cnE\ll cT$. The same center-length argument as in (1), now with $T\le 3R$, proves (2) and the uniform probability assertion. Finally, on complexifying the eigenspaces of $Y$, the trivial component gives the pullbacks from $B$ and every nontrivial contributing component has at least the multiplicity in (8) on $X$. Complexification preserves the numerical multiplicity of real scalar eigenvalues. This gives the new-spectrum bound, and simple levels can only come from $B$, of Weyl fraction $1/n$. This completes Theorem B.

## 6. An affine action attaining the square-root order

Take $B$ of genus three from Section 3. Collapse each pair of pants away from collars to a vertex and project the intervening cylinders to edges. The resulting map onto the graph induces a surjection on fundamental groups by lifting edge paths and connecting their endpoints in the pants. Take the lexicographically first spanning tree (greedily accept non-cycle edges), orient the three remaining edges from smaller to larger endpoint and use them in order as free generators after collapsing the tree.

For $q=3^k$, let $G$ be the affine group of the line over $\mathbb F_q$, and $H$ the six affine maps over the prime subfield. Map the three generators to multiplication by a primitive $\beta$, translation by 1, and the identity. The conjugates of translation generate all translations, proving surjectivity. Any primitive $\beta$ works. For the concrete $q=27$ use a root of $z^3-z+1$. This cubic has no root in $\mathbb F_3$, so it is irreducible. Its root has norm $-1$, hence $\beta^{13}=-1$. Since $\beta\ne-1$ its order is 26. The Sylow 3-subgroup of $H$ is translations by $\mathbb F_3$. Normalizing it forces the multiplier into $\mathbb F_3^\times$. Conjugating negation then forces the translation part into $\mathbb F_3$, since twice that part must be there. Thus $N_G(H)=H$. The core is trivial, since the additive line has distinct conjugate lines with zero intersection and the commutator of a nontranslation with some translation is a nontrivial translation. Equation (7) applies.

The action on $q$ letters is doubly transitive. Its augmentation module $V$ of dimension $q-1$ is absolutely irreducible over the reals (the complex permutation commutant has dimension two). Along with the $q-1$ linear characters of the multiplier it exhausts the complex irreducibles by the degree-square sum. The action of $H$ on the line has one orbit of size three and the remaining orbits of size six, by the fixed point equation of a nonidentity map. Hence
$$
 \dim V^H=(q-3)/6=m .
$$
The contributing linear characters are precisely the $L$ characters of the cyclic quotient by $\{\pm1\}$, each once. Of them $\gcd(2,L)$ are real and the others form conjugate pairs. Formula (5) now gives the stated $c$. The identity $n=L+m(q-1)$ and (6) give the fraction $1-3/q$. For $q=27$, $m=4,\ L=13,\ n=117,\ g_X=1+2n=235$. In (1) take $s=14/39$. The limsup of the hit probability is at most $154/1521$ and the Sine₁ lower bound is $350/1521$, a separation of at least $196/1521$.

The scalar spectrum here is a multiset union of the spectra of the $L$ flat lines and $m$ copies of the spectrum of $V$. This follows by applying the constant orthogonal or unitary splitting of the permutation representation to the vector-valued realization in (11). To estimate **distinct** eigenvalues at small $E$, we may forget the $m$ repetitions. The next section controls the remaining two counts.

## 7. Uniform and sharp low-energy hit estimates

### The high-dimensional summand

Use the same two loops for every $k$ in (11), lifting the first two graph generators of Section 6. Their images are multiplication by $\beta$ and translation by 1. This makes the constants uniform. For $E$ sufficiently small the average map is injective on the subspace of twisted eigenvalues $\le E$, and on its image
$$
   \sum_{s\in S}\|\rho(s)v-v\|^2\le C E\|v\|^2.
 \tag{13}
$$
Indeed every vector in that spectral subspace satisfies $\mathcal E(f)\le E\|f\|^2$. Work in the complex additive Fourier basis of $V$, with nonzero frequencies $\beta^j$ on a cycle of length $q-1$. Translation is diagonal with entries $\exp(\pm2\pi i\,\operatorname{Tr}(\beta^j)/3)$ where $\operatorname{Tr}=\operatorname{Tr}_{\mathbb F_q/\mathbb F_3}$. Multiplication shifts by one in one of the two directions. Thus (13) bounds
$$
   \sum_j |v_{j+1}-v_j|^2+3\sum_{j\in A}|v_j|^2,\qquad
   A=\{j:\operatorname{Tr}(\beta^j)\ne0\}.
 \tag{14}
$$

Let $1\le l\le k$ and $Z_l$ consist of starting positions whose next $l$ places, including the start, avoid $A$. Then
$$
                 |Z_l|=3^{k-l}-1 .
 \tag{15}
$$
In fact $1,\beta,\dots,\beta^{l-1}$ are linearly independent since $\beta$ generates the multiplicative group. The field trace pairing is nondegenerate. The $l$ independent linear equations on $\beta^j$ therefore have exactly this many nonzero solutions.

For $j\notin Z_l$ use the first $a\in A$ in the indicated forward block. Telescoping from $a$ and Cauchy–Schwarz give
$$
 |v_j|^2\le 2|v_a|^2+2l\sum_{i=j}^{a-1}|v_{i+1}-v_i|^2
$$
with cyclic indices. Each selected index $a$ and each edge is used at most $l$ times. Summing shows that the squared norm off $Z_l$ is at most $2l^2$ times (14). Take $l=\min(k,\lfloor c_0/\sqrt E\rfloor)$ with $2Cc_0^2<1$, decreasing the fixed cutoff for $E$ so the floor is positive. Restriction of the image of the average map to $Z_l$ is injective. If $l=k$ there are no such modes. Otherwise (15) proves, for the count in one copy of the twisted summand,
$$
                 N_V(E)\ll q\exp(-c_1/\sqrt E)
                 \quad(0<E\le E_0)
 \tag{16}
$$
for fixed positive constants. The zero eigenvalue is absent from $V$ by absence of invariant vectors. No random-phase model for the translations is used.

### The lines and their spacings

Let $\varphi:\pi_1 B\to\mathbb Z$ record the signed number of traversals of the first free generator in Section 6. Take the real harmonic one-form $\eta$ with periods $\varphi$. For phase $\theta\in\mathbb R/\mathbb Z$ the flat-line Laplacian with character $\exp(2\pi i\theta\varphi)$ is, up to harmless conjugation,
$$
     (d+2\pi i\theta\eta)^*(d+2\pi i\theta\eta).
$$
Near zero the lowest eigenvalue is simple, even and real analytic, with
$$
 \lambda(\theta)=\kappa\theta^2+O(\theta^4),\qquad
 \kappa=\frac{4\pi^2}{\operatorname{area}(B)}
              \int_B |\eta|^2>0 .
 \tag{17}
$$
Indeed the elliptic family has common domain $H^2$ and an isolated simple eigenvalue at zero for $\theta=0$. A small resolvent circle and the Neumann series give analytic dependence of its rank-one projection, and conjugation gives evenness. The coefficient linear in $\theta$ of the operator annihilates constants by co-closedness, so the second-order eigenvalue coefficient is just the mean of $4\pi^2|\eta|^2$, by differentiating the eigenvalue equation against the normalized constant. Surjectivity of $\varphi$ excludes any other phase with parallel sections. Compactness of the phase circle, continuity by the min-max principle and the positive second eigenvalue at zero give a fixed low-energy interval where only this branch near zero can contribute.

The $L$ line phases are $j/L$. Thus there are $O(1+L\sqrt E)$ line eigenvalues below a sufficiently small $E$, counted even with repetitions. Together with (16) and $q\asymp\sqrt n$ this yields $D_X([0,T])\ll 1+\sqrt T$ for $T/(a_B n)\le E_0$, after decreasing $E_0$ if necessary. For $E=T/(a_B n)\ge E_0$, (12) gives $D_X([0,T])\ll q(1+E)\ll T/\sqrt n$. This proves (3).

Finally suppose $R\to\infty,\ R/n\to0$, and let $I$ have fixed positive length. At $E=3R/(a_B n)$, the count in (16) is $o(\sqrt R)$, since $\sqrt{n/R}\exp(-c_2\sqrt{n/R})\to0$. Each such site adds at most $|I|/R$ to the hit probability. For the lines, opposite phases coincide, and the positive small phases have a strictly increasing branch by (17). The number of distinct line sites in $[R+O(1),2R+O(1)]$ is
$$
   (\sqrt2-1)\frac{L\sqrt R}{\sqrt{\kappa a_B n}}+o(\sqrt R).
$$
This follows by inverting (17) at the endpoints, with a bounded rounding error. Their consecutive unfolded spacings there are $\gg\sqrt R$ by $\lambda'(\theta)=2\kappa\theta+O(\theta^3)$ and $L\asymp\sqrt n$. Hence their intervals of centers do not overlap for large $R$. Restricting to fully contained intervals or including all touching intervals affects only boundary terms. Multiplying by $|I|/R$ and using $L/\sqrt n\to\sqrt{3/2}$ proves (4). A singleton has hit probability zero. This completes Theorem C.

## 8. Correct mean with vanishing hit probability

Here is a further consequence in the high physical energy regime. Let $\gamma=\alpha$ in Theorem B and $\gamma=1/2$ in Theorem C. For a fixed bounded interval $I$ of positive length, along **every** sequence in the given family with $n\to\infty,\ R/n\to\infty$, put $N=\Xi_{X,R}(I)$. Then
$$
 \mathbb E N=|I|+o(1),\qquad \Pr(N>0)\ll |I|n^{-\gamma},
 \qquad \operatorname{Var}N\gg |I|n^\gamma .
 \tag{18}
$$
In the same windows the fraction of levels of multiplicity $\le M$, counted with repetitions, is $O(M n^{-\gamma})$ uniformly for $M\ge1$. Thus even the median multiplicity is $\gg n^\gamma$.

To see the uniformity of the mean, cut each cover into $n$ copies of a fixed fundamental polygon of $B$. The counting function including repetitions at physical energy $E$ is bracketed by $n$ times the Dirichlet and Neumann counts of the polygon. Both bounds are $n(a_BE+o(E))$ by the ordinary Weyl law for the fixed piecewise smooth polygon. Hence the unfolded count in $[R+O(1),2R+O(1)]$ is $R+o(R)$, uniformly when $R/n\to\infty$. Inner and outer endpoint bounds in the integral over centers give the first estimate. Equations (2) and (3) give the second, and $(\mathbb E N)^2\le \Pr(N>0)\mathbb E N^2$ gives the third. For the multiplicity assertion there are at most $O(Rn^{-\gamma})$ distinct locations in the window, each low-multiplicity location contributing at most $M$ levels. These are one-sided multiplicity estimates. There is no assertion of a matching upper bound on the median.

## 9. Scope and prior work

The [live problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-006396/) asks for one positive example, or a resolution of whether such an example exists. The obstruction in Theorem A is vacuous for a surface equal to its own commensurator quotient. It also leaves actions with reversible ordered-pair orbits. We prove neither sufficiency of that condition nor failure of Sine₁ for every admissible surface. We have no theorem giving microscopic GOE convergence on any fixed example.

The representation-theoretic source of forced multiplicity is classical. In particular [On the generic spectrum of a Riemannian cover, Theorem B and §3](https://www.numdam.org/item/AIF_1990__40_2_407_0.pdf) treats the multiplicity-free, real-type criterion for generic simplicity under additional assumptions. [Spectral statistics of cellular billiards](https://arxiv.org/abs/1010.0276) studies representation-dependent splitting even without visible symmetry in another setting. We do not claim the splitting principle or a generic simplicity theorem. Generic variation of all Riemannian metrics would not establish sharpness of an actual distinct-eigenvalue count in constant curvature.

The proposed advances here are the quantitative commensurator test for weak limits, its near-extremal realization on primitive asymmetric hyperbolic covers with both large systole and a gap, and a separate explicit extremal-order family with the two-scale estimate (3)–(4). The latter uses the short blocks of a finite-field trace sequence to control the entire higher-rank summand at small energy. The exponents called extremal refer to (5), which bounds distinct locations from above. Additional spectral coincidences could always reduce their number. None of these results uses a random surface or semiclassical approximation. For comparison the [high-genus smooth variance result](https://arxiv.org/abs/2301.05964) and [random-cover smoothed statistics](https://arxiv.org/abs/2408.02808) have different quantifiers and observables. These comparisons identify the intended novelty. Priority remains subject to review.

The arguments use standard background in hyperbolic geometry, finite-group representation theory, heat kernels, harmonic forms and elliptic spectral theory. The deeper specific inputs are identified at their uses. The accompanying verifier checks finite instances and exact arithmetic identities. The analytic and all-parameter proofs, including uses of external theorems, require mathematical review.
