# Transport of rigid branes and a charged determinant calculation for PC-11325

**Partial Result.** The question concerns the constants in
\[
 W_{\rm np}=\sum_j A_j\exp(-2\pi T_j/c_j),\qquad
 A_j=\sqrt{2/\pi}\,n_j/(4\pi^2).
\]
Write \(D_j\) for a prime toric divisor on the threefold cover, \(O\) for the sum of O7 divisors, and \(c_j=6\) on those divisors and 1 elsewhere. We study the unwarped, leading, smooth-divisor problem. The rank-one sheaves, derived duality, ordinary flops and free Dirac determinants below are mathematical objects for which we give proofs and finite certificates. Their relation to a normalized string amplitude requires extra physical input.

## 1. Results and their scope

* For **all five** main examples, in both published phases, we determine every rigid E3 intersection with a seven-brane stack, show that the zero gauge-invariant flux line exists and is unique as a line bundle, and compute the free eight-real-chiral-fermion determinant norm on each intersection, including the conformal metric correction. The unit round factor per curve in the specified zeta scheme is
  \[
       Z=\exp[-8\zeta_{\mathbb R}'(-1)]\in
       [3.75605479389518,3.75605479389519].
  \]
  Here and below \(\zeta_{\mathbb R}\) denotes the Riemann zeta function. Table 1 gives the exponents. There is no assumption that the induced metrics are round.
* In Examples 4 and 5 there are explicit paths from the published resolutions to their reflected resolutions, through **102 and 48** single ordinary flops respectively. Every wall has half-integral B-period. We prove simultaneous transport of the geometric E3 and D7 sheaves by a derived equivalence intertwining the twisted duality functors, and exact cancellation of the local action jump in the convention of the paper. We also give paths relating the first three examples. These assertions do not use equality of Pfaffians.
* A conditional numerical prediction in Example 5 uses all 38 transpositions, including seven stack pairs. For the rays \(v_j\) in the published indexing put
  \[
     r_j=v_{j3}-v_{j4},\qquad w_j=c_j r_j .
  \]
  Under the analytic and symmetry hypotheses of §7 the full **magnitude** combination satisfies
  \[
    \boxed{\displaystyle \prod_{j\ne 1,13}|n_j|^{w_j}=1.}                 \tag{1}
  \]
  This primitive relation survives omission of the conifold term, additive shifts of the Kähler coordinates linear in divisor class, and a common superpotential rescaling. Even the separate Euler terms in the published action cancel. The free round charged sector alone gives \(Z^5\in[747.583308099969,747.583308099970]\) in this test. Consequently the residual factors defined in §7 must give \(Z^{-5}\) if (1) holds. Under the stronger individual-action hypothesis there are 39 and 38 pairwise equalities of magnitudes on the retained sets in Examples 4 and 5. These are conditional constraints, not determinations of any absolute \(n_j\).

The new calculations proposed here are the explicit paths and charge tests, the simultaneous brane transport argument for these walls and the intersection-by-intersection spectral reduction. The idea of continuing E3 superpotentials around symmetric flops is already in [Superpotentials from Singular Divisors, §§4–5](https://arxiv.org/pdf/2204.06566). Its physical continuation argument is not taken as a mathematical theorem.

## 2. Input and reconstruction

Our physical conventions and example numbers are those of [Candidate de Sitter Vacua, §§2, 4, 5 and A.1](https://arxiv.org/pdf/2406.13751), especially (2.64), (2.68) and (2.72)–(2.73). For the status of the normalization see [the review, pp. 9–10](https://arxiv.org/pdf/2505.00149) and [the later scan, Appendix B.3](https://arxiv.org/pdf/2612.06295). The assumptions about the rigid and pure lists, local SO(8) stacks, absence of extra charged backgrounds and constancy in the chosen frame are inputs to any statement about the physical coefficients. We do not infer a trivial integral M5 partition function from Hodge numbers.

**Data convention.** The source is [the five-row data archive](https://github.com/AndreasSchachner/kklt_de_sitter_vacua/blob/83c2eb2e24fddad696424cf851fb130c67321ffa/data/dS_examples/data.p) at commit `83c2eb2e24fddad696424cf851fb130c67321ffa`, compressed file SHA-256 `2c1e8871bbcc6c2636599060b4ab11c1082b58a88d75db74633f1ea2c6632b84`. The verifier contains the finite input. The columns of the arrays in the data archive were read as data without executing their serialized instructions. No archive is loaded at verification time. Source correspondence is by transcription, independent of the arithmetic proof. In order of paper section, use `points` from row index 0 through \(h^{1,1}+4\) inclusive, all `dual points`, sorted `O7s`, and the integer vectors `heights AdS` and `heights dS`. The point at index 0 is the origin. Labels start at 1. Rows 1–3 share their ray data. We denote the two lifts by A and d. We use the heights only on two-faces, where an affine summand and common positive scaling are immaterial.

|Examples|Rays|Excluded nonrigid labels|Rigid E3|Rigid stacks|Conifold label|
|---|---:|---|---:|---:|---:|
|1–3|154|1, 2|117|35|10|
|4|97|1|75|21|8|
|5|97|1|75|21|13|

These are the `pure rigids AdS`, `pure rigids dS`, `dual coxeter numbers` and `coni-deleted divisor` conventions. We count the full rigid list and give separately the effect of dropping the throat term in the leading truncation. An omitted contribution need not have vanishing prefactor. For the action we follow the [published implementation](https://github.com/AndreasSchachner/kklt_de_sitter_vacua/blob/83c2eb2e24fddad696424cf851fb130c67321ffa/code/kahler_stabilisation.py#L144-L220), which subtracts the Euler characteristic of each prime separately. Euler characteristic is generally nonlinear in divisor class.

**Toric hypotheses and facts used.** Work over the complex numbers at generic smooth invariant complex structure. Use the usual toric fan construction of a fine regular star resolution of a reflexive four-polytope. The following standard toric facts specify the external geometry used here. A cone generated by part of a lattice basis has a smooth toric chart with its rays as coordinate divisors. The orbit character lattice is the annihilator of the cone. A character \(u\) has principal divisor \(\sum_j\langle u,v_j\rangle D_j\). An anticanonical monomial labelled by \(m\) has powers \(1+\langle m,v_j\rangle\). Thus only points of
\[
    Q(F)=\{m:\langle m,v_j\rangle=-1\text{ for all }j\in F\}
\]
survive on the orbit of a simplex \(F\), where \(m\) ranges over the lattice points of the polar. A singleton support gives no intersection for a nonzero coefficient. This explains why facet interiors and subdivisions internal to facets may be discarded. We use generic transversality on each orbit (Bertini for a basepoint-free system on that orbit). Every relevant supporting face has surviving vertex monomials. In the chosen involution \(I\), the first Cox coordinate changes sign, so the invariant monomials have \(m_1\) odd. On the orbits used in the E3 calculation every point of \(Q(F)\) passes this test. The O7 rays are precisely \(v_j\equiv v_1\pmod 2\). We use \(B=O/2\) modulo integral classes as in the construction. A change of integral lift tensors all branes by the same line.

Here are details of the finite certificate. The half-spaces with normals given by the supplied nonzero dual points cut out the ray polytope. The normals have rank four. A nonzero recession cone would have an extreme ray orthogonal to three independent normals. Both signs are excluded by the dot products for each such triple. Solving every independent quadruple of bounding equations by Cramer's rule gives the vertices. Enumeration of their coordinate box recovers the boundary points lying on at least two independent supporting hyperplanes. The dual box check is complete by polarity, since the dual is the convex hull of the supplied normals. Intersecting pairs of supporting faces and keeping affine dimension two yields 24 two-faces per polytope.

On each such face projection to two independent coordinates gives planar points \(x_i\). Keep a noncollinear triple if the affine interpolant of its heights lies strictly below every other lifted point. The signed determinant in `slack` is the height excess times the square of the oriented double area. The verifier checks that all face points are used and there are no ties on a lower triangle at an endpoint. There are 364 triangles in each of Examples 1–3 and 248 in each of Examples 4–5. The gcd of maximal minors of every active cone is one, so those orbit charts are smooth. One can extend these subdivisions to a star fan by lowering the origin sufficiently, with arbitrarily small generic perturbations inside the strict face inequalities. Indeed the cones over the facets with apex at the origin form a regular initial subdivision, refined by the given lifts on the boundary. Missing facet-interior points, if included, can be inserted just below their local lower hull without affecting the two-faces. Only the restriction to orbits meeting the hypersurface will enter.

## 3. The charged complexes and the half class

Fix a rigid non-O7 label \(j\), and put \(S=D_j\). We first show that \(S\) is rational and \(I\) acts trivially on integral cohomology.

For the ray, each adjacent active edge and each incident triangle, the differences of points of \(Q(F)\) generate a saturated rank-one or rank-two lattice. This is the minors test in `support_type`. In rank two a lattice functional of width one exists, found among the 81 vectors with entries in \(\{-1,0,1\}\). After a monomial change and removal of a unit, the equation on the orbit is \(a(z)+y b(z)=0\) times a free torus factor. Generic Laurent polynomials \(a,b\) with independent nonempty supports have no common zero on the one-torus. The solution is rational and irreducible. In rank one the ray supports are primitive segments with just two points. Explicitly the numbers of ray supports with 2, 3, 4, 5 points are \((84,31,1,1)\) and \((41,32,2,0)\) respectively for the two sizes of polytope. Hence the dense orbit intersection is rational. The lower strata have smaller dimension and cannot supply extra surface components. The same argument on edges between \(j\) and O7 rays gives a single rational curve for each such edge, including the rank-one case where the segment is again primitive. Transversality gives smooth compactifications. These curves are disjoint since no active cone contains two O7 rays.

On each stratum the torus element giving \(I\) annihilates the character differences since the first coordinates of surviving monomials are odd. Saturation makes the kernel of these characters a connected torus on the orbit. A path inside that kernel acts by translations preserving the stratum and gives a proper homotopy to the identity (the inverse translations vary over a compact path). Thus \(I\) acts trivially on compactly supported cohomology of each stratum, including any disconnected stratum. Filter by orbit dimension and use the long exact sequences with rational coefficients. Taking the minus part is exact, so the minus part vanishes on \(S\). A smooth projective rational surface has torsion-free cohomology, vanishing \(H^1(\mathcal O),H^2(\mathcal O)\) and Picard group isomorphic to integral \(H^2\). These standard consequences of blowup invariance of irregularity and geometric genus, factorization of birational maps of smooth surfaces and the exponential sequence extend the identity to integral and mod-two cohomology.

The fixed set on \(S\) consists of the curves \(F_S=O|_S\) and isolated points. In an active smooth cone the sign element fixes its orbit precisely when \(v_1\) lies in the mod-two span of its rays. The edge tests exclude any further fixed curves. Each triangle without an O7 ray has sum of its rays congruent to \(v_1\) and a primitive dual segment, giving one O3 point. All longer triangle segments occur on triangles with O7. Consequently
\[
     e(S)=2 f_j + u_j,\qquad
     f_j=\#\{i\in O7:\{i,j\}\text{ an active edge}\},               \tag{2}
\]
where \(u_j\) counts incident O3 triangles. This follows from the topological Lefschetz formula for an involution (alternating trace equals Euler characteristic of the fixed set) and the trivial action just proved.

**Divisibility argument.** For any integral degree-two class \(x\) represent its Poincaré dual by a smooth oriented surface \(A\), for instance the transverse zero set of a section of a smooth complex line. Use a generic section to miss the isolated points and meet \(F_S\) transversely. At each such meeting arrange that the graph of the tangent plane over the normal plane of \(F_S\) has invertible linear map to the tangent plane of \(F_S\). This open dense condition makes \(A\) and \(IA\) transverse there. They can be made transverse elsewhere by perturbations in disjoint pairs of free charts. Off the fixed set their intersections occur in pairs. Thus
\[
     x^2=x\cdot I^*x\equiv x\cdot F_S\pmod 2 .
\]
By the Wu formula \(x^2\equiv x\cdot c_1(K_S)\pmod2\). Unimodularity and the Picard description above prove that there is a unique line \(L_S\) up to isomorphism with
\[
             L_S^2\simeq\mathcal O_S(S+O).                             \tag{3}
\]
We used adjunction \(K_S=\mathcal O_S(S)\). For any O7 component \(P\) take \(L_P=\mathcal O_P(P)\), which also satisfies (3) by disjointness. This uses the convention in which the flux class is \(c_1(L_S)-S|_S/2-B|_S\). Equivalently expansion of \({\rm ch}(i_*L_S)\) by Grothendieck–Riemann–Roch gives \(i_*(c_1(L_S)-S|_S/2)\) in degree four before the B twist. We make no uniqueness assertion for a choice of equivariant structure, Pfaffian orientation or space-filling gauge bundle.

For \(C=S\cap P\), resolve the source locally by its divisor equation. Multiplication by that equation is injective on the transverse target. The only nonzero sheaf Ext is in degree one and is the pushforward of
\[
    L_S^{-1}|_C\otimes L_P|_C\otimes\mathcal O_C(S).
\]
The normal factor follows from dualizing the ideal of \(S\), so the local expressions glue. Squaring gives \(\mathcal O_C(S+P)=K_C\). Since \(C\simeq\mathbb P^1\), the line is \(\mathcal O(-1)\). Both cohomology groups vanish. This establishes acyclicity of the charged complexes for the specified bundles. It does not set their metric determinants to one.

**Table 1.** The entries in the last column count E3 labels with \(f_j=0,1,\ldots,7\), respectively. Total curves count E3–stack incidences including stacks on nonrigid O7 divisors. To use the truncated list remove one label in bin 5 for Examples 1–3 or bin 6 for Examples 4–5.

|Phase|Curves|Histogram|
|---|---:|---|
|1A, 1d, 2A|259|1, 3, 91, 17, 3, 1, 1, 0|
|2d|258|1, 4, 90, 17, 3, 1, 1, 0|
|3A|252|2, 4, 91, 17, 1, 1, 1, 0|
|3d|251|2, 4, 91, 18, 0, 1, 1, 0|
|4A, 4d|172|0, 2, 58, 10, 3, 0, 2, 0|
|5A, 5d|178|0, 1, 52, 20, 0, 0, 1, 1|

## 4. A finite part of the low-energy determinant

We specify the model exactly to separate scheme choices from physics. Take a free vector of eight real chiral fermions on each \(C\) with the spin connection of its metric and trivial internal connection. The local flat-space 3–7 content motivating this model is given in [the D3–D7/O7 analysis, §2.3.2 and (3.16)](https://arxiv.org/pdf/0709.1482). Identification with the complete Euclidean curved-string sector is **not** assumed. Use dimensionless metrics in fixed units, the ordinary spin Dirac operator (chiral block \(D_+=\sqrt{2}\,\bar\partial\) in isometric spin frames), and no added finite local counterterms. Only norms are computed.

The norm for one complex chiral field is \(\det_\zeta(D_+^*D_+)^{1/2}\). The two chiral Laplacians have identical spectra by the polar decomposition and no kernel by §3. Eight real fields give four complex ones, hence the desired norm is \(\det_\zeta(\mathcal D^2)\) on the **full complex spinor bundle**. On the unit round sphere we use the standard [Dirac spectrum on spheres](https://arxiv.org/abs/gr-qc/9505009), with eigenvalues \(\pm k\) each of multiplicity \(2k\), \(k\ge1\). The full squared operator has zeta function \(4\zeta_{\mathbb R}(2s-1)\), giving the stated \(Z\). A choice of \(\bar\partial\) without the \(\sqrt2\) would change the finite factor.

There is also a formula for any smooth metric. By uniformization write it after pullback as \(g=e^{2\sigma}g_0\), with \(g_0\) unit round. Then
\[
 \log Z_C(g)=\log Z+
 \frac1{12\pi}\int_{S^2}\big(|\nabla_0\sigma|^2+2\sigma\big)\,dA_0.    \tag{4}
\]
To see this, use the standard conformal Dirac covariance, which in a unitary identification of the varying \(L^2\) spaces takes the form \(\mathcal D_t=e^{-t\sigma/2}\mathcal D_0e^{-t\sigma/2}\). Differentiating the trace for large real part of \(s\) and using cyclicity gives
\(\partial_t\zeta_{\mathcal D_t^2}(s)=2s\operatorname{Tr}(\sigma(\mathcal D_t^2)^{-s})\).
Use the standard heat expansion and Mellin continuation for smooth invertible elliptic Laplacians on closed surfaces. The inserted trace at zero is the constant heat coefficient. By the Lichnerowicz formula and [the local heat coefficient formula, §4.1](https://arxiv.org/pdf/hep-th/0306138) it is
\((4\pi)^{-1}\int 2\sigma(R_t/6-R_t/4)dA_t\).
This gives \(\partial_t\log Z_C=(12\pi)^{-1}\int\sigma R_t\,dA_t\). With positive Laplacian \(R_t\,dA_t=(2+2t\Delta_0\sigma)dA_0\), integration proves (4). In particular a constant radius \(R\) multiplies \(Z\) by \(R^{2/3}\), consistent with \(4\zeta_{\mathbb R}(-1)=-1/3\). This dependence by itself precludes interpreting the norm as a numerical holomorphic coefficient. The round reference norm for all such free fields on \(D_j\) is \(Z^{f_j}\).

The same computation gives a sharp bound without knowing the conformal factor. Write \(d\mu=dA_0/(4\pi)\). The [sphere Onofri inequality, (2)](https://arxiv.org/pdf/1403.5042) states that
\(\log\int e^v d\mu\le\int v d\mu+\tfrac14\int|\nabla_0v|^2 d\mu\).
Apply it with \(v=2\sigma\) in (4). With \(A_C\) the dimensionless area, this yields
\[
     \prod_{C\subset D_j\cap O} Z_C(g_C)
       \ \ge\ Z^{f_j}\prod_{C\subset D_j\cap O}\left(\frac{A_C}{4\pi}\right)^{1/3}.
\]
Round metrics of the specified areas attain equality in the class of free curve metrics. We have no reason to impose saturation on the Calabi–Yau induced metrics. This bound applies to the specified free block only.

**Certified evaluation.** To reproduce the enclosure, let \(N=16\). Euler–Maclaurin summation of \(\sum_{n\ge N}n^{-s}\) through \(B_{16}\), differentiated at \(-1\), gives
\[
\begin{aligned}
 \zeta_{\mathbb R}'(-1)={}&-\sum_{j=1}^{N-1}j\log j
   +\left(\frac{N^2-N}{2}+\frac1{12}\right)\log N
   -\frac{N^2}{4}+\frac1{12}\\
   &-\sum_{k=2}^{8}\frac{B_{2k}(2k-3)!}{(2k)!N^{2k-2}}+\epsilon,
 &|\epsilon|\le\frac{4\cdot14!}{6^{16}\,14N^{14}} .
\end{aligned}
\]
Indeed the rising factorial of length 16 vanishes there and its derivative is \(-14!\). The periodic Bernoulli function divided by \(16!\) is bounded by \(2\zeta_{\mathbb R}(16)/(2\pi)^{16}<4/6^{16}\) from its Fourier series. The remaining integral is \(\int_N^\infty x^{-15}dx\). For logs, first remove powers of two and use the odd series of \(2\operatorname{arctanh}((x-1)/(x+1))\) through degree 51 with geometric tail. For positive exponentials the verifier uses 96 Taylor degrees and bounds the rest by the first omitted term divided by \(1-y/98\) at the upper argument \(y<16\). All endpoint rounding is outward, in rational arithmetic.

## 5. Constructing the walls

In Examples 4 and 5 respectively use the lattice maps
\[
 R_4(a,b,c,d)=(a,c-d,b+d,d),\qquad R_5(a,b,c,d)=(a,b,d,c).
\]
They square to the identity, permute the rays and dual monomials, fix \(v_1\), preserve the orientifold and permute the O7 set. Let \(m(j)\) be the induced ray permutation. The two-face triangulations at the published d lifts lose respectively 147 and 83 triangles upon reflection. Therefore an argument treating \(R_i\) as a symmetry of those fans would fail.

For lifts \(h,g\) take \((1-t)h+tg\) for \(0\le t\le1\). At a square with old diagonal \(a,b\) and new diagonal \(c,d\) the rays obey \(v_a+v_b=v_c+v_d\). The old diagonal is lower if \(H=h_c+h_d-h_a-h_b>0\). With \(G=g_c+g_d-g_a-g_b<0\), the event time is \(H/(H-G)\). The following are exact path data. Reflected targets use \(g_j=h_{m(j)}\). The A and d two-face triangulations coincide in Examples 4 and 5.

|Source|Target|Walls|First square \((a,b,c,d)\)|First time|
|---|---|---:|---|---|
|1A|1d|1|(2,12,55,151)|5665/7069|
|2A|2d|1|(12,151,55,154)|549/890|
|3A|3d|1|(74,80,69,86)|3/131|
|1d|2d|1|(12,151,55,154)|1464/1805|
|1d|3d|8|(108,117,102,123)|243/7675|
|4d|reflected 4d|102|(43,47,11,88)|12251/1624947|
|5d|reflected 5d|48|(10,90,48,87)|19147/875464|

Here is why the finite method proves completeness without relying on a heuristic flip finder. The verifier enumerates the endpoint triangulations directly. It proposes diagonal changes in order of crossing, requiring the common parallelogram to lie in a unique two-face. For **every** triangle it checks all supporting inequalities at birth and death against every point of that face. Each excess is affine in \(t\), so is nonnegative throughout the interval. At birth and death the only possible extra tight point is the fourth corner of the certified square. The two endpoints of a nonzero interval cannot have the same extra tight point since each accepted square crosses strictly. Starting with a covering triangulation, each replacement covers the same parallelogram. This proves that the indicated triangles exhaust the lower subdivision, with no missing wall. The reflected paths reverse under reflection, with no event at the midpoint. The verifier independently computes the invariant midpoint triangulation. This gives a smooth hypersurface phase where reflection is geometric, mapping generic defining coefficients to their relabelling. No invariant complex structure at a prescribed flux vacuum is required.

**Local geometry.** The four rays have a common dual segment of lattice length one. In the rank-three saturated span, three corners form a basis by the minors check and the fourth is given by the parallelogram relation. The affine cone on this unit square gives the ordinary double point times a one-torus in the remaining direction. Indeed in square coordinates the four primitive dual semigroup generators can be taken as \((1,0,0),(0,1,0),(-1,0,1),(0,-1,1)\), with the sum of the first and third equal to the sum of the second and fourth. These generate since a negative first or second coordinate requires at least its absolute value in height, additively for two negative coordinates. Thus the chart equation is \(xy=zw\) times a torus. The restricted defining equation on that torus is a primitive binomial with a simple root, so the hypersurface eliminates the torus coordinate analytically. The diagonals give the two small resolutions (kernel or cokernel line of a rank-one two-by-two matrix), each with normal bundle \(\mathcal O(-1)^{\oplus 2}\) on the exceptional projective line \(C\). The old diagonal divisors contain \(C\), and the other two meet it once. The principal relations then give
\[
 (D_a\cdot C,D_b\cdot C,D_c\cdot C,D_d\cdot C)=(-1,-1,1,1).
\]
Every other divisor is disjoint. Exactly one corner is an O7 ray at every event. Hence \(s=O\cdot C=\pm1\) and \(B\cdot C=s/2\). This statement concerns the collapsing curve, irrespective of the flux quanta in the examples.

## 6. Two transport calculations

### 6.1 The sheaves

Write \(p:Y\to X\), \(q:Y\to X'\) for the common blowup with exceptional \(E=\mathbb P^1\times\mathbb P^1\) of bidegree \((-1,-1)\). Use the standard Bondal–Orlov ordinary flop theorem in the form [given for the functors BO in §1](https://arxiv.org/pdf/1507.02595). For a standard threefold flop between smooth varieties the functors
\[
   \Phi_k(F)=Rq_*\big(Lp^*F\otimes\mathcal O_Y(kE)\big)
\]
are equivalences on bounded derived categories of coherent sheaves for integral \(k\). We need just 0 and 1. We show which choice works and compute its images. For strict transforms, \(q^*D'=p^*D+(D\cdot C)E\), by restriction to a contracted ruling. This includes \(q^*O'=p^*O+sE\).

Define \(P_X F=I^*R\mathcal{H}om(F,\mathcal O_X(O))[1]\). The shift convention makes a divisor sheaf go to a divisor sheaf. By Grothendieck duality for proper maps of smooth varieties of the same dimension, \(q^!\mathcal O_{X'}=\mathcal O_Y(E)\) here, by the codimension-two blowup formula. For a divisor embedding \(i\), resolving its equation gives \(P_X(i_*L)=I^*i_*(L^{-1}\otimes\mathcal O_S(S+O))\), which fixes the specified objects up to isomorphism by (3) and the action on the Picard group (or pointwise fixation on O7). The sign action lifts to both contractions. Moving the duality through the pushforward gives a tensor power \((1+s-k)E\) alongside \(p^*\mathcal O_X(O)\). Consequently
\[
   P_{X'}\Phi_k\simeq\Phi_{1+s-k}P_X,\qquad
   k=(1+s)/2                                                        \tag{5}
\]
intertwines these contravariant functors. This is a statement about the functors, without a choice of orientifold signs on determinant lines.

For each E3 or O7 surface \(S\) let \(i:S\hookrightarrow X\) and take \(L=L_S\) from (3). We claim
\[
              \Phi_k(i_*L)\simeq i'_*L_{S'}.                         \tag{6}
\]
For an O7 surface use the specified line throughout. For an unaffected surface this is immediate. To check the two remaining cases, the derived pullback is an ordinary line on the total inverse-image divisor, pushed into \(Y\). Indeed the local resolution by the divisor equation remains injective after pullback. All surfaces and strict transforms used here are smooth, by the orbit calculation and the local small resolution description.

* If \(S\cdot C=1\), the total inverse image is the blowup of \(S\) at a point and maps isomorphically onto \(S'\). Squaring the pulled back line twisted by \(kE\) gives precisely \(q^*\mathcal O_{S'}(S'+O')\) there, since \(2k=1+s\). It agrees with the specified root off the exceptional locus, and the degree on the new exceptional curve is \(-k\). For an O7 corner here \(s=1\), so the root is exactly \(\mathcal O_{S'}(S')\).
* If \(S\cdot C=-1\), the inverse image is \(\widetilde S\cup E\), with \(\widetilde S\simeq S\). The kernel of restriction to \(\widetilde S\) is the line on \(E\) given by the pulled back \(L\) twisted by \(kE-\widetilde S\). On each \(q\)-fiber in \(E\) its degree is \((s-1)/2-k-0=-1\), using \(\widetilde S=p^*S-E\). Both direct images vanish by the cohomology of \(\mathcal O(-1)\). On \(\widetilde S\) the line is \(L(kC)\). Under the surface blowdown \(b:S\to S'\), this equals \(b^*L_{S'}(C)\). Indeed off \(C\) the roots agree by uniqueness on the punctured rational target (removing a point preserves Picard group on a smooth surface), or directly for the specified O7 line. The discrepancy is an integral multiple of \(C\) and its degree on \(C\) is \(-1\). Now \(Rb_*\mathcal O(C)=\mathcal O\) by the exceptional exact sequence, \(C^2=-1\) and the standard vanishing of higher direct images of the structure sheaf for a smooth point blowup.

This proves (6) simultaneously, including at a wall that touches a nonrigid O7. An equivalent local check uses the two degrees \((s\pm D\cdot C)/2\) of a locally extended divisor resolution. For each corner subtracting them from \(k\) gives \(\{0,1\}\). In particular changing the window independently for each object is unnecessary. The composite across a reflected path, followed by ray relabelling, gives the asserted permutation of the objects between the original and relabelled complex structures. It identifies Ext groups and hence algebraic determinant-of-cohomology lines. No isometry for a regularized nonzero-mode norm follows from derived equivalence alone.

### 6.2 The action

Let \(a=D\cdot C\), \(x=J\cdot C\) in string units, and identify the two real divisor spaces by strict transform. The cubic changes by \(-a^3\) on \(D\), since \(q^*D'=p^*D+aE\), \((p^*D)^2E=0\), \(p^*D E^2=-a\), and \(E^3=2\). Polarization gives a change of \(-ax^2/2\) in \(DJ^2/2\). The prime surface gains a point blowup if \(a=1\), loses one if \(a=-1\), and otherwise is unchanged. Thus its topological Euler characteristic changes by \(a\). Equation (2) independently checks this for all E3s at each wall.

Use the ordinary isolated \((-1,-1)\) curve genus-zero multiple-cover contribution, i.e. unit primitive GV number and its dilogarithm in (2.73). This is the standard local resolved-conifold input, consistent with the [ordinary flop formulas](https://arxiv.org/abs/alg-geom/9707008). Only this local term is compared here. Since \(2B\cdot C\) is odd, the change of the classical, curvature and local multiple-cover parts of \(g_s\operatorname{Re} T_D\), continued to the same real coordinate, is
\[
 -\frac{ax^2}2-\frac{a}{24}
 -\frac{a}{4\pi^2}\left[\operatorname{Li}_2(-e^{2\pi x})
                          +\operatorname{Li}_2(-e^{-2\pi x})\right]=0. \tag{7}
\]
The new curve pairs with \(-a\) and has area coordinate \(-x\). Differentiating the bracket gives \(-4\pi^2x\) and its value at zero is \(-\pi^2/6\) by the alternating Basel sum. Both arguments stay off the positive dilogarithm cut. Thus there is no residual local real constant even before division by \(c_D\). This does not prove continuation of the other worldsheet contributions or any quantum correction to the chiral coordinate.

## 7. What can be inferred about normalized numbers?

### Charge separation

Let \(V=H^2(X,\mathbb R)\). Use as an external input the favorable divisor presentation of §4.2 of [the construction](https://arxiv.org/pdf/2406.13751), namely that the \(h^{1,1}+4\) prime rays span \(V\) of dimension \(h^{1,1}\). Since the four principal relations are independent by the rank check, they exhaust the real relations. Write \(Q_j=[D_j]/c_j\). For a list with excluded labels \(B_0\), set the weights to zero at excluded labels. Then
\[
 \sum_j w_j Q_j=0\quad\Longleftrightarrow\quad
 w_j=c_j\langle u,v_j\rangle,\qquad
 \langle u,v_i\rangle=0\quad(i\in B_0).                               \tag{8}
\]
The notation \(B_0\) here denotes a list of indices only. The two lists considered are the full rigid set and the set retaining all except the conifold term.

The following lower bounds are sharp. In every nonzero relation, **each** of the positive and negative supports has at least the indicated cardinality.

|Examples|Full|Retained|\(\sum_j c_jv_j\) over all rays|
|---|---:|---:|---|
|1–3|37|47|\((-1848,-521,-540,-486)\)|
|4|25|25|\((-321,-108,-72,36)\)|
|5|24|29|\((-375,54,-126,-126)\)|

To prove sharpness and completeness of the computation, fix the weak signs of a minimizing nonzero covector, keeping zero entries zero. The resulting cone is pointed because the rays span. On any extreme ray the supports can only decrease. Such a ray has three independent active linear equations including the independent exclusions. The verifier completes the exclusions to every possible independent triple and takes the signed minors vector and its negative. The table is the smaller support minimum across these vectors. In particular no single charge aliases any other nonnegative combination of the listed charges except the identical monomial. More generally a sum supported on fewer distinct labels than the bound cannot coincide with any different nonnegative sum, by subtracting and cancelling common terms. This controls mixing within this charge semigroup, without a claim about additional brane sectors.

### Independence of conventions

An arbitrary additive period redefinition \(T_D\mapsto T_D+\lambda([D])\) for a complex linear functional on the complexified divisor space can be compensated by multiplying the prefactor by \(\exp(2\pi\lambda(Q_j))\). A common normalization multiplies every prefactor by the same scalar. A Laurent monomial is insensitive to both operations exactly when (8) holds and \(u\cdot\sum c_jv_j=0\). These are comparisons of representations of the exponential sum. In a fixed microscopic coordinate and Kähler convention they do not give license to discard parameters in the rest of the action.

On the retained set of Examples 1–3, the exclusions force \(u=(0,0,0,d)\), and the common normalization condition forces \(d=0\). On the retained set of Example 4, the exclusions give \(u=(0,b,c,c)\), hence a generator \((0,1,-3,-3)\). On the retained set of Example 5 they give \(u=(0,0,c,d)\), hence the generator \(u_5=(0,0,1,-1)\). The weights for both generators have gcd one. Thus in Example 5 equation (1) tests the **only** independent retained combination of this kind. The sum of absolute weights is 326. In Example 4 the reflection-odd generator \(u_4=(0,-1,1,-1)\) gives a different test on the full list. Its weight at 8 is 2, and dropping that term invalidates the test.

There is a further issue because the prime Euler term is not a period. Adjunction and the surface Noether formula give
\[
 e(D)=D^3+c_2(X)D=6\chi(\mathcal O_D)+\tfrac12 c_2(X)D .
\]
For both reflection-odd covectors \(u_i\), \(r_j=\langle u_i,v_j\rangle\) is odd under the permutation, the excluded nonrigid weights vanish, and the other divisors have \(\chi(\mathcal O_D)=1\) by rigidity. Hence \(\sum r_j e(D_j)=0\) by (8) and \(\sum r_j=0\). All the other real tree and worldsheet terms of (2.73) are linear in the prime class at a common point, with each instanton summand proportional to the intersection with its curve. The RR term is also linear. Thus **at either endpoint** the entire exponential cancels in the weighted product for the action as specified, even without (7).

### An analytic hypothesis and a symmetry prediction

Here is a precise sufficient hypothesis substantially weaker for the product test than requiring equality of every determinant across a wall.

1. Work on a local branch cover of the RR torus so the modes with charges \(Q_j\) are single-valued (period multiplication by six suffices for the listed charges). Assume the four-dimensional coupling permits extraction of these Fourier coefficients on a connected analytic continuation between endpoint chambers. In local real coordinates transverse to the RR translations, denote the complex coefficients by \(F_j\). Assume real analytic dependence, allowing patch transitions by a common nonvanishing scalar, by \(\exp(\lambda(Q_j))\), and by unit phases. Label charges by strict transform. Meromorphic extensions with removable denominators after cross multiplication also suffice. One sufficient situation is a real analytic family on an open neighborhood of each compact RR torus, with the stated changes of frame. Integrating against a character then gives real analytic coefficients by locally uniform power series on the compact fiber.
2. On open subsets at **both** ends these coefficients in the paper's conventions are given by the isolated terms with constants \(n_j\ne0\) and the stated actions, after factoring out the RR character. Any other sectors must not contaminate the same modes. A leading expansion can be used here only if this continuation holds at that order. A numerical fit at one vacuum does not suffice.
3. Relabelling the endpoint by \(R_i\) preserves the magnitude data up to the common and class-linear changes above, so the endpoint constants correspond to the original constants permuted by \(m\). This is covariance under relabelling of the entire background, together with independence from the changes of background needed to make the comparison. For example, in an unwarped flux-independent prescription one can relabel the defining polynomial as well. The reflection need not preserve the actual three-form flux or throat. For Example 4 apply these hypotheses before the throat truncation.

The last hypothesis relates *isomorphic* configurations after relabelling. The first concerns interpolation between different resolutions. None postulates the numerical value of the product. They are physical hypotheses, especially for a fluxed background with a varying branch structure.

To prove (1), form the product of \(|F_j|^{2w_j}\). Use cross multiplication where necessary, so that only nonnegative integer powers occur on either side. By (8) and \(\sum w_j=0\) it is independent of the allowed frames. It equals a constant \(K=\prod |n_j|^{2w_j}\) on an open initial patch by the exponential cancellation. The real analytic identity theorem propagates the cross-multiplied equality along the chain of patches. At the far end \(w_{m(j)}=-w_j\), so the same quantity is \(K^{-1}\). Since \(K>0\), \(K=1\). This also proves the corresponding full-list statement for \(u_4\). In Example 5 the term with label 13 is fixed and has weight zero, so the argument works directly in the truncation. For the symmetric midpoint alone, covariance of constant magnitudes in the same phase already yields this reciprocal argument without crossing a wall.

If one assumes in addition that the real individual actions extend analytically in a fixed convention with no unknown class-dependent real changes of frame, the same identity theorem applied to \(|F_j|^2\exp(4\pi\operatorname{Re}T_j/c_j)\) proves transport of individual magnitudes. In the presence of just a common real normalization take pairwise quotients first. The endpoint vector is then proportional to its permutation, and applying the order-two permutation twice forces the positive proportionality constant to be one. Thus
\[
        |n_j|/|n_{m(j)}|=1 .
\]
There are 32 E3 and 8 stack pairs in Example 4, with the E3 pair \((8,9)\) lost after truncation, and 31 E3 and 7 stack pairs in Example 5, all retained. The exact lists are printed in `verification_output.txt`. A parallel prediction comparing Examples 1–3 requires independence of their different flux choices and a common frame. No conclusion about phases follows from these norm arguments.

### Quantitative test of what is missing

Define a residual positive number \(H_j=|n_j|/Z^{f_j}\) for E3 labels, and \(H_j=|n_j|\) for stacks. This definition is meaningful even without a factorization theorem for the string amplitude. If the free fields occur as assumed, the residual includes (4) beyond the round term and the conversion to a holomorphic normalization. The verifier computes
\[
    \sum_{j\text{ E3}} c_j\langle u_i,v_j\rangle f_j=
    \begin{cases}-14&i=4,\\5&i=5.\end{cases}
\]
Under the three product hypotheses the residual products must therefore be \(Z^{14}\) on the full list of Example 4 and \(Z^{-5}\) on the retained list of Example 5. In particular assigning just the unit round charged factors and a universal constant would fail this test. For comparison, the fourth-coordinate covector on the first three d lifts gives charged exponents \(-359,-360,-341\). It cancels class-linear changes but has total weight \(-486\), so no normalization-independent unit-product prediction is made there.

## 8. Limits of the calculation

Neither an isomorphism of derived objects nor vanishing cohomology fixes a Quillen norm, an orientation, or the conversion of a low-energy determinant to the holomorphic superpotential. The local action identity does not establish the analytic hypothesis for the full coupling. For instance a finite class-dependent matching factor outside the allowed transitions, or a new sector at an existing Fourier frequency, would require a new analysis. There is no proof here that all discrete gauge, flux and orientifold data are transported in the flux vacua. We use only the explicit geometric sheaves and the specified B lift.

The [string-field-theory normalization prescription](https://arxiv.org/abs/2204.02981) and the [new supersymmetric index representation](https://arxiv.org/abs/2301.03602) motivate the missing calculation. One would still have to evaluate the regulated annulus and Möbius amplitudes with massive and neutral sectors, match the zero-mode measure and the chosen chiral coordinates, determine phases and give the gauge threshold and scale matching for the condensates. The free two-dimensional answer omits those inputs. Even imposing every pair equality leaves one unknown magnitude per orbit. No absolute \(A_D\) has been computed, and the choice \(n_D=1\) has neither been verified nor excluded.
