# Compact divisor sums and the tip response in five KKLT geometries

**PC-11322 · Partial Result**

## 1. Result and scope

The question asks for a ten-dimensional solution. This paper determines some **linear observables of the compact warp equation** and the extent to which they constrain the tip. The results apply on a smooth double cover. They do not require knowing its Ricci-flat metric. There are three main conclusions.

* On the five dS fans, two independent logarithmic contact terms in a principal divisor sum can be removed while retaining unit sensitivity to the conifold divisor and excluding the first stack. Table 2 gives a unique rational choice with these properties in each case. The cancellation uses the dS phase. In examples 1 and 2 the accompanying public O3 list instead agrees with the AdS phase.
* In a local smoothing chart, any radial redistribution of a fixed amount of D3 charge changes the four toric sums in just **one direction**, computed below. This statement holds on the compact space for any fixed Kähler metric. The resulting volume response for a truncated Klebanov–Strassler (KS) flux distribution relative to its UV shell is elementary. A finite part of the full compact problem can thus be evaluated before solving for a bulk Green function.
* The divisor and tip kernels probe very different radii. For the KS profile truncated at any radial parameter $T\ge10$, the interval $0\le t\le3$ accounts for less than 4.6% of the integrated divisor response and over 83% of the tip-to-boundary warp difference in the radial metric model. We give sharp inverse bounds, an angular error estimate and a metric defect formula. These fractions concern integrals of **enclosed** charge, not the fraction of charge carried inside $t=3$.

All tables use the numbering of [arXiv:2406.13751v2, §§4–5 and Table 2](https://arxiv.org/pdf/2406.13751v2). Numerical claims about the throat are conditional, including the existence of a chart out to the specified $T$. None of the results assigns a physical $T$ to a candidate.

### Equations and assumptions

Use length units with a unit D3 on the cover having coefficient one in the scalar equation. Take a fixed connected compact smooth Kähler threefold $(X,g,J)$, with $J$ the Kähler form, and a holomorphic isometric involution. Use the Einstein-frame ansatz $ds_{10}^2=H^{-1/2}ds_4^2+H^{1/2}g$ where appropriate. Write $dV=J^3/6,\ \Delta=\mathrm{div}\,\mathrm{grad}$. The scalar problem is

$$
  -(\Delta H)dV=\rho,\qquad \int_X\rho=0,\qquad
  V_i(H)=\int_{D_i}H\,J^2/2.                                      \tag{1}
$$

Here $H=e^{-4A}$ in the scalar approximation. We integrate **on the cover** throughout, including on fixed divisors. The metric interpretation requires $H>0$. Mathematical differences of solutions and regulated fields may have either sign. The constant mode of $H$ is arbitrary. We use standard compact Poisson solvability and elliptic regularity, giving a solution unique modulo constants for a zero-mass smooth source. For singular sources we specify limits below.

Equation (1) is the linear D3-charge sector of the ISD (imaginary self-dual) description, in the convention of [arXiv:1610.02403, (2.2)–(2.4) and Appendix A](https://arxiv.org/pdf/1610.02403). The divisor log identity below builds on the warped Kähler coordinate and mobile D3 calculations in [arXiv:1411.2623](https://arxiv.org/abs/1411.2623) and [hep-th/0607050](https://arxiv.org/abs/hep-th/0607050). We keep the source measures fixed when declaring metric independence. Even ISD flux representatives can depend on the metric.

We assume the smooth toric phases and involution specified below. For the contact calculations use ordinary negative O3 planes, no induced bundle charge, and locally cancelled seven-brane stacks. In the doubled convention of [2406.13751, (2.27)–(2.30)](https://arxiv.org/pdf/2406.13751), assign $-1/2$ per O3 and a smooth signed density $\sigma_s$ on each stack $D_s$ of total $-\chi(D_s)/2$. Only these totals enter the divergences. Other sources are smooth or supported away from the divisors under test, with integrable logarithms. The total charge constraint still applies. We do not model an anti-D3 by assigning its signed Bianchi charge as its warp source. In a nonsupersymmetric solution the five-form potential and the warp factor need separate equations. In particular (1) is not claimed to be the full anti-D3 or condensate equation. For the quantization and bundle issue see [arXiv:2612.06295, §2 and Appendix B.5](https://arxiv.org/html/2612.06295v1). The five original geometries here are inputs even if their original flux choices require modification.

## 2. A compact identity and its source contacts

Use primitive rays $p_i\in\mathbb Z^4$ of the ambient toric variety that meet $X$, with $D_i$ the corresponding restrictions. Assume the hypersurface meets the torus strata transversely and the boundary is simple normal crossings on $X$. For an integral covector $m$, let $\chi^m$ be the torus character, $b_i=m\cdot p_i$, and set

$$
 L_m=\log|\chi^m|,\qquad B_m(H)=\sum_i b_i V_i(H).
$$

Extend both linearly to rational or real $m$, without choosing roots of meromorphic functions. On a smooth toric chart the order of the character along $D_i$ is $b_i$, by writing the monomial in a lattice basis containing the rays. In Kähler coordinates the Poincaré–Lelong formula gives

$$
 (\Delta L_m)dV=2\pi\sum_i b_i\,dV_{D_i},\qquad
 B_m(H)=-\frac1{2\pi}\int_X L_m\,d\rho.                              \tag{2}
$$

Indeed a local unit has pluriharmonic log modulus, and each log of a transverse complex coordinate has normal flux $2\pi$ by the circle integral. The Kähler trace gives the induced surface measure. Pair with $H$ and use self-adjointness. Pairing with 1 also shows invariance under adding a constant to $H$. A neutral transfer of charge therefore has an exact compact response without any UV boundary condition on $H$. The formula applies first to smooth data. Shell data below can equivalently be taken as weak limits of smooth radial layers, since their log averages are continuous. A shell at positive radius gives a continuous single-layer potential (the Green singularity is of order distance to the power $-4$ in six dimensions, integrable on a five-dimensional shell).

### Regularization

To make the contact prescription precise, take a finite smooth partition of unity on each source support subordinate to holomorphic normal-crossing coordinate charts, compactly inside those charts. At each source point translate the coordinates by $\epsilon Z$, where $Z$ has a fixed smooth compactly supported probability density in the unit ball of $\mathbb C^3$. Average the displaced point masses with the original partition weights. Use scales $\epsilon_3,\epsilon_7$ common within the two source types. One can symmetrize by the involution. This preserves charge and gives smooth sources for positive scales.

At an O3 on $D_i$, the averaged logarithm of that local coordinate is $\log\epsilon_3+\mathbb{E}\log|Z_i|$. The latter expectation is finite by polar integration. On a stack the same statement holds for its defining coordinate with $\epsilon_7$. Logs of other divisors along the stack have finite limits after integration. Indeed each transverse coordinate restricts to a coordinate on the stack, and translations of its locally integrable logarithm converge in local $L^1$ by smooth approximation. Smooth units converge uniformly on the smaller charts. In particular correlations among the displaced coordinates introduce no mixed log terms.

Let $n_i$ count the isolated O3 points on $D_i$, including multiplicity, $S$ index the stacks, and put

$$
 u=\sum_i n_i p_i,\qquad v=\sum_{s\in S}\chi(D_s)p_s .
$$
By (2) the regulated sum is
$$
 B_m(H_\epsilon)=
 \frac{(m\cdot u)\log\epsilon_3+(m\cdot v)\log\epsilon_7}{4\pi}
 +C_m+o(1).                                                         \tag{3}
$$

The finite constant depends on source details and coordinate choices. With $m\cdot u=m\cdot v=0$ the limit exists for independent removal of the two common scales. For example, changing a common radial displacement law within a type adds the same constant to each incident log, which then cancels. Site-dependent changes of radii need not cancel. This result controls only the geometric integral. It does not prescribe a string regulator, a Pfaffian, or a subtraction for the physical gauge coupling. Classical local singularities and their possible resolution are discussed in [arXiv:2101.05281](https://arxiv.org/abs/2101.05281).

One can recover the same contact coefficients **for each divisor separately**. Fix the mean of $H$ to $\bar H_X$ and write $v_i^0=\int_{D_i}J^2/2$, $V_X=\int_XdV$. Choose a smooth Hermitian norm on the divisor line bundle and write $\ell_i$ for the log norm of its canonical section. Local defining functions give
$(\Delta\ell_i)dV=2\pi dV_{D_i}+f_i dV$
with smooth $f_i$ of integral $-2\pi v_i^0$. Solve
$\Delta w_i=-f_i-2\pi v_i^0/V_X$.
Then $\phi_i=\ell_i+w_i$ gives the exact smeared formula
$$
 V_i(H_\epsilon)=\bar H_X v_i^0-\frac1{2\pi}\int_X\phi_i\,d\rho_\epsilon
 =\frac{n_i\log\epsilon_3+\mathbf{1}_{\{i\in S\}}\chi_i\log\epsilon_7}{4\pi}
 +C_i+o(1).                                                         \tag{3a}
$$
This follows by the same local log calculation. The functions $w_i$ generally require the global metric. In the sum with weights $b_i$, the difference $\sum b_i\phi_i-L_m$ is harmonic and therefore constant, explaining exactly what (2) eliminates.

The same calculation accommodates smooth added stack charges $q_s$ by replacing $v$ by $v-2\sum_s q_s p_s$. A point whose charge changes by $q$ changes $u$ by $-2q\sum_{i:\,\mathrm{point}\in D_i}p_i$. Thus imposing $m\cdot p_1=0$ also protects the cancellation against arbitrary additional smooth charge on stack 1, with compensating charge away from the divisors. This need not protect it against all other bundle choices.

## 3. Recovering the two contact vectors from the actual fans

### Reproducible input

The numerical input is the [public candidate data at commit 83c2eb2](https://github.com/AndreasSchachner/kklt_de_sitter_vacua/blob/83c2eb2e24fddad696424cf851fb130c67321ffa/data/dS_examples/data.p), compressed file SHA-256
`2c1e8871bbcc6c2636599060b4ab11c1082b58a88d75db74633f1ea2c6632b84`. The [example notebook](https://github.com/AndreasSchachner/kklt_de_sitter_vacua/blob/83c2eb2e24fddad696424cf851fb130c67321ffa/notebooks/working_with_examples.ipynb) identifies the two height columns and the conifold omission. The verifier embeds the integer facts so it need not deserialize external files. In example order 1 through 5, take

* `points` from index zero through the length of `heights dS` minus one, plus all `dual points`. Both start at the origin. The first three examples share these two arrays.
* The two integer columns `heights AdS` and `heights dS`, the `O7s` list as a sorted set and the first three entries of each `O3s` row (the last entries are all 1). Retain the O3 triples as stored, then **add one** to each label for comparison with the reconstructed fan. We infer the indexing by exact incidence matching below. Taking the triples literally as one-based would even put isolated fixed points on fixed surfaces, e.g. label 1 in the first example.
* The omitted conifold ray $k$ is $10,10,10,8,13$, respectively. The listed rigid rays run from 3 to 154 in the first three and 2 to 97 in the last two. We use these as input selections without proving the purity of instantons.

### Exact reconstruction

Here and below use the standard toric orbit–cone correspondence, the toric Euler sequence on the smooth locus, adjunction, the Chern–Gauss–Bonnet theorem and the topological and holomorphic fixed-point formulas. We specify their applications to make the calculation reproducible. The full smooth hypersurface, its generic stratum intersections, the specified Hodge actions and the ambient crepant star triangulations inducing these height restrictions are hypotheses. Only their relevant two-dimensional faces are needed. We do not infer smoothness at the chosen complex structure from a list of heights.

1. Let $Q$ be the dual list. The polar is cut out by $q\cdot p\ge-1$. The verifier solves every nonsingular four-plane intersection, keeps feasible vertices and checks integrality. Boundedness follows by exhibiting every signed coordinate vector in the cone of the normals. The integer box between vertex extrema suffices. Precisely the nonzero points with at least two distinct active normals are the rays retained. Reverse enumeration checks the dual list. The restriction to odd first coordinate of the polynomial exponents in [2406.13751, (4.4)–(4.7)](https://arxiv.org/pdf/2406.13751) removes no vertices. A dual vertex would have at least four incident rays.
2. Each primal two-face is recovered by imposing equality for two distinct dual points and requiring affine rank two. Among pairs giving that face the maximum gcd of coordinate differences is the lattice length $l$ of its dual edge. In any nonsingular two-coordinate projection of the face, enumerate noncollinear triples and keep those whose affine height plane is strictly below all other points of the face. A tie on a supporting plane fails verification. Check all points are used and the gcd of the $3\times3$ minors of each ray triple is one, so the rays extend to a lattice basis.
3. A torus orbit of a cone contained only in a facet interior sees a single nonzero vertex monomial and misses $X$. On the one-dimensional orbit of a triangle spanning a two-face, the surviving Laurent polynomial has nonzero endpoints at distance $l$ in the primitive character. It has $l$ roots in the torus counting multiplicity. There are no further endpoints on $X$. Hence the square-free triple number $I_{ijk}=\int_X D_iD_jD_k$ is $l$ for this triangle and zero otherwise. All pairs meeting $X$ appear in such triangles.
4. Since $\sum p_iD_i=0$ componentwise in the divisor class group, solve
$$
 p_i I_{iij}+p_j I_{ijj}=-\sum_{k\ne i,j}p_k I_{ijk},\qquad
 p_i I_{iii}=-\sum_{j\ne i}p_j I_{iij}.
$$
   An absent pair has zero intersection product. All systems must have integral answers and satisfy all four components. Along $X$ the ambient Chern class is $\prod_i(1+D_i)$, and the normal line has first Chern class $\sum_iD_i$. Thus $c_2(X)=\sum_{j<k}D_jD_k$. A second adjunction and Gauss–Bonnet give
$$
 \chi_i=I_{iii}+\sum_{j\ne i}I_{iij}
                 +\sum_{j<k,\ j,k\ne i} I_{ijk}.                     \tag{4}
$$
5. The sign involution is the torus element represented by $e_1=(1,0,0,0)$ modulo 2. On a smooth cone orbit its stabilizer consists of the subtorus generated by the rays, so the fixed-orbit condition is membership of $e_1$ in their mod-2 span. A singleton gives a fixed stack. No pair sum equals $e_1$. A triple sum equal to $e_1$ gives $l$ isolated points, incident to exactly those three divisors. Disjointness and multiplicities are checked. This also explains why $u$ counts three ray contributions per point although each point occurs once in the tadpole.
6. As independent checks, the total fixed Euler number is $2(2+h^{1,1}+h^{2,1})$ by the topological Lefschetz formula with all $H^2$ even and all $H^3$ odd, as in §2.2 of the candidate paper. On the rigid list the verifier checks $I_{iii}+\chi_i=12$, the Noether formula for arithmetic genus one. For a connected non-stack surface with $h^{0,1}=h^{0,2}=0$, holomorphic Lefschetz for the structure sheaf gives $n_i=4+\sum_{s\in S} I_{iis}$. In fact each point contributes $1/4$, and each fixed curve $C$ contributes the degree-two term of $\mathrm{Td}(TC)/(1+\exp(-c_1(N_{C/D_i})))$, namely $-K_{D_i}\cdot C/4$. Adjunction gives $K_{D_i}=D_i|_{D_i}$. This equality is tested numerically without using it to infer the O3 loci.

### Phase test and source sums

**Table 1.** Each dS fan for 1–3 has 364 triangles (four of dual length two). Each for 4–5 has 248 (all of length one).

|Example|AdS O3|dS O3|Stored O3|dS triple missing from stored, one-based|Stacks|dS sum of stack Euler numbers|
|---|---:|---:|---:|---|---:|---:|
|1|59|60|59|(2,55,151)|36|260|
|2|60|61|60|(55,151,154)|36|259|
|3|67|68|68|none|36|252|
|4|40|40|40|none|22|160|
|5|34|34|34|none|22|166|

In 1–3 exactly one diagonal changes from $(s,c)$ to $(a,b)$ in the relevant faces. The tuples $(s,c,a,b)$ are $(12,2,55,151),(12,151,55,154),(80,74,69,86)$. The height excess $h_s+h_c-h_a-h_b$ changes respectively from $-5665,-1647,-3$ to $1404,1023,128$. All four surrounding triangles have unit dual length. The old diagonal meets a stack at $s$. In each case (4) decreases $\chi_s$ by one and no other stack Euler number changes. The new isolated point is $(c,a,b)$. In particular
$$
 \Delta(u+v)=p_c+p_a+p_b-p_s=2p_c
$$
by the parallelogram identity. Only the total charge is unchanged. The tabulated O3 column therefore needs a phase check before use as input to a localized dS warp solver. This comparison does not imply a mistake in a scalar potential calculation that never uses those locations.

**Table 2.** Exact dS moments. The last two columns define $m_*=N/d$.

|Example|$u$|$v$|$N$|$d$|
|---|---|---|---|---:|
|1|(-972,-254,-316,-244)|(-1224,-372,-348,-334)|(0,5158,1483,-7290)|1483|
|2|(-967,-256,-310,-240)|(-1227,-370,-352,-336)|(0,1640,232,-2049)|232|
|3|(-1126,-290,-346,-308)|(-1162,-356,-338,-306)|(0,443,5227,-6289)|5227|
|4|(-224,-100,-60,34)|(-170,-76,-26,28)|(0,-199,54,-490)|544|
|5|(-220,26,-86,-70)|(-222,46,-84,-90)|(0,465,-220,443)|465|

Here $p_1=e_1$. Cross the last three components of $u,v$ and divide by the gcd to obtain the nonzero primitive null vector with first coordinate zero. Evaluation on $p_k$ gives $d\ne0$. Consequently
$$
 m_*\cdot u=m_*\cdot v=m_*\cdot p_1=0,\qquad m_*\cdot p_k=1           \tag{5}
$$
has exactly one solution. The associated compact observable is
$\mathcal P=\lim B_{m_*}(H_\epsilon)$. Its finite background is undetermined. Its change for the throat source below is computable.

For contrast, among the retained rigid divisors alone choose $m=e_4,e_4,e_4,e_2,e_3$ in the respective examples. These vanish on all omitted rays including $k$. Their coefficients of $\log\epsilon/(4\pi)$ at equal scales are $-578,-576,-614,-176,-170$. Thus even restricted to the retained list, the raw log terms cannot all be represented by a single linear functional on divisor classes. Every such functional would give zero on this principal relation. Physical instanton actions can include other terms, so the observation is a constraint on interpreting raw geometric volumes as chiral coordinates.

## 4. Exact radial transfer on the compact threefold

### Why the local divisor is a matrix entry

Work near either conifold in the open torus orbit of the divisor $D_k$, away from all other toric divisors. We assume the following local nondegeneracy conditions. The restricted polynomial in two torus coordinates has an isolated nondegenerate critical point with critical value near zero. The coefficient of the first power of a transverse parameter has a simple zero in the remaining torus coordinate at the limiting node. Assume both patches exist and are exchanged. These hypotheses implement the local construction of [2406.13751, §4.3](https://arxiv.org/pdf/2406.13751) without truncating the polynomial to four terms.

We can exhibit an explicit normal form **preserving the toric character**. Denote the exponent of $x$ by $\xi$. The following entries use the standard coordinate covectors $e_j$. Translate the face $q\cdot p_k=-1$ by subtracting its indicated $q_0$, and use $r=\chi^{u_r},s=\chi^{u_s}$.

|Examples|$q_0$|$\xi$|$u_r$|$u_s$|Powers in $A(s)$|Powers in $B(s)$|
|---|---|---|---|---|---|---|
|1–3|(-1,-1,0,0)|$e_3$|$e_2$|$e_4$|0,1,2|1,2|
|4|(-1,0,0,1)|$e_3$|$e_3+e_4$|$e_2$|0,1|1,2|
|5|(-1,0,0,0)|$e_2$|$e_3$|$e_4$|0,1|0,1|

The verifier checks the whole translated support equals the indicated powers $j u_s$ and $u_r+j u_s$. Also $p_k\cdot\xi=1$, and $\xi,e_1-(p_k)_1\xi,u_r,u_s$ form a unimodular basis, with the last three having zero order at $D_k$. Denote the second character by $y$. Dividing by the nonvanishing $q_0$ monomial reduces the equation to
$$
 A(s)+r B(s)+x\,h(x,y,r,s)=0.
$$
At $x=0$ only powers 0 and 2 of $y$ occur in $h$, because the surviving $q\cdot p_k=0$ terms have $q_1=\pm1$ and the reference exponent has first entry $-1$. Both powers occur in the support. Nonvanishing of their evaluated coefficients is a hypothesis. It gives the two simple roots of opposite sign at the limiting node.

Assume nonzero endpoint coefficients in $B$ and write $B(s)=b\,s^j(s-s_0)$, with $j=1,1,0$ in the three rows. Let $a=A'(s_0)\ne0$, $a_2$ the quadratic coefficient (possibly zero). Set
$$
 w=s-s_0,\qquad z=-a-a_2 w-r b s^j,\qquad \mu=-A(s_0).
$$
Then $A+rB=-\mu-zw$. Since $s_0 b\ne0$ and $h_y\ne0$ near each simple root, the holomorphic inverse function theorem gives coordinates $x,h,z,w$ and the exact equation
$$
 Z=\begin{pmatrix} x&z\\ w&h\end{pmatrix},\qquad
 \det Z=\mu\ne0,\qquad D_k=\{x=0\}.                                \tag{6}
$$
In particular, $x$ is a rank-one matrix coordinate, which matters for the angular average. No relation between $\mu$ and a globally normalized period is assumed.

Take the patches large enough in these coordinates for the complete orbits through $0\le t\le T$, with a little room to spare. This is an additional condition, not implied for a prescribed $T$ by the local normal form. Use the probability measure $\nu_t$ obtained by
$$
 Z=\sqrt\mu\, U\,\mathrm{diag}(e^{t/2},e^{-t/2})\,V,\quad
 U,V\ \text{independent Haar on }SU(2).
$$
Thus $\mathrm{tr}(Z^\dagger Z)=2|\mu|\cosh t$. Choose transported charts on the two patches, identified by the involution. The character log moduli are unchanged under the sign action.

### Mean and variance

For each character, $L_m=b_k\log|x|+\log|\mathrm{unit}|$ in each chart, extended by linearity. A nonvanishing holomorphic unit has a holomorphic logarithm on the orbit domain. Indeed, by polar decomposition this domain retracts to $SU(2)$ (shrink the positive Hermitian factor to the identity using its real powers), so it is simply connected. Its real part has constant orbital mean. Indeed, averaging the holomorphic logarithm over the compact group gives a holomorphic invariant on the orbit domain. The infinitesimal left $SU(2)$ fields annihilate it and their complex span is the full tangent space of the nonzero determinant fiber. The average is constant on the connected domain. This uses no invariance of $g$.

Set $F(t)=t\coth t-1,\ F(0)=0$. With independent uniform variables $R,S$ on $[0,1]$,
$$
 |x|^2\ \stackrel{\rm law}{=}\ |\mu|\,[e^t R+e^{-t}(1-R)]S .
$$
Indeed a Haar first row is uniform on the unit three-sphere in $\mathbb C^2$, whose first squared modulus is uniform (normalize two independent standard complex Gaussians). Conditional on this row, the second independent rotation contributes the same uniform factor. Integrating the logarithm and its square gives
$$
 \mathbb{E}_{\nu_t}\log|x|=\tfrac12(\log|\mu|+F(t)-1),\qquad
 \operatorname{Var}_{\nu_t}\log|x|=
 \frac{2-t^2\operatorname{csch}^2t}{4}.                             \tag{7}
$$
For the bracket in the law, uniform on $[e^{-t},e^t]$, the log moments are $F$ and $t^2-2t\coth t+2$. For $S$ they are $-1,2$. This proves (7), including the continuous limits at zero.

### The transfer theorem

In **each** patch transfer mass from the outer orbit to an arbitrary radial measure $q$ of total $Q_T$, writing
$$
 \delta\rho_{\rm patch}=\int_{[0,T]}\nu_t\,dq(t)-Q_T\nu_T,\qquad
 Q(t)=q([0,t]).
$$
Here $q$ is the radial measure, and $dq(t)$ denotes integration against it. One can also use signed measures of finite variation. Use smooth profiles near the tip when evaluating a pointwise warp difference. All divisor changes below concern (1) with the same reference metric, and the two patches together. A fixed remainder of the compact source, including the localized sources of §2, cancels in the difference. This is a decomposition of a source by inserting and subtracting a shell. It requires no physical negative shell.

Combining (2) and (7), the log of the unit, $\log|\mu|$, and all constants disappear by neutrality separately in each patch. Fubini gives
$$
 \boxed{\displaystyle
 \delta B_m=\frac{m\cdot p_k}{2\pi}\int_0^T F'(t)Q(t)\,dt,\qquad
 \delta\mathcal P=\frac1{2\pi}\int_0^T F'(t)Q(t)\,dt .}              \tag{8}
$$
For a single patch divide by two. For a shell atom at zero the statement for the divisor sums refers to the limit of layers via (7). An equivalent vector form is
$\sum_i p_i\delta V_i=p_k\,\delta\mathcal P$.
Since $F'>0$ on $t>0$, the image really is one-dimensional. In particular
$\delta V_i-\mathbf{1}_{i=k}\delta\mathcal P$
annihilates the four toric relations. If these generate all real relations, this difference descends to a linear functional on the divisor classes. This says nothing about its size. Radial rearrangements leave the principal sums supported on retained divisors invariant. The nonzero response in (8) involves the omitted conifold divisor.

### The absolute throat term in a fixed character convention

The five supports give more than a difference formula. Although a patch with nonzero mass by itself has no compact Poisson solution, one can evaluate its contribution to the right side of (2) using a fixed normalization of the toric characters. This term depends on that normalization. Constants cancel once all sources are added.

By (5) and the displayed unimodular basis there are unique rational $l,n$ such that
$m_*=\xi+l u_r+n u_s$. There is no $y$ exponent because the first component vanishes. Thus $U=l\log|r|+n\log|s|$. Its orbital mean is constant and can be evaluated at the tip. Put $\delta=|\mu|^{1/2}$ and assume $\delta<|s_0|,\ (1+|a_2|)\delta<|a|$ for this explicit expansion. At $t=0$, the off-diagonal entries are $z=\sqrt\mu\,\beta,\ w=-\sqrt\mu\,\bar\beta$, with $\beta$ uniform on the complex unit disk. In particular the mean log of $s_0+w$ is $\log|s_0|$ by the circle mean theorem. The numerator of $-r$ is $a+z+a_2w$. Expanding its log about $a$, only terms of even order $2k$ with equal powers of $\beta,\bar\beta$ survive. Since $\mathbb{E}|\beta|^{2k}=1/(k+1)$,
$$
 \bar U=
 l\left(\log\left|\frac{a}{b s_0^j}\right|-
  \Re\sum_{k\ge1}\frac{\binom{2k}{k}}{2k(k+1)}
               \left(\frac{-\mu a_2}{a^2}\right)^k\right)
 + n\log|s_0| .                                                       \tag{8a}
$$
The bound on the numerator perturbation justifies uniform convergence. The series vanishes in examples 4 and 5. With $b_0=4|\mu a_2/a^2|<1$, the absolute tail after $K$ terms in the sum is at most $b_0^{K+1}/[2(K+1)(K+2)(1-b_0)]$ by $\binom{2k}{k}\le4^k$. Consequently the **paired interior source term** in (2) is
$$
 -\frac{Q_T}{\pi}
 \left[\tfrac12(\log|\mu|+F(T)-1)+\bar U\right]+\delta\mathcal P .     \tag{8b}
$$
This adds back the removed UV shells. It is a formula in the actual complex polynomial coefficients, which we have not fixed by an inverse period map. A different chart can define a different radial source. The specification (6) and its frame matter.

### Angular perturbations

For an angular error at fixed radial profile write an additional per-patch source as $r_t\,d\nu_t\,d\lambda(t)$, where $\lambda$ is positive, $\int r_t\,d\nu_t=0$ and the two patches are images. For $m_*$ write $L_{m_*}=\log|x|+U$, where $U$ collects the log units. Cauchy–Schwarz gives the error bound
$$
 |\mathrm{error}|\ \le\ \frac1\pi\int
 \left[\tfrac12\sqrt{2-t^2\operatorname{csch}^2 t}
       +\|U-\langle U\rangle_t\|_{L^2(\nu_t)}\right]
 \|r_t\|_{L^2(\nu_t)}\,d\lambda(t).                                  \tag{9}
$$
For the basic integral character defining $x$, $U=0$. Its **change** is finite even if the background needs subtraction. The corresponding inner angular operator norm in (9) is attained for signed errors proportional to the centered log. A delta at the angular location of an antibrane has no such $L^2$ bound. Formula (2) would instead sample the actual log there for a scalar point transfer off the divisors.

## 5. Exact finite KS contribution and conditional budgets

Use the standard KS radial profile as a **source input**. In the normalization of [hep-th/0108101, (49)–(50), (54)–(58), (63)–(66)](https://arxiv.org/pdf/hep-th/0108101) and [hep-th/0007191, (88)](https://arxiv.org/pdf/hep-th/0007191), take
$$
 Q(t)=\alpha F(t)F'(t),\qquad \alpha=g_s M^2/(2\pi).                 \tag{10}
$$
To see the normalization, $B_2\wedge F_3$ on the orbit has coefficient $g_s M^2(\alpha')^2\ell(t)/4$ in the product of the five standard $g^i$ forms, with
$$
 \ell=F(t)(\sinh 2t-2t)/(4\sinh^2t)=F F'/2.
$$
The angular integral of the product is $64\pi^3$ (two sphere integrals of $4\pi$ and fiber period $4\pi$, with orientation chosen positive). Division by $(4\pi^2\alpha')^2$ gives
$$
 \frac{g_s M^2(\alpha')^2 (F F'/2)}{4} \cdot \frac{64\pi^3}{16\pi^4(\alpha')^2}
 = \frac{g_s M^2 F F'}{2\pi},
$$
matching (10) and [hep-th/0108101, (38) and (71)](https://arxiv.org/pdf/hep-th/0108101). This counts flux in one patch with zero additive tip charge. We have $F'=\coth t-t\operatorname{csch}^2t>0$ from $\sinh 2t>2t$, and $F''=2F\operatorname{csch}^2t>0$. Hence $Q$ increases strictly from zero.

With $h=\coth T,\ s=h^2-1$, the result is
$$
 \boxed{\displaystyle
 \delta\mathcal P(T)=\frac{\alpha}{2\pi} I(T),\qquad
 I(T)=\int_0^T F(F')^2\,dt
 =\frac{(2T^2+1)h-4T-3Ts-T^3s^2+3T^2hs}{4}.}                       \tag{11}
$$
Differentiate the right side using $h'=-s,\ s'=-2hs$, obtaining $(Th-1)(h-Ts)^2$. At zero the only possible pole is $1/T$, with numerator coefficient $1-3-1+3=0$. Oddness leaves zero constant. The verifier checks the derivative as a polynomial identity. At large $T$, $I=T^2/2-T+1/4+O(T^2e^{-2T})$. Equation (11) is a relative compact divisor observable. It is distinct from the usual non-elementary integral giving the KS warp factor.

### Charge cap

Assume the doubled flux tadpole is $Q_O+2$ with $Q_O=\chi_{\rm fixed}/2$ as in the original examples, both patches obey (10), and the remaining flux has nonnegative integrated D3 charge. Then $Q(T)\le B=(Q_O+2)/2$ in each, giving $B=81,81,81,51,51$. Define $T_{\max}$ by $Q(T_{\max})=B$. The continuous strictly increasing unbounded profile proves uniqueness and $T\le T_{\max}$. Bundle changes or negative net bulk flux can change the bound.

**Table 3.** Enclosures use $g_s$ within $0.00005$ of the displayed centers of Table 2 in the candidate paper. These are explicit rounding boxes, with no claim that they bound physical corrections. The two-patch benchmark at $T=10$ presupposes a chart and the stated source to that radius. The last column bounds the paired contribution for any admissible $T$, in units of (1).

|Example|$M$|$g_s$ center|$T_{\max}$|$\delta\mathcal P(10)$|Upper bound|
|---|---:|---:|---|---|---:|
|1|16|0.0657|[31.23,31.29]|[17.134,17.161]|195.49|
|2|16|0.0571|[35.78,35.85]|[14.890,14.917]|224.96|
|3|18|0.0442|[36.49,36.58]|[14.584,14.618]|229.78|
|4|20|0.0404|[20.80,20.86]|[16.455,16.497]|80.73|
|5|16|0.0466|[27.83,27.89]|[12.149,12.176]|109.30|

The test evaluates $Q$ at both rational endpoints using the full coupling box, requiring strict inequalities on opposite sides of the budget. It applies monotonicity to (11) with the upper endpoint and largest allowed $\alpha$. These are caps from the available charge, not estimates of the gluing radii. In particular we have not identified $T$ with a logarithm of the quoted conifold period.

## 6. How much of the tip can the compact sums determine?

Use a Stenzel reference in the chart, and set $S(t)=\sinh(2t)-2t$ in this section only. In orbit coordinates normalize the angular measure to probability. For the radial metric the product of volume Jacobian and inverse radial metric component is
$$
 C(t)=C_0 S(t)^{2/3},\qquad C_0>0.
$$
Indeed the KS unwarped metric in the coframe $dt,g^5,g^1,g^2,g^3,g^4$ is diagonal with entries proportional by one common constant to $1/(3K^2),1/(3K^2),K\sinh^2(t/2),K\sinh^2(t/2),K\cosh^2(t/2),K\cosh^2(t/2)$, with $K=S^{1/3}/(2^{1/3}\sinh t)$. Multiplying the square root determinant by $g^{tt}$ leaves a constant times $K^2\sinh^2t$. The unknown overall length scale is retained in $C_0$.

For the transfer in §4 on an exactly radial patch, there is an explicit compact solution up to an additive constant. In each patch set
$$
 \delta H(t)=\int_t^T Q(v)/C(v)\,dv,\qquad \delta H=0
 \quad\text{outside both patches}.                                  \tag{12}
$$
For smooth tip density $Q=O(t^3)$ this is finite. Integrating the outward derivative on each orbit shows that $-C\delta H'=Q$ inside. The jump to zero outside gives the negative shell in §4. Equivalently integration against a test function gives the radial measure and the endpoint term $-Q_T\langle\varphi\rangle_T$. There is no jump in the function, so no derivative of a surface delta. This solves the distributional equation on any smooth extension of the reference patch. It is one explicit matching construction for the **neutral scalar increment**. In the exterior-zero convention it even leaves all $V_i$ except $V_k$ unchanged, since the other divisors miss both charts. In that special model (11) is the actual change in $V_k$ in this convention. A general compact Ricci-flat metric need not agree exactly with Stenzel on an open set.

For an arbitrary smooth metric in these coordinates write $dV_g=J_g(t,\omega)\,dt\,d\nu(\omega)$ for $t>0$, using a fixed orbit parametrization. For a field $H$ let $\bar H$ denote Haar mean and let $Q$ now count all its scalar source inside the orbit. The divergence theorem gives
$$
 C_0(\bar H(0)-\bar H(T))
   =\int_0^T \frac{Q(t)+E(t)}{S(t)^{2/3}}\,dt,\qquad
 E(t)=\int (J_g g^{tj}-C(t)\delta^j_t)\,\partial_j H\,d\nu .          \tag{13}
$$
The index $j$ is summed over radial and angular coordinates. In fact $-\int J_g g^{tj}\partial_jH\,d\nu=Q$. Integrate $-C\bar H'=Q+E$, first between positive radii and then take the finite tip limit. We assume a finite mean and absolute convergence for this use. A bound on $|E|$ integrates directly to an error bar. In particular arbitrary nonsymmetric bulk boundary data do not change the relation between enclosed charge and the **difference of means** when the interior metric is radial. They may change the mean itself and the pointwise field. The first equality of (8) needs no such metric assumption.

### Sharp inverse bounds in the radial model

Take nonnegative $q$ of mass $Q_T>0$ per patch supported on $[a,T]$, $0<a<T$. Define
$$
 R(t)=\int_t^T S(v)^{-2/3}\,dv,\qquad
 z=F(T)-2\pi\,\delta\mathcal P/Q_T .
$$
For a random radius $r$ with law $dq/Q_T$, (8) gives $z=\mathbb{E} F(r)$. Equation (12) and Tonelli give the normalized tip difference $\mathbb{E} R(r)$. As a function of $F$, the derivative of $R$ is $-S^{-2/3}/F'$, strictly increasing since $S$ and $F'$ strictly increase. Thus convexity gives
$$
 R(F^{-1}(z))\ \le\ \frac{C_0[\delta H(0)-\delta H(T)]}{Q_T}\
 \le\ \frac{F(T)-z}{F(T)-F(a)}R(a).                                 \tag{14}
$$
The lower bound is Jensen's inequality and the upper is the chord bound. A single shell at $F^{-1}(z)$ and the mixture on the endpoint shells with that mean attain the respective bounds. A mass at $T$ cancels the corresponding subtraction. For interior $z$, smooth thin layers approximate these bounds by adjusting their radii or weights to keep the same mean. As $a\downarrow0$, $S\sim4t^3/3$ gives $R(a)\to\infty$. Even the full vector of changes of divisor volumes in (12), at fixed exterior constant and fixed charge, cannot bound the tip from above without further constraints on concentration. This is a nonuniqueness result for the scalar inverse problem, not permission to vary quantized flux representatives freely in supergravity.

### Separation of the two integrals

For (10), divide out the overall factors in (11) and (12). The two integrals from 0 to $T$ are $I(T)$ and
$$
 D(T)=\int_0^T \frac{F(t)F'(t)}{S(t)^{2/3}}\,dt
      =\int_0^T\frac{(t\cosh t-\sinh t) S(t)^{1/3}}{2\sinh^3t}\,dt.
$$
The equality uses $F'=S/(2\sinh^2 t)$. Both integrands are positive. The certified bounds for every $T\ge10$ are
$$
 \frac{I(3)}{I(T)}\le 0.045171,\qquad
 0.832205\le\frac{D(3)}{D(T)}\le0.833638 .                            \tag{15}
$$
The two cuts use the same radial parameter. Contributions to these integrals over a radial interval depend on the entire charge enclosed at each radius. For a point redshift one would need the positive full $H$, with $e^{A}=H^{-1/4}$, in a specified four-dimensional normalization. Neither a difference in $H$ nor the angular mean of $H$ supplies this datum.

## 7. Certificate and limits of inference

The offline code uses integer determinants, rational intervals and a polynomial derivative calculation. It checks the polar and orbit arithmetic, the face polynomial supports, the exact triangle changes, genus and fixed-locus identities, both common log coefficients, the primitive kernel, the derivative of (11), the angular moment algebra, the budget brackets, and (15). Here are details for the transcendental enclosures.

* Machin's identity $\pi=16\arctan(1/5)-4\arctan(1/239)$ follows from the tangent addition formula and the first-quadrant choice. Each arctangent is bracketed by the alternating sum of 30 terms and that sum plus the next term. For $x\ge0$ sum the exponential through degree $N$ and bound the omitted tail by its first term divided by $1-x/(N+2)$, used only for $x<N+2$. Round outwards to integers in units of $10^{-55}$. The use of $\coth t=1+2/(e^{2t}-1)$ avoids subtraction of close exponentials for the large radii.
* For $D$ the mesh is $1/512$ on $[0,10]$. On each cell write the integrand as $t A B^{1/3}/(2C^3)$, where
$$
 A=(t\cosh t-\sinh t)/t^3,\quad B=S(t)/t^3,\quad C=\sinh(t)/t.
$$
  Their even power series have nonnegative coefficients and limits $1/3,4/3,1$ at zero. Bound each factor by its endpoint intervals and integrate $t/2$ exactly. Mesh exponentials are propagated by outward-rounded multiplication. The cube-root endpoints are bracketed by integer cubes. Each cell contribution is rounded outwards to units $10^{-17}$. The resulting enclosures on $[0,3]$ and $[3,10]$ are $[0.298532,0.299550]$ and $[0.059778,0.060153]$.
* For $t\ge10$, $S(t)\ge e^{2t}/4$, directly from $e^{2t}/4\ge 2t+e^{-2t}/2$ at 10 and the derivative inequality thereafter. Also $F'<1$ by monotonicity and its limit, so $F<t$. The missing tail is at most $\int_{10}^{\infty}3t e^{-4t/3}dt=3(30/4+9/16)e^{-40/3}<0.00003918$. Divide the lower inner integral by itself plus the upper outer integral and the tail, and the upper inner integral by itself plus the lower outer integral. The verifier uses unrounded rational bounds in these divisions.
* Nine deliberately corrupted inputs or formulas must fail their specific checks. They alter the O3 indexing, stack membership, height sign, O3 phase, Euler jump, character, normalization, primitive coefficient and flux quantum. A different failure or an accepted mutation fails the run. The executable does not verify external source provenance, analytic theorems or physical assumptions.

### Remaining gap

The computable object in (11) is the contribution of moving the representative UV shells to the KS profile in a fixed compact scalar problem. To obtain even its **absolute** compact sum one must still evaluate (2) for the remainder with the UV shells included and resolve the finite contact prescription. The individual divisor volumes require the class-dependent part and the universal mode. Translating them to $T_i$ also requires the flux, worldvolume, axionic and threshold contributions. Equations (9) and (13) identify two additional unbounded inputs for a nonsymmetric throat. No estimate of their actual sizes is claimed.

The global reference metric and flux representatives, the physical gluing radii and scale, the two coupled warp and five-form variables, localized source resolutions, condensate and anti-D3 backreaction, and a prescription for the self-field at the brane remain undetermined. The small values of $g_sM$ in the [candidate table](https://arxiv.org/pdf/2406.13751) give no parametric accuracy guarantee for the radial approximation. The calculation supplies compact constraints and conditional responses for testing a future solution. It does not establish a ten-dimensional vacuum, compute a corrected scalar potential, or decide uplift alignment.
