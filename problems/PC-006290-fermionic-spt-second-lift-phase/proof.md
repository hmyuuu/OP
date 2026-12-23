# PC-6290 · What the Kitaev-chain layer determines in four dimensions

**Partial result for normalized twisted bordism characters with prescribed cellular coefficients.** Assume a multiplicative four-dimensional twisted bordism character, trivial on constant backgrounds, whose two-cell coefficient is $[n_2]$. For comparisons of equal chain layers assume in addition that the relative three-cell coefficient is $`[n'_3+n_3]`$ in a common convention. Under these hypotheses I compute the value on the second filtration, its square on the third, and its second difference under changes of lift on every background, allowing both an orientation twist and a nonsplit fermionic extension. The square uses a relative defect construction over a graph (§3). The difference formulas use a reduction to lower skeleta (§4).

**All lattice applications are conditional.** It remains to construct the microscopic lift and gluing rule and to identify its traces with these coefficients. This includes the torus and antiunitary Klein-bottle products in §5. The known antiunitary characters in §6 yield calibration tests, but the absolute microscopic phase is open. The closed-move identity and local projector audit in §§7–8 are independent of the lattice-to-bordism comparison.

### Relation to earlier work

* [Kapustin, Thorngren, Turzillo and Wang, §5.2, pp. 10–13](https://arxiv.org/pdf/1406.7329v2#page=10) give the smooth $\mathrm{Pin}^+$ group in degree four, $\mathbb Z/16$, its Dirac eta character $E$, and the $\mathbb{RP}^4$ test. They describe two layers by the $\mathrm{Pin}^-$ defect dual to $w_1^2$ and identify $E^8$ with the $w_1^4$ sign. Thus §6 uses an established order-eight construction. In compatible generator conventions $W_+=E^2$, up to an odd power if generators are changed. Normalizing and specifying the nonzero two-cell layer selects the four odd powers of $W_+$.
* [Guo, Ohmori, Putrov, Wan and Wang, Theorem 14, Eqs. (7.11)–(7.12)](https://arxiv.org/pdf/1812.11959v1#page=43) give $`\Omega_4^{\mathrm{Pin}^+}(BC_2)=\mathbb Z/16\oplus\mathbb Z/8`$ and the eta and $`\beta_{\mathrm{PD}(w_1)}(a)`$ invariants. Their [Eq. (3.16)](https://arxiv.org/pdf/1812.11959v1#page=13) takes ABK on the surface dual to $a$ inside the spin three-manifold. Intersecting the two walls at once gives the bundle in §6.2. Equation (7) below uses the normalized part of their first factor and a choice of generator of their second. The two evaluations are coordinates for these known characters.
* [Brumfiel and Morgan, §§3.1–3.4](https://arxiv.org/pdf/1803.08147v1#page=15) describe the ordinary-spin dual by triples. Write their triple as $(\lambda,P,a)$ to avoid clashes, with $dP=a^2$. Their pullback factorization uses a suspended class evaluated on a $\mathrm{Pin}^-$ surface and a remaining term with a framed spin curve and cochain corrections. On $S^2$ the surface gives precisely the spin Arf sign of (1). In [§6.1](https://arxiv.org/pdf/1803.08147v1#page=31) the middle product coordinate is $P+Q+a\smile_1 b$. Squaring gives $a\smile_1 a$ and bottom coordinate zero. On a three-complex the degree-four coordinate drops out, recovering $Sq^1[a]$ in (2) for $s=w=0$. Their factorization also implies ordinary-spin polarization. Changing spin adds a linear sign from the framed curve, while the surface Gauss sum has second difference given by surface intersection (as in §6.1 below). This gives (3) with $`u=A^*[a]`$. This comparison identifies layers and observables, without identifying the two full cochain conventions.
* Beyond those specializations, the results here are the simultaneous $(s,w)$ character argument, including the $s[n]$ correction in the square, the all-background lift formulas and the explicit relative construction supporting them. They require no vector-bundle representative of $w$. The separate lattice calculation uses [Ning, Ren, Wang, Qi and Gu, §§II A and IV A, Eqs. (9)–(11), (37)–(68), Figs. 8–9](https://arxiv.org/pdf/2512.25069v1). Their Fig. 8 example already uses the reversed last pair of Eq. (37) under the relabeling in §8. The independent work is the fixed-basis enumeration and loop test, the finite path checks and the fourth-power calculation. No claim of priority for that pair order or for the above classifications is intended.

## 1. Precise scope and formulas

Write $`X=BG_b,\ s=s_1,\ w=\omega_2,\ n=n_2,\ c=n_3`$. All unmarked cohomology and pairings use $\mathbb F_2$. A background $(M,A,\eta)$ has an identification of its orientation line with the pullback of the sign line of $s$ (so $`w_1(TM)=A^*s`$), and a trivialization $\eta$ of

```math
 v_2(TM)+A^*w,\qquad v_2=w_2+w_1^2.
```

These are structures, including the choices of lifts. The shifts of $\eta$ form a torsor action by $H^1(M)$. Use $\Omega_d(X;s,w)$ for smooth bordism with these structures and $F_j$ for the image from the $j$-skeleton. One can also work with maps into any CW complex $Y$ over $X$, with both twists pulled back. Cellular approximation and finite subcomplexes suffice throughout.

Here are the inputs in intrinsic terms. Section 2 constructs the cellular functionals from the exact sequence, independently of any lattice interpretation.

* $Z:\Omega_4(X;s,w)\to U(1)$ is a homomorphism with $`Z|_{F_0}=1`$. At the two-cell stage its character on the spin-bordism coefficients is specified by $`[n]\in H^2(X;\mathbb F_2)`$, using $1\mapsto-1$ on the Arf bit.
* In statements about $Z'/Z$, the two characters have the same two-cell coefficient. We prescribe the functional of their ratio on the **realized** degree-three cellular cycles by a class $`[\delta]\in H^3(X;\mathbb F_2)`$. In lattice notation we take equal representatives $n'=n$, the same identifications on lower skeleta and $\delta=c'+c$. It is a cocycle since $dc'=dc$. There need be no three-class of $c$ alone. The pairing on realized cycles is all that is required of $[\delta]$.
* The lattice comparison would have to assign these characters to the decorations, identify changes of lift with the $H^1$ action, and implement periodic versus bounding time as supertrace versus trace with the specified seam and vacuum conventions. A bosonic layer shift, when used, is also assumed to act by its usual twisted cohomology evaluation. None of these identifications follows here from the local moves.

With these conventions put $`u=A^*[n]`$. The results are as follows.

1. On $F_2$, take a representative over a two-complex. For one interior point in each two-cell $\sigma$ let $S_\sigma$ be its spin inverse image. Then

```math
   Z=(-1)^{\sum_\sigma n(\sigma)\mathrm{Arf}(S_\sigma)}. \tag{1}
```

2. On $F_3$, use a representative over a three-complex. Let $C_\tau$ be the spin one-manifold over an interior point of a three-cell $\tau$ and $p_\tau$ the parity of its number of nonbounding circles, and $`p=\sum_\tau p_\tau\,\tau`$. Then

```math
   Z^2=(-1)^{\langle Sq^1[n]+s[n],p\rangle},\qquad
   \frac{Z'}Z=(-1)^{\langle[c'+c],p\rangle}
   \quad(n'=n). \tag{2}
```

   The classes in this formula are pulled to the complex used. A necessary and sufficient test for membership in $F_3$ is $`A_*[M]_{\rm or}=0`$ in $H_4(X;\mathbb Z^s)$.
3. For all $x,y\in H^1(M)$, write $Z_x=Z(M,A,\eta+x)$, $Z_0=Z(M,A,\eta)$. Then

```math
   \boxed{\displaystyle
   \frac{Z_{x+y}Z_0}{Z_xZ_y}=(-1)^{\langle uxy,[M]_2\rangle}.} \tag{3}
```

   In particular

```math
   (Z_x/Z_0)^2=(-1)^{\int_M ux^2}
      =(-1)^{\int_M x(Sq^1u+w_1(TM)u)},\qquad
   \frac{Z'_x/Z_x}{Z'_0/Z_0}=(-1)^{\int_M x\,A^*[c'+c]} . \tag{4}
```

   Here the last expression again requires identical $n$. Equations (3)–(4) give all lift dependence up to a linear sign. For example, choose a basis $e_i$ and write $`x=\sum x_i e_i`$. Then

```math
   Z_x= Z_0\prod_i (Z_{e_i}/Z_0)^{x_i}
        (-1)^{\sum_{i<j}x_ix_j\int_M u e_i e_j}.
```

   The ambiguity left by (3) at fixed $M,A$ is exact at the level of functions. The ratio of any two solutions, divided by its value at zero, is a homomorphism to $`\{\pm1\}`$. This does not assert that every such sign extends naturally over all manifolds.

## 2. Cellular coefficients and conditional microscopic tests

We use elementary properties of spin bordism. Over a contractible cell both twists are trivial, and normal coordinates give the spin structure on a transverse fibre. Changing the constant frame or local trivialization can reverse its orientation, which preserves its bordism class in dimensions one and two. The relevant coefficient groups in degrees $0,1,2,3$ are
$\mathbb Z,\mathbb Z/2,\mathbb Z/2,0$, respectively. In degrees one and two the detecting invariants are the nonbounding circle parity and the Arf invariant. These are the standard low-dimensional spin bordism theorems. We use the spin convention in which a periodic circle is nonbounding.

For clarity, the part of the cellular bordism argument needed here follows from excision. The relative group of successive skeleta in degree four is

```math
 \Omega_4(Y^j,Y^{j-1};s,w)
 \simeq \bigoplus_{\sigma^j}\Omega_{4-j}^{\rm Spin}.
```

Cut out a small disk at the centre of each cell. In the disk, take the transverse inverse image of the centre, with its stable normal coordinates. The inverse operation is product with the disk relative to its sphere. This is the cellular description of the twisted bordism spectral sequence. It works with the given lift even when $w$ is not presented by a vector bundle. One can use the homotopy pullback of the two characteristic-class conditions as the stable tangential structure. Choice of orientation of a cell enters the degree-zero spin coefficient with the orientation local system $\mathbb Z^s$.

A normalized character is trivial on $F_1$ since $\Omega_3^{\rm Spin}=0$. On a two-complex its remaining value therefore factors through the vector of Arf bits. This vector is a cellular cycle by the boundary map to the next lower relative group. Every mod-two two-cycle occurs on a two-complex. Indeed the connecting class on the one-skeleton has zero relative boundary vector and hence comes from degree-three spin bordism at the vertices, which is zero. Thus the coefficient is a class in $H^2$. For a character on $X$ it extends across the three-cells, since the attaching spheres times an odd spin torus bound over the cells. These statements give (1) with the two-cell coefficient of the response. For a character trivial on the two-skeleton the relative argument in degree three gives a linear functional on the realized vectors $p$, which are cycles. It kills the cellular boundaries of four-cells since the attaching spheres times the nonbounding spin circle bound over those cells. Extend the functional linearly from the resulting subspace of $H_3$ to $H_3$ and use field coefficients to represent the extension by a three-class. Only its pairing on that subspace is intrinsic. This proves the ratio assertion of (2) once the coefficients are identified.

The cellular descriptions are natural. For a cellular map the relative map in each of the two rows above is the matrix of cell degrees reduced modulo two, by excision and suspension. Thus the pairing pulls back to any two- or three-dimensional model over $X$ after cellular approximation. In particular the three-cell test only concerns a character already trivial on $F_2$.

**What the local tests measure.** With a trivialization on the lower skeleton, consider one marked normal disk and a periodic spatial circle along the chain. For $m$ sites order the Majoranas as $`A_1,B_1,\ldots,A_m,B_m`$. The vacuum pairs are $`(A_j,B_j)`$ and the topological pairs are $`(B_j,A_{j+1})`$, cyclically. Multiplying their $`-i\gamma_a\gamma_b`$ operators changes the sign by a cyclic shift of $2m$ Majoranas, hence by $-1$. Reversing the closing bond gives $+1$ for the antiperiodic spatial circle. An extra occupied complex mode likewise reverses parity, consistent with the occupation rule in the source's Eq. (41).

On a single ground-state line the supertrace of the identity divided by its trace is exactly that line's parity. **If** the relative disk amplitudes implement these traces and the periodic spatial lift implements that closing bond, the odd-versus-bounding torus test gives the Arf coefficient $n$. For identical dimers and seam trivializations on a three-disk the same argument would give the relative bit $c'+c$ from the occupied modes. These are implications of a comparison, with no choice of phase for a dimer vector. The algebra by itself cannot specify which global lift a set of arrows realizes or exclude extra factors from gluing.

The last filtration assertion in (2) follows by the same relative argument. In $\Omega_4(X,X^3;s,w)$ only the degree-zero spin row contributes, with the cellular boundaries from five-cells. This gives $H_4(X,X^3;\mathbb Z^s)$. The map from absolute bordism is the image of the twisted fundamental class. Since $H_4(X^3;\mathbb Z^s)=0$, exactness proves the assertion. Geometrically one may use the five-cell relations to cancel the signed point counts and then join opposite points by relative spin intervals. This gives a bordant representative over the three-skeleton.

## 3. The square on a three-complex

Fix the target choices in this section once for each model. We will construct an auxiliary character $W$ on that model and show $W^2=Z^2$. This avoids assuming any preferred resolution for a given microscopic state.

### 3.1 A disk bundle at faces of arbitrary valence

Work on a finite simplicial complex $Y$ of dimension at most three over $X$. This suffices for a given cycle. A finite CW complex can be replaced through dimension three by a simplicial model of the same dimension bound, inductively approximating each attaching map from a triangulated sphere simplicially and using the mapping cylinder capped by a cone. The cylinder of an attaching map for a $j$-cell has dimension at most $j$. Transport maps and lifts along the homotopy equivalence. For the square the degree-three pairing is preserved by the cellular naturality in §2, including under subdivision. All background classes below are pulled back to $Y$.

Represent $[n]$ by a simplicial cocycle. Choose an interior point $b_\sigma$ and a small closed parametrized disk $d_\sigma:D^2\to \mathring\sigma$ centered there in each marked triangle. The same disk, including its two ordered coordinates, is used in **every** tetrahedron incident to that face. In a tetrahedron $\tau$ with opposite vertex $v$ use the collar

```math
 (z,r)\longmapsto (1-r)d_\sigma(z)+r v,\qquad 0\le r\le\epsilon .
```

Take the disks round in affine face coordinates. Finiteness permits disjoint collars inside each tetrahedron for sufficiently small $\epsilon$. Their union at the face is the disk times one half-interval for each incidence, with the origins identified. A face with no incidence has just its disk.

Since $dn=0$, the number of ends in each tetrahedron is even. Pair them and embed disjoint smooth arcs in its interior except for their endpoints, continuing the prescribed collar cores. Such arcs exist by general position for curves in a three-ball relative to short end segments. The cores and points form an embedded graph $j:D\hookrightarrow Y$, allowing isolated vertices. Give each arc a transverse disk tube agreeing in its end collars with the displayed disks **as sets**. More explicitly, orient the arc and choose a transverse frame along it. At one end use the face coordinates. At the other use the prescribed coordinates composed, if needed, with a fixed reflection so that the two end frames lie in the same component in an interval trivialization. They then extend, keeping the collar frames fixed, since each component of $\mathrm{GL}_2(\mathbb R)$ is path connected. One may take affine disks along the resulting transverse vectors in the tetrahedron, retaining the factor $1-r$ on collars. Shrink all radii together to make the tubes embedded and disjoint away from the prescribed identifications.

Glue the trivial planes on the intervals to the vertex planes by exactly these endpoint coordinate changes. This defines a real plane bundle $V\to D$ with $t=w_1(V)$, allowing nontrivial determinant holonomy. With disk coordinates as above the closed disk bundle embeds, and its open disk bundle $N$ is open in $Y$. At a branch this follows from inclusion of **all** incident collars with the same face disk. Denote the mod-two Thom class by $U_V$. Collapse outside $N$ to get $Y\to\mathrm{Th}(V)$ and use the Thom isomorphism followed by pullback to define $j_!$. The image $j_!1$ has one intersection with each marked triangle and zero with every other triangle, relative to the one-skeleton. Thus $j_!1=[n]$.

### 3.2 Relative inverse image on a smooth source

Here is the needed transversality statement. For a continuous map $A:P\to Y$ from a compact smooth manifold, the inverse image of the core can be made a smooth codimension-two submanifold $S$ with a continuous map $f:S\to D$ and a specified normal isomorphism $`\nu_S\simeq f^*V`$. The construction extends over a bordism relative to given choices in product boundary collars. Only a section on the **source** needs smoothing.

On $H=A^{-1}N$ write $A=(g,v)$ with $g:H\to D$ continuous and $v$ a continuous section of $`g^*V`$ of norm less than one. Use the bundle metric of the tubes. For any $`b<1`$, the part $`\|v\|\le b`$ is compact in $H$ since the closed radius- $b$ disk bundle is compact in $N$. Fix $`0<a<b<1`$. Approximate $v$ near $`\|v\|\le a`$ by a transverse smooth section in a smooth model of $`g^*V`$, transfer back, and join to $v$ by a cutoff before radius $b$. Take the error less than $\min(a/3,(1-b)/3)$. Thus there are no zeros in the transition region, and straight interpolation gives a homotopy in $N$, fixed off the tube. The new zero set is compact and smooth. Set $f=g|_S$. The derivative at zero in the smooth model, followed by the model isomorphism, identifies the normal plane with $`f^*V`$. Neither a derivative of $g$ nor a choice of a single incident tetrahedron along a face enters this definition.

For detail on the relative choices, embed $V$ isometrically in a fixed finite trivial bundle over $D$ using local frames and a partition of unity. On $H$ let $R$ be the continuous orthogonal projection onto the pulled-back planes. Approximate $R$ in operator norm by smooth symmetric matrices within $1/10$, then take their spectral projections $Q$ for eigenvalues above $1/2$. The gap makes $Q$ smooth, of rank two, with $`R:\mathrm{im}\,Q\to\mathrm{im}\,R`$ invertible. Indeed a unit vector in the upper eigenspace has quadratic form at least $9/10$ for the approximation and hence at least $8/10$ for $R$. Use this restriction as model isomorphism. Approximate the transported section in $`\mathrm{im}\,Q`$ by ordinary smooth approximation and section transversality. All approximations are needed only on a neighborhood of the compact inner part, with room for a cutoff.

For a bordism take the map, tangential structure and prescribed boundary construction constant in the collar direction. The same matrix approximation extends the chosen end approximations by keeping them on shorter collars and blending with an interior approximation before taking spectral projections. The error bound is convex. Likewise extend the end approximating sections on the collars, approximate in the interior and perturb transversely relative to shorter collars, where transversality already holds. Use a common cutoff and radii, fixed throughout the construction. This gives a smooth submanifold with boundary the prescribed zero sets and with product normal identifications there. One can equivalently start from the already modified end maps, appending the straight homotopies on outside collars. For comparisons keep the original end maps with their approximation data and apply the relative construction to the cylinder. This proves independence up to bordism for fixed target choices. The graph can branch even along the image of a whole sheet of $S$.

There are two useful relative refinements. Over the two-skeleton only the vertex disks occur, so we can use the ordinary transverse fibres with their face frames. Also, for finitely many chosen points in open arcs, make $A$ smooth near the inverse images of those points in ordinary three-dimensional tube charts and transverse to both the core and the points there. This uses local smooth approximation with cutoff and simultaneous transversality in smaller charts. Choose the embedding of $V$ at the outset to be constant in local frames on short disjoint subintervals around these points, by taking only the corresponding frame chart active there. Keep $Q=R$ and leave the already smooth transverse section unchanged over smaller intervals and $`\|v\|\le\rho`$ for some $`\rho>0`$ inside those charts. Take the section error less than $\rho/2$ so no further zero can map to a chosen point. This realizes the normal isomorphism there by the two tube coordinates. These choices can be compared with any others by the same relative cylinder argument, using the fixed embedding.

### 3.3 The induced lift and the square

Transport the background along the interpolation to the modified map. Its restriction on $S$ is $jf$. Use the splitting $`TP|_S\simeq TS\oplus f^*V`$ just constructed. It gives $`w_1(TS)=f^*(j^*s+t)`$ by the orientation identification. In the following formulas $s,w$ on $D$ mean their restrictions. The Whitney sum law yields

```math
 v_2(TP)|_S=v_2(TS)+ f^*(st+w_2(V)).
 \tag{5}
```

Indeed the extra terms besides $w_2(V)$ are $`w_1(TS)f^*t+f^*t^2=f^*(st)`$. To specify the trivialization, fix a homotopy implementing the Whitney identity for the universal stable characteristic maps into $K(\mathbb F_2,2)$, with the determinant identification used for $w_1$. Such a homotopy exists because the classes agree on the classifying space of the split bundles with this identification. Fix it stably with the same ordering of the summands. Also fix a nullhomotopy $h$ of $w+st+w_2(V)$ on $D$, possible since $H^2(D)=0$. The transported $\eta$ trivializes the left side of (5) plus $`f^*w`$. Following the Whitney homotopy and subtracting $`f^*h`$ gives a nullhomotopy of $v_2(TS)$, hence a $\mathrm{Pin}^-$ lift. This prescription is affine in $\eta$ with shift $x|_S$. Splittings of the normal exact sequence form a contractible space. The same stable homotopies on a five-dimensional bordism give the lift on the three-dimensional zero set, restricting on collars with the boundary normal split off first. Thus all cylinders and bordisms above compare the actual lifts.

For a four-dimensional source put

```math
 W=\exp(2\pi i\,\mathrm{ABK}(S)/8).
```

Use the Brown invariant of the $\mathbb Z/4$-valued quadratic enhancement $q$ of a $\mathrm{Pin}^-$ surface, with phase the normalized Gauss sum of $i^{q(a)}$. We use its bordism invariance, and the convention that on an oriented spin surface $q=2q_{\rm spin}$. See E. H. Brown Jr., *Generalizations of the Kervaire invariant*, R. Kirby and L. Taylor, *Pin structures on low-dimensional manifolds*, and [Guo et al., §3](https://arxiv.org/pdf/1812.11959v1#page=12). In particular $W$ is a character. Over a marked vertex the normal plane and target nullhomotopy are constant, so the induced lift is the spin fibre lift viewed as pin. Indeed, after fixing the frame and orientation there, the stable Whitney restriction is the usual spin restriction up to homotopy ($H^1(BSO)=0$). The phase is $(-1)^{\mathrm{Arf}}$. This proves agreement with (1). Hence $Z/W$ is trivial on the two-skeleton of $Y$ and has square one by the relative group in §2. This argument also removes any dependence of the square on the fixed auxiliary choices.

To compute $W^2$, put $`k=\mathrm{PD}_S(w_1(TS))`$. Then

```math
 \mathrm{ABK}(S)\equiv q(k)\pmod 4 .
```

For an orientable component both sides vanish modulo four. On a connected sum of projective planes use an orthogonal basis of one-sided cores. Each has $q$ equal to $1$ or $-1$ modulo four, contributing $e^{\pm i\pi/4}$ to the Gauss phase, and $k$ is their sum. This proves the congruence.

Represent $s+t$ by an edge cochain on $D$, placing a point in each selected open edge. Its pullback is dual on $S$ to the disjoint two-sided circles over those points, by the second relative refinement of §3.2. On a two-sided circle $q$ is twice the spin bit from the transverse line, as seen on its annulus. For a point in an arc in $\tau$, fixing that line and then the two transverse tube vectors gives a constant three-frame in $\tau$ along the fibre. The target homotopy data are constant there as well. Successive restriction of the lift therefore gives precisely the spin bit used in $p_\tau$ (a constant frame change cannot alter it). A path of interior points in $\tau$ gives spin bordant fibres by relative transversality. Disjoint circles have zero mutual intersection, so their $q$ values add. Each selected point contributes $2p_\tau$ modulo four.

By the relative Thom isomorphism an edge point times its disk contributes one local degree mod two in its tetrahedron. Thus

```math
 W^2=i^{q(k)}=(-1)^{\langle j_!(s+t),p\rangle}.
```

Naturality under the collapse and $`Sq^1 U_V=t U_V`$ give $j_!t=Sq^1[n]$. The projection formula gives $`j_!j^*s=s[n]`$, since $N$ retracts to $D$. This proves (2) for arbitrary incidence numbers. In particular, no assertion of ordinary smooth transversality to a branched target is required.

### 3.4 A local check of the two terms

Order the vertices of a tetrahedron and orient its face frames by increasing vertices. Write $n_i$ for the value on the face opposite $i$. Along an arc from $i$ to $j$ the tangent points inward at the first end and outward at the last. The signs of tangent followed by face frame, relative to the ordered tetrahedron, are $(-1)^{i+1}$ and $(-1)^j$. Thus the determinant transport bit is $1+i+j$ modulo two. Summed over the arcs this is $`n_1n_3+n_0n_2=(n\smile_1 n)(0123)`$. Indeed for two ends it detects equal parity of the indices, and for zero or four ends both expressions vanish. Choose the trivializations for $s$ at the face centers by transport from each face's first vertex. Only face 0 uses vertex 1, so the sum of the $s$ transports is $s(01)n_0$. The same face choices work for every incident tetrahedron. These two computations give the edge-point count above directly. The verifier checks all eight local two-cocycles, all pairings and all eight local one-cocycles, for 80 tests in total.

If $`m A_*[M]_{\rm or}=0`$, the computation on a three-skeletal representative of $m$ copies gives **$Z^{2m}$**. For example it gives the fourth power whenever the image of the fundamental class has order two.

## 4. Two changes of lift on an arbitrary four-manifold

Here is the geometric reason a two-dimensional coefficient controls a response on the whole four-manifold. Use $B=\mathbb{RP}^{\infty}$ with its single vertex $`*`$, and let the additional maps to $B$ classify the lift changes. All twists on a product with $B$ are pulled back from $X$.

**Reduction lemma.** Suppose a dimension-four bordism character on $X\times B^r$ vanishes multiplicatively (has value 1) when any one $B$ coordinate is constant. For $r=1,2$ it is determined by restriction to $X^{4-r}\times B^r$.

Indeed let $E$ be the union of coordinate faces where one coordinate equals $`*`$, and set $T=X\times E$, $U=X^{4-r}\times B^r$. The character is trivial on the image from $T$. For $r=2$, the Mayer–Vietoris map from the direct sum of the two axis groups onto the union is surjective since inclusion of their intersection into either axis is split by projection, also one degree lower. The same splitting argument makes
$`\Omega_4(U)\to\Omega_4(U,U\cap T)`$ surjective. In detail, the map from the union of axes into the product is split on bordism by adding the two projections to the axes and subtracting the common projection to their intersection. For $r=1$ use the single projection. Every cell outside $T\cup U$ has dimension at least $(5-r)+r=5$. Connectivity and the exact sequence of the triple thus give a surjection from $\Omega_4(U,U\cap T)$ onto $\Omega_4(X\times B^r,T)$. These surjections prove the lemma. All maps used respect the twists.

Apply the lemma with $r=2$ to the quotient of the two sides of (3). Both sides are bordism characters of the enlarged background. A shift is defined on a bordism by adding the extending degree-one class to the lift. On the two-skeleton, (1) reduces the assertion to

```math
 {\rm Arf}(\rho+a+b)+{\rm Arf}(\rho+a)+{\rm Arf}(\rho+b)+{\rm Arf}(\rho)
 =\int_S ab
```

on every marked spin surface. This is the polarization of the spin quadratic form, or follows by summing the products of the two spin bits on each symplectic basis pair. The marked fibres represent the mod-two dual of $u$, proving (3). Taking $y=x$ and applying $\int Sq^1(ux)=\int w_1(TM)ux$ gives the first part of (4).

For the second part set $R=Z'/Z$ and apply the $r=1$ lemma to $`(R_x/R_0)(-1)^{\int_M x A^*[\delta]}`$, which is one when $x=0$. Over the three-skeleton, changing the lift by $x$ changes $p_\tau$ by $`\int_{C_\tau} x`$. Pairing with $c'+c$ gives the desired four-dimensional integral by transverse intersection. This proves (4).

**Checks against equivalences.** Equations (1)–(4) use cohomology classes on cycles, hence exact changes of the displayed coefficients do not affect those pairings. For the shift $n\mapsto n+w$ coming from an odd constant chiral layer in the source's $\Gamma_2$, one must have $s=0$ since $H^0(X;\mathbb Z^s)$ otherwise vanishes. In that case its extra exponent in (3) is

```math
 \int A^*w\,xy=\int Sq^2(xy)=\int x^2y^2=\int Sq^1(xy^2)=0.
```

The first equality uses the lift and the Wu formula. This only checks the polarization under this shift. Equation (1) uses the specified coefficient itself, with no quotient by chiral layers. Likewise a change $c'+c\mapsto c'+c+w a+s a^2$ by the displayed degree-one part of $\Gamma_3$ makes no change in (4), since, writing $a$ also for its pullback,

```math
 \int x(A^*w\,a+w_1a^2)=\int x^2a^2+w_1xa^2=0.
```

A pure bosonic ratio evaluates by the twisted fundamental class. Twisted coboundaries give 1, as do signs of the form $(-1)^{Sq^2 b+w b}$ for a two-class $b$, again by Wu. These are checks of the stated observables. They do not establish invariance of the absolute phase under every simultaneous change of higher cochains.

## 5. The split obstruction and two conditional product tests

For $`G_b=C_2`$, write $`H^*(BC_2)=\mathbb F_2[t]`$. The source gives

```math
 dc=(w+n)n+s(n\smile_1 n),\qquad [n\smile_1 n]=Sq^1[n].
```

The only nonzero candidate is $[n]=t^2$, and $Sq^1 t^2=0$. Both split choices $s=0,t$ give obstruction $t^4\ne0$ for $w=0$. This is a group-cohomology obstruction even when the particular spacetime pullback happens to vanish. For the unitary nonsplit $C_4^f$ the obstruction vanishes for $n=w=t^2$, but this coefficient is in $\Gamma_2$. The antiunitary nonsplit group has different behaviour, treated in §6.

For two surface groups a single closed test suffices. Let $B_0$ be a torus or a Klein bottle, $`G_b=\pi_1B_0`$, $`s=w_1(TB_0)`$ and $w=0$. Each surface is aspherical, hence a model of $BG_b$. Use the mod-two top class as $[n]$. Both obstruction groups in degrees four and five vanish, as do the groups of choices in degrees three and four. This uses the lattice hypothesis that $O_5$ is a cocycle. The coefficient is outside $\Gamma_2$.

**Continuum statement.** For a normalized character with this coefficient, (1) gives on every background

```math
 Z(M,A,\eta)=(-1)^{{\rm Arf}(A^{-1}(b))},\qquad b\text{ a regular value in } B_0 .
```

Indeed one can use the top cell of a one-face presentation. A frame at $b$ and the local background trivialization give the spin fibre. Transport on a path and relative transversality give independence, even if the frame reverses. The formula also constructs such a character directly by taking fibres in bordisms. For the torus the fibre is the intersection of two integral, cooriented symmetry walls.

Use projection $`T^2\times B_0\to B_0`$ and the product lift from a spin torus and a $\mathrm{Pin}^-$ structure on $B_0$ (every closed surface has $v_2=0$). Keep the spatial circle periodic. With bounding time the product extends across $D^2\times S^1\times B_0$, giving 1. With periodic time the fibre is the odd spin torus, giving $-1$. Conversely a normalized character on this base is determined by its value on the odd product, since that product realizes the generator of $`H_2(B_0;\mathbb F_2)`$ in the Arf row and $F_2$ is the whole group. The value $-1$ selects the nonzero coefficient.

**What remains conditional for the lattice.** In the ordered product subdivision, the three tetrahedra over a triangle have projected vertex lists $0012,0112,0122$. Deleting either occurrence of the repeated vertex gives a copy of the base face. The two interior copies are shared successively, all side faces project to edges, and the result over a marked triangle is a single path from bottom to top. A normalized $c$ on the projected flat background vanishes there because the repeated step has identity label. The marked triangles have odd total count since $`\langle[n],[B_0]_2\rangle=1`$.

To infer the same closed ratio from this count would require the following comparison on the product.

1. The microscopic seams and choice of fermionic lift must glue the paths to periodic rings with the closing signs of §2, relative to the same vacuum, for the specified product lift.
2. Time closure must implement trace and supertrace on the same ground-state line, with no additional lift-dependent gluing factor. The resulting closed values must be those of a normalized twisted bordism character.

Under these assumptions the parity ratio is $(-1)^{\sum n}=-1$, which fixes the character by the preceding continuum argument even without a relative disk calibration. For the Klein bottle the orientation-reversing transitions are antiunitary. Reality of a local parity sign gives no control of the lift or the sewn trace across those transitions. Neither comparison is established here, including in that antiunitary case.

## 6. A finite antiunitary example with a sharp residual ambiguity

Let $`G_f=\mathbb Z_4^{Tf}`$, with $`T^2=(-1)^F,\ G_b=C_2,\ s=t,\ w=t^2,\ n=t^2`$. Here the lift is ${\rm Pin}^+$, since $`v_2+w=w_2`$. Take the usual bar representatives. The primary obstruction is zero already on cochains. In the normalized bar complex $c=0,t^3$ are possible, and $H^5(BC_2;U(1)^t)=0$ since multiplication by two on $\mathbb R/\mathbb Z$ is onto in the odd-cohomology quotient for the sign action. The explicit convention checked in §8 even has $O_5=1$ for these choices.

Let $L$ be the sign line of $t$, $V=2L$, and take the smooth zero locus of a transverse section of $`A^*V`$. This is the double time-reversal defect. Since $`w_1(V)=0,\ w_2(V)=t^2=w`$, (5) gives a ${\rm Pin}^-$ lift on the zero locus after fixing the universal identification of $w$ with $w_2(V)$. The two possible universal homotopy choices differ by $t$. Define

```math
 W_+(M,\eta)=\exp(2\pi i\,{\rm ABK}(S)/8).
```

Homotopy of sections and extension over a bordism show independence for fixed convention. On the two-skeleton it has the coefficient $t^2$ by taking a section with isolated simple zeros there. It is one on constant backgrounds.

On $\mathbb{RP}^4$ the bundle identity $TM+1=5L$ gives $`w_1=t,\ w_2=0`$. Two coordinate sections have common zero $\mathbb{RP}^2$. Its two enhancements on the one-sided generator take values $1,3$, with Gauss phases $\exp(\pm2\pi i/8)$. The two lifts upstairs differ by $t$, which remains nonzero on this surface, so both values occur.

This recovers the double-wall construction of [Kapustin et al., §5.2](https://arxiv.org/pdf/1406.7329v2#page=12). For an independent check of the normalization, one can avoid the full $\mathrm{Pin}^+$ table. In the quotient by $F_0$ the possible graded pieces in dimension four are subquotients of

```math
 H_1(BC_2;\Omega_3^{\rm Spin})=0,\quad H_2(BC_2;\mathbb F_2)=\mathbb Z/2,\quad
 H_3(BC_2;\mathbb F_2)=\mathbb Z/2,\quad H_4(BC_2;\mathbb Z^t)=\mathbb Z/2 .
```

The last follows from the alternating norm and difference resolution. The upper bound eight is attained by $W_+$ on $\mathbb{RP}^4$. Thus the quotient is cyclic of order eight, and every normalized character with the required nonzero two-cell coefficient is exactly one of

```math
 W_+,\quad W_+^3,\quad W_+^5,\quad W_+^7.
```

All four occur as continuum characters and are distinguished by this one manifold. In particular for every such response

```math
 Z^4=(-1)^{\int_M t^4}.
```

On the generator this follows from the Gauss sum, and both sides are normalized characters. Also (3) at $x=y=t$ gives $`(Z_t/Z_0)^2=-1`$ on that generator.

Under the relative coefficient hypothesis, changing $c$ by $t^3$ shifts the exponent by $2\bmod 4$. In fact (4) on $\mathbb{RP}^4$ requires $\zeta^{-2\Delta j}=-1$ for $\zeta=e^{2\pi i/8}$, since changing the lift inverts $W_+$. Under the bosonic layer hypothesis multiplying $\nu_4$ by $(-1)^{t^4}$ adds 4. This gives the four relative possibilities but leaves open which eighth root corresponds to the microscopic choice $c=0,\nu_4=1$. An absolute crosscap calculation or equivalent calibration would be needed.

### 6.1 A rank-two defect construction

There is a useful sufficient geometric condition over any $X$. Suppose a real plane bundle $V$ over $X$ has

```math
 t_V=w_1(V),\qquad w_2(V)=[n],\qquad w+s t_V+[n]=0 .
```

Choose a nullhomotopy $h$ for the last identity, and use the zero surface $S$ of a generic section of $`A^*V`$. The same Whitney sum argument gives a character

```math
 W_{V,h}=\exp(2\pi i\,{\rm ABK}(S)/8)
```

with leading layer $[n]$. The mod-two zero count on a two-cell relative to a nonvanishing section on the one-skeleton gives the Euler obstruction $w_2(V)$. Also $Sq^1[n]=t_V[n]$ by the rank-two Wu formula, so the primary lattice obstruction vanishes in cohomology. For the induced quadratic enhancement $q$, set $`z=\mathrm{PD}_S(x|_S)`$. Then

```math
 \frac{W_{V,h}(\eta+x)}{W_{V,h}(\eta)}=i^{-q(z)},\qquad
 W_{V,h}^4=(-1)^{\int_M A^*([n](s+t_V)^2)} .
```

Indeed changing a pin lift adds $2(z\cdot -)$ to $q$. Translate the Gauss sum by $z$ for the first formula. For the second use that the parity of the Brown invariant is $`\int_S w_1(TS)^2`$, immediate from the orthogonal basis calculation. Changing $h$ by a class on $X$ uses the same first formula with that class pulled back. This proves a continuum construction with the indicated leading layer. It does not associate a specific solution of the $O_5$ equation to an arbitrary $h$.

### 6.2 Two calibration values with one additional unitary involution

Consider $`G_b=C_2^T\times C_2`$ with background classes $s,a$, extension $w=s^2$. These data describe a ${\rm Pin}^+$ manifold with an independent class $a$. Put $`V=L_s\oplus L_a`$, so $t_V=s+a$, $w_2(V)=sa$ and $w+s t_V+sa=0$. Write $D=W_{V,h}$. It has

```math
 D(M,0)=1,\qquad D(M,a)^4=(-1)^{\int_M s a^3}.
```

Fix the choice of $h$ so that $D(M,s)=W_+(M)$. This can be done by changing $h$ by $s$ if needed, since the diagonal pullback on degree-one classes is onto.

**Claim.** Every normalized response in this symmetry has a unique expression

```math
 Z(M,\eta,a)=W_+(M,\eta)^j\,D(M,\eta,a)^k,\qquad j,k\in\mathbb Z/8 .
 \tag{7}
```

To compare generators directly with [Guo et al., (7.11)–(7.12)](https://arxiv.org/pdf/1812.11959v1#page=43), set $g=a$ there. Take a section of $L_s$ first. Its zero manifold $Y$ is oriented with induced spin structure as in the cutting argument below. A transverse section of $L_a$ on $Y$ cuts out the surface for $\beta_Y(a)$. It can be extended to the ambient manifold, and the two sections together give the zero locus for $D$. The iterated spin then pin restriction and the simultaneous restriction use the same stable splitting with ordered normal lines. The iterated convention is realized by choosing the Whitney cancellation accordingly. Even allowing different conventions, the exponentiated $\beta_Y(a)$ and $D$ are both trivial at $a=0$ and primitive on the reduced summand, so differ at most by an odd power. Normalization in §6 cuts the order-sixteen eta factor to its even powers and leaves the reduced factor intact.

Fix the lift on $\mathbb{RP}^4$ with $W_+=\zeta=e^{2\pi i/8}$. The evaluations of $(W_+,D)$ are $(\zeta,1)$ at $a=0$ and $(\zeta,\zeta)$ at $a=s$. Hence a character with values $\zeta^u,\zeta^v$ has $j=u,\ k=v-u$. This supplies coordinates for all backgrounds, even when the added class has no integral lift. Using microscopic values in these coordinates requires the comparison of §1.

Here are details of the upper bound, including the low-dimensional ingredients. Forgetting $a$ splits off the subgroup at $a=0$. The reduced summand of $`\Omega_4^{{\rm Pin}^+}(BC_2)`$ has order at most eight. To see this, use the cellular filtration in the **unitary** factor with constant ${\rm Pin}^+$ bordism coefficients. The needed bounds on their orders in degrees $0,1,2,3$ are $2,1,2,2$, respectively. Consequently only columns $1,2,4$ can contribute positively and each has order at most two.

For a derivation of these bounds, unoriented point bordism has at most two classes. The nonbounding spin circle bounds a ${\rm Pin}^+$ Möbius strip. In its strip model the lift of the transverse reflection squares to $+1$, so transport along the double circuit of the core gives the periodic boundary spin structure. The bounding spin circle already bounds a disk. The spin generator in dimension two also dies by taking the product of this strip with the periodic spin circle.

In dimensions $d=2,3$ cut a ${\rm Pin}^+$ manifold along the transverse zero $Y$ of a section of its orientation line. The derivative identifies the normal with the orientation line, so $Y$ is oriented and has a spin structure together with its normal line $L$. In the adapted frame group the lift is given by ${\rm Spin}(d-1)$ and the commuting lift of a normal reflection of square $+1$. Fix one such splitting. The resulting class in $`\Omega_{d-1}^{\rm Spin}(BC_2)`$ lies in the kernel of transfer to $\Omega_{d-1}^{\rm Spin}$. The sphere double cover $S(L)$ with its pulled-back spin structure bounds the complement of an open tube, oriented using the nonzero section. The outward-normal convention may reverse the total boundary orientation, which leaves this vanishing unchanged.

If $(Y,L)$ bounds a spin manifold with an extending line, attach its line disk bundle along the tube in a bordism. The spin structure together with the line reflection lift supplies the required ${\rm Pin}^+$ structure. The other end is the complement capped with the sphere bundle of the extending line, which is orientable by the tautological unit vector and the base orientation. Hence the kernel of the cutting map comes from spin bordism. This image is zero by the strip product in dimension two and $\Omega_3^{\rm Spin}=0$ in dimension three. Finally $`\Omega_1^{\rm Spin}(BC_2)`$ and $`\Omega_2^{\rm Spin}(BC_2)`$ each have order at most four by the spin cellular rows ($`H_2(BC_2;\mathbb Z)=0`$). Each transfer hits the nonzero class. Use a connected double cover of a periodic circle, or its product with another periodic circle. Their pulled-back spin structures are periodic. Thus each transfer kernel has order at most two, proving the bounds.

The reduced character $D$ attains order eight already on the difference of the two projective-space tests. It therefore generates the reduced character group. The remaining normalized factor is generated by $W_+$ by §6, proving (7). In layer language the two-cell coefficient is $(j\bmod2)s^2+(k\bmod2)sa$. Independently, the degree-four obstruction for $\alpha s^2+\beta sa+\gamma a^2$ is $\gamma(a^4+s^2a^2)$, so these are precisely the possibilities at the primary obstruction stage. Formula (7) separates the finite calibration problem from evaluation on arbitrary backgrounds. It still requires the two values to be identified for a specified microscopic representative.

## 7. A fourth-power cocycle directly from the microscopic moves

This is an additional calculation for general coherence data. It gives a check on the normalization of a candidate global formula. On a four-simplex forget arrow directions and superimpose the two perfect matchings of the standard $F$ move, with vacuum pairs on disappearing and newly introduced triangles as in Eqs. (49)–(51). Include common pairs as doubled edges. If the alternating cycles have lengths $2L_i$, set

```math
 b=\sum_i(L_i-1),\qquad r=b\bmod 2.
```

This is an explicit, generally **unnormalized**, four-cochain on bar simplices. Only the ten values of $n$ and the chosen resolution of four occupied faces are needed. Signs from $s,w$ and insertions do not change lengths. For the microscopic superhexagon with nonzero normalized maps one has

```math
 O_5^4=(-1)^{dr},\qquad
 B_4=\nu_4^4\,(-1)^r\in Z^4(X;U(1)^s).
 \tag{6}
```

Here is a proof that avoids computing the full Majorana average. A closed product returning to a fixed dimer line is evaluated with its rank-one projector, hence introduces no square roots from choosing a state vector. In an occupation basis the Majoranas have entries in $\mathbb Z[i]$, and the elementary projectors have entries in $\mathbb Z[i,1/2]$. One may pair unused outside modes identically to close the diagram. Each normalized move contributes the positive factor $(\sqrt2)^b$. An adjoint has the same real normalization. The symmetry signs, complex-fermion factors and their permutations stay in the dyadic Gaussian ring. Complex conjugation preserves the ring as well. Consequently the pure phase around the hexagon after removing the $\nu_4$'s lies in

```math
 (\sqrt2)^{\sum b}\,\mathbb Z[i,1/2].
```

If $z=2^{d/2}(a+ib)/2^m$ has modulus one with integral $a,b,m,d$, then $a^2+b^2=2^{2m-d}$. By repeatedly dividing out a common 2, or unique factorization in the Gaussian integers, the reduced pair lies on an axis for even $d$ and on a diagonal for odd $d$. Thus $z^4=(-1)^d$. Apply this to the six moves. All signs of simplex orientations coincide modulo two, and the twisted action fixes $-1$. This proves the first identity in (6). The second follows from $`d_s\nu_4=O_5`$.

The same proof gives the fourth power of a closed move sequence acting by a linear phase on a dimer line with the indicated closing projector and dyadic identifications. It is the product of the corresponding $B_4$ factors with their local orientations. Whether such sequences suffice on general closed four-manifolds, including topology-changing cuts, remains open.

There is a sensitive check in the finite antiunitary example. On the full mod-two bar four-cycle $`\sum_{a_i=0,1}[a_1|a_2|a_3|a_4]`$ of $C_2$ there are five odd values of $r(t^2)$, although $r(1111)=0$. The cycle is closed since each face has even multiplicity mod two, and it projects to the generator on normalization. The verifier checks $dr(t^2)=0$. Thus $`[r(t^2)]=t^4`$. For the solutions $\nu_4=1,(-1)^{t^4}$ checked below this gives precisely the intrinsic fourth power from §6. Merely discarding degenerate simplices in $r$ would miss the sign.

## 8. Finite certificate and local convention

These are independent, reproducible finite calculations. The program uses only integers, sets and dictionaries from Python's standard distribution. It has explicit failure paths, rejects optimization, starts no workers and uses no network or data files. It checks finite identities and examples. The bordism and transversality arguments are mathematical proofs and are outside the scope of the program.

### A local sign diagnostic

For a tetrahedron with vertices in increasing order number faces by the vertex omitted. Their sides in the order $0,1,2,3$ are $B,A,B,A$. A directed pair $ij$ denotes the $+1$ eigenspace of $`-i\gamma_i\gamma_j`$. The literal two-occupied-face orders read from Eq. (37) are

```math
 23,\quad31,\quad03,\quad20,\quad21,\quad10 .
```

For four occupied faces take $31,20$ as in the paragraph preceding Eq. (37). Use $A\to B$ on vacuum pairs. The right tetrahedra are $0123,0134,1234$, and the left ones $0124,0234$. In the nonstandard tetrahedron $1234$, reverse a pair once for equal sides if $s(01)=1$, and once for incidence with its face 0 if $w(012)=1$. These are the relative sign rules of Eq. (38).

There is a discrepancy under this literal common-basis implementation. Take only $023,123,234$ marked. This is a two-cocycle on the simplex. Set $s=w=0$. With $a=023A,\ b=123B,\ c=234B,\ d=123A$, the right pairs are $ab,cd$, the left pairs $ca,db$. The two concatenated lists have odd relative permutation. The right and left parities therefore differ although Eq. (43) predicts $n(012)n(234)=0$. The literal-order negative control exhibits this failure.

**The reversed order is already in the paper.** In [the third example, Fig. 8 and the adjacent list of bilinears, pp. 15–16](https://arxiv.org/pdf/2512.25069v1#page=16), the marked faces are $024,124,234,013,123,134$. On the left, tetrahedron $0124$ pairs $124B$ **before** $024A$ in the $-i\gamma\gamma$ convention. Under $0123\mapsto0124$, the last projector of [Eq. (37)](https://arxiv.org/pdf/2512.25069v1#page=13) would put $024A$ before $124B$. The example therefore uses local order $01$, whereas the last displayed projector gives $10$. This is a comparison in the fixed basis above, with the symmetry labels understood. The issue is internal consistency of these two readings.

The diagnostic enumerates all 64 choices of the two-face orders holding the four-face rule and vacuum fixed. Matching parity is the permutation sign of the flattened directed pairs, by multiplying commuting pair operators and reordering the Majoranas once. Of the reversal masks in the displayed order (first bit least significant), only masks 32 and 42 satisfy **total** parity for every untwisted pattern. Requiring the prescribed insertions to fix parity on **each** transition loop leaves mask 32 alone. This reverses just the last pair and agrees with Fig. 8. With that order all 64 patterns and all four possibilities of $s(01),w(012)$ pass. This uniqueness is within the specified 64 choices. The test neither excludes different geometric basis conventions nor proves global lattice equivalence.

The six independent **decoration** bits are $n(0ij)$ in lexicographic order of $ij$, distinct from the reversal masks. All other bits follow from $dn=0$. The Fig. 8 decoration is mask 18. The verifier separately transcribes both full matchings listed in that example, checks the order difference, and recovers the upper and lower loop bits $w(012)+s(01)$ and $s(01)$ for all four inputs. This checks the example independently of the mask search. The general test builds arrows and insertions separately, using Eqs. (53)–(58) for the latter. The normalization count is computed from actual connected components. For five-simplices all $2^{10}$ patterns are used to tabulate $dr$. Exactly 200 are odd. This count tests the cochain algorithm, without evaluating every $O_5$.

### Antiunitary superhexagon

On each word of five successive $C_2$ edge labels, form vertex labels $g_i$ by cumulative sums starting at zero. Set $`n_{ijk}=w_{ijk}=(g_i+g_j)(g_j+g_k)`$ mod two. Both insertion exponents are zero on every face, as can also be seen from the incompatible equalities of the labels in the two products in Eqs. (55)–(56). All occupied pairs are $A,B$ pairs. All dimer projectors are real in the Jordan–Wigner basis after including the symmetry signs.

Start from $0123,0134,0145,1234,1245,2345$. Apply the three reductions omitting vertices $5,3,1$, or those omitting $0,2,4$. Both end at $0125,0235,0345$. At each step the program forms the entire target matching, including unchanged pairs, and pairs the unused exterior ports in the same way throughout. Those spectator projectors commute with all moves and act as the identity on the chosen exterior line. The matrices act on at most eight complex modes in the test. For an ordered dimer $u,v$ the code applies $`1-i\gamma_u\gamma_v`$ without its denominator. The Jordan–Wigner $Y$ supplies the factor $i$ cancelling $-i$. The remaining parity strings and $Y$ sign are integer signs. With $m$ target pairs the squared norm of this unnormalized step must scale by $2^{2m-b}$. The program checks the accumulated norm after every step on both paths and the complete final vectors after cross-multiplication. All 32 relative phases are $+1$.

For $c=0$ there are no remaining factors. For $c=t^3$, $dc=0$ and $c\smile_1 c=w c=t^5$ on these words, so the pure complex sign cancels the symmetry sign. Thus $O_5=1$ for both choices under the tested convention. The two stated values of $\nu_4$ solve the equation. For the split example even the unrestricted eight-bit three-cochains are exhausted and none solve the parity equation. Further checks cover the ring calculation, Arf polarization and Brown phases.

### Reproduction

Use Python 3.10 or newer in this directory.

~~~sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1
python3 -B -IS -W error verify_all.py > verification_output.txt
python3 -B -IS -W error verify_all.py | cmp - verification_output.txt
~~~

The transcript is the verbatim standard output of the successful run. Each of the following is intended to exit nonzero.

~~~sh
python3 -B -IS -W error verify_all.py --negative-control
python3 -B -IS -W error verify_all.py --split-control
python3 -B -IS -O verify_all.py
python3 -B -IS -OO verify_all.py
~~~

## 9. What is still missing

A microscopic construction must first establish the normalized character and identify the lift, relative coefficients and time closures assumed in §§1–2 and §5. The local tests alone do not prove that comparison. Even with it, on a general background the absolute value at a reference lift and the linear sign in the response to lift changes remain to be determined. The three-complex construction illustrates a specific obstacle to simply taking the Arf or Brown invariant of a dual surface. The cancellation in (5) needs a chosen trivialization on the resolved defect, and in a four-complex that defect has two-dimensional pieces. Choices along its seams and the amplitudes filling the four-cells must be tied to the microscopic fermion ordering, $c$, and $\nu_4$. Even in the finite time-reversal example the absolute choice on the projective generator is missing. A complete answer would also prove invariance under the full lattice equivalence moves and derive the unoriented gluing rule from the microscopic construction.

STATUS: PARTIAL
