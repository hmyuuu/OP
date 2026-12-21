# PC-6290 · What the Kitaev-chain layer determines in four dimensions

**Partial result.** I give a continuum formula for the entire response on the second skeletal filtration, for its square on the third, and for its second difference in the fermionic lift on **every** background. The last formula applies without a splitting of the symmetry or orientability of spacetime. I give an absolute matching test for two surface groups, including an antiunitary group. For time reversal squaring to fermion parity I obtain the entire set of possible responses with their relative shifts, but leave an absolute microscopic calibration unresolved. For an additional unitary $C_2$, two projective-space values suffice on all backgrounds. I also give an independent cochain calculation of a fourth-power cocycle from the microscopic moves.

The source for the lattice conventions is [Ning, Ren, Wang, Qi and Gu, arXiv:2512.25069v1](https://arxiv.org/pdf/2512.25069), especially §§II A and IV A, Eqs. (9)–(11), (37)–(51), (53)–(68) and Fig. 9. Section 8 below specifies a sign issue with a literal implementation and the convention used in the finite tests.

## 1. Precise scope and formulas

Write $`X=BG_b,\ s=s_1,\ w=\omega_2,\ n=n_2,\ c=n_3`$. All unmarked cohomology and pairings use $\mathbb F_2$. A background $(M,A,\eta)$ has the orientation identification in the question, suppressed in the notation, and a trivialization $\eta$ of

```math
 v_2(TM)+A^*w,\qquad v_2=w_2+w_1^2.
```

These are structures, including the choices of lifts. The shifts of $\eta$ form a torsor action by $H^1(M)$. Use $\Omega_d(X;s,w)$ for smooth bordism with these structures and $F_j$ for the image from the $j$-skeleton. One can also work with maps into any CW complex $Y$ over $X$, with both twists pulled back. Cellular approximation and finite subcomplexes suffice throughout.

The topological input to the comparison is made explicit here.

* A **normalized response** is a multiplicative $U(1)$-valued character of this bordism group in dimension four, equal to 1 on constant backgrounds. This removes a purely gravitational term. The filtration theorems below hold for every such character.
* The layer convention is the usual local one. Over an open two-cell, relative to the trivial decoration on the one-skeleton, a cell marked by $n$ carries the single Kitaev chain. For the ratio of two decorations with the same $n$ and the same seam conventions, the two-skeleton is identified, and the parity on an open three-cell is $c'+c$. Section 2 describes these tests using a periodic time circle. They identify the cellular coefficients of any bordism response realizing the local data. The surface-group tests in §5 can instead use just a **closed** observable.
* I have not deduced the existence of an unoriented microscopic bordism functor with those local identifications from the wavefunction moves. In particular the equalities about a general microscopic response below presuppose this topological interpretation. The local dimer and cochain calculations in §§7–8 do not require it.

With these conventions put $`u=A^*[n]`$. The results are as follows.

1. On $F_2$, take a representative over a two-complex. For one interior point in each two-cell $\sigma$ let $S_\sigma$ be its spin inverse image. Then

```math
   Z=(-1)^{\sum_\sigma n(\sigma)\mathrm{Arf}(S_\sigma)}. \tag{1}
```

2. On $F_3$, use a representative over a three-complex. Let $p_\tau$ be the parity of the number of nonbounding spin circles over an interior point of a three-cell $\tau$, and $`p=\sum_\tau p_\tau\,\tau`$. Then

```math
   Z^2=(-1)^{\langle Sq^1[n]+s[n],p\rangle},\qquad
   \frac{Z'}Z=(-1)^{\langle[c'+c],p\rangle}
   \quad(n'=n). \tag{2}
```

   The classes in this formula are pulled to the complex used. A sufficient and necessary test for membership in $F_3$ is $`A_*[M]_{\rm or}=0`$ in $H_4(X;\mathbb Z^s)$.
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

## 2. Cellular coefficients and their microscopic tests

We use elementary properties of spin bordism. Over a contractible cell both twists are trivial, and normal coordinates give the spin structure on a transverse fibre. Changing the constant frame or local trivialization can reverse its orientation, which preserves its bordism class in dimensions one and two. The relevant coefficient groups in degrees $0,1,2,3$ are
$\mathbb Z,\mathbb Z/2,\mathbb Z/2,0$, respectively. In degrees one and two the detecting invariants are the nonbounding circle parity and the Arf invariant. These are the standard low-dimensional spin bordism theorems. We use the spin convention in which a periodic circle is nonbounding.

For clarity, the part of the cellular bordism argument needed here follows from excision. The relative group of successive skeleta in degree four is

```math
 \Omega_4(Y^j,Y^{j-1};s,w)
 \simeq \bigoplus_{\sigma^j}\Omega_{4-j}^{\rm Spin}.
```

Cut out a small disk at the centre of each cell. In the disk, take the transverse inverse image of the centre, with its stable normal coordinates. The inverse operation is product with the disk relative to its sphere. This is the cellular description of the twisted bordism spectral sequence. It works with the given lift even when $w$ is not presented by a vector bundle. One can use the homotopy pullback of the two characteristic-class conditions as the stable tangential structure. Choice of orientation of a cell enters the degree-zero spin coefficient with the orientation local system $\mathbb Z^s$.

A normalized character is trivial on $F_1$ since $\Omega_3^{\rm Spin}=0$. On a two-complex its remaining value therefore factors through the vector of Arf bits. This vector is a cellular cycle by the boundary map to the next lower relative group. Every mod-two two-cycle occurs on a two-complex. Indeed the connecting class on the one-skeleton has zero relative boundary vector and hence comes from degree-three spin bordism at the vertices, which is zero. Thus the coefficient is a class in $H^2$. For a character on $X$ it extends across the three-cells, since the attaching spheres times an odd spin torus bound over the cells. These statements give (1) with the two-cell coefficient of the response. For a character trivial on the two-skeleton the identical relative argument in degree three gives a linear functional on the realized vectors $p$, which are cycles. Relative coefficients on all three-cells evaluate that functional by pairing. This proves the ratio assertion of (2) once the coefficients are identified.

Here is the parity calibration of those coefficients. In a cellular description a trivialization on the lower skeleton allows a relative disk test. Changing the trivialization can change cellular representatives, so the resulting functional is used only on realized cycles. Cut a marked normal disk with one chain passing through its centre. Take the spatial direction of the chain to be a periodic circle and compare periodic with bounding Euclidean time. For $m$ sites label the Majoranas in order $`A_1,B_1,\ldots,A_m,B_m`$. The vacuum pairs are $`(A_j,B_j)`$ and the topological pairs are $`(B_j,A_{j+1})`$, cyclically. The product of the $`-i\gamma_a\gamma_b`$ operators changes by the sign of a cyclic shift of $2m$ Majoranas, namely $-1$. Reversing the closing bond gives $+1$ for the antiperiodic spatial circle. The periodic time trace is the supertrace and detects this parity. Thus the ratio on the odd spin torus versus a bounding spin torus is $-1$ for one marked face. This gives exactly the Arf coefficient $n$. In a comparison of identical chain configurations over a three-disk the same dimers cancel. An extra occupied complex mode reverses the supertrace on the periodic circle, giving $c'+c$, as also follows from the creation and annihilation rule in Eq. (41) of the source. These local tests require no choice of the phase of a dimer vector.

The last filtration assertion in (2) follows by the same relative argument. In $\Omega_4(X,X^3;s,w)$ only the degree-zero spin row contributes, with the cellular boundaries from five-cells. This gives $H_4(X,X^3;\mathbb Z^s)$. The map from absolute bordism is the image of the twisted fundamental class. Since $H_4(X^3;\mathbb Z^s)=0$, exactness proves the assertion. Geometrically one may use the five-cell relations to cancel the signed point counts and then join opposite points by relative spin intervals. This gives a bordant representative over the three-skeleton.

## 3. The square on a three-complex

This step constructs an auxiliary smooth defect theory and then eliminates its choices from the square. Use a simplicial model of dimension at most three, subdividing as needed. For a finite CW model one can first replace attaching maps by simplicial approximations. Mark each triangle on which $n=1$. In each tetrahedron join the marked face centres in pairs by disjoint arcs with collars at their ends. There are zero, two or four ends since $dn=0$. The arcs and the centres make a graph $D$. At a face with many incident tetrahedra this graph can branch. It has a normal two-disk bundle in the following elementary sense. Use the face disk times the star of the centre in the incident half-edges, and continue the disk tubes along the arcs. Write $V$ for this normal plane bundle and $t=w_1(V)$. The mod-two Thom class of this neighbourhood, extended by zero, represents $n$ by its intersection numbers with the triangles.

For a map from a smooth manifold use transverse inverse images of these tubes. One explicit construction uses product neighbourhoods of regular fibres of the tetrahedral centres. Off smaller balls around the centres retract to the two-skeleton along radial rays. On that part take transverse fibres of the marked face points, and in each removed product $C_\tau\times D^3$ attach $C_\tau$ times the chosen arcs. Equivalently one first pinches the three-cells outside small centre balls to their boundary, so the map is in this product form. Relative transversality with collars gives the same construction for a homotopy or bordism, where the fibres $C_\tau$ can be surfaces. The result is a closed smooth surface $S$ in dimension four, carrying a map $f:S\to D$ and normal bundle $`f^*V`$. Branching in the target introduces no branching in $S$ since the face sheet on the complement is a smooth inverse image. The pairs of arcs need only be fixed in the target for this construction.

The relevant Whitney sum formula is

```math
 v_2(TM)|_S=v_2(TS)+ f^*(st+w_2(V)).
 \tag{5}
```

Indeed $`w_1(TS)=f^*(s+t)`$, and the cross term $w_1(TS)t+t^2$ is $st$. Here and below background classes on $D$ are restricted from the target. Choose a trivialization of $w+st+w_2(V)$ on $D$, possible since it is a graph. Equation (5) and $\eta$ induce a ${\rm Pin}^-$ structure on $S$. More precisely, use the Whitney sum homotopy of the universal characteristic maps, then cancel the chosen nullhomotopy on $D$. This constructs a lift, not just a vanishing obstruction class. Pullback of the choices works in bordisms.

Let

```math
 W=\exp(2\pi i\,\mathrm{ABK}(S)/8).
```

We use the classical Brown invariant of the $\mathbb Z/4$-valued quadratic enhancement of a ${\rm Pin}^-$ surface, with phase the normalized Gauss sum of $i^{q(a)}$. We use its bordism invariance, and the convention that on an oriented spin surface $q=2q_{\rm spin}$. For these standard facts see E. H. Brown Jr., *Generalizations of the Kervaire invariant*, and R. Kirby and L. Taylor, *Pin structures on low-dimensional manifolds*. In particular $W$ is a character and agrees with (1) on the two-skeleton. Even if the chosen resolutions or trivializations change $W$, the quotient $Z/W$ is trivial on the two-skeleton. Its square on the three-complex is 1 by the relative group in §2.

To compute $W^2$, put $`k=\mathrm{PD}_S(w_1(TS))`$. The Brown invariant satisfies

```math
 \mathrm{ABK}(S)\equiv q(k)\pmod 4 .
```

For an orientable component both sides vanish modulo 4. For a connected sum of projective planes take the orthogonal basis of one-sided cores. On each core the value of $q$ is $1$ or $-1$ modulo 4. Its Gauss factor is $e^{\pm i\pi/4}$, and $k$ is the sum of the basis vectors. This proves the congruence. Represent $s+t$ on the graph by points in its edges. Their inverse images represent $k$ by disjoint two-sided circles. On such a circle $q$ is twice the spin parity with the transverse line fixed. It equals $2p_\tau$ in total for one point in an arc of $\tau$, since all target choices there are constant along the fibre. Thus

```math
 W^2=(-1)^{\langle j_!(s+t),p\rangle},\qquad j:D\longrightarrow Y .
```

Here $j_!$ is the Thom pushforward for the disk tubes. Concretely, each edge point contributes one to the corresponding tetrahedron, counted modulo two. The Thom identity $Sq^1 U=tU$ gives $j_!t=Sq^1[n]$, and $j_!s=s[n]$. This finishes (2). In particular the formula involves neither a chosen pairing of four ends nor an independently postulated spin structure on a Poincaré dual surface.

A useful extension is that if $`m A_*[M]_{\rm or}=0`$, the same computation on a three-skeletal representative of $m$ copies gives **$Z^{2m}$**. For example it gives the fourth power whenever the image of the fundamental class has order two.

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

For the second part use $r=1$ on the ratio character. Over the three-skeleton, changing the lift by $x$ changes $p_\tau$ by $`\int_{C_\tau} x`$. Pairing with $c'+c$ gives the desired four-dimensional integral by transverse intersection. This proves (4).

**Checks against equivalences.** Equations (1)–(4) use cohomology classes on cycles, hence exact changes of the displayed coefficients do not affect those pairings. For the shift $n\mapsto n+w$ coming from an odd constant chiral layer in the source's $\Gamma_2$, one must have $s=0$ since $H^0(X;\mathbb Z^s)$ otherwise vanishes. In that case its extra exponent in (3) is

```math
 \int A^*w\,xy=\int Sq^2(xy)=\int x^2y^2=\int Sq^1(xy^2)=0.
```

The first equality uses the lift and the Wu formula. Likewise a change $c'+c\mapsto c'+c+w a+s a^2$ by the displayed degree-one part of $\Gamma_3$ makes no change in (4), since, writing $a$ also for its pullback,

```math
 \int x(A^*w\,a+w_1a^2)=\int x^2a^2+w_1xa^2=0.
```

A pure bosonic ratio evaluates by the twisted fundamental class. Twisted coboundaries give 1, as do signs of the form $(-1)^{Sq^2 b+w b}$ for a two-class $b$, again by Wu. These are checks of the stated observables. They do not establish invariance of the absolute phase under every simultaneous change of higher cochains.

## 5. The proposed entry point and two nonvacuous matches

For $`G_b=C_2`$, write $`H^*(BC_2)=\mathbb F_2[t]`$. The source gives

```math
 dc=(w+n)n+s(n\smile_1 n),\qquad [n\smile_1 n]=Sq^1[n].
```

The only nonzero candidate is $[n]=t^2$, and $Sq^1 t^2=0$. Both split choices $s=0,t$ give obstruction $t^4\ne0$ for $w=0$. This is a group-cohomology obstruction even when the particular spacetime pullback happens to vanish. For the unitary nonsplit $C_4^f$ the obstruction vanishes for $n=w=t^2$, but this coefficient is in $\Gamma_2$. The antiunitary nonsplit group has different behaviour, treated in §6.

There are simple groups where an absolute comparison is possible without a residual higher phase. Let $B_0$ be either a torus or a Klein bottle, $`G_b=\pi_1 B_0`$, $`s=w_1(TB_0)`$, $w=0$. The surface is a classifying space. Use the top mod-two class as $n$. Both obstruction groups in degrees four and five vanish, as do the groups for the choices in degrees three and four. Here and in this obstruction argument $O_5$ is assumed to be a cocycle as required by the lattice consistency equations. The coefficient is outside $\Gamma_2$. The formula on **all** backgrounds for either group is

```math
 Z(M,A,\eta)=(-1)^{{\rm Arf}(A^{-1}(b))},\qquad b\text{ a regular value in } B_0 .
```

Choose a frame at $b$. A path between regular values and relative transversality prove independence, even if transport reverses the frame. For the torus this is the intersection of two integral, cooriented symmetry walls. A change of basis of the torus, including an orientation reversal, preserves the mod-two top class.

Here is a closed test fixing the entire coefficient. Use $`M=T^2_{\rm odd}\times B_0`$ with projection to $B_0$. Take the product lift using a ${\rm Pin}^-$ structure on $B_0$, which exists because $`v_2(TB_0)=0`$. Compare the time boundary conditions on one circle of $T^2$, keeping the spatial circle periodic. In a triangulated surface background, the number of marked faces is odd. Extrude along the spatial circle with the product subdivision of every prism. Equivalently use the ordered simplicial projection of the prism onto the triangle. The three tetrahedra have repeated vertex positions $0012,0112,0122$. Each has two marked faces for a marked base triangle, joining the bottom and top through the two interior faces in a single path. Side faces map to an edge and are unmarked. Normalized $c$ gives no occupation on any tetrahedron with a repeated projected vertex. The two-dimensional background can be implemented by flat transition functions on the edges, using local trivializations on the prisms. All chains have constant transverse frames in the circle direction and no symmetry holonomy in that direction. The circle dimer test of §2 gives parity $-1$. The test uses no global orientation of $B_0$, and a local complex conjugation preserves the parity sign.

The bounding-time product extends over $D^2\times S^1\times B_0$. Its response is 1. Thus the microscopic parity ratio fixes the odd-torus product to $-1$. This single test determines the character modulo the constant-background normalization since $`H_2(B_0;\mathbb F_2)`$ has dimension one and there is no other positive filtration piece. This proves the match for any normalized topological implementation of the closed parity test, including the Klein bottle with the orientation-reversing holonomies gauged antiunitarily.

## 6. A finite antiunitary example with a sharp residual ambiguity

Let $`G_f=\mathbb Z_4^{Tf}`$, with $`T^2=(-1)^F,\ G_b=C_2,\ s=t,\ w=t^2,\ n=t^2`$. Here the lift is ${\rm Pin}^+$, since $`v_2+w=w_2`$. Take the usual bar representatives. The primary obstruction is zero already on cochains. In the normalized bar complex $c=0,t^3$ are possible, and $H^5(BC_2;U(1)^t)=0$ since multiplication by two on $\mathbb R/\mathbb Z$ is onto in the odd-cohomology quotient for the sign action. The explicit convention checked in §8 even has $O_5=1$ for these choices.

Let $L$ be the sign line of $t$, $V=2L$, and take the smooth zero locus of a transverse section of $`A^*V`$. This is the double time-reversal defect. Since $`w_1(V)=0,\ w_2(V)=t^2=w`$, (5) gives a ${\rm Pin}^-$ lift on the zero locus after fixing the universal identification of $w$ with $w_2(V)$. The two possible universal homotopy choices differ by $t$. Define

```math
 W_+(M,\eta)=\exp(2\pi i\,{\rm ABK}(S)/8).
```

Homotopy of sections and extension over a bordism show independence for fixed convention. On the two-skeleton it has the coefficient $t^2$ by taking a section with isolated simple zeros there. It is one on constant backgrounds.

On $\mathbb{RP}^4$ the bundle identity $TM+1=5L$ gives $`w_1=t,\ w_2=0`$. Two coordinate sections have common zero $\mathbb{RP}^2$. Its two enhancements on the one-sided generator take values $1,3$, with Gauss phases $\exp(\pm2\pi i/8)$. The two lifts upstairs differ by $t$, which remains nonzero on this surface, so both values occur.

This example needs no assumption about the full ${\rm Pin}^+$ bordism table. In the quotient by $F_0$ the possible graded pieces in dimension four are subquotients of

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

Changing $c$ by $t^3$ changes the exponent by $2\bmod 4$ by (4) on $\mathbb{RP}^4$. Multiplying $\nu_4$ by the bosonic cocycle $(-1)^{t^4}$ adds 4. Thus the two choices at each of the last two layers give four distinct phases under the comparison assumptions. This determines the set and relative cosets. It does not decide, for example, which eighth root corresponds to the microscopic convention $c=0,\nu_4=1$. That would require an absolute crosscap calculation or equivalent calibration.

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

### 6.2 One additional unitary involution costs no further kinds of calibration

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

In particular, fix the lift on $\mathbb{RP}^4$ with $W_+=\zeta=e^{2\pi i/8}$. If the two microscopic projective-space values at $a=0,s$ are $\zeta^u,\zeta^v$, then $j=u,\ k=v-u$. This reduction works on all four-manifolds, regardless of whether the added class is a reduction of an integral class.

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

The same proof gives the fourth power of any closed move sequence evaluated by these normalized operators on a dimer line with the indicated closing projector and dyadic identifications. It is the product of the corresponding $B_4$'s with their local orientations. This is **not** a proof that general closed four-manifolds can all be evaluated by such a sequence. In particular (6) alone does not give such a construction for topology-changing cuts.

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

The diagnostic enumerates all 64 choices of the two-face orders holding the four-face rule and vacuum fixed. Each matching parity is the sign of the flattened list of its directed pairs relative to a fixed order. This follows by multiplying commuting pair operators and reordering the Majoranas once. Of the 64 reversals encoded by masks in the displayed order (first bit least significant), only masks 32 and 42 satisfy **total** parity for every untwisted pattern. Requiring the prescribed insertions to fix parity on **each** transition loop leaves mask 32 alone. It reverses the last displayed order, giving $01$ in place of $10$. The subsequent checks use this explicit convention, for which all 64 patterns and all four possibilities of $s(01),w(012)$ pass. This is a consistency repair in the stated implementation. I have not ruled out a separate geometric change of basis in a different reading of the source or proved a global equivalence for the repair.

The six independent bits are $n(0ij)$ in lexicographic order of $ij$. All other bits follow from $dn=0$. The program builds the arrows and insertions separately, using Eqs. (53)–(58) for the latter. The normalization count is computed from actual connected components. For five-simplices, all $2^{10}$ patterns are used to tabulate $dr$. Exactly 200 are odd. This count tests the cochain algorithm, not a separate numerical evaluation of all $O_5$'s.

### Antiunitary superhexagon

On each word of five successive $C_2$ edge labels, form vertex labels $g_i$ by cumulative sums starting at zero. Set $`n_{ijk}=w_{ijk}=(g_i+g_j)(g_j+g_k)`$ mod two. Both insertion exponents are zero on every face, as can also be seen from the incompatible equalities of the labels in the two products in Eqs. (55)–(56). All occupied pairs are $A,B$ pairs. All dimer projectors are real in the Jordan–Wigner basis after including the symmetry signs.

Start from $0123,0134,0145,1234,1245,2345$. Apply the three reductions omitting vertices $5,3,1$, or those omitting $0,2,4$. Both end at $0125,0235,0345$. At each step the program forms the entire target matching, including unchanged pairs, and pairs the unused exterior ports in the same way throughout. Those spectator projectors commute with all moves and act as the identity on the chosen exterior line. The matrices act on at most eight complex modes in the test. For an ordered dimer $u,v$ the code applies $`1-i\gamma_u\gamma_v`$ without its denominator. The Jordan–Wigner $Y$ supplies the factor $i$ cancelling $-i$. The remaining parity strings and $Y$ sign are integer signs. With $m$ target pairs the squared norm of this unnormalized step must scale by $2^{2m-b}$. The program checks the accumulated norm on both paths and the complete final vectors after cross-multiplication. All 32 relative phases are $+1$.

For $c=0$ there are no remaining factors. For $c=t^3$, $dc=0$ and $c\smile_1 c=w c=t^5$ on these words, so the pure complex sign cancels the symmetry sign. Thus $O_5=1$ for both choices under the tested convention. The two stated values of $\nu_4$ solve the equation. For the split example even the unrestricted eight-bit three-cochains are exhausted and none solve the parity equation. Further checks cover the ring calculation, Arf polarization and Brown phases.

### Reproduction

Run in this directory.

~~~sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1
python3 -B -S verify_all.py > verification_output.txt
~~~

The transcript is the verbatim standard output of the successful run. Each of the following is also intended to exit nonzero.

~~~sh
python3 -B -S verify_all.py --negative-control
python3 -B -S verify_all.py --split-control
python3 -B -S -O verify_all.py
~~~

## 9. What is still missing

For a general background the absolute value at a reference lift and the linear sign in the response to lift changes remain to be determined. The three-complex construction illustrates a specific obstacle to simply taking the Arf or Brown invariant of a dual surface. The cancellation in (5) needs a chosen trivialization on the resolved defect, and in a four-complex that defect has two-dimensional pieces. Choices along its seams and the amplitudes filling the four-cells must be tied to the microscopic fermion ordering, $c$, and $\nu_4$. Even in the finite time-reversal example the absolute choice on the projective generator is missing. A complete answer would also prove invariance under the full lattice equivalence moves and derive the unoriented gluing rule from the microscopic construction.

STATUS: PARTIAL
