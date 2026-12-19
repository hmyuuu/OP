# PC-473 · Stacking from the rotation graph

## Scope and answer

I compute the filtered stacking group for **all 65 orientation-preserving space groups** plus **20 groups with glides** and **inversion with translations** (86 groups in all). This includes both proposed entry cases. For example, writing $C_m=\mathbb Z/m\mathbb Z$,

```math
\begin{array}{c|l}
\text{space group}&\text{stacking group}\\ \hline
2\quad P\overline1 & \mathbb Z^3\oplus C_2^5\\
3\quad P2 & \mathbb Z\oplus C_8^3\oplus C_4\\
210\quad F4_132 & C_8
\end{array}
```

In No. 210 a particular pair of Kitaev labels doubles to a complex-fermion generator and quadruples to the bosonic generator. The [3D source, Table II](https://arxiv.org/html/2512.25069v1) leaves the finite part of this row empty. The rule below identifies the labels geometrically, including for nonsymmorphic groups. A separate general construction at the end gives a finite, potentially very expensive way to compute carries in the same model with orientation reversal. I have not evaluated the other 144 groups.

**Physical input.** I use the spinful double-group convention of [Ning et al., §§II, V](https://arxiv.org/abs/2512.25069), including the crystalline equivalence principle, and the spin-bordism model of invertible phases. I retain the atomic fermion per cell as in that paper. For the proper rotations a $2\pi$ rotation acts by fermion parity. Inversion squares to $+1$. There is no additional internal symmetry. The results are theorems in this classification model. Identifying the model with stable gapped Hamiltonian equivalence for arbitrary interacting systems is a physical assumption, as in the [Freed–Hopkins framework](https://arxiv.org/abs/1604.06527) and [Debray's spatial version](https://arxiv.org/abs/2102.02941). I do not claim a microscopic completeness theorem.

### A rule giving the actual extensions

First suppose that $\Gamma$ preserves orientation. Put $M=\mathbb R^3/\Gamma$, the ordinary underlying quotient, and draw its singular graph $S$. An open edge has a cyclic stabilizer of order $m$. Include closed singular circles and insert ordinary subdivision vertices as necessary. At a noncyclic vertex the incident orders, counted with multiplicity, are

| Stabilizer | Orders | Contribution to $h$ |
|---|---|---|
| $D_j$ of order $2j$, $j=2,3,4,6$ | $2,2,j$ | 2 for even $j$, 0 otherwise |
| $T=A_4$ | $2,3,3$ | 0 |
| $O=S_4$ | $2,3,4$ | 1 |

Write $S_p$ for the union of the closed edges with $p\mid m$. Let $h$ be the sum in the table and let $t$ count the components of $S_3$ that are circles, including those that pass through $T$ vertices. Define

```math
 z=\dim_{\mathbb Q}(\mathbb Q^3)^{\text{point group}},\qquad
 b=\dim_{\mathbb F_2}\ker\big[H^1(M;\mathbb F_2)\longrightarrow H^1(S_2;\mathbb F_2)\big].
```

An empty graph has zero positive-degree cohomology.

Divide the components of $S_2$ into three types. Read the low-order bits of the following coordinates first. KC means a Kitaev-chain label, CF a complex-fermion label and B a bosonic label. These are coordinates for the filtration, so later bits depend on the chosen lifts of earlier bits.

| Component | Count | Coordinate and successive labels |
|---|---|---|
| Circle with only cyclic or $D_3$ stabilizers and 2-part of edge order 2 | $r$ | $x\in C_8$, with bits KC, CF, B |
| Circle with only cyclic stabilizers and edge order 4 | $q$ | $u\in C_2$ for KC and $y\in C_8$ with low bit CF and remaining $C_4$ for B |
| Component meeting $`D_2,D_4,D_6,T`$ or $O$ | $n$ | $v\in C_2$ for KC |

In particular an $O$ vertex can have valence two in $S_2$ and still belongs to the last row. Put $c=r+q+n$. For $`c>0`$ the answer is

```math
\boxed{\displaystyle
\mathbb Z^z\oplus C_2^b\oplus C_2^h\oplus C_3^t
\oplus
\left\{(x,u,y,v)\in C_8^r\oplus C_2^q\oplus C_8^q\oplus C_2^n:
 \sum_i x_i+\sum_j u_j+\sum_k v_k=0\pmod 2\right\}.} \tag{1}
```

The first four terms are respectively chiral, KC, B and B. **Add in the indicated cyclic groups**, retaining the parity constraint. For instance two occupied KC low bits in the same $x_i$ give a CF carry, and two occupied CF bits there give a B carry. If $`q+n>0`$ eliminate one bit $u$ or $v$. Otherwise the even-sum subgroup of $C_8^r$ is $`C_8^{r-1}\oplus C_4`$, using $`e_i-e_r`$ and $2e_r$. For $c=0$ the answer is

```math
\mathbb Z^z\oplus C_2^b\oplus C_2\oplus C_3^t \tag{2}
```

in chiral, KC, CF, B order. The splittings choose coordinates and need not be canonical.

For No. 3 the four vertical axes at the half-lattice points of a transverse torus give four $x_i$'s. Their low bits have even sum. A KC pair on axes $i,4$ can be lifted to $`e_i-e_4`$. Twice this lift has CF on precisely those axes and four times it has B there. The remaining $2e_4$ starts at CF and doubles to B. The transverse quotient is a sphere and the axial circle generates $H_1(M)$, so $b=0$. This also explains why the same finite group occurs for No. 17 even though the free ranks differ.

### Evaluated groups

Each row gives the exponents in $`\mathbb Z^z\oplus C_2^a\oplus C_4^d\oplus C_8^e\oplus C_3^t`$. The verification transcript gives the individual graph counts and graded factors. No. 2 has a separate proof below. The glide cases have a second table in their own section.

| International numbers | $z$ | $a$ | $d$ | $e$ | $t$ |
|---|---:|---:|---:|---:|---:|
| 1 |3|4|0|0|0|
| 2 |3|5|0|0|0|
| 3 |1|0|1|3|0|
| 4 |1|4|0|0|0|
| 5 |1|1|1|1|0|
| 16 |0|16|0|0|0|
| 17 |0|0|1|3|0|
| 18, 20 |0|1|1|1|0|
| 19 |0|3|0|0|0|
| 21 |0|8|0|1|0|
| 22 |0|9|0|0|0|
| 23, 97, 177, 180, 181 |0|8|0|0|0|
| 24, 91, 95 |0|0|1|2|0|
| 75 |1|1|0|3|0|
| 76, 78 |1|3|0|0|0|
| 77 |1|0|1|2|0|
| 79 |1|0|0|2|0|
| 80 |1|1|1|0|0|
| 89, 93 |0|12|0|0|0|
| 90 |0|5|0|1|0|
| 92, 96 |0|1|1|0|0|
| 94, 98 |0|4|0|1|0|
| 143 |1|2|0|0|3|
| 144, 145, 169, 170 |1|2|0|0|0|
| 146 |1|2|0|0|1|
| 149, 151–155, 178, 179, 182 |0|0|1|1|0|
| 150 |0|0|1|1|1|
| 168 |1|0|1|1|2|
| 171, 172 |1|0|1|1|0|
| 173 |1|2|0|0|2|
| 195 |0|4|0|0|1|
| 196 |0|1|0|0|1|
| 197 |0|2|0|0|1|
| 198 |0|1|0|0|1|
| 199 |0|0|1|0|1|
| 207, 208 |0|6|0|0|0|
| 209, 214 |0|4|0|0|0|
| 210 |0|0|0|1|0|
| 211 |0|5|0|0|0|
| 212, 213 |0|0|1|0|0|

## Proof of the rotation rule

### 1. Model and the two doubling calculations

Put $D=F(M\mathrm{Spin},I_{\mathbb Z})$, the Anderson dual of the spin bordism spectrum, $E=\Sigma^5D$, and $X=B\Gamma$. Use stable maps, adjoining a disjoint basepoint on unbased spaces. Write $s$ for the determinant character and $L$ for its real line bundle. The model input for the group is

```math
 [X^L,\Sigma E], \qquad X^L=\mathrm{Th}(L).
 \tag{3}
```

Indeed the spinful spatial extension has class $`w_2+w_1^2`$. The crystalline equivalence formula, equations (12)–(13) and (88) of [Ning et al.](https://arxiv.org/abs/2512.25069), cancels this extension and leaves the orientation twist $s=w_1$. The bordism data are a map $f$ to $X$ and a spin structure on $`TN\oplus f^*L`$ for spacetime $N$, i.e. the spin Thom twist $L-1$. In particular (3) reduces to $[X_+,E]$ when $s=0$. Addition is spectrum addition.

Here are details of the algebraic topology used below. The positive homotopy groups of $E$ are

```math
\begin{array}{c|ccccc}
i&1&2&3&4&5\\\hline
\pi_i E &\mathbb Z&\mathbb F_2&\mathbb F_2&0&\mathbb Z
\end{array}
```

and $\pi_0 E=0$. They follow from the Anderson universal coefficient sequence and spin bordism in degrees 0 through 5. The Atiyah–Bott–Shapiro orientation $M\mathrm{Spin}\to KO$ is an isomorphism on homotopy in degrees 0 through 7. For the comparison with periodic $KO$ use this statement only in nonnegative degrees. By [Anderson self-duality of KO](https://arxiv.org/abs/1401.2581), dualizing and suspending gives $\Sigma KO\to E$ inducing the displayed groups isomorphically, also in degree 0. Thus the successive two-stage Postnikov invariants, in increasing order, are

```math
 \mathrm{Sq}^2\rho,\qquad \mathrm{Sq}^2,\qquad \beta\mathrm{Sq}^2.
 \tag{4}
```

Here $\rho$ denotes mod-two reduction and $\beta$ the integral Bockstein. These are the ordinary first $KO$ differentials on the respective coefficient rows, see [the account around Remark 3.11](https://arxiv.org/abs/1110.1879). Equivalently take the indicated two consecutive nonzero rows by connective cover and Postnikov truncation. No assumption about higher differentials vanishing on general $X$ is needed. In (3), Thom isomorphism identifies the four leading cohomology groups with
$`H^1(X;\mathbb Z_s),H^2(X;\mathbb F_2),H^3(X;\mathbb F_2),H^5(X;\mathbb Z_s)`$.
The last is $H^4(X;U(1)_s)$ by the exponential sequence since real cohomology above degree three vanishes by restriction and transfer to translations. This is the chiral, KC, CF, B filtration of the question.

For the proper groups $H^1(X;\mathbb Z)$ is free of rank $z$ by restriction to the lattice over the rationals. Each class lifts by pullback from $S^1$. The kernel after these free summands split off is precisely $[X_+,P]$ for $P=\tau_{\ge2}E$. Indeed the potential connecting homomorphism from $H^0(X;\mathbb Z)$ is zero since constants lift. The three remaining rows give a finite group. In the rest of this proof write $`P^i(Y)=[Y_+,\Sigma^i P]`$, using reduced groups on quotients of pairs.

We will use two extension calculations that follow from (4).

* In the two-stage theory with mod-two rows in degrees $j,j+1$ and invariant $\mathrm{Sq}^2$, the double of a lift of $a\in H^j$ has next label $\mathrm{Sq}^1 a$ modulo the incoming differential. To see this, the double is zero exactly when the lift extends across smashing with the cofiber of $2:S^0\to S^0$, by exactness. This cofiber is the desuspension of reduced $\mathbb {RP}^2$, with mod-two generators $l,m$ of degrees 0,1 and $\mathrm{Sq}^1l=m$. A bottom extension is $a l+b m$. Its obstruction is $(\mathrm{Sq}^1a+\mathrm{Sq}^2b)m$ by Cartan. Choices in the upper row extend freely by the summand $l$. To identify the value and not only its zero set, take the universal lift on the homotopy fiber of $`\mathrm{Sq}^2:K(\mathbb F_2,j)\to K(\mathbb F_2,j+2)`$. For $j\ge2$ its $H^{j+1}$ consists just of $\mathrm{Sq}^1a$, by transgression of the fiber generator to the nonzero square. For $j=1$ the space splits as a product of the two Eilenberg–Mac Lane spaces by instability, and the double vanishes on the upper factor. In both cases the cofiber test detects the nonzero universal value (the incoming square is zero there). Naturality proves the assertion.
* For mod-two and integral rows in degrees $j,j+2$ with invariant $\beta\mathrm{Sq}^2$, the two-stage theory is the homotopy pullback of $\mathrm{Sq}^2$ and reduction of integral classes in degree $j+2$. This follows from the cofiber sequence for multiplication by two on integral cohomology. A lift of $a$ therefore has an integral coordinate $d$ with $\rho d=\mathrm{Sq}^2a$, and a homotopy witnessing the equality. The upper subgroup maps to that coordinate by multiplication by two. More precisely the double in the upper subgroup is $d$ modulo $\beta\mathrm{Sq}^2 H^{j-1}$. One way to verify this last statement, even with 2-torsion, is to use the fiber of $\beta\mathrm{Sq}^2$. Represent the Bockstein by half the coboundary of an integral lift $A$ of the square. A nullhomotopy is a cochain $B$ with $\delta B=\delta A/2$. Up to overall sign $d=A-2B$. Adding twice cancels the two mod-two inputs. In using this cochain description one must also account for a possible homotopy of the square on zero input. Here is a stable check of that point. On the universal two-stage **spectrum** $F$, both the double and inclusion of the integral coordinate induce zero on the bottom and agree on the top. Lift the double through the upper inclusion using the canonical zero of twice a mod-two class. Its restriction to the top must be twice the identity since the endomorphisms of the integral coefficient spectrum in degree zero are $\mathbb Z$. Its difference from the integral coordinate thus factors through a degree-two stable operation from mod-two to integral cohomology. That group is zero ($\beta\mathrm{Sq}^1=0$, or apply the Bockstein sequence to the degree-one Steenrod operations). This proves the formula independently of the cochain choices.

For later use any homomorphism to $C_2$ lifts as a leading $H^1$ class of $P^{-1}$. On $BC_2$ the first obstruction vanishes by instability and the next lies in $H^5(BC_2;\mathbb Z)=0$. Also any $H^2(-;\mathbb F_2)$ class with integrally liftable square lifts in the top two rows of $P^{-1}$. This uses the second calculation with $j=2$.

### 2. Finite stabilizers

Work first at the prime 2. For a cyclic stabilizer $C_m$, $m=2,4,6$, write $`K_m=P^{-1}(BC_m)_{(2)}`$. Its graded orders are $2,2,m_{(2)}$, where $m_{(2)}$ is the largest power of two dividing $m$. Indeed the bottom class lifts as just proved. The degree-two class is reduction of the integral character generator $p$, so its square lifts to $p^2$. The possible incoming $\beta\mathrm{Sq}^2$ on degree one is zero, and degree-zero inputs lift by constants. Now twice a CF generator is odd in $`H^4(BC_m;\mathbb Z)_{(2)}`$ by the integral coordinate calculation. Hence CF and B form $`C_{2m_{(2)}}`$. The square of the nonzero degree-one class is nonzero just when $m/2$ is odd, by the Bockstein test for lifting to a $C_4$ character. Thus

```math
 K_2=K_6=C_8,\qquad K_4=C_2\oplus C_8
 \quad\text{at 2}.
```

In the last case twice a KC lift is even in the CF-plus-B group, so subtract half of that element to choose an order-two lift. An odd cyclic group has zero $K_m$ at 2.

We need $P^0(BG)$ at a vertex as well. For cyclic $G$ it is zero. For a noncyclic vertex it is purely B, of elementary 2-rank given by the $h$ column above. Here are details, also giving the restrictions needed in the proof.

1. Restriction to a Sylow 2-subgroup is injective in ordinary cohomology at 2 by transfer. The possibilities are cyclic, $`D_2=C_2^2`$ and $D_4$. In the latter case

```math
 H^*(BD_4;\mathbb F_2)=\mathbb F_2[x,y,w]/(xy),\quad |x|=|y|=1,\quad |w|=2 .
```

Use the two generating reflections of the plane, with characters $x,y$ dual to them and $w=w_2$ of that plane. In the central $C_2$ extension of $C_2^2$ the extension class is $xy$ since the two generators lift as involutions and their product lifts to order four. The fiber generator transgresses to $xy$, its square is the restriction of $w$, and the non-zero-divisor $xy$ in the base polynomial ring gives exactly the stated result. The ring is reduced, as is the polynomial ring for $D_2$. For $C_4$ the mod-two ring has an exterior degree-one generator and a polynomial degree-two generator $\rho p$, by cyclic cohomology. Every nonzero degree-two class in these tests has nonzero square. Every nonzero degree-three class has nonzero $\beta\mathrm{Sq}^2$, since its reduction is $\mathrm{Sq}^3$, the square, in the reduced rings. For $C_4$ use $\beta\mathrm{Sq}^2(a\rho p)=2p^3\ne0$ with $a$ the degree-one generator. Consequently there are no KC or CF classes on vertices in $P^0$.
2. No B class at a vertex is lost. For the incoming differential on $H^2$, every square lifts on the Sylow subgroup. For $D_4$ use squares of integral Bocksteins of $x,y$, and $p_1$ of the plane for $w^2$. For $D_2$ use products of integral character classes. The other cases are cyclic. This kills the obstruction by restriction. The other possible incoming differential is zero since degree-one characters lift in $P^{-1}$.
3. Thus the group is $H^5(BG;\mathbb Z)_{(2)}$. For $D_2$ Künneth gives $C_2^2$. Its reductions are spanned by $(X^2Y+XY^2)X^2,(X^2Y+XY^2)Y^2$ for the two degree-one generators. The $C_3$ action for $T$ fixes no vector here. For $`D_4=C_4\rtimes C_2`$ the extension spectral sequence has at most two order-two terms in total degree five, at $(1,4),(3,2)$, since inversion acts by $(-1)^i$ in degree $2i$. Both are accounted for by $\beta(wx^2),\beta(wy^2)$, whose independent reductions follow from $\mathrm{Sq}^1 w=(x+y)w$. For $O$, its Sylow $D_4$ contains the normal Klein four of $T$. Restriction to this Klein four must vanish by the $T$ calculation. One of $x,y$ restricts to zero and the other to a nonzero $a$, with the plane splitting there into characters $d,d+a$ for independent $d,a$. Hence exactly one dimension survives this test. It is attained by the Bockstein of $w_2$ of the spatial representation times the square of the sign character of $S_4$. Indeed on $D_4$ the spatial $w_2$ is $w+(x+y)^2$, and the sign is the character zero on the normal Klein four. For $`D_3,D_6`$ the respective Sylow groups $`C_2,D_2`$ map isomorphically to the quotient by the normal $C_3$, giving the claimed ranks. These computations also agree with the spinful class D columns of [Debray, Tables 3, 5, 6](https://arxiv.org/abs/2102.02941).

### 3. How the edges and vertices combine

Use the Borel space $X=E\Gamma\times_\Gamma\mathbb R^3$, homotopy equivalent to $B\Gamma$, with projection to $M$. The latter is a connected closed oriented 3-manifold. A vertex link is $S^2/G$, a sphere by the finite rotation group description, with branch indices as listed above (equivalently use the spherical triangular fundamental regions). Write $A$ for the inverse image of $S$. The pair satisfies

```math
 X/A\simeq M/S.
 \tag{5}
```

Indeed one can use an equivariant cell structure with constant pointwise stabilizer on open cells. Outside the subcomplex all cells are free orbits, and the relative cell map is an equivalence on their cofibers. Inside, $A$ is a graph of spaces with pieces $BG_v$ and cylinders $BC_m\times[0,1]$, attached by the two subgroup inclusions up to conjugation. This follows directly by applying the Borel construction to the vertices and edges. It allows arbitrary changes of axes around the graph, without a splitting assumption on $\Gamma$.

Mayer–Vietoris gives

```math
 0\to\mathrm{coker}\left(\bigoplus_v P^{-1}(BG_v)\to
                 \bigoplus_e P^{-1}(BC_{m_e})\right)
 \to P^0(A)\to\bigoplus_v P^0(BG_v)\to0 ,
 \tag{6}
```

because $P^0$ vanishes on cyclic stabilizers. The arrow is the difference of endpoint restrictions. Its 2-primary cokernel is exactly the product of the component coordinates of (1), **before** imposing the parity equation. To check this, delete odd edges at 2. For a subdivision vertex the two maps identify the edge groups. The same holds through $D_3$ at 2 by the quotient to $C_2$. A circle of order-four edges with only cyclic stabilizers has trivial monodromy on its group. The oriented loop and ambient orientation orient its normal plane, so a deck transformation following the loop conjugates its positive rotation to the positive rotation. This gives the two circle cases.

At each of the other vertices the restriction from $P^{-1}$ to the incident even half-edges has the following image.

* The tuples of KC bits are precisely the even-sum tuples. A presentation of a rotation group at a vertex uses meridians of the three branch points, of their specified orders with product one. It follows by lifting paths on the punctured sphere and filling the preimages of the branch punctures. Thus the claim on characters follows by abelianization modulo two. Every such character lifts.
* All tuples starting in CF or B occur independently. On each even meridian the spatial $w_2$ restricts to the mod-two generator and the spatial $p_1$ to the integral degree-four generator at 2. The former lifts to CF because its square lifts by the latter. At a $D_j$ with $j$ even there are also characters nonzero on the first and last, or on the second and last, of the three meridians of orders $2,2,j$. Their mod-two squares and the squares of their integral Bocksteins supply two more columns in CF and B respectively. At $j=2,6$ the columns modulo two are $(1,0,1),(0,1,1)$ and at $j=4$ they are $(1,0,0),(0,1,0)$. Together with the all-ones column each gives full rank. At $O$ the sign is nonzero on the order-two and order-four meridians, so the analogous extra column is $(1,0)$. At $T$ one column suffices. Surjectivity modulo two on the integral finite 2-groups implies surjectivity there by iteration. First match the CF bits, then correct B.

It follows that in any component touching such a vertex, all higher edge labels disappear in the cokernel. The relations among KC bits identify any two meeting there. At a loop the two ends count separately in the restriction and the relation is interpreted in the same way. Exactly one bit remains per such component, measured by the sum on the component.

There is no further extension with the vertex classes in (6). In ordinary integral degree five on each such component the exact same graph sequence has zero edge cokernel at 2, by the degree-four surjectivity just proved and propagation through the subdivision and $D_3$ vertices. Hence $H^5$ there maps isomorphically to vertex $H^5$. The top Postnikov inclusion $H^5\to P^0$ gives a section on the vertex part. Formally one can restrict at 2 to the Borel spaces over $S_2$ for this argument, since deleted vertex and edge terms in (6) vanish at 2. On the remaining circles there are no vertex classes.

At odd primes $P$ has just the integral degree-five row. No prime larger than 3 occurs, by the stabilizer orders. At 3 the vertex $H^5$'s vanish by restriction to cyclic Sylows. Edge $H^4$'s are $C_3$ for $3\mid m$ and zero otherwise. A vertex with a single such end kills its coordinate by $p_1$. At a vertex with two ends the restrictions are diagonal in the $p_1$ coordinates, since the Sylow is cyclic of order three and $p_1$ generates on both ends. There is no sign change from inverting a rotation on its degree-four class. This leaves one $C_3$ for each circle of $S_3$, as asserted.

### 4. Extending to the bulk and splitting the remaining kernel

Here is the relative argument that imposes just one parity relation. Work at 2, and use mod-two ordinary cohomology throughout this step. On the relative complex in (5) of dimension at most three, the bottom map gives

```math
 P^1(X,A)=H^3(M,S),\qquad
 0\to H^3(M,S)\to P^0(X,A)\to H^2(M,S)\to0 .
 \tag{7}
```

The possible incoming square of a degree-one class vanishes by instability. These statements use only the bottom two stages on the pair. $H^3(M,S)\cong H^3(M)\cong\mathbb F_2$ since $S$ is a graph. The map $P^0(A)\to P^1(X,A)$ is the ordinary boundary of the KC class by naturality.

For precision, a single open even edge contributes a class to $H^2(A)$ by suspending its nonzero meridional $H^1(BC_m)$ along an interval compactly supported inside the edge. Its boundary evaluates to one. In a transverse disk the Borel center is $BC_m$ and the boundary circle maps to it by a generator of $C_m$, since the angular cover has degree $m$. The relative comparison with the ordinary disk modulo center and boundary therefore sends the connecting class to the mod-two disk generator. Crossing with the interval class and extending by zero gives the top relative generator by evaluation on $M$. Equivalently one can excise a tube around the graph and evaluate on the boundary of the exterior. This argument does not use the link order as a multiplicative factor. CF and B have zero KC class. This proves precisely the equation in (1) and, by exactness, sufficiency.

The same edge test kills the relative $H^3$ term of $P^0(X,A)$ whenever there is an even edge. In detail, the upper two stages $`P_{\ge3}=\tau_{\ge3}P`$ in degree $-1$ have first label $H^2$. The suspended meridional class just used lifts there, by suspending a degree-one class on the edge in $P_{\ge3}^{-2}$. Its obstruction is $\beta\mathrm{Sq}^2$ of a degree-one class, zero. Extend by zero in $A$. The connecting class in $P_{\ge3}^0(X,A)=H^3(M,S)$ is the generator by the disk calculation. Its image gives the stated killing in (7).

The remaining kernel of $P^0(X)\to P^0(A)$ is consequently the vector space

```math
 H^2(M,S)\big/\partial H^1(A).
 \tag{8}
```

Every degree-one class on $A$ lifts to $P^{-1}(A)$ by the $C_2$ observation in §1. Thus the quotient in (8) is exact and the kernel is detected injectively by the global KC label in $H^2(X)$, by the ordinary long exact sequence. **This also proves splitting.** Retract $H^2(X)$ linearly onto that subspace, then compose with the KC homomorphism. The resulting retraction of the kernel is zero on higher layers.

To compute (8), the subgroup from $H^1(S)$ first reduces $H^2(M,S)$ to $H^2(M)$. Modulo $H^1(S)$, classes of $H^1(A)$ are compatible tuples of vertex characters by the graph sequence in ordinary cohomology. Their edge values are exactly the mod-two 1-cycles of $S_2$, since the meridian presentation requires even incidence at each vertex. The connecting homomorphism to $H^2(M)$ is Poincaré dual to inclusion of those cycles into $M$. Indeed pairing with a transverse closed surface avoiding the vertices gives the sum of meridian values at intersections by the disk calculation, and surfaces represent all mod-two 2-classes in a closed 3-manifold (use a transverse zero locus of a real line bundle). Duality now gives dimension $b$.

The filtration on the quotient just computed can be checked directly. The ordinary graph sequence on $A$ in degree two identifies the edge KC cokernel with the same incidence quotient on $H^1$, and in degree three identifies the edge CF cokernel with the corresponding quotient on $H^2$. There is no incoming $\mathrm{Sq}^2$ on degree one. Thus on the circles these low bits really are detected, and in the components with vertices only the KC bit survives from edges. Classes of $P^0(A)$ starting in CF or B lift globally in the same filtration, since $`P_{\ge3}^1(X,A)=P_{\ge5}^1(X,A)=0`$ by dimension. This verifies (1) as a filtered result.

Finally, when there is no even edge, $X\to M$ is a mod-two equivalence and induces the same finite 2-part for $P^0$ by the cell comparison with odd stabilizers. On $M$ this gives $H^2(M)$ and $H^3(M)$. The possible doubling is $\mathrm{Sq}^1:H^2(M)\to H^3(M)$, zero by the Wu formula and orientability. This proves (2). The odd part in either case passes unchanged from $A$ by (5) since it lies in degree five. This finishes the rotation theorem.


## Twenty additional groups with glides

This section concerns precisely the rows below. The verifier checks directly that all improper operations are fixed-point-free and the singular set in the underlying closed nonorientable manifold $M$ is a disjoint union of circles, possibly empty, with only proper cyclic stabilizers. Thus the determinant line descends from the orientation line of $M$. This is important for the chiral row. We continue to use (3).

| International numbers | $z$ | $a$ | $d$ | $e$ | $t$ |
|---|---:|---:|---:|---:|---:|
| 7 |1|5|0|0|0|
| 9 |1|4|0|0|0|
| 27, 29, 103 |0|5|0|0|0|
| 30, 32, 34 |0|2|1|1|0|
| 33, 45 |0|4|0|0|0|
| 37 |0|3|0|1|0|
| 41 |0|3|1|0|0|
| 43 |0|2|1|0|0|
| 104 |0|1|1|1|0|
| 106 |0|2|0|1|0|
| 110, 158, 161, 184 |0|3|0|0|0|
| 159 |0|3|0|0|1|

Here the tuple has the same meaning as in the first table of evaluated groups. We give the filtered rule as well. Call a circle reversed when the ambient orientation character is nonzero on its longitude. Use $r,q$ as before for the **unreversed** even circles, $f,g$ for the reversed circles with respective 2-parts 2 and 4, and $t$ for unreversed circles with order divisible by three. Use the previous definition of $b$, with all even circles included. Let

```math
 W=\mathrm{im}\left[\mathrm{Hom}(\Gamma,C_2)\longrightarrow C_2^f\right]
```

by evaluating on the meridians of the $f$ circles. In these rows $W$ is the even-sum subspace, except at No. 103 where it is all of $C_2^f$.

* Take a split chiral group $\mathbb Z^z\oplus C_2$, with $z$ the dimension of determinant-twisted point-group invariants of the translation representation, and take independent $C_2^b$ at KC and $C_3^t$ at B.
* If there are no even circles, add one CF bit and finish. Otherwise take the same $x,u,y$ coordinates as in (1). Adjoin $a\in C_4^f/(2W)$, with low bits KC and upper bits CF modulo $W$, and $v,d\in C_2^g$, respectively KC and CF. Here $2W$ means twice the binary representatives, embedded in $C_4^f$. Impose

```math
 \sum x+\sum u+\sum a+\sum v=0\bmod 2.
```

Add in those groups and take the indicated quotient. In particular simply replacing each reversed order-two axis by an independent KC bit would lose a possible global CF carry.

### Proof

The chiral projection lands in $`H^1(X;\mathbb Z_s)=H^1(M;\mathbb Z_s)`$, since a twisted integral character vanishes on every finite stabilizer and the line descends. This group has rank $z$ by rational transfer and torsion exactly $C_2$ by the coefficient sequence $`\mathbb Z_s\to\mathbb Q_s\to(\mathbb Q/\mathbb Z)_s`$. All such classes already lift on $M^L$, of dimension four. The only obstruction on an integral class reducing under Thom isomorphism to $U a_1$ is $`\mathrm{Sq}^2(Ua_1)=U s a_1^2=0`$, since $`\langle s a_1^2,[M]\rangle=\langle\mathrm{Sq}^1(a_1^2),[M]\rangle=0`$ by Wu.

The torsion generator $\beta U$ has an order-two lift. The orientation line is pulled back from $\mathbb{RP}^2$. Indeed $3L$ has a nowhere-zero section on $M$, since its sole obstruction is the Euler class in $H^3(M;\mathbb Z_s)=\mathbb Z$, which is 2-torsion by fiberwise negation in odd rank. Such a section embeds $L$ in the trivial 3-plane. Thus $M^L$ maps to the Thom space $\mathbb {RP}^3$ of the universal line over $\mathbb {RP}^2$, pulling the degree-one class $t$ back to $U$. The class $\beta t$ lifts there by dimension and some lift doubles to zero. Indeed on smashing with the Moore cofiber used in §1, extend the bottom class by $\beta(tl)$. Its reduction is $t^2 l+t m$, whose $\mathrm{Sq}^2$ vanishes by Cartan and dimension on the projective factor. Thus a lift in the first two stages doubles to zero by exactness, and on the original 3-complex these are the only stages. This proves the split chiral claim. The first-stage kernel is computed by $[X^L,\Sigma P]$ because $\widetilde H^1(X^L;\mathbb Z)=0$.

Write $A_i\subset A$ for the Borel space of a circle with meridian $C_m$. It is a mapping torus of $BC_m$ with holonomy the identity or inversion according to the sign. Indeed the normal orientation follows the ambient sign after orienting the circle. The fibration is over a circle so no further twisting datum is required. The sign on the Thom suspension acts by minus one in the cohomology theory. Ordinary mod-two cohomology on a circle of even order has, in each positive degree $j$, the fiber restriction to $H^j(BC_m)$ and a kernel $H^{j-1}(BC_m)$ suspended along the longitude. This follows by cutting the circle at one point, since inversion acts trivially mod two. In particular all meridian characters extend on their own $A_i$.

For no even circles the finite 2-part after removing chiral labels is computed on $M^L$, by the same cell comparison as for (2). The doubling from KC to CF is $U(\mathrm{Sq}^1+s)$ on $H^2(M;\mathbb F_2)$, zero by Wu. This proves that case at 2. Suppose henceforth that there is an even circle. Use (5) with the descended line twist, so relative ordinary cohomology after Thom shift is that of $(M,S)$ with the appropriate coefficients. In particular restriction in base degrees 4 and higher is an isomorphism, and also in degree 3 mod two by surjectivity of the disk boundary in §4. The following calculations are in **base** degrees. Write the Thom factor explicitly for operations.

1. A KC label must vanish on each fiber because its square there obstructs it. Its longitudinal bits are subject to precisely the even-sum condition of §4, by the same disk computation. Its ordinary restriction kernel is (8) of dimension $b$. All these KC possibilities lift. On $A_i$ a longitudinal bit is represented by suspending a $K_m$ element supported in an open interval. A class on $A$ extends if its KC boundary vanishes because the only relative obstruction in $\Sigma P$ after Thom shift is the mod-two top class, as in (7). The ordinary relative $H^2(M,S)$ classes also lift by dimension. This argument only uses (8) for the **ordinary** KC label. Twisted meridian characters need not lift to the previous total degree of the phase theory.
2. For CF the fiber label is excluded by $\beta\mathrm{Sq}^2$ as before. Every longitudinal bit has a representative in the upper two stages by suspension on an interval and extension globally by relative dimension. The incoming operation from a character $l\in H^1(X;\mathbb F_2)$ is
$\mathrm{Sq}^2(Ul)=U s l^2$. It gives exactly $W$ in the reversed 2-part-two positions, zero elsewhere. Indeed the square of the meridian character vanishes for $4\mid m$ and the sign vanishes on unreversed circles. No earlier input can occur since $\widetilde H^1(X^L;\mathbb Z)=0$. The CF quotient is thus $`\mathbb F_2^{r+q+g}\oplus(\mathbb F_2^f/W)`$.
3. For B, $`H^5(A_i;\mathbb Z_s)`$ is the group of coinvariants of $`H^4(BC_m;\mathbb Z)=C_m`$ under the signed holonomy. This is $C_m$ on unreversed and $`C_m/2C_m`$ on reversed circles, since inversion fixes the square of an integral character. The latter group dies when nonzero. To see this, prescribe an arbitrary fiber generator in degree two mod two on just that circle and zero on other fibers. One can extend to a class $p\in H^2(X;\mathbb F_2)$ by correcting its boundary with a longitudinal bit as in §4. Then the reduction of $\beta\mathrm{Sq}^2(Up)$ on that circle is $U s p^2$, nonzero. This uses $`(\mathrm{Sq}^1+s)(p^2+s\,\mathrm{Sq}^1p)=s p^2`$ and the mapping torus sequence. On unreversed circles B is protected by restriction to $BC_m\times S^1$, where the suspended $K_m$ calculation (and its odd part) realizes the full group. Thus these are exactly the remaining B coordinates.
4. For an unreversed even circle restriction detects the whole local $K_m$ by the stable circle splitting. Projection to all such coordinates is simultaneous, with the indicated parity on KC. In particular all CF and B there can be matched independently by the upper stages. On reversed circles a CF lift has no double in B once its unreversed coordinates are zero, by the B detection just proved. It remains to compute KC doubles into CF. For a KC label $k$, $\mathrm{Sq}^1(Uk)=U(\mathrm{Sq}^1 k+s k)$ by §1. On a circle $k$ is longitudinal, so $s k=0$ there and the suspended meridian square contributes its bit exactly when the 2-part is 2. Hence the reversed contribution is the low-bit vector of $a$ projected modulo $W$, precisely the doubling in $C_4^f/(2W)$. A KC class from the ordinary kernel gives no CF carry by the degree-three restriction isomorphism. For a formal reconstruction, first choose CF lifts matching the unreversed coordinates and zero there for the remaining CF basis. Their doubles are determined by B detection. Then choose KC basis lifts with the prescribed unreversed coordinates, correcting those coordinates by CF and B. Their doubles are determined by these restrictions and the global CF vector, since B injects under restriction. This proves the claimed filtered presentation.

For the extra geometry checks the program uses unique axis $b$ for Nos. 7 and 9. For an improper affine torus map $(A,t)$ in these rows, $I-A$ has rank one. Its image on the torus is the circle in the primitive column direction. Membership of the translation in this image would give a fixed point and makes the check fail. A singular circle reverses precisely if some improper affine group element takes its torus line to itself, since distinct torus lines here are disjoint. The output column $o$ counts reversed circles with order divisible by three, which give no odd class. To obtain $W$ the program evaluates the ordinary binary character equations on lifted meridian rotations, including the lattice correction needed to fix a point. It finds all relations among these linear forms modulo the equations and takes the orthogonal space. It tests orders in the filtered quotient by counting multiples in $2W$ before dividing by the subgroup size.

**Comparison for the glide rows.** The [3D source, §V.A.1 and Table I](https://arxiv.org/html/2512.25069v1) assigns the orientation-related torsion chiral label only to Nos. 81 and 82. Equation (3) predicts an extra split chiral $C_2$ in every one of the twenty rows here. A simple independent check at No. 7 is that projection to the glide exponent gives $\Gamma\to\mathbb Z$ with section the glide, carrying the determinant sign on both groups. The Thom space over that circle is $\mathbb {RP}^2$ and gives a split $C_2$ detected already by the first label. This is consistent with the [class D glide construction of Lu, Shi and Lu](https://doi.org/10.1088/1367-2630/aa769b). There is also a distinct B disagreement at No. 159, where the table gives $C_2$. The only nontrivial point stabilizers have order three, so degree-five twisted cohomology can have no 2-part by (5). The two noncentral order-three axes exchanged by a glide produce one unreversed circle downstairs and hence $C_3$. These are differences between the stated model calculation and the printed table. They warrant independent physical checks.

## Inversion with translations

Now take $\Gamma=\mathbb Z^3\rtimes C_2$, the action being negation. Let $\sigma$ denote the real sign representation. Here $X$ is the Borel torus over $BC_2$, and $L$ comes from $\sigma$. Each circle with inversion, based at a fixed point, is the representation sphere $S^\sigma$. Equivariantly and stably its version with a disjoint basepoint splits as $S^0\vee S^\sigma$, by the fixed section and collapse to a point. Smash three times, then take the twisted Borel construction. This gives

```math
 X^L\simeq_{\rm st}\bigvee_{k=1}^4
 \binom{3}{k-1}\,U_k,\qquad
 U_k=(BC_2)^{k\sigma}=\mathbb {RP}^{\infty}/\mathbb {RP}^{k-1}.
 \tag{9}
```

The Thom identification follows already in finite projective spaces by writing a line in a sum of two Euclidean spaces as its projected line and a linear map from that line into the other summand. The splitting is by actual stable maps, so the natural cohomology filtration splits as well.

Here the four rows are in degrees $2,3,4,6$ on $U_k$. Work with reduced cohomology. Above and including $k$ the mod-two generators map to $t^i$ in $\mathbb {RP}^\infty$ and $\mathrm{Sq}^j t^i=\binom ij t^{i+j}$. The integral cellular boundary in dimension $`i>k`$ is $1+(-1)^i$. Hence the following checks use (4).

* In degree two $U_1$ loses its $C_2$ by $\mathrm{Sq}^2\rho$, and $U_2$ retains at most the even integers. All even integers lift. In the cofiber sequence $\mathbb {RP}^1\to\mathbb {RP}^\infty\to U_2$, pull a generator back from $\Sigma\mathbb {RP}^1=S^2$ along the connecting map. It has leading degree two by the attaching degree.
* In degree three any KC class dies by $\mathrm{Sq}^2 t^3=t^5$.
* The CF class $t^4$ is hit from $t^2$ for $k=1,2$. For $k=3,4$ there is no such source and $\mathrm{Sq}^2 t^4=0$. All earlier possible sources are absent.
* In degree six the integral $C_2$ is hit by $\beta\mathrm{Sq}^2 t^3=\beta t^5$ for $k\le3$. Here $t^3$ is on the CF coefficient row in the previous total degree. For $k=4$ all sources are absent.

It remains to distinguish $C_4$ from $C_2^2$ on $U_4$. The source starts in dimension four, so only the upper two stages matter. The integral coordinate of a CF lift reduces to $\mathrm{Sq}^2 t^4=0$. Reduction on $`H^6(U_4;\mathbb Z)=C_2`$ is injective, so the double is zero by §1. Applying the multiplicities in (9) proves the stated answer. In particular the three chiral coordinates restrict to **even** primitive translation indices. The three copies of $U_3$ give independent CF bits, and $U_4$ gives one CF and one B bit. A point-group-only inversion calculation omits the six summands of types $`U_2,U_3`$ and the $U_4$ summand.

## Reproducible finite calculations and source checks

Run `OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1 python3 -I -B verify_all.py` with Python 3.9 or newer. The saved stdout is `verification_output.txt`. The columns KC, CF, B2, B4 and B3 give the multiplicities of the two binary layers followed by the orders 2, 4 and 3 in the bosonic layer. The separate chiral rank is `z`, with the torsion chiral bit noted in the glide section.

The verifier uses conventional fractional coordinates, with a conventional lattice period represented by 12. It includes the generator data, using [Hall's notation](https://doi.org/10.1107/S0567739481001228) and the [Lawrence Berkeley National Laboratory tabulation and matrix conventions](https://cci.lbl.gov/sginfo/hall_symbols.html). Origin conjugations do not change any result. Nos. 3–5 use the unique axis $c$, with B centering for No. 5. These are the steps justifying the computation.

1. Close the affine generators modulo the conventional translation subgroup $\Lambda=\mathbb Z^3$. This gives the finite action on the conventional torus, with centering translations included. Point stabilizers on this torus identify with actual point stabilizers on lifting a point, by the unique translation correction. The mean trace of the linear parts (weighted by the determinant in the glide case) is $z$. The program checks the group size and properness.
2. For a nonidentity linear part $A$ solve $(I-A)x=t$ modulo $\Lambda$. The primitive kernel direction $v$ has an entry of absolute value one in every case, checked by constructing it. Set that coordinate to zero and solve the remaining two-variable congruence. For any nonsingular two-row minor of determinant $d$, integer offsets modulo $|d|$ in both equations suffice by the adjugate formula. Test the third equation and discard duplicates. The identical two-variable procedure finds **all** intersections of nonparallel lines. The number of nonidentity elements fixing a generic point of a line is its multiplicity, hence one less than its order. At an intersection, the multiset of orders of full axes in the cover identifies the stabilizer. The orbit–stabilizer check uses that each nonidentity rotation belongs to just one axis at the point. Connected components downstairs are obtained by joining intersecting lines and lines related by generators. At 3, a component has an endpoint exactly when there is a noncyclic vertex other than $T$ on it. As a separate check for each of the 85 affine actions, all computed axis representatives and vertices lie on the grid of denominator 24. The verifier tests all $24^3$ points by direct substitution into the affine congruences and compares stabilizer multiplicities with those from the computed lines. The completeness argument uses exact minors, so the grid is only a cross-check.
3. The character calculation for $b$ avoids triangulating $M$. In degree one the quotient map identifies $H^1(M;\mathbb F_2)$ with characters of $\Gamma$ zero on stabilizers. Indeed, in the cell model a character trivial on vertex groups descends to a cocycle on ordinary edges, with the ordinary face relations, by choosing paths to the vertices. Conversely a descended cocycle has those properties. The even stronger condition in $b$ says that its pullback is a coboundary on the even graph. Equivalently the full inverse image of $S_2$ in $\mathbb R^3$ admits a locally constant function $f$ with

```math
 f(gp)=f(p)+\chi(g).
```

For the forward direction integrate the lifted cocycle on the contractible cover and subtract the pulled-back primitive on the graph. Conversely this condition kills the even stabilizers, and odd ones map trivially anyway. Lifting edge paths then gives zero on every cycle of the graph. This proves the equivalence also when $S_2$ is empty.
4. Write the character as three translation bits and one value for each chosen affine lift of a finite quotient element. Translation invariance under conjugation and the equations for multiplication on the right by each generator, with the integral carry in the translation part, are sufficient by iteration along words. Inverses follow by the same equations read backwards. Give $f$ one value per chosen lift of a torus line. Impose vanishing of $\chi$ on a period of the line, compatibility at intersections, and the displayed equivariance for each generator, including lattice offsets. Differences along a lifted line do not affect $f$. The freedom with $\chi=0$ is one bit per component downstairs. Subtracting this dimension from the binary nullity yields $b$.
5. The program enumerates the constrained part of (1), checks the layer sizes, and counts the elements killed by $1,2,4,8$. The successive base-two log differences give the numbers of cyclic factors with exponent at least $2,4,8$, respectively. This determines the whole abelian 2-group of exponent dividing eight. It checks the free and odd ranks separately. Its negative control substitutes $C_2^3$ for $C_8$ in No. 210, preserving the total size. The inversion check tests the incidence and square computations in (9). The code verifies finite calculations, not the topology lemmas or the physical assumption.

### Cross-checks and discrepancies

I compared with the [v1 HTML Tables I and II](https://arxiv.org/html/2512.25069v1) using the layer columns separately. Of the 65 proper groups, No. 210 has no completed row. Among the other 64 I find two layer disagreements, Nos. 17 and 75. No. 22 has an additional arithmetic issue in the total column. The four graded factors for No. 2 agree with the source, including its chiral rank, and (9) resolves the extension.

* **No. 17.** The table gives one KC bit. My answer has three. In units of conventional lattice periods take the half-turn about $x$ and the screw $(-x,-y,z+1/2)$. In the torus the half-turn fixes lines at $`y,z\in\{0,1/2\}`$, paired by the screw at each $y$. The product fixes lines at $`x\in\{0,1/2\}, z\in\{1/4,3/4\}`$, paired at each $x$. They are disjoint. Thus there are four order-two circles. Even without the character computation, the four independent meridional KC inputs have exactly one bulk obstruction by (7), giving **at least three** KC bits. There are no extra ones since killing all stabilizers kills the two half-turn cosets, and the different parallel lifts kill the three lattice characters. This gives order $2048$ versus $512$ in the source.
* **No. 75.** The source gives two CF bits. The two order-four circles and one order-two circle supply three. Independently $\Gamma=p4\times\mathbb Z$, so the stable splitting of $S^1_+$ exhibits the 2D wallpaper theory as a direct summand of the 3D theory. [Ren et al., Table I](https://doi.org/10.1103/PhysRevB.110.235117) give three CF bits and finite group $`C_2\oplus C_8^3`$ for $p4$, already of order $1024$ versus $512$ in the 3D table. The analogous $p2$ summand also agrees with the No. 3 result. These product checks explain some overlap with existing work. The graph proof also works in the absence of a product direction.
* **No. 22.** The displayed layer orders multiply to $2\cdot 2^8=512$, which agrees with (1). The printed total is $1024$.
* **No. 210.** With F translations use generators $(x,y,z)\mapsto(-y,x,z)+(1,1,1)/4$, $(x,y,z)\mapsto(x,-y,-z)$ and $(x,y,z)\mapsto(z,x,y)$. There are two $T$ and two $D_3$ vertex orbits. The even components are a circle of the first kind and a component meeting $T$. There is no 3-circle. The verifier finds $b=0$. Formula (1) therefore reads $`\{(x,v)\in C_8\oplus C_2:x=v\bmod 2\}`$. The generator $(1,1)$ has double $(2,0)$ and fourth multiple $(4,0)$. This resolves the extensions as well as the missing layer counts in this model.

The [3D paper, discussion](https://arxiv.org/abs/2512.25069) lists stacking as future work. [Zhang et al., §III.A](https://arxiv.org/abs/2204.13558) treat the point inversion and its square convention, without the translation calculation (9). The [lower-dimensional stacking paper](https://arxiv.org/abs/2310.19058) treats up to two space dimensions. [Brumfiel–Morgan](https://arxiv.org/abs/1803.08147) also give a general cochain product for dual 4D spin bordism. The contribution here is the evaluated space-group result, its geometric identification of the carries, and the specific comparison above. I make no claim of priority over all literature or of having checked additional proposals beyond the supplied statement and sources.

## A finite prescription with orientation reversal

Here are more general extension tests and a way to determine any remaining carries in (3). This part is an algorithm, without a numerical claim for the 144 unevaluated groups.

Use reduced classes on the Thom space $Y=X^L$, and denote its mod-two Thom class by $U$. Write $`F_{\rm KC},F_{\rm CF},F_{\rm B}`$ for the successive subgroups after setting earlier labels to zero. Two useful tests that require no choice of a cochain multiplication formula are

```math
\begin{split}
 2\widetilde a\bmod F_{\rm B}
   &\ \text{has CF label }\ \mathrm{Sq}^1(Ua)=U(\mathrm{Sq}^1a+s a),\\
 [2\widetilde c]\in F_{\rm B}/2F_{\rm B}
   &\ = [d],\qquad \rho d=\mathrm{Sq}^2(Uc)=U(\mathrm{Sq}^2c+s\,\mathrm{Sq}^1c).
\end{split}
```

Here $a$ is a surviving KC label, $\widetilde a\in F_{\rm KC}$ a lift, $c$ a CF representative of a surviving class, and $\widetilde c\in F_{\rm CF}$ a lift. Project to the actual graded quotient in each formula. The integral $d$ is in $\widetilde H^6(Y;\mathbb Z)$. It exists for a CF lift and any two choices differ by twice an integral class. These statements follow by choosing representatives in the successive connective covers, applying §1, then mapping back, using the Thom identities and Cartan. In particular the second test gives **all** extensions internal to $F_{\rm CF}$. For an elementary abelian quotient $V$ of an abelian group by $B$, the map $v\mapsto 2\widetilde v\bmod 2B$ determines the extension. Indeed take one lift of each basis vector and impose the indicated doubling relations, changing lifts to absorb differences in $2B$. The first test alone can miss a KC double landing directly in B.

For completeness, the following finite procedure gives such deeper relations too. Its purpose is to replace any unspecified search over physical deformations by ordinary cell calculations of bounded dimension, albeit with no useful complexity bound.

1. Use the finite 7-skeleton of a finite-type model of $X$ and take its Thom space $Y_0$ of dimension eight. A model is the Borel construction for the **affine** action of the finite quotient $Q=\Gamma/\Lambda$ on the torus of a normal translation lattice $\Lambda$, using the bar construction for $EQ$. Indeed this is the quotient of $EQ\times\mathbb R^3$ by the free $\Gamma$-action. Use an invariant subdivision of the torus and the determinant sign on the fiber interval of the line, collapsing its endpoints. These constructions are finite in each relevant dimension. Higher cells cannot affect maps or homotopies into the 6-type representing (3). When $s=0$ one may drop the $S^1$ summand of $\Sigma X_+$ stably since it maps trivially, using $\Sigma X$ for connected based $X$. Thus $\widetilde H^1(Y_0;\mathbb Z)=0$ in both cases, by Thom isomorphism in the nontrivial case.
2. Use [Bott periodicity](https://arxiv.org/abs/0901.2686), in the convention $\Omega^6(\mathbb Z\times BO)=Sp/U$. The comparison in §1 gives a map from this space to the representing space of $\Sigma E$ inducing isomorphisms through dimension eight. In dimensions 7 and 8 both sides have zero homotopy groups. Thus based maps from $Y_0$ into $Sp/U$, added by block sum, compute (3) with its skeletal filtration. For clarity, the comparison induces an equivalence on 8-types, sufficient for the dimension-eight domain. The coefficient groups to use in dimensions $2,3,4,6$ are $`\mathbb Z,C_2,C_2,\mathbb Z`$, with all others through 8 zero. Finite $Sp(N)/U(N)$, $N\ge12$, suffices, also for testing homotopies. This follows from the sphere quotients for stabilization of both classical groups and their fibration sequence. Stabilize further for sums.
3. The cell operation needed is to classify an attaching sphere in those groups and fill it if zero. Here are explicit termination details for one implementation in principle. For degree two use $Sp(1)/U(1)=S^2$ included into the stable space, a generator by the boundary to $\pi_1 U$. For degrees three and four precompose by the Hopf map and its stable square, respectively. These generate since the stable Hopf element and its square act on the $KO$ unit as the nonzero $\eta,\eta^2$. For degree six the boundary to $\pi_5 U=\mathbb Z$ identifies $\pi_6(Sp/U)$ with $2\mathbb Z$, by $`\pi_6 Sp=0,\ \pi_5 Sp=C_2,\ \pi_5(Sp/U)=0`$. Take twice the complex Bott clutching map on $S^5$, fill in $Sp$, and project the disk modulo its boundary. The Bott map can be taken as exterior multiplication by a unit $v\in\mathbb C^3$ minus its adjoint on $\Lambda^{\rm even}\mathbb C^3\to\Lambda^{\rm odd}\mathbb C^3$, normalized at a basepoint. These are the standard Clifford descriptions of the Bott generators. To classify a sphere, dovetail searches for a homotopy to each candidate multiple. Exactly one class will match. For example use triangulated compact semialgebraic targets and relative simplicial approximation, or enumerate semialgebraic homotopies over the real algebraic numbers testing continuity, endpoints and image by real closed field decision. Such a search succeeds when a homotopy exists by triangulation and relative approximation (one may use collars to keep the prescribed boundary maps). This also finds the null fillings. No numerical test for equality of homotopy classes is used.
4. Given a leading integral class in $\widetilde H^2(Y_0;\mathbb Z)$, choose one cellular cocycle and build on the 2-skeleton by its sphere degrees. Extension over the 3-cells is precisely the cocycle condition. At each subsequent nonzero coefficient $\pi_j$, after the lower skeleton is fixed and an extension over the $j$-cells is chosen, record on every $(j+1)$-cell the class of its attaching sphere. Varying the $j$-cell fillings by a cochain changes that list by the cellular coboundary, with consistent orientation conventions. Solve for zero. If solvable, continue one branch for each element of $`\widetilde H^j(Y_0;\pi_j)`$ added to one solution. This suffices because coboundary changes come from homotopies on the previous skeleton and homotopy extension transports the remaining choices. This is the elementary cellular obstruction construction, with no local action since the target is simply connected. The lists for $j=3,4$ are finite. The list for $j=6$ is finite too, since $H^5(X;\mathbb Z_s)$ is killed by $|Q|$ by transfer to the torus. Thus one obtains a finite, possibly redundant list for each fixed leading class.
5. Equality of two candidates uses the identical relative calculation on a cylinder with prescribed ends and fixed basepoint line. At step $j$ the choice group is now $`\widetilde H^{j-1}(Y_0;\pi_j)`$. In degree two this is zero by step 1. In degrees three and four it is finite. In degree six only solvability matters since all higher obstruction groups on the cylinder have zero coefficient. Thus this too terminates. To identify the filtration, repeat the equality-to-zero test on skeleta of dimensions $2,3,4$, using a one-vertex base model when appropriate. Equivalently take the images of maps constant on the respective skeleta. The kernel tests use the same vanishing of $H^1$, unchanged on skeleta of dimension at least two.
6. For the free chiral part one need only test leading classes modulo $4|Q|$ times $\widetilde H^2(Y_0;\mathbb Z)$. In fact the obstruction to lifting the first Postnikov stage takes values in $[Y_0,\Sigma^2 P]$, filtered by subquotients of mod-two groups in degrees 4 and 5 and integral cohomology in degree 7. The latter is $H^6(X;\mathbb Z_s)$, killed by $|Q|$, which explains the extra base skeleton in step 1. The obstruction is a homomorphism, so this multiple always lifts. Take an integral basis of the image modulo its torsion, choose lifts and split them off. All remaining leading classes are torsion and hence a finite list. Deduplicate the lists from step 4 with step 5. For each cyclic basis label in each successive finite quotient take a lift, form its order-fold block sum and match it by step 5 to a combination of the deeper basis lifts. These are all the carry relations. They present the group because successive reduction gives at most the product of the graded orders in normal forms, and the lifts already generate. In particular this procedure does not infer splitting from a zero adjacent carry.

This construction uses the bordism model (3) throughout. The supplied verifier evaluates the graph, glide and inversion formulas. It does not implement the general homotopy searches.
