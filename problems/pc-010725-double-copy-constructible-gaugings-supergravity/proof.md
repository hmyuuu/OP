# Two commuting twists from a filtered embedding tensor

**PC-10725 · Partial Result**

## 1. Result and scope

Consider classical, two-derivative, four-dimensional maximal supergravity with a Lagrangian gauging. The gauge group is considered at the Lie algebra level. Include both electric and magnetic entries of its embedding tensor. The gauge algebra below means its image in the duality algebra. Work locally in field space, at finite distance, without imposing a string charge lattice. Use tree amplitudes about a Poincaré invariant vacuum. Equivalence allows a simultaneous duality transformation of fields, couplings and vacuum, and a change of symplectic coordinates with the corresponding transformation of external states.

I give a **necessary and sufficient flat-vacuum test** in a sector admitting a projected tree double copy. It includes a rank-two branch distinct from single-circle Cremmer–Scherk–Schwarz (CSS) reduction. The test takes the undressed embedding tensor as input. It allows axions, noncompact twists and a possible extra flux in that input. It does not require a vacuum or a higher-dimensional origin to be supplied.

Use the real split $E_7$ grading defined in section 3, or a duality conjugate. The vector space $V=\mathbf{56}$ has grades $-2,\ldots,2$. Write $K=V_{-2}$, $S=V_{-1}$, and $k_1,k_2$ for a basis of $K$. A tensor $X:V\to\mathfrak e_{7(7)}$ has degree $d$ if $X(V_j)\subset\mathfrak g_{j+d}$. Assume

$$
                  X\in \mathbf{912}_{\ge 2}.
$$

This is a 108-dimensional **linear** sector before the quadratic constraints. There are only degrees 2 and 3. Write

$$
 X_2(k_i)=F_i+M_i\in\mathfrak{gl}(K)\oplus\mathfrak{so}(5,5),
 \qquad f=F_1k_2,\qquad \xi=X_3(k_1)k_2\in S .
$$

Here subscripts 2 and 3 on $X$ indicate degree. The same letter $M_i$ denotes the action in any indicated representation.

**Theorem.** Within this sector a consistent Minkowski gauging exists for the given tensor precisely when

1. $f=0$ and $[M_1,M_2]=0$.
2. The pair is simultaneously conjugate into $\mathfrak{so}(5)\oplus\mathfrak{so}(5)$ by the connected split group.
3. $\xi\in M_1 S+M_2 S$.

In condition 2 one can equivalently solve $M_i^T H+H M_i=0$ on the real ten-vector space for a common positive definite symmetric $H$. The combined test is independent of the choice of basis of the section. It can be performed by linear algebra and positive-definite feasibility once the grading is given. For an already consistent input the commutator test follows once $f=0$. Even if only the linear constraint is assumed initially, passing the tests gives a consistent gauging. Zero gives the ungauged limit.

Every such vacuum has a representative with $X_3=0$, compact commuting $M_i$, and scalars at the origin. Sections 5–8 give the embedding, an electric frame, the Lie algebra, the full mass and spin rule, and a double copy of the entire tree S-matrix. The latter is a **projected, momentum-matched double copy**. It uses ordinary six-dimensional gauge-theory trees, equivalently two four-dimensional adjoint gauge theories with auxiliary modes, and a specified neutral sector of their product. The gravity spectrum has 256 one-particle polarizations. Section 7 also gives a pair of finite-rank four-dimensional theories at each bounded multiplicity.

The main algebraic identity is, in the normalization below,

$$
  672\,{\cal V}(0)=14\sum_i\|\operatorname{sym}M_i\|_{56}^2
                       +126\,|f|^2+\|X_3\|^2 .                 \tag{1}
$$

The use of a filtration is essential. Scalar dressing can change the upper degree. Discarding it at the start misses the obstruction in condition 3.

## 2. Inputs and relation to prior work

I use the following external results with the stated content. Overall gauge coupling is included in $X$. All amplitudes have their momentum delta functions and common coupling powers stripped. Restore the four-dimensional gravitational coupling by the usual normalization of the Einstein term.

* The four-dimensional embedding-tensor formalism, in particular [arXiv:0705.2101, §§2,4](https://arxiv.org/abs/0705.2101), eqs. (2.11)–(2.19) and (4.49), supplies the 912 constraint, equivariance, mutual locality, scalar coset and potential. In column conventions equivariance reads $[X(v),X(w)]=X(X(v)w)$. The tensor transforms by $g\cdot X(v)=g X(g^{-1}v)g^{-1}$. At a point $g\,SU(8)$ use $g^{-1}\cdot X$ at the origin. I use the usual local equivalence under simultaneous duality and the doubled electric–magnetic formulation.
* I use the split $SL(8)$ realization of the fundamental and Lie algebra, ordinary Iwasawa decomposition and the standard spin representations of $\mathrm{Spin}(5,5)$. Explicit real matrices and the relevant branching are given below. Discrete centers are immaterial for the Lie algebra. Spin covers are understood for fermions.
* The exceptional field theory (ExFT) inputs are the section constraint and generalized Lie derivative of [arXiv:1312.4542, §2](https://arxiv.org/abs/1312.4542) and the consistent generalized Scherk–Schwarz reduction of [arXiv:1410.8145, §3](https://arxiv.org/abs/1410.8145). Specifically a section-compatible frame of constant generalized flux with vanishing density gauging gives the corresponding maximal gauged theory. On an ordinary two-coordinate section with the other internal derivatives zero, the parent is ungauged maximal six-dimensional supergravity, with six-dimensional dualities acting on doubled field strengths. This is the ordinary toroidal oxidation dictionary, also seen by first reducing the eleven-dimensional section on five spectator directions. The six-dimensional field representations and duality of the equations are as in [arXiv:0712.4277, §2](https://arxiv.org/abs/0712.4277). I use the classical equations including their supersymmetric completion. No off-shell action for independent chiral tensors is assumed.
* The amplitude input is the massless field-theory tree Kawai–Lewellen–Tye (KLT) and color-kinematics identities for two $(1,1)$ super Yang–Mills (SYM) factors giving $(2,2)$ supergravity in six dimensions, for all components and multiplicities, with the graded tensor product on states. Equivalently use the tree-level type-II / open-string relation at leading order reduced to six dimensions. See [arXiv:1805.11111, §6.1](https://arxiv.org/abs/1805.11111), [arXiv:1510.08846](https://arxiv.org/abs/1510.08846) and [arXiv:1909.01358](https://arxiv.org/abs/1909.01358). Only the massless tree result, including its rational continuation and factorization, is imported. A local choice of numerators in the reduced theory is unnecessary.

Prior work includes the explicit CSS and non-Abelian orbifold constructions and the restrictions on their products in [arXiv:1812.10434, §4](https://arxiv.org/abs/1812.10434), the R-charge sum on the worldsheet and the distinction from momentum-space products in [arXiv:2301.11227, §5](https://arxiv.org/abs/2301.11227), and the Kaluza–Klein (KK) subsector argument for $\mathcal N=6$ in [arXiv:2608.04080, §8](https://arxiv.org/abs/2608.04080). Rank-two Abelian unbroken algebras with nilpotent extensions already occur in the contraction literature, e.g. the table in [arXiv:1903.11619, §2](https://arxiv.org/abs/1903.11619). Neither those groups nor the idea of R-symmetry reduction is claimed as new. The result proposed here combines a converse over a filtered embedding-tensor sector, including the removable-flux test, with a two-component momentum prescription that works through degeneracies. It does not identify every contraction in that table by group name.

## 3. Grading and reconstruction

Use $V=\Lambda^2\mathbb R^8\oplus(\Lambda^2\mathbb R^8)^*$ in increasing pair bases. Take the standard Euclidean metric at the origin and $\Omega((p,q),(p',q'))=p\cdot q'-q\cdot p'$. Act by $\mathfrak{sl}_8$ on the first summand and contragrediently on the second. A basis four-form $I$ acts in the upper right block by its antisymmetric coefficients on two ordered pairs and in the lower left by the complementary four-form with Hodge sign. Pair indices are increasing, so nonzero coefficients are $\pm1$. Together these give the 133 matrices. Use the diagonal generator

$$
         D=(1,1,0,0,0,0,-1,-1)
$$

on the eight. On $V$ take sums of two entries and their negatives. On matrices use row grade minus column grade. With indices starting at zero, $k_1=e^{67}$ in the upper 28, $k_2=e_{01}$ in the lower. The spaces in increasing grade are

| grade | $-2$ | $-1$ | $0$ | $1$ | $2$ |
|---|---|---|---|---|---|
| $V$ | $K$ | $S$ | $B$ | $S^*$ | $K^*$ |
| dimension | 2 | 16 | 20 | 16 | 2 |
| $\mathfrak g$ dimension | 10 | 32 | 49 | 32 | 10 |

Here $\mathfrak g_0=\mathfrak{gl}(K)\oplus\mathfrak{so}(W,\eta)$, $W=\mathbb R^{5,5}$. The second ideal is the kernel on $K$. $S$ is a chiral real spinor and $B$ consists of two copies $b_i W$. Fix normalizations by

$$
\begin{aligned}
 \Omega(b_i u,b_j v)&=\epsilon_{ij}\eta(u,v),\quad \epsilon_{12}=1,\\
 N(a)k_i&=a_i\in S,\qquad N(a)\in\mathfrak g_1,\\
 Z(z)k_i&=\epsilon_{ij} b_j z,\qquad Z(z)\in\mathfrak g_2 .
\end{aligned}                                                    \tag{2}
$$

Repeated $j$ in the last line is summed. $F\in\mathfrak{gl}(K)$ acts by $(\mathrm{tr}F)/4$ on $S$ and by $-F^T+(\mathrm{tr}F)I/2$ on the $b$ index. Indeed the central identity on $K$ is $-D/2$, the traceless part acts trivially on $S$, and on $B$ its action follows from (2).

Here are details to reproduce the normalizations. In positive degree the elementary off-diagonal $SL(8)$ generators and individual four-forms are mutually Frobenius orthogonal and each has squared norm 12. In degree one their restrictions to the two $K$ columns run through the 32 single matrix units up to sign. In degree two each has one entry in each column. The ten outputs on $k_1$ and the ten on $k_2$ are disjoint signed orthonormal bases of the two halves of $B$. Set $\eta(z,w)=\Omega(Z(z)k_1,Z(w)k_2)$. This pairs those ten generators in five signed hyperbolic pairs. Thus (2) fixes Euclidean isometries on the $b_i$ and

$$
 \|N(a)\|^2=12\sum_i|a_i|^2,\qquad \|Z(z)\|^2=12|z|^2.
$$

The grade-zero kernel on $K$ preserves $\eta$ and acts on $W$ by the split $D_5$ vector representation. One can see the branching by taking the roots of degree zero in the above matrices. The two roots interchanging the $K$ basis give $A_1$, the other 40 form $D_5$, and the remaining Cartan direction is $D$. The 16 grade $-1$ weights form the half-spin orbit. For $M\in\mathfrak{so}(W)$,

$$
 \|M_S\|^2=2\|M_W\|^2,\qquad \|M\|_{56}^2=6\|M_W\|^2.
$$

Indeed the spin weights have five half-integral signs with fixed parity, giving trace index $16/4=4$ per coordinate versus 2 on the vector. Invariance extends the trace ratio from the Cartan, and the origin Cartan involution is negative transpose. There are two spin and two vector copies. The two degree-zero ideals are orthogonal for both trace and Frobenius pairings.

The linear constraint can be imposed by

$$
 \sum_{\rm cyclic}\Omega(X(x)y,z)=0,\qquad
 \mathrm{tr}\big(x\mapsto X(x)y\big)=0 .                        \tag{3}
$$

For clarity, $56\otimes133=56+912+6480$. Trace eliminates the 56 (the contraction is nonzero), and total symmetrization eliminates the 6480. The latter map is nonzero on the product of highest vectors, since it multiplies a nonzero linear form by a nonzero quadratic. Both vanish on the 912 by the embedding-tensor constraint.

Apply (3) separately in each degree. For degree two use $(K,K,K^*)$ to get $F_i k_j=\epsilon_{ij} f$. For $(k_i,s,S^*)$ get $X_2(s)k_i=-X_2(k_i)s$. For $(k_i,b_i u,b_j v)$, $i\ne j$, use $\Omega(Z(z)k_i,b_l v)=-\delta_{il}\eta(z,v)$. Writing $f=f_1 k_1+f_2 k_2$, the unique possible completion is

$$
\begin{aligned}
 X_2(s)&=N\big(( -M_i s-(\mathrm{tr}F_i)s/4 )_{i=1,2}\big),\\
 X_2(b_1u+b_2v)&=Z\big(M_2u-M_1v+(f_1u+f_2v)/2\big).
\end{aligned}                                                     \tag{4}
$$

There is no support on positive input grades. The cyclic equations with two $K$'s and $S^*$ in degree three force $X_3(k_i) k_j=\epsilon_{ij}\xi$. Once these two matrices are known, $(k_i,s,B)$ fixes $X_3(s)$ by nondegeneracy of (2). No other slots are possible. In degree four only $K\to\mathfrak g_2$ is possible and $(k_i,k_i,B)$ kills it. Higher degrees are empty.

For an exact finite dimension check, form columns $(x,A)$ for each basis input $x$ and each generator of degree $d+\mathrm{wt}(x)$. For each entry $A_{ij}$ add $\mathrm{sign}(i)A_{ij}$ to the equation indexed by the sorted triple $(x,j,\mathrm{dual}(i))$, with sign positive on the upper half. Also add $A_{ij}$ to the trace row $j$ when $i=x$. This computes (3) as polynomial coefficients, including repeated indices. Rational elimination gives

| degree | columns | rank | nullity |
|---|---:|---:|---:|
| 2 | 810 | 718 | 92 |
| 3 | 224 | 208 | 16 |
| 4 | 20 | 20 | 0 |

The accompanying verifier performs this elimination from the matrices. In particular no dimension assumption is needed for uniqueness in (4) or for the necessity argument.

## 4. Positivity and the inverse test

Norms without further specification are Frobenius norms in the displayed origin bases, summed also over the input of $X$. The potential formula at the origin is

$$
        672{\cal V}=\sum_{x\text{ basis of }V}
         \left(\|X(x)\|_{56}^2+7\,\mathrm{Tr}_{56} X(x)^2\right).
$$

Different degrees are orthogonal in the first term. In the trace term all output grades are nonnegative, so only $X_2(K)$ contributes. For the $M$ part of (4) the squared norm is

$$
 \sum_i \big(\|M_i\|_{56}^2+12\|M_{i,S}\|^2+12\|M_{i,W}\|^2\big)
                  =7\sum_i\|M_i\|_{56}^2.
$$

Mixed terms with $F$ vanish because the $M$'s are traceless in both representations and the ideals are orthogonal. For the $F$ part take $f=k_1$ by orthogonal covariance and scaling. Then $F_1=E_{12}$, $F_2=-E_{11}$ on $K$. In the 56 their squared norms are 12 and 9, and their traces of squares are 0 and 9, by the actions in section 3 and the dual actions. The spin-input term adds $12\cdot16/16=12$ and the $B$-input term adds $12\cdot10/4=30$ to the squared norm. Thus $21+12+30+7\cdot9=126$. Finally $\|M\|^2+\mathrm{Tr}\,M^2=2\|\operatorname{sym}M\|^2$, proving (1).

Choose positive roots such that the positive-grade spaces belong to the positive nilpotent algebra. Iwasawa decomposition gives representatives of **all** scalar points in the parabolic with Lie algebra $\mathfrak g_{\ge0}$. Indeed its product with the maximal compact covers the group. Any inverse dressing by these representatives preserves the filtration. Consequently the potential is everywhere nonnegative for a consistent input, a finite zero is stationary, and the grading dilation even forces any finite stationary point to have zero potential. For the latter statement vary the inverse dressing by left multiplication by $\exp(tD)$. The two nonnegative summands of degrees 2 and 3 scale as $\exp(4t)$ and $\exp(6t)$.

The degree-zero group acts invertibly on the two twist slots and by common split conjugation on their values, preserving the separation of $F$ and $M$. A positive-grade transformation leaves degree two unchanged. Thus a zero requires $f=0$ before dressing and simultaneous compactifiability of the $M_i$. Equivariance for $k_1,k_2$ then gives their commutation, since $X(k_1)k_2$ has no degree $-2$ part and its possible $S$ part cannot contribute to the grade-zero image.

For the metric version of condition 2, necessity follows by pulling back the Euclidean metric. Conversely $H^{-1}\eta$ is self-adjoint for $H$, invertible, and commutes with each $M_i$. Its positive and negative spectral subspaces give a preserved pair of maximal definite planes. Choose oriented $\eta$-orthonormal bases on them, adjusting both signs as needed to be in the identity component. This realizes simultaneous compact conjugation, which lifts to the spin group.

When $f=0$, a change by $\exp N(a)$ changes $\xi$ by exactly

$$
                         -M_1 a_2 + M_2 a_1.                   \tag{5}
$$

Indeed differentiate the tensor action at $k_1$ and apply it to $k_2$. The commutator gives the first term, and $-X_2(a_1)k_2$ the second. Higher powers and $\mathfrak g_2$ changes vanish by absence of degree four and above. The image in (5) transforms covariantly under the Levi group, including the invertible change of the $K$ basis. Equivalently use nilpotent change first and Levi change last. By injectivity in degree three, condition 3 is precisely what permits complete removal of $X_3$. In a compact frame the obstruction is the projection to the joint invariant spinors, since the orthogonal complement of the sum of the two images is the common kernel. For example a nonzero pure degree-three tensor cannot be cured by a finite scalar change. The verifier also tests a consistent example of this obstruction.

This proves necessity. For sufficiency solve (5) with target $-\xi$, conjugate the pair into the compact group, and use the pure completion (4) with $F=0$. Equation (1) gives zero. Section 5 proves consistency, so stationarity follows. In particular, there are no tachyonic directions at the classical level. Choosing a different zero only changes the compact representative used in the following formulas.

## 5. Identifying the gauging and the frame

Start at a compact representative and use the generalized vector frame with columns

$$
                 E(y)=\exp(y^1 M_1+y^2 M_2)
$$

in the 56, with unit density. Choose derivatives only along the two $K$ coordinates. The symplectic singlet and adjoint section constraints vanish since two such dual derivatives have total grade 4, absent in both representations. This section is geometric up to duality. For example in the $SL(8)$ labeling a Weyl reflection in the four-form root with indices $\{0,1,2,6\}$ fixes the upper $67$ weight and sends the lower $01$ to upper $26$, so the two share index 6 in an ordinary eleven-dimensional section. Toroidal reduction on the five spectator directions gives the split $D_5$ duality group of the Levi factor above.

Here is the generalized flux calculation to fix normalization and any projection ambiguity. On columns use the generalized derivative

$$
 {\cal L}_U V= U\cdot\partial V-12 P_{\rm adj}(\partial U)V
                          +\lambda(\partial\cdot U)V ,
 \quad(\partial U)^m{}_n=\partial_n U^m ,
$$

where $P_{\rm adj}$ is the trace-orthogonal projector in $\mathrm{End}(V)$. Divergence vanishes because $E$ fixes the $K$ rows. The derivative in frame indices is constant because $M_i$ commute and the derivative covectors are invariant. Therefore

$$
 E^{-1}{\cal L}_{Ex}(Ev)=X(x)v,\qquad
 X(x)=\sum_i x^{k_i}M_i
      -12P_{\rm adj}\Big(\sum_i (M_i x)\otimes k^i\Big) .       \tag{6}
$$

The $k^i$ are the coordinate duals. This convention defines the sign of $X$, or equivalently the sign of both twists. On $K$ the projection term is zero. For a spin input the projection onto the orthogonal grade-one generators gives the two columns $-M_i s$. For $b_1u+b_2v$, contraction with $Z(z)$ gives the coefficient $-\langle z,M_1v-M_2u\rangle$ after the factor $-12$. Here transpose interchanges opposite grades, so projecting with the trace form on a homogeneous matrix uses the Frobenius dual in the same grade. No higher input contributes. This is exactly (4). The constant frame algebra and vanishing divergence give the reduction with no trombone term. The ExFT input in section 2 now supplies consistency and the identification of the interactions, including the duality constraints. It also explains why an on-shell six-dimensional symmetry is adequate. For commuting twists the calculation actually works even before imposing compactness.

An electric frame can be produced without a duality-orbit assumption. For $F=0$ the charge covectors of (4) lie in $K^\vee$, $S^\vee$ (coordinate duals), and the row space in $B^\vee$ of $L=(M_2,-M_1)$. The first two are mutually isotropic and orthogonal to the third in the inverse symplectic form. For the last,

$$
           L\,\Omega_B^{-1} L^T=0
$$

by $M_i\eta^{-1}=-\eta^{-1}M_i^T$ and commutation. Keep all 18 coordinate covectors and extend the rows in $B^\vee$ to a Lagrangian ten-plane by repeatedly taking a vector in the symplectic orthogonal outside the span. Complete the 28 covectors $e_i$ to a Darboux basis by solving $\langle e_i,d_j\rangle=\delta_{ij}$ and replacing $d_i$ by $d_i-\tfrac12\sum_j\langle d_i,d_j\rangle e_j$, using the inverse symplectic pairing. The new magnetic covectors pair to zero. In these coordinates only electric potentials gauge. Use the inverse of the transformations of section 4 to transport this construction back. This supplies a choice of frame, not a preferred electromagnetic polarization at the level of the S-matrix.

### Gauge algebra and a rank diagnostic

Let $r=\dim\operatorname{span}(M_1,M_2)$, and $d_U=\dim U-\dim(\ker M_{1,U}\cap\ker M_{2,U})$ for $U=S,W$, with the kernel taken on $U$. The grade-zero algebra is locally $\mathfrak u(1)^r$, the entire unbroken image. The broken generators have grades one and two, of dimensions $d_S,d_W$ by (4) and compactness. They form an ideal nilpotent of class at most two. No nonzero positive-grade element is skew at the origin, and no such component can be canceled by the grade-zero skew part. These observations establish the unbroken assertion. For irrational twists the immersed Abelian subgroup need not close to a compact torus. The counting concerns local generators and excludes spectator Maxwell gauge redundancies.

More precisely, the bracket of the grade-one **image** spans zero for $r\le1$, and the entire grade-two image for $r=2$. To see this, write the equivariant degree-one bracket as

$$
 [N(a),N(b)]=Z\big(c\,(\Gamma(a_1,b_2)-\Gamma(a_2,b_1))\big),
$$

where $\Gamma:\mathrm{Sym}^2 S\to W$ is the nonzero spinor bilinear and $c\ne0$ depends on normalization. This follows from the alternating $SL(2)$ contraction and the single vector in $16\otimes16=10_s+120_a+126_s$ over the complex numbers. Nonvanishing also follows directly from the bracket of the two grade-one matrix units $E_{02},E_{26}$ in $\mathfrak{sl}_8$. For rank one the columns are proportional with fixed ratio. For rank two, complexify under the compact pair and take a weight vector $w\in W$ of nonzero two-component charge $\lambda$. Its pairing with the bracket on $X_2(s),X_2(t)$ is proportional to

$$
 \det(\alpha,\beta)\,\langle w,\Gamma(s,t)\rangle,\qquad
         \alpha+\beta=-\lambda
$$

on joint weight vectors of charges $\alpha,\beta$. Choose a nonzero combination $T$ of the twists annihilated by $\lambda$. If $w$ annihilated the whole bracket, this equation and weight conservation would give $\langle w,\Gamma(Ts,t)\rangle=0$ for every $s,t$. This would force $\gamma(w)T_S=0$ by the nondegenerate spinor pairing.

For completeness this last product cannot vanish. A nonzero charged $w$ is null under the complex orthogonal form. Since $T$ is compact it also fixes the complex conjugate $\bar w$. If $w$ has components in both definite blocks, the pairing with $\bar w$ might vanish. Instead choose a weight $-\lambda$ partner $w'$ with $\eta(w,w')=1$, possible by nondegeneracy and weight conservation. Then $T$ vanishes on the hyperbolic plane they span and belongs to $\mathfrak{so}(8,\mathbb C)$ on its complement. In a Clifford model by exterior powers of a maximal isotropic five-plane containing $w$, multiplication by $w$ wedges one generator. On the half-spin space its kernel and quotient are the two eight-dimensional half-spins of the complement. The quotient action is faithful since the complex Lie algebra is simple and its action nontrivial. Thus $\gamma(w)T_S=0$ implies $T=0$, a contradiction. The annihilator is invariant and decomposes by charge, so it has no charged part. Closure bounds the bracket by the grade-two image, which is precisely the moving part of $W$. This proves the diagnostic even on charge-collision loci.

## 6. Masses, fields and charges

Use an orthonormal internal metric and absorb the common Einstein-frame scale into $M_i$. A torus vielbein just recombines the two slots. In the vacuum representative choose a common Cartan in the two compact spin groups. Denote the four real two-vectors by $q_1,q_2;q_3,q_4$, so the spinor weights of the two $\mathrm{Spin}(5)$'s evaluate to

$$
 P=\{\pm q_1,\pm q_2\},\qquad R=\{\pm q_3,\pm q_4\}.
$$

Use multisets, even for zero or coinciding weights. The corresponding vectors are

$$
 A=\{0,\pm q_1\pm q_2\},\qquad C=\{0,\pm q_3\pm q_4\}
$$

with independent signs. These follow from the traceless exterior square of each four. Equivalently, rotate the two planes of the first five with rates $q_1+q_2,q_1-q_2$, and similarly for the second. The $\mathbf{16}$ has charges $P+R$ and the $\mathbf{10}$ has $A\sqcup C$, where $+$ means all pairwise sums. In particular $d_S,d_W$ count the nonzero entries.

A six-dimensional field of weight $w$ has dependence $\exp(i w\cdot y)$. Its four-dimensional mass squared is $|w|^2$. This follows by substituting the dependence into the linearized equations in the flat parent. In the doubled tensor sector impose the parent self-duality before counting states. On a spinor the internal Dirac operator is $i\gamma^i w_i$ with spacelike internal gamma matrices. The sign convention is mostly plus. A surviving supersymmetry parameter must be annihilated by both internal derivatives, as follows from the internal gravitino variations with zero background strengths, and such a constant spinor does survive. Thus

$$
 \mathcal N=2\,\#\{a:q_a=0\}.
$$

The following table is also an algorithm for all spin-resolved masses. Entries $u,v$ are twice the spins of the two six-dimensional massless little-group factors. These data follow by branching the six-dimensional gravity multiplet or by multiplying the two SYM multiplets below.

| charges | $(u,v)$ |
|---|---|
| singleton zero | $(2,2)$ |
| $P,R$ respectively | $(2,1),(1,2)$ |
| $A,C$ respectively | $(2,0),(0,2)$ |
| $P+R$ | $(1,1)$ |
| $A+R,P+C$ respectively | $(1,0),(0,1)$ |
| $A+C$ | $(0,0)$ |

For $w\ne0$, restrict to diagonal $SU(2)$, giving twice-spins $|u-v|, |u-v|+2,\ldots,u+v$. For $w=0$ take twice-helicities $i+j$ with $i=-u,-u+2,\ldots,u$ and similarly for $j$. These are the stabilizers of a six-dimensional null momentum viewed in four dimensions. In particular there is one massless graviton, no massive spin two, $28-d_S-d_W$ massless vectors, and $45-2d_S-d_W+\mathrm{mult}_{A+C}(0)$ real massless scalars, counting polarizations of both charge signs. Only $r$ of the massless vectors gauge the unbroken image. Zero $q$ gives the usual 70 scalars. Collinear $q_a$ allow rotation to one circle, giving the CSS construction.

### Independent scalar check

Let $n_0=\mathrm{mult}_{A+C}(0)$. The Hessian of (1) has rank

$$
                           25-n_0+d_S .
$$

Indeed, at zero it is a sum of positive Gram forms of the first variations of its square terms. The Levi tangent splits into three metric variations on $K$, which only recombine skew matrices, and 25 symmetric noncompact directions $Y$ in $\mathfrak{so}(5,5)$. Their variation is $([Y,M_i])_i$, already symmetric. Its kernel is the joint invariant space in the tensor product of the two fives, of dimension $n_0$. The remaining coordinates can be represented by the 32 degree-one and ten degree-two generators, since these project isomorphically to their coset directions. Only (5) contributes, of rank $d_S$, independently of the Levi variation. Gauge invariance includes the $d_S+d_W$ broken directions in the nullspace. Removing these eaten scalars gives $70-(25-n_0+d_S)-(d_S+d_W)$, precisely the count derived from the little groups. In fact all Hessian zero directions integrate locally in this sector. Exponentiate first a nilpotent dressing in the kernel of (5) together with any degree-two generator, then a Levi transformation centralizing both twists together with a change of the $K$ basis. These operations keep the three squares zero and span the kernel at first order.

## 7. A projected tree double copy with matched momenta

### The factors

In each copy take six-dimensional $(1,1)$ SYM, for example with unitary color and adjoint matter. This is the reduction of ten-dimensional minimal SYM on four spectator directions. There is a vector, four real scalars and their fermions. In Cartan units for $SU(2)\times SU(2)$ R symmetry the one-particle weights $l=(l_+,l_-)$ are the nine points of $\{-1,0,1\}^2$. For the vector they are $(0,0)$ with little spins $(1,1)$, for the fermions $(\pm1,0),(0,\pm1)$ with $(1,0),(0,1)$, and for the scalars $(\pm1,\pm1)$ with $(0,0)$. Use $r'$ for the weight in the right copy. Define

$$
       L(l)=l_+q_1+l_-q_3,\qquad R'(r')=r'_+q_2+r'_-q_4 .
$$

The two like-chirality doublets from opposite copies together give the four of one compact $\mathrm{Spin}(5)$, and the other two the four of the other. For example combining the two $(1,0)$ fermions gives $(2,0)+(0,0)$ with charges $\pm q_1\pm q_2$, completing the charged weights of $A$ in the $(2,0)$ row. Multiplication of all rows gives exactly section 6. The assignment also follows by acting with the two sets of supercharges on a neutral highest-spin state. The two $SU(2)$'s of each chirality constitute a full-rank compact subgroup in that $\mathrm{Spin}(5)$, so every compact commuting pair can be treated this way. In particular no alignment of the four two-vectors is required.

For a purely four-dimensional version give each left field an additional additive label $b\in\operatorname{im}_{\mathbb Z} R'$ (integer span of its two columns), and each right field $a\in\operatorname{im}_{\mathbb Z} L$. Use these as actual subgroups of $\mathbb R^2$, identifying coincident vectors. Take finite-support sums of modes. Set

$$
      p_L=L(l)+b,\qquad p_R=R'(r')+a.                          \tag{7}
$$

Include the two internal gauge components in each copy. The complete interaction rule is to expand ten-dimensional

$$
 {\rm tr}\big(-\tfrac14 F_{AB}F^{AB}
               +\tfrac i2\bar\Psi\Gamma^A D_A\Psi\big),
\quad D_A=\partial_A+g_{\rm YM}[A_A,\ \cdot\ ],\quad
 F_{AB}=\partial_A A_B-\partial_B A_A+g_{\rm YM}[A_A,A_B],
$$

in canonical component conventions with the usual choice of invariant color form. Set the four spectator derivatives to zero and the two remaining internal derivatives to $i p_{L,i}$ or $i p_{R,i}$ on that field, and extract total extra label zero. The R action on scalar or spinor indices is included in this prescription. Products use label addition, reality reverses weights and labels. Equivalently substitute R-rotated Fourier modes in the six-dimensional interactions, rotating all spectator indices together. In particular the mass operator on physical bosons is $|p|^2$, the internal Dirac operator is $i\Gamma^i p_i$, and all cubic couplings involving internal derivatives, Yukawas and quartics are fixed. Gauge parameters have zero R weight, and the derivative on their products with matter obeys the Leibniz rule. Gauge invariance follows from that of the parent. No actual compact torus realizing a dense subgroup is needed. The label algebra has product $e_a e_b=e_{a+b}$ and trace $\delta_{a,0}$. Only algebraic tree perturbation theory is used.

Color is the ordinary adjoint Lie color with conserved mode labels. For fixed external labels and weights obeying conservation, a tree edge has a unique oriented label and internal momentum from either subtree. In a parent Feynman expansion R symmetry at the vertices also fixes the total R weight across the cut. An unsupported weight has no field propagator. Thus the color-stripped amplitudes of (7) are precisely the parent amplitudes at $(p^\mu,p_{L/R})$, with ordinary polarization reduction. One can use covariant gauge before projecting physical states. Pole-free contact terms obey the same substitution. Consequently parent color-kinematics numerators, with this evaluation, represent the two gauge theories and satisfy the parent Jacobi identities. In a cubic representation a missing physical channel may carry generalized-gauge terms. The assertion concerns the full rational amplitude, not the vanishing of individual numerators for missing states.

### Matching and proof of equality

Pair a left state of weight $l$ and a right state of weight $r'$ only with

$$
                         b=R'(r'),\qquad a=L(l).                \tag{8}
$$

Equivalently take the subspace neutral under $b-R'(r')$ and $a-L(l)$. These are additive conserved charges of the product. This projection depends on charges even when the two mass **norms** agree. It selects exactly one label pair for each parent product state. Both gauge-theory momenta equal $w=L(l)+R'(r')$. For a subset $I$ of legs put $P_I=\sum_{i\in I}p_i^\mu$, $w_I=\sum_{i\in I}w_i$. Both copies use the same channel denominator

$$
                             D_I=P_I^2+|w_I|^2.                 \tag{9}
$$

Use parent KLT with invariants formed in six dimensions, or the parent cubic double copy $\sum_g n_g\tilde n_g/\prod_{I\in g}D_I$ with consistent signs. Work at generic complex momenta and continue rationally. If either total R weight fails to vanish, the gravity amplitude vanishes by the corresponding Cartan Ward identity. This also deals with coincidences where total $w=0$ alone would be too weak. The Cartan symmetries commute with the twists.

The following argument identifies the result beyond counting poles.

1. In the duality-covariant six-dimensional equations expand about the invariant flat solution, using coordinates equivariant under the compact stabilizer. Such coordinates on scalars are given by the coset exponential. In a compact-covariant formulation the equations, including the tensor duality relation, preserve the compact weights. The twisted ansatz assigns internal momentum $w$ to each weight. Multiplication adds weights and internal momenta, internal differentiation multiplies by $i w_i$, and invariant contractions preserve the assignment. Solving the equations perturbatively on incoming waves therefore gives exactly the restricted six-dimensional tree currents. Equivalently in an iterated tree solution the source at every subtree has momentum $w_I$, and its propagator is the parent inverse linear operator there. This argument applies to every order of a local vertex, and uses the duality equation to avoid doubling physical states. Gauge fixing may be made on the parent flat background, or the argument applied to solutions modulo gauge. Extracting the outgoing on-shell coefficient gives the restricted parent S-matrix. Common internal volume factors are absorbed in canonical fields and the coupling. By (6) the reduced equations are those of the specified embedding tensor.
2. The massless tree identity evaluates that parent S-matrix by the two SYM trees at these very momenta. Equation (7) realizes them as gauge-theory amplitudes with the correct external mass shells and (9) on every edge. This proves equality including contact terms.
3. On a pole the parent physical state sum can be taken in a weight basis. In each copy the intermediate R weight must compensate the external weights on one side. Nonzero factors then impose (8) on the oriented internal state by additivity. If no such weight exists the residue is zero. Coincident norms cannot relax this conservation rule. In particular a vector in each copy has zero R weight on both sides, so a spin-two pole can only be at $w_I=0$. This proves tree closure with the finite spectrum of section 6, even though the auxiliary label groups can be infinite. The argument would fail for a free circulating loop momentum.

The construction does not require applying KLT to differently massive kinematics. It also avoids inferring a double copy solely from agreement of three-point couplings. The allowed definition is a projection after applying the parent tree identity, with the two conserved neutralities specified before choosing the external amplitudes. If “double copy” is restricted to a fixed pair of finite four-dimensional theories with every state paired by ordinary conjugate color representations alone, this proves only a sufficient construction in the broader sense above.

### Finite factors at bounded multiplicity

For each fixed maximum multiplicity $n\ge3$, there is a version with just two finite-rank four-dimensional gauge theories, uniform in kinematics and in the choices of external gravity states. In the left copy take nodes

$$
        z=c q_2+d q_4,\qquad c,d\in\mathbb Z,\quad |c|,|d|\le n ,
$$

identifying coincident points, with $n$ coincident colors per node. In the right copy use $q_1,q_3$. Thus rank at most $n(2n+1)^2$ per unitary group suffices. Give the two internal gauge scalars diagonal commuting vevs with adjoint eigenvalue differences $z-z'$ in momentum units (absorb $g_{\rm YM}$ and the factor $i$ in anti-Hermitian conventions). Keep the intrinsic R twists in (7). This realizes $b=z-z'$ on a left matrix unit and $a=z-z'$ on a right one. Each block is adjoint or bifundamental under the unbroken unitary factors. Equivalently start with SYM reduced by the intrinsic R twist and shift the two singlet scalar backgrounds. The background has zero curvature and all commutator interactions are retained. Color matrix multiplication adds differences. Parent tree diagrams with these external colors evaluate exactly to the color-dressed parent at the assigned momenta. Indeed each internal root is fixed by the sum of diagonal color charges if allowed, neutral Cartan lines carry zero difference, and forbidden products vanish by the parent color algebra. Including all Cartan modes gives the ordinary unitary completeness relation. Parent Jacobi representations therefore apply with the full parent graph set.

For a required cyclic partial amplitude of length $m\le n$, denote the ordered extra labels by $b_j$. Their sum vanishes. Set $z_1=0$ and $z_{j+1}=z_j-b_j$. These nodes are present since each label uses coefficients of absolute value at most one. Give each visit a distinct color index $i_j$ at that node and close $i_{m+1}=i_1$. Choose the external color matrix units $E_{i_j i_{j+1}}$. In the single-trace tree decomposition only the designated cyclic order has nonzero trace, equal to one, since the directed cycle has distinct vertices. Thus a physical color component extracts that ordered tree, with no interpolation. Repeat in the other copy and for every order in KLT. In a fixed ordering the parent partial kinematic function depends on the differences only, so changing the witness colors for another order leaves the required kinematics unchanged. This is a reconstruction of the KLT inputs, not a claim that the same external color assignment witnesses all orderings. There is no rank bound independent of $n$ in this argument.

## 8. Checks and worked cases

Use units as in (7). The following table gives concrete twists, with $0$ denoting a zero two-vector, $e=(1,0)$, $h=(0,1)$. The column $b$ here is the dimension of the span of the grade-one brackets. The last two columns are numbers of massless vector and scalar species.

| case | $(q_1,q_2;q_3,q_4)$ | $r$ | $d_S$ | $d_W$ | $b$ | $\mathcal N$ | vectors | scalars |
|---|---|---:|---:|---:|---:|---:|---:|---:|
| 0 | $0,0;0,0$ | 0 | 0 | 0 | 0 | 8 | 28 | 70 |
| 1 | $3e,0;0,0$ | 1 | 8 | 4 | 0 | 6 | 16 | 30 |
| 2 | $e,e;0,0$ | 1 | 16 | 2 | 0 | 4 | 10 | 26 |
| 3 | $e,h;0,0$ | 2 | 16 | 4 | 4 | 4 | 8 | 14 |
| 4 | $e,h;e,0$ | 2 | 14 | 8 | 8 | 2 | 6 | 10 |
| 5 | $e,h;(1,2),(2,-1)$ | 2 | 16 | 8 | 8 | 0 | 4 | 6 |

Cases 2 and 3 have identical gravitino masses. The gauge ranks, bracket spans and massless vector counts separate them. In case 5 the image dimension is $2+16+8=26$, with eight independent brackets inside the nilpotent part. Rank-one compact twists can have at most $1+16+8=25$ generators and their positive-grade image is Abelian. In particular the example cannot be equivalent to circle CSS just by changing frame.

For a rational four-point check of case 5, let $a=(1,1)$, $b=(1,-1)$ be scalar R weights. Take left weights $(a,-a,b,-b)$ and right weights $(a,-a,-b,b)$. The four outgoing four-momenta are

$$
 (5,1,2,0),\quad(5,-1,-2,0),\quad(-5,2,0,1),\quad(-5,-2,0,-1).
$$

The internal momenta are $\pm(4,2),\pm(2,-4)$ in that order, all of squared norm 20. With null lifts $K_i$, set $s=(K_1+K_2)^2,\ t=(K_2+K_3)^2,\ u=(K_3+K_1)^2$. These give $(-100,46,54)$. In a scalar complex basis the metric pairs opposite weights. Let $(A_s,A_t,A_u)$ be the three products of metrics for pairings $12|34,23|14,31|24$. With cyclic color factors $f^{12e}f^{e34}$ and its $123$ cycles, the cubic numerators are

$$
     n_s=A_s(u-t)+s(A_u-A_t)
$$

and cyclic permutations. The first term comes from the two derivative vertices $(K_1-K_2)\cdot(K_3-K_4)$. The second distributes the commutator-squared contact vertex in the same color basis, or follows directly by contracting the four-gluon vertex with spectator polarizations. The three numerators sum to zero. Here both copies have $(A_s,A_t,A_u)=(1,0,0)$, so $n=\tilde n=(8,46,-54)$. In a common overall phase convention

$$
 \sum_{j=s,t,u}\frac{n_j\tilde n_j}{j}
 =-s\left(\frac{n_s}s-\frac{n_t}t\right)
     \left(\frac{\tilde n_u}u-\frac{\tilde n_s}s\right)=\frac{2484}{25}.
$$

This compares two evaluations of the tree prescription. It is not an independent gravity Lagrangian computation.

## 9. Verification boundary and open questions

The standalone verifier uses integer and rational sparse matrices. It constructs the graded generators and solves (3), checks (1) by polarization on a full basis, checks (6) in all 90 twist directions by comparison with the unique linear completion, and tests the sample gaugings by full matrix commutators, mutual locality and axion action. It compares the complete little-group characters at fixed signed charges, counts physical states, checks the physical scalar nullity via the Hessian, tests every ordered two-particle weight sum, extracts single traces for conserving four-letter words in both factors, and evaluates the scalar example. The negative controls alter the potential, commutation, magnetic charges, tensor entries, matched momenta, spin coupling and a contact interaction. Each has to fail at its designated check. The all-multiplicity claim is a reduction argument using the external tree identity. Finite tests do not establish that identity or the ExFT equivalence.

This leaves open the classification outside the indicated filtration and its duality translates, including general non-Abelian unbroken groups and lower-supersymmetry parents. There is no claim of unique representatives under all dualities, of a quantum completion, of a fixed finite-spectrum four-dimensional pair for arbitrary multiplicity, or of loop closure. The local classification does not decide which twists survive global charge quantization. These gaps prevent a full solution to PC-10725.
