# Which Wilson correlations can distinguish thermodynamic limits?

**PC-003716 · Partial Result**

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## 1. Results and inputs

Fix all the data in the [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-003716/). Write $R_p=L_p$ in increasing order and $G_p$ for the periodic kernels **after** taking the full mesh limit. We use physical units with reference spacing one. A limit below is always an unselected joint subsequential limit. The results are as follows.

* **Theorem 1.** For the 21 homogeneous curvature-quadratic labels at reference weight four, the entire symmetric two-point matrix, as a function of direction at fixed radius, is asymptotically a fixed linear function of just 26 entries at the direction $(1,2,3,4)/\sqrt{30}$. The error tends to zero along the full sequence on compact annuli. This gives unconditional convergence to zero for 36 specified unordered component pairs against **every** separated test, and many further linear combinations. The dimension 26 is exact for the linear span allowed by covariance with unknown hypercubic changes of frame.
* **Theorem 1a.** Reflection positivity reduces the linear list to **nine radial functions and three numbers**. The three numbers calibrate the relative normalizations of the five nonscalar tensor blocks. The denominators have strict signs and are bounded away from zero on each compact annulus, eventually along the entire period sequence.
* **Theorem 2.** For the full problem a sequence of individual nonnegative smooth tests suffices. All pairwise separations on their supports escape to infinity. If uniqueness fails, some fixed label and offset pattern has oscillation at least $\exp(-Ct)$ at every scheduled spacing $t$ outside an exceptional set with finite reciprocal sum. The tests have fixed smoothing width. There is no shrinking delta sequence.
* **Theorem 3.** There is also a finite-period obstruction. Failure of uniqueness forces a strict majority of a specified grid of $O(\log p)$ comparisons of **adjacent** periods to exceed a polynomial threshold, for a fixed pattern and infinitely many $p$. All time gaps are of order $(\log p)^{1/3}$. The proof uses a cubic exponential in a complex time displacement to turn control far out on the real line into summable increments of a determining family of functionals.

The last two results distinguish what must happen at fixed tests as $p\to\infty$ from what must happen already at tests that move with $p$. No convergence of the remaining 26 readings or upper bound on the adjacent discrepancies is assumed in the unconditional conclusions.

### Construction results used

[M] denotes [Continuum Yang–Mills Theory, 15 November 2026](https://github.com/yang-mills-group/OpenAI-informal-20261115/blob/main/continuum-yang-mills-theory.pdf), printed page numbering. We take the construction results as inputs, specifically the following.

1. Sections 3.2–3.6, Theorem 4.2, Corollary 29.4 and Proposition 69.1 give the literal reference labels, fixed-period limits, and extraction from any increasing period sequence with convergence uniform on separated compacta. The capped separation bounds, reflection positivity, unit, symmetry, and Euclidean covariance apply to each extracted hierarchy. The proof in §41.4, pp. 375–376, gives equivalence on each finite weight space with the free orthogonal-group representation. The action of the signed permutation group $H$ is prescribed in reference coordinates.
2. Section 3.1 gives periods divisible by four and reciprocal integer mesh spacings. As on the card we enumerate the prescribed periods in increasing order. For the finite-period analytic bound we use Lemma 23.2 and the cyclic trace estimate (23.16) through the display preceding (23.17), pp. 262–267. We detail the passage to the continuum below.
3. For a single real gap we use the reflection Hilbert space construction in the proof of Lemma 36.2. We recall the argument where needed. In particular, the vacuum projection can have arbitrary rank.

These are inputs about one schedule. Neither comparison of the continuous rotation matrices in two limits nor any common choice of stress, detector basis, phase or OPE coefficients across limits is required. The general extraction principle we use is elementary. If every subsequence has a joint refinement giving the same value on a given test, a subsequence staying a positive distance from that value is impossible. The same argument works for uniform errors on compacta.

## 2. Quadratic insertions in fixed coordinates

### 2.1. The seven blocks

Let $V=\mathbb R^4$ and $U=\Lambda^2 V$ with orthonormal basis in the order $12,13,14,23,24,34$. A real symmetric matrix $M$ on $U$ denotes the weight-four reference vector for the polynomial
$$
                 \sum_{e,f} M_{ef}\langle F_e,F_f\rangle .
$$
Use the same invariant inner product throughout. This means the inverse coordinate identification of [M] §3.2 followed by (3.5), with **no** subtraction of a limit-dependent expectation.

There is one invariant bilinear color form and no invariant linear form by simplicity (also [M], proof of Corollary 31.1). Thus through weight four the only other direction is the unit. At this weight the curvature values are unrestricted and the free quadratic labels have no separated null vector. For instance, at a nonzero axial displacement the free cross covariance on two-forms is a nonzero multiple of the exterior square of a reflection, by differentiating the free potential covariance in §3.5. Wick contraction gives the nondegenerate pairing on symmetric matrices induced by this invertible map, with nonzero color factor. The unit is separated by the one-point function in the free system. By (3.8) and §41.4 the physical quotient therefore loses no reference direction here and has the free representation type.

Write $I$ for the identity on $U$, $*$ for Hodge star in the standard orientation and
$$
     J(T)(a\wedge b)=Ta\wedge b+a\wedge Tb,\qquad T=T^t,\quad \operatorname{tr}T=0.
$$
Use $E_{ij}$ for matrix units and $P_{ij}=E_{ij}+E_{ji}$ for $i<j$ on $V$. On $U$ use $H(e,f)=ef^t+fe^t$ with signed bivectors allowed. Let
$$
     (a_i,b_i)_{i=1}^3=((12,34),(13,24),(14,23)),\quad
     M_i=a_i a_i^t+b_i b_i^t,\quad N_i=(-1)^{i-1}H(a_i,b_i).
$$
Here a two-digit string stands for the indicated wedge. The ordered block bases are as follows. Pairs $i<j$ run in lexicographic order.

| Block | Matrices | Dimension |
|---|---|---:|
| $S$ | $I$ | 1 |
| $Q$ | $*=N_1+N_2+N_3$ | 1 |
| $D$ | $J(E_{ii}-E_{44})$, $i=1,2,3$ | 3 |
| $P$ | $J(P_{ij})$ | 6 |
| $A$ | $M_1-M_3,M_2-M_3$ | 2 |
| $B$ | $H(e_i\wedge e_k,e_j\wedge e_k)-H(e_i\wedge e_l,e_j\wedge e_l)$, $\{k,l\}=\{i,j\}^c$, $k<l$ | 6 |
| $C$ | $N_1-N_3,N_2-N_3$ | 2 |

Write $\mathcal R=D\oplus P$ and $\mathcal W=A\oplus B\oplus C$. In the standard tensor action $\mathcal R$ is the traceless Ricci part, and $\mathcal W$ is its orthogonal complement after removing $S,Q$. The seven blocks are mutually orthogonal for the trace pairing and invariant under $H$. These facts follow by substitution, or by the generator check in the verifier.

**Frame lemma.** Any equivalence from the physical to the standard action is scalar on each of $Q,D,P,A,B,C$, and maps the plane of $S$ and the unit to the standard scalar plane.

Indeed, such an equivalence commutes with $H$. Here is a finite character calculation establishing the required multiplicities. For the signed permutation matrix $g$, put $U_g=\Lambda^2g$ and
$$
       c(g)=\big((\operatorname{tr}U_g)^2+\operatorname{tr}(U_g^2)\big)/2 .
$$
Summing over the 24 permutations and 16 sign vectors gives $\sum c(g)^2=2688=7|H|$. For reproducibility, for each signed permutation form the six columns $ge_i\wedge ge_j$, sum their diagonal entries to get the first trace and sum $(U_g)_{ij}(U_g)_{ji}$ over all ordered pairs to get the second. This is the character of the symmetric square, so the complex commutant has dimension seven. The seven block projections already span it. Only $S$ is trivial, proving the assertion after adjoining the unit. This also shows why replacing every physical rotation by its polynomial matrix in the original frame would require extra justification.

### 2.2. A complete linear reconstruction

For a unit separation direction $u$ let
$$
 U(u)=\Lambda^2(1-2uu^t),\qquad
 E(M,u)_{ij}=\langle u\wedge e_i,M(u\wedge e_j)\rangle.
$$
Use $T,T'$ for the preimages under $J$ of entries in $\mathcal R$ and $M,N$ for entries in $\mathcal W$. The following list gives the angular functions in the standard frame. Coefficients may depend arbitrarily on radius for this covariance calculation.

| Pair | Templates |
|---|---|
| $SS, QQ$ | one constant each |
| $S\mathcal R$ | $u^tTu$ |
| $\mathcal R\mathcal R$ | $\operatorname{tr}(TT'),\ (Tu)\cdot(T'u),\ (u^tTu)(u^tT'u)$ |
| $\mathcal R\mathcal W$ | $\operatorname{tr}(T E(M,u))$ |
| $\mathcal W\mathcal W$ | $\operatorname{tr}(MN),\ \operatorname{tr}(M U(u) N U(u))$ |

All other pairings vanish. A second scalar copy, when present, has the same list of possible partners as $S$.

To prove completeness, inversion belongs to $H$ and acts trivially on these fields. Exchange symmetry thus makes the form at a fixed displacement symmetric. At $u=e_4$ consider the stabilizer $O(3)$. Traceless symmetric matrices on $V$ split into a scalar, a vector and a traceless symmetric matrix on the three-dimensional transverse space (dimension five). For clarity, in the splitting $U=(u\wedge u^\perp)\oplus *(u\wedge u^\perp)$, a Weyl matrix has the form
$$
                       \begin{pmatrix}X&Y\\Y&X\end{pmatrix},
       \qquad X,Y\text{ symmetric traceless }3\times3 .
$$
Indeed star interchanges the two summands. The $J(T)$ anticommute with star, as seen first for diagonal $T$ and then by orthogonal change of basis. They fill the nine-dimensional space of symmetric anticommuting matrices. Orthogonality to $I,*$ removes the two traces from the commuting part. The two copies $X,Y$ transform respectively as a traceless symmetric matrix and its determinant twist. They have opposite parity under spatial inversion. The restriction of $Q$ is the determinant character.

The scalar, vector and traceless symmetric types of $SO(3)$ are irreducible and distinct (harmonics of degrees zero, one and two). Hence the only mixed type between $\mathcal R$ and $\mathcal W$ is the ordinary traceless symmetric part, paired by the electric map $E$. The three displayed $\mathcal R\mathcal R$ forms are independent by testing first the transverse traceless, then the mixed vector, then the scalar part. The two $\mathcal W\mathcal W$ forms distinguish $X$ from $Y$ by the sign of the off-diagonal blocks under reflection. This exhausts the stabilizer invariants. Transport to arbitrary $u$ gives the table.

Now return to the original frame. By the frame lemma we may use the table **separately on each unordered pair of the seven blocks**, allowing independent coefficients there. This enlargement absorbs all unknown scalings and the scalar mixing. Drop the trace template on distinct blocks in the same family by orthogonality. Drop $DC$ entirely since $E(M,u)_{ii}=0$ for $M\in C$ (disjoint index pairs). This leaves
$$
             2+2+(3+2+3)+5+(3\cdot2+3)=26
$$
coefficients. In particular the 20 pairs of $Q$ with the other components, 10 of $S$ with $\mathcal W$ and 6 of $D$ with $C$ vanish for **every** direction. These are 36 distinct unordered component pairs. The $DC$ rule, for example, applies also at a generic displacement with trivial signed-permutation stabilizer.

**Theorem 1.** Set $v=(1,2,3,4)/\sqrt{30}$. With $ij$ denoting the one-based component indices in the indicated two blocks, use the following readings at $v$.

| Pair | $ij$ | Pair | $ij$ | Pair | $ij$ |
|---|---|---|---|---|---|
| SS | 11 | SD | 11 | SP | 11 |
| QQ | 11 | DD | 11, 12, 13 | DP | 11, 13 |
| DA | 11 | DB | 11 | PP | 11, 12, 14 |
| PA | 11 | PB | 11 | PC | 11 |
| AA | 11, 12 | AB | 11 | AC | 12 |
| BB | 11, 12 | BC | 11 | CC | 11, 12 |

Let $C_p(r,u)$ be the 231 upper-triangle readings with first point zero and second $ru$, and $\Pi$ the selection in the table. Let $B(u)$ be the $231\times26$ matrix placing the surviving templates into their own block-pair rows, zero elsewhere. Then for $0<a<b<\infty$,
$$
 \sup_{a\le r\le b,\ |u|=1}
 \left\|C_p(r,u)-B(u)[\Pi B(v)]^{-1}\Pi C_p(r,v)\right\|
                    \longrightarrow 0.                                      \tag{1}
$$

**Proof.** The pivot table is an exact finite rank certificate. To check by rational arithmetic replace $u$ by $x=(1,2,3,4)$ in quadratic expressions and use $\Lambda^2(30I-2xx^t)$ for $U(u)$. These are nonzero *column* rescalings of the templates. Within each pair, scan the rows lexicographically, retaining a row exactly when it increases rank. Gaussian elimination gives the displayed rows, in total 26. The accompanying verifier implements this calculation, including the blocks with no pivot. Thus $\Pi B(v)$ is invertible. Every joint limit obeys the identity with zero error by the template calculation. Compact extraction on the annulus proves (1).

For sharpness **at the level of linear covariance constraints**, start with any one standard template extended symmetrically, and conjugate the action by independent nonzero block rescalings, fixing the unit. Pull the form back along this change of coordinates. The contributions of distinct unordered block pairs have distinct monomials $\lambda_b\lambda_c$ in the scalings. Their individual coefficient vectors belong to the linear span of evaluations, since a polynomial vanishing on the positive orthant vanishes identically. This obtains every surviving column. Conversely all such forms lie in the displayed span. Thus 26 is the dimension even at $v$. There is no assertion that all these forms occur as Wilson limits. $\square$

Consequently every smooth separated test on any of the 36 pairs has full limit zero. More generally the entire residual in (1) has that limit. The one-point sector through weight four needs only $S$ in addition to the known unit (the reference vector of the unit is as in [M] §3.3). The other directions have no invariant vector. As a further consequence, a product of $S,Q$ with an odd number of $Q$ and at most four insertions vanishes in every limit. A reflection fixing their affine span reverses its sign.

### 2.3. Smooth tests for the 26 readings

To avoid evaluating delta functions, fix any nonnegative $b_0\in C_c^\infty((0,1/8))$ of integral one. Use a unit-integral compact smooth anchor density at the first point. With $r,u$ the radius and direction of the displacement, use on the displacement the density
$$
   b_0(r-t)\,K(u\cdot v)\,dr\,d\sigma(u),\qquad
   K(s)=3-48s^2+80s^4 ,
$$
where $\sigma$ is uniform probability on $S^3$. Relative to Lebesgue measure divide by $2\pi^2 r^3$. These signed smooth tests for $t>0$ reproduce the value at $v$ in any limiting angular template, followed by radial averaging. Indeed $U(u)$ is quadratic plus constant on the sphere (the fourth-order term in the exterior square cancels). Every template is even of degree at most four. Averaging at fixed $s$ over the stabilizer of $v$ leaves a polynomial in $1,s^2,s^4$. The sphere moments are $\int s^{2k}d\sigma=\binom{2k}{k}/(4^k(k+1))$ by a one-variable beta integral. Hence $\int K(s)s^{2j}d\sigma=1$ for $j=0,1,2$.

It follows from the one-gap argument below that convergence of these tests for the 26 pairs at **any** increasing sequence of positive integers with divergent reciprocal sum, plus convergence of the one-point $S$, is equivalent to convergence of the whole one- and two-point sector through weight four. For that argument rotate $v$ to a coordinate axis separately in each limit, keeping the resulting fixed transformed labels in that limit. There is no finite-period rotation assumption.

### 2.4. Reflection positivity recovers the relative normalizations

The linear reconstruction does not use positivity. In fact one can recover all the frame information needed here from a few two-point measurements.

**Strict positivity lemma.** In each limit, for any nonzero real weight-four reference vector $Z$ of definite parity $\epsilon$ under a coordinate time reflection,
$$
                       \epsilon\,G(Z,Z;re_4)>0 \qquad (r>0) .                 \tag{2a}
$$
Here $G(X,Y;x)$ denotes the limiting two-point kernel at $0,x$.

To see this, the left side is the squared norm of a word with one point at time $r/2$. If zero, reflection Cauchy–Schwarz against arbitrary words at positive time makes every correlation with that first insertion vanish when the other points are later by more than $r/2$. This includes the empty exterior. Translation gives an open set of zeros for each tuple. The separate analytic continuation on boxes proved in the last paragraph of the determination lemma in §3.2 then gives zero at all separated positions. That contradicts the absence of null vectors through weight four. This reasoning uses only strict-order time analyticity and covariance in the given limit.

**Theorem 1a.** In (1), one may replace the 26 readings and linear map by the following nine readings and a rational map with three additional inputs taken just once, at any fixed radius $r_*>0$. All readings are in direction $v$.

| Radial data | Components |
|---|---|
| $SS, QQ, SD, DA$ | $11$ each |
| $DD$ | $11,12,13$ |
| $AA$ | $11,12$ |

The three calibration readings at $r_*$ are
$$
             G(4D_1-5D_2,P_1;r_*v),\qquad
             G(A_1,B_1;r_*v),\qquad G(A_1,C_2;r_*v).                          \tag{2b}
$$
Subscripts refer to the ordered bases, so $P_1=J(P_{12})$. In the finite-period formula replace every $G$ by its actual $G_p$ counterpart. There are no period-dependent choices of label.

**Proof.** Choose a real equivalence in a given limit. Write $\lambda_X\ne0$ for its scale on $X=D,P,A,B,C$. In the angular templates of §2.2 use $D$ as reference for $\mathcal R$ and $A$ for $\mathcal W$. In other words, absorb a factor $\lambda_D$ per $\mathcal R$ slot and $\lambda_A$ per $\mathcal W$ slot into each standard coefficient. The extra factors needed per $P,B,C$ slot are respectively
$$
               s_P=\lambda_P/\lambda_D,\quad s_B=\lambda_B/\lambda_A,
                    \quad s_C=\lambda_C/\lambda_A.
$$
These are independent of radius. The $S$ label is a scalar even if its image has a unit component, so its readings need no further correction.

Write $(a,b,c)$ for the three $\mathcal R\mathcal R$ coefficients in this convention, and $(d,e)$ for the two $\mathcal W\mathcal W$ coefficients, in table order. Denote a reading by its two block names with component indices as a subscript. Inverting the $DD$ and $AA$ pivot matrices gives in particular
$$
 b=-2DD_{11}+\tfrac25 DD_{12}+\tfrac{18}5 DD_{13},
 \qquad e=\tfrac{25}{64}AA_{11}-\tfrac{25}{32}AA_{12}.                        \tag{2c}
$$
At the unit vector $v$ the two pivot matrices have determinants $-1/24$ and $-128/25$. The $SD$ and $DA$ template entries are $-1/2,-2/3$, so the nine data give all nine coefficients.

We claim $b<0$ and $e>0$ at every radius. For the first, use the axial direction $u=e_4$ and test first a transverse traceless $T$ and then $T=P_{14}$. The reference preimages under the equivalence of these pure tensors have parities $+,-$ respectively, since the equivalence commutes with the reflection. Equation (2a) thus gives $a>0$ and $2a+b<0$, with the positive squared scale absorbed as above. For the Weyl forms the reflection is $M\mapsto U(u)M U(u)$. On its two nonzero eigenspaces the analogous argument gives $d+e>0$ and $d-e<0$. This proves the signs.

By direct substitution the three entries in (2b) are respectively
$$
                 -s_P b(r_*)/15,\qquad
                  8s_B e(r_*)/25,\qquad 32s_C e(r_*)/25 .                   \tag{2d}
$$
For example $4(E_{11}-E_{44})-5(E_{22}-E_{44})$ has zero quadratic evaluation at $v$, cancelling the $c$ term. Its mixed template with $P_{12}$ equals $-1/15$. Thus (2c) and (2d) determine the three scales. Evaluate the nine templates with the recovered coefficients and multiply each slot by its extra factor, using one on every slot other than $P,B,C$. This is the claimed map.

For actual periods put $b_p,e_p$ equal to the linear combinations (2c) formed from $G_p$. On every compact interval $I\subset(0,\infty)$,
$$
              \liminf_{p\to\infty}\ \inf_{r\in I}
                          \min\{-b_p(r),e_p(r)\}>0.                         \tag{2e}
$$
Otherwise take a violating subsequence, extract convergent radii and a joint limit, and use uniform convergence and the strict signs there. The same argument keeps the recovered absolute scales away from zero and infinity. The rational map is therefore uniformly continuous on the closure of the eventual data on a compact annulus together with the calibration data. Apply extraction once more to get uniform convergence of the reconstruction error to zero. $\square$

This gives an equivalent criterion entirely on smooth tests. Use §2.3 on the nine radial entries along any integer sequence there. In addition take the three angularly reproduced and radially averaged readings (2b) at **one** fixed $t>0$, and one smooth unit-integral reading of $S$ alone. If all converge, any two limits have equal nine radial functions by the one-gap lemma. The averaged versions of (2d) then recover the same scales in the two limits because the averages of $b,e$ have strict signs. Hence all one- and two-point tests through weight four converge. Necessity holds since the determining tests themselves are admissible. This is a reduction of the dynamical data, independent of any claim that covariance and positivity alone characterize Wilson limits.

## 3. Escaping smooth tests for the entire hierarchy

### 3.1. Ordered gaps and one-variable uniqueness

For a tuple of length $n\ge2$, work initially in the chamber in which all four coordinates increase in slot order. Use the first point as anchor and let
$$
          g_{\mu i}=x_{i+1,\mu}-x_{i,\mu},\qquad
          1\le\mu\le4,\quad 1\le i<n .
$$
This linear change of variables has absolute Jacobian one. Translation invariance removes the anchor after integrating against a fixed nonnegative smooth compact probability density. Each gap is averaged independently by replacing its center $g$ with $g+s$ and integrating $b_0(s)\,ds$. All these operations refer to the actual separated kernels, without contact extensions.

**One-gap lemma.** Holding the other gaps positive and fixed, the function of one gap $g$ in any limit, on $g\ge a>0$, is
$$
                        \int_{[0,\infty)} e^{-(g-a)E}\,d\mu_a(E)               \tag{2}
$$
for a finite complex measure. The same holds if any of the other gaps are averaged on compact positive intervals. If the average in $g$ against the prescribed shift $b_0$ agrees for two limits at an increasing sequence of positive integers with divergent reciprocal sum, the unaveraged functions agree at all positive $g$.

**Proof.** Use the chosen coordinate as Euclidean time. At gap $a$ place the bounding slices at $-a/2,a/2$. Reflect and take the label adjoint of the lower word to get one positive-time vector, and use the upper word as the other. Point words are justified by smoothness at separated reflected configurations, or by taking limits of localized smears in the Gram form. Increasing the gap translates the upper vector. As in [M], Lemma 36.2, reflection positivity and translation invariance give a symmetric forward semigroup $T_s$ on the quotient of the word span. In detail, symmetry makes null vectors descend to zero and
$$
                \|T_s w\|^2\le \|w\|\|T_{2s}w\|.
$$
The norms on the right at large translations are bounded for each fixed finite word sum by the capped separation bound. Iteration gives contraction. Continuity on words follows from the same smooth Gram kernels, hence the spectral theorem gives $T_s=e^{-sH_0}$ with $H_0\ge0$. This proves (2), with total variation bounded by the product of the two vector norms. On compact sets of the other gaps those vectors vary continuously and have uniformly bounded norms, so their spectral pairings can also be averaged. One can integrate the finite measures in total variation by the same norm bound on differences of pairings.

Averaging $g$ multiplies the measure by
$$
                    m(E)=\int b_0(s)e^{-sE}\,ds>0
$$
at every finite $E\ge0$. For $0<a<1$ the resulting difference is bounded holomorphic in $\Re g>a$. A nonzero bounded holomorphic function there cannot vanish at the stated integers. Under $w=(g-a-1)/(g-a+1)$ the tail violates the disk Blaschke condition, which follows from Jensen's formula. Thus the averaged difference vanishes identically. The weighted difference measure is zero by Laplace uniqueness, directly by pushing forward under $E\mapsto e^{-E}$ and using all polynomial moments on $[0,1]$, with the constant obtained by continuity at $g=a$. Dividing on bounded energy intervals removes $m$. Taking $a$ arbitrarily small proves the claim. $\square$

This argument also proves the assertion of §2.3. In several gap variables it can be used successively, undoing exactly one smoothing at each step and leaving all later ones in place.

### 3.2. One common displacement and finite-period analyticity

A pattern $d$ consists of a finite tuple of reference basis labels, $n\ge2$, and $4(n-1)$ positive integers $k_{\mu i}$. Include the physical unit as an available label so that one-point tests are covered. Let $F_{p,d}(t)$ be the smoothed reading with centers
$$
                g_{\mu i}=k_{\mu i}+\mathbf 1_{\mu=4}\,t .
$$
Use the same formula for a limit $F_d(t)$. For fixed $d$ and large $p$ the real measurements used below fit in the period cell, by an overall translation if needed.

**Strip lemma.** For each fixed pattern there is $M_d<\infty$ such that for all large $p$ the readings admit holomorphic extensions with
$$
          |F_{p,d}(z)|\le M_d,\qquad 0<\Re z<R_p/[2(n-1)].                  \tag{3}
$$
On a jointly converging refinement they converge locally uniformly on $\Re z>0$ to the holomorphic extension of $F_d$. The notation of convergence on expanding strips means convergence on every fixed compact once contained there.

**Proof.** First fix the shifts and transverse coordinates. Choose one fixed hierarchy side $s=a_m<1/8$ small enough for the finite list of labels. Put a slab of width $2s$ about each insertion. At cutoff $N$ use the slab operators $B_i$ of [M] §23.3 with transverse sites rounded to the lattice. They use translations of the literal cylinders at this period. Write $a_N$ for the mesh and $T$ for the positive one-step operator. In the trace
$$
        Z^{-1}\operatorname{Tr}\prod_{i=1}^n (B_i T^{G_i/a_N}),
       \qquad Z=\operatorname{Tr}T^{R_p/a_N},
$$
take the first $n-1$ free durations to be the shifted time gaps with $z$ added and $2s$ subtracted. Choose the closing duration so $\sum_i G_i=R_p-2ns$. All real parts exceed a fixed positive margin throughout the strip for large $p$, since the total fixed offsets are bounded. The integer $R_p/(2s)$ is even. Equation (23.16) bounds each slab in Schatten norm of that exponent by $Z^{2s/R_p}$ times its reflection-cell bound. The powers of $T$ in norm of exponent $R_p/\Re G_i$ contribute $Z^{\Re G_i/R_p}$. Trace Hölder cancels all partition factors exactly. Lemma 23.2 at this fixed side bounds the remaining product uniformly. Holomorphy at sufficiently fine mesh follows from the positive spectral powers as in [M], p. 267.

For fixed $p$ this is a normal family. At real $z$, rounding the first $n-1$ durations to mesh multiples and adjusting the last changes the trace by $o(1)$ by the local Cauchy estimate in the independent durations, with the sum maintained. The rounded trace is the actual Wilson reading. Corollary 29.4 identifies its limit. The identity theorem now identifies every analytic sublimit. The bound is uniform in the shifts. Dependence on the real shifts is continuous in the compact-open topology by the same normal-family argument using continuity of the real kernel. Integrating proves (3). Apply normality again on increasing periods, using real convergence on fixed compacta from Proposition 69.1, to get the last assertion. $\square$

**Determination lemma.** If two limits agree in $F_d(t)$ for all patterns and all $t>0$, then their full separated hierarchies agree.

Take $t=1$. For each label tuple this gives a Cartesian product of positive integer centers in the three transverse coordinates and integers at least two in time. Apply the one-gap lemma successively in all $4(n-1)$ variables. The two kernels agree throughout the initial chamber.

Here is why one chamber suffices even if the rotations in the two hierarchies are represented differently. Near any separated tuple choose four independent directions with distinct projections of all points in each direction, avoiding finitely many forbidden hyperplanes. In either hierarchy, rotate a chosen direction to time, transforming labels by that hierarchy's own fixed rotation. The kernel is real analytic in the displacement of any one point along that direction while strict time order persists, by [M] §3.7 and Theorem 4.2(4). This is true for the difference as a scalar function. On a small product box in these direction coordinates, separate one-variable continuation from a subbox propagates zero to the whole box. The set where the difference is locally zero is therefore both open and relatively closed. Ordered configuration space in four dimensions is connected, since points can be moved one by one avoiding a finite set, via auxiliary distinct positions. This proves the lemma, including all projection ties. Multilinearity and unit insertion finish the passage to all labels and arities.

### 3.3. Quantitative exceptional set

We record the half-plane fact behind the size of the obstruction. The general subject of small values of bounded analytic functions is classical, see [A Uniqueness Theorem for Bounded Analytic Functions](https://doi.org/10.1112/S0024609396001816). We give the needed integer version to specify the exceptional set.

**Lemma.** If $f$ is bounded, holomorphic and nonzero as a function on $\Re z>0$, there are $C<\infty$ and $J\subset\mathbb N$ with $\sum_{n\in J}1/n<\infty$ such that $|f(n)|\ge e^{-Cn}$ for every $n\notin J$.

**Proof.** Normalize the supremum to at most one. Factor out the half-plane Blaschke product of the zeros $\alpha=a+ib$, counted with multiplicity. By Jensen's formula after mapping to the disk,
$\sum_\alpha a/(1+|\alpha|^2)<\infty$. The quotient is zero-free and bounded by one, as follows by dividing by finite subproducts using the maximum principle and passing to the limit. For its negative log modulus, a nonnegative harmonic function, Harnack gives an upper bound $n$ times its value at 1. The zero contributions to $-\log|f(n)|$ are
$$
          G_\alpha(n)=\tfrac12\log(1+4na/|n-\alpha|^2).
$$
For $|n-\alpha|\ge n/2$, we have $|\alpha|\le3|n-\alpha|$ and $1\le4|n-\alpha|^2$, so their total is $O(n)$.

For local pairs $|n-\alpha|<n/2$ we have $2a/3<n<2a$, $a>1/2$, $|b|<a$. For each such zero discard one nearest positive integer to $a$, at total reciprocal cost $O(\sum_{\rm local\ zeros}1/a)<\infty$. Among the remaining local integers for this zero the $j$th closest has distance at least $j/2$ from $a$, by integer spacing. There are at most $2a$ of them and $|n+\bar\alpha|\le4a$. Hence their total contribution is at most
$$
              \sum_{1\le j\le 2a}\log(8a/j)=O(a)
$$
by comparison with the integral from zero. Weighting by $n^{-2}$ and summing over zeros gives a finite sum. Discard also those remaining integers where the local contribution exceeds $n$. Their reciprocal sum is finite. The remaining bound is $O(n)$, as claimed after restoring the scale. $\square$

### 3.4. One preassigned sequence

Enumerate the countably many patterns as $d_0,d_1,\ldots$ in any fixed order. At step $j\ge1$ use only pattern $d_{\nu_2(j)}$, where $\nu_2$ is the exponent of two in $j$, and spacing
$$
                  t_j=j(1+\lfloor\log_2 j\rfloor).
$$
The spacings have growing gaps. For each pattern the assigned spacings have divergent reciprocal sum, since each large dyadic block of indices contains a fixed positive fraction of its indices and contributes at least a constant times the reciprocal block number. Every pair of points in a sampled word differs in time by at least $t_j$ on its test support. This stays true for words padded by the unit.

Define the tail diameter of the reading by
$$
  \Omega_j=\lim_{P\to\infty}\ \sup_{p,q\ge P}
   |F_{p,d_{\nu_2(j)}}(t_j)-F_{q,d_{\nu_2(j)}}(t_j)|.
$$
The test is held fixed in this definition, and only periods large enough for it matter.

**Theorem 2.** Full convergence is equivalent to $\Omega_j=0$ for every $j$. Equivalently it suffices that for each pattern there be a subset of its assigned indices with $\sum 1/t_j=\infty$ along which $\Omega_j^{1/t_j}\to0$. If full convergence fails, one pattern satisfies $\Omega_j\ge\exp(-Ct_j)$ at all its assigned indices except for a set with $\sum 1/t_j<\infty$.

**Proof.** Failure gives two distinct joint refinements by compact extraction. The determination lemma gives a pattern for which the two limiting analytic functions differ. Apply the preceding lemma to their difference, bounded by (3). At each assigned fixed spacing the tail diameter dominates this difference in modulus. This proves the obstruction and both equivalences, since full convergence immediately gives zero diameters. $\square$

The possibility of exponential attenuation is genuine in the analytic argument. A single positive spectral atom at $E>0$ gives $e^{-Et}$ times a positive shift factor. Even exponential decay at a fixed rate cannot by itself replace the hypothesis about the roots above. This observation concerns (2) and supplies no counterexample for the Wilson sequence.

## 4. An obstruction at adjacent finite periods

The preceding diameter uses arbitrarily distant pairs of periods and takes the volume limit first for each test. The following result uses one comparison $p,p+1$ and a finite grid per pattern. Simple telescoping of pointwise errors at changing separations would not suffice.

For $p\ge2$ define
$$
 T=\left\lceil(\log_2 p)^{1/3}\right\rceil,\quad L=T^3,\quad
 m=6L,\quad h=1/32,\qquad t_i=T(1+ih/m),\quad -m\le i\le m .
$$
Here $L$ counts the scale in the estimate and is unrelated to the physical side $L_p$. Call a site small for pattern $d$ when
$$
                 |F_{p+1,d}(t_i)-F_{p,d}(t_i)|\le 2^{-50L}.                 \tag{4}
$$

**Theorem 3.** If for each fixed pattern at least $m+1$ sites are small for all sufficiently large $p$ (threshold in $p$ allowed to depend on the pattern), then the full sequence converges in the sense of the card. Consequently, if uniqueness fails, some **single fixed pattern** has at least $m+1$ violations of (4) for infinitely many $p$. There are $12L+1$ sites and $2^{-50L}=p^{-50+o(1)}$.

The same implication restricted to the 26 two-point label pairs of Theorem 1 and $S$ paired with the unit, with all integer offset choices, gives convergence through weight four at arities one and two. These measurements use the gap tests of §3, so no analyticity along a tilted finite-torus ray is required.

### 4.1. Interpolation on a moving disk

Fix $d$, suppress it and set $f=F_{p+1}-F_p$. By (3), $|f|\le B$ for a fixed $B$ on the common strip. This includes the closed disk of center $T$ and radius $rT$, $r=63/64$, for all large $p$ because $R_p$ grows at least linearly. Select any $m+1$ small sites $s_0<\cdots<s_m$ and interpolate $f$ there by a polynomial $P_m$.

For $|z-T|\le\rho T$, $\rho=23/32$, the denominator of the $j$th Lagrange polynomial has modulus at least $(hT/m)^m j!(m-j)!$, and each numerator factor has modulus at most $(\rho+h)T$. Therefore
$$
   |P_m(z)|\le 2^{-50L}\frac{[2m(\rho+h)/h]^m}{m!}
       \le 2^{-50L}\left[\frac{2e(\rho+h)}h\right]^m
       \le 4^{-L}.
$$
Here $m!\ge(m/e)^m$ by integrating $\log x$ and the bracket is less than $2^8$. By the residue formula applied on $|\zeta-T|=rT$ to
$$
   \frac{f(\zeta)}{\zeta-z}\prod_{j=0}^m\frac{z-s_j}{\zeta-s_j}
$$
the interpolation remainder satisfies
$$
     |f(z)-P_m(z)|\le B\frac r{r-\rho}
          \left(\frac{\rho+h}{r-h}\right)^{m+1}\le 4B\,4^{-L}.
$$
Indeed $(48/61)^6<1/4$. The segment $z=T/2+iy$, $|y|\le T/2$, belongs to the smaller disk since $1/2<\rho^2$. Thus $|f|\le(1+4B)4^{-L}$ throughout that segment, even though the good grid sites can change with the comparison.

### 4.2. A fixed family of separating functionals

For every real $\xi$ define
$$
      \mathcal I_\xi(F)=\int_{\mathbb R}
          \exp(4(1+iy)^3+\xi(1+iy))\,F(1+iy)\,dy .
$$
For all sufficiently large periods the line is available. Its weight has modulus $\exp(4-12y^2+\xi)$, so convergence is absolute. For the difference $f$ shift this integration line to $x=T/2$. The horizontal sides at imaginary height $\pm Y$ tend to zero for each fixed $p$ by (3) and
$$
            \Re(4(x+iy)^3)=4x^3-12xy^2 .
$$
On the new line this is $L/2-6Ty^2$. In the central segment use §4.1. Outside it, with $w=|y|-T/2$, this exponent is at most $-L-6T^2w$. We get
$$
 |\mathcal I_\xi(F_{p+1})-\mathcal I_\xi(F_p)|
 \le e^{|\xi|T/2}
 \left[(1+4B)T\left(\frac{\sqrt e}{4}\right)^L
                    +\frac{B}{3T^2}e^{-L}\right].                          \tag{5}
$$
Both geometric bases are strictly below $1/2$. Since $T=L^{1/3}$, the prefactors are subexponential in $L$ and $L\ge\log_2 p$. The right side is $O_{d,\xi}(p^{-1-\eta})$ for some $\eta>0$. Hence the functionals converge absolutely in increments along the full sequence.

On every joint refinement dominated convergence on the **fixed** line follows from (3), so two limiting functions have the same $\mathcal I_\xi$ for all real $\xi$. Dividing by $e^\xi$ gives equality of Fourier transforms of the integrable continuous functions
$$
              y\longmapsto e^{4(1+iy)^3}F(1+iy).
$$
Fourier uniqueness and the nonvanishing weight imply equality everywhere on the line, and thus throughout the half-plane. The determination lemma proves Theorem 3. For its restricted version use the same one-gap and continuation argument for each indicated pair, and then (1). $\square$

### 4.3. A slower threshold within dyadic blocks

There is a tradeoff between the accuracy and the range of volume comparisons. For $k\ge2$ compare each $p$ in the **closed** interval $[2^k,2^{k+1}]$ with $2^k$. Use the same grid, this time with $T=\lceil(\log_2 k)^{1/3}\rceil$ and $L=T^3$. If, for each pattern and all large $k$, at least $m+1$ sites are small for each comparison with threshold $2^{-50L}$, full convergence follows. This requires accuracy only $(\log p)^{-50+o(1)}$ at gaps of order $(\log\log p)^{1/3}$. In particular **any** uniform power saving in $p$ on these grids suffices, with arbitrary positive exponent depending on the pattern.

Indeed the proof of (5) bounds the supremum over the block of the functional differences from the left endpoint by $O_{d,\xi}(k^{-1-\eta})$. Inclusion of the right endpoint makes the increments along powers of two summable. The same supremum controls the intervening indices. The fixed-line argument gives equality on every refinement as before. Thus if uniqueness fails, a single pattern has a majority of violations for at least one comparison in each of infinitely many such blocks.

### 4.4. Why a rate is needed in this argument

As a check on the logic consider the scalar analytic model $F_p(z)=c_p e^{-z}$, where $c_p$ alternates between one and two. It has positive one-gap spectral measures, uniform half-plane bounds and different limits. Even the maximum discrepancy on the moving grid tends to zero. Thus merely tending to zero there cannot support this inference from strip boundedness. This example does not have the prescribed Wilson laws.

## 5. Scope and reproducibility

The results use the unselected correlations in every passage to the volume limit. In particular they give no decay in a chosen vacuum and impose no restriction on its multiplicity. For the actual theory (1), (2e), the reconstruction in Theorem 1a and the 36 full-sequence vanishing rules are unconditional relative to [M]. Theorems 2 and 3 localize any remaining ambiguity. The missing dynamical step is to prove a sufficient upper bound on the discrepancies, or exhibit distinct limiting readings for this same trajectory. Neither the uniform bounds nor the finite calculations give that step.

For background on the hypercubic representation problem see [Lattice Operators for Moments of the Structure Functions and their Transformation under the Hypercubic Group](https://arxiv.org/abs/hep-lat/9602029) and [Gluonic Transversity from Lattice QCD](https://arxiv.org/abs/1606.04505). The block decomposition and the analytic ingredients have classical precedents. The applications here are the frame-independent rank and pivot calculation for the unselected limits, the escaping smooth test criterion, and the moving-grid comparison using the cubic weight.

The accompanying exact verifier checks the seven-block commutant calculation, the reflection splitting, all pivot rows, the normalization formulas (2c)–(2d), the exceptional zero block by polarization, the angular moments, a finite spectral example, and the rational inequalities in §4. It also checks interpolation identities on all $\binom{13}{7}$ first-window subsets. These finite computations complement the arguments for all radii, all grids and all periods above. They do not evaluate Yang–Mills integrals or formally verify [M].
