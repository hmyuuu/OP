# A cubic stress-tensor null and an index bound in conformal SQCD

**Partial Result for [PC-13565](https://openrsi.foundation/openrsi-physics/commons/p/PC-013565/)**

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## 1. Result and scope

Let $V_N$ be the relative BRST vertex algebra for $SU(N)$ with $F=2N$ fundamental hypermultiplets, defined below. Write $T=L_{-2}\mathbf{1}$, and take powers of its image in the commutative Poisson algebra

$$
R_V=V/C_2(V),\qquad C_2(V)=\operatorname{span}\{a_{(-2)}b\}.
$$

Here $Y(a,z)=\sum a_{(r)}z^{-r-1}$, and the product in $R_V$ is induced by $a_{(-1)}b$. In particular $[T]^m$ is represented by $L_{-2}^m\mathbf{1}$. This quotient retains nilpotents. The associative Zhu algebra and the reduced associated variety would give different tests.

**Theorem.** For $N\ge3$,

$$
[T]^{\lfloor N/2\rfloor+1}\ne0\quad\text{in }R_{V_N}.
\tag{1}
$$

For $N=3$, $[T]^3=0$. Equation (6) below gives the explicit null, including the regular baryon OPE coefficient. These conclusions also hold for nonzero conformal quotients of $V_N$.

Consequently any finite index satisfies $n\ge\lfloor N/2\rfloor+2$ for $N\ge3$, and $N=3$ is the unique index-three member of this family. For the $N=2$ endpoint one may use the known quadratic relation in [The Nilpotency Index for 4d $\mathcal N=2$ SCFTs, §3.1, (3.2)](https://arxiv.org/pdf/2503.05975v2). The same paper, §4.1, (4.1), gives Macdonald-index evidence for $N=3$. Here the upper bound uses an exact state identity, and a separate obstruction gives the lower bound. Neither step uses strong generation, a rank bound or an identification of a plethystic logarithm with a list of nulls.

The physical input in calling $V_N$ the SQCD chiral algebra is the usual Schur-sector gauging prescription of [Infinite Chiral Symmetry in Four Dimensions, §§3.4 and 5.2, in particular (3.59) and (5.36)](https://arxiv.org/pdf/1312.5344). The theorem is algebraic in that construction. We do not derive the four-dimensional correspondence or classify other gauge or non-Lagrangian theories.

## 2. A test for exactness that only uses the matter component

Use even symplectic bosons $x^{ai},y_{ai}$ of weight $1/2$, with color $a=1,\ldots,N$ and flavor $i=1,\ldots,F$. Suppressing Kronecker deltas, the ordered contractions are

$$
y(z)x(w)\sim 1/(z-w),\qquad x(z)y(w)\sim -1/(z-w).
$$

Let $M$ be their vacuum module. Use the full matrix currents

$$
J^i{}_j=\sum_a :x^{ai}y_{aj}:,\qquad K^a{}_b=\sum_i :x^{ai}y_{bi}:,\qquad H=\operatorname{tr}J=\operatorname{tr}K.
$$

Write $K^\circ=K-IH/N$ and use $I^A$ for the traceless flavor currents in a trace-orthonormal basis of $\mathfrak{sl}_F$. Their levels are $-F$ for color and $-N$ for flavor, with $\kappa=-NF=-2N^2$ for $H$. Wick contraction gives these levels and shows that $K^\circ$ commutes with all flavor currents. All weight-one current modes use the convention $J(z)=\sum J_r z^{-r-1}$.

Take adjoint fermionic ghosts $b,c$ of weights $1,0$, with $b_A(z)c^B(w)\sim\delta_A^B/(z-w)$. In the relative complex take horizontal color invariants in

$$
M\otimes\Lambda(b_{-r},c_{-r}\mid r\ge1)
$$

with adjoint indices understood and $b(z)=\sum_r b_r z^{-r-1}$, $c(z)=\sum_r c_r z^{-r}$. The ghost numbers are $-1,+1$. The differential is the restriction of the residue of

$$
:c^A K^\circ_A:-\tfrac12 f_{AB}{}^C:c^A c^B b_C:
$$

in consistent Lie algebra conventions. This is the standard relative differential of (3.56)–(3.59) cited above. The zero-mode terms vanish on relative states and the color level is $-2h^\vee$, so $Q^2=0$. Use the total stress tensor with matter part $\tfrac12\sum(:\partial x\,y:-:x\,\partial y:)$ and ghost part $-\sum:b\,\partial c:$. It is closed, since the BRST current is primary of weight one. The total central charge is $-NF-2(N^2-1)=2-4N^2$. We allow the full graded cohomology. In particular $Q$ is a derivation of all vertex products, so modes of closed fields act on cohomology.

Let $\pi$ discard all terms containing ghosts, and set

$$
U=\sum_{m\ge1,A}(K^\circ_A)_{-m}M\subset M.
$$

**Lemma.** Negative ghost-number cohomology vanishes. For a closed relative state $v$ of ghost number zero,

$$
v\text{ is exact}\ \Longleftrightarrow\ \pi v\in U.
\tag{2}
$$

**Regularity of the moment-map jets.** Denote creation operators at mode $-i-1/2$ by $x_i,y_i$ with $i\ge0$. As a vector space $M$ is polynomial in these symbols. Regard $x(t),y(t)$ as matrices of sizes $N\times F,F\times N$ with these coefficients. For every $\ell\ge1$ the $\ell(N^2-1)$ coefficients of $(x(t)y(t))^\circ\bmod t^\ell$ in a traceless basis form a regular sequence.

Here is a dimension proof. Over $A=\mathbb C[t]/t^\ell$ stratify $x$ by its diagonal Smith form $[\,\operatorname{diag}(t^{a_i})\ 0\,]$, with $0\le a_i\le\ell$, including zero entries as $a_i=\ell$. Each stratum is a single orbit. Its tangent directions are $P x+x R$ for arbitrary square matrices of the appropriate sizes. In column $j\le N$ and row $i$ these fill the ideal $(t^{\min(a_i,a_j)})$, and in each remaining column they fill $(t^{a_i})$, independently entry by entry. The orbit codimension is therefore

$$
\sum_{i,j\le N}\min(a_i,a_j)+(F-N)\sum_i a_i \ \ge\ N\sum_i a_i .
$$

For fixed $x$, multiplication $y\mapsto xy$ has image of codimension $N\sum_i a_i$ in all square matrices over $A$. Projecting to traceless matrices cannot increase that codimension. Thus any drop in the number of independent linear equations on $y$ is covered by the codimension of the stratum of $x$. Full row rank modulo $t$ gives equality in the expected dimension of the zero fiber. The homogeneous equations have height equal to their number and hence are a regular sequence in the polynomial ring, by the Cohen–Macaulay property.

**Proof of the lemma.** Work at fixed conformal weight so all filtrations are finite. Filter first by the number of $c$ creators, using the decreasing filtration by at least that number. The differential never decreases this count. Indeed a $b$ annihilator in the cubic term requires at least one $c$ creator by mode conservation. In the count-preserving differential $d_0$ the matter term is $\sum_{m>0} K^\circ_{-m}\partial_{b_{-m}}$ with indices paired. The other terms replace two $b$'s by one, or remove a $b$ while acting on the $c$'s.

For $d_0$ filter by the number of matter letters plus twice the number of $b$ creators, using the increasing filtration. Its leading part is precisely the Koszul differential replacing $b_{-m}$ by the traceless coefficient of $t^{m-1}$ in $x(t)y(t)$. Indeed the remaining part of the negative current action shifts one matter letter and the pure ghost contributions lower this filtration. The $c$ variables are spectators at leading order. The regularity just proved kills homology at every positive $b$ count. A finite jet cutoff above the weight suffices, as the differential preserves weight and the unused variables are free. Taking horizontal invariants is exact on these finite-dimensional weight spaces by reductivity. Consequently $d_0$ also has zero homology at positive $b$ count, by descending induction on the leading degree.

For a negative ghost-number cycle, its least-$c$ component thus bounds for $d_0$. Subtract a full boundary lifting that primitive and repeat with more $c$'s. The same finite induction works at ghost number zero once the zero-$c$ component is removed. At zero $c$ and zero $b$, the image from one $b$ is exactly the invariant part of $U$. An invariant primitive can be obtained by averaging. This proves both implications of (2). In particular (2) tests *closed states* and does not identify the whole matter quotient with the VOA.

## 3. Conventions for the null

The two determinant fields, with no factorials, are

$$
B^{i_1\ldots i_N}=\epsilon_{a_1\ldots a_N}x^{a_1i_1}\cdots x^{a_Ni_N},\qquad
\bar B_{i_1\ldots i_N}=\epsilon^{a_1\ldots a_N}y_{a_1i_1}\cdots y_{a_Ni_N}.
$$

They have weight $N/2$ and $H_0$ charge $\pm N$. They are affine primaries for flavor and have regular OPE with the traceless color current, since there is at most one contraction and the trace of the color action is zero. They and the flavor currents are closed.

We record a useful identity in cohomology. The Heisenberg and traceless Sugawara tensors give

$$
T=T_H+S,\qquad T_H=\frac{1}{2\kappa}:HH:,\qquad
S=\frac1{2N}\sum_A:I^A I^A: .
\tag{3}
$$

Indeed the right side is $(\operatorname{tr}:JJ:-:HH:/N)/(2N)$. Put $X_{ij}=x_i y_j$ (color matrix) and $\Delta=\operatorname{tr}(X_{10}-X_{01})$. On the vacuum, $\operatorname{tr}:JJ:$ and $\operatorname{tr}:KK:$ give the same quartic $\operatorname{tr}(X_{00}^2)$ plus respectively $F\Delta$ and $N\Delta$ from single contractions. Thus the matter component of the right side minus $T$ is $\operatorname{tr}:K^\circ K^\circ:/(2N)\in U$. Apply (2). In particular $S$ has central charge $c=1-4N^2$ and commutes with the Heisenberg algebra.

For the rest of §§3–4 put $N=3$. Use the operators

$$
D_m=2L_{-m},\qquad h_m=H_{-m},\qquad
P_{ab}=\sum_{i,j}J^i{}_{j,-a}J^j{}_{i,-b}.
\tag{4}
$$

For clarity, for a permutation $f$ of slots $0,1,2$ put

$$
C_f=\sum_{i_0,i_1,i_2}\ \prod_{s=0}^2
 J^{i_s}{}_{i_{f^{-1}(s)},-(3-s)},\qquad
E=\sum_I B^I_{(-4)}\bar B_I,\qquad
\bar E=\sum_I \bar B_{I,(-4)}B^I .
\tag{5}
$$

The product is written left to right in increasing $s$. A string $120$ means $(f(0),f(1),f(2))=(1,2,0)$. The multi-index $I$ runs through **ordered** flavor triples, and the rightmost baryon in each summand is a state. In particular $E$ extracts $z^3$ in the indicated OPE. With these conventions the null is

$$
\begin{aligned}
0={}&\Big[
D_2^3-64D_6-2D_4D_2-4D_3^2\\
&+\tfrac{17}{9}D_2 h_2^2+\tfrac{10}{9}D_3 h_2h_1
 +\tfrac{28}{9}D_2h_3h_1+\tfrac89D_4h_1^2\\
&-\tfrac{184}{3}h_4h_2-\tfrac{200}{3}h_5h_1-\tfrac{200}{9}h_3^2\\
&-6D_2P_{22}+24P_{33}+144P_{42}-8(C_{120}-C_{201})
\Big]\mathbf{1}-4(E-\bar E).
\end{aligned}
\tag{6}
$$

Every summand after $D_2^3$ belongs to $C_2$ by the mode indices. In particular a $D_2$ on the left preserves $C_2$ by the ideal property for the $(-1)$ product. Higher negative products are $(-2)$ products of derivatives up to scalars. The first term gives $8[T]^3$. The exchange $x\mapsto y,\ y\mapsto-x$ with dual indices sends $J\mapsto-J^{\mathsf t}$ and $E\mapsto-\bar E$, explaining the even combination in (6).

## 4. Exact verification of (6)

The vector on the right of (6) is closed of ghost number zero. Its projection is obtained simply by using the matter Virasoro modes. Each negative ghost Virasoro mode strictly raises ghost-sector weight, and the remaining operators act on matter alone.

Here are the calculation rules for reproducing the finite certificate in `verify_all.py`. Use ordinary commutative polynomials in the creation symbols, with $\operatorname{tr}$ now over color. Write a trace product as a sorted list of cyclic words in the letters $X_{ij}$. Cyclic rotation and permutation of traces are the only identifications needed. Empty traces evaluate to $N$.

**Virasoro and abelian modes.** For $D_m$ multiply by $\sum_{i=0}^{m-1}(2i-m+1)\operatorname{tr}X_{i,m-1-i}$ and add the derivation shifting any one $x_r$ or $y_r$ to index $r+m$ with factor $2r+m+1$. For $h_m$ the multiplication coefficients are all $1$ and the shift factors are $+1$ on $x$ and $-1$ on $y$. These follow from the vacuum action and the commutators with creation modes.

**Flavor modes.** In a product of $J_{-m}$ modes, keep a color pairing from each $y$ slot to its $x$ slot and a flavor pairing from $x_s$ to $y_{f(s)}$. Apply modes from right to left. A mode either creates its pair at indices $i,m-1-i$, or contracts its $y$ with a pre-existing $x_r$ and creates $x_{r+m}$, or contracts its $x$ with $y_r$ and creates $-y_{r+m}$. Splice the pairings across each contraction. Closed color and flavor loops are worth $N$ and $F$. Alternating the remaining flavor and color pairings spells out the traces. For instance $P_{ab}$ has the transposition pairing.

**Baryons.** For $E$, expand the product of epsilon tensors as the signed sum of six color pairings, with identity flavor pairing. Contract any $r$ of the three $x$ slots against distinct $y$ slots, with factor $(-1)^r$. The remaining $y$ indices are zero, and the remaining $x$ indices sum to $3+r$. This accounts for the poles before coefficient extraction. Equivalently, with $X(z)=\sum_{i\ge0}X_{i0}z^i$, the polynomial is

$$
[z^3]\big(6e_3(X(z))-24z^{-1}e_2(X(z))+120z^{-2}e_1(X(z))\big),
$$

where $e_i$ are elementary symmetric functions. The checker compares both expansions. The vacuum pole of order three is $-720$ for the ordered sum. Replacing every $X_{ij}$ by $-X_{ji}^{\mathsf t}$ sends this vector to $-\bar E$.

**Color modes.** For a nonempty matrix word $A$ and a spectator trace product $G$, use the row

$$
R_m(A,G)=\sum_{a,b}(K^\circ)^a{}_{b,-m}\big(A^b{}_a G\big)\in U .
\tag{7}
$$

The current acts on the entire polynomial in parentheses. For the full $K$ its creation part is $\sum_{i=0}^{m-1}\operatorname{tr}(X_{i,m-1-i} A)G$. Write $X^+=X_{r+m,s}$ and $X^-=X_{r,s+m}$ for $X=X_{rs}$. Each occurrence $A=BXC$ contributes

$$
\big(\operatorname{tr}B\,\operatorname{tr}(X^+ C)
-\operatorname{tr}(B X^-)\operatorname{tr}C\big)G .
$$

Each occurrence in $G=\operatorname{tr}(XB)G'$ contributes

$$
\big(\operatorname{tr}(A X^+ B)-\operatorname{tr}(A B X^-)\big)G'.
$$

These formulas express the same two single contractions as for the flavor modes with color indices left open. Finally subtract $h_m((\operatorname{tr}A)G)/N$. The checker also constructs (7) directly by slot pairings, linking the new color slot into the cycle $A$.

For elimination, order monomials first by total number of letters, then by the number of letters $X_{0j}$ in traces of length at least two. The leading term of (7) is $\operatorname{tr}(X_{0,m-1}A)G$ with coefficient one. Every other term strictly decreases one of the two counts in lexicographic order. Pivot on any such occurrence, subtracting the corresponding multiple of (7). The checker uses the lexicographically greatest monomial to break ties and the first eligible canonically rotated trace in it.

For (6) this gives **89 initial monomials, 46 rows and zero residual**. The checker recomposes the original polynomial from those rows using the second implementation. Since every row belongs to $U$, (2) proves (6). There is no need to assume that trace words are independent or that the reduction detects all relations in $M/U$. This is a sufficient certificate for the one vector.

One way to find the coefficients is to include the baryon pair and current descendants with a derivative, project to charge-conjugation invariants and solve for the reduced stress cube by linear elimination. Equation (6) gives the coefficients directly, so the verification does not depend on the search.

## 5. Separating the stress power from all of $C_2$

Now allow every $N\ge3$. Put

$$
m=\lfloor N/2\rfloor+1,\qquad p=2m,\qquad q=N,\qquad
t=\frac{N}{2}-\frac{q^2}{2\kappa}=\frac{2N+1}{4}.
$$

The baryons have $S_0$ weight $t$ by (3). Use Virasoro indexing $S(z)=\sum_r S_r z^{-r-2}$ and the same convention for $T_H$. We use the following numerical linear functionals on weight $p$, taking the coefficient of the vacuum after applying the displayed operators,

$$
\begin{aligned}
\Phi_j&=\langle0|\, U_j H_1^{p-2j},\\
U_0&=1,\qquad U_1=S_2,\qquad
U_2=S_2^2-\frac{3}{4N}\sum_A I^A_2 I^A_2 .
\end{aligned}
\tag{8}
$$

Use $j=0,1$ for odd $N$, and also $j=2$ for even $N$. Here $\langle0|$ is weight-zero projection, so no nondegenerate form is required. Each functional is invariant under horizontal flavor and preserves ghost number up to this projection. Weight zero consists of the vacuum alone, which survives since it cannot bound at that weight.

### 5.1. Products of neutral factors

For $H_0 a=0$ the mode commutator gives

$$
[H_1,a_{(-2)}]=(H_1 a)_{(-2)}.
\tag{9}
$$

Thus repeated application of $H_1$ to a $C_2$ product of two neutral factors keeps it in the span of such products. At weight zero this span vanishes. At weight two it consists of derivatives of weight-one currents, annihilated by $\langle0|S_2$. Indeed the neutral weights are integers, and the only weight-one invariants are the flavor currents. An adjoint ghost alone is not invariant.

At weight four, modulo total derivatives, the neutral products are spanned by $H_{-2}v$ and $I^A_{-2}v$ for $v$ of weight two. This follows from the weight sum three of the two factors and skew symmetry, which interchanges the two entries of a $(-2)$ product up to a sign and derivatives. We check all these terms against $U_2$.

**Current products.** $H_{-2}$ commutes with $U_2$. For $I^B_{-2}$, commute the positive modes left of it to the right. The $S_2^2$ term contributes zero because $[S_2,I^B_{-2}]=2 I^B_0$ and $I^B_0$ commutes with $S_2$ and kills the vacuum. For $k=-N$ the other term uses

$$
\langle0|\sum_A I^A_2 I^A_2 I^B_{-2}
=(4k+2F)\langle0| I^B_2=0 .
$$

The two central terms give $4k$, and commuting the remaining zero mode through gives the adjoint Casimir $\sum_A[I^A,[I^A,I^B]]=2F I^B$ in trace normalization.

**Derivatives.** Use $\langle0|S_1=0$ on weight one, since the traceless currents are $S$-primary and $H$ commutes with $S$. Using $[S_2,L_{-1}]=3S_1$ gives $\langle0|S_2^2 L_{-1}=3\langle0| S_3$. Similarly

$$
\langle0|\sum_A I^A_2 I^A_2 L_{-1}
=4\langle0|\sum_A I^A_1 I^A_2
=4N\langle0|S_3
$$

by the Sugawara expansion of (3). Modes of index zero or negative on the left contribute zero. These two terms cancel in (8).

It follows that all the chosen probes vanish on $(-2)$ products of neutral factors. In particular they vanish on total derivatives of neutral states. This argument has required no information about high-weight neutral generators.

### 5.2. Exhaustion of charged contributions

Only opposite charges can contribute. We can restrict to ghost number zero in both factors by the vanishing of negative ghost-number cohomology. The color center forces charges to be multiples of $N$, and a charge of absolute value $d$ costs weight at least $d/2$. At this minimum for $d=N$ the only invariants are the baryons, by the alternating color tensor. In $a_{(-2)}b$ the two weights must sum to $p-1$, which is $N$ for odd $N$ and $N+1$ for even $N$. Since the excess above the minimum in each factor is an integer, one factor must be a minimal baryon. Up to derivatives we can put it on the left. Flavor invariance lets us retain just the singlet part of the product by averaging over the compact flavor group.

For odd $N$, the only contribution up to scale is therefore the contracted $B_{(-2)}\bar B$. For even $N$ the opposite factor has weight $N/2+1$. We detail its possible flavor components so that no strong-generation hypothesis enters the argument.

Take the left factor to have positive charge. At ghost number zero no ghost pair fits in the one extra unit of weight. The right factor is either $N$ copies of $y$ with one derivative, or $N+1$ copies of $y$ and one $x$ at their lowest modes. In the first case antisymmetrizing the $N$ flavor indices to pair with $B$ gives only $\partial\bar B$. In the second, the color contractions consist of one $x,y$ pairing and one epsilon. This is the first fundamental theorem for the special linear group, or follows by converting the one fundamental to $N-1$ duals with epsilon and expanding two epsilon tensors. Write $M^i{}_j=\sum_a x_0^{ai}y_{0,aj}$ for the commuting variables in this count. Flavor pairings with $B$ reduce to the trace of $M$ times $\bar B$, or $M$ acting on one index of $\bar B$ and then antisymmetrizing. These are proportional by

$$
M^i{}_{[j_0}\bar B_{j_1\ldots j_N]}=0,
$$

which follows by alternating $N+1$ color covectors in dimension $N$ and can be contracted with $i=j_0$. All flavor contractions here are ordinary pairings because there are equal numbers of upper and lower indices. The state $H_{-1}\bar B$ supplies the trace term and differs from its commuting product only by a one-derivative term. Thus after singlet projection the two possibilities are covered by $\partial\bar B$ and $H_{-1}\bar B$. The count bounds the entire space of cochains at these degrees, so also bounds the closed representatives.

Move the derivative to the first factor modulo total derivatives, and use $[H_{-1},B_{(-2)}]=q B_{(-3)}$. The even case therefore contributes at most the span of

$$
\sum_I B^I_{(-3)}\bar B_I,\qquad
H_{-1}\sum_I B^I_{(-2)}\bar B_I .
\tag{10}
$$

The opposite orientation gives the same probe span, since charge conjugation leaves (8) invariant and exchanges the two charges. This proves exhaustion of all contributions relevant to the tests.

### 5.3. Exact responses and separation

Define $A_j=\Phi_j(L_{-2}^m\mathbf{1})$. In (3) expand the commuting Virasoro contributions. To reach the vacuum with $H_1^{p-2j}$ only $m-j$ factors of $(T_H)_{-2}$ can occur, and only their all-$H_{-1}$ term can contribute. Indeed $[(T_H)_{-2},H_{-r}]=rH_{-r-2}$ for $r>0$. Such a commutator leaves a mode that $H_1$ cannot remove, whereas acting on the vacuum gives $H_{-1}^2/(2\kappa)$. The Virasoro relation

$$
S_2 S_{-2}^j\mathbf{1}=j\big(c/2+4(j-1)\big)S_{-2}^{j-1}\mathbf{1}
$$

and $I^A_2 S_{-2}^2\mathbf{1}=0$ then give

$$
A_j=\binom mj(p-2j)!(\kappa/2)^{m-j}
\prod_{l=0}^{j-1}(l+1)(c/2+4l).
\tag{11}
$$

To evaluate the baryon pair put $W(z)=\sum_I Y(B^I,z)\bar B_I$. Its vacuum coefficient is $b z^{-N}$ with $b=(-1)^N N! F!/(F-N)!$ by complete contraction. Primary commutators give

$$
H_1 W=qz W,\qquad S_2 W=z^2(S_0+t)W,\qquad
\sum_A I^A_2 I^A_2 W=2Nt\,z^4 W .
$$

For the middle identity subtract $z^2$ times the $S_0$ commutator from the $S_2$ commutator. The $Y(S_{-1}B,z)$ terms cancel, and the right state has $S_0$ eigenvalue $t$. For the last identity use the quadratic Casimir on the affine primary, equal to $2Nt$ by (3). Applying $S_2$ twice and projecting to weight zero gives the factor $t(t+2)$ because $[S_2,S_0]=2S_2$. Hence the weight $p$ coefficient of $W$ gives the response vector $b B_j$ with

$$
B_j=q^{p-2j}d_j,\qquad
(d_0,d_1,d_2)=(1,t,t(t+\tfrac12)).
\tag{12}
$$

Here the weight $p$ coefficient is $[z^{p-N}]W(z)$. For the second vector of (10), commuting past $H_{-1}$ multiplies this response component by $(p-2j)\kappa/q$. The uncommuted term projects to zero. Thus after dividing componentwise by $B_j$ the entire possible $C_2$ response is constant in $j$ for odd $N$ and affine in $j$ for even $N$.

In the same coordinates normalize the stress response to start at one. Equations (11)–(12) give

$$
r_j=\frac{A_j B_0}{A_0 B_j},\qquad
r_0=1,\qquad r_1=\frac{2N-1}{2m-1},\qquad
r_2=\frac{(2N-1)(2N-3)}{(2m-1)(2m-3)} .
\tag{13}
$$

All denominators used are nonzero. For odd $N$ the first difference is $2(N-m)/(2m-1)>0$. For even $N$ the second difference is

$$
1-2r_1+r_2=\frac{4(N-m)(N-m+1)}{(2m-1)(2m-3)}>0,
$$

since $m<N$ for every $N\ge3$. This proves (1). In particular the $N=3$ square gives ratios $(1,5/3)$ and the $N=4$ cube gives $(1,7/5,7/3)$. The latter second difference is $8/15$.

These scalar tests also prove the assertion about quotients. If the stress power entered $C_2$ in a nonzero conformal quotient, lift the factors of that expression to $V_N$ and take the homogeneous component of the difference. The kernel would contain this difference, hence every vacuum multiple obtained by (8). The separating linear combination above produces a nonzero vacuum multiple, impossible in a proper ideal. The cubic identity itself passes to quotients.

### 5.4. A constraint on the form of a null

For any $m>0$, $\langle0|H_1^{2m} L_{-2}^m\mathbf{1}=(2m)!(\kappa/2)^m\ne0$. By (9), a nilpotency relation cannot use only $C_2$ products of individually neutral fields. In particular the affine flavor subalgebra alone cannot supply the SQCD null. For $N=m=3$ the full three normalized ratios in (13) become $(1,1,1)$. The actual first response is $-524880=(-720)3^6$. This fixes the coefficient of the even ordered baryon combination $(E-\bar E)/2$ to one in an expression for $L_{-2}^3\mathbf{1}$ modulo neutral $C_2$ products. Equation (6) realizes that prediction. The matching responses alone would not establish the identity.

## 6. Reproduction and limits

Run `OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py`. All computations use integers and exact fractions. The table in `null_terms` and `TABLE` implements (4)–(6). The second half of the program checks (11)–(13), the commutator cancellations and the cleared polynomial identities. After cancellations in `identities` the degrees are at most eight in $N$ and two in $m$, so the grid of ten by three distinct arguments is sufficient by polynomial interpolation. The inequalities follow from $m<N$ as above. Seven corruptions of (6) fail the specified reduction test, and two false lower-bound claims fail the response test. A nonzero formal residual by itself is not used as a nonmembership proof.

The verifier covers the finite coefficient calculations. The cohomological reduction, the exhaustion of potential $C_2$ factors and the interpretation of the calculations are proved in the text. The result leaves open the exact indices for $N\ge4$ and the classification outside this family.

