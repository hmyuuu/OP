# PC-90329 — exact exclusions at the dimension-33 threshold

## Result and scope

Let $C$ be an eleven-qubit code of dimension $K$ and projector $P$.
Assume $PeP=c_e P$ for each tensor product of $I,X,Y,Z$ of weight
at most two, meaning that the distance is at least three.
A **Pauli check** means a nonidentity Pauli acting as
a scalar on $C$, with the sign chosen so it fixes $C$ pointwise. Independence
is over $\mathbb F_2$ modulo phases. Checks necessarily commute.

**Theorem.** If $K\ge33$, then all the following hold.

1. Every Pauli check has weight at least five. In fact, for
   $`A_i=\sum_{\mathrm{wt}(a)=i}(\mathrm{Tr}(Pa)/K)^2`$, we have $A_3+A_4\le 742/747 < 1$.

2. There are at most two independent Pauli checks. Equivalently, every
   stabilizer code containing $C$ has dimension at least $512$.
3. $C$ cannot contain nine distinct Pauli translates of the same
   four-dimensional stabilizer code.

The first two conclusions are analytic. The third uses a small exhaustive
binary enumeration. No purity, additivity, or codeword-stabilized (CWS)
hypothesis is imposed. In particular a CWS code exceeding 32 must have
classical word set of affine dimension at least nine. We also obtain
**$K_\mathrm{CWS}\le40$** by a parity argument in §1.1. A union of translates
of a common stabilizer code of dimension at least four cannot exceed 32.
Section 4 gives a dimension-32 example with six independent checks,
one of weight four, that splits into eight such translates.

The original unrestricted existence question remains open here. The argument
also gives a short proof of the previously certified upper bounds 42 and 41
(pure), and necessary numerical restrictions for rank 42.

### Background

I used [Anglès Munné and Huber, §§2–4, Table 1 and Eq. (40)](https://arxiv.org/pdf/2603.19901)
for the reference bounds and the Pauli enumerator conventions. Here all
$A_i$ are divided by $K^2$ relative to their Eq. (4). For the stabilizer
and CWS setting see [Calderbank, Rains, Shor and Sloane](https://arxiv.org/pdf/quant-ph/9608006)
and [Rigby, Olivier and Jarvis](https://arxiv.org/pdf/1907.04537).
The proof below does not require an SDP solver or a heuristic search.

## 1. A shadow inequality with the impurity retained

Write $D=2048$, $x_a=\mathrm{Tr}(Pa)/K$, so that
$`P=(K/D)\sum_a x_a a`$, $A_0=1$, $\sum A_i=D/K$.
Set $\widetilde P=Y^{\otimes11}\overline P Y^{\otimes11}$, where the
bar denotes entrywise conjugation. This spin flip multiplies a Pauli
of weight $i$ by $(-1)^i$, giving the quantum shadow enumerator of
[Rains](https://arxiv.org/abs/quant-ph/9611001) (whose nonnegativity yields $f \ge 0$ below; inequality (2) controlling impure error-image overlap is new). Let $\mathcal{E}$ consist of the identity
and the 33 single-site errors. Put

```math
F=\sum_{e\in\mathcal{E}} ePe,\qquad f=K^{-1}\mathrm{Tr}(\widetilde P F),
\qquad L_i=34-4i .
```

Indeed $`\sum_e eae=L_i a`$ by counting anticommutations. Consequently

```math
f=\frac K D\sum_i(-1)^i L_i A_i,\qquad
\frac1K\mathrm{Tr}(F^2)=\frac K D\sum_i L_i^2 A_i=34+4A_1+2A_2.
\tag{1}
```

For the last equality take any encoding isometry $V$ with range $C$.
The concatenation $`W=[eV]_{e\in\mathcal{E}}`$ satisfies
$WW^\dagger=F$ and $W^\dagger W=G\otimes I_K$, where
$`G_{eh}=\mathrm{Tr}(Peh)/K`$ by Knill–Laflamme. In
$\mathrm{Tr}G^2$, each single Pauli occurs four times up to phase
among ordered products, and each weight-two Pauli twice.

For an impure code the error images may overlap. The following bound
controls that overlap without assuming $F$ is a projector.

```math
f\le \lambda_{\max}(G_1)\le 1+\sqrt{A_1+2A_2},
\tag{2}
```

where $G_1$ deletes the identity row and column. To prove the first
inequality, put $T_{eh}=\mathrm{Tr}(\widetilde P e P h)/K$.
This is a positive semidefinite Gram matrix using the blocks
$P e\widetilde P/\sqrt K$, and $\mathrm{Tr}T=f$. Its identity-to-single
entries vanish. Indeed the spin flip conjugates the trace
$\mathrm{Tr}(\widetilde P P e)$ and also maps it to
$-\mathrm{Tr}(P\widetilde P e)$, the negative of its conjugate.
By Cauchy–Schwarz in the state $\widetilde P/K$,

```math
f^2\le \mathrm{Tr}(\widetilde P F^2)/K
=\sum_{e,h}G_{eh}T_{eh}
=\mathrm{Tr}(G^{\mathsf T}T)\le\lambda_{\max}(G_1) f .
```

For the equality we used $PehP=G_{eh}P$. For the last inequality
only the two diagonal blocks of $G^{\mathsf T}$ contribute, and
$`\lambda_{\max}(G_1)\ge1`$ by its diagonal. The case $f=0$ is immediate.

For the second inequality, take a unit vector with blocks $v_j\in\mathbb C^3$
at the eleven sites, and $`p_j=\Vert v_j\Vert ^2`$. In $v^\dagger(G_1-I)v$
the coefficients of the three single-site expectations at $j$ are,
up to sign, $`i\overline v_j\times v_j`$. Their squared norm is
$`p_j^2-|v_j^{\mathsf T}v_j|^2\le p_j^2`$. The nine coefficients of the
two-site expectations at $j<k$ are
$`2\mathrm{Re}(\overline v_{j,\alpha}v_{k,\beta})`$, with squared norm
at most $`4p_jp_k`$. Weighted Cauchy–Schwarz gives the square of the
Rayleigh quotient at most
$`(A_1+2A_2)(\sum p_j^2+2\sum_{j<k}p_jp_k)=A_1+2A_2`$.

Now $`g_i=(-1)^i L_i-3+L_i^2/4`$ is exactly

```math
(320,192,192,96,96,32,32,0,0,0,0,32).
```

Substituting (1) yields the identity

```math
f-1=-\tfrac{13}{2}-A_1-\tfrac12 A_2+\frac K{2048}\sum_i g_i A_i .
\tag{3}
```

All gaps $g_i$ are nonnegative. For $K\ge33$, with
$`u=\sqrt{A_1+2A_2}`$, we obtain

```math
u\ge f-1\ge -\frac{43}{32}+\frac{67}{32}A_1+\frac{83}{32}A_2+
\frac{99}{64}(A_3+A_4)+\frac{33}{64}(A_5+A_6+A_{11}).
\tag{4}
```

The first two nonconstant terms dominate $83u^2/64$, and
$u-83u^2/64\le16/83$. This proves the claimed $742/747$.
We will also use $A_2\le51/19<3$, obtained from (4) with
$u\le1/4+u^2$.

A weight-three or weight-four check would contribute 1 to $`A_3+A_4`$.
A weight-two check would give $A_2\ge1$ and make $G_1$ singular
because two single errors act identically up to sign on the code.
Since $`\mathrm{Tr}(G_1-I)^2=2A_1+2A_2`$, the eigenvalue $-1$
of $G_1-I$ gives

```math
f-1\le\sqrt{2A_1+2A_2-1}\le A_1+A_2 .
```

This contradicts (4), already at $`A_1=0,A_2=1`$.

A weight-one check would factor off a fixed qubit, giving a ten-qubit
code of the same dimension. For clarity let $a_i$ be its normalized
enumerator. Summing conjugation signs over errors of weight $j$ gives
the coefficient $K_j(i)$ of $z^j$ in
$(1+3z)^{10-i}(1-z)^i$. Expanding $P$ and using detection gives
$`\sum_i K_j(i)a_i=1024a_j/K`$ for $j=0,1,2$. But
$`13+K_1(i)+K_2(i)=8(i-7)(i-8)\ge0`$ on the integers. Hence

```math
448+336a_1+240a_2\le (1024/K)(13+a_1+a_2),
```

impossible at $K\ge33$. This proves part 1.

**Endpoint check.** For pure codes (2)–(3) give $K\le208/5$.
At $K\ge43$, (3) gives $f-1\ge 7/32+(113/64)u^2$,
inconsistent with (2). At $K=42$ one needs
$55u^2-32u+2\le0$, in particular $u\ge(16-\sqrt{146})/55$.
This inequality still admits, for example, $u=1/8$.
These checks give no integer improvement of the unrestricted bound.

### 1.1 Odd-cardinality obstruction for CWS codes

A CWS code is spanned by a subset of the common eigenbasis of a maximal
commuting Pauli group $S$ (each word $W_i|S\rangle$ is a joint
eigenvector of $S$, covering all CWS codes, standard form or not). A Pauli outside $S$ (ignoring phases) anticommutes with a
member, so has zero diagonal in this eigenbasis. A nonidentity member
of $S$ of weight at most two would have to be scalar on the selected
words by detection. By part 1 this is impossible for $K\ge33$.
Thus the code and every selected basis state are pure for errors of
weight one and two.

Write $`H(A)=3(A_3+A_4)+A_5+A_6+A_{11}`$. For any such pure projector
of rank $m$, (3) gives

```math
f=-11/2+(m/64)(10+H(A)).
```

For one basis state its enumerator $N_i$ just counts elements of $S$
of weight $i$, since the expectations on $S$ are signs. Nonnegativity
of $f$ gives $H(N)\ge342$. For an odd number $K$ of basis states
every trace on $S$ is an odd integer, so $`A_i\ge N_i/K^2`$.
On the other hand $f\le1$ for a pure code by (2). At $K=41$ this
would give

```math
342\le K^2 H(A)\le K(416-10K)=246 .
```

The pure bound already excludes larger dimensions, proving the CWS claim.

## 2. Three independent checks are impossible above 32

Suppose $K>32$ and choose **any** three independent checks.
Their joint $+1$ space $H$ has dimension 256. Each single-site
error has a syndrome in $\mathbb F_2^3$ recording anticommutation
with the checks. Products of two errors of the same syndrome preserve $H$.

### 2.1 Four commuting errors force six zero compressions

Take four distinct, mutually commuting members $`e_0,e_1,e_2,e_3`$ of
$\mathcal{E}$ with the same syndrome, on distinct sites apart from the
possible identity. On $H$ the three commuting involutions
$`U_j=e_0e_j`$, $1\le j\le3$, have eight joint eigenspaces of dimension
32. Indeed every nonempty product is a nonidentity Pauli of weight at
most four, independent of the chosen checks by part 1. The equal
dimensions follow by taking traces of the stabilizer projectors.

For a sign vector $`s\in\{\pm1\}^3`$, compress its joint spectral projector
to $C$. The result is

```math
2^{-3}\left[b(s)I_K+s_1s_2s_3 M\right],
\qquad b(s)=1+\sum_j b_j s_j+\sum_{j<k} b_{jk}s_js_k .
```

This follows because $U_j$ and $`U_jU_k`$ have weight at most two,
and $`M=V^\dagger U_1U_2U_3V`$. Every compression is positive semidefinite
and singular (rank at most 32). On each fixed parity of $s$, $b(s)$
is therefore the negative of the least eigenvalue of the same signed
matrix $`s_1s_2s_3 M`$. It is constant there. Its average on each parity
is 1, hence all six coefficients vanish by character orthogonality.
Thus the four translated code spaces are pairwise orthogonal.

### 2.2 Five orthogonal error images already suffice

Suppose five errors $`e_0,\dots,e_4`$ of one syndrome have pairwise
orthogonal code images. They need not commute. For $x\in\mathbb F_2^4$
let $P_x$ project onto $`\prod_{j=1}^4(e_0 e_j)^{x_j} C`$, in fixed
order. All images lie in $H$, and images at Hamming distance one
or two are orthogonal by cancellation of Paulis up to phase. For each
$x$ the five vertices at distance at least three from it have mutual
distances one or two. Their projectors sum to at most $I_H$.
For $`R=\sum_xP_x`$ this gives

```math
(16K)^2/256\le\mathrm{Tr}R^2\le 2\mathrm{Tr}R=32K .
```

Thus $K\le32$. Repeated projectors at large distance would not
invalidate the trace argument.

### 2.3 Syndrome counts

At a site the three nonzero Pauli labels have syndromes $x,z,x+z$.
Call the site rank 0, 1, or 2 according to the binary rank of $x,z$.
Let $a$ be the number of rank-two sites. If $a\le7$, the identity
and a zero-syndrome error at each of four distinct sites give five
orthogonal images by applying §2.1 to each four. Thus $a\ge8$.

For a rank-two site the syndromes are the nonzero vectors in a plane
with normal $n=x\times z$ over $\mathbb F_2$. These normals sum to
zero since their three components summed across sites are the three
pairwise symplectic products of the checks. Rank-zero and rank-one sites
have zero cross product. For each nonzero syndrome $s$, the number
$r_s$ of rank-two sites contributing $s$ therefore has parity $a$,
by summing $1+n\cdot s$ modulo two. Also $`\sum_{s\ne0}r_s=3a`$.
Five sites in any one class are impossible. If $a=9,11$, each count
is at most 3, and if $a=10$, each is at most 4. Both contradict the sum.

Hence $a=8$. The three remaining sites each supply a zero-syndrome
axis $Z_j$, after local relabeling. By §2.1 with the identity, the
three $Z_j$ and their three pair products have zero compression.
If a site has rank zero, one may use *any* of its axes in this argument.
All zero-syndrome errors then give pairwise orthogonal images, including
errors on the same site since their product is a phase times the third.
A rank-zero site would give at least five images. All three sites must
therefore have rank one.

For each $s\ne0$, let $t_s$ count rank-one sites whose two remaining
axes have syndrome $s$. The seven class sizes $`r_s+2t_s`$ sum to 30.
Choose one of size at least five. If it touches at least four sites,
any two members on different sites extend to a quartet in §2.1. Two at
the same site have product proportional to its $Z_j$. Again §2.2
applies. The sole remaining possibility has $`r_s+t_s\le3`$ and
$`r_s+2t_s\ge5`$ with $r_s$ even, forcing $`r_s=0,\ t_s=3`$.

### 2.4 Three rank-one sites with the same syndrome

On these sites every check restricts, up to sign, to $III$ or $ZZZ$.
On the remaining eight sites the restricted checks commute and are
independent, since a dependence would give a check of weight at most
three. Thus for a given three-bit computational string the remaining
state lies in a space of dimension 32 determined only by its parity.

For the four even strings $x$, let $X_x$ and $Y_x$ be the
$32\times K$ encoding blocks at $x$ and its complement $\bar x$,
using a common basis for each parity. The vanishing single and pair
$Z$ compressions imply by the three-bit Fourier expansion that

```math
X_x^\dagger X_x=A,\qquad Y_x^\dagger Y_x=B,\qquad A+B=I_K/4 .
```

Indeed only the constant and full parity characters survive. For distinct
even $x,y$, the two-site matrix unit mapping the differing bits of
$y$ to those of $x$ also maps $\bar x$ to $\bar y$. By linearity of
detection,

```math
X_x^\dagger X_y+Y_y^\dagger Y_x=d_{xy} I_K,\qquad d_{xx}=1/4 .
\tag{5}
```

Set $p=\dim\ker A,\ q=\dim\ker B$. Both are positive since $K>32$.
On $\ker A$, the Gram blocks of the four $Y$'s are $`d_{yx}I_p`$,
and by (5) their images of this kernel are orthogonal to all their images
of its orthogonal complement. In particular $d=(d_{xy})$ is positive
semidefinite. If $h=\mathrm{rank}d$, the first images span
$hp$ dimensions and just one $Y$ supplies another $K-q-p$
dimensions, since $\ker B\perp\ker A$. Interchanging the roles gives

```math
hp+K-p-q\le32,\qquad hq+K-p-q\le32 .
```

Their sum contradicts $K>32$ if $h\ge2$.

If $h=1$, all $|d_{xy}|=1/4$. Every two-site marginal on the three
sites has uniform diagonal, and the two complementary off-diagonal
transitions $00\leftrightarrow11,\ 01\leftrightarrow10$ have modulus
$1/4$ by (5). Thus its purity is at least $1/2$. Since the one-site
expectations there vanish (the other axes have nonzero syndrome), Pauli
orthogonality gives at least $4(1/2)-1=1$ in $A_2$ per pair. This
would give $A_2\ge3$, contrary to §1. Part 2 follows.

For the CWS corollary, in a common stabilizer eigenbasis each word is a
binary joint eigenvalue label. Every linear functional constant on the
word set gives a check, with sign adjusted. An affine span of dimension
at most eight would give at least three independent checks.

## 3. Excluding nine translates of a four-dimensional stabilizer code

Here the finite computations in `verify_all.py` are part of the proof.
All binary sums in this section are XOR.

### 3.1 Reduction to packing in nine bits

A four-dimensional stabilizer code on eleven qubits has nine independent
checks. Their eigenspaces, labeled by $\mathbb F_2^9$, are precisely
its distinct Pauli translates. Suppose nine of them, labeled by $A$,
are contained in $C$. Their direct sum has dimension 36.
Let $B$ be the syndrome labels of the identity and single-site errors.

The map $`A\times\mathcal{E}\to\mathbb F_2^9,\ (a,e)\mapsto a+b_e`$ is
injective. Indeed a collision for different errors means $e^\dagger h$
maps one chosen eigenspace unitarily to another. Different input labels
contradict scalar compression. With the same input label, the scalar
must have modulus one and therefore the Pauli acts as a scalar on all
of $C$, contrary to §1. Thus $|B|=34$ and the sums $A+B$ are unique.

Moreover $B$ consists of zero and eleven disjoint triples
$`\{x,z,x+z\}`$. The checks commute, so over $\mathbb F_2$

```math
\sum_{b\in B} b=0,\qquad \sum_{b\in B}bb^{\mathsf T}=0.
\tag{6}
```

Each triple contributes $xz^{\mathsf T}+zx^{\mathsf T}$ to the second
sum, giving the symplectic commutation matrix. Both conditions survive
any invertible linear change of label coordinates.

Translate $A$ to contain zero. Its dimension of span is at most eight.
If at most six, its nine eigenspaces have three common independent checks,
contradicting §2 **applied to their direct sum**. We need consider only
dimensions seven and eight.

In dimension seven, project onto the two quotient bits. Equation (6)
implies that the number in each of the four fibers of $B$ is even.
Indeed the mixed entry gives even count at 11, the diagonal entries
then give even counts at 10 and 01, and the total is even. One fiber
has size at least ten. Within that fiber the allowed differences are
outside $A+A$. After an affine change of coordinates on $A$ the
nine words are zero, the seven unit vectors and a vector of weight
3, 5 or 7. To see this, the unique nonzero affine dependence has even
size 4, 6 or 8. Place a point *outside* the dependence at zero
(such a point always exists), omit one point of the dependence and
use the remaining seven as a basis. The omitted vector now has the
claimed odd weight.

For these three odd weights, `can_pack_7` checks the graph on 128
vertices with adjacency $x+y\notin A+A$. No ten-clique exists.
A prospective clique can be translated to contain zero. Recursion adds
one adjacent vertex at a time, pruning only by size and a proper greedy
coloring of the remaining graph. As a control, the first graph admits
a nine-clique.

### 3.2 Two binary slices

In dimension eight, identify the span with the even-weight vectors $U$
of length nine by sending the eight nonzero basis words of $A$ to
$`e_i+e_9`$, $1\le i\le8$. The forbidden nonzero differences $A+A$
are exactly all weight-two vectors. Write the last quotient bit separately,
so $B\subset U\times\mathbb F_2$ has slices $`C_0,C_1`$. Each has minimum
distance at least four, even size and XOR zero by (6), using the mixed
entries with the quotient bit and the total XOR. Their binary Gram
matrices $`G(S)=\sum_{v\in S}vv^{\mathsf T}`$ are equal.
Translating a slice preserves its Gram because its size is even and its
XOR is zero.

Of the eleven triples, each either lies wholly in the zero slice or
gives a pair $x,y\in C_1$ and its difference $x+y\in C_0$.
Thus $C_1$ has a perfect matching, and $C_0$ comprises zero, the
distinct matching differences, and the remaining disjoint triples.

Let $m$ be the larger slice size, and $a$ its number of unordered
pairs at distance eight. Such pairs form a matching, since two distinct
distance-eight neighbors of a word are at distance two from each other.
Sum the squares of the 45 character sums of weights one and two. For a
difference of weight $i=0,4,6,8$, the sum of those characters is

```math
(9-2i)+\big((9-2i)^2-9\big)/2=45,-3,-3,13
```

respectively. Every character sum is congruent to $m\pmod4$ by XOR
zero. Hence

```math
45(m\bmod4)^2\le 48m-3m^2+32a,\qquad 2a\le m .
```

The only possibilities are $m=18,a=9$ and $`m=20,a\in\{8,9,10\}`$.

### 3.3 Reproducible enumeration

The following specifies the exhaustive search, including the symmetry
reductions. A word is an integer with nine bits, coordinate zero least
significant.

* **Generate the larger slice.** Each distance-eight pair has difference
  $511\mathbin{\mathrm{xor}}2^i$ for some direction $i$.
  Sort the nine direction multiplicities in decreasing order by permuting
  coordinates. Enumerate every such partition of $a$. Translate to put a
  direction-zero pair at $(0,510)$. Take directions in order, smaller
  endpoint first, sorting those first endpoints within a direction.
  All cross-pair distances and all distances involving unpaired words
  must be 4 or 6. Maintain the intersection of the corresponding allowed
  sets. The zero, two or four remaining words must XOR to the XOR of the
  pair differences. The last word is determined. This is `candidates`.
* **Remove symmetries.** At early depths we order bits of the next
  smaller endpoint within coordinate classes that have equal multiplicity,
  agree on every earlier word and exclude the current direction.
  Put ones at lower indices first. Swapping an inversion preserves earlier
  words and the direction counts, and decreases the next endpoint or
  gives an even smaller endpoint after reordering the pairs. Thus a
  lexicographically least normalized representative survives. After
  generation, `same` merges codes only when it finds a coordinate
  bijection and translation giving identical word sets. Partial projected
  multisets prune this bijection search. Signatures alone never merge codes.
* **Larger slice $C_1$.** Pair the first remaining word with each
  possible partner. Retain exactly the branches whose differences have
  distance at least four from zero and each other. For the remaining
  $k=11-m/2$ internal triples the residual Gram is $G(C_1)$ plus
  the Gram of the differences. A triple $`\{x,y,x+y\}`$ contributes
  $x\wedge y=x y^{\mathsf T}+y x^{\mathsf T}$, of rank two.
  Residual rank above $2k$ is impossible. At equality all remaining
  points must lie in the column space of the residual, since it lies
  in their span of dimension at most $2k$. For one triple its three
  points are exactly the nonzero vectors in this plane. For two,
  enumerate the first triple in increasing order, maintaining the distance
  constraints, and apply the one-triple test. Translating $C_1$ preserves
  the differences.
* **Larger slice $C_0$.** Try every point of the representative as the
  origin. Choose all disjoint collections of $m/2-6$ internal triples.
  Let $D'$ be the unused nonzero points. For every $d\in D'$ choose
  one pair $`\{x_d,x_d+d\}`$ in $C_1$, fixing the first at $`\{0,d\}`$
  by translation. Require all distances at least four. The remaining
  binary equation is $`\sum_{d\in D'}x_d\wedge d=G(C_0)+G(D')`$.

  For pruning, reduce this equation modulo the span of $u\wedge d$
  for unprocessed directions and a basis $u$ of $U$. This is necessary
  by bilinearity. At a leaf check equality. Each unordered pair needs
  only its smaller endpoint as $x_d$. The order of the directions
  affects only running time.

The counts below are generated from scratch. A matching is counted
before testing internal triples, and an origin direction set is counted
once per representative after deduplication.

| Larger size | Normalized leaves | Isometry classes | Matchings if larger is $C_1$ | Direction sets if larger is $C_0$ | Completions |
|---:|---:|---:|---:|---:|---:|
| 18 | 2658 | 5 | 76915 | 38 | 0 |
| 20 | 24 | 1 | 27792 | 0 | 0 |

This proves part 3. Any larger stabilizer constituent of dimension
$2^k\ge4$ can be subdivided into translates of one four-dimensional
stabilizer by extending its checks by $k-2$ independent commuting logical
Paulis. Consequently a union of translates of that larger constituent
with dimension above 32 would also contain nine forbidden translates.
For comparison, [Östergård, Baicheva and Kolev's binary code tables](https://users.aalto.fi/~pat/72.html)
were useful in exploration. The verifier takes no classification data as input.

## 4. Sharpness and verification

Here is an independent rank-32 witness. Use six checks with single-qubit
$X,Z$ syndromes given in decimal, bit zero indexing the first check.

| Site | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 | 9 | 10 | 11 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| $X$ | 15 | 13 | 4 | 7 | 12 | 1 | 2 | 6 | 10 | 16 | 28 |
| $Z$ | 22 | 19 | 27 | 9 | 17 | 20 | 24 | 32 | 33 | 45 | 36 |

The $Z$-syndrome row supplies the binary $X$ component of each
check, and the $X$-syndrome row supplies its $Z$ component. In
particular the last check is $I^{\otimes7}X^{\otimes4}$. Use the
Hermitian Pauli representatives and their joint positive eigenspace.
The six labels are
independent and symplectically orthogonal. The 33 nonidentity single-error
syndromes are nonzero and distinct. The verifier checks all 529 low
weights, finds 91 nontrivial logical Paulis of weight three, and computes
the stabilizer weight counts $1,1,8,24,24,6$ at weights $0,4,7,8,9,10$.
This code has a weight-four check and more than three independent checks.
Refining by three logical checks gives eight translates of dimension four.

Run from the directory containing the files (~18 s, ~22 MB peak RSS; `-O` is refused):

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1 python3 -IS -W error verify_all.py
```

Verbatim output is saved in [verification_output.txt](verification_output.txt).

The verifier uses only standard-library integers, bit sets and rational
arithmetic. It checks the scalar identities and finite parts of the
analytic proof, the witness and a deliberate failing control, then runs
the complete binary search. The general operator and rank arguments are
proved above. The script is not a formal proof assistant.

**Remaining gap.** Neither the shadow inequality nor these structural
exclusions determine whether a rank-33 projector without the excluded
features exists. In particular, arbitrary CWS word sets of affine
dimension 9–11 and general nonadditive codes remain to be addressed.
The numerical SDP experiments did not supply a stronger certified
integer bound. No numerical solver output is used as evidence of
nonexistence.
