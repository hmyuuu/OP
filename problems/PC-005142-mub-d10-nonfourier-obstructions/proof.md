# Two incident Butson transitions in dimension ten

**PC-5142 · Partial result.** In a set of at least four mutually unbiased bases of
$\mathbb C^{10}$, the pairs satisfying the condition below form a matching.
In fact, a triple with two such pairs has **no single further unbiased vector**.
Here a matching means that no two such pairs share a basis. The result
allows independent rephasing of the two transitions and an unrestricted
complex candidate for the further vector.

For two mutually unbiased bases of column vectors $A,B$, write
$`U=\sqrt{10}A^\ast B`$. Its entries have modulus one. A *cross ratio* of $U$ is
$`U_{ia}U_{jb}/(U_{ib}U_{ja})`$. Write $\mu_m$ for the complex $m$-th roots of
unity. The condition on a pair is that **either**

* all its cross ratios have odd order, or
* all its cross ratios lie in $\mu_{4\cdot101^e}$ for some $e\ge 0$.

The two pairs can use different alternatives and different exponents.
For a fixed $m$, having all cross ratios in $\mu_m$ is equivalent to
being able to turn the transition by row and column phases into a
$BH(10,m)$, a Hadamard matrix with entries in $\mu_m$. Indeed, dephasing makes the
first row and first column ones, and the resulting entries are cross ratios.
These conditions survive reversing the pair, permuting or rephasing vectors,
and common unitary or antiunitary changes of coordinates.

**A sharp four-column result.** For the fixed non-Fourier pair
$I,H_3/\sqrt{10}$, four columns of a monomial image of $H_3/\sqrt{10}$
can be unbiased to the pair, but they admit **no fifth orthogonal vector**
unbiased to it. Section 7 gives the two explicit four-column examples
and a two-parameter family of exclusions, including non-Butson matrices.
Here $H_3$ is catalogue matrix 3 of order ten. Section 8 extends the
specialization argument to parameter families and to orders having
sufficiently large extra prime factors.

## What the classification gives

Fix the central basis of a triple as the coordinate basis $I$. For counting,
fix the second basis as well. Count third bases as unordered sets of rays.
Require the condition on the fixed pair and on the transition from $I$
to the third basis. The transition between the two outer bases is free. The exact counts are

| Dephased class of the fixed transition from $I$ | Number of third bases |
|---|---:|
| Quaternary class 3 | 36 |
| Quaternary class 9 | 1 |
| Other quaternary classes | 0 |
| Fifth-root class | 2 |
| Any remaining class allowed above | 0 |

Class numbers 1 through 10 are the 1-based [Aalto quaternary catalogue matrix numbers](https://wiki.aalto.fi/spaces/QCHmatrices/pages/63546913/BH%2B4%2B10%2Bmatrices) (archival classification of Lampio, Szöllősi, and Östergård, [arXiv:1204.5164](https://arxiv.org/abs/1204.5164); note that Aalto places matrix 9 inside its class 7, and KTZ 2025 uses 0-based numbering and row convention where our matrices 3 and 9 correspond to KTZ matrices 2 and 9; here bases are columns of $H/\sqrt{10}$).
The verifier reproduces the classification by counting, including the unique
fifth-root class, numbered 11 here. No mixed fourth/fifth case occurs.
The nonproduct case is a single triple up to equivalence. Equivalence
allows a common unitary, rephasing and reordering individual basis vectors,
and permuting the bases. The counts in the table keep the two given bases
fixed and distinguish which one serves as the center.
(The Zauner triples arising from the $G_{10}$ family of Lampio, Szöllősi, and Östergård, which passes through matrices 7, 9, and 10, do not contradict this table: their quaternary Butson transition lies between the two non-identity bases, whereas the transitions from $I$ contain a $5\times 5$ Fourier block and a $-1$ cross ratio, outside the two-incident-Butson hypothesis.)

The matching theorem does not exclude a quartet on the strength of just
one such pair or two disjoint ones. Neither the existence of an
unrestricted quartet nor the value of $N(10)$ is decided.

### Relation to the sources

The `PC-5142` problem page lists the phased-Fourier construction paper of Cárdenes Wuttig and Tindall ([arXiv:2609.40311v1](https://arxiv.org/html/2609.40311v1), which does not treat dimension ten directly) and [Yang, Liu, Li and Deng, Theorems A and B](https://arxiv.org/html/2611.21188v2) (who give the dimension-ten Fourier and product-triple exclusions). The latter paper's symmetry-reduced rank certificate in §2.6 (*An independent second proof for eight classes*) inspired the last step below. [Best and Kharaghani, Table 1](https://arxiv.org/pdf/1209.4315) give the simultaneous quaternary triple, and Theorem 3 of that paper shows there are at most two mutually unbiased quaternary Hadamard matrices of order $2k$ for odd $k$. [Kharaghani, Tayfeh-Rezaie and Zaitsev (2025 preprint, Table 4 and Appendix B)](https://www.cs.uleth.ca/~hadi/research/regular-quat-2025-f-1.pdf) already classify the simultaneous-normalization quaternary counts (36 and 1, under 0-based numbering and row convention) and exhibit the same quaternary triple.

The issue here is that independent dephasing leaves **nine arbitrary relative phases**. What is new here—beyond the published simultaneous quaternary counts and triple in KTZ 2025 and Best–Kharaghani—is the classification allowing independent rephasing of both transitions, the general odd-order reduction to fifth roots (§1), the mixed fourth/fifth-root exclusion and the $4\cdot 101^e$ (and $4\cdot 101^e m$) valuation-lifting theorem (§§4 and 8), an independent exact characteristic-zero strong-unextendibility certificate for the quaternary triple and the resulting matching theorem (§6), and the sharp four-column and $D(u,v)$ nonextension obstruction (§7). Sections 1–6 prove the full-basis classification and matching statement; §7 uses the rank test of §3 independently of the lifting argument. No priority is claimed for the simultaneous quaternary example, its KTZ 2025 counts, or strong unextendibility of the simultaneous Best–Kharaghani triple (an unavailable web note with a title addressing that triple appeared in search snippets and was not opened).

## 1. Odd orders collapse to fifth roots

Let $H$ be a complex Hadamard matrix of order 10 over $\mu_m$ for odd $m$.
Use [Lam and Leung, Theorem 4.8 and Corollary 4.9](https://arxiv.org/pdf/math/9511209).
For at most two prime divisors every minimal vanishing sum is a rotated prime
cycle. With at least three, a minimal sum of any other kind has support at
least $(3-1)(5-1)+(7-1)=14$. Thus every quotient of two distinct rows
(entry by entry) consists of either two 5-cycles (type A) or a 3-cycle and a
7-cycle (type B). The same holds for columns. A rotated $p$-cycle means
all of $a\mu_p$, counted once.

Every triangle of rows has a single type. A quotient of two type A lists
takes at most four values modulo $\mu_5$, whereas a type B list takes at
least seven. A quotient of two type B lists takes at most four values
modulo $\mu_{21}$, whereas a type A list takes at least five. In this
argument quotients can be taken in the circle group modulo the indicated
subgroup. This excludes either mixed triangle. Hence all row pairs have
the same type.

We use a projection observation. If a set $S$ of columns is such that
rows from different groups are orthogonal when restricted to $S$, then
$`H\mathrm{diag}(1_S)H^\ast/10`$ is a block diagonal orthogonal projection.
Its block for a group of $b$ rows has trace $b|S|/10$, an integer.

**Type A.** Dephase the matrix. Modulo $\mu_5$, each row is constant 1 or
has a single nonidentity value on a set of five positions avoiding the
first column. Any two such nonempty sets must coincide. Otherwise they
intersect and each has an exclusive position. If the two values are
different, their quotient on the intersection is nonidentity and differs
from both exclusive quotients. If the values are equal, the exclusive
quotients are distinct inverses because the values come from the odd-order group $\mu_m/\mu_5$.
Both contradict the permitted form of a row quotient.

If there is a nonempty common set $S$, group rows by their value there.
Across groups the two 5-cycles separate onto $S$ and its complement,
so the projection observation makes every group size even. Compare one
column in $S$ to the first column. All value multiplicities modulo $\mu_5$
are even, and there is more than one value. Type A would give $5+5$.
Type B would give at least seven distinct values. Both are impossible.
Thus dephasing already gives fifth roots.

**Type B.** Set a reference row to ones by column phases. Modulo
$\mu_{21}$, normalize the majority value of every row to 1 by a row
phase. Each nonconstant row then has a single other value on three
positions. If two different such supports intersect in $s=0,1,2$
positions, their quotient has $6-2s$ or $6-s$ nonidentity entries.
None is in $\lbrace 0,3,7,10\rbrace$. So all nonempty supports coincide. As above,
different groups are orthogonal on that set, now by the separate 3-cycle.
A proper nonempty group would have $3b/10$ integral, which is impossible.
We are left with entries in $\mu_{21}$.

Split into ternary and seventh-root components. Each ternary row difference
has multiplicities $8,1,1$. Take the reference row to zero in additive
ternary notation and normalize the other rows to majority zero. Those nine
rows have the form $e_i-e_j$. Their pairwise differences have support at
most four, so also have majority zero. Two corresponding directed edges
must have the same start, the same end, or be reverses. A reversed pair
admits no third edge. Two sharing a start force every further edge to
share that start, and likewise for ends. The nine edges therefore make
a full star. By a common column translation and relabelling, the ten ternary
rows are $e_i$ for all $i$, or all $-e_i$.

Normalize the product of the ten seventh-root components in each row to
one, possible since $\gcd(10,7)=1$. In each row quotient the 7-cycle
contributes product one in this component. The 3-cycle contributes $a^3$
for its common seventh-root value $a$, forcing $a=1$. The two exceptional
ternary positions for rows $i,j$ are $i,j$, both in the 3-cycle. Thus the
seventh-root entries in column $i$ of rows $i,j$ agree for every $j$.
Every such column is constant in its seventh-root component, contradicting
the 7-cycle. This rules out type B and proves the reduction.

## 2. The finite input catalogue

Write $H_i$ for the unnormalized representatives in `verify_all.py`.
For comparison, the counts agree with [Lampio, Szöllősi and Östergård,
Theorem 5.1](https://arxiv.org/pdf/1204.5164) and [Lampio, Östergård and
Szöllősi, Table 2](https://arxiv.org/pdf/1707.02287).
Here is the independent completeness check.

Dephase and prescribe row two up to permutation of the final nine columns.
For fourth roots the multiplicities in exponent order are
$(a,5-a,a,5-a)$, $1\le a\le5$. For fifth roots each multiplicity is two,
by the cyclotomic polynomial. Enumerate every row starting with 1 orthogonal
to these two rows. Join orthogonal candidates. Each 8-clique supplies
$8!$ labelled completions. Counts for a fixed row two are as follows.

| Order | $a$ | Choices of labelled row two | Candidates | 8-cliques |
|---|---:|---:|---:|---:|
| 4 | 1 | 630 | 1728 | 12672 |
| 4 | 2 | 5040 | 1728 | 13824 |
| 4 | 3 | 7560 | 1728 | 13824 |
| 4 | 4 | 2520 | 1728 | 12672 |
| 4 | 5 | 126 | 0 | 0 |
| 5 | — | 22680 | 1075 | 288 |

The action of row and column permutations followed by dephasing describes
monomial equivalence. To find all equivalences, choose which source column
maps to the constant first column of the target. This fixes row phases
up to a scalar for each row permutation. While building the permutation
one row at a time, compare the multisets of columns on that prefix, each
normalized by its first entry. A mismatch cannot be repaired later.
At full length the columns are distinct rays, so the column permutation
is forced. This is `isos` in the verifier.

The ten quaternary representatives are pairwise inequivalent. Write
$G_i$ for the monomial unitary group preserving the column rays of $H_i$,
modulo scalar matrices. These eleven groups have orders

```math
16,48,720,8,48,16,5,16,20,20,50.
```

All project to row permutations injectively, as checked by the enumeration.
Summing $(10!)^2/|G_i|$ over each alphabet gives 8,632,479,744,000 and
263,363,788,800 dephased labelled matrices, exactly the clique totals.
Thus the lists are complete.

## 3. Alignments and a projective rank test

First consider the fourth- and fifth-root alphabets. After fixing $I$
and normalizing the first transition, the two transitions have the form

```math
H=H_i,\qquad B=\mathrm{diag}(z)G,\qquad
G_{ra}=(H_j)_{p(r),a},\qquad |z_r|=1.
```

To obtain the bases, divide these matrices by $\sqrt{10}$. Independent
dephasing of $B$ would remove $z$, but that would also change $H$. We
therefore keep $z$ as an unknown, modulo its common scalar.
One can sort $i\le j$ by interchanging the outer bases. Column phases
and permutations do not matter. If $A_i,A_j$ are the row permutation
images of the two stabilizers, $p$ only matters up to $A_j p A_i$.
Indeed the stabilizer phases are absorbed into $z$ and a common row
permutation preserves $I$ as a ray set. The verifier scans the $10!$
permutations in lexicographic order and marks the double coset of each
first unseen permutation. Independently, Burnside's lemma counts them as

```math
\frac{1}{|A_i||A_j|}\sum_\lambda n_i(\lambda)n_j(\lambda)
\prod_k k^{m_k}m_k!,
```

where $n_i$ counts permutations of cycle type $`\lambda=(1^{m_1}2^{m_2}\cdots)`$.
This follows by counting conjugators. All 66 counts agree.

Write $`X_{rs}=z_r/z_s`$. Use 91 homogeneous coordinates, one common
diagonal $c$ and 90 off-diagonal entries. Let $V$ be the space cut out by

```math
\sum_{r\ne s}
\frac{G_{rb}H_{sa}}{H_{ra}G_{sb}}X_{rs}=0
\qquad(0\le a,b<9). \tag{1}
```

For actual unit phases this expands
$`|(H^\ast B)_{ab}|^2=10`$ with the diagonal contribution removed. The omitted
last row and column equations follow by summing over a full basis.
A possible solution gives a nonzero rank-one $X\in V$ with $c=1$.
We retain the boundary $c=0$ for reduction later.

All calculations of this step are over $\mathbb F_{101}$ with
$\zeta=\exp(2\pi i/20)\mapsto32$, of order 20. They hold over the algebraic
closure and over any field extension by rank invariance. In addition to
$V$ compute two linear spaces.

1. In $\mathrm{Sym}^2 V$ impose the $\binom{10}{2}^2=2025$ equations
   obtained by linearizing all $2\times2$ minors of $X$. Call the result
   $S_2$. For a basis matrix $K$ of $V$, a symmetric array $M$ in its
   coordinates represents $KMK^t$. The equation from
   $`X_{iu}X_{jv}-X_{iv}X_{ju}`$ equates the corresponding two entries of
   this array in ambient coordinates. If $S_2=0$ there is no projective point.
2. Let $S_3$ consist of symmetric three-tensors on $V$ with every slice in
   $S_2$. For a basis $M_a$ of $S_2$ write $`T_{ijk}=\sum_a Y_{ia}(M_a)_{jk}`$.
   Impose $`T_{ijk}=T_{jik}`$. The map from the remaining $Y$ to $T$ is
   injective. Every rank-one solution gives $X^{\otimes3}\in S_3$.

The table gives the complete dimension counts for the two full bases. A quick test on a subset of minors
is used only when it already gives full column rank. Every positive
quadratic dimension is recomputed with all minors and independently by
the Python implementation using a different pivot order.

| $\dim S_2$ | $\dim S_3$ | Alignments |
|---:|---:|---:|
| 0 | 0 | 966447 |
| 1 | 0 | 17 |
| 2 | 0 | 5 |
| 4 | 0 | 1 |
| 20 | 20 | 10 |
| 22 | 20 | 1 |
| 1 | 1 | 1 |
| 4 | 2 | 1 |

The 966,483 alignments consist of 916,451 quaternary, 48,368 mixed and
1,664 fifth-root cases. The positive cubic dimensions occur only for
the eleven identity alignments $(i,i,\mathrm{id})$ and the following
two rows. Permutations are zero-based lists of source row indices.

| Classes | $p$ | $(\dim V,\dim S_2,\dim S_3)$ | Relative phases |
|---|---|---|---|
| 3,9 | 0125498376 | (14,1,1) | $i^{(0,3,3,2,1,2,2,0,3,3)}$ with $i=\sqrt{-1}$ |
| 11,11 | 0241358697 | (34,4,2) | $\zeta^{(0,4,16,16,4,k,k-4,k+4,k+4,k-4)}$, $k=5,15$ |

For convenience, $H_3$ is printed in §7. The rows of $H_9$ in base $i$ exponents are

```text
0000000000
0001122233
0012301322
0023133112
0130322311
0203202131
0213020220
0221331103
0232110302
0321213020
```

For $H_{11}$ write a column as $5u+j$ with $u=0,1$ and $0\le j<5$.
In base $\omega=\zeta^4$ the exponents in rows $r$ and $5+r$, respectively,
for $0\le r<5$, are

```math
rj+4ur^2,\qquad 2r^2-\frac{(j-r)^2}{4(4u-3)}\pmod 5.
```

All three listed completions are checked in $\mathbb Z[\zeta]$ by
reduction modulo $\Phi_{20}$. Their reductions give the full solutions
in these two alignments, including projective boundary considerations.
Indeed any at most three distinct projective points have independent
tensor cubes. For a chosen point, take for each other point a linear form vanishing
on the latter and nonzero on the chosen one. Multiply these forms and
pad to degree three with factors nonzero on the chosen point. Thus dimensions
one and two permit no other points. The two fifth-root solutions remain
distinct since their bottom halves differ by a sign.

### Identity alignments

Work over an algebraic closure of the residue field. Take $G=H$. For
each position $k$, put $z_k=r$, $z_j=1$ elsewhere, where

```math
r^2+8r+1=0.
```

Both roots are distinct, nonzero, reciprocal, and different from $1,-1$.
These 20 points satisfy (1). For equal column indices the two reciprocal
sums have product $(9+r)(9+r^{-1})=10$, and for unequal indices the
product is $(r-1)(r^{-1}-1)=10$. Their tensor cubes are independent.
For each $k$ choose distinct $j,l$ outside $k$. The two forms

```math
c(X_{kj}-c)(X_{kl}-c),\qquad c(X_{kj}-c)(X_{lk}-c)
```

vanish at the other 18 points. On the two remaining points the second
is always 10 and the first takes the distinct values $(r-1)^2$ and
$(r^{-1}-1)^2$. Thus the 20 cubes span $S_3$.

Consequently every candidate $X$ is in the linear span of the 20 matrices.
Indeed, a linear functional annihilating that span also annihilates $X$,
by applying its tensor cube. The off-diagonal entries of each spanning
matrix have additive form $a_i+b_j$. In particular for four distinct
indices, a rank-one $X=xy^t$ in this span satisfies

```math
(x_i-x_j)(y_k-y_l)=0. \tag{2}
```

For $c\ne0$ normalize $c=1$. Then $y_i=1/x_i$. There are no disjoint
unequal pairs among the $x_i$. Unless nine entries agree, removing one
index from each of the two largest equality classes still leaves an
unequal pair. A constant vector fails the equal-column equation in (1).
With one exception that equation forces the displayed quadratic for its
relative value. This gives exactly the 20 points.

For $c=0$ the supports of $x,y$ are nonempty and disjoint. If each has
size at least two, choose two disjoint pairs each meeting both supports
to contradict (2). If $x$ has singleton support $i$, (2) forces $y$ to
be constant off $i$ by taking the other $x$-index outside any given pair
there. So the equal-column equation sums nine identical nonzero terms,
impossible in characteristic 101. The same reasoning applies to singleton
$y$. **There is no boundary point in any alignment.**

## 4. Lifting, including higher orders

The following stronger formulation clarifies the use of the prime.
Dephase both transitions independently and form the subring of $\mathbb C$
generated over $\mathbb Z[\zeta]$ by their entries and inverses. Suppose
there is a single homomorphism to a field of characteristic 101 sending
$\zeta$ to 32 and sending the entries of each dephased transition entirely
into $\mu_4$ or entirely into $\mu_5$ in the residue field. **Then any
actual triple is equivalent to one of the three displayed completions.**

This hypothesis holds for the original condition. Section 1 disposes of
all odd orders. For the remaining entries take a prime above
$(101,\zeta-32)$ in $\mathbb Z[\zeta_{20\cdot101^e}]$, using the larger
of the required exponents. The extension is integral. In characteristic
101 every root of $101$-power order becomes 1.

Localize at the kernel of the homomorphism and take a valuation ring of
$\mathbb C$ dominating this local ring, by
[the valuation domination lemma (Tag 00IA, Lemma 10.50.2)](https://stacks.math.columbia.edu/tag/00IA).
No compatibility
with complex conjugation is assumed. Throughout we replace conjugation
of a unit phase by its multiplicative inverse *before* reduction.
For a matrix $A$ with nonzero entries let $`A^\sharp_{ij}=1/A_{ji}`$.
The Hadamard equations are $A^\sharp A=10I$.

The reductions of the two dephased matrices are reductions of actual
catalogue matrices up to monomial equivalence. For fourth roots a sum
of ten terms is $a+bi$ with $a^2+b^2\le100$. If it vanishes modulo
101 then its norm is divisible by 101, hence zero. For fifth roots the
verifier tests all $\binom{14}4=1001$ multisets of ten terms. Vanishing
of both the sum and the reciprocal sum modulo 101 forces multiplicities
$(2,2,2,2,2)$. Both equations follow from row orthogonality in the two
orders. Thus lifting these individual symbols to ordinary roots preserves
orthogonality.

Perform the catalogue and double-coset operations on the reductions and
lift their permutations and root phases. This leaves the original
matrices in the form $H,B=\mathrm{diag}(z)G$, where the entries
of $H,G$ are valuation units and reduce to the aligned representatives.
Independent row scalings here go into $z$. Scale the projective coordinates
of $X=(z_i/z_j)$ by a common factor so all are integral and one is a
unit, possible by total divisibility in a valuation ring. Equations (1)
and the minors survive. Since no boundary point exists, the common
diagonal reduces to a nonzero value. Thus all ratios $z_i/z_j$ are
integral, and so are their inverses. Normalize $z_0=1$.

### The two genuine alignments lift uniquely

Choose column and common row phases so $H$ has first row and column ones,
and $B$ has first row equal to that in its displayed lift. The reductions
already have these values, so the adjustments can be made by factors
reducing to 1. There are $81+90=171$ free entries.

Consider the 90 ordered unequal-row orthogonality equations on each
matrix and the 100 transition equations

```math
\left(\sum_i B_{ib}/H_{ia}\right)
  \left(\sum_i H_{ia}/B_{ib}\right)=10.
```

At each of the three explicit lifts their $280\times171$ Jacobian has
column rank 171 over $\mathbb F_{101}$. The verifier uses multiplicative
increments $u\mapsto u(1+\epsilon v)$, $\epsilon^2=0$, so the columns
differ from the ordinary Jacobian by unit scalars.

For clarity, over any local ring two solutions by units that agree
modulo the maximal ideal must coincide if this rank test holds.
Subtract their Laurent polynomial equations, factoring each difference
as a linear combination of the coordinate differences by telescoping.
The coefficient matrix reduces to the Jacobian. A maximal minor is a
unit, so every difference is zero. Applying this to the given solution
and the explicit lift proves uniqueness.

### The other eleven alignments cannot lift to physical triples

The mere fact that $r$ in the identity calculation has no unit-modulus
complex lift solving the same quadratic would not suffice if $H$ and
$G$ varied. The following argument handles that variation.

In the reduction let $k$ be the exceptional coordinate, and choose the
complex root $r=-4\pm\sqrt{15}$ of the quadratic with the prescribed
reduction. The two integral roots have distinct reductions. Normalize
the $k$-th rows of $H,G$ to all ones by column scalings. They originally
agree modulo the valuation ideal, so the resulting matrices still agree
there. We can keep their first columns all ones by putting row factors
into $z$. Scale $z$ by a common scalar to have $z_k=r$. This scalar is
used in algebraic equations only. Let

```math
T=H^{-1}\mathrm{diag}(z)G,\qquad
T_0=I+(r-1)J/10,
```

where $J$ is all ones. Both the row sums and column sums of $T$ are $r$,
because $H\mathbf1=G\mathbf1=10e_k$ and both $k$-th rows are ones.
Also $T$ reduces to $T_0$, and

```math
T_{ab}(T^{-1})_{ba}=1/10
```

by unbiasedness, unchanged by the scalar. $T_0$ satisfies the same
equations since $T_0^{-1}=I+(r^{-1}-1)J/10$.

On the affine space of matrices with those row and column sums, an
increment $C$ has $CJ=JC=0$. The inverse increment at $T_0$ is
$-T_0^{-1}CT_0^{-1}=-C$. The off-diagonal linearized equations, scaled
by 10, become

```math
(r^{-1}-1)C_{ab}-(r-1)C_{ba}=0,\qquad a\ne b.
```

Each ordered pair and its reverse force both entries to vanish since
$(r^{-1}-1)^2\ne(r-1)^2$ in the residue field. The row sums then force
the diagonal to vanish. The same local uniqueness argument applies,
clearing the unit determinant from the inverse equations. Thus $T=T_0$.
Now $HT_0$ is $H$ with just row $k$ multiplied by $r$. Comparing first
columns gives $z_i=1$ for $i\ne k$. A relative phase $r=-4\pm\sqrt{15}$
is impossible for a physical triple. This finishes the lifting proof.

## 5. Counting and identifying the actual triples

For a fixed central and second basis, the remaining common freedom
on the third is the projective monomial stabilizer of the second.
Indeed alignment reductions act by such a common map once the fixed pair
has been restored. The verifier computes the joint stabilizer by retaining
exactly the maps that also preserve the last column-ray set. Its order
is 20 for the quaternary triple. The two orbit sizes are therefore
$720/20=36$ and $20/20=1$ depending on which outer basis is fixed.
For each fifth-root completion the joint stabilizer has order 50, the
full stabilizer of the fixed pair. The two ray sets are distinct, giving
two singleton orbits. This proves the stated counts.

**Separation from the Fourier and product cases.** In the quaternary case
the first two transitions have cross ratios in $\mu_4$. Those of the
remaining transition are in $\mathbb Q(i)$ since its entries up to a
common factor are Gaussian integers. The upper-left cross ratio of that
transition is $(-4+3i)/5$, as checked exactly. Since $[\mathbb Q(\zeta_5):\mathbb Q]=4$, none of the three transitions
has a primitive fifth-root cross ratio. Every
affine Fourier pair $H(D)$, in either orientation, contains a Fourier
block of order five up to phases, giving such a ratio. See also the
factorization in [Sun, Theorem 6.1](https://arxiv.org/html/2610.12180v1). The same test
applies to each pair within a product triple by the normal forms in
[Yang et al., §2.1–2.2](https://arxiv.org/html/2611.21188v2). Each
block uses either the order-five Fourier matrix up to phases and
permutations, or the quadratic Gauss formula there, whose bilinear term
is nonzero modulo five. This rules out equivalence even after changing
the tensor factorization by a common unitary.

For comparison the fifth-root cases really are product triples. Write
$\omega=\zeta^4$, $G_t(x,j)=\omega^{tx^2+jx}/\sqrt5$ and $G_\infty=I_5$.
Apply the common unitary
$`\mathrm{diag}(I_5,G_3\mathrm{diag}(-\omega^{-2r^2})_{r=0}^4)`$.
The $Z$ qubit basis uses the pair $(G_\infty,G_3)$, the $X$ basis uses
$(G_0,G_4)$, and the $Y$ basis uses $(G_1,G_2)$ with the two signs
assigned according to $k$. The verifier checks the transformed columns
using $\sqrt5=\sum_{r=0}^4\omega^{r^2}$. This part overlaps the known
product result.

## 6. An exact obstruction to even one additional vector

For any of the three concrete completions write the two unnormalized
matrices as $H,B$. A vector unbiased to $I$ has the form $x/\sqrt{10}$
with all $|x_i|=1$. For each column $a$ of either matrix it must satisfy

```math
f_a(x)=\sum_{i\ne j}(a_j/a_i)x_i/x_j=0. \tag{3}
```

We work in the Laurent polynomial ring over $\mathbb Q(\zeta)$.
Let $L_s$ have basis $x^u$ with $\sum u_i=0$ and
$`\sum_{u_i>0}u_i\le s`$. Let $W$ be the joint monomial stabilizer
computed in §5. It acts by substitutions $`x_i\mapsto\zeta^{q_i}x_{p(i)}`$.
Common scalar phases disappear on balanced monomials. Each substitution
permutes the equations (3) because the inverse monomial map preserves
both sets of column rays. Write $R$ for averaging over this group.

Form the coefficient matrix with rows
$R(x^u f_a)$ in $L_3^W$, taking one $u$ per permutation orbit of the
monomials of $L_2$ and all 20 choices of $a$. Each such row belongs to
the ideal generated by (3). Full column rank puts $1$ in this ideal.

Here is the explicit coordinate rule. If the substitution sends $x^v$
to $\zeta^t x^w$, then $R(x^w)=\zeta^{-t}R(x^v)$. If two paths give
different factors the whole orbit averages to zero. Otherwise its
representative average is nonzero, since its stabilizer phases are all
one. These nonzero averages are a basis by disjoint supports. Cofactor
orbits are kept even when their own average is zero. The verifier
enumerates all 24,691 monomials of $L_3$ using signed digits $-3$ through
$3$ in radix eight. Group closure and all column-ray actions are checked.

| Completion | Group order | Cofactor orbits | Rank modulo 101 | Columns |
|---|---:|---:|---:|---:|
| Quaternary | 20 | 119 | 1256 | 1256 |
| Fifth-root, $k=5$ | 50 | 85 | 535 | 535 |
| Fifth-root, $k=15$ | 50 | 85 | 535 | 535 |

The entries in these coordinates are sums of twentieth roots. The
group orders are invertible modulo 101 and the root order is preserved.
A nonzero maximal minor modulo 101 lifts to a nonzero minor in
characteristic zero. Thus the three systems have no common complex
torus point, proving strong unextendibility. As a control, removing
the last basis in the quaternary case leaves its columns available
as unbiased vectors. The rank drops to 824 out of 1256, as required.
A second control changes one genuine row phase by $i$, preserving
orthogonality while breaking mutual unbiasedness.

This proves the matching statement. Two incident pairs in a quartet
would supply one of these triples and the fourth basis would supply ten
forbidden vectors.

## 7. A sharp obstruction with only four prescribed columns

This second result relaxes one of the two matrix assumptions. It also
gives an explicit continuous family of exclusions outside the affine
Fourier case.

Let $D=H_3$, specified below by its exponents of $i=\sqrt{-1}$. Each line is a row,
with entries indexed from zero.

```text
0000000000
0000122223
0012300222
0021322002
0133213131
0202102302
0202321020
0220130022
0220302210
0322120200
```

**Four-column theorem.** Fix $I,D/\sqrt{10}$. Suppose four orthonormal
vectors unbiased to both bases are, up to column phases and order, four
columns of $UD/\sqrt{10}$ for a common monomial unitary $U$. The row
phases in $U$ are arbitrary. Such frames of four exist. **No fifth vector
orthogonal to the four is unbiased to both fixed bases**, even when the
fifth vector is completely unrestricted. In particular no third MUB can
contain these four columns. This differs from the earlier obstruction to
a vector unbiased to three entire bases.

### Finding all the four-column frames

The stabilizer of $D$ acts on its 210 four-column subsets. Take orbit
representatives in the following order. The next stabilizer acts on the
four retained rays alone and can exceed the setwise stabilizer inside
the full group.

| Type | Retained columns | Subset orbit size | Monomial stabilizer of four rays | Alignments |
|---|---|---:|---:|---:|
| 1 | 0,1,2,3 | 15 | 192 | 42 |
| 2 | 0,1,2,4 | 180 | 4 | 1296 |
| 3 | 0,1,5,6 | 15 | 192 | 42 |

The enumeration uses the same prefix test and double-coset count as
before, with four target columns. In (1) take $H=D$, $G$ the indicated
four columns with permuted rows, and $0\le b<4$. Thus there are 36
equations. The last $a$-equation for each column is again redundant.

In this application the matrices are fixed exactly. The computed
$\dim S_3$ modulo 101 is an **upper bound** in characteristic zero.
To see this without assuming that a computed kernel basis lifts, put
the linear equations directly on symmetric tensors over the ambient
91 coordinates. Require each one-index slice to solve (1) and each
two-index slice to satisfy the linearized minors. These requirements
are equivalent to the description via $V,S_2,S_3$ by choosing any
basis adapted to $V$. The ambient constraints have coefficients in
$\mathbb Z[i]$, so reduction can only increase the dimension of their
kernel. The same argument works for $S_2$.

Of the 1,380 alignments, 1,370 give $S_2=0$ and five further ones
give $S_3=0$. In each of the three identity alignments $\dim S_3=20$.
The twenty solutions and the additive-span obstruction of §3 still
apply. The retained columns come from the same matrix $D$, so for
each retained column there is a matching column of $H$ and all the
other columns are orthogonal to it. In particular the equal-column
test is available at column zero. The two remaining alignments each
give $\dim S_3=1$ and the following exact frames.

| Type | Row permutation $p$ | Row-phase exponents $w$ in base $i$ |
|---|---|---|
| 1 | 0123546978 | 0023110002 |
| 3 | 0124358769 | 0003302102 |

Specifically, take the selected columns in increasing order and replace
row $j$ by $i^{w_j}$ times row $p(j)$. Exact Gram checks establish
existence. One-dimensionality forces uniqueness of the projective phase
matrix in each alignment. These two representatives therefore suffice.

### Testing an arbitrary fifth vector

Use the other six columns of the same transformed $D$ as an unnormalized
matrix $R$. They give coordinates for the entire orthogonal complement.
Any candidate has form $Rv$ with $0\ne v\in\mathbb C^6$ and squared norm
$`10v^\ast v`$. Hence it must satisfy

```math
|(Rv)_j|^2=v^*v,\qquad |(D^*Rv)_j|^2=10v^*v
\qquad(0\le j<10).
```

Replace $\bar v$ by independent variables $w$. Multiply each of these 20
bilinear equations by all 36 monomials $v_a w_b$. The coefficient
matrix has 720 rows and $\binom72^2=441$ columns in bidegree $(2,2)$.
For **each** representative its rank modulo 101 is 441. Thus a nonzero
minor lifts and every monomial in that bidegree must vanish. Setting
$w=\bar v$ contradicts $v\ne0$. Dropping the fourth column in each case
gives a known extension by that column, and the analogous test has rank
729 out of 784. This proves sharpness.

### Explicit continuous consequence

For arbitrary $|u|=|v|=1$, multiply the entries of $D$ by the factors in
the table, leaving every other entry unchanged. Call the result $D(u,v)$.

| Rows | Columns | Factor |
|---|---|---|
| 7,8 | 4 through 9 | $u$ |
| 5,6 | 4 through 9 | $v$ |
| 2,3,4,9 | 5,8 | $u$ |
| 2,3,4,9 | 6,7 | $v$ |

Every inner product of distinct rows vanishes coefficient by coefficient in the
Laurent variables $u,v$, checked by `continuous_example`. The family
is dephased and the entries at $(7,4)$ and $(5,4)$ recover the two
phases up to fixed factors. Its first four columns never change.
Consequently **no triple** has a central basis with one incident
transition equivalent to $D$ and the other equivalent to $D(u,v)$,
even with independent row and column phases and permutations. The
statement also holds for arbitrary Hadamard completions of any of the
four-column patterns above. For a concrete non-Butson example choose
$u=(3+4i)/5$ and $v=1$. All cross ratios then lie in $\mathbb Q(i)$,
excluding a primitive fifth root, while the dephased entry at $(7,4)$
is a Gaussian unit times $u$. This entry is not a root of unity because
it is not a Gaussian integer. Thus this example also lies outside the affine Fourier families in both orientations. Note that Lampio, Szöllősi, and Östergård ([arXiv:1204.5164](https://arxiv.org/abs/1204.5164)) identify $H_3$ as $D_{10}^{(3)}(1,1,1)$, so $D(u,v)$ likely lies inside that known 3-parameter family; only the nonextension exclusion is claimed as new.

## 8. A consequence for general phase families and orders

There is a useful algebraic form of the specialization argument. Use
fixed labels and dephase the two transitions independently. Call a pair
of dephased arrays *exceptional* if it occurs at the center of an actual
triple and at least one array has neither all fourth roots nor all fifth
roots as entries. For each fixed pair $A$ of arrays of fourth or fifth
roots (one alphabet per array), there is a Laurent polynomial $F_A$
over $\mathbb Z[\zeta]$ in the dephased entries alone such that

* $F_A(A)$ is nonzero modulo $(101,\zeta-32)$,
* $F_A$ vanishes on all exceptional pairs.

This includes arrays $A$ that do not even satisfy orthogonality.
The polynomials are existence statements. We do not compute them.

**Proof.** Otherwise, every polynomial nonzero at the indicated residual
point is nonzero somewhere on that exceptional set of pairs. List these
polynomials, a countable set. Products of initial segments are still
nonzero at the residual point. For each segment choose an exceptional
triple on which the product is nonzero, retaining all relative phases
as well. Thus any listed polynomial is eventually nonzero.

Pass to a subsequence fixing which matrix is exceptional and positions
witnessing failure of fourth and fifth powers to equal 1. By successive
infinite subsequences and a diagonal selection, every Laurent polynomial
over $\mathbb Z[\zeta]$ in the entries and the relative phases is eventually
always zero or eventually always nonzero. The quotient by the ideal of
eventually zero polynomials is a domain, since the product of two
eventually nonzero evaluations is eventually nonzero. Take its fraction
field. All triple equations with inverses hold there.

On the subring generated by the dephased entries and their inverses,
evaluation at the residual point is well-defined. A relation in that
subring cannot be on the original list of eventually nonzero polynomials.
Now §4 applies over this fraction field, taking a valuation ring also
containing the two integral roots of the exceptional quadratic. In detail
one can dominate the same local ring in the field extended by $\sqrt{15}$.
The relative ratios after the normalization steps are products of
ordinary phases and their inverses along the sequence, before the
auxiliary common scalar. None can satisfy $u^2+8u+1=0$, since the
polynomial is nonzero at every complex number of modulus one. This
rules out the identity case. The genuine lifts force the original
dephased matrices to have fourth or fifth roots as entries, since
monomial operations preserve cross ratios up to indexing. This
contradicts the fixed witnesses and proves the assertion.

**Families.** For instance, take a pair of dephased arrays rational in
one parameter, both defined at a value giving fourth- or fifth-root
arrays. Suppose the pair is nonconstant. Only finitely many parameter
values can give two transitions from the central basis of a triple.
Indeed $F_A$ restricts to a nonzero rational function. The remaining
fourth/fifth arrays form a finite set, each with finite preimage. One
may also allow arbitrary relative row permutations by taking the finite
union of the corresponding exceptions. Fixing $v=1$ in §7 gives an explicit
one-parameter example with no exceptions at all.

**Orders.** There is an absolute, unspecified bound $L$ such that one
may replace $4\cdot101^e$ in the opening result by $4\cdot101^e m$
whenever all prime divisors of $m$ exceed $L$. The two incident pairs
may use different exponents and different $m$. The odd-order alternative
remains available.

Choose $L$ larger than 101 and the numbers of monomials of all the
finitely many $F_A$. By §1 the odd-order alternative reduces to fifth
roots. For the other entries use the unique decomposition into a fourth
root, a $101$-power root and an $m$-th root, using a common least common
multiple for the two extra orders. Let $A$ retain just the fourth roots
in these entries and the fifth roots on any odd-order side.

If the pair is exceptional, $F_A$ vanishes. In this relation, setting
the $m$-th-root factors to 1 preserves the equality. Indeed split off a
prime power $p^a$ of $m$. Over the field generated by all other roots
involved, the minimal polynomial of its generator is $\Phi_{p^a}$ by
coprimality and the cyclotomic degree formula. Collecting powers from
0 to $p^a-1$ gives fewer than $p$ terms. A nonzero multiple of
$`\Phi_{p^a}=\sum_{j=0}^{p-1}X^{jp^{a-1}}`$ in that degree range has
at least $p$ terms, by disjoint supports of its translates with shifts
less than $p^{a-1}$. Hence every coefficient vanishes. Iterate over
the prime powers. Reducing the resulting equality above
$(101,\zeta-32)$ also sends all $101$-power factors to one, contradicting
the choice of $F_A$. Thus only the already classified triples can occur.

## Reproduction and scope of the checks

Run in the directory containing the single source file with Python 3.10+
and a C++17 compiler (Clang or GCC).

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1 python3 -IS -W error verify_all.py
```

Verbatim output is saved in [verification_output.txt](verification_output.txt) (~3–5 min, ~129 MB peak RSS).

All catalogue data and code are embedded. The default uses a temporary
single-threaded compiled loop for the permutation sweeps and independently
rechecks all 36 positive quadratic dimensions for the full-basis sweep
and the two genuine four-column alignments in Python. The optional
`--python-only` uses that slower reference loop for the whole sweep.
No internet access or external algebra packages are needed. Forward
elimination accumulates at most 2025 products bounded by 10,000 before
reduction in the compiled code. The Python implementation uses carry-free
32-bit limbs with a checked bound. The finite checks concern the catalogue,
ranks, exact examples, controls and combinatorial cases in the argument.
The valuation argument and existence of $L$ are mathematical deductions.

The matching theorem depends on simultaneous specialization of **two**
transitions. General complex dephased entries need not admit this map,
and a general third basis need not contain the pattern of §7. These
restrictions leave the unrestricted question open.
