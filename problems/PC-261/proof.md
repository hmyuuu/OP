# Three fifteen-party absolutely maximally entangled states

## Result and prior work

**Theorem.** There exist pure $\mathrm{AME}(15,90)$, $\mathrm{AME}(15,114)$ and $\mathrm{AME}(15,138)$ states. More generally, given any $\mathrm{AME}(16,q)$, there is an $\mathrm{AME}(15,10q)$ if $q\ge4$ and an $\mathrm{AME}(15,6q)$ if $q\ge18$.

The new ingredients are seven-uniform density matrices on fifteen parties of local dimension ten and six, with respective ranks **4 and 18**. Seven-uniform means that every seven-party reduction is the normalized identity. Rank four is optimal on the entire product of the two codes used at ten levels. Rank eighteen is optimal within the diagonal construction specified in Section 4. No global rank lower bound of 4 or 18 is claimed.

| Local dimension of seed | Seed rank | Sixteen-party parent dimension | Resulting local dimension |
|---|---:|---:|---:|
| 10 | 4 | 9 | 90 |
| 6 | 18 | 19 | 114 |
| 6 | 18 | 23 | 138 |

This is partial progress on [Physics Commons PC-261](https://openrsi.foundation/openrsi-physics/commons/p/PC-000261/) and [IQOQI Problem 35](https://oqp.iqoqi.oeaw.ac.at/existence-of-absolutely-maximally-entangled-pure-states/). The problem asks for all party counts and dimensions. The [Huber–Wyderka table](https://huberfe.github.io/ame) provides background on smaller dimensions. The three dimensions here lie beyond its displayed range.

The specific comparison is with [Pandya, arXiv:2612.00509v2, Theorem 1 and Appendix H](https://arxiv.org/abs/2612.00509v2). The fifteen-party calculation there uses ranks 10 and 24 at ten and six levels. Its explicit list of exceptions includes $90$ and $6q$ for $q=11,13,17,19,23$. The present constructions remove $90,114,138$ from that list. I found no earlier construction of these three cases in the sources checked. Priority remains subject to further literature checks. The sufficient threshold of 211 for the complete tail of the fifteen-party row is unchanged.

The parent coupling, binary stabilizer and the use of logical Pauli supports come from prior work. In particular the twelve binary stabilizer rows and the first choice of four binary logical rows below are the first sixteen rows of the ten-level Bell-basis example in the [supplement to arXiv:2612.00509v2](https://arxiv.org/abs/2612.00509v2). Its seven overlapping cuts required suppressing three binary labels. Here a new quinary code removes all overlaps for the full two-qubit algebra. At six levels a different binary logical basis, a new ternary code and two independent three-point qubit ensembles allow correlations on selected pairs of Pauli labels. The idea of using rotations of logical qubits is related to the seventeen-party six-level construction in that appendix.

For context, [Scott](https://doi.org/10.1103/PhysRevA.69.052330) relates uniformity to quantum codes, and [Helwig et al.](https://doi.org/10.1103/PhysRevA.86.052335) relate even-party AME states to secret sharing. [Rather et al.](https://doi.org/10.1103/PhysRevLett.128.080507) used orthogonal quantum Latin squares for four parties at six levels. The [seven-party classification](https://arxiv.org/abs/2608.01011), [five constructions of Bevins and Bidav](https://arxiv.org/abs/2608.05781) and [nine-party classification and twice-prime-power families](https://arxiv.org/abs/2611.17216) do not supply the three cases above. The construction here uses a mixed state in one factor of each site and purifies it using the other factor.

## 1. Coupling a seed to a parent

Let $`\rho=\sum_{j=1}^R \lambda_j |u_j\rangle\langle u_j|`$ be a seven-uniform state on fifteen $r$-level systems, with $R\le q$. For a sixteen-party $\mathrm{AME}(16,q)$ vector $\Phi$ set

```math
 |v_j\rangle=\sqrt q\,(\langle j|\otimes I)|\Phi\rangle
```

using distinct vectors of one orthonormal basis at the first site. For every seven-set $A$ among the remaining fifteen sites, the reduction of the first site together with $A$ gives

```math
 \mathrm{Tr}_{A^c}|v_i\rangle\langle v_j|=\delta_{ij} I_A/q^7.
```

In particular these vectors are orthonormal. Pair the registers at each site, using the identification $|a\rangle|b\rangle\mapsto |qa+b\rangle$. Then

```math
 |\Psi\rangle=\sum_{j=1}^R\sqrt{\lambda_j}\,|u_j\rangle|v_j\rangle
```

has norm one and reduction $`I_A/r^7\otimes I_A/q^7`$ on every seven-set. This proves the required coupling. Seven-party uniformity implies all smaller reductions by further partial trace.

## 2. Pauli labels and the finite tests

For $q$ prime or $q=9$, index an orthonormal basis by $\mathbb F_q$. Write $p$ for the characteristic and $`\chi(t)=\exp(2\pi i\,\mathrm{Tr}_{q/p}(t)/p)`$, with trace $t+t^3$ for $q=9$ and the identity in prime fields. A label $(x\mid z)$ stands, up to phase, for the product of single-site operators $`X(x_j)Z(z_j)`$ with

```math
 X(a)|t\rangle=|t+a\rangle,\qquad Z(b)|t\rangle=\chi(bt)|t\rangle.
```

The commutator is determined by the trace of the alternating form $x\cdot z'-z\cdot x'$ (up to sign). Nonidentity labels have trace zero. This follows from the shift if $x\ne0$ and from summing a nontrivial character otherwise. Different labels are orthogonal under the trace inner product, so the labels form an operator basis.

For an isotropic $\mathbb F_q$-linear space $S$ of dimension $h$ on $n$ sites, choose a basis over $\mathbb F_p$ and commuting order- $p$ representatives for the basis labels. One may use $X(x)Z(z)$ in odd characteristic and $i^{x\cdot z}X(x)Z(z)$ with integer dot product for binary labels. Products of these generators give exactly one representative per label of $S$. Their group average $P_S$ is the orthogonal projector onto their common $+1$ eigenspace, of trace $q^{n-h}$ since only the identity contributes. We call this eigenspace the code. Any consistent choice of these phases works throughout.

An operator with label $\ell$ commuting with the stabilizer acts on the code. Its extension by zero outside the code has the form $`P_S W_\ell`$ and expands with nonzero coefficients on exactly the coset $\ell+S$. We call the label **visible on $A$** if the coset contains a vector supported on $A$. With $D$ a generator matrix of $S$ and $D_B$ its restriction to both coordinates on $B=A^c$, the test is

```math
 \ell_B\in\mathrm{rowspan}(D_B).
```

Indeed one must cancel all label entries on $B$. In particular $\mathrm{rank}(D_B)=h$ excludes every nonzero stabilizer label supported on $A$. In that case the normalized projector reduces to the normalized identity on $A$.

For a product of two codes, a term with nontrivial logical labels on both factors is invisible if at least one is invisible on the retained set. This follows by factoring the trace over the discarded pairs of registers. Conversely, a visible nonzero coefficient in a logical Pauli expansion cannot cancel against other cosets. A supported physical label has a unique restriction once its discarded entries are zero, and distinct logical labels are distinct cosets.

Two anticommuting binary Pauli involutions $`X_1,Z_1`$ acting on the code define a logical qubit. Choose a basis in the $+1$ eigenspace of $Z_1$ and transport it with $X_1$. For two such pairs commuting across pairs, use the joint eigenspaces of $`Z_1,Z_2`$ and transport by the two $X$ operators. On the eight-dimensional binary code this identifies $\mathbb C^4\otimes\mathbb C^2$, the last factor being a multiplicity space. All 15 nonidentity labels in the span of these four rows act as the two-qubit Pauli basis tensored with identity, up to phase.

**Common binary code.** Rows below are concatenated strings $`x_0\ldots x_{14}z_0\ldots z_{14}`$, sites numbered from zero. The following twelve rows define the binary stabilizer $S_2$.

```text
111011000100000010001011000000
010001011000000101010011100000
011101100010000001000101100000
001000101100000010101001110000
001110110001000000100010110000
000100010110000001010100111000
000111011000100000010001011000
000010001011000000101010011100
000011101100010000001000101100
000001000101100000010101001110
000001110110001000000100010110
000000100010110000001010100111
```

For each of the next two constructions, the four additional binary rows are ordered $`X_1,Z_1,X_2,Z_2`$. A numerical binary label $m$ uses these four rows with the bits of $m$ from least to most significant. All stabilizer rows are independent and isotropic, and each list of four rows gives precisely the two pairs described above. Both assertions can be checked by elimination and alternating products. The common stabilizer has no nonidentity element supported on seven sites.

## 3. Ten levels with rank four

Use the following four binary logical rows.

```text
001000101100000111100100000000
101001101110000000000000000000
001011111000000110101000000000
000101111100000011010100000000
```

On the five-level side let $u^2=2$ over $\mathbb F_5$ and encode $a+bu$ as $a+5b$ with digits in $`\{0,\ldots,4\}`$. Take the following first row, its four cyclic shifts right by $3,6,9,12$ positions, and the last two rows displayed.

```text
1 18 16 0 22 21 0 6 19 0 13 5 0 8 1
0 20 17 0 3 14 0 6 6 0 14 3 0 17 20
0 22 8 0 22 8 0 22 8 0 22 8 0 22 8
```

For each of these seven rows $a+bu$ take the two prime-field labels $(a\mid b)$ and $(2b\mid a)$, giving 14 independent isotropic rows $D$ and a five-dimensional code.

Here is the exact support calculation. The binary column tests all nonidentity labels on the two active qubits, allowing multiplication by any binary stabilizer. The quinary column tests whether *any* nontrivial logical label is visible.

| Seven-sets | Binary visible | Quinary visible | Both |
|---:|---:|---:|---:|
| 6,435 | 1,215 | 150 | 0 |

To reproduce the binary column, form the $2^{16}$ subset sums of the 16 rows. For each, take the union of the supports of its $x$ and $z$ halves. For every support of size at most seven, mark all seven-sets containing it under the label given by the last four coefficients. The zero subset is skipped, and no set is marked for label zero.

For every seven-set $A$, $D_{A^c}$ has rank 14. The quinary condition for marking $A$ is $`\mathrm{rank}(D_A)<14`$. Indeed, all labels supported there and commuting with the stabilizer form the symplectic orthogonal of the restricted rows in the 14-dimensional space on $A$. Its nonzero elements cannot be stabilizers by the complement test. Globally the commuting labels modulo the stabilizer have dimension $30-2\cdot14=2$ over $\mathbb F_5$. Their 25 logical operators form an orthogonal basis on the five-dimensional code by the coset expansion of Section 2.

Consequently **any** state on the active four-dimensional factor and the five-dimensional code with normalized identity marginals gives a seven-uniform seed on adjoining $I_2/2$ on the binary multiplicity. In its logical expansion the terms nonconstant on just one side vanish because the marginals are flat. Every doubly nonconstant term vanishes after tracing out the complement by the table. The remaining product of normalized code projectors reduces correctly.

Use arbitrary orthonormal logical bases and set

```math
 \begin{aligned}
 |w_0\rangle&=\frac1{\sqrt{10}}\sum_{j=0}^3\sqrt{4-j}\,|j\rangle|j\rangle,\\
 |w_1\rangle&=\frac1{\sqrt{10}}\sum_{j=0}^3\sqrt{j+1}\,|j\rangle|j+1\rangle .
 \end{aligned}
```

The vectors are orthonormal by disjoint support. Within each sum neither coordinate repeats, so both marginals of their equal mixture are diagonal. In units of $1/20$ their diagonal entries are $5,5,5,5$ and $4,4,4,4,4$. With the multiplicity factor the rank is $2\cdot2=4$.

### Exact minimum on the product of these two codes

In fact rank four is minimal among **all** seven-uniform states supported on this $8\times5$ code space. We now allow arbitrary correlations with the third logical qubit.

Complete the four binary rows to six using the following $`X_3,Z_3`$ pair, of weights 16 and 32 in the label numbering.

```text
011000011110000110101000000000
110001010110000011010100000000
```

Enumerate the $2^{18}$ subset sums as above. Each of the 63 nonidentity binary labels is visible somewhere. The only ones disjoint from all 150 quinary sets are

```math
 1,\ldots,15,\quad 16,29,32,43,48,54 .
```

On each of the 150 sets, $D_A$ has rank 12. Thus the supported quinary commuting labels have dimension two, and inject into the two-dimensional quotient by the absence of supported stabilizers. Every quinary logical label is therefore visible there.

It follows that seven-uniformity within these two codes is equivalent to flat logical marginals together with the absence of binary-quinary correlations outside the displayed list. Necessity follows from uniqueness of supported physical labels in Section 2, and sufficiency follows by tracing the Pauli expansion. In particular both single-code marginals are fixed even when the third qubit is unrestricted.

Write the logical registers as $E,F,G$ of dimensions $4,2,5$, with $F$ the third qubit. For the three nonidentity Pauli axes $X,Z,Y$ on $F$, the permitted accompanying labels on $E$ are respectively

```math
 \{0,13\},\quad \{0,11\},\quad \{0,6\}.
```

The labels $13,11,6$ commute with one another, and the third is the sum of the first two. Take Hermitian representatives $`R_1,R_2,R_3`$ with $`R_3=R_1R_2`$. Use their joint eigenbasis on $E$. The four sign triples are $(s,t,st)$ for $`s,t\in\{1,-1\}`$ since the first two independent commuting labels have four rank-one joint projectors.

In this basis each off-diagonal $E$ block of the density matrix has form $`I_F\otimes D_{jk}`$ for some matrix on $G$. In diagonal block $j$ the coefficient on the $a$-th nonidentity $F$ axis is of the form $`C_a+\epsilon_{ja}D_a`$ on $G$, where $\epsilon_{ja}$ is the corresponding sign of $R_a$. These assertions use just the permitted labels.

Suppose the total rank is at most three. Factor the state as $VV^\dagger$ with three columns, padding by zeros. Write $V_j$ for the $10\times3$ block at basis index $j$ of $E$. Each $V_j$ is nonzero because the $E$ marginal is flat. For distinct $j,k$ the rank of $`V_jV_k^\dagger`$ is even, since it is the rank of $`I_F\otimes D_{jk}`$.

* If some $V_j$ has rank three, it is injective, so all three other blocks have rank two and their products with $V_j^\dagger$ have rank two.
* Otherwise, a rank-one block has zero product with every other block by evenness. Its row space is perpendicular to all the others. Two rank-one blocks would confine the remaining two nonzero row spaces to the same one-dimensional space, giving a forbidden rank-one product. Hence at least three blocks have rank two. Any two of these have product of rank at least one by the dimension inequality $2+2-3=1$, hence of rank two by evenness.

In both cases there are at least three rank-two blocks $V_k$ whose ranges equal the ranges of rank-two products $`V_kV_j^\dagger`$. Each such range is $F\otimes\mathbb C g_k$ for a unit vector $g_k$ on $G$. The $E,F$ marginal is $I_8/8$, so $`V_kV_k^\dagger=(I_F/8)\otimes |g_k\rangle\langle g_k|`$. All three axis coefficients on each of these blocks vanish. Any three of the four sign triples contain both signs in every position. Thus $`C_a=D_a=0`$ for each axis. This forces the whole state to factor off $I_F/2$. The remaining $4\times5$ density has a flat five-dimensional marginal and cannot be pure by the Schmidt rank bound. This contradicts total rank at most three and proves the minimum.

## 4. Six levels with rank eighteen

Use these four binary logical rows instead.

```text
111001011100000001001100000000
111111010010000110101000000000
100001000010000111100100000000
011000111000000011010100000000
```

The next thirteen rows generate the ternary stabilizer $S_3$. The last two rows, separated below, specify commuting logical operators $L,M$.

```text
100000000000200212112022211112
020010000000000212221211101221
001000000000002112221120122121
000000000200100112022211112212
010000000000020221211101221212
000000000002001221120122121112
000000200100000022211112212112
000000000020010211101221212221
000000002001000120122121112221
000200100000000211112212112022
000000020010000101221212221211
000002001000000122121112221120
000000000000000111111111111111

111111111111111000000000000000
110001112010001200010000000000
```

The fifteen ternary rows are independent and isotropic. Thus the code has dimension $3^2=9$. Fix order-three representatives of $L,M$ and write $\omega=e^{2\pi i/3}$. Their simultaneous eigenvectors $|s,t\rangle$ with eigenvalues $\omega^s,\omega^t$ for $s,t\in\mathbb F_3$ each span a one-dimensional space. This follows by adding the two phase-adjusted generators to the stabilizer and computing the trace of the projector.

On one logical qubit define

```math
 F_s=\tfrac12(I+\cos(2\pi s/3)X+\sin(2\pi s/3)Z).
```

Anticommutation gives a rank-one projector, and $`\sum_s F_s=3I/2`$. On the encoded registers take

```math
 \rho_6=\frac19\sum_{s,t\in\mathbb F_3}
 \left(F_s\otimes F_t\otimes \frac{I_2}{2}\right)
 \otimes |s,t\rangle\langle s,t|.
```

The nine sectors are orthogonal and each has rank two. Both code marginals are flat.

To check correlations, expand the eigenprojector as

```math
 |s,t\rangle\langle s,t|=\frac{P_{S_3}}9
 \sum_{a,b\in\mathbb F_3}\omega^{-as-bt}L^a M^b.
```

Sine and cosine in $s$ have Fourier support $`\{1,-1\}`$, and the constant term has frequency zero. The same holds for $t$. Thus only the following nonconstant pairings need be tested. A ternary line denotes both signs of the given label. Binary counts in a row follow the order of the listed labels.

| Binary labels | Seven-sets per binary label | Ternary lines | Seven-sets per line | Intersection for each indicated pair |
|---|---|---|---|---:|
| 1, 2 | 315, 315 | $L$ | 165 | 0 |
| 4, 8 | 135, 315 | $M$ | 115 | 0 |
| 5, 6, 9, 10 | 135, 335, 315, 315 | $L+M$, $L-M$ | 115, 115 | 0 |

Here additive notation in the table refers to Pauli labels. For example, label 6 is the sum of the rows $Z_1$ and $X_2$. Check binary sets by the subset sums of Section 3. For each of the 6,435 cuts the thirteen ternary stabilizer rows retain rank 13 on the complement. A line is marked when appending its representative on the complement leaves this rank unchanged. This checks all twelve intersections. Only the normalized identity term of the physical Pauli expansion survives on any seven-set, as required.

**Restricted sharpness.** In the class of states diagonal in the given ternary eigenbasis with the binary multiplicity held independently at $I_2/2$, every sector must have probability $1/9$. Indeed each of the four ternary lines is visible, so all eight nontrivial Fourier coefficients of the sector probabilities vanish. Each occupied block then has rank at least two, giving the lower bound 18 in this class.

## 5. Explicit parents

For $q=19$ or $23$, use the uniform superposition of evaluation vectors

```math
 q^{-4}\sum_{\deg f<8}|f(0),f(1),\ldots,f(15)\rangle
```

over $\mathbb F_q$, including the zero polynomial. Any eight coordinates determine the polynomial by interpolation. Each retained tuple occurs once and the complementary tuples are distinct, proving $\mathrm{AME}(16,q)$.

For $q=9$ we give the finite certificate for one antipodal projection of the construction in [Hontarenko and Życzkowski, Eq. (6) and Sec. S5](https://arxiv.org/abs/2609.11796v2). Only the following recipe and checks are needed.

Take $`\mathbb F_9=\mathbb F_3[i]`$ with $i^2=-1$, $\gamma=1+i$ and $\theta^2=\gamma$. Here $\gamma$ is nonsquare in $\mathbb F_9$ so the resulting extension is $\mathbb F_{81}$. Put $b=i$ and $g=i+(1+i)\theta$. Index rows and columns of $A$ by $\mathbb F_9$ with the zero column used as border. Set

```math
 A_{0,0}=-1,\quad A_{0,y}=A_{x,0}=b,\quad
 A_{x,y}=\frac{2y(y+gx)}{\gamma x^2-y^2}\qquad (x,y\ne0).
```

For each $x$ take row $x$ of $[I_9\mid A]$ and delete systematic coordinates $1,-1$. Write the shortened row as $a+\theta c$. Include $(a\mid c)$ unless $x=1$, and $(\gamma c\mid a)$ unless $x=-1$. This yields 16 rows on 16 sites over $\mathbb F_9$.

These rows have zero alternating Gram matrix, and on every eight-site restriction they have rank 16. The check consists of elimination on all $\binom{16}{8}=12870$ matrices with the corresponding eight columns from each half of the label. Their $\mathbb F_9$-span therefore defines a rank-one stabilizer projector by Section 2, and no nonzero label vanishes on eight sites. The projector gives the desired $\mathrm{AME}(16,9)$ state. For an explicit prime-field basis in the projector construction use each row and $i$ times that row.

Apply Section 1 to these three parents. The seed eigenvectors can be taken directly from the two $w_j$ and a multiplicity basis, or from the nine trine blocks and a multiplicity basis. Every pair of registers is combined at the same site index. This completes the three constructions.

## 6. Reproduction and scope

Run `python3 -I -B verify_all.py` in the deliverable directory. Its stdout is recorded in `verification_output.txt`. The verifier uses only Python integers and the standard library. It encodes $a+bi$ in the nine-element field as $a+3b$. The trine coordinates are checked as integer pairs $(2\cos,2\sin/\sqrt3)$ and the two-vector mixture by its integer squared weights. No rounded state or numerical tolerance enters the tests.

The first negative control swaps quinary sites 0 and 1. This preserves the individual code properties and produces 11 simultaneous visibility sets, so the disjointness test rejects it. The second erases a site of the nine-level parent and fails the alternating-product test. Failure of a sufficient condition alone would not establish nonexistence.

The search used five-position orbits of sites under addition of three modulo fifteen. The quinary rows and the ternary graph used to generate the stabilizers were chosen with that symmetry to reduce the search. The final verifier uses every cut and assumes no orbit reduction. The conclusions are existence results and restricted rank optima. Neither a general classification nor an impossibility statement for the remaining dimensions follows.
