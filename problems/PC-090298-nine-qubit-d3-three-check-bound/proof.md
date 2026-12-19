# PC-90298 · A sharp bound for three Pauli checks covering nine qubits

**Partial result.** Call a Pauli a scalar check if it acts as a scalar on every code vector. This is stronger than having scalar compression. Checks cover the qubits if every site occurs in the support of some check. Independence is binary independence modulo phases.

**Theorem.** Among nine-qubit codes of distance at least three admitting three independent scalar Pauli checks which together cover all nine qubits, the maximum dimension is **12**. The upper bound also holds if three independent scalar checks have a site where their local restrictions have binary rank one.

More precisely, if a rank-13 code admits three independent scalar checks, their local syndrome triples, up to equivalence, must be

```math
(000),\quad (246)^2,\quad(257)^2,\quad(347)^2,\quad(356)^2. \tag{1}
```

The superscript denotes repetition. Exactly one site is unused, and the checks have local rank two at each other site. Even in (1) the code intersects each of four specified 16-dimensional Pauli sectors in dimension at most three. Its orthogonal projection onto each has rank between two and five. It cannot be invariant under both additional Paulis defining those sectors. Section 7 gives these sectors and a quantitative constraint.

The theorem imposes no purity, additivity or graph assumption. It holds in any local Pauli frames obtained by conjugating each site's axes by a common one-qubit unitary, since the detectable operator space is preserved by these conjugations and permutations.

[Zhang and Cui, #3039](https://github.com/OpenRSI-Foundation/physics-commons/issues/3039) reduced the three-check problem to seven patterns. We use their numbering and rederive the initial reduction. Of those seven, rows 7, 8, 10 and 11 fall to a compression-rank argument, row 2 to integer rounding of a commuting average, and row 3 to a noncommuting average and a certificate involving a single codeword. Row 0 is (1). We also recertify the six previously excluded patterns (note: the scalar weight tables for rows 1, 4, 5, 6, and 12 in `verify_all.py` match the pinned [#3039 `weights.json`](https://github.com/DelicateNorman/pc-90298/blob/094389c86c1f88bfaee99240137e0cca4705b9c4/submission/weights.json) after label conversion and sign convention; row 9 uses a distinct certificate found here, and the six new exclusions — rows 2, 3, 7, 8, 10, and 11 — plus the row-0 obstruction are new). The [unrestricted question](https://github.com/OpenRSI-Foundation/physics-commons/issues/2883) remains open.

## 1. The reduction to 13 patterns

Suppose $P$ has rank $K=13$ and satisfies Knill–Laflamme. This suffices for upper bounds, since any higher-dimensional code passes its detection conditions and scalar checks to every 13-dimensional subspace. Write $W$ for an isometry onto $P$. Work with Hermitian Pauli representatives, multiplying their labels by XOR. Let $\chi_e(f)$ be the commutation sign. The initial reduction follows [#3039, Sections 2–3 and 6](https://github.com/DelicateNorman/pc-90298/blob/094389c86c1f88bfaee99240137e0cca4705b9c4/submission/proof.md).

Let $A_i$ sum $\mathrm{Tr}(Pf)^2$ at weight $i$, and $B_j$ sum $\mathrm{Tr}(PePe)$ at weight $j$. Pauli expansion gives $`512 B_j=\sum_i K_j(i) A_i`$, where $`K_j(i)=[t^j](1+3t)^{9-i}(1-t)^i`$. Detection gives $`13 B_j=A_j`$ for $j\le2$. Spin flip $\widetilde P=Y^{\otimes9}\overline P Y^{\otimes9}$ yields $`S_0=\mathrm{Tr}(P\widetilde P)=\sum_i(-1)^i A_i/512\ge0`$. Substituting the polynomial $`10+2K_1(i)+K_2(i)-4(-1)^i=8(i-7)^2-4-4(-1)^i`$ of [proposal #2883](https://github.com/OpenRSI-Foundation/physics-commons/issues/2883) gives

```math
\frac{85}{208}A_1+\frac{31}{104}A_2+\frac{A_3}4+
 \frac{A_4}8+\frac{A_5+A_9}{16}+4S_0=\frac{13}4. \tag{2}
```

For the 28 errors $\mathcal E$ consisting of identity and all single-site errors, the concatenated maps $eW$ have Gram matrix $G\otimes I_{13}$, with $G_{ef}=\mathrm{Tr}(Pe^\dagger f)/13$. Weight-one and weight-two labels occur respectively four and two times among ordered off-diagonal products. Thus

```math
\|G-I\|_F^2=(4A_1+2A_2)/169\le16/85<1.
```

All 364 columns are independent.

Scalar checks commute, since anticommuting Paulis have no common eigenvector. For $h$ independent checks the joint sectors have dimension $N=512/2^h$ by the check-projector expansion. The syndrome of $e$ records its anticommutations with the generators. Errors of syndrome $s$ send the code to one common sector, so their count $n_s$ in $\mathcal E$ satisfies $13n_s\le N$.

Take $h=3$, so $n_s\le4$. Identify syndromes with binary integers $0,\ldots,7$. A site contributes a triple $a,b,a+b$ for $X,Z,Y$. The moments $`\sum_s n_s s`$ and $`\sum_s n_s ss^\top`$ vanish in the binary field. Each site contributes zero to the first and $ab^\top+ba^\top$ to the second, whose sum vanishes by commutativity. The four missing occurrences from four copies of the cube therefore consist of two pairs. Indeed two distinct odd-multiplicity points cannot sum to zero. Four distinct points with zero sum translate to $0,a,b,a+b$ with $a,b$ independent, whose second moment is nonzero and unchanged by that translation.

Write $M$ for the two missing pair labels and $R$ for the list of sites $(0,j,j)$, recording only $j$, including $j=0$ for a wholly unused site. The remaining $b=9-|R|$ sites are Fano lines, triples of distinct nonzero labels summing to zero. If $`d_j=4-2\mathrm{mult}_M(j)-2\mathrm{mult}_R(j)`$ for $j\ne0$, the multiplicity of line $L$ is $`(\sum_{j\in L}d_j-b)/2`$, because distinct lines meet once.

| Row | $M$ | $R$ | Exclusion or remaining case |
|---:|:---:|:---:|:---|
|0|11|0|Section 7, unresolved|
|1|12|0|Scalar certificate|
|2|11|246|Commuting average|
|3|11|247|Two-projector certificate|
|4|12|146|Scalar certificate|
|5|12|147|Scalar certificate|
|6|12|344|Scalar certificate|
|7|12|345|Four commuting errors|
|8|12|347|Four commuting errors|
|9|12|447|Scalar certificate|
|10|12|456|Four commuting errors|
|11|01|1|Four commuting errors|
|12|01|2|Scalar certificate|

Since identity is present, $n_0=2$ or $4$. Besides identity there are either one or three single-site zero occurrences. This determines the allowed lengths of $R$ and the exceptional possibility $R=0$. The verifier enumerates the 36 missing-pair multisets, discards those with no identity slot, tries the allowed $R$ and applies the line formula. Sorting sites and axes and minimizing over 168 changes of binary basis gives exactly this table. Local axis permutations are implemented up to sign by unitaries. Generator signs never affect the tests.

## 2. Pauli coordinates inside a check sector

Let $H$ be the binary group generated by the checks and $C=H^\perp/H$, using the commutation pairing. Inside the chosen $N$-dimensional sector, representatives of the $N^2$ classes in $C$ form an orthogonal operator basis with squared norm $N$. Indeed the check-projector expansion makes the restricted trace zero outside the identity class. Changing representatives introduces at most signs on the sector.

For Hermitian operators $U,V$ supported there put

```math
a_{UV}(f)=\mathrm{Tr}(Uf)\mathrm{Tr}(Vf),\qquad
 b_{UV}(e)=\mathrm{Tr}(UeVe)=\frac1N\sum_{f\in C}\chi_e(f)a_{UV}(f).
 \tag{3}
```

Write $`a_U,b_U`$ when $U=V$, and use the same convention for $s_U$ below. All arrays use unnormalized traces. Equation (3) follows by expanding $V$ in the restricted Pauli basis and conjugating each basis element by $e$. For $H$ entirely even in weight, spin flip preserves the sector and

```math
s_{UV}(e)=\mathrm{Tr}(Ue\widetilde V e)
 =\frac1N\sum_{f\in C}(-1)^{\mathrm{wt}(f)}\chi_e(f)a_{UV}(f)\ge0
 \tag{4}
```

for positive semidefinite $U,V$. Weight parity is well defined on these classes since multiplying by a commuting even-weight Pauli preserves it. Only even groups are used for (4).

Call a class low if it has a representative of weight at most two. These classes are precisely products of two members of $\mathcal E$ of the same syndrome, allowing repetitions. They obey $`13b_P(e)=a_P(e)`$. This is an equality per label, with no symmetry assumption on $P$.

To decode the verifier's integers, bit $j$ is the $X$ exponent on site $j+1$ and bit $9+j$ the $Z$ exponent, for $`0\le j<9`$. In each row use $R$ first, then the lines lexicographically. Inside a sorted triple use $X,Z,Y$ in order. The $X,Z$ exponents of a check are respectively its syndrome bits on $Z,X$. A quotient representative is the smallest integer in its coset unless specified otherwise.

## 3. Four commuting errors constrain the spectrum

Let $`e_0,e_1,e_2,e_3\in\mathcal E`$ be mutually commuting errors in one syndrome. Suppose that $`u_i=e_0e_i`$ for $i=1,2,3$ are independent modulo $H$. They are commuting involutions in the 64-dimensional sector. Define $`f=u_1u_2u_3`$. Each joint sign space has dimension eight. All six single and double products of the $u_i$ are low, hence their compressions are scalars.

For $t\in\{\pm1\}^3$, compression of the joint projector is

```math
\frac18\big(d_t I+t_1t_2t_3 T\big),\qquad
 T=W^\dagger fW,\qquad
 d_t=1+\sum_i t_i c_{u_i}+\sum_{i<j} t_i t_j c_{u_i u_j}.
```

It is positive semidefinite of rank at most eight, so it has nullity at least five. For positive parity $`d_t=-\lambda_{\min}(T)`$ and for negative parity $`d_t=\lambda_{\max}(T)`$. The average of $d_t$ over either parity is one, since neither a single nor a double character is constant on a parity class. Both extrema are therefore $\pm1$ with multiplicity at least five each, and Fourier inversion makes all six scalars zero. In particular

```math
b_P(f)=\mathrm{Tr} T^2\ge10. \tag{5}
```

The verifier checks independence and commutativity before using any such bound. Combining (5) with (3) excludes rows 7, 8, 10, 11 by the certificates in Section 5.

## 4. Rounding for row 2

In row 2 take the product of all four errors in each size-four syndrome, ignoring phases, including the size-four syndrome of identity. The seven resulting classes together with zero form a commuting subgroup $F$ of order eight in $C$. This calculation uses just the listed triples. The seven representatives are $7,25,30,49154,49157,49179,49180$.

Choose commuting Hermitian generators and average $P$ under conjugation by $F$ to get $D$. It is block diagonal on the eight joint spaces. With $t_i$ the traces of the eight blocks,

```math
\sum_i t_i=13,\quad 8\sum_i t_i^2=169+\sum_{0\ne f\in F} a_P(f),\quad
 \mathrm{Tr}D^2=\frac18\sum_{f\in F}b_P(f).
```

The second equality is character Parseval, and the last uses that averaging is an orthogonal projection on operator space. For a positive contraction of trace $t=m+r$ with $m$ integral and $`0\le r<1`$, the squared Hilbert–Schmidt norm is at most $m+r^2$, by concentrating eigenvalues at 0 and 1. Thus $`t_i^2+t_i-\mathrm{Tr}(D_i^2)`$ for a block $D_i$ is at least $m^2+(2m+1)r\ge3t_i-2$, the latter inequality following by linear interpolation at adjacent integers. Summing gives at least $23$. Equivalently,

```math
\sum_{0\ne f\in F}\big(a_P(f)+13-b_P(f)\big)\ge 8\cdot23-169=15. \tag{6}
```

The scalar certificate contradicts (6). The same physical pattern supports the dimension-12 example in Section 8.

## 5. Exact scalar certificates

The integer data SCALAR in the accompanying verifier specify linear combinations. Each key within a type is a multiplier applied to **each** listed label. In this table $`a=a_P,b=b_P,s=s_P`$, and the constant $1$ is represented by $a(0)/169$.

| Type | Expression at the indicated label $e$ | Sign |
|:---:|:---|:---|
| K | $N(13b(e)-a(e))$ | zero, low labels only |
| S | $N s(e)$ | nonnegative |
| Q | $N(b(e)-10)$ | nonnegative by (5) |
| T | $N(\sum_{0\ne f\in F}(a(f)+13-b(f))-15)$ | nonnegative by (6) |

The total must be nonnegative. After using (3)–(4) and multiplying by 169, **every coefficient** of $a(j)$ is strictly negative. As $a(0)=169$ this is impossible. The verifier evaluates coefficients on the entire quotient, without a symmetry assumption. For example, for row 2 the maximum is $-4394$, and type T has positive multiplier 169. Since $\sum_j a(j)=64\cdot13$, the other rows of that combination actually force the left side of (6) to be at most $15-4394\cdot13/169^2=13$.

As a separate consequence two further configurations are impossible even for just two scalar checks. They have six sites $(123)$ and three sites $(0,j,j)$ with $j$ listed by either $001$ or $012$. These are the auxiliary keys $(2,5)$ and $(2,6)$ in SCALAR, with $N=128$ and only type K used. Neither exclusion assumes there is a third check.

## 6. Row 3 and a single distinguished codeword

### 6.1. An analytic upper bound

The same size-four syndrome products now give the subgroup

```math
F=\{0,7,25,30,20482,20485,20507,20508\}
```

in $C$. Its commutation radical is $\{0,z\}$ with $z=7$. Thus some two members anticommute. Define

```math
D=\tfrac18\sum_{f\in F} fPf,\qquad
 \delta=13-\mathrm{Tr}D^2,\qquad
 a=|\mathrm{Tr}(Pz)|.
```

Conjugations form a group even when their Pauli representatives anticommute, since phases cancel. As before $`\mathrm{Tr}D^2=\tfrac18\sum_{f\in F} b_P(f)`$. The positive contraction $D$ commutes with $F$, and its two $z$-blocks have traces $(13\pm a)/2$ in some order. In each block every eigenvalue has even multiplicity. Indeed within an eigenspace of $D$ and $z$, one of the anticommuting involutions interchanges the two sign spaces of the other.

Order all eigenvalues decreasingly, keeping equal pairs from the same block together. Let $\lambda$ be the thirteenth eigenvalue, hence also the fourteenth. Write $r$ for the sum of deficits from 1 among the first twelve. The tail has trace $1+r$. Estimating $x(1-x)$ by $\lambda(1-x)$ on the first twelve and $(1-\lambda)x$ on the tail gives

```math
\delta\ge1-\lambda+r,\qquad 2\lambda\le1+r.
```

Consequently $\delta\ge\lambda$. If $a\le1$ and the top twelve split six and six, the block contributing the next pair gives $2\lambda\le(1+a)/2+r$. If the split is uneven one block contributes at least eight, giving $r\ge8-(13+a)/2$. In both cases $\delta-\lambda\ge(1-a)/2$ (use $\lambda\le1$ in the uneven case). It follows for every $a$ that

```math
\delta-\lambda\ge (1-a^2)/8.
```

There is a unit codeword orthogonal to the first twelve eigenvectors. Let $p$ project onto it. Then $\mathrm{Tr}(pD)\le\lambda$, which after substitution yields

```math
\mathcal L:=\sum_{f\in F}\big(b_{Pp}(f)+b_P(f)\big)-a_P(z)-103\le0. \tag{7}
```

### 6.2. A rational lower bound for every codeword

For any rank-one projector $p\le P$, use the abbreviations

```math
(A,U,C')=(a_P,a_p,a_{Pp}),\qquad
 (B,V,J)=(b_P,b_p,b_{Pp}).
```

For each class $j$, the entries of the first triple are $`x_j^2,y_j^2,x_j y_j`$ with $`x_j=\mathrm{Tr}(Pj),y_j=\mathrm{Tr}(pj)`$. In particular the mixed coordinate is signed.

Here are all expressions used by DUAL. Every equality in the middle four rows follows from scalar compression to the whole code. The first uses rank one. The four shadow rows use (4) for positive operators among $P,p,P-p$.

| Key | Expression | Applicability |
|:---|:---|:---|
| pure | $V-U$ | zero everywhere |
| KL | $B-A/13$ | zero on low classes |
| mixed | $J-U$ | zero on low classes |
| equalA | $A-169U$ | zero on low classes |
| equalC | $C'-13U$ | zero on low classes |
| shadowP | $s_P$ | nonnegative |
| shadowR | $`s_P-2s_{Pp}+s_p`$ | nonnegative |
| shadowCross | $`s_{Pp}-s_p`$ | nonnegative |
| shadowp | $s_p$ | nonnegative |
| odd | $12+A-B$ | nonnegative |

For the last row let $t_i\in[-1,1]$ be the 13 eigenvalues of the Pauli compression. Then $`13-B+A=13-\sum t_i^2+(\sum t_i)^2`$ is affine separately in every variable, so its minimum on the cube is attained at a vertex. There it is the square of an odd integer, at least one.

The finite certificate can be checked as follows.

1. Use the quotient in Section 2. DUAL stores weights multiplied by $10^8$. A key label means all classes having that orbit minimum in the verifier's function **representatives**. This is just a compression of the data. The verifier expands the weights, checks all low-label requirements and signs, and tests each of the 4096 classes individually. No averaging of the chosen word is required.
2. In (7) and the odd rows write the constant 1 as $U(0)$. Subtract the weighted expressions from $\mathcal L$, using (3)–(4) to expand them. Call the residual coefficients $`\alpha_j,\beta_j,\gamma_j`$ in order $A,U,C'$. The verifier uses integers scaled by $64\cdot13\cdot10^8$.
3. At zero the residual contributes $`169\alpha_0+\beta_0+13\gamma_0=74145037/400000000`$. For each other class put $\epsilon=1/50000$. The verifier checks

```math
\alpha_j+\epsilon\ge0,\qquad \beta_j+\epsilon\ge0,\qquad
 4(\alpha_j+\epsilon)(\beta_j+\epsilon)\ge\gamma_j^2.
```

These are exactly the conditions for the quadratic residual to be at least $`-\epsilon(x_j^2+y_j^2)`$. The rational allowance accounts for rounding the weights. By orthogonality the sum of $`x_j^2+y_j^2`$ off zero is $64(13+1)-169-1=726$. All subtracted expressions with positive multipliers are nonnegative, and only equalities may have negative multipliers. We obtain

```math
\mathcal L\ge\frac{74145037}{400000000}-\frac{726}{50000}
 =\frac{68337037}{400000000}>0.
```

The verifier also recomputes the 12,288 residual coefficients using a 12-bit Walsh transform and a sitewise commutation test. This gives the same inequality, which contradicts (7) for its distinguished word. Together with Section 5 this leaves exactly the necessary pattern (1).

## 7. The remaining pattern has to mix four sectors

This section uses no invariance assumption on $P$. Work in the 64-dimensional check space of row 0. Site 1 is the untouched qubit. Put

```math
F_1=30,\quad F_2=52224,\quad F_3=52254,\qquad L=52344,
 \qquad \mathcal F=\{0,F_1,F_2,F_3\}.
```

Here and below integers as operators mean their Hermitian Pauli representatives. Products of labels may have phases. The joint sectors of $`F_1,F_2`$ will be denoted by $\alpha,\beta,\ldots$ with projectors $Q_\alpha$. Each has dimension 16.

**Claim.** Every $\dim(\mathrm{ran}P\cap\mathrm{ran}Q_\alpha)\le3$. In addition, for $D=\frac14\sum_{f\in\mathcal F}fPf$,

```math
0<16(13-\mathrm{Tr}D^2)\le13-\sum_{i=1}^3 a_P(F_i). \tag{8}
```

### 7.1. The operators

The six occupied nonzero syndromes have four mutually commuting errors each, and the independence test of Section 3 holds for all six. Thus all 36 weight-two products of distinct errors within them have zero compression. Denote their classes by $\mathcal Z$. The following table specifies operators for three directions.

| $i$ | $F_i$ | $D_i$ | $D'_i$ | $E_i$ | $E'_i$ |
|---:|---:|---:|---:|---:|---:|
|1|30|6|96|10|160|
|2|52224|3072|12288|17408|69632|
|3|52254|3078|12312|66690|20520|

Here $D_i$ are Pauli labels, distinct in meaning from the averaged operator $D$ in (8). The following facts are checked directly by **row_zero**.

* The three original generators with $`F_1,F_2,L,D_1,D_2`$ are independent and commute. They are real and act trivially on the untouched qubit. Their joint spaces are thus one-dimensional on the other eight qubits and have real unit basis vectors. The label of $D_3$ is the sum of those of $`D_1,D_2`$. On a fixed $\alpha$, $D'_i$ agrees with $LD_i$ up to sign, since $`D_i D'_i L`$ belongs to $\mathcal F$ modulo $H$ and phase.
* All of $`D_i,D'_i,F_iD_i,F_iD'_i,E_i,E'_i,E_iD_i,E'_iD'_i`$ belong to $\mathcal Z$ modulo phase and checks. Each of $`E_i,E'_i`$ flips $L$ and both $F_j$ for $j\ne i$, preserving $F_i$. They act trivially on site 1. Thus direction $i$ pairs each $\alpha$ with the other sector $\beta$ of the same $F_i$ sign. The three directions give its three distinct neighbors.
* $`E_i,E'_i`$ commute with each other, and $`R_i=E'_i E_i`$ is real symmetric. Within a fixed $\alpha$ and sign of $L$, it preserves $D_i$ and flips the other two $D_j$.

In particular for any pair $\alpha,\beta$ along direction $i$,

```math
W^\dagger(Q_\alpha+Q_\beta)D_iW=
 W^\dagger(Q_\alpha+Q_\beta)D'_iW=0, \tag{9}
```

because $`Q_\alpha+Q_\beta`$ is a sign projector of $F_i$ inside the check space.

### 7.2. What an intersection of dimension four would force

Fix $\alpha$ and let $S$ be its intersection with the code, of dimension $k$. Inside $\alpha$ use coordinates $(\ell,x)$ with $\ell=\pm1$ the sign of $L$ and $x$ one of the four joint signs of $`D_1,D_2`$. Each coordinate has a two-dimensional fiber, site 1. The three $D_i$ give the three nonconstant binary characters of $x$, up to signs.

Let $J$ be an isometry onto $S$. Write $J_{\ell,x}$ for its two-row coordinate matrices. Since $D_i$ and $LD_i$ compress to zero on $S$, Fourier inversion gives

```math
J_{\ell,x}^\dagger J_{\ell,x}=M_\ell/4,\qquad
 M_\ell=J^\dagger (I+\ell L)J/2,\qquad M_++M_-=I_k .
```

Each $M_\ell$ has rank at most two, so $k\le4$. If $k=4$, both must be complementary rank-two projections, by diagonalizing $M_+$ and $I-M_+$. Hence $S$ splits into two actual sign subspaces of $L$, each of dimension two. On either one, in an orthonormal basis, the four coordinate maps are $U_x/2$ with $U_x$ unitary of size two.

Detection of each of the three Pauli axes on site 1 says that the average of $`U_x^\dagger \sigma U_x`$ is scalar. Its trace vanishes, so it is zero. The average conjugation thus acts on every matrix $A$ as $\mathrm{Tr}(A)I/2$. In particular the four matrices $U_x$ are Hilbert–Schmidt orthogonal. Indeed, applying this identity to matrix units says the four columns obtained by vectorizing $U_x/\sqrt2$ form a square matrix with orthonormal rows.

Assume $k=4$ from now on. The projection of the code into $\alpha$ lands exactly in $S$. To see this, first take an arbitrary codeword $w$ orthogonal to $S$. Its four coordinates $w_{\ell,x}$ obey

```math
\sum_x U_x^\dagger w_{\ell,x}=0,\qquad
 \sum_x D_i(x) U_x^\dagger w_{\ell,x}=0\quad(i=1,2,3)
```

for each sign $\ell$. These follow by pairing with vectors of the sign subspace of $S$, using orthogonality and zero compression of $D_i$. All Fourier coefficients vanish, so $Q_\alpha w=0$.

It follows from (9) that in the projection of the code onto each neighbor $\beta$, both $D_i$ and $D'_i$ compress to zero for its direction $i$ to $\alpha$. Within either $L$ sign in $\beta$, the two $D_i$ halves of any projected vector therefore have equal squared norm. Indeed the sum and difference of the two sign contributions to the $D_i$ expectation vanish.

### 7.3. A determinant obstruction

Fix one sign $\ell$ in $S$. Suppose that in each of the three neighboring sectors the projection of the code onto sign $-\ell$ is nonzero. For each neighbor choose a codeword with nonzero such component $w$. By the preceding paragraph both $D_i$ halves of $w$ are nonzero.

Put $v=E_i w$, now in $(\alpha,\ell)$. Both its $D_i$ halves are nonzero as $E_i$ commutes with $D_i$. Within either half of that target, the restrictions of both $v$ and $`R_i v=E'_i w`$ are orthogonal to the corresponding restrictions of the two-dimensional sign subspace of $S$. For the first vector this follows by pairing the original codeword with that subspace using $`E_i,E_iD_i`$. For the second use $`E'_i,E'_iD'_i`$. Only the source component $w$ can contribute, and $D'_i$ in the target agrees up to sign with $D_i$ at fixed $\ell$. The listed operators commute with their respective selectors $`D_i,D'_i`$.

A half consists of two coordinates $x,y$. There $R_i$ swaps the fibers with a common sign, since it is real symmetric in the chosen real bases and acts trivially on site 1. Hence

```math
U_x^\dagger v_x+U_y^\dagger v_y=0,\qquad
 U_x^\dagger v_y+U_y^\dagger v_x=0.
```

A nonzero pair implies that the unitary $`U_x U_y^\dagger`$ has eigenvalue $1$ or $-1$, by adding and subtracting the equations. Its trace is zero by orthogonality, so its determinant is $-1$. This says $`\det U_x=-\det U_y`$. The three matchings exhaust all six pairs of the four coordinates, which is impossible already on a triangle.

For each $\ell$ there must therefore be a neighbor missing the entire $-\ell$ component. If the same neighbor works for both signs, its projection is zero. Otherwise two distinct neighbors each have projection supported on a single $L$ sign.

### 7.4. Dimension count without simultaneous invariance

For each neighbor $\beta$, let $U_\beta$ now denote the row space of $Q_\beta W$ in the logical space, of dimension $r_\beta$. Equivalently this is the range of $W^\dagger Q_\beta$. For every pair of sectors the joint projection of the code into their sum has rank at most eight. Indeed the pair is a sign space of some $F_i$, and Section 3 gives at least five eigenvectors of the opposite sign in the compression, because the six quadruple products represent the $F_i$ twice each. Thus

```math
\dim(U_\beta+U_\gamma)\le8.
```

With the exact four-dimensional summand $S$ in $\alpha$ this gives $r_\beta\le4$ for every neighbor. Their three row spaces together span dimension nine, so none is zero.

Let $\beta,\gamma$ be the two single-sign neighbors and $\eta$ the third neighbor. Write $`j_{\beta\gamma}=\dim(U_\beta\cap U_\gamma)`$ and likewise for the other pairs. We show

```math
2r_\beta-4\le j_{\beta\gamma}+j_{\beta\eta}. \tag{10}
```

Set $A=W^\dagger Q_\beta W$ and $`T_i=W^\dagger Q_\beta D_i W`$. For the direction to $\alpha$, $T_i=0$ by (9). For either other direction, (9) makes $T_i$ the negative of the corresponding matrix at the other end of that edge. Its range therefore lies in the intersection of the two row spaces. Call the two possibly nonzero matrices $T,T'$. At the single $L$ sign present in $\beta$, the four coordinate Grams are $(A\pm T\pm T')/4$ in some order. Each has rank at most two. On the support of $A$ normalize by $A^{-1/2}$. Both $I+B$ and $I-B$ have rank at most two for $B=A^{-1/2}(T+T')A^{-1/2}$. This forces at least $r_\beta-2$ eigenvectors of each sign $\pm1$ in $B$ and proves (10) by rank subadditivity.

Apply (10) also to $\gamma$ and add. Then

```math
\begin{aligned}
 \dim(U_\beta+U_\gamma+U_\eta)
 &\le r_\beta+r_\gamma+r_\eta-j_{\beta\gamma}
       -\max(j_{\beta\eta},j_{\gamma\eta})\\
 &\le 4+r_\eta\le8.
 \end{aligned}
```

This contradicts nine. Thus $k\le3$ as claimed. If $P$ commuted with both $`F_1,F_2`$, its rank would be at most $4\cdot3=12$. The average $D$ is the orthogonal projection of $P$ onto the block diagonal operators. Consequently $`13-\mathrm{Tr}D^2=\|P-D\|_F^2>0`$.

There is a useful distinction between projections and intersections here. Define $`r_\alpha=\mathrm{rank}(Q_\alpha W)`$ and $k_\alpha=\dim(S)$ for each sector without assuming $k_\alpha=4$. The pair bound on row spaces implies

```math
13\le r_\alpha+3(8-r_\alpha),\qquad
 k_\beta\ge13-r_\alpha-8 \quad(\beta\ne\alpha).
```

Indeed each of the three other spaces adds at most $8-r_\alpha$ dimensions beyond $U_\alpha$, and $k_\beta$ is the nullity of projection onto the other three sectors. Since $k_\beta\le3$, necessarily $2\le r_\alpha\le5$.

Moreover, if any $k_\alpha=3$, the entire code is pure. To verify this, diagonalize the two effects $`M_+,M_-`$ of Section 7.2 in that intersection. The eigenvalues of $M_+$ are $1,t,0$ with $0\le t\le1$. At either sign the nonzero part of each $J_{\ell,x}$ factors as an isometry from the support of $M_\ell$ into site 1, times $\sqrt{M_\ell}/2$. Fix a site-1 Pauli $\sigma$ of scalar compression $c$. When $`0<t<1`$, both isometries (at each $x$) are square. In each sign the endpoint vector supported wholly on that sign has average expectation $c$, so the other column of the unitaries has average $-c$ by tracelessness. The middle vector therefore has expectation $t(-c)+(1-t)(-c)=-c$, forcing $c=0$. At $t=0,1$ a whole two-dimensional sign subspace gives the same conclusion directly by trace. This handles all site-1 axes. Every other nonidentity low-weight Pauli either changes the original check sector or belongs to $\mathcal Z$, so also has zero compression.

For the upper bound in (8) put $`a=a_P,b=b_P,s=s_P`$. The verifier expands

```math
\sum_{i=1}^3 a(F_i)+143-4\sum_{i=1}^3 b(F_i)
 +4\sum_{f\in\mathcal F}s(f)
 -\sum_{e\ {\rm low}} w_e\big(b(e)-a(e)/13\big),
```

where $w_0=28$, $w_e=8$ on the three site-1 axes and $w_e=4$ on $\mathcal Z$. Substituting $143=143a(0)/169$ and (3)–(4), all coefficients of $a(j)$ are nonpositive. Dropping the nonnegative shadow terms and using $`\mathrm{Tr}D^2=(13+\sum_i b(F_i))/4`$ gives (8).

## 8. Sharpness and the four-check consequence

The construction of [Yu, Chen, Lai and Oh, Eq. (2)](https://arxiv.org/pdf/0704.2122) takes the $Z$-translates of the nine-cycle graph state with the following digit strings denoting sets of sites.

```math
\begin{array}{rrrrrr}
 \varnothing&267&459&2368&3589&23456789\\
 147&1246&1579&1234678&1345789&1235689
 \end{array}
```

They are distinct graph-basis vectors. If $\Gamma$ is the binary cycle adjacency matrix, a Pauli $(x,z)$ shifts a graph word by $z+\Gamma x$ up to a phase. This follows from the stabilizers $`X_i Z_{i-1} Z_{i+1}`$ with cyclic indices. The verifier checks that every nonidentity Pauli of weight at most two shifts the twelve words off the list. A weight-three vertex stabilizer whose site occurs in some but not all words has nonconstant diagonal, so the distance is exactly three.

The graph stabilizer with binary support $x$ acts by the sign $(-1)^{x\cdot w}$ on word $w$. Three products of vertex stabilizers fixing all twelve words have generator index sets $\{2,6\}$, $\{5,9\}$ and $\{3,8\}$, respectively. Their Pauli labels are $43554,86800,169092$. They are independent and cover all nine sites. The verifier identifies row 2, proving sharpness for the stated class. Adding word $\{1\}$ still respects the three checks but fails detection, in particular for $Z_1$ which connects it to the empty word. This is the failing control.

Together Sections 1–6 give the theorem. As a further check, (1) by itself precludes four independent scalar checks. A four-dimensional group restricting with rank two at any site has a three-dimensional subgroup of local rank one there, by taking the inverse image of a line in the local binary Pauli space. Local rank one in the whole group also gives rank one in some triple. Both contradict (1), and a group trivial at every site is impossible.

## 9. An exact barrier for the scalar approach

Row 0 admits a rational point for the scalar relaxation even after adding (5), the odd inequality from Section 6 and a commuting rounding test. In particular, the upper endpoint in (8) is attained in this relaxation.

Use the permutations in **row_zero_relaxation** of the verifier. A token $abc$ at site $i$ sends that site to site $a$ (zero-based) and its $X,Z$ axes to $b,c$, with $1=X,2=Z,3=Y$. Act on the quotient and label each orbit by its least representative. The following entries specify $144a_P(j)$ by orbit, with all other entries zero.

| Orbit | 0 | 3243 | 17517 | 17579 | 52345 | 52394 | 52395 | 54333 |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Value | 24336 | 182 | 13 | 13 | 720 | 234 | 610 | 210 |

Define $`b_P,s_P`$ by (3) and (4) formally. On all 4096 classes these data satisfy nonnegativity, $`a_P/13\le b_P\le13`$, $`b_P\le12+a_P`$, and low-class equalities with zero at every nonidentity low class. The three $F_i$ have $a_P=0$ and $b_P=143/12$, giving equality at the upper end of (8). The four other nonidentity classes in the order-eight group generated by $`F_1,F_2,L`$ have $`a_P=0,b_P=10`$. Consequently this group gives $61/4$ on the left of (6), above the threshold 15. These are formal squared traces only. There is no assertion that any projector realizes them.

**Reproduction.** Run the standalone standard-library verifier with Python 3.10 or newer in this directory.

~~~sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1 python3 verify_all.py > verification_output.txt
~~~

The script contains all weights and uses integers and exact fractions. Numerical linear programming was used to discover weights only. The finite certificate tests cover every quotient label. It also checks the syndrome enumeration, the Pauli identities behind Section 7, the known feasible scalar LP vector, and both graph-code controls. The spectral and subspace arguments are proved above. The script is a verifier for these calculations, not a decision procedure for arbitrary projectors.

**Limit.** The argument does not exclude a rank-13 code with fewer than three scalar checks, or a code mixing the four sectors in (1) subject to (8). The bound on intersections cannot be summed across sectors without invariance. In particular $12\le K_{\max}^{(2)}(9,3)\le13$ remains the unrestricted interval, as in [Anglès Munné and Huber, Table 1](https://arxiv.org/pdf/2603.19901).
