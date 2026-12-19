# Minimum numbers of bases for approximate projective 2-designs

## Results for PC-10476

**Sharp threshold in dimension seven.** For the uniform set of distinct rays, with the exact first moment and the two operator inequalities in the question,

```math
\quad m(7,\epsilon)=4\quad\Longleftrightarrow\quad
             \sqrt{3/7}\le \epsilon<1.\quad
```

Use the four bases with entries $7^{-1/2}\exp(2\pi i(ax^2+bx)/7)$, where $x$ indexes rows, $b$ indexes columns, and $a\in\{0,1,2,4\}$. The threshold is global over **all** choices of four bases. Sections 1–2 give a short proof independent of the computational certificates.

**Every prime power and twice every odd prime power.** Write $s=d(d+1)/2$, $h=\lceil(d+1)/2\rceil$. For every dimension in these families there is an explicit range near 1 on which $m(d,\epsilon)=h$. The following sufficient cutoffs are generally conservative. The lower endpoint is included in each row.

| Dimension | Sufficient lower endpoint for $`\epsilon<1`$ | Construction |
|---|---:|---|
| Odd prime power $d$ | $\sqrt{1-1/(h^2-h+1)}$ | §3, selection from quadratic phase bases |
| $d=2^r\ge4$ | $1-1/[65536(d+1)^2d^2 9^r]$ | §4, small explicit phase changes |
| $d=2q$, $q$ odd prime power | $1-1/[2048(q+1)^4(128q(d+1))^2]$ | §8, two Fourier restrictions |
| $d=2$ | $1/2$ | §5, delete one basis |

At the other end, every prime power satisfies $m(d,\epsilon)=d+1$ for $`0<\epsilon<\sqrt{L(d,d)}`$ with $L$ in (1). The upper endpoint can be included for $d\ge4$ using the extension theorem in §5.

**Other exact values.** Every row gives a minimum throughout the indicated interval. Apart from the dimension-seven four-basis row, these intervals need not be maximal. The decimals are exact rationals.

| $d$ | $m(d,\epsilon)$ | Certified interval for $\epsilon$ | Bases |
|---:|---:|---|---|
| 4 | 3 | $[0.707,1)$ | §6 |
| 4 | 4 | $[3/8,1/2]$ | §5 |
| 4 | 5 | $(0,\sqrt{3/32}]$ | §5 |
| 5 | 3 | $[0.823,1)$ | §6 |
| 5 | 4 | $[(1+3/\sqrt5)/4,\sqrt{3/7}]$ | §5 |
| 5 | 5 | $[2/5,\sqrt{3/14}]$ | §5 |
| 5 | 6 | $(0,\sqrt{3/35}]$ | §5 |
| 6 | 4 | $[0.713,1)$ | §6 |
| 6 | 5 | $[0.536,\sqrt{21/64})$ | §6 |
| 6 | 6 | $[0.396,\sqrt{7/40})$ | §6 |
| 6 | 7 | $[0.219,\sqrt{7/96}]$ | §5–§6 |
| 7 | 4 | $[\sqrt{3/7},1)$ | §2 |
| 7 | 8 | $(0,\sqrt{3/49}]$ | §5 |

The open right endpoints below 1 in dimension six can also be included assuming the computer-assisted nonexistence theorem discussed in §5. The displayed dimension-six results do not use it. The closed upper endpoints in dimensions four and five use classification or extension results explicitly identified below.

**Why the operator norm matters.** Among *mutually unbiased* triples the optimal errors in dimensions four and five are respectively

```math
-\tfrac14+\tfrac5{12}(r_*+\sqrt{3+r_*^2}),\qquad 2/\sqrt5,
 \qquad 625r_*^4+225r_*^2-594=0,\quad r_*>0 .
```

Each exceeds the corresponding three-basis error certified in §6. Thus even when enough mutually unbiased bases exist, restricting to them can lose feasibility at the minimum basis count. See §7.

This is a partial solution building on accepted submission [#3049](https://github.com/OpenRSI-Foundation/physics-commons/issues/3049) (which establishes closed-form $d=2,3$ thresholds, computability in principle, and the unsharpened shared-ray variance lower bound in arbitrary dimension). In particular, no full formula for arbitrary $(d,\epsilon)$ or claim of priority is made. [McNulty and Weigert, §9.7](https://arxiv.org/pdf/2410.23997#page=68) pose the question. The precise convention here is the one in the attachment and [Ambainis and Emerson, Definition 2](https://arxiv.org/pdf/quant-ph/0701126#page=2).

## 1. A lower bound that allows common rays

Both untransposed moments may be restricted to $V=\mathrm{Sym}^2(\mathbb C^d)$. On that space put $`E=sM_D-I_V`$. Both moments vanish on $V^\perp$. The error is $\|E\|_{\rm op}$, and $\mathrm{tr}E=0$. Since $`\epsilon<1`$ forces full rank on $V$, one needs $md\ge |D|\ge s$, hence $m\ge h$.

The unsharpened shared-ray variance bound $\mathrm{tr}(E^2) \ge s(d-1)(d+1-m)/(2dm)$ for arbitrary $d$ was previously derived in accepted submission [#3049](https://github.com/OpenRSI-Foundation/physics-commons/issues/3049). Here we add the parity-sharpened factor $s/(2\lfloor s/2\rfloor)$ and the rigidity characterization of equality: for $1\le m\le d+1$ we have

```math
\quad \epsilon^2\ \ge\ L(d,m)
 := \frac{s}{2\lfloor s/2\rfloor}
    \frac{(d-1)(d+1-m)}{2dm}.\quad                 \tag{1}
```

The right side decreases with $m$. Equality requires pairwise mutually unbiased bases (MUBs), meaning all cross-basis squared overlaps equal $1/d$.

To see this, take the partial transpose on the second tensor factor, as in the spectral approach of [Castellano et al., Theorem 5](https://arxiv.org/pdf/2602.13099#page=5). It preserves Hilbert–Schmidt norm. The operator

```math
A=M_D^\Gamma=\frac1{|D|}\sum_{v\in D}|P_v\rangle\!\rangle\langle\!\langle P_v|
```

acts on matrices with the Hilbert–Schmidt inner product. The exact first moment gives $A(I)=I/d$. The other part, on traceless matrices, is positive with trace $(d-1)/d$. Its range lies in the sum of the $m$ traceless diagonal spaces in the given bases, each of dimension $d-1$. This argument counts a shared ray just once. Cauchy–Schwarz on the nonzero eigenvalues gives

```math
\mathrm{tr} M_D^2=\mathrm{tr} A^2
 \ge \frac1{d^2}+\frac{(d-1)^2}{d^2m(d-1)}.
```

Consequently $\mathrm{tr}E^2=s^2\mathrm{tr}M_D^2-s\ge s(d-1)(d+1-m)/(2dm)$.
For traceless Hermitian $E$ with eigenvalues in $[-\epsilon,\epsilon]$, the sum of their squares is at most $2\lfloor s/2\rfloor\epsilon^2$. Indeed each positive or negative part has the same absolute sum, at most $\lfloor s/2\rfloor\epsilon$ by considering the less numerous sign. This proves (1).

Equality requires the full $m(d-1)$ traceless rank. Two bases sharing a ray have $P_v-I/d\ne0$ in both diagonal spaces and would lose rank. With disjoint rays, on the traceless space $md A$ is the sum of the $m$ orthogonal projections onto the respective diagonal spaces, since summing the projectors of one basis implements diagonal projection. Equality in Cauchy–Schwarz makes that sum the identity on its range. Testing on each summand's range shows the ranges are pairwise orthogonal. Their generating inner products are $|\langle v,w\rangle|^2-1/d$, as claimed.

For disjoint bases $|D|=md$ and $`\sum_{v\in D}P_v=mI`$, giving the exact first moment. Let $T=\sum_v |v^{\otimes2}\rangle\langle v^{\otimes2}|$. In this case

```math
s M_D=\frac{d+1}{2m}T.                                   \tag{2}
```

Each basis contributes a rank- $`d`$ projection. A complete family of $d+1$ MUBs gives $T=2I_V$, since the traceless projections then decompose the entire traceless space and the Hilbert–Schmidt bound is attained with $E=0$.

## 2. Odd fields and the sharp four-basis threshold

Let $q=d$ be odd, a prime power, and $\psi(x)=\exp(2\pi i\mathrm{Tr}(x)/p)$ for the field trace to $\mathbb F_p$. Take the coordinate basis, indexed by $\infty$, and

```math
B_a(x,b)=q^{-1/2}\psi(ax^2+bx),\qquad a,x,b\in\mathbb F_q .
```

These are [the Wootters–Fields bases, Construction I](https://arxiv.org/pdf/quant-ph/0502031#page=1). Character orthogonality gives unitarity. For nonzero $c$, completing the square reduces the cross sums to a unit phase times $G(c)=\sum_x\psi(cx^2)$. Writing $\chi$ for the quadratic character with $\chi(0)=0$, counting square roots gives $G(c)=\chi(c)G(1)$. Moreover $|G(1)|^2=\sum_{u,v}\psi(uv)=q$ by $(u,v)=(x-y,x+y)$, and $\overline{G(1)}=\chi(-1)G(1)$. This proves mutual unbiasedness and disjointness.

Group tensor coordinates by $t=x+y$. Fourier combination over the column index $b$ replaces the $q$ tensor squares of each finite basis by one unit vector per block, without changing its projection sum. To see this, sum the tensor squares against $q^{-1/2}\psi(-bt)$. The inner character sum enforces $x+y=t$, and $x^2+y^2=t^2/2+2z^2$ with $z=(x-y)/2$. After removing a scalar phase this vector, in the ordered tensor coordinates of that block, is

```math
w_a^t=q^{-1/2}\sum_z \psi(2az^2)
 |t/2+z,t/2-z\rangle .
```

The coordinate basis contributes $w_\infty^t=|t/2,t/2\rangle$. Each symmetric block has dimension $h=(q+1)/2$. Its Gram matrix for all slopes is $I+C$, independent of $t$, with

```math
C_{ab}=\frac{\gamma}{\sqrt q}\chi(b-a),\quad
 \gamma=G(2)/\sqrt q,\qquad C_{a\infty}=C_{\infty a}=1/\sqrt q,
 \quad C_{\infty\infty}=0 .
```

Here $a,b$ are finite. The complete family gives $T=2I_V$, so $P=(I+C)/2$ is a rank- $`h`$ projection and $C^2=I$. For any $h$ selected slopes $S$, the synthesis matrix in each block is square. Its frame operator and Gram matrix have identical spectra including zeros. The factor in (2) is 1. Thus

```math
\|E\|_{\rm op}=\|C[S,S]\|_{\rm op}.             \tag{3}
```

For $q=7$, the nonzero squares are $1,2,4$. On $S=(0,1,2,4)$, the matrix $\sqrt7 C[S,S]/\gamma$ is

```math
K=\begin{pmatrix}
 0&1&1&1\\-1&0&1&-1\\-1&-1&0&1\\-1&1&-1&0
 \end{pmatrix},\qquad KK^*=3I .
```

Hence (3) gives exactly $\sqrt{3/7}$, matching (1). Fewer bases fail rank. As a control, $(0,1,2,3)$ gives nonorthogonal rows in the corresponding sign matrix. Its squared singular values still average 3, so the largest exceeds 3 and the threshold fails.

## 3. Choosing half the slopes for every odd prime power

This section proves the stated sufficient cutoff by a determinant argument. Write $n=q+1=2h$, $`P=UU^*`$ with $`U^*U=I_h`$, and $d_R=\det P[R,R]$. For a half-set $S$ write $S^c$ for the other half. The eigenvalues of $P[S^c,S^c]$ are the complements of those of $P[S,S]$, since $`U_{S^c}^*U_{S^c}=I-U_S^*U_S`$.

First, the principal minors are invariant under a doubly transitive permutation group. Represent finite slopes by $v_a=(1,a)^T$ and infinity by $v_\infty=(0,1)^T$. After conjugation by a diagonal unitary (entry $\gamma$ at infinity in $`D^*CD`$), the entries of $C$ become $`\gamma\chi(\det(v_a,v_b))/\sqrt q`$ for all slopes. Here $\bar\gamma=\gamma\chi(-1)$. An element of $`\mathrm{SL}_2(\mathbb F_q)`$ permutes the lines and rescales each representative. The character of the rescaling contributes just a sign per row and corresponding column. Any ordered pair of distinct lines can be mapped to any other by picking representatives with matching nonzero determinants. This proves the invariance.

Consider the real polynomial

```math
f(x)=\det(U^*\mathrm{diag}(x)U)^2
     =\left(\sum_{|S|=h}d_S\prod_{j\in S}x_j\right)^2.
```

It has nonnegative coefficients, degree at most two in each variable, and is real stable (nonzero when all arguments have positive imaginary part), since the matrix then has positive definite imaginary part. Write $`Z=[x_1\cdots x_n]f=\sum_S d_S d_{S^c}`$. Let $B_{jk}$, $j\ne k$, be the coefficient obtained by omitting $x_j$ and squaring $x_k$ instead. They have one common value $B$ by the preceding symmetry. We need

```math
Z>0,\qquad 2B\le Z.                \tag{4}
```

Here are details of the coefficient argument, following [Gurvits, Theorem 2.4 and Fact 4.9](https://arxiv.org/pdf/0711.3496#page=8). Extracting the coefficient of degree one in a variable preserves real stability or gives zero, by differentiation and specialization at zero. This standard closure result also follows from Gauss–Lucas and Hurwitz (homogeneity rotates the half-plane convention). In the unsquared determinant the weights $d_S$ sum to 1 and the inclusion weight of index $j$ is $P_{jj}=1/2$, by differentiation at all ones. Weighted AM–GM gives $`f(x)\ge\prod_j x_j`$ on positive arguments. At any extraction, fixing other variables positive leaves a polynomial $a+bt+ct^2$ with real roots if nonconstant, by stability and real specialization. Thus $b\ge 2\sqrt{ac}$ and

```math
b\ge\tfrac12\inf_{t>0}(a+bt+ct^2)/t .
```

The product lower bound therefore persists with at worst a factor of two lost per extraction. This proves positivity of $Z$. Extracting all but two variables gives $`B x_j^2+Zx_jx_k+B x_k^2`$. Its discriminant is nonnegative, proving (4).

For $|R|=h-1$, we have $`d_R=\sum_{k\notin R} d_{R\cup\{k\}}`$. For independent rows this follows by resolving the remaining unit normal with the rows of $U$, whose outer products sum to the identity. For dependent rows both sides vanish. Consequently

```math
\sum_{|S|=h}d_{S^c}\sum_{j\in S}d_{S\setminus\{j\}}
       =hZ+\sum_{j\ne k} B_{jk}\le 2h^2 Z .                \tag{5}
```

Indeed restoring $j$ gives the first term. Replacing $j$ by $k\in S^c$ gives exactly the ordered products of minors in $B_{jk}$, with first factor $d_{S^c}$.

Under weights $`d_Sd_{S^c}/Z`$, the mean of $\mathrm{tr}(P[S,S]^{-1})$ is at most $2h^2$ by the cofactor formula. Terms of zero weight in (5) can only add nonnegative amounts. By complement symmetry some positive-weight partition has the sum of its two inverse traces at most $4h^2$. If $\lambda_i$ are the eigenvalues of $C[S,S]$, this means

```math
\sum_i \frac1{1-\lambda_i^2}\le h^2 .
```

All terms are at least one, so each is at most $h^2-h+1$. Equation (3) proves the cutoff. For an explicit finite rule, order the field by polynomial-basis coordinates, put infinity last and enumerate half-sets lexicographically until $I-C[S,S]^2$ is positive definite with inverse trace at most $h^2$. This test uses rational arithmetic after the diagonal conjugation above because $\gamma^2=\chi(-1)$. Either half works. The enumeration can be exponential. For example, in dimension seven the first half passing this weaker test is the control from §2. It satisfies the §3 cutoff but fails the sharper §2 cutoff.

## 4. Explicit construction for powers of two

Let $d=2^r\ge4$, $k=d/2$, $F=\mathbb F_d$. Use an ordered binary basis $`e_0,\ldots,e_{r-1}`$ of $F$, write $`x=\sum x_j e_j`$, and let $\tau$ be the absolute trace to $\mathbb F_2$. Set

```math
\begin{split}
 Q_a(x)&=\sum_j x_j\tau(a e_j^2)
          +2\sum_{j<l}x_jx_l\tau(a e_j e_l)\pmod4,\\
 A(a)&=\sum_j2^j a_j,\qquad
 R(x)=\sum_j3^j(x^3)_j,\qquad B=3^r,\\
 L_0&=32(d+1)dB,\qquad \zeta=(L_0+i)/(L_0-i).
 \end{split}
```

In $Q_a$ the trace bits are read as integers. Use the coordinate basis and the $k$ bases indexed by $H=\{a:\tau(a)=0\}$, with entries

```math
U_a(x,b)=d^{-1/2}i^{Q_a(x)}(-1)^{\tau(bx)}\zeta^{A(a)R(x)},
 \qquad b\in F .                                           \tag{6}
```

Each is unitary by character orthogonality. We first analyze the sum $T$ with each column included, then show all rays are distinct.

**Block decomposition.** The polarization identity is
$`Q_a(x)+Q_a(y)-Q_a(x+y)=2\tau(axy)\pmod4`$, by expanding the bits. Taking Fourier combinations in $b$ as in §2 gives one unit column per slope in each block $x+y=t$. For $t\ne0$, use normalized symmetric coordinates indexed by the $k$ unordered pairs $\{x,x+t\}$. Up to a phase on each column the square synthesis matrix is

```math
W_{x,a}=k^{-1/2}(-1)^{\tau(a z_x)}\zeta^{A(a)R_x},
 \qquad z_x=x^2+tx,\qquad R_x=R(x)+R(x+t).
                                                               \tag{7}
```

All $R_x$ within this block are distinct integers in $[0,B)$. Indeed the ternary sum has no carries. Equality implies equal bitwise sums modulo two, hence equal $x^3+(x+t)^3=t z_x+t^3$. Equal $z_x$ gives the same pair since the kernel of $x\mapsto x^2+tx$ is $\{0,t\}$. For $t=0$, the coordinate basis contributes an identity to the frame operator. The other columns are given by the analogous rectangular matrix on all $x$, with $z_x=x^2$, $R_x=2R(x)$, and prefactor $1/\sqrt d$.

Let $W_0$ denote the matrix in the block before the $\zeta$ factors. At $t=0$ its columns are orthonormal. For $t\ne0$, the $z_x$ run once through the hyperplane $J=t^2 H$, since the map $v\mapsto v^2+v$ has image $H$. The annihilators under $\tau(az)$ are $H^\perp=\{0,1\}$, $J^\perp=\{0,t^{-2}\}$. Thus either

* $1\notin J$, in which case the rows are orthonormal, or
* $1\in J$, equivalently $t^{-2}\in H$, in which case the rows agree in pairs $z,z+1$ and the columns in pairs $a,a+t^{-2}$. All distinct rows are orthogonal by summation over $H$.

In the second case the change to normalized sums and differences on both sides gives $`W_0=\sqrt2\mathrm{diag}(V_0,0)`$ in those coordinates, for a unitary $V_0$ of order $k/2$. This follows also by retaining a single representative of each equal row and column and rescaling. It is exactly the zero block that the phase change must remove.

**Norm estimates.** Put $u=1/[8(d+1)]$, $\eta=2dB\arctan(1/L_0)$. Then $u/4\le\eta\le u/2\le1/80$, using $v/2\le\arctan v\le v$ on $[0,1]$. With diagonal matrices $X=\mathrm{diag}(R_x/B)$, $Y=\mathrm{diag}(A(a)/d)$, both contractions,

```math
W=\sum_{l\ge0}\frac{(i\eta)^l}{l!}X^l W_0 Y^l .
```

So $\|W\|\le e^\eta\|W_0\|$, $`\|W-W_0\|\le(e^\eta-1)\|W_0\|`$. Every block of $T$ has upper bound $2 e^{2\eta} I$, including $t=0$ since $1+e^{2\eta}\le2e^{2\eta}$. The zero-sum block has lower bound $I$. On the other blocks with unitary $W_0$ the smallest singular value of $W$ is at least $`2-e^\eta>1/2`$.

For the paired case, in sum and difference coordinates $X^l$ has diagonal blocks given by pair averages of the powers and off-diagonal blocks by half-differences. Let $D_X$ be the diagonal matrix of half-differences for $l=1$, and use $D_Y$ analogously. Their smallest singular values are at least $1/(2B),1/(2d)$ by distinctness. Dividing the half-differences for any $l\ge1$ by those for $l=1$ gives entries bounded by $l$, by the difference of powers formula.

Write the transformed matrix as $\widetilde W$ and define

```math
N=\mathrm{diag}(I,\sqrt\eta D_X)^{-1}
   (\widetilde W/\sqrt2)
   \mathrm{diag}(I,\sqrt\eta D_Y)^{-1}.
```

Its upper-left term at $l=0$ is $V_0$, and the lower-right term at $l=1$ is $iV_0$. The remaining upper-left, off-diagonal and lower-right errors have norms bounded respectively by

```math
\sum_{l\ge1}\eta^l,\qquad
 \sum_{l\ge1}l\eta^{l-1/2},\qquad
 \sum_{l\ge2}l^2\eta^{l-1}.
```

We dropped $1/l!$, and the norm of a matrix with only two off-diagonal blocks is the larger of their norms. The sum of the three bounds is

```math
\frac{\eta}{1-\eta}+\frac{\sqrt\eta}{(1-\eta)^2}
     +\frac{1+\eta}{(1-\eta)^3}-1 <\tfrac12
```

already using $\eta\le1/80$, $\sqrt\eta\le1/8$. Hence $N$ has smallest singular value at least $1/2$. Undoing the rescaling gives

```math
\sigma_{\min}(W)\ge \frac{\sqrt2\eta}{8Bd}\ge
                           \frac{\sqrt2 u}{32Bd}.
```

In particular, every nonzero block is invertible. Coincident rays from two slopes would have proportional tensors, hence proportional block columns in (7), as their projections to each block are nonzero scalar multiples of those columns. The flat rays also differ from the coordinate rays. The first moment is therefore exact and (2) applies.

Put $g=(u/(32Bd))^2$. The multiplier in (2) is $c=(d+1)/(d+2)$. The lower estimates imply $cT\succeq gI$, since $2c\ge1$. Also

```math
c\|T\|\le c\,2/(1-2u)\le c(2+1/(d+1))=2-1/(d+2)\le2-g .
```

Thus (6) works at $\epsilon=1-g$, giving the announced result by rank. The construction with **all** $a\in F$, $\zeta=1$, and the coordinate basis gives $T=2I$ directly by orthogonality of the rows over all slopes in each nonzero block and the square bijection at zero. These bases are disjoint, for example by the nondegenerate polar form of $`Q_a-Q_{a'}`$ when $a\ne a'$, precluding a constant times a linear character. This also constructs the complete MUB family used below, including for $d=2$.

## 5. Deleting bases and closing endpoints

Deleting one basis from a complete family leaves $T=2I-P_0$ with $P_0$ a rank- $`d`$ projection. For $m=d$, (2) gives errors $-(d-1)/(2d)$ and $1/d$. Thus the largest absolute error is $1/2$ for $d=2$, and $(d-1)/(2d)$ for $d\ge3$.

For completeness, any $d$ MUBs extend to a full family. This is the result reviewed in [Theorem 6.2 of McNulty and Weigert](https://arxiv.org/pdf/2410.23997#page=39). Here is a direct proof. In the real Hilbert space of Hermitian matrices take the orthogonal complement $W$ of the identity and the $d$ orthogonal traceless diagonal spaces. It has dimension $d-1$. For $Y\in W$ and any orthonormal Hermitian matrix basis $\{X_j\}$,

```math
\sum_j\|[X_j,Y]\|_{\rm HS}^2=2d\|Y\|_{\rm HS}^2 .
```

Indeed the sum is basis-independent and, after diagonalizing $Y$, equals $`\sum_{i,j}(y_i-y_j)^2`$ by using diagonal units and normalized symmetric and imaginary antisymmetric matrix units. For each of the $d$ diagonal spaces its contribution is $2\|Y\|_{\rm HS}^2$, by using diagonal units in that basis and noting that $Y$ has zero diagonal and the identity commutes. These exhaust the sum. Consequently elements of $W$ commute and are simultaneously diagonalizable. By dimension, $W$ is the whole traceless diagonal space of a new basis unbiased to each of the others.

For $d\ge4$, $`((d-1)/(2d))^2>L(d,d)`$ by (1), since $`(d-1)/2>s/(2\lfloor s/2\rfloor)`$. Equality in (1) at $m=d$ would force exactly the situation just excluded. This proves the small-error statement including its endpoint in all prime powers $d\ge4$.

For $d=5$, remove the two finite slopes 0 and 1. By §2 the deleted frame has nonzero eigenvalues $1\pm1/\sqrt5$ per block. The remaining normalized frame is $\tfrac34(2I-T_{\rm deleted})$. Its eigenvalues are $3/2$ and $\tfrac34(1\pm1/\sqrt5)$, giving error $(1+3/\sqrt5)/4$. This exceeds $\sqrt{3/14}$, and by [Brierley, Weigert and Bengtsson, §4, Eqs. (43)–(49)](https://arxiv.org/pdf/0907.4097#page=13) all four-MUB sets here are equivalent. So (1) cannot be attained for $(5,4)$. Section 7 excludes equality for $(4,3)$ and $(5,3)$. Together with monotonicity of (1) in the number of bases, these observations justify the remaining closed endpoints for dimensions four and five.

In dimension six the table uses only (1), rank, the self-contained extension proof above, and the certificates below. In particular, the seven-basis right endpoint $\sqrt{7/96}$ is closed unconditionally: equality at $m=d=6$ would force six MUBs by §1, extending by the proof above to seven MUBs whose one-basis deletion has error $5/12$, contradicting $`(5/12)^2 = 25/144 > 7/96`$.

**Optional stronger endpoints.** Applying [Cárdenes Wuttig and Tindall, Theorem 3](https://arxiv.org/pdf/2611.06917#page=6), which reports that no four MUBs exist in dimension six, excludes equality in (1) for $m=4,5,6$. This includes the right endpoints for the rows giving minima 5, 6 and 7. This implication uses that preprint's external computer-assisted result. Its interval computations were not repeated here.

## 6. Six finite constructions with rational certificates

The integer arrays in `WITNESSES` at the top of [verify_all.py](verify_all.py) are part of the construction. Each record is indexed by $(d,m)$ and contains the claimed tolerance, a positive integer $L$, and $m-1$ lists of $d^2$ integers. Start with the coordinate basis. For each list build a skew-Hermitian $K$ by taking the first $d$ numbers as its imaginary diagonal and the remaining pairs as real and imaginary parts of the strict upper triangle in lexicographic order. Use the columns of

```math
U=(LI-K)^{-1}(LI+K)
```

as the next basis. The eigenvalues of $K$ are imaginary, so the inverse exists and the ratios $(L+i t)/(L-i t)$ for real $t$ show that $U$ is unitary. The lists came from numerical search followed by rounding **the generators**. Their verification uses only integers, independently of the search.

Here is the exact certificate test, also specifying how to reproduce it without the supplied linear algebra code.

1. With $D_0=\det(LI-K)$, compute the Gaussian integer columns of $`D_0U=2L\mathrm{adj}(LI-K)-D_0 I`$. For the coordinate basis take $D_0=1$. Check every column norm squared $N=|D_0|^2$ and all within-basis orthogonalities. Check $`|v^*w|^2<N_v N_w`$ across bases on the integer columns. Also check $`\sum_v vv^*/N_v=m I`$.
2. Use the orthogonal basis of $V$ given by $`e_i\otimes e_i`$ and $`e_i\otimes e_j+e_j\otimes e_i`$ for $`i<j`$, ordered by $(i,j)$. Write $r_{ij}=1$ on equal indices and 2 otherwise, $R=\mathrm{diag}(r_{ij})$, and $`f(v)_{ij}=r_{ij}v_iv_j`$. Put $`C_0=\mathrm{lcm}_v N_v^2`$ and $`H=\sum_v (C_0/N_v^2)f(v)f(v)^*`$.
3. For $\epsilon=p/q$, the two Hermitian forms from (2), scaled by $2mq C_0$, have matrices

```math
(d+1)qH-2m C_0(q-p)R,\qquad
                2m C_0(q+p)R-(d+1)qH.
```

All leading principal minors of both matrices are positive for each of the six records. The counts in [verification_output.txt](verification_output.txt) give $s$ positive minors on each side. The verifier uses fraction-free elimination, updating each trailing entry by $`(a_{kk}a_{ij}-a_{ik}\overline{a_{jk}})/p_{\rm prev}`$, with initial divisor 1 and thereafter the previous pivot. The bordered-minor identity makes each pivot the corresponding leading principal determinant and each division exact. Positive definiteness follows by Sylvester's criterion.

The rank test already proves optimality for $(4,3),(5,3),(6,4)$. For $(6,5),(6,6),(6,7)$, substitute one fewer basis into (1). This yields the upper endpoints squared $21/64,7/40,7/96$, respectively. Feasibility of each fixed family persists as the tolerance increases. At $0.218$ the same seven-basis example has negative leading minors of orders 13 and 12, respectively. This control tests that family alone and gives no universal lower bound.

## 7. The exact costs of restricting to MUB triples

Two sets equivalent by a common unitary, simultaneous complex conjugation ([Brierley, Weigert and Bengtsson, Eq. (57)](https://arxiv.org/pdf/0907.4097#page=19)), column phases or permutations of rays and bases have the same error. We use the low-dimensional classification of [Brierley, Weigert and Bengtsson, §§3–4](https://arxiv.org/pdf/0907.4097#page=5).

**Dimension five.** The two classes have representatives $`I,F_5,D^jF_5`$ with $j=1,2$, $F_5$ the Fourier matrix and $D_{xx}=\exp(2\pi i x^2/5)$ diagonal, hence are triples from §2. In each block the deviation is a real symmetric three-by-three matrix with zero diagonal and off-diagonal signs divided by $\sqrt5$. After sign changes, the unscaled eigenvalues are $2,-1,-1$ or their negatives, according to the sign around the triangle. The error is $`2/\sqrt5>0.823`$.

**Dimension four.** We reduce all MUB triples to a four-by-four Hermitian matrix. By [Eqs. (12), (24)–(26) and the discussion following them](https://arxiv.org/pdf/0907.4097#page=9), after a common change of basis the three bases correspond to the three perfect matchings of four coordinates. On each edge $ij$ take the pair

```math
(e_i\pm z_{ij} e_j)/\sqrt2,\qquad |z_{ij}|=1 .
```

For clarity, apply a two-by-two normalized real Hadamard to each of the first and last pairs of rows of $`I,F_4(x),H_4(y,z)`$ in the cited formulas. This gives edges $12,34$ with phase 1, then $13,24$ with phases $1,ie^{ix}$, then $14,23$ with phases $-e^{iy},e^{iz}$. Conversely, any edge phases give a MUB triple, since edges of different matchings meet in one coordinate.

The two tensor squares on an edge contribute the orthogonal projection onto the mixed symmetric coordinate and the projection onto $(|ii\rangle+z_{ij}^2|jj\rangle)/\sqrt2$. Thus on the six mixed coordinates $E=-I/6$, and on the four diagonal coordinates

```math
E=I/4+(5/12)A ,
```

where $A$ is Hermitian with zero diagonal and arbitrary unimodular off-diagonals. Indeed each edge phase can be squared to give any desired unit complex number.

Conjugate by a diagonal unitary to make the three edges at one vertex positive. Write the directed phases around the opposite triangle as $a,b,c$ in radians, and put
$x=\cos((a+b)/2),\ y=\cos((b+c)/2),\ z=\cos((c+a)/2)$.
The characteristic polynomial is

```math
p_A(t)=t^4-6t^2-8xyz\,t+9-4(x^2+y^2+z^2).
```

Indeed the triangle sum is $\cos a+\cos b+\cos c+\cos(a+b+c)=4xyz$, and the constant term is $3-2(\cos(a+b)+\cos(b+c)+\cos(c+a))$.

Let $w$ be the real cube root of $xyz$. Replace all three angles by $\arccos w$. This keeps every coefficient except the constant, which can only increase by AM–GM. At either extreme root of the replacement polynomial, $p_A\le0$, so the original eigenvalue interval contains the replacement interval. It suffices to optimize these equal-angle triangles. For $w\ge0$, the replacement polynomial at $\sqrt3$ is nonpositive, giving error at least $1/4+5\sqrt3/12$.

For $w=-r$, $0\le r\le1$, the characteristic polynomial factors as

```math
(t^2+2rt-3)(t^2-2rt+4r^2-3).
```

The roots are $-r\pm\sqrt{3+r^2}, r\pm\sqrt{3-3r^2}$. The error is at least the larger of

```math
a(r)=\tfrac14+\tfrac5{12}(r+\sqrt{3-3r^2}),\qquad
 b(r)=-\tfrac14+\tfrac5{12}(r+\sqrt{3+r^2}).
```

The increasing difference $\sqrt{3+r^2}-\sqrt{3-3r^2}$ reaches $6/5$ exactly at $`r_*`$, where $`0.90<r_*<0.91`$ and squaring gives the polynomial in the results section. There $a=b$. On $`[0,r_*]`$, concavity gives $`a(r)\ge\min(a(0),a(r_*))=a(r_*)`$, since $`r_*+\sqrt{3-3r_*^2}<\sqrt3`$. For $`r\ge r_*`$, $`b(r)\ge b(r_*)`$. At $`r_*`$ the extreme roots are exactly the ones used in these bounds, since $`2r_*>6/5`$. They also dominate the mixed-coordinate error $1/6$. Equal angles $`\arccos(-r_*)`$ therefore attain the stated minimum, strictly greater than $0.707$.

This proves both counterexamples and rules out equality in (1) for the two triples used in §5.

## 8. Twice an odd prime power

Here is an application of the selection lemma in §3 to dimensions that are not prime powers. Let $q$ be an odd prime power, $d=2q$, $k=(q-1)/2$, and define

```math
\sigma=1/(q+1),\qquad L_1=128q(d+1),\qquad
 g=\sigma^4/(2048L_1^2).
```

We prove

```math
m(2q,\epsilon)=q+1\quad\text{for }1-g\le\epsilon<1.
```

The rank test gives the lower bound. The construction uses $q$ flat bases and the coordinate basis.

### Two Fourier restrictions from one partition

Put $F=\mathbb F_q$, $`R=\{2z^2:z\in F^*\}`$, $`N=F^*\setminus R`$. Let $U$ now denote the $q\times q$ unitary Fourier matrix with rows $u_r(a)=\psi(ra)/\sqrt q$ indexed by $r\in F$ and columns by $a\in F$. We need a set $S$ of $k$ columns for which **both** $U[R,S]$ and $U[N,S]$ have least singular value at least $\sigma$.

Take the half of the §3 partition containing infinity and remove infinity to obtain $S$. In the notation of §2 with $h=k+1$, both $P$ and $I-P$ compressed to $S\cup\{\infty\}$ are bounded below by

```math
\tfrac12(1-\sqrt{1-1/(h^2-h+1)})I\succeq (1/(4h^2))I=\sigma^2 I.
```

On the finite slopes the vectors whose Gram is $P$ have rows $u_0/\sqrt2$ and $u_r$ for $r\in R$, by merging $z,-z$ in §2. The infinity column is $1/\sqrt2$ in row zero only. For $I-P$ use the rows indexed by $N$ in place of $R$ and negate the infinity column. This follows from orthogonality of the full Fourier matrix. Given any input on $S$, choose its extra infinity component to cancel the output in row zero. The full input has at least the original norm. The two claimed singular-value estimates follow.

### Construction and bounds

Choose a bijection $A:F\to\{1,\ldots,q\}$, for instance the polynomial-basis order starting at 1. Write $`\zeta=(L_1+i\sqrt3)/(L_1-i\sqrt3)`$. For $a\in F$, define the basis with rows $(x,i)\in F\times\{0,1\}$, columns $(b,c)\in F\times\{0,1\}$, by

```math
B_a((x,i),(b,c))=d^{-1/2}\psi(ax^2+bx)(-1)^{ci}
             \zeta^{\mathbf 1_S(a)\,iA(x)}.                  \tag{8}
```

Here the index $i$ in (8) is a bit. Unitarity follows from character orthogonality. Already the rows with bit zero distinguish slopes up to ray equivalence by the odd-field Gauss sum. All columns are flat, so no collisions with coordinate rays occur.

Use the same Fourier combination of tensor squares, now on $F\times\mathbb F_2$. Group unordered tensor pairs $\{(x,i),(y,l)\}$ by $(s,j)=(x+y,i+l\bmod 2)$. In each block $x=s/2+z, y=s/2-z$. After dropping a common unit phase per slope, each row of the flat synthesis matrix $W$ is

```math
\rho\big(u_r+(\zeta^b-1)u_r P_S\big),\quad
  r=2z^2,\quad b=i A(x)+l A(y),
```

where $P_S$ is coordinate projection on slope indices and $\rho=1$ except on diagonal tensor pairs, where it is $1/\sqrt2$. This is because an off-diagonal symmetric coordinate combines two ordered entries. For each $r\in R$ there are two rows. At $j=0$ their exponents are $0,A(x)+A(y)$. At $j=1$ they are $A(x),A(y)$. In either case the exponents are distinct in $[0,2q]$. At $r=0$ there are two diagonal rows if $j=0$ and one ordinary row if $j=1$. The coordinate basis supplies a unit column on each diagonal row.

Set $\delta=8q/L_1$. The angle of $\zeta$ lies between $1/L_1$ and $4/L_1$, by the elementary arctangent bounds in §4. Thus $|\zeta^b-1|\le\delta$, and for distinct exponents above, $|\zeta^b-\zeta^{b'}|\ge1/(2L_1)$ by the chord bound for angles at most 1. With phases removed, $W_0$ consists of repeated orthogonal Fourier rows with the indicated scalings. It has norm at most $\sqrt2$, and adding the coordinate projections to $`W_0W_0^*`$ gives norm at most 2 (on the two diagonal rows it gives $`I+\tfrac12\mathbf 1\mathbf 1^*`$). Since $W-W_0$ equals a diagonal matrix of norm at most $\delta$ times $`W_0 P_S`$, each frame block has upper bound

```math
2+2(2\delta+\delta^2)\le 2+1/(d+1).
```

For the lower bound keep the $q$ rows consisting of both copies of $R$ and one zero-frequency row. Call this square matrix $W'$, and write $y'=W'v$. Subtract the two outputs in each repeated frequency. The chord bound and the first Fourier restriction give

```math
\|P_S v\|\le \sigma^{-1}\|U[R,:]P_Sv\|
              \le 2\sqrt2 L_1\sigma^{-1}\|y'\|\le 3L_1\sigma^{-1}\|y'\|.
```

Write $`v=v_0+v_1`$ in the orthogonal spans of the adjoint rows from $R\cup\{0\}$ and $N$, respectively. Using just one output per frequency and undoing the possible factor $1/\sqrt2$ gives

```math
\|v_0\|\le \sqrt2\|y'\|+\delta\|P_Sv\|
              \le 5 L_1\sigma^{-1}\|y'\|.
```

By the second Fourier restriction applied to its adjoint,
$`\sigma\|v_1\|\le\|P_S v_1\|\le\|P_Sv\|+\|v_0\|`$.
Consequently $\|v\|\le13 L_1\sigma^{-2}\|y'\|$.

For $j=1$ this controls the entire synthesis matrix. For $j=0$, include the remaining row and just the coordinate column on it. The square submatrix acts as $(v,c)\mapsto (W'v,wv+c)$ with $\|w\|\le1$. The inverse norm is at most $`1+26L_1\sigma^{-2}\le32 L_1\sigma^{-2}`$. Restoring any omitted coordinate column adds a positive term to the frame operator. Multiplication by $(d+1)/(d+2)$ in (2) now gives a lower bound $gI$ and an upper bound $(2-1/(d+2))I\preceq(2-g)I$, as required.

## Verification scope and remaining gap

Run from this directory with Python 3.10 or later.

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1 python3 verify_all.py > verification_output.txt
```

The standalone verifier uses no third-party packages. It checks the six full rational certificates, constructs the dimension-seven Gram matrix directly by arithmetic at seventh roots of unity, checks the MUB characteristic polynomials, and tests the two failing controls. It independently sums the ordered tensor entries before and after deleting the coordinate basis for dimensions 2, 3, 4, 5, 7, 8 and 9. It checks the lexicographic selection rule and verifies the projection-cofactor identities by enumerating half-sets at $q=3,5,7,9,11,13$ and the binary field identities at $d=4,8,16,32$, including a direct exact check of the perturbed dimension-four moment. It checks both Fourier restrictions for each odd field tested and the full dimension-six moment of (8) over $\mathbb Q(\sqrt{-3})$. The general proofs establish the theorems beyond those finite tests. The cited classification and stability theorems are external inputs. See [sources.md](sources.md) for source notes and the distinction between relative operator error and frame-potential excess.

Outside the certified intervals, (1) can leave room for configurations with unequal eigenvalue deviations. In particular, attempts with five and six bases in dimension seven did not yield certified intervals between the two proved regimes. Additional bases change the normalization in (2), so failure for a particular basis count cannot on its own exclude fewer bases. Even restricting to MUBs would not close this gap, as §7 demonstrates. The rational witnesses give attainable tolerances, without establishing the smallest tolerance at their individual basis counts.
