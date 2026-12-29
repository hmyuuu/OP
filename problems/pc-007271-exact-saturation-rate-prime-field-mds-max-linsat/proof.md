# A finite list-size bound for arbitrary prime-field MDS codes

**PC-7271 · Partial Result**

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## 1. Result

Write $R=n/m=2\mu$. Using an infimum if necessary for the saturation question in [PC-7271](https://openrsi.foundation/openrsi-physics/commons/p/PC-007271/), the bound proved here is

$$
\boxed{2\mu_1(\rho)\le 1-\rho,\qquad \mu_1(1/2)\le 1/4.}
$$

In precise sequence terms, if $m,n\to\infty$ and $n/m\to R\ge 1-\rho$, every instance with nonempty lists admits satisfaction of $1-o(1)$ of the rows. For $1-\rho<R<1$ all rows can eventually be satisfied. The proof includes arbitrary MDS matrices and either direction of rounding. There is no upper growth restriction on the prime.

**Theorem 1 (finite form).** Let $p$ be prime, $1\le n\le m$, and let every $n$ rows of $B\in\mathbb F_p^{m\times n}$ be independent. For nonempty $S_i\subseteq\mathbb F_p$ put $s_i=|S_i|$. A sufficient condition for some $x\in\mathbb F_p^n$ to satisfy $(Bx)_i\in S_i$ for every $i$ is

$$
\boxed{\displaystyle \sum_{i=1}^m(s_i-1)\ \ge\ (m-n)p-1.} \tag{1}
$$

In fact, with $d_i=p-s_i$, $D=\sum_i d_i$ and $t=|\{i:d_i>0\}|$, the weaker hypothesis $D+t\le np+1$ suffices. Condition (1) is equivalent to $D+m\le np+1$.

The key is to study a *minimal* vanishing product of homogeneous linear forms. Differentiation gives relations among products with one factor deleted. Independence of the rows makes many products annihilate each of these deletions. A degree count then places the first possible vanishing beyond the range needed for (1).

## 2. Nonvanishing in a truncated polynomial ring

Let $L_i(X)=\sum_{j=1}^n B_{ij}X_j$. Every set of at most $n$ of these forms is independent, by extending its index set to size $n$.

**Lemma 2 (products of distinct forms).** Suppose $n+k-1$ linear forms in $n$ variables are given, every subset of at most $n$ independent. For $k\ge 0$, the products indexed by the $k$-element subsets form a basis of the homogeneous polynomials of degree $k$.

*Proof.* The case $k=0$ uses the empty product. For $k>0$ fix a $k$-element subset $J$. The $n-1$ forms outside $J$ have a common kernel of dimension one. Choose a nonzero vector in this kernel. Every form in $J$ is nonzero on it, by independence. Evaluation there singles out precisely the product for $J$. Thus the products are independent, and their number $\binom{n+k-1}{k}$ equals the number of monomials of degree $k$. This works over the given field, including when $k\ge p$. $\square$

Set

$$
A=\mathbb F_p[X_1,\ldots,X_n]/(X_1^p,\ldots,X_n^p),\qquad N=n(p-1).
$$

The monomials with all exponents below $p$ form a basis. An elementary property of this grading is that a nonzero homogeneous $G\in A$ of degree $b$ cannot be annihilated by every form of degree $k$ if $b+k\le N$. Indeed take a monomial $X^\alpha$ with nonzero coefficient in $G$. Multiplying by $X^{(p-1)\mathbf 1-\alpha}$ gives a nonzero multiple of $X^{(p-1)\mathbf 1}$, since every other surviving monomial of $G$ has larger exponent in at least one position and is killed. The multiplier has a degree-$k$ monomial divisor whenever $k\le N-b$, proving the assertion.

**Lemma 3 (degree of a minimal zero).** For integers $0\le e_i\le p-1$, suppose $\prod_i L_i^{e_i}=0$ in $A$, and the product becomes nonzero upon deleting any one factor. Put $I=\{i:e_i>0\}$, $u=|I|$ and $d=\sum_i e_i$. Then

$$
u>n,\qquad d+u\ge np+2. \tag{2}
$$

*Proof.* For $u\le n$ the active forms can be completed to a basis of linear forms. Invertible linear changes preserve the ideal of $p$-th powers of the variables, since a $p$-th power of a sum is the sum of the $p$-th powers and the inverse change has the same property. In these coordinates the product is a nonzero basis monomial. Thus $k=u-n\ge1$.

Write $G_i$ for the product with one copy of $L_i$ removed, for $i\in I$. This defines $G_i$ by its factors without any division in $A$. By hypothesis $G_i\ne0$ and $L_iG_i=0$. Each ordinary partial derivative descends to $A$, since every $X_j^p$ has derivative zero in characteristic $p$. Differentiating the vanishing product gives the vector relation in $A^n$

$$
\sum_{i\in I} e_i B_{i,*}^{\mathsf T}G_i=0. \tag{3}
$$

For any $J\subset I$ of size $k$, multiply (3) by $P_J=\prod_{j\in J}L_j$. All terms indexed by $J$ vanish. The remaining $n$ columns $B_{i,*}^{\mathsf T}$ form an invertible matrix over the base field, hence also over $A$. Every $e_i$ for $i\in I$ is a unit. Consequently

$$
P_JG_i=0\qquad (i\in I\setminus J).
$$

Fix $i$. All $k$-fold products of distinct forms among the $u-1=n+k-1$ others annihilate $G_i$. By Lemma 2 they span degree $k$ before passage to the quotient, so their images span $A_k$. The grading property with $b=d-1$ now forces

$$
d-1+k>N=n(p-1).
$$

Substituting $k=u-n$ and using integrality gives (2). $\square$

**Consequence.** If $D+t\le np+1$ then $\prod_i L_i^{d_i}\ne0$ in $A$. Otherwise choose a vanishing subproduct of least total degree. Its exponents are at most $d_i\le p-1$ by nonemptiness, and its degree plus support size is at most $D+t$, contradicting (2).

## 3. From a surviving monomial to a solution

*Proof of Theorem 1.* Consider the polynomial in the ordinary polynomial ring

$$
F(X)=\prod_{i=1}^m\ \prod_{a\in\mathbb F_p\setminus S_i}(L_i(X)-a).
$$

Its degree-$D$ homogeneous part is $\prod_i L_i^{d_i}$. By the consequence of Lemma 3 it has a monomial of degree $D$ with all exponents below $p$ and nonzero coefficient. Now reduce $F$ as a function on $\mathbb F_p^n$, replacing each $X_j^p$ by $X_j$ repeatedly. These replacements preserve values and strictly decrease total degree in each affected monomial. The selected degree-$D$ coefficient therefore survives. The resulting polynomial has degree at most $p-1$ in each variable and is nonzero.

Such a polynomial cannot vanish on the entire grid. For one variable this is the root bound. Inductively, if it vanished everywhere, fixing the first $n-1$ variables would give a univariate polynomial vanishing at all $p$ points, so all its coefficients would vanish on the smaller grid. Induction would make every coefficient polynomial zero. Thus some $x$ has $F(x)\ne0$, which is exactly the desired simultaneous membership. $\square$

The two reductions play different roles. The homogeneous quotient discards monomials divisible by some $X_j^p$. The functional reduction preserves the grid values. Only the surviving top-degree coefficient is transferred between them.

**Prescribing values.** If (1) holds with surplus $E=\sum_i(s_i-1)-(m-n)p+1$, choose any index set $T$ with $\sum_{i\in T}(s_i-1)\le E$. Every choice of allowed values on $T$ extends to a full solution, by replacing the corresponding lists by singletons in (1). There are at least $\prod_{i\in T}s_i$ solutions.

## 4. Rates and rounding

If $s_i\ge s\ge1$, put

$$
r=\min\left\{m,\left\lfloor\frac{np+1}{p-s+1}\right\rfloor\right\}. \tag{4}
$$

Then $r\ge n$ and **any prescribed $r$ rows** can be simultaneously satisfied. Indeed, the restriction to those rows remains MDS and has $D+r\le r(p-s+1)\le np+1$.

For $n\ge2$ we have $p\ge m-n+1$. To see this, impose zero on $n-2$ independent rows, leaving a two-dimensional subspace. The other $m-n+2$ forms restrict there to pairwise independent forms by the MDS condition. There are only $(p^2-1)/(p-1)=p+1$ directions of nonzero forms on a two-dimensional space.

Let $m,n\to\infty$ with $n/m\to R<1$. Thus $p\to\infty$, and for fixed $\rho\in(0,1)$ we may take $s=\lfloor\rho p\rfloor\ge1$ eventually under either rounding. Dividing (4) by $m$ gives

$$
\liminf\ \max_x \frac{|\{i:(Bx)_i\in S_i\}|}{m}
\ \ge\ \min\{1,R/(1-\rho)\}. \tag{5}
$$

In fact the ratio before flooring and capping, divided by $m$, is $(n/m+1/(mp))/(1-s/p+1/p)$. It tends to $R/(1-\rho)$. At equality $R=1-\rho$, (5) gives the full $1-o(1)$ conclusion even along sequences approaching from below. For $1-\rho<R<1$, the ratio is eventually greater than one, giving exact satisfaction.

For $R=1$ with nonempty lists one may prescribe any $n$ rows directly. If the problem is read as allowing bounded $p$ and rounding a positive density down to an empty list, this endpoint requires care. For instance, $B$ could be the identity over $\mathbb F_2$ at $\rho<1/2$. With empty lists allowed this convention can invalidate saturation at $R=1$. The bound at $R=1-\rho<1$ is unaffected under either convention. At $\rho=1/2$ even downward rounding always gives nonempty lists.

**A constant error bound at exact half rate.** For $m=2n$, $n\ge2$, we have $p\ge n+1$, hence $p$ is odd. Formula (4) gives the following upper bounds on the number missed.

| Minimum list size | Upper bound from (4) | Uniform cap |
|---|---|---|
| $(p+1)/2$ | $\lceil(m-2)/(p+1)\rceil$ | $2$ |
| $(p-1)/2$ | $\lceil(3m-2)/(p+3)\rceil$ | $6$ |

The constant caps use $m\le2(p-1)$. For sequences tending to half rate with $m-2n$ unbounded, (5) gives the required asymptotic conclusion.

## 5. Sharpness of the finite inequality

### 5.1 Balanced lists for unbounded primes

Let $p=4a+3$ be prime with $a\ge0$. Take the four forms $x,y,x+y,x+2y$ on $\mathbb F_p^2$. Every pair is independent. Use the following integer intervals as sets of residues, endpoints included.

$$
S_1=S_2=[0,2a+1],\qquad S_3=[0,a]\cup[3a+2,4a+2],\qquad
S_4=[2a+1,4a+2].
$$

Each size is $2a+2=(p+1)/2$. If the first three constraints hold, $x+y$ as an integer is at most $4a+2$ and lies in one of the two indicated intervals. In the low interval, $0\le x+2y\le2a$. In the high interval let $x'=2a+1-x$ and $y'=2a+1-y$. Then $x'+y'\le a$ and

$$
x+2y=6a+3-(x'+2y')\equiv 2a-(x'+2y')\pmod p,
$$

again in $[0,2a]$. This rules out the fourth constraint. The left side of (1) is $2p-2$, exactly one below the required $2p-1$. Thus decreasing the right side by one fails even with balanced lists. There are arbitrarily large such primes, since $4$ times the product of any finite collection of primes congruent to $3$ modulo $4$, minus one, has a new prime divisor congruent to $3$ modulo $4$.

### 5.2 Growing dimension and codimension, with unequal lists

There are also examples with $m=2n\to\infty$, outside the generalized Reed–Solomon class, that fail (1) by just one and have no perfect solution.

For a linear code $C$ define $C^{*2}$ as the span of all componentwise products of two codewords. For a generator in our convention it is spanned by the pairwise products of its columns, by bilinearity. For a generalized Reed–Solomon code of dimension $n$, the codewords are evaluations of polynomials of degree at most $n-1$ with fixed nonzero coordinate multipliers. Products evaluate polynomials of degree at most $2n-2$ with squared multipliers, so $\dim C^{*2}\le2n-1$. This bound is unchanged by coordinate permutations and nonzero coordinate scalings, and remains true with an evaluation at infinity using the coefficient of degree $2n-2$ for the product.

Take $n=2^r\ge4$ and a prime $p>n\binom{2n}{n}+2n$ with a multiplicative subgroup $H$ of order $n$. Such primes exist without a prime-distribution assumption. For arbitrarily large $j\ge r$, take a prime divisor $p$ of $2^{2^j}+1$. The order of $2$ modulo $p$ divides $2^{j+1}$ and does not divide $2^j$, hence equals $2^{j+1}$. Its distinct powers give $p-1\ge2^{j+1}$ and a power of $2$ of order $n$.

Use the $n$ identity rows and $n$ more rows

$$
b_a=(-a,1,z_{a3},\ldots,z_{an})\qquad(a\in H).
$$

We show some choice of the $z$ gives MDS and square dimension $2n$. Every $n$-row determinant reduces, up to sign, to a square minor of the extra rows on the columns left by the selected identity rows. Its determinant is a nonzero polynomial. Indeed, the selected fixed columns have full possible column rank on those rows, since $a$ is nonzero and the $a$'s are distinct. The free columns can complete them to a basis. This proves nonvanishing as a polynomial separately for every minor.

Let $c_i$ be the columns of $B$ and write their componentwise products by juxtaposition. Consider also the $2n$ columns

$$
c_i^2\ (1\le i\le n),\qquad c_1c_2,\qquad
c_2c_j\ (3\le j\le n),\qquad c_1c_3.
$$

Their determinant is a nonzero polynomial. The top block is $[I_n\ \ 0]$. On the bottom rows, the last $n$ columns are $-a$, the free columns $z_3,\ldots,z_n$, and $-a z_3$, using vector notation. Order these rows arbitrarily. Specialize $z_3$ to be one on rows 1 and 2 and zero elsewhere. Then $z_3$ and $-a z_3$ span the first two coordinate directions. Use the remaining $n-3$ free columns for the unit vectors on rows $3,\ldots,n-1$. The vector $-a$ is nonzero on the last row, proving the claim.

The product of this determinant and all $n$-row determinants is a nonzero polynomial of total degree at most $2n+n\binom{2n}{n}<p$. The grid argument of Section 3 gives a simultaneous nonzero specialization. Thus $B$ is MDS and $\dim C^{*2}=2n$.

Give the first two identity rows the list $H$, the other identity rows the singleton $\{0\}$, and all extra rows the list $\mathbb F_p\setminus\{0\}$. Any vector satisfying the identity rows has $x_2/x_1\in H$ and therefore fails precisely the extra row indexed by this ratio. Its optimal miss count is one. We have

$$
\sum_i(s_i-1)=2(n-1)+n(p-2)=np-2=(m-n)p-2.
$$

The average list density tends to $1/2$, but the individual densities vary. Section 5.1 has bounded length, and Section 5.2 allows unequal sizes and misses only one row. Neither gives a lower bound at a fixed positive rate for the card's near-perfect criterion.

## 6. What remains open

The zero-rate endpoint deserves a distinction between a minimum and an infimum. At limiting rate zero, universal near-perfect satisfaction fails even among non-GRS matrices. Here is a direct construction.

Take growing primes $p$, $m=\lfloor p^{1/2}\rfloor$, $n=\lfloor p^{1/4}\rfloor$ and evaluation rows

$$
(1,t,\ldots,t^{n-2},t^n),\qquad t=1,\ldots,m.
$$

Eventually $nm<p$. A nonzero polynomial from these columns vanishing at $n$ chosen points would have to be a constant multiple of the product of their linear factors. Its coefficient of degree $n-1$ would be nonzero since the sum of the points lies strictly between $0$ and $p$, a contradiction. For $n\ge3$, the set of sums of two column exponents is $\{0,\ldots,2n-2\}\cup\{2n\}$. Since $m>2n$ eventually, the root bound gives square dimension $2n$.

Independently choose each list uniformly among subsets of size $s=\lceil\rho p\rceil$. For fixed $x$ and any fixed $b$ with $\rho<b<1$, the probability that at least $bm$ rows are met is at most

$$
\big[e^{-\lambda b}(1-s/p+(s/p)e^\lambda)\big]^m,\qquad \lambda>0,
$$

by taking the expectation of the exponential of the number met and dividing by $e^{\lambda bm}$. The limiting bracket equals one at $\lambda=0$ and has derivative $\rho-b<0$ there. A fixed small positive $\lambda$ therefore bounds the bracket by a constant below one for all large $p$. A union bound over $p^n=\exp(o(m))$ choices of $x$ proves there are lists with optimum fraction below $b$. Rounding down can only make the same instance harder after shrinking lists.

This obstruction does not exclude an infimum of zero. For clarity, under the nonempty-list convention let $\mathcal R$ be the set of limiting rates admitting universal near-perfect satisfaction. A positive infimum $r_*$ would itself belong to $\mathcal R$. Indeed this is automatic if already attained. Otherwise choose admissible $r'>r_*$ arbitrarily close to $r_*$. On a sequence of rate tending to $r_*$, restrict to $\lfloor n/r'\rfloor$ rows, eventually between $n$ and $m$. The resulting rate tends to $r'$, so the original liminf of the optimum fraction is at least $r_*/r'$. Let $r'\downarrow r_*$. Admissibility also propagates upward from any positive admissible rate $r$ by prescribing values on rows.

For $r<R<1$, prescribe arbitrary allowed values on $\lfloor(n-rm)/(1-r)\rfloor$ rows, a number eventually in $[0,n)$. The solution space for those values is an affine translate of their common kernel. The remaining rows restricted to that kernel are MDS by independence, and translating their lists absorbs the affine shift. The residual length grows linearly and the residual rate tends to $r$. This proves upward propagation. Rate one with nonempty lists was treated in Section 4.

Thus (5) supplies an upper bound under either the infimum convention or the card's minimum convention when a minimum exists. No matching positive-rate obstruction is established. The exact threshold, including the balanced value, remains open.

## 7. Comparison with the public record

All algebra and estimates used above were proved here. The following primary sources locate the comparison results.

- [On Worst-Case Optimal Polynomial Intersection, arXiv:2604.09533v2](https://arxiv.org/pdf/2604.09533v2), Section 1 and Corollary 1.6, defines the saturation normalization and gives asymptotically perfect satisfaction at balanced rate at least $0.7496$.
- [Worst-Case Quantum Algorithm for Optimal Polynomial Intersection Beyond Decoded Quantum Interferometry, arXiv:2607.14650v2](https://arxiv.org/pdf/2607.14650v2), introduction and Section 7, Theorem 7.1 with equation (37) at $\tau=1$, reports a sufficient balanced rate of $0.7158$ for general MDS under its parameter hypotheses.
- [Physics Commons issue 7561 for PC-7272](https://github.com/OpenRSI-Foundation/physics-commons/issues/7561) and its [fixed revision, Section 6, certified rate table](https://github.com/Schuture/physics-commons-solutions/blob/6a4de481efe0683fb0b9e8c7b8b339dcc3d05443/swarm/PC-007272/solution.md) report $0.661$ for exact balanced satisfaction in growing characteristic. This comparison uses the reported certificate value. Theorem 1 is independent of its computation and is restricted here to prime fields.
- [Improved Local Leakage Resilience of Shamir Secret Sharing and Worst-Case Optimal Polynomial Intersection, arXiv:2610.12357v2](https://arxiv.org/pdf/2610.12357v2), Theorem 1.11, includes the regime $R+\rho>1$ and additional regimes for Reed–Solomon codes. That theorem has a different code class. No special evaluation structure is assumed in Theorem 1.

For prime fields the interval $1/2<R<0.661$ at density $1/2$ is therefore covered by the exact conclusion here, with near-perfect satisfaction also at the limiting rate $1/2$. There is no claim of an efficient search algorithm or of an analogous extension-field bound.
