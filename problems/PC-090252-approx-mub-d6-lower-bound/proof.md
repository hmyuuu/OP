# A larger certified gap above the Welch floor in dimension six

**PC-90252 · Lower-bound alternative · Exact orthonormal bases**

Huai-Ming Yu · Independent researcher · [hmyuuu](https://github.com/hmyuuu)

For four orthonormal bases in $\mathbb C^6$, let $\mu$ denote the largest absolute inner product between vectors from different bases. We obtain

$$
 \boxed{\displaystyle \mu(6,4)>\frac1{\sqrt6}+2^{-8\cdot10^{47}}.}
 \tag{1}
$$

In fact (1) holds for **three orthonormal bases and one additional unit vector**, counting that vector's overlaps with all three bases. This uses strong unextendibility. If we use only the impossibility of four exact mutually unbiased bases (MUBs), the four-basis bound is

$$
 \boxed{\displaystyle \mu(6,4)>\frac1{\sqrt6}+2^{-8\cdot10^{69}}.}
 \tag{2}
$$

These estimates improve the corresponding exponents $10^{67}$ and $10^{92}$ of [Zhang and Cui, #2719](https://github.com/OpenRSI-Foundation/physics-commons/issues/2719) by factors of $1.25\cdot10^{19}$ and $1.25\cdot10^{22}$. Both gaps remain extremely small. The exact optimum and the upper-bound record are outside the claims here. The estimates concern $U(6)^4$. The $10^{-12}$ tolerance in the numerical checker cannot substitute for exact unitarity in this argument.

**What changes.** We retain the flattening and completion ideas from the [pinned #2719 proof, §2](https://github.com/DelicateNorman/pc-90252/blob/b5e0893d8bcbcb653b3d97e2f8501041a95cf4bf/submission/proof.md). Reconstructing one entry per nonreference column reduces 50 phases to 42, or 70 to 58. We control a sparse resultant by the volume of the convex hull of its exponents. An auxiliary nonnegative polynomial then separates many permuted minimizers, even if the original minimum lies in a continuous family. For a shorter proof of a gap $2^{-10^{52}}$, use the one-root argument in §3 and the coarse estimate in §6. That route already improves the first bound of #2719.

## 1. Qualitative inputs and a polynomial on fewer phases

The [proposal #2439](https://github.com/OpenRSI-Foundation/physics-commons/issues/2439) and its [pinned specification](https://github.com/radiatus-generis/approx-mub-coherence/blob/7890cdfa42bc554f8d438a0cc832273fa0311e89/SPEC.md) define the optimization. We use two results from Cárdenes Wuttig and Tindall, *Using topology to reveal all mutually unbiased bases in dimension six*, v1.

* For (1), [§IV A and Supplement 5, p. 34](https://arxiv.org/pdf/2611.06917v1#page=34) exclude a unit vector unbiased to every basis of a mutually unbiased triple in dimension six.
* For (2), [Theorem 3 and §III B, p. 6](https://arxiv.org/pdf/2611.06917v1#page=6) exclude a quartet. This case uses no classification of possible extra vectors.

We take these computer-assisted results as literature inputs. The local arithmetic checks do not replay their certificates. See also [the source notes](primary_sources.md).

Set one full basis to the coordinate basis by a common unitary. Use $g=2$ for (1) and $g=3$ for (2). From each remaining full basis retain five columns. Include the extra vector as a singleton when $g=2$. Thus the three retained groups have sizes $(5,5,1)$ or $(5,5,5)$. For a four-basis sample we may take any one column of the fourth basis in the first case.

Index rows by $0,\ldots,5$. Work with columns at scale $\sqrt6$. The reference columns of the three groups are
$$
 {\bf 1},\qquad w=(1,w_1,\ldots,w_5),\qquad u=(1,u_1,\ldots,u_5).
$$
All free coordinates are unit phases. Each five-column group with reference $b$ has four further columns of the form
$$
 a=b\odot L(t),\qquad t=(1,t_1,t_2,t_3,t_4),\qquad
 L(t)=(t_0,t_1,t_2,t_3,t_4,-\textstyle\sum_{r=0}^4t_r),
 \tag{3}
$$
where $\odot$ denotes coordinatewise multiplication. This enforces $b^*a=0$ identically. The last entry may have modulus different from one. Each $t$ has its own four variables. The total is $n=16g+10$.

For a pair $a,c$ write $h_r=\overline{a_r}c_r$ and $F(a,c)=\sum_{r\ne s}h_r\overline{h_s}$. Define
$$
 P=\sum_a (|a_5|^2-1)^2
    +\sum_{\rm within}|a^*c|^2
    +\sum_{\rm across} F(a,c)^2. \tag{4}
$$
The first sum runs over reconstructed columns, the second over unordered pairs of those columns in the same group, the third over all unordered pairs in different groups. The counts are $4g,6g,B$ with $B=35,75$ respectively. The off-diagonal sum $F$ is real. It equals $|a^*c|^2-6$ when both columns have unit entry moduli. Conjugation in (4) inverts the independent phases, including inside the sum in (3). Thus $P$ is a nonnegative integer Laurent polynomial on the torus.

Write $m=\min P$. At a zero all columns have unit entry moduli. After rescaling, each five is orthonormal and all cross pairs are unbiased, including those with the coordinate basis. Complete each five by the orthogonal ray in turn. For any unit vector unbiased to its five members the remaining squared overlap is $1-5/6=1/6$ by Parseval. All required equalities persist. This contradicts the corresponding qualitative input. Compactness now gives $m>0$.

## 2. Quantitative transfer from an arbitrary exact sample

Put $\delta=\mu^2-1/6$. Every comparison across groups has at least one side from a full basis before truncation. Parseval gives $\delta\ge0$ and every squared cross overlap lies in $[1/6-5\delta,1/6+\delta]$, including the coordinate comparisons.

Replace every retained entry by one of modulus $1/\sqrt6$ with the same phase, choosing arbitrarily at zero. The change in each modulus is at most $5\sqrt6\,\delta$ by factoring a difference of squares. The vector changes by at most $30\delta$, hence inner products by at most $60\delta$ and their squared moduli by at most $120\delta$. Scale the flattened vectors by $\sqrt6$. Within-group inner products now have modulus at most $360\delta$. Across groups $|F|\le 36(120+5)\delta=4500\delta$.

Use common row phases to make the first reference all ones and column phases to make row zero all ones. Divide the entries of each nonreference column by those of its own reference to read off $t$. Replacing the last entry by (3) changes it by the absolute value of the flattened inner product with the reference, at most $360\delta$. Its new modulus is at most five. Consequently

* the modulus-squared error is at most $(5+1)360\delta=2160\delta$,
* a last-row product $\overline{a_5}c_5$ changes by at most $2160\delta$ by replacing the factors successively, so within-group inner products are bounded by $2520\delta$,
* only ten ordered summands in $F$ involve row five. The other factor in each has modulus one, giving $|F|\le(4500+10\cdot2160)\delta=26100\delta$.

Evaluating (4) at this sample gives
$$
 m\le C_g\delta^2,\qquad
 C_g=4g\cdot2160^2+6g\cdot2520^2+B\cdot26100^2.
 \tag{5}
$$
We have $C_2=23955879600$ and $C_3=51261044400$, both below $2^{36}$. Since $\mu\le1$,
$$
 \mu-1/\sqrt6=\delta/(\mu+1/\sqrt6)>2^{-19}\sqrt m. \tag{6}
$$
Henceforth assume $m<1$, since otherwise the conclusions follow at once.

## 3. A sparse critical-value bound with multiplicities

We state the elimination step explicitly to handle both degenerate critical sets and unwanted roots at the boundary of an algebraic torus.

Let $A=-A\subset\mathbb Z^n$ be a finite support containing $\operatorname{supp}P$, $0$ and $\pm e_i$ for every coordinate. Let $V$ bound $n!\operatorname{vol}(\operatorname{conv} A)$ from above. Write $p_a=[z^a]P$, and put
$$
 R_0=1+\sum_{a\in A}(|p_a|+1),\qquad
 R_i=\sum_{a\in A}|a_i|(|p_a|+1),\qquad
 \prod_{i=0}^n R_i\le 2^b. \tag{7}
$$

**Lemma.** Suppose $K$ distinct global minimizers of $P$ are isolated zeros of a single nonnegative trigonometric polynomial $Q$ supported in $A$. They need not be isolated minimizers of $P$. Then
$$
 m\ge 2^{-bV/K}. \tag{8}
$$
The case $K=1$ always applies. For a minimizer $p$ use $Q(z)=\sum_i|z_i-p_i|^2$.

**Resultant and height.** Introduce independent indeterminates $c_a$ and put
$$
 f=P+\sum_{a\in A}c_a z^a-y,\qquad D_i=z_i\partial_{z_i},\qquad
 E(c,y)=\operatorname{Res}_{A,\ldots,A}(f,D_1f,\ldots,D_nf).
$$
We use the primitive integer sparse resultant, with $n+1$ copies of $A$, allowing zero coefficients. The family is essential and has lattice index one because $0,e_1,\ldots,e_n\in A$. Its degree in each block is the normalized volume (by `d_A = 1` in [D’Andrea and Sombra, Proposition 3.13 and §5](https://arxiv.org/pdf/1310.6617#page=21)). More precisely, we use the irreducible equation for the closure of the common-root incidence image, called the sparse eliminant in [D’Andrea and Sombra, Definition 3.1](https://arxiv.org/pdf/1310.6617#page=18). Their [Proposition 3.8 and (3.12)](https://arxiv.org/pdf/1310.6617#page=21) apply because every nonempty subfamily has lattice rank $n$. The [evaluation inequality of Sombra, Lemma 1.3](https://arxiv.org/pdf/math/0211449#page=2) bounds the absolute resultant by the product of the coefficient one-norms of its inputs, each raised to that degree. Thus on $|y|=1$, $|c_a|\le1$,
$$
 |E(c,y)|\le 2^{bV}. \tag{9}
$$

Here $E$ is **nonzero**. This is the principal $A$-determinant with independent coefficient shifts, [GKZ, Thm. 10.1.2, as reviewed here](https://arxiv.org/pdf/2204.04556#page=1). For a direct justification, take the projective closure $X$ of $[z^a]_{a\in A}$ for $z\in(\mathbb C^*)^n$. A resultant zero requires a common point of the input hyperplanes on $X$, since this incidence projects to a closed set by projectivity and contains the torus incidence. On the stratum with nonzero coordinates indexed by $S$, put $r=\dim\operatorname{aff} S$. The stratum has dimension at most $r$. Indeed, normalize one nonzero coordinate and choose $r$ independent exponent differences. Every other ratio has a positive power equal to a Laurent monomial in the chosen ratios by clearing denominators, and the corresponding binomial identities hold on the closure. At a fixed stratum point $x$, the $n+1$ equations on the coefficients of $f$ have rank $r+1$, by the columns $x_a(1,a)$ for $a\in S$. Varying $x$ gives dimension at most $|A|-1$ in coefficient space. There are finitely many strata and the $c_a$ vary freely, proving the assertion.

**Extracting a nonzero integer polynomial.** Write
$$
 E(tc,y)=t^d G(c,y)+\text{higher powers of }t,\qquad G\ne0,
$$
where $d$ is the least total degree in the shifts. This step allows $E(0,y)$ to vanish identically. We show that each coefficient of $G$ in $c$, viewed as a polynomial in $y$, has a zero of order at least $K$ at $m$.

Work first with the real vector space $c_{-a}=\overline{c_a}$, writing $q_c=\sum c_a z^a$. Choose a real trigonometric polynomial $H$ supported in $A$ taking distinct values at the $K$ chosen points $p_j$. A generic real linear combination of the coordinate sines and cosines works because these separate points. Choose $\eta>0$ so intervals of radius $3\eta$ around the values are disjoint. Take disjoint small closed balls around the $p_j$ on which $|H-H(p_j)|<\eta$ and with $Q$ strictly positive on their boundaries. For small fixed $\epsilon>0$, every $q_c$ in a sufficiently small open neighborhood of $Q+\epsilon H$ has

1. its boundary values on each ball strictly greater than its value at the center,
2. all values on the ball bounded below by $\epsilon(H(p_j)-2\eta)$ and its central value bounded above by $\epsilon(H(p_j)+2\eta)$.

This follows from $Q\ge0$, $Q(p_j)=0$ and the positive boundary margins. For every $t>0$ the minimum of $P+tq_c$ on each ball occurs in its interior. Its value $y_j(t)$ lies in
$$
 m+t\epsilon[H(p_j)-2\eta,H(p_j)+2\eta].
$$
These $K$ values are distinct, converge to $m$, and are roots of $E(tc,y)$ by angular stationarity ($\partial_{\theta_i}=iD_i$). The polynomial $t^{-d}E(tc,y)$ is divisible by $\prod_j(y-y_j(t))$. Monic division is continuous in the coefficients, so $(y-m)^K$ divides $G(c,y)$ in the limit, even if a specialization is zero.

The open set just used is Zariski dense over $\mathbb C$. In each opposite pair the change $(x,s)\mapsto(x+is,x-is)$ is complex-linearly invertible, and the constant coefficient is real on this real form. Polynomial identities holding on a real open box therefore hold identically. Apply this to the first $K$ Taylor coefficients in $y-m$. Any nonzero coefficient $h(y)$ of $G$ in $c$ now has the required multiplicity and lies in $\mathbb Z[y]$.

**Root size.** The same $h$ is a coefficient of $E$. Cauchy's coefficient estimate in the shift variables gives $\max_{|y|=1}|h(y)|\le 2^{bV}$. Divide out any power of $y$ to get $h_0$ with $|h_0(0)|\ge1$, keeping the root at $m>0$. The polynomial
$$
 h_0(y)\frac{(1-my)^K}{(y-m)^K}
$$
has the same modulus on the unit circle and absolute value at least $m^{-K}$ at zero. The maximum modulus principle gives (8). This finishes the lemma.

## 4. Obtaining many isolated zeros for the perturbation

In a block of $d$ independent coordinates let
$$
 \mathcal R_d=\{e_i-e_j:0\le i,j\le d\},\qquad e_0=0.
$$
Use subscripts $w,u,t$ to place these sets in their own blocks, with $d=5,5,4$ respectively. Our support is
$$
 A=\operatorname{supp} P\ \cup\
 \left(\mathcal R_w+
 \left[\mathcal R_w\cup\mathcal R_u\cup
 \bigcup_t(\mathcal R_t+\mathcal R_t)\right]\right), \tag{10}
$$
with set addition. It is symmetric and includes the origin and all signed coordinate axes.

Fix a minimizer. Since $m<1$, the four reconstructed columns in each five have squared norms greater than five and pairwise inner products of modulus less than one. Their Gram matrix is strictly diagonally dominant. They are independent, hence so are their four truncated $t$ vectors by (3).

The first five entries of $w$ cannot all coincide. Otherwise $|\sum w_r|\ge4$, giving $|F({\bf1},w)|\ge10$. Permute rows $0,\ldots,4$ simultaneously, keeping row 5 fixed, then renormalize every reference and every truncated $t$ to first entry one. This merely permutes rows and multiplies columns by phases, since the sum in (3) is invariant under the permutation and linear under rescaling. It preserves $P$.

The orbit of $w$ spans a space of dimension at least five. Before renormalization, subtracting permutations that interchange two unequal entries gives a nonzero multiple of each difference of two of the first five coordinate vectors. These differences span dimension four. The last coordinate of $w$ is nonzero, giving a fifth dimension. Renormalization only scales the individual vectors. Select five orbit points with independent $w^{(j)}$, $1\le j\le5$, and choose linear forms $\ell_j$ with $\ell_j(w^{(k)})=\delta_{jk}$.

For each selected point $j$ and each five-column group $a$, let $T_{ja}$ be the span of the four tensor squares $t_i^{(j)}\otimes t_i^{(j)}$ in that group. Define
$$
 Q_j=\|w-w^{(j)}\|_2^2+\|u-u^{(j)}\|_2^2+
 \sum_{a}\sum_{t\text{ in }a}\|\Pi_{T_{ja}^{\perp}}(t\otimes t)\|_2^2,\qquad
 Q=\sum_{j=1}^5|\ell_j(w)|^2 Q_j. \tag{11}
$$
All summands are nonnegative. The support lies in (10) by expansion of squared moduli. The coefficients of $Q$ need not be rational. They never enter the height estimate because §3 extracts a coefficient in the independent shifts.

Each $Q_j$ has finitely many zeros. Extend the four independent truncated columns in a group to a basis of $\mathbb C^5$. In that basis $t\otimes t\in T_{ja}$ forces the fifth coefficient of $t$ to vanish and every product of distinct coefficients to vanish. Thus $t$ lies on one of the four original rays. Its first entry fixes the scale. The reference phases are also fixed at a zero.

Each selected point and all independent permutations of the four nonreference columns within each group give zeros of $Q$ and minimizers of $P$. Near any of these points the associated factor $|\ell_j(w)|^2$ stays positive, so the zero is isolated by the preceding finiteness. Distinctness follows from independence within each group and from the five different $w^{(j)}$. We may use
$$
 K=5(4!)^g=\begin{cases}2880&g=2,\\69120&g=3.\end{cases} \tag{12}
$$

## 5. Support and coefficient bounds

For a real block vector $v$ put
$$
 \rho(v)=\max\left\{\sum_i(v_i)_+,\sum_i(-v_i)_+\right\}
        =\tfrac12(\|v\|_1+|\textstyle\sum_i v_i|).
$$
It is a norm, at most one on $\mathcal R_d$. For an exponent write $W,U$ for its reference blocks in $w,u$, and $X_j$ for the sum of the four $\rho$ norms of its $t$ blocks in group $j$.

In (3) each relative entry is a linear form in $t_0,\ldots,t_4$. A product of one entry and one conjugated entry contributes a member of $\mathcal R_t$. A modulus penalty can therefore cost two units in one block. A within-group term cancels the reference phases and costs at most one unit in each of two blocks. An across-group square costs at most two units in each participating group. The reference exponents for an across-group square are one of
$$
 (W,U)=(v,0),\ (0,v),\ (-v,v),\qquad \rho(v)\le2,
$$
because a single $F$ uses a difference of two row indices. When $g=2$, any term involving $u$ uses at most one reconstructed group. It follows that for $g=2$ the support satisfies
$$
 X_1,X_2,\rho(U)\le2,\qquad X_1+X_2+\rho(U)\le4,\qquad
 \rho(W+U/2)+\rho(U)/2\le2. \tag{13}
$$
The extra support in (10) also satisfies (13). In particular a mixed $w,u$ term has $\rho(W),\rho(U)\le1$, so the triangle inequality suffices. For $g=3$ we use the simpler containment
$$
 \sum_{j=1}^3 X_j\le4,\qquad \rho(W),\rho(U)\le2. \tag{14}
$$
Each region is convex, so the containments extend to the convex hull of $A$. In both cases $X_j\le2$. Since $\|v\|_1\le2\rho(v)$ and (13) implies $\rho(W)\le2$, the full exponent one-norm is at most $D=12$ or $16$ respectively.

**Hand estimates for (7).** The coefficient one-norm of $|a_5|^2-1$ is 24 (constant 4 and twenty off-diagonal terms). The within-group inner product costs at most $5+25=30$. An across-group $F$ costs at most $20+10l_a l_c$ where $l$ is 1 for a reference and 5 for a reconstructed column. The resulting costs are 30, 70 or 270. With $M=16\cdot270^2+8\cdot70^2+30^2$,
$$
 \|P\|_1\le H=4g\cdot24^2+6g\cdot30^2+
 \binom g2 M+\mathbf1_{g=2}\,2(4\cdot70^2+30^2).
$$
The added set in (10) has size at most $J=31(62+4g\cdot21^2)$ since $|\mathcal R_d|=1+d(d+1)$. Thus $|A|\le H+J$ and $\sum_i R_i\le 1+(1+D)(2H+J)$. By the arithmetic-geometric mean inequality we may take the following budgets.

| $g$ | $H$ | $J$ | upper bound for $\sum_i R_i$ | upper bound for mean | $b$ |
|---|---:|---:|---:|---:|---:|
| 2 | 1,262,908 | 111,290 | 34,282,379 | $2^{20}$ | 860 |
| 3 | 3,642,612 | 165,974 | 126,670,367 | $2^{22}$ | 1298 |

**Exact finite refinement.** Expanding (4) and adjoining (10) gives smaller budgets. Here $v^{[s]}$ denotes $s$ copies of a row bound $v$.

| $g$ | Terms in $P$ | Size of $A$ | Coefficient one-norm | $\lceil\log_2\prod R_i\rceil$ |
|---|---:|---:|---:|---:|
| 2 | 302,971 | 331,521 | 1,256,188 | 759 |
| 3 | 863,251 | 907,401 | 3,623,412 | 1123 |

The rows in order of (7), grouping equal entries within each block, are
$$
\begin{aligned}
g=2:\ &1587710,\ 214120^{[32]},\ 606462^{[4]},\ 1466430,\ 24926^{[4]},\ 48350,\\
g=3:\ &4530814,\ 416392^{[32]},\ 416672^{[16]},\ 1184142^{[4]},\ 2879630,\
 1169886^{[4]},\ 2864350 .
\end{aligned}
$$
The verifier computes these by integer convolution. All exponent tuples are represented by $\sum_i a_i256^i$ using zero-based indices. Even before cancellation at most 16 signed unit factors occur per monomial. Adding 128 in every digit therefore recovers each signed tuple uniquely. No modular reduction or floating-point estimate is involved.

## 6. Volume calculations

Throughout, normalized volume in dimension $d$ is $d!$ times ordinary volume. The $\rho$ unit ball has normalized volume $\binom{2d}d$. Indeed in an orthant with $k$ positive coordinates the region is a product of simplexes of ordinary volume $1/(k!(d-k)!)$. Summing gives $\sum_k\binom dk^2$. In particular the values are 70 and 252 in dimensions four and five.

For a sum of block norms bounded by one, the normalized volumes multiply. To see this, a block of dimension $d$ with normalized unit volume $v$ has ordinary radial measure $v r^{d-1}\,dr/(d-1)!$. Integration over the simplex of radii gives the assertion. For Cartesian products the normalized volumes instead acquire the multinomial factor for the block dimensions. A common radius scales the volume by its power of the total dimension.

**Short route.** For $g=2$, keep just $X_1+X_2+\rho(U)\le4$ and $\rho(W)\le2$ from (13). This gives
$$
 V_{\rm coarse}=\binom{42}5\,4^{37}70^8\,252\cdot2^5\,252.
$$
With $K=1$ and $b=860$ we have $860V_{\rm coarse}+38<2\cdot10^{52}$. Equations (6) and (8) already give $\mu-1/\sqrt6>2^{-10^{52}}$ without §4's multiplicity construction or a detailed integration.

**Full calculation for $g=2$.** Change variables from $W$ to $W+U/2$, a shear of determinant one. Write $x=X_1/2,\ y=X_2/2,\ r=\rho(U)/2$. Relative to the product of four radius-two balls of dimensions $16,16,5,5$, (13) keeps the fraction
$$
 I=\int_{\substack{0\le x,y,r\le1\\x+y+r\le2}}
  16x^{15}\,16y^{15}\,5r^4(1-r/2)^5\,dx\,dy\,dr.
$$
The last factor is the allowable volume fraction for the sheared five-dimensional block. For reproduction put
$$
 S(a,b,c;s)=\frac{a!b!c!\,s^{a+b+c}}{(a+b+c)!},\qquad
 T(a,b,c)=S(a,b,c;2)-\sum_{\rm cyc}\sum_{j=1}^{a}\binom aj S(j,b,c;1).
$$
$S$ integrates the densities $ax^{a-1},by^{b-1},cr^{c-1}$ on the nonnegative simplex of radius $s$. To obtain $T$, subtract the three regions where one variable exceeds one. Their interiors are disjoint, and translating the excessive variable by one gives the binomial sum. Consequently
$$
 I=\sum_{i=0}^5\frac{5(-1)^i\binom5i}{(5+i)2^i}T(16,16,5+i)
 =\frac{1685799464281}{9999143795921280}.
$$
The verifier also integrates first at fixed $r$, subtracting the two corners outside the $x,y$ unit square. The resulting volume bound is
$$
 V_2=\frac{42!}{(16!)^2\,(5!)^2}\,2^{42}70^8\,252^2 I
 =6050132037205764679325272642403519220940800000000.
$$

**Quartet only.** In (14) the twelve four-dimensional blocks have sum of radii at most four, and the two reference blocks each have radius at most two. Thus
$$
 V_3=\binom{58}{10}4^{48}70^{12}\binom{10}5\,2^{10}252^2
 =93768595120257435391377447939361027169352771405984905035776\cdot10^{13}.
$$

## 7. Final arithmetic and reproduction

Combining (6), (8) and (12) gives
$$
 \mu-1/\sqrt6>2^{-(bV_g+38K)/(2K)}.
$$
The hand budgets give $860V_2+38K_2<2K_2\cdot10^{48}$ and $1298V_3+38K_3<2K_3\cdot10^{70}$. For the sharper (1) and (2) the exact checks are
$$
 759V_2+38K_2<2K_2(8\cdot10^{47}),\qquad
 1123V_3+38K_3<2K_3(8\cdot10^{69}).
$$
Here $K_2=2880,\ K_3=69120$. These inequalities are uniform in the sample, so they also hold at the attained optimum. No tiny floating-point gap needs to be added to a decimal approximation of the floor.

Run the [standalone checker](verify_all.py) with Python 3.10 or later. It needs only the standard library. Verbatim output of the passing run is saved in [verification_output.txt](verification_output.txt).

~~~sh
OMP_NUM_THREADS=1 python3 -IS verify_all.py
OMP_NUM_THREADS=1 python3 -IS verify_all.py --control support
OMP_NUM_THREADS=1 python3 -IS verify_all.py --control overclaim
OMP_NUM_THREADS=1 python3 -IS verify_all.py --control multiplicity
~~~

The first command must exit 0. Each control must exit 1. The first inserts $W=U=2e_1$ and its negative, violating the shear bound. The second requests an unsupported $10^{47}$ exponent in the hand estimate. Its rejection makes no assertion about whether such a stronger theorem is true. The third injects an inflated multiplicity $K=2881$ (instead of $2880$) and checks that the verifier rejects it.

The checker also exercises small critical-value eliminations. For $f=m+(z+z^{-1})^2+t(z^3-z^{-3})-y$ with $m=1,0$, the Sylvester determinant after clearing $z^{-3}$ in $f,Df$ starts with $16t^2(y-m)^2(y-m-4)^2$. The parameter here is formal and may be taken imaginary for reality on the circle. For $f=1+t(z+z^{-1})-y$ the unperturbed minimum is attained everywhere and the leading coefficient is $-(1-y)^2$ at order two. Integer determinants and exact interpolation check these identities.

A separate evaluation of (4) at fourth roots of unity uses Gaussian integer pairs and tests all 120 permutations of the first five rows against the expanded polynomial. The finite checks cover the residual expansions, support inequalities, row counts, volume calculations, symmetry counts, toy eliminations and final budgets. The universal arguments are in the proof. The large resultant is never constructed. The [proposal's matrix checker](https://github.com/radiatus-generis/approx-mub-coherence/blob/7890cdfa42bc554f8d438a0cc832273fa0311e89/check.py) tests numerical upper-bound witnesses and supplies no verdict for this lower-bound option.

