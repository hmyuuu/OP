# An exact Néel tower from summable Hermitian corrections to periodic PXP

**PC-7661.** There is an affirmative construction. Its key ingredient is to count legal flip orders on **both** sides of each edge of the configuration graph. Taking a geometric mean gives mutually adjoint ladder operators. On a chain, the edge weights depend only on the two adjacent runs of occupied sites on the flipping sublattice. A separate calculation below proves that the residual iteration generates the required local operators.

## Claim and scope

Write $N=2M\ge 2$, let $P=|0\rangle\langle0|$, $Q=|1\rangle\langle1|$, and start with the odd sites occupied. Let $A$ denote the corrected $H^+$, increasing Hamming distance from that state. Use

```math
 H=A+A^\dagger,\qquad Z=[A,A^\dagger]/2,\qquad R(A)=[Z,A]-A.
```

There is a single sequence of real, translation- and reflection-symmetric flip weights, independent of $N$, starting with unit amplitude, with

```math
 \sum_{k\ge0}\sup_{N\ {\rm even}}\|H_{k+1}-H_k\|_{\rm loc}<\infty .
```

Here $`\|\Phi\|_{\rm loc}=\max_i\sum_{X\ni i}\|\Phi_X\|_{\rm op}`$ for the interaction terms specified below. The limit has exponentially decaying interactions. On every ring it contains an invariant spin $N/2$ generated from the Néel state, with the stated normalization of $Z$. The energy spacing is 2 and the return probability at time $t$ is $\cos^{2N}t$.

Here is the precise residual convention. As in [Bull, Desaules and Papić, Secs. IV B and V, Eqs. (18)–(22), (32)–(46)](https://doi.org/10.1103/PhysRevB.101.165139), keep the single-flip part, use independent coefficients on its terms, and allow earlier coefficients to be adjusted. At a flippable center factor out the projected flip. Expand the remaining function of the environment in square-free products of occupation projectors $Q_j$, omitting the center, its two forced-empty neighbors, and products forbidden by blockade. This is a fixed local basis. If $r(B)$ is the residual matrix element when precisely the sites of $B$ are occupied in the environment, the coefficient for an allowed set $D$ is

```math
 [D]r=\sum_{B\subseteq D}(-1)^{|D|-|B|}r(B). \tag{1}
```

Indeed the matrix element is the sum of coefficients over subsets of $B$. This proves uniqueness and preserves locality. Each orbit of translates and reflections is taken together. We even allow grouping **all** identical coefficients within the single-flip part. We prove availability in the freshly recomputed residual, including on short rings.

The proposal and the general recursion leave the all-orders local expansion unspecified. The first two updates here also lie in the operator families printed in Sec. V. The conclusion concerns existence of coefficients. It makes no assertion about the trajectory of a fidelity optimizer, a rule freezing earlier coefficients, or every possible choice of operator basis.

## 1. Hermitian edge weights from legal paths

Partially order the sites by putting each odd site below its two even neighbors. The set $I$ of sites already flipped relative to the initial state is an order ideal, meaning it contains every predecessor of every member. In fact, a flipped even site requires both neighboring odd sites to have flipped, exactly the blockade condition. Thus the allowed forward edges are $`I\to J=I\cup\{i\}`$ between ideals, written $I\lessdot J$.

For any subset $D$, let $v(D)$ be the fraction of the $|D|!$ permutations that respect the induced partial order, with $v(\varnothing)=1$. It factors over disconnected components, by independence of relative orders. Counting by the final or initial member of a permutation gives, for $C=I^c$,

```math
 \sum_{I\lessdot J} v(I)=|J|v(J)\quad(J\text{ fixed}),\qquad
 \sum_{J\gtrdot I}v(J^c)=|C|v(C)\quad(I\text{ fixed}).
```

Use the positive weights

```math
 w_I^2=\frac{v(I)v(I^c)}{v(\text{all})},\qquad
 A_{J,I}=f(I,J)=\sqrt{\frac{v(I)v(J^c)}{v(J)v(I^c)}} \quad(I\lessdot J). \tag{2}
```

All other entries of $A$ vanish. The reverse edge of $H$ has exactly the same amplitude.

Put $`W_s=\sum_{|I|=s}w_I|I\rangle`$. Then
$`f w_I/w_J=v(I)/v(J)`$ and $`f w_J/w_I=v(J^c)/v(I^c)`$. The two counts give

```math
 AW_s=(s+1)W_{s+1},\qquad A^\dagger W_s=(N-s+1)W_{s-1},
 \tag{3}
```

with out-of-range vectors zero. These are identities in the full constrained space. As $W_0$ is the initial unit vector, adjointness gives $`\|W_s\|^2=\binom Ns`$. Thus $`Z W_s=(s-N/2)W_s`$ and $[Z,A]=A$, $[Z,A^\dagger]=-A^\dagger$ on this tower.

In the normalized basis the upward entries are $\sqrt{(s+1)(N-s)}$. These are precisely those of the sum of single-qubit raising operators on uniform normalized sums of binary strings of weight $s$, by counting predecessors and successors. Hence $H$ there is equivalent to $`\sum_i X_i`$ on symmetric states. Symmetrizing products of $X$ eigenvectors gives the $N+1$ energies $-N,-N+2,\ldots,N$, and the product evolution gives the claimed return probability.

There is also an entanglement bound. In the flipped-site bit string, $v(I)v(I^c)$ is a product over runs of both colors, except for a constant string where one uses the cycle value. The volume of a path depends only on its length, since reversing all inequalities preserves the count. Cut the ring into two intervals. Group the rows of the coefficient matrix of any $`\sum_s b_sW_s`$ by the left weight, endpoint bits, and lengths of the left initial and terminal runs, flagging a constant left interval. For a fixed group the internal left runs contribute just a row scalar. The admissibility across the cuts, all run mergers and the factor $b_s$ are determined by the group and the right string. This includes a run crossing both cuts. Thus each group has rank at most one and the Schmidt rank is $O(N^3)$. All these eigenvectors have at most logarithmic interval entropy. This gives a concrete low-entanglement sense of the scar claim without requiring a hypothesis on thermalization of the other eigenvectors.

## 2. A local formula, including the cycle

Evaluate a flip on the endpoint on which its center $i$ is occupied. Inspect $i-2,i-4,\ldots$ and $i+2,i+4,\ldots$ around the ring. Let $L,R$ count the consecutive occupied sites in the two directions before the first vacancy on this sublattice. If there is a vacancy, $L+R\le M-2$. Write $T_a$ for the volume of an alternating path of $2a-1$ vertices. Then the amplitude is

```math
 F(L,R)=\sqrt{\frac{T_{L+1}T_{R+1}}{T_{L+R+2}}}.
 \tag{4}
```

If the whole sublattice is occupied the amplitude is $\sqrt2$.

To see this for removal of an odd site, the site is isolated in $J$, so $v(I)=v(J)$. Its component in $I^c$ consists of the occupied odd run and all intervening and immediately bordering empty even sites. The outer even sites are empty by blockade. Deleting the center splits this path into lengths $2L+1$ and $2R+1$. For addition of an even site the center is isolated in $I^c$ and the same split occurs in $J$. If there is no vacancy, the relevant component is the whole cycle. There are $M$ equivalent possible first odd sites, or $M$ equivalent last even sites. The corresponding deletion ratio is $N/M=2$ by the permutation count. This includes $N=2$.

For $a\ge2$, deleting the last element of a path with both endpoints minimal splits it at an internal maximum. Therefore

```math
 T_1=1,\qquad (2a-1)T_a=\sum_{b=1}^{a-1}T_bT_{a-b}.
```

The series $`\sum_{a\ge1}T_a z^{2a-1}`$ solves $y'=1+y^2$, $y(0)=0$, and equals $\tan z$. In particular

```math
 T_a=2(2/\pi)^{2a} S_a,\qquad S_a=1+9^{-a}+O(16^{-a}).
 \tag{5}
```

Indeed subtract the two functions $2z/(b^2-z^2)$ with $b=\pi/2,3\pi/2$ from $\tan z$. They remove the four nearest simple poles, each of residue $-1$. The remainder is analytic on a neighborhood of $|z|\le2\pi$, so the Taylor coefficient bound on this circle gives (5).

## 3. The interaction and its norm

Use the following monomial to weight a projected flip at $i$.

```math
 B_{lr}(i)=\prod_{a=1}^{l}Q_{i-2a}\prod_{b=1}^{r}Q_{i+2b},\qquad l,r\ge0 .
```

Indices are periodic and projectors are evaluated on the occupied endpoint. Equivalently put the product on the right of a physical annihilation and on the left of a creation. Thus a repeated center contributes one, and repeated other sites count once. This is one Hermitian prescription for all rings. A monomial of degree $l+r\ge M-1$ tests occupancy of the entire remaining sublattice.

Extend $F$ by zero on negative indices and put

```math
 D_{lr}=F(l,r)-F(l-1,r)-F(l,r-1)+F(l-1,r-1).
 \tag{6}
```

The desired flip weight is $`\sum_{l,r\ge0}D_{lr} B_{lr}(i)`$. With a vacancy the sum telescopes on $[0,L]\times[0,R]$. With no vacancy all monomials equal one, and rectangular partial sums tend to $\sqrt2$ by (5).

For absolute convergence, $S_a$ is bounded above and away from zero. From (4)–(5),

```math
 F(l,r)=\sqrt2\,\sqrt{S_{l+1}}\sqrt{S_{r+1}}+O(9^{-(l+r)})
```

uniformly. The single differences of $\sqrt{S_{l+1}}$ are $O(9^{-l})$, including the finite boundary value with zero extension. The mixed difference of the product factors, and differencing the error preserves its order. Consequently

```math
 |D_{lr}|\le C\,9^{-(l+r)}. \tag{7}
```

Each centered Hermitian term of unit coefficient has norm at most one and support contained in an interval of length at most $2(l+r)+3$. At most that many translates meet a given site even with wrapping. Summing $(d+1)(2d+3)C9^{-d}$ over $d=l+r$ bounds the requested interaction norm uniformly. The bound persists with a small exponential weight in the interval length.

## 4. Which operators can the residual generate?

We show that degree $k$ can generate every required monomial through degree $k+1$. The proof has two parts. Nonvanishing alone follows from the positive highest-degree contributions below. We also distinguish coefficients so the updates work if equal coefficients are tied.

At stage $k$ consider

```math
 f_i=\sum_{l+r\le k} d_{lr}B_{lr}(i),\qquad d_{lr}=d_{rl},\qquad c=d_{00}. \tag{8}
```

For now these parameters, one per unordered pair, are indeterminates. A target mask means the set of distinct noncentral sites tested by a $B_{lr}$ with $l+r\le k+1$. The residual coefficients (1) are rational polynomials of degree at most three in the parameters. We will show for $k\ge2$ that each target coefficient is a nonzero polynomial, different from every other single-flip coefficient except its reflection or an identical mask.

**Old masks.** The linear part of $R$ is $-A$. Each old mask has a nonzero linear coefficient. Each parameter occurs there only for that mask and its reflection, with multiplicities added if necessary. This settles all old masks. When $k\ge M-1$ it settles every target. Hence for new masks take

```math
 t=k+1\le M-1,\qquad M\ge4 .
```

A new mask has exactly $t$ sites. It is a contiguous interval together with the center, measured on its sublattice. At $t=M-1$ all such masks coincide.

### Single-flip matrix element

Choose an odd center, so the forward flip removes it. Translation by one site interchanges $A$ and $A^\dagger$ and takes $R$ to $R^\dagger$, so this suffices. Use $x_j$ for the occupation at offset $2j$, $y_j$ at offset $2j+1$ between $`x_j,x_{j+1}`$, with indices modulo $M$. The central bit is $x_0$, and $`y_{-1}=y_0=0`$. Write $f_0$ for the central weight and $`g_+,g_-`$ for the two opposite-sublattice neighboring weights, evaluated with the $y$ bits as given. Let $f_j$ refer to the weight at $x_j$. For each $j\ne0$ on the central sublattice write

```math
 f_0=U+Vx_j,\qquad f_j=W+Gx_0.
```

The four polynomials here depend on $j$ and involve neither $x_0$ nor $x_j$. Their coefficients are nonnegative in the formal parameters. The residual element is

```math
\begin{aligned}
 r={}& f_0^3-f_0-\tfrac12 f_0\big((1-x_1)g_+^2+(1-x_{-1})g_-^2\big)\\
 &+\sum_{j\ne0}(1-y_{j-1})(1-y_j)\{S_0+x_j(S_1-S_0)\},\\
 S_0={}&-\tfrac12 VW^2-(\tfrac32 U+\tfrac12 V)WG-\tfrac12 UG^2,\\
 S_1-S_0={}& VW^2+(3U+\tfrac52 V)WG+(\tfrac32 U+V)G^2 .
\end{aligned} \tag{9}
```

To derive this, expand
$R=AA^\dagger A-(A^\dagger AA+AA A^\dagger)/2-A$.
Three flips either all hit the center or toggle one other site twice. A nonadjacent opposite-sublattice toggle commutes with the central flip and cancels, since the two weights use disjoint sublattices and neither toggle blocks the other. A neighboring opposite toggle is possible only after the removal, giving the negative neighbor terms. A same-sublattice toggle requires both its neighbors empty. Put $F_b=U+bV$, $G_b=W+bG$. At initial $x_j=b$, the positive word contributes $`F_bG_b^2`$. The negative words together contribute
$`-(F_bG_{1-b}^2+F_{1-b}G_0G_1)/2`$,
by the two orders of the forward steps. Expansion gives (9). Throughout, reduce powers of bits by idempotence and drop products of adjacent physical occupations, exactly as in (1).

### Detecting all new intervals

Write $`e_a=d_{0a}=d_{a0}`$ for $`a>0`$. For each $a+b=t$, $1\le a\le b$, inspect the coefficient of $`c e_a e_b`$ in the residual coefficient of a new interval $B_{lr}$, $l+r=t$. Before identifying coincident full-sublattice intervals the result is

| Parameters | $lr=0$ | $`l,r>0`$, unordered pair matches $a,b$ | $`l,r>0`$, other pair |
|---|---:|---:|---:|
| $`a<b`$ | 10 | 15 | 6 |
| $a=b$ | 5 | 12 | 3 |

Here are the counts. Set the $y$ bits to zero to examine pure $x$ coefficients. Each $e_a$ supplies a one-sided string of length $a$. Every $V$ or $G$ has lost one bit by factoring off $x_j$ or $x_0$. To produce $t$ distinct bits with these parameters requires exactly one such loss restored by the multiplier $x_j$, or no loss in $f_0^3$. The neighbor terms have $g_\pm=c$ here. Thus only $f_0^3$, $x_j VW^2$ and $3x_j UWG$ contribute. All contributions are positive. There can be no overlap of the two strings after restoration.

* The central cube gives 6 for a matching two-sided interval, including equal lengths.
* For each **distinct ordered** arrangement $(p,q)$ of $(a,b)$, consider $j$ on the right, with the left case obtained by reflection. In $x_j VW^2$ the central string of length $p$ must end at $j=p$ and the other string continues to the right for $q$ sites. This gives 2 for $(l,r)=(0,t)$.
* In $3x_j UWG$, let the string from $j$ reaching the center have length $p$. If $W$ supplies the other string it runs to the right for $q$ sites, giving 3 for each $(l,r)=(p-j,j+q)$, $1\le j\le p$. If $U$ supplies the other string it must run to the left with $j=p$, giving 3 for $(q,p)$.

These lists exhaust the possibilities because a string extending back into the connecting segment would overlap or hit a factored-out site. They also work modulo $M$, since the combined interval with center has at most $M$ sites. For example the third bullet's $W$ cases contribute $`3\sum_{(p,q)}(\mathbf1_{p>l}+\mathbf1_{p>r})`$ including reflections. Adding the counts gives the table. When $t=M-1$ add all entries for the coincident masks. This proves nonvanishing, and the matching columns distinguish all distinct new intervals up to reflection.

### Separation from the unused terms

For clarity we check that an unused mask cannot be coupled to a new interval by equality of residual coefficients. Use the test $`c e_1 e_k`$, whose coefficient on every new interval is at least 6. With all $y$ zero, the only positive contributions for this test come from the cube and from $`x_j(S_1-S_0)`$. Each of their masks is an interval with the center included, since $V$ or $G$ supplies the entire connecting segment once $x_j$ is restored. Their sizes excluding the center are at most $t$. Smaller intervals already have the distinguishing linear term. Pure $x$ masks with gaps cannot give the same polynomial.

For a mask containing a $y$, the neighbor terms give only nonpositive contributions. In fact $x_1$ kills every nonconstant monomial of $g_+$, since the first step uses $y_1$ or the forced zero $y_{-1}$, and likewise on the left. The $`x_j(S_1-S_0)`$ terms also kill their neighboring $y$ bits. The only positive source left is $S_0$ times a negative projector term. In each contributing monomial a $V$ or $G$ connects the center to $j$. The adjacent $y$ on the side toward the center is therefore zero or forbidden by an occupied intermediate bit. The only possible $y$ is on the far side of $j$.

Orient that connection to the right, reflecting if needed. In a surviving term $x_j$ is missing, $y_j$ is present and $x_{j+1}$ is absent. The $x$ bits present are precisely $1,\ldots,j-1$ and $-1,\ldots,-h$ for some $h\ge0$. Indeed all strings start at the center or at $j$, and a string from $j$ to the right is killed by $y_j$. This description uses the arc of the connecting string, also on a ring. Write $s=j-1+h$ for the number of $x$ bits. At least one bit was lost in $S_0$, so $s\le k$.

* If $`s<k`$, test $c^2 e_{s+1}$. In $-\tfrac32 UWG$ use the length $j+h=s+1$ string from $j$ to the left in $G$. Multiplication by $-y_j$ gives at least $3/2$. All other same-sublattice contributions with this $y$ are nonnegative. A negative neighbor contribution for this test requires a single $y$ string and no $x$ bits, hence $s=0$. Then the neighbor contributes $-1$, and $-\tfrac12 VW^2$ gives an extra $1/2$, so the total is at least 1. In contrast a new pure interval gets zero for $`s+1<k`$. For $s+1=k$ it gets at most 1, solely from extending a one-sided length $k$ string at the other end by one neighbor in (9), at most twice $1/2$. In this latter case $`s>0`$.
* If $s=k$, the test $`c e_1 e_k`$ can lose just one bit and have no overlap. In $VW^2$ the string through $j$ must end there to retain $y_j$, and a second string from $j$ would overlap, hit the center or kill $y_j$. The same exclusion applies to a nonconstant $W$ in $UWG$. Only $U$ supplying a string away from the connection and $G$ reaching exactly to the center works. For a given orientation $j$ is fixed by the $y$ position, so there is at most one assignment, contributing $3/2$. Even allowing both orientations gives at most 3.

This proves the separation claim. In particular the proof never splits a tied single-flip coefficient to introduce a desired operator.

## 5. Starting and continuing the iteration

Start at $f^{(0)}=1$. Take the first update in exactly the form of Eq. (34) of [Bull, Desaules and Papić](https://arxiv.org/abs/2001.08232),

```math
 f^{(1)}=1+\tfrac1{10}(P_{i-2}+P_{i+2})
        =\tfrac65-\tfrac1{10}(B_{01}+B_{10}).
```

At unit amplitude the residual element is $`-(P_{i-2}+P_{i+2})/2`$ for $N\ge4$, directly by (9) or by counting the two adjacent blocked flips. At $N=2$ there is one neighbor and the residual is $-1/2$, with zero chosen first update because the periodized $P$ factors see the occupied center.

Here is the entire check needed at the next step. The entries are coefficients of $`2000\,r`$ at $f^{(1)}$, modulo reflections. Dashes denote masks already represented in the row.

| $N$ | $B_{00}$ | $B_{01}$ | $B_{02}$ | $B_{11}$ | Other nonzero coefficient values |
|---|---:|---:|---:|---:|---|
| 2 | $-1000$ | — | — | — | none |
| 4 | $-1344$ | 464 | — | — | none |
| 6 | $-1296$ | 130 | 196 | — | $-552$ |
| 8 | $-1296$ | 185 | 116 | $-18$ | $-276,-116,-12,12$ |
| $\ge10$ | $-1296$ | 185 | 113 | $-18$ | $-276,-58,-6,3,12$ |

For reproducibility, the following finite sum gives the table without any symbolic operator conventions. With center at offset 0, let $a$ be the forward matrix with integer entries $`12-Q_{i-2}-Q_{i+2}`$ on allowed edges, again testing the occupied endpoint. For each independent environment $B$ disjoint from $0,\pm1$, take the entry with row $B$, column $`B\cup\{0\}`$ of

```math
 2aa^\top a-a^\top aa-aa a^\top-200a.
```

Apply (1) to these entries. Equivalently, for each free offset in turn subtract the entry without that bit from each entry with it. It suffices to use $N=2,4,6,8,10$. Indeed at this order (9) reaches only offsets through $\pm4$, because $V,G$ vanish except at $j=\pm1$ and $g_\pm$ reach only $\pm3$. For $N\ge10$ these offsets have the same induced path, with no extra adjacency. Thus every update through degree two is available.

For comparison with the printed second-order list, factor out the projected flip and sum reflected terms. With $\sigma^z=Q-P$, adding Eqs. (37) and (38) gives the two $Q_{i\pm2}$ terms because $`Q_{i+2}P_{i+3}=Q_{i+2}`$ on the constrained space. Together with the first-order $P$ terms this supplies the constant. Eq. (39) supplies $`P_{i-2}P_{i+2}`$, giving $B_{11}$ by subtraction. Adding (42) and (43) gives the reflected pair $`Q_{i+2}P_{i+4}`$ and $`Q_{i-2}P_{i-4}`$, hence also $`B_{02}+B_{20}`$. Here signs can equivalently be chosen to express $Q$ if the opposite Pauli convention is used. The finite-ring table checks the actual residual separately from these string identities.

**An explicit choice at every subsequent step.** For $k\ge2$ enumerate the unordered pairs $0\le l\le r$, $l+r\le k$ by increasing sum then increasing $l$, numbering from $j=0$ to $m-1$. Put $\alpha=2^{1/4^m}$, and in (8) use

```math
 d^{(k)}_{lr}=9^{-k}\left(\left\lfloor9^k D_{lr}\right\rfloor+
                  \alpha^{4^j}\right),\qquad d^{(k)}_{rl}=d^{(k)}_{lr}. \tag{10}
```

These differ from (6) by at most $2\cdot9^{-k}$. No nonzero rational polynomial of total degree at most three in the independent parameters vanishes at this choice. The affine changes of variables with rational shift and nonzero rational slope preserve nonzero polynomials. After them, substituting powers $\alpha^{4^j}$ gives distinct exponents for distinct monomials by base-four notation, all below $4^m$. The minimal polynomial has degree $4^m$, since $X^{4^m}-2$ is irreducible by Eisenstein at 2. Equivalently, in a monic integer factorization both nonconstant factors would reduce to powers of $X$ modulo 2, forcing the constant term divisible by 4.

The second-step table permits (10) for $k=2$. At each later step recompute the residual. Section 4 and (10) ensure all coefficients needed to move from (8) at $k$ to (8) at $k+1$ are present and separated. Add the differences of the two arrays, treating unlisted entries as zero, and take the adjoint update for the reverse flips. Coincident masks simply receive the sum of their increments. This is one periodic rule, with no fitting by system size. If desired, the local updates can first be formed on the line, then evaluated on the ring. The finite-ring proof ensures they are still residual updates there.

For $k\ge2$ the norm of the change to previously included monomials is bounded by a constant times
$9^{-k}\sum_{d=0}^k(d+1)(2d+3)$.
The new terms cost $O((k+2)^2 9^{-k})$ by (7) and (10). This proves

```math
 \sup_N\|H_{k+1}-H_k\|_{\rm loc}=O((k+1)^3 9^{-k}).
```

The same estimates on the parameter errors and the omitted tail prove convergence in that norm to the interaction of Section 3. The finite first steps have bounded norm. This completes the construction.

## 6. Relation to previous results and checks

* [Bull, Desaules and Papić, Table I and Sec. VIII](https://doi.org/10.1103/PhysRevB.101.165139) report the $N=24$ infidelities about $`0.2853,\,6.760\times10^{-4},\,3.113\times10^{-6}`$ and raise the closure question. Sec. V describes optimizations at $N=18$ and $16$ for the quoted first- and second-order coefficients. The present coefficients are chosen analytically for the exact limit. Only tower closure is proved, with no monotonicity claim at finite orders.
* [Choi et al.](https://arxiv.org/abs/1812.05561) exhibit near-perfect Hermitian deformations of the blockaded model and a separate exact toy model. The products in (6)–(8) allow nonlinear dependence on occupations. [Omiya and Müller, Sec. VI](https://arxiv.org/abs/2203.00658) obtain exact states in a non-Hermitian extension. Here the forward and backward path volumes jointly determine a Hermitian edge and a different proof of invariance.
* [Pandey and Bar Lev, Eqs. (8)–(9)](https://arxiv.org/abs/2611.36263) use alternating permutations and factorization over domains for the unmodified open-chain forward-scattering approximation. The same counting fact underlies (4). Equations (2)–(3) use both complementary sets to change the microscopic amplitudes and remove leakage exactly on periodic chains.

The accompanying Python 3 verifier needs only the standard library. It enumerates physical configurations through $N=24$, counts paths in both directions by dynamic programming, independently counts alternating permutations by final rank, telescopes the projector expansion with formal square-root labels and checks both ladder actions by positive squared identities with integer denominators cleared. For this finite check the whole-mask coefficient is obtained by subtracting all lower degrees from $\sqrt2$, justified by the absolutely convergent telescoping sum.

The verifier also compares (9) to sparse residual matrix products on all tested environments for $N\ge4$, checks the small-ring table, tests separation by integer specializations for $2\le k\le6$ through $N=18$, and extracts the cubic table entries in finite examples by polarization. The integer tests witness that particular polynomial differences are nonzero. Equation (10) then avoids all such zeros simultaneously. A wrong cycle weight and a skipped first correction serve as negative controls. The all-size and all-order statements follow from the analytic arguments.
