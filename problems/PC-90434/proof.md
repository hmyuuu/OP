# An unconditional two-qubit gate lower bound for the exact binary QFT

## Result and scope

For the transform with entries $2^{-n/2}\exp(2\pi ixy/2^n)$, let $g$ count just the two-qubit gates of an exact coherent implementation. Allow arbitrary pairs, arbitrary exact unitaries, free one-qubit gates, an arbitrary global phase and any number of clean ancillas returned to zero. No uniformity assumption is needed.

**Theorem.** Write $a$ for the number of ancilla wires in the interaction component containing the data (two wires are adjacent if a two-qubit gate uses both). For $n\ge 2$ all the data belong to one component. As $n\to\infty$,

```math
 g\ \ge\ a+\left(1+\frac1C\right)n-O\!\left(\frac{n}{\log^2 n}\right),
 \qquad 1+1/C>4.1151,
 \tag{1}
```

where

```math
 H=\frac58-\frac{3}{\pi^2}\int_0^{2/3}
 \frac{\arccos(t/(1+2t))}{\sqrt{1-t^2}}\,dt,
 \qquad C=\frac{H}{1-(1/3-H)/2}.
```

Thus $`g> a+4.1151n`$ for all sufficiently large $n$. In particular the same lower bound holds for total size in the question. If every two-qubit gate has operator Schmidt rank at most two, the coefficient $4.1151$ can be replaced by $4.415$. The general bound makes no such restriction.

This is **partial progress** on [PC-90434](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90434). It improves the proposal's unconditional $n-1$ benchmark for unrestricted connectivity. It leaves open the existence of uniform $O(n)$ circuits. [Zhou, Corollary 5](https://hexagonmath.org/2611.01104v1) gives the uniform $O_\delta(n(\log n)^{1/2+\delta})$ upper bound. [Dong and Fan, Theorem 1.1 and Section 1.4](https://arxiv.org/abs/2612.20597v1) obtain a superlinear bound under Weak #ETH and a quadratic bound for planar circuit graphs. Neither hypothesis is used here.

The proof combines their exact rank formula with a cut estimate for graphs of degrees three and four. The Gaussian construction is related to [Gaspers, Sections 3–4](https://arxiv.org/abs/2611.05146), whose degree-four cutwidth bound uses $1/3$ per vertex. Related [Cslib Frontier quantum circuit results](https://www.cslib.io/cslib-frontier/CslibFrontier/Computability/Circuit/Frontier/Quantum.html) use that coefficient for other transformations, including a nonconstructively chosen binary linear bijection. Here the key refinement is to solve a second cut problem on just the edges where two proposed changes interfere. A bound on pair correlations at large distances survives this recursion. This lets us control all the ordered Fourier prefixes as well as the cut size. We give the details, including the rank argument, below.

## 1. Fourier rank and the circuit graph

Index input legs $X_i$ from the least significant end and output legs $Y_i$ from the most significant end, $`0\le i<n`$. For any set $S$ of these $2n$ legs, let

```math
 f_S(t)=\sum_{i<t}({\bf1}_{X_i\in S}+{\bf1}_{Y_i\in S}-1),
 \qquad 0\le t\le n.
```

The matrix obtained by using $S$ as row index and its complement as column index has complex rank

```math
 2^{\nu(S)},\qquad
 \nu(S)=n-\big(\max f_S-\min f_S\big)
 \ \ge\ \tfrac12\min(|S|,2n-|S|).
 \tag{2}
```

The formula is the binary full-band case of [Dong and Fan, Theorems 4.1–4.2 and Appendix B](https://arxiv.org/abs/2612.20597v1). Section 6 gives a binary proof. For the inequality, suppose $|S|\le n$. The number of upward steps is at most $|S|/2$ and the number of downward steps is at most $n-|S|/2$, since at least $|S|/2$ positions are occupied. The range cannot exceed the larger count. Complementation negates $f_S$.

Project all ancillary boundaries onto zero. Up to a nonzero scalar the remaining tensor is the Fourier kernel. Keep a vertex for each two-qubit gate. Internal edges are wire segments between successive such gates. Absorb one-qubit gates into neighboring tensors, keeping external data legs incident to their first and last vertices. Summing the bit on each edge crossing any vertex partition expresses the flattening as a sum of at most $2^{\#\text{crossing edges}}$ outer products. Thus every cut separating the legs $S$ from their complement costs at least $\nu(S)$ edges. This also shows why a data wire with no two-qubit gate, or data in separate components, is impossible for $n\ge2$. Such a factorization would have rank one on a nontrivial cut.

Discard components with no data, which only supply nonzero scalars. With $g_0\le g$ gates left, the connected multigraph has $g_0$ vertices and $2g_0-n-a$ internal edges. Indeed each of the $n+a$ active wires with $k$ two-qubit incidences contributes $k-1$ edges. Hence

```math
 E-V=g_0-n-a.
 \tag{3}
```

Here and below degrees count internal edges, with loops counted twice. At a gate that admits a sum of at most two product operators, one may optionally split its tensor into two three-leg tensors joined by a binary edge, one tensor per qubit. This adds one edge and one vertex, preserving (3) and the cut bound.

For $n\ge16$, repeatedly contract a non-loop edge incident to a vertex of degree at most two, carrying along all data legs. Keep all other edges, including any that become loops. Each contraction preserves (3), keeps maximum degree at most four, and every new cut is an old cut of the same cost. Each vertex always carries at most eight legs. Initially it carries at most four. Merging two such groups of at most eight gives at most $16\le n$ legs, so isolating the merged vertex and applying (2) bounds their number by twice its degree. The graph cannot collapse to a single vertex, since there are $2n$ legs. Thus a non-loop edge for the indicated contraction always exists while needed.

Let $`N_3,N_4`$ be the resulting degree counts. Then

```math
 N_3/2+N_4=E-V=g_0-n-a.
 \tag{4}
```

The case of all gates split gives $N_4=0$. A cut of the reduced graph assigns every original data leg the side of its current vertex.

## 2. A random cut with controlled dependence

We prove the following lemma for any finite multigraph $G$ of degrees three and four, even with loops or multiple components. A signing puts each vertex on its $+1$ or $-1$ side, and its cost is the number of edges between the sides, with multiplicities.

**Lemma.** For each sufficiently large integer $R$, there is a random signing with fair individual signs and pairwise independent signs at distances greater than $2R+2$. Its expected cost is at most

```math
 c_3 N_3+C N_4+O\big((N_3+N_4)/R^2\big),\qquad c_3=0.155.
 \tag{5}
```

For cubic graphs alone we may take $c_3=0.13983/(1-2(0.16227-0.13983))$. All implicit constants are absolute.

### First signing

From a vertex $v$, let $P_{vj}(x)$ be the endpoint probability of a length- $j$ nonbacktracking walk. Choose the first directed edge uniformly and each subsequent one uniformly except for the reverse of the preceding edge. The two directions of a loop are distinct and paired as reverses. Set

```math
 w_j=\frac{j(R+1-j)}{\sqrt{\sum_{i=1}^R i^2(R+1-i)^2}}\quad(1\le j\le R),
 \qquad w_j=0\ \text{otherwise}.
```

With independent standard real normal variables $Z_x$ define

```math
 T_v=\sum_x\sqrt{\sum_j w_j^2 P_{vj}(x)}\,Z_x,\qquad s_v=\mathrm{sign}T_v.
```

Each $T_v$ has variance one and depends only on variables within distance $R$.

For adjacent vertices of degrees $d,a$, and two neighboring incidences of degrees $a,b$ at a common center of degree $d$, respectively, the following are lower bounds on the correlations, up to a uniform $O(R^{-2})$ subtraction.

```math
 e(d,a)=\frac{\sqrt{d-1}+\sqrt{a-1}}{\sqrt{da}},\qquad
 r_d(a,b)=\frac{(\sqrt{a-1}+\sqrt{b-1})/\sqrt{d-1}+(d-2)/(d-1)}{\sqrt{ab}}.
 \tag{6}
```

In the second expression use two distinct incidences, even if the neighbors coincide.

To verify (6), unfold the graph into a tree rooted at the center, with nodes the nonbacktracking paths from that root. Each tree vertex projects to its endpoint, and its incident directions correspond bijectively to those at the endpoint, the parent edge giving the reverse step. Walks from any chosen lift therefore project with the required probabilities. On the tree define coefficient vectors by the same square-root rule. Grouping coordinates over a common endpoint replaces each group by its Euclidean norm, so Cauchy–Schwarz can only increase inner products.

On this tree, for an edge from the center to neighbor $i$, on the $i$ side the center walk must enter that branch, with mass $1/d$, and the walk from $i$ continues away from the center, with mass $(a-1)/a$. The conditional suffix distributions agree at lengths differing by one. The other side exchanges the roles. Their contributions give $`e(d,a)\sum_j w_jw_{j+1}`$. For the comparison of neighbors $i,l$, the branch beyond $i$ contributes

```math
 \sqrt{\frac{a-1}{a}\frac1{b(d-1)}}\sum_j w_jw_{j+2}.
```

The branch beyond $l$ exchanges $a,b$. Each other branch contributes $(1-w_1^2)/((d-1)\sqrt{ab})$, and the center itself adds a nonnegative term. For both shifts $h=1,2$,

```math
 1-\sum_j w_jw_{j+h}=\tfrac12\sum_j(w_j-w_{j+h})^2=O(R^{-2}).
```

Indeed the unnormalized differences are $O(R)$ on $O(R)$ positions and the squared norm is of order $R^5$. Also $w_1^2=O(R^{-3})$. This proves (6).

### What can be saved at one vertex

Let $d_v$ be the degree of $v$ and $k_v$ the number of incident edges crossing the first cut. Put

```math
 B_v=\mathbb E[k_v/2],\qquad
 H_v=\mathbb E[\min(k_v,d_v-k_v)/2].
```

Then $`B_v-H_v=\mathbb E[(k_v-d_v/2)_+]`$. The value inside $H_v$ depends only on the signs on the neighboring incidences. It is half the smaller of the two sign counts, irrespective of the center's sign.

For a degree-three vertex let $m$ count degree-four neighbors, and for a degree-four vertex let $m$ count degree-three neighbors. The bounds we need are as follows, all with an additive $O(R^{-2})$.

```math
\begin{array}{c|c|c}
d&B_v\text{ upper bound}&H_v\text{ upper bound}\\ \hline
3&[(3-m)0.10818+m\,0.13743]/2&
 [\binom{3-m}{2}0.18644+m(3-m)0.21186+\binom m2 0.23607]/4\\
4&1/3-0.0146m&H-0.01m
\end{array}
\tag{7}
```

For two standard normals of correlation $z$ the probability of different signs is $\arccos(z)/\pi$, by the uniform polar angle of two independent normals projected on two axes. Applied to $e(d,a)$ this gives the middle column. For three neighbors half the minority count is one quarter of the number of disagreeing pairs. Substitution of $r_3(a,b)$ gives the first row's last entry. All correlations used as reference values in (6) are strictly below one, so the order of the errors is preserved. We next justify the last entry for degree four.

## 3. The four-neighbor computation

Write $L(M)$ for the expected half minority count of the signs of four standard normals with joint Gaussian law and correlation matrix $M$. For a positive definite $M$, differentiating with respect to the symmetric pair $`M_{ij}=M_{ji}=z`$ gives

```math
 \frac{\partial L}{\partial z}
 =-\frac{\Pr(T_k T_l<0\mid T_i=T_j=0)}{2\pi\sqrt{1-z^2}},
 \quad\{i,j,k,l\}=\{1,2,3,4\}.
 \tag{8}
```

Indeed, the derivative of the Gaussian density with respect to this parameter equals its mixed spatial derivative in coordinates $i,j$, since both derivatives at $x$ are the density times $`(M^{-1}x)_i(M^{-1}x)_j-(M^{-1})_{ij}`$. On compact positive definite segments these derivatives are bounded by a polynomial times a decaying Gaussian. Integrating over the orthants leaves the density at the two zero coordinates times the mixed difference of the sign function being averaged. That difference is $-1$ if the other two signs differ, zero otherwise. This proves (8). It implies monotonic decrease along any segment with increasing off-diagonal entries. Singular endpoints are covered by continuity since each marginal has zero probability at zero.

For the equicorrelation matrix with off-diagonal $t$, the conditional correlation of the remaining two coordinates is $t/(1+2t)$, by subtracting $2t^2/(1+t)$ from both their variances and their covariance. At independence $L=5/8$. Integrating (8) for the six pairs up to $t=2/3$ gives exactly $H$ in (1).

To account for cubic neighbors write $b_i=1$ if neighbor $i$ has degree three, zero otherwise. Consider matrices with diagonal one and off-diagonals

```math
 M_{ij}(u)=2/3+u(b_i+b_j),\qquad 0\le u\le1/21.
```

At the upper endpoint these entries are at most $`r_4(d_i,d_j)`$ by (6) with $`d_i,d_j`$ the neighbor degrees. The matrices are uniformly positive definite. For a vector $x$, put $`s=\sum_i x_i`$ and $`q=\sum_i b_ix_i`$. The quadratic form is at least

```math
 (1/3-2u)\|x\|^2+(2/3)s^2+2usq
 \ge (1/3-2u-6u^2)\|x\|^2
```

by completing the square. Therefore subtracting a sufficiently large constant times $R^{-2}$ from all off-diagonals at $u=1/21$ still gives a positive definite matrix for large $R$. Its entries bound the actual neighbor correlations from below, and (8) changes the comparison value by $O(R^{-2})$.

For clarity, the conditional correlation in (8) along this path is at most $1/2$. Put $z=M_{ij}(u)$, $`q_k=z/2+1/3+ub_k`$, $`q_l=z/2+1/3+ub_l`$. These are the averages of the correlations with $i,j$. The two half-differences are equal to $`\delta=u(b_i-b_j)/2`$. Diagonalizing the $i,j$ block gives conditional covariance and variance

```math
 c=M_{kl}-\frac{2q_k q_l}{1+z}-\frac{2\delta^2}{1-z},
 \qquad v_k=1-\frac{2q_k^2}{1+z}-\frac{2\delta^2}{1-z}
```

and similarly for $v_l$. Since $2(z/2+1/3)^2/(1+z)$ increases from $8/15$ for $z\ge2/3$,

```math
 c\le 2/3+2/21-8/15 < 1/3-2/21.
```

Also

```math
 v_k-c=1/3-2ub_k+u(b_k-b_l)(1-2q_k/(1+z))\ge1/3-2u,
```

because the parenthesis lies in $[0,1]$. The same holds for $l$, so if $`c>0`$ both variances exceed $2c$. This proves the claimed correlation bound in all cases.

Consequently the conditional disagreement probability is at least $1/3$. Each derivative in (8) is at most $-1/(2\pi\sqrt5)$ since $z\ge2/3$. The sum of the six slopes $`b_i+b_j`$ is $3m$. The decrease over the path is at least $`m/(14\pi\sqrt5)>0.01m`$ for $`m>0`$. Together with the comparison above this finishes (7).

## 4. Resolving simultaneous changes

Fix $R$. For a graph $G$ let $F_R(G)$ be the minimum expected cost over laws with fair individual signs and pairwise independence at distances greater than $D=2R+2$. This minimum exists on the finite probability simplex with closed constraints, and independent signs are feasible. Define the nonnegative finite quantity

```math
 \Delta=\max\left(0,\sup_{G\ne\varnothing}
 \frac{F_R(G)-c_3N_3-CN_4}{|V(G)|}\right)
```

over the graphs of the lemma. We show $\Delta=O(R^{-2})$.

Given the first signs $s$, call a vertex eligible if $`k_v>d_v/2`$, and let $A$ be the eligible vertices. Take the graph $J$ on $A$ containing just the edges whose endpoints have different first signs. The degree in $J$ is at most $k_v$. Prescribe degree $`p_v=\max(3,k_v)`$ for this vertex. Take two disjoint copies of $J$ and join corresponding vertices with $`p_v-\deg_J v`$ parallel edges. This gives a graph of the allowed degrees. Any path in the doubled graph projects to a walk in $J$ after omitting the new edges. Its length can only decrease, so vertices far apart in $G$ remain far apart in either copy. From a minimizing law on the doubled graph, restrict to a uniformly chosen copy. The conditional law on $J$ is fair and pairwise independent at distances greater than $D$ in $G$, and its expected cost is at most

```math
 \sum_{v\in A} c_{p_v}+\Delta |A|,\qquad c_4=C.
 \tag{9}
```

This follows by dropping the new edges and dividing by two. If $A$ is empty nothing needs to be sampled.

Replace all signs in $A$ by this second signing. The result satisfies the original independence conditions. In fact the conditional mean at $v$ given $s$ is $`s_v{\bf1}_{v\notin A}`$. This is an odd function under global sign reversal, determined by Gaussian variables at distance at most $R+1$ from $v$. Two such means at distance greater than $D$ are independent with mean zero. For those pairs the conditional expectation of the product is the product of the conditional means, by the second law if both are eligible. Hence the unconditional signs are fair and uncorrelated, which gives pairwise independence for these binary variables.

A loop already accounts for two noncrossing incidences, so a vertex of degree at most four with a loop is never eligible. For each eligible vertex, replacing only its sign by a fair sign would save $`k_v-d_v/2`$ edges in expectation. Adding those savings is exact on edges with just one eligible endpoint. For two eligible endpoints whose first signs coincide, the sum predicts a cost of one on their edge, an upper bound. For two whose signs differ, it predicts cost zero, so we must add the cost on $J$. Thus conditional expected cost is at most

```math
 \mathrm{cut}(s)-\sum_{v\in A}(k_v-d_v/2)
 +\sum_{v\in A}c_{p_v}+\Delta |A|.
```

Use $c_3\le C/2$ and set $`\lambda_3=2c_3`$, $\lambda_4=C/2$. Each $`c_{p_v}\le\lambda_{d_v}(k_v-d_v/2)`$, by checking $k_v=2,3$ in degree three and $3,4$ in degree four. After averaging, the contribution per vertex apart from the $\Delta$ term is bounded by

```math
 \lambda_{d_v} B_v+(1-\lambda_{d_v})H_v.
 \tag{10}
```

For degree four the constant term in (7) combined this way is $C$, by its definition. The decrease per cubic neighbor is at least $`0.01+0.0046 C/2>0.0106`$. For degree three, at $m=0,1,2,3$, the upper bounds from (7) in (10) are respectively at most

```math
 0.14679,\quad 0.16010,\quad 0.17320,\quad 0.18609
```

up to $O(R^{-2})$. Each is at most $0.155+0.0106m$ before that error. The terms with $0.0106$ cancel on summing over all edges of mixed degree. Finally $\Pr(v\in A)\le B_v\le 1/3+O(R^{-2})\le1/2$ for large $R$, since $k_v\ge2$ on eligibility. We have proved $\Delta\le O(R^{-2})+\Delta/2$, as required.

For the pure cubic statement take the supremum only over cubic graphs. The doubled graph stays cubic, and (10) is bounded by $`2c_3(0.16227)+(1-2c_3)0.13983+O(R^{-2})`$. Equating the constant part to $c_3$ gives the stated smaller value. This proves the lemma.

## 5. From expected cost to gate count

Give each data leg the sign of its vertex in (4) and let $S$ be the positive legs. Take $R=\lfloor(\log_3 n)/8\rfloor$. Then $f_S(t)$ is half the sum of the signs of the first $2t$ legs in the paired order. It has mean zero. Each leg has at most $O(3^{2R+2})$ possibly correlated partners, since a degree-four ball of radius $D$ has at most $1+4\sum_{j=0}^{D-1}3^j$ vertices and each vertex has at most eight legs. Thus

```math
 \mathbb E[f_S(t)^2]=O(n^{5/4}).
```

On a grid of $O(n^{1/4})$ integer times spaced by at most $\lceil n^{3/4}\rceil$, the expected maximum absolute value is at most the square root of the sum of these second moments, hence $O(n^{3/4})$. Between grid points the step size is at most one, so the expected range over all times is $O(n^{3/4})$.

Apply (2) to every signing and take expectations. Equations (4) and (5) imply

```math
 n-O(n^{3/4})\le \mathbb E[\mathrm{cut}]
 \le \big(C+O(1/\log^2 n)\big)(g_0-n-a),
```

since $`c_3<C/2`$ and $`N_3+N_4\le 2(g_0-n-a)`$. Dividing gives (1) without any prior upper bound on $g_0$ or $a$. With only gates of operator Schmidt rank at most two, split all gates as in Section 1. The same argument uses $2c_3$ for the pure cubic case in place of $C$, giving $`1+1/(2c_3)>4.415`$.

The mechanism is an edge count for binary tensor networks. In particular it cannot by itself separate all linear gate counts. [Dong and Fan, Appendix D](https://arxiv.org/abs/2612.20597v1) exhibit linear-size circuits satisfying even maximal flattening rank lower inequalities. Additional properties of the transform would be needed to exclude those topologies by this approach.

### An explicit bound at finite widths

The following complementary estimate avoids the asymptotic error constant. For any $n\ge3$ and integer $L\ge3$, put $b=3(L-1)$ and write $2n=qb+r$ with $`0\le r<b`$. Then

```math
 g\ \ge\ a+\left\lceil 3n-1-\lfloor 2n/L\rfloor-2D(q,b,r)\right\rceil,
 \qquad
 D(q,b,r)=2^{-q}\sum_{j=0}^q\binom qj\,|b(2j-q)+r|.
 \tag{F}
```

For example $(n,L)=(128,5),(1024,10),(4096,16)$ give $g-a\ge244,2493,10808$ respectively. Choosing $L$ of order $n^{1/3}$ gives $g-a\ge3n-O(n^{2/3})$ since $D\le\sqrt{2nb}$.

Use the unsplit gate graph from (3), before contractions. Root a spanning tree at a leaf. There are at least two vertices since $n\ge3$. Process the tree upward, closing a group whenever the open subtree has at least $L$ data legs, and closing the remaining root group at the end. A closed group is detached from its parent. There are at most $1+\lfloor2n/L\rfloor$ groups. A nonroot vertex with $h$ tree children has at most $3-h$ legs of its own, since the parent edge and each child edge use one port. Its group at processing has at most $3-h+h(L-1)\le b$ legs. The root has at most $3+(L-1)\le b$. Thus each connected group contains at most $b$ legs.

Assign the groups independent fair signs. With $p$ groups the expected cut is at most $(E-V+p)/2$, since at least $V-p$ tree edges are internal to groups. Write $w_j$ for the numbers of legs per group. The expected range of $f_S$ is at most

```math
 \mathbb E\left|\sum_j w_j\epsilon_j\right|,
```

where the $\epsilon_j$ are the group signs. Indeed, independently choose one uniformly random leg from each nonempty group and put that group's entire signed weight at that position. Conditional on the signs the resulting partial sums at paired boundaries have means $2f_S(t)$. The range is convex. Conditional instead on the chosen positions, the weighted increments in position order are independent and symmetric. For their partial sums starting at zero, the probability of ever reaching $`x>0`$ is at most twice the probability of finishing at or above $x$, since after the first such hit the remaining sum is nonnegative with probability at least half. Integrating gives expected maximum at most the expected absolute final sum. Negating the signs gives the same bound for the negative minimum. The factor two cancels upon passing to $f_S$.

The displayed expectation is convex in the weights. Transferring weight between any two entries strictly between $0$ and $b$ until one reaches an endpoint can be done without decreasing the expectation, by taking the better endpoint of the transfer interval. Repetition leaves $q$ weights $b$, at most one residual weight $r$, and zeros. Symmetry gives exactly $D(q,b,r)$ at those weights. Its second-moment bound is $\sqrt{qb^2+r^2}\le\sqrt{2nb}$. Combining (2) and (3) with the expected cut bound proves (F).

## 6. Proof of the Fourier rank formula

Here are details of the binary specialization used in (2). Let $\zeta=\exp(2\pi i/2^n)$. In the kernel $\zeta^{xy}$ the interaction graph has edges $`X_iY_j`$ exactly for $i\le j$, with factor $`\zeta^{2^{i+n-1-j}x_i y_j}`$. Factors internal to one side of a cut are invertible diagonal row or column scalings. After stripping them, the flattening is a tensor product, up to permutations, of the two crossing kernels from inputs on one side to outputs on the other.

For either crossing kernel the rank is at most $2^k$ for any vertex cover of size $k$ of its interactions. Sum over fixed values of the cover bits, using indicator factors for those assignments. Each remaining summand is separable between rows and columns. A matching of size $k$ also gives a rank lower bound of $2^k$, proved below by retaining just the matched digits and setting the others to zero.

To count a maximum matching, let $P$ be the positions of the inputs in $S$, and $Q$ the positions of outputs outside $S$. Scan positions increasingly, putting each available input into a pool before servicing the output at that position, if any. Match whenever the pool is nonempty. The total number of missed outputs is the largest excess of outputs over inputs in any prefix, including the empty prefix. Indeed a miss occurs exactly when this excess reaches a new positive record. No matching can avoid that deficit. The matching size is therefore $`|Q|+\min_t f_S(t)`$. A cover of this size consists of inputs before a minimizing $t$ and outputs at or after $t$. For the reverse kernel the result is $`n-|Q|-\max_t f_S(t)`$. Multiplying the ranks proves the formula once the matching lower bound is established.

### Matched square matrices

Use ordinary bit weights on both sides. For two sets $U,V$ of $m$ distinct powers of two below $2^n$, let $A$ have entries $\zeta^{xy}$ indexed by the subset sums $x$ of $U$ and $y$ of $V$. Suppose the weights can be paired with every product less than $2^n$. We may pair the smallest $u$ of $U$ with the largest $T$ of $V$, since swapping partners to do this preserves the inequalities. We show $A$ is invertible, with an auxiliary divisibility property.

Work in $\mathbb Z[\zeta]$ localized at the ideal generated by $\pi_0=1-\zeta$, allowing denominators nonzero modulo that ideal. The residue field is $\mathbb F_2$. Indeed the minimal polynomial $X^{2^{n-1}}+1$ becomes Eisenstein at two after translating by one (the intermediate binomial coefficients are even and the constant is two), and setting $X=1$ in the quotient gives reduction modulo two. For a positive power-of-two weight $`b<2^n`$ including $b=1$, $1-\zeta^b$ is $\pi_0^b$ times a unit. To see this, factor $1-X^b$ over the $b$-th roots and set $X=\zeta$. Each factor is $1-\zeta^{1+j2^n/b}$, which divided by $1-\zeta$ reduces to one because its exponent is odd. A power of two at least $2^n$ gives zero instead. Divisibility below is entrywise in this local ring. Any square matrix reducing to an invertible matrix has an inverse in the ring by the adjugate formula.

For every power of two $`L>T`$ prove simultaneously that

```math
 A^{-1}\mathrm{diag}_x(\zeta^{Lx})A-I
 \quad\text{is divisible by }\pi_0^{u(L-T)}.
 \tag{11}
```

With no digits the matrix is $[1]$ and the difference is zero. Otherwise let $W$ be the smaller Fourier matrix after removing $u,T$. Denote the conjugated diagonal for $W$ with exponent multiplier $L$ by $D_L$. Use the low row-weight bit and high column-weight bit as block indices, and put $E=\mathrm{diag}_y(\zeta^{uy})$ for the remaining column sums, $z=\zeta^{uT}$. Then

```math
 M=\mathrm{diag}(W^{-1},W^{-1})A
 =\begin{pmatrix} I&D_T\\ E&zD_T E\end{pmatrix}.
```

By induction $D_T-I$ is divisible by $\pi_0^{uT}$ since the new smallest row weight is at least $2u$ and the largest column weight at most $T/2$. Multiply on the left by

```math
 P=\begin{pmatrix}I&0\\-E/(z-1)&I/(z-1)\end{pmatrix}.
```

The lower right block of $PM$ is $`D_T E+(D_T E-E D_T)/(z-1)`$. In the commutator the off-diagonal entries acquire an extra factor of $\pi_0$ from the difference of diagonal entries of $E$, and its diagonal is zero. Since $z-1$ is a unit times $\pi_0^{uT}$, the block reduces to $I$. The lower left block vanishes. Thus $B=PM$ and its inverse are integral here, proving invertibility of $A$ over the field.

For $`L>T`$, with $s=\zeta^{Lu}$ the conjugation in (11) before subtracting $I$ equals

```math
 B^{-1}P\mathrm{diag}(D_L,sD_L)P^{-1}B .
```

The middle block diagonal matrix differs from identity by entries divisible by $\pi_0^{uL}$, since $s-1$ has this divisibility and $2u(L-T/2)\ge uL$ in the induction hypothesis. The inverse of $P$ is integral and $P$ loses at most $uT$ powers. This proves (11), completing the induction and the rank proof.

## 7. Numerical certificate and reproducibility

The inequalities used above require only coarse bounds except for the integral defining $H$. They can all be checked with rationals. For the integrand $A(t)B(t)$ take $A=\arccos(t/(1+2t))$ and $B=(1-t^2)^{-1/2}$. On $[0,2/3]$ the respective bounds for absolute values of orders zero through two are $(2,2,6)$ and $(2,2,9)$. These follow by differentiation, using $t/(1+2t)\le2/7$, its first two derivatives bounded in magnitude by $1,4$, and $B''=(1+2t^2)(1-t^2)^{-5/2}$. Thus the product has second derivative bounded by $40$. The midpoint rule with $M=2048$ intervals has error at most $40(2/3)^3/(24M^2)$, by integrating the quadratic Taylor remainder on each interval.

For $0\le x\le1/2$, sum the series for $\arcsin x$ beginning with $x$, with consecutive term ratio $x^2(2j+1)^2/((2j+2)(2j+3))$ starting at $j=0$. The tail is bounded by the next term divided by $1-x^2$. Use $\pi=6\arcsin(1/2)$ and $\arccos z=2\arcsin\sqrt{(1-z)/2}$ for the correlations. Inside the integral use $\arccos z=\pi/2-\arcsin z$. The accompanying Python certificate uses integer square roots and outward rational bounds. It gives

```math
 0.3186602 < H < 0.3186604,\qquad
 0.321015 < C < 0.321016.
```


Run `python3 -I -B -S -W error verify_all.py` from the delivery directory. The verifier also checks the full unnormalized Fourier tensors over $\mathbb F_{257}$ for $n=1,\ldots,5$, all leg cuts, the walk correlation bounds at radii 3, 8 and 15 and the simultaneous-change inequality on four sample multigraphs, and the finite differences used in (8). The walk tests propagate probabilities directly on directed edges, using separate incidences for loops and parallel edges. The field tests use a root of exact order $2^n$ and are finite cross-checks. Section 6 proves the complex rank statement for every $n$. Two deliberately false claims must be rejected. The captured standard output is in `verification_output.txt`.
