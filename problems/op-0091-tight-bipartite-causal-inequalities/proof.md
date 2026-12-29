# Violating bipartite causal facets with a weak return signal

**Partial result for Proposal #13863.**

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## 1. Results

Use the scenario, causal polytope and Choi convention of the proposal. A facet here is nontrivial when some normalized nonnegative table violates it. A setting can have just one outcome.

**Theorem.** Every nontrivial facet admits a strict process-matrix violation in each of the following cases.

1. Both parties have at most two outcomes per setting, with arbitrarily many settings.
2. One party has at most two settings, with arbitrary outcome counts on both sides.
3. One party has at most one active setting, with arbitrarily many other settings and arbitrary outcome counts on both sides.
4. Some deterministic strategy with outputs $a=f(x), b=g(y)$ saturates the facet.

In case 1 one can also split any outcome into copies with identical coefficient profiles, and add arbitrary settings ignored by the inequality. In case 3 "active" can be defined using the coefficients alone, as in Section 2. These cases overlap. All use **qubits on each of the four wires**, rational process matrices and rational instruments. The proof of case 1 has a finite step with 27 records, checked in `verify_all.py`. Sections 2 and 3 give a general facet test and a sufficient violation criterion for any finite scenario. Section 7 proves a limitation of the criterion.

The binary facet counts from the proof are as follows. The relabellings in the last column are independent permutations of settings and independent output flips at each setting, without exchanging parties.

| Settings, all binary | Nontrivial labelled facets | Orbits |
|---|---:|---:|
| $2\times 2$ | 32 | 2 |
| $2\times 3$ | 600 | 6 |
| $3\times 3$ | 46,932 | 41 |

## 2. A normal form and an exact facet test

Turn a score into a loss by subtracting each coefficient from its block maximum. Write $L_{xy}(a,b)$ for this loss and $S$ for the sum of block maxima minus the proposed score bound. The inequality is
\[
  \sum_{xy}\mathbb E_{xy} L_{xy}\ \ge S.
\]
Each block has minimum zero. Nontriviality means $S>0$. Define
\[
 r_{xy}(a)=\min_b L_{xy}(a,b),\qquad
 c_{xy}(b)=\min_a L_{xy}(a,b).
\]
Call a setting active on Alice's side if some $r_{xy}(a)>0$, and likewise on Bob's side using $c$. A physically silent setting is inactive.

The two ordered minima are
\[
 S_A=\sum_x\min_a\sum_y r_{xy}(a),\qquad
 S_B=\sum_y\min_b\sum_x c_{xy}(b).
\]
Indeed in the first order Alice chooses $a$ at each $x$ and Bob can minimize separately in each block, and conversely. All ordered behaviours are mixtures of deterministic ones, by sampling the first party's answers and then the conditional replies. The causal polytope spans the whole normalized affine space of dimension $d=\sum_{xy}(m_x n_y-1)$. In one order we can change just the reply in any single block for a fixed first answer. In the other order we can do the same along the other coordinate. These differences span every block's zero-sum subspace.

**Facet test.** For $S>0$ the following conditions are necessary and sufficient.

* Every loss entry is $\max(r_{xy}(a),c_{xy}(b))$.
* For every $a,b$ the sums below have the indicated common values
\[
  \sum_y r_{xy}(a)=s_x,\quad \sum_x c_{xy}(b)=t_y,\quad
  \sum_x s_x=\sum_y t_y=S.                                      \tag{1}
\]
* The real linear system below has solution space of dimension one. Give each positive row minimum and each positive column minimum a variable, keeping all zeros fixed. Identify variables on opposite sides of the same block whenever the corresponding positive minima are equal. Impose the equal-sum equations (1) with the common total free. There is **no** automatic identification between two equal entries on the same side.

**Proof.** Every cell must occur with positive probability on the saturating face. Otherwise that face lies on a positivity hyperplane, which by full dimension and the facet assumption would make the inequality trivial. Cells fixed at one are automatic. A saturating deterministic strategy in the first order uses only row minima, and one in the other order uses only column minima. Thus every entry equals at least one of its two minima, giving the maximum formula.

Both orders must attain $S$. If only the first did, every cell would be a row minimum, so all column minima would be zero and $S_B=0$. The other case is symmetric. For any positive row minimum, pick a column with column minimum zero. This cell can occur at equality only in the first order. The row answer must therefore minimize the row sum for its setting. Every answer with any positive row minimum has this property, and an all-zero answer already minimizes. This proves (1) on both sides.

For sufficiency and the dimension assertion, consider all linear functionals constant on the saturating face, modulo block constants. Conditions one and two ensure validity and allow every first answer in either order. Varying one minimizing reply shows that such a functional has a common value $R_{xy}(a)$ on each row's minimizing cells, and a common value $C_{xy}(b)$ on each column's minimizing cells. All zero rows and zero columns in a block meet in a rectangle of zeros. Subtract its common functional value in that block. The remaining values agree at all ties and cover all cells. Varying the first answer and comparing orders gives exactly the homogeneous equations above. Conversely any solution defines a functional by taking the variable of the **original** larger minimum in each cell, with ties consistent. It is constant at equality, and the map is injective since every minimum is attained. Hence the dimension of this solution space equals the codimension of the face. This proves the test. $\square$

Two useful consequences follow.

* Splitting outcomes into copies with equal coefficients and adding ignored settings preserve nontrivial facets. An untied positive minimum requires care when copying an answer. If there are two untied positive minima for that answer, increasing one and decreasing the other already gives an independent solution of the old system. Thus at most one is untied. The new variables at ties are determined, and equality of sums determines the remaining one. Conversely a solution of the old system extends by copying. Ignored blocks add only zeros. Instruments can give zero Choi matrices to unused copies. The reverse reduction for identical profiles works by restriction and copying. A lifted integral loss keeps its original bound.
* More generally, for a fixed answer there is at most one positive minimum untied to any opposite minimum. The two-entry variation just described has total zero, so cannot be proportional to the original solution with $S>0$.

## 3. A two-message criterion and exact quantum implementation

Orient the parties so Alice sends a forward bit. Choose a target $(u,v)$. For each $x\ne u$ choose one pair $(a,i)$ of an answer and a bit. At $u$ choose two such pairs $(a_0,i_0),(a_1,i_1)$ with
\[
 \Delta=r_{uv}(a_1)-r_{uv}(a_0)>0.
\]
The bits may coincide. Bob has answers $b_y(i)$, with $b_v(0)=b_v(1)=b_*$. Require for **every** chosen pair and every $y$ that
\[
             c_{xy}(b_y(i))\le r_{xy}(a).                         \tag{2}
\]
Thus with a perfect forward bit all losses equal their row minima. This test is sufficient in either orientation.

Write $K=\sum_{xy}\max_{ab} L_{xy}(a,b)$. Choose an integer $D>K/\Delta$, for example $D=K+1$ after scaling the losses to integers. Such scaling is possible by the one-dimensional rational system. In wire order $A_I,A_O,B_I,B_O$ take
\[
 W=\tfrac14\left[I^{\otimes4}+p\, IZZI+q\, ZIXZ\right],
 \quad p=\frac{D^2-1}{D^2+1},\quad q=\frac{2D}{D^2+1}.
                                                                    \tag{3}
\]
Here strings are tensor products of Pauli operators and identities. This is the asymmetric Oreshkov–Costa–Brukner form. The two nonidentity strings anticommute and square to identity, and $p^2+q^2=1$. Thus $W$ is positive semidefinite with trace four. Each term involving one output also involves the other party's input, and neither involves both outputs. This gives the three trace-and-replace identities directly.

Alice measures $Z$ and gets $j\in\{0,1\}$, with eigenvalue $(-1)^j$. At $u$ she uses pair $j$, elsewhere her one fixed pair. She sends the computational basis state of the chosen bit. Bob at $y\ne v$ measures $Z$, answers $b_y(k)$ on result $k$, and sends $|0\rangle$. At $v$ he measures $X$, answers $b_*$ and sends $|k\rangle$. Explicitly each raw Choi operator is
\[
 \frac{I+(-1)^j P}{2}\otimes |i\rangle\langle i|
\]
for measurement $P$ and prepared bit $i$, summed over raw results with the same reported label. All operators are real, positive and sum to a trace-preserving map for each setting.

At $y\ne v$ the joint raw probability is $(1+p(-1)^{i_j+k})/4$. Thus Alice is uniform and the forward error probability is $1/(D^2+1)$. At $v$ the probability is $(1+q(-1)^j)/4$. Compared to uniform choice of Alice's pair and perfect decoding, whose total loss is $S$ by (1) and (2), the target saves $q\Delta/2$. Other blocks at $v$ are unchanged. The total extra loss from forward errors is at most $K/(D^2+1)$. Consequently
\[
       S-\sum_{xy}\mathbb E_{xy} L_{xy}
            \ \ge\ \frac{D\Delta-K}{D^2+1}>0.                      \tag{4}
\]
This is a constructive strict gap. All choices come from finite searches over classical labels, followed by (3).

## 4. Arbitrary outcome counts

### 4.1 Two settings on one side

Let Alice have settings $0,1$. With only one setting, the opposite order already permits all behaviours. Put $R_{xy}=\max_a r_{xy}(a)$. Call $y$ pinned if for some $b$, both $c_{0y}(b)$ and $c_{1y}(b)$ occur as row minima in their respective blocks, allowing zero.

There is at most one unpinned $y$. At each unpinned $y$, for every $b$ one can choose a positive untied column variable from one of the two blocks. Increasing those variables by one unit increases just $t_y$ by one in the linear system. With two such settings, subtract the two variations to get an independent solution with total zero. This contradicts the facet test.

There must be a pinned $v$ with $R_{0v}+R_{1v}>t_v$. If all settings are pinned, the sum of these differences is strictly positive. Indeed $\sum_y R_{xy}\ge s_x$, strictly for every active $x$ by choosing an answer with a zero in a positive block. If $w$ is unpinned, choose for each $x$ an answer with $r_{xw}=0$. This gives $\sum_{y\ne w} R_{xy}\ge s_x$. Also $t_w>0$, since an all-zero column profile is pinned. Hence the sum over pinned settings alone is again strictly positive.

Use a pinning $b_*$ at $v$. For each $x$ choose an answer with $r_{xv}=c_{xv}(b_*)$. At some $u$ the maximum is larger, so add that maximizing answer as the second choice. Send bit $x$ in all cases. At every other $y$, Bob on bit $x$ chooses a column with $c_{xy}=0$. These choices give (2).

### 4.2 One active setting on one side

Orient the problem so Bob has the single active setting $v$. His other settings have zero column minima. There exists a pair $(u,w)$ with $w\ne v$ and some $r_{uw}>0$. Otherwise choosing a row with zero at $v$ would give $s_x=0$ for every $x$.

Choose a Bob answer $b_0$ at $v$ with $c_{uv}(b_0)=0$. There is at most one setting $z$ with $c_{zv}(b_0)>\max_a r_{zv}(a)$ by the untied-variable consequence in Section 2. If present, take $b_1$ with $c_{zv}(b_1)=0$, otherwise take $b_1=b_0$. These are the two replies at $v$. At every $x\ne u$ Alice can maximize $r_{xv}$ and send an appropriate bit. At $u$ choose two answers minimizing and maximizing $r_{uw}$ and send zero for both. At all inactive Bob settings choose constant replies. Now $(u,w)$ is the target in (2).

### 4.3 A local deterministic saturator

For $a=f(x),b=g(y)$ at equality, blockwise $r_{xy}(f(x))=c_{xy}(g(y))=L_{xy}(f(x),g(y))$ since the sums of both lower bounds equal $S$. There is a block $(u,v)$ where $r_{uv}(f(u))$ can be increased. Otherwise every chosen row is a maximum everywhere, contradicting (1) in an active setting. Use the original strategy on bit zero. Add the higher row at $u$ with bit one. Bob retains $g(v)$ at $v$ and on bit one chooses a zero column for $u$ everywhere else. This proves (2).


## 5. Binary facets as graphs

Allow any number of settings, including silent ones. For each side and block there is at most one positive minimum. Record it by its weight and its **bad answer**, the bit at which it occurs. Inactive settings can use a fixed output.

Construct a multigraph with the active settings as ordinary vertices. Add an auxiliary vertex $H$ only when needed.

* Equal positive minima on the two sides of a block give one joint edge $xy$ with that weight.
* Every other positive minimum gives an edge to $H$, called a spoke. Record the opposite setting as a label on the spoke, even when that setting is inactive. Two unequal positive minima in a block give two spokes.

At an ordinary vertex assign an incidence sign $+1$ for bad answer 0 and $-1$ for bad answer 1. At $H$ give Alice spokes sign $+1$ and Bob spokes sign $-1$. Let $M$ be the signed incidence matrix. Equations (1) are exactly $M w=0$ for the weight vector $w$. Indeed at an ordinary vertex the two totals must coincide, and twice the difference of global totals cancels every joint edge and gives precisely the hub equation. The facet test says $\dim\ker M=1$, with a strictly positive kernel vector. Conversely every such graph with consistent labels gives a facet by the test. In particular joint edges have no duplicates, a side cannot use the same block twice, and opposite spokes in one block must have different weights.

### 5.1 Possible shapes

The graph is connected, since different components would give independent kernel vectors. Each vertex has degree at least two by positivity. With $N$ vertices and $E$ edges we have $N\le E\le N+1$ by degrees and rank. Thus the graph is a cycle, two cycles meeting in a vertex, two disjoint cycles joined by a path, or three internally disjoint paths between two vertices. This follows by following the degree-two chains from the vertices of excess degree, either one vertex of degree four or two of degree three. Cycles of length two are allowed, loops are not.

The last possibility is excluded. Each path transmits a scalar between its ends with a fixed sign ratio, since degree-two incidences are opposite. Two of three ratios must agree. Their columns then support a nonzero kernel vector omitting the third path, contrary to one-dimensionality and strict positivity.

All cycle weights may be normalized to one, and the connecting path, if nonempty, has weight two on every edge. To see this, weight is constant along every degree-two chain. On a cycle with a junction, the two incidences there must have the same sign or the cycle alone supports a kernel vector. At a shared junction the two doubled weights cancel. At distinct junctions each doubled weight balances the path weight. This also explains why signs can be enumerated without searching over any real parameters.

### 5.2 A sufficient configuration

Orient the parties with Alice as forward sender so that

* Alice has no degree-four vertex and at most one degree-three vertex.
* At most one spoke is a Bob spoke, except when $H$ has degree four, in which case there are two Bob spokes.

Such an orientation exists. With no hub or hub degree two, place a degree-four vertex or two same-party degree-three vertices on Bob's side if present. A degree-two hub has one spoke of each type. With hub degree three there is only one other junction, and we orient by the minority type of spoke. With hub degree four all other vertices have degree two and the four unit spokes split evenly.

Suppose there is a joint edge $uv$ where both ends have degree two, $u$ is not a label of any Bob spoke, and $v$ has no spoke of its own. We show (2).

At $v$, Bob fixes the answer good for $uv$. Elsewhere Bob chooses a uniformly random bijection from the forward bit to his two answers, independently at each active setting. At inactive settings any fixed answer works. Consider these requirements for a selected Alice answer.

* On a joint edge, require Bob's good answer only if Alice's answer is good. When she is bad her row minimum pays the full weight.
* On every Bob spoke with label $x$, require Bob's good answer at that setting for Alice input $x$ regardless of her answer. This stronger requirement works even for two unequal spokes sharing one block.
* An Alice spoke itself imposes no requirement on Bob.

At $u$ take both answers. Each can use its own bit and has at most one further requirement, so both work. Order them with the bad answer second to make $\Delta>0$. There is only one other joint edge at $v$, whose Alice endpoint may be forced to pay its weight by choosing the bad answer. Call that endpoint forced if this choice is needed.

An ordinary degree-two Alice vertex with no Bob spoke label on it can choose its answer to pay one incident edge, paying the forced edge if necessary. At most one remaining request needs a bit. An inactive Alice setting without requests causes no condition. The only exceptional Alice settings are a possible junction and labels of Bob spokes. There are at most two.

If there is just one exceptional setting, choose its answer paying the forced edge if necessary. All remaining requests there concern distinct Bob settings other than $v$, so choose their bijections to satisfy that one setting on bit zero. Ordinary settings still work. If there are two exceptional settings, each is of one of the following types.

1. A degree-three vertex with no extra request. If unforced, pay the two incidences sharing a bad answer, leaving at most one request. If forced, at most two requests remain, compatible with probability at least $1/2$.
2. A setting of degree zero or two with one extra Bob spoke request. If forced, there are again at most two remaining requests. If unforced, use the bit dictated by the spoke. A failure is possible only when both incident edges are joint and both request the opposite bit, since Alice can pay either of them. The three Bob settings are distinct, so failure probability is at most $1/4$.

These are all possibilities because two Bob spokes occur only with no ordinary junction. For two exceptional settings at most one is forced. The union bound gives failure probability at most $1/2+1/4<1$. This proves existence, and enumeration of the bijections gives a deterministic construction. In particular the number of settings need not be bounded in this step.

### 5.3 Bounding the remainder and checking it exactly

In the chosen orientation call an Alice vertex exceptional if it has degree three or labels a Bob spoke. The sum of the degrees of such vertices is at most five, either $3+2$ or at most $2+2$ in the four-spoke case. If the configuration of Section 5.2 is absent, every degree-two Bob vertex without a spoke has both its edges going to exceptional Alice vertices. Hence there are at most two such Bob vertices. The other Bob vertices are junctions or endpoints of Bob spokes.

More precisely, let $j_A,j_B$ be the sums of $\deg-2$ over the respective ordinary vertices, and $k_A,k_B$ their spoke counts. If there are two ordinary Bob junctions, Alice has no junction, so the exceptional Alice degree sum is at most two, allowing at most one degree-two Bob vertex without a spoke. Thus there are at most $2+1+1=4$ Bob vertices in this case. With at most one Bob junction and $k_B\le1$ there are at most $2+1+1=4$ as well. When $k_B=2$ there are no ordinary junctions, so again at most four. If $a,b$ count ordinary vertices,
\[
   2(a-b)=j_B-j_A+k_A-k_B\le 3
\]
by counting joint edges, since $j_B\le2$ and $k_A-k_B\le1$. Thus $a\le5$, and including a possible hub there are **at most ten vertices**. Labels outside the graph are handled separately.

Here is the complete finite step, specified so it can be reproduced independently.

1. For each $2\le N\le10$ generate a cycle and every pair of cycles of lengths $i\ge j\ge2$ joined by a path of length $N+1-i-j\ge0$ (zero means a common vertex). Try no hub and each possible hub. Delete the hub for purposes of two-coloring. Enumerate the proper colorings of the ordinary graph up to global exchange by flipping connected components. Reject duplicate joint edges and unbalanced hub sums.
2. At each ordinary vertex fix its first incidence to be positive by output complementation. Enumerate all remaining signs with zero weighted sum. Require signed incidence rank $E-1$ exactly.
3. Assign spoke labels to any opposite vertex or an extra unused setting of the opposite party. Enumerate coincidences among unused labels by introducing new labels in order of first occurrence. Discard inconsistent blocks as in Section 5. Unused settings can be silent since their reported outcome never matters. Skip any record covered by Section 5.2 in either admissible orientation.
4. For each remaining record try both directions. Loop over targets with positive row weight, constant good replies at the target column, and all bijections elsewhere. At each Alice setting list the pairs satisfying (2) for every Bob setting. Require a nonempty list everywhere and both answers at the target. Check the resulting strict violation also by the raw Choi trace formula.

These loops are implemented by `shapes`, `skeletons`, `attachments`, `blocks`, `easy`, `choice` and `exceptional`. The table gives record counts, including repetitions under isomorphisms.

| Nonzero blocks | Spokes | Records | Verified violations |
|---:|---:|---:|---:|
| 3 | 2 | 3 | 3 |
| 4 | 4 | 5 | 5 |
| 6 | 4 | 4 | 4 |
| 8 | 3 | 13 | 13 |
| 8 | 4 | 2 | 2 |

The smallest actual gap in this table is $15/244$ at the indicated integer scale. There is no inference from numerical optimization. Together with Sections 5.1 and 5.2 this proves case 1 for all sizes.

## 6. Additional checks and examples

For the labelled binary counts in Section 1, use **all** graph shapes up to $m+n+1$ vertices for $m$ and $n$ settings. Include both party orientations, with no skip for Section 5.2. Embed all setting names injectively on their own sides, fill missing blocks with zeros, and apply all independent output flips. Store a block by the two signed bad-answer weights, with zero for an absent test. The primitive weights fix scale, and row and column minima recover that key uniquely. Deduplicating thus counts labelled inequalities exactly. For each orbit representative the verifier independently checks the facet dimension and a strict gap. Added zero blocks do not change the score.

A separate check for the full $2\times3$ set loops over all signed row-weight triples and column-weight pairs with entries in $\{-2,-1,0,1,2\}$ summing to zero, quotiented by individual output complementation. Keep equal positive global totals and primitive scale. Construct the maximum losses and test their saturating dimensions directly, then restore the flips. The resulting set of keys agrees exactly with the graph enumeration. This check uses the weight bound from Section 5.1 but no graph generator.

For a dimension check independent of the graph, the verifier constructs homogeneous rows of deterministic minimizers with a leading one and one cell deleted per block. It checks rank $d$. It suffices to start from one minimizing strategy in each attaining order, vary the first answer at one setting, and for each such choice vary a single minimizing reply at a time. Differences from the baseline for an arbitrary minimizer are sums of first-setting changes and then individual reply changes. This spans the same affine hull as the full list. The ordered and unrestricted optima are also computed directly.

The following extra examples have exact rank and Born checks.

* For $(3,3)\mid(3,2,2)$ use $r_{xy}(a)=[a\ne y]$. At $y=0$ use column vectors $(0,1,2)$ for $x=0$ and $(2,1,0)$ for $x=1$. At each other $y$ use $(x,1-x)$. With the maximum formula this gives $S=4$ and gap $11/164$.
* For $(2,1,1)\mid(3,1)$ use $r_{xy}(a)=[x=0,\ a=y]$ and $c_{xy}(b)=[y=0,\ b=x]$. This gives $S=1$ and gap $7/52$.
* Section 7's cyclic construction with identity permutations and $n=3,k=1$ has $S=3$ and gap $17/202$. For identity permutations $a=-x,\ b=-y$ modulo $n$ makes both tests identical at every block and gives a local saturator for every allowed $n,k$.


## 7. A limitation for general outcomes

Here is a family in which the two-message criterion provably misses some facets in **both** directions. This is an obstruction to the construction only.

Take $n$ settings and $n$ outcomes on both sides indexed by $\mathbb Z_n$. Let $1\le k<n$ be coprime to $n$. At every $x$ choose a permutation $\pi_x$ of the Bob settings and at every $y$ choose a permutation $\sigma_y$ of the Alice settings. Define
\[
 r_{xy}(a)=[(\pi_x(y)-a)\bmod n<k],\qquad
 c_{xy}(b)=[(\sigma_y(x)-b)\bmod n<k],\qquad L=\max(r,c).
\]
The bound is $S=nk$. These are facets. Every block has a single positive variable by ties. For fixed $x$ the sum of the variables in any cyclic window of $k$ consecutive positions in its permutation must be constant. Subtracting consecutive equations equates positions distance $k$ apart. Coprimality makes all positions equal, and the same argument in the other direction leaves just one weight globally. Section 2 applies.

Choose all permutations uniformly and independently. Relax (2) to one Alice answer and one bit per $x$, plus two Bob answers per $y$, without any condition at a target. Fix all these labels and condition on Alice's permutations. There are $n(n-k)$ pairs where the chosen row minimum is zero, all requiring a zero column minimum. For a fixed $y$ let $h_y$ count these requirements. At least $h_y/2$ use the same bit. The corresponding fixed Bob answer has a uniformly random set of $n-k$ zero positions under $\sigma_y$. The probability it contains $m$ prescribed positions is at most $((n-k)/n)^m$ by sampling without replacement. Independence across $y$ gives an upper bound $((n-k)/n)^{n(n-k)/2}$ for these fixed labels. There are at most $n^{3n}2^n$ choices. Including both orientations gives
\[
  \Pr(\text{some relaxed cover})\le
  2 n^{3n}2^n \left(\frac{n-k}{n}\right)^{n(n-k)/2}.
\]
For $n=101,k=50$ this is strictly below one, as checked by squaring and clearing integer denominators. Thus some tight inequalities lack even the relaxed cover. General instruments and process matrices need not implement such a cover. **Whether every tight inequality admits a quantum violation remains unresolved here.**

## 8. Context and verification scope

The definitions and problem are those of Physics Commons Proposal #13863. The binary two-setting benchmark and earlier qubit examples are discussed by [Branciard et al.](https://arxiv.org/abs/1508.01704). The process family in (3) uses the two Pauli terms of [Oreshkov, Costa and Brukner](https://arxiv.org/abs/1105.4464). For the single-trigger bounds and the question about tight inequalities see [Liu and Chiribella](https://arxiv.org/abs/2403.02749). The arguments above use no semidefinite upper bound or numerical solver.

The companion verifier uses only standard-library integer and rational arithmetic. It checks the finite remainder, the labelled counts, homogeneous ranks, the individual trace-and-replace equalities, positivity by symmetric elimination, instrument normalization, exact Born tables, example scores and the integer union bound. The arbitrary-size arguments are mathematical proofs in this document. The script is not a formalization of those proofs.

