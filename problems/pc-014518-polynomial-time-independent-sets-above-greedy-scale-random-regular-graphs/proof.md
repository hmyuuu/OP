# A one-switch obstruction to large independent sets in random regular hypergraphs

**PC-14518 · Partial Result**

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## 1. Results

Write $k=r+1$, $L=(\log d)/r$, $g=(L/d)^{1/r}$. Logs are natural. Fix $r\ge 2$ and $0<\varepsilon<1$. Take $d$ sufficiently large depending on these, then $n$ sufficiently large depending also on $d$, with $k\mid nd$. All constants in bounds may depend on $r,d,\varepsilon$. The input $H$ is uniform among simple $d$-regular $k$-graphs on $[n]$. Every assertion also holds if we additionally condition on linearity (distinct edges meet in at most one vertex), and the proofs work for $r=1$ as well.

A **switch** selects two incidences independently and uniformly with replacement, swaps their vertex ends, and stays put on violating the ensemble constraints. Write $H'$ for its result. Use the uniform law for $H$ throughout.

**Theorem 1 (one-switch bound).** Give each input any finitely supported law for a mark $z\in[0,1]^n$. For each switch couple the two mark laws in any way, using the transposed coupling for the reverse switch and identical marks on a stay. Put
$$
 \Delta=\|z-z'\|_1/n,\quad \tau=(1+\varepsilon)g,\quad
 a=\varepsilon/8,\qquad \rho=ag/8 .
$$
Let $p$ be the probability that there is an independent $I$ in $H$ with $|I|\ge \tau n$ and $\|z-\mathbf{1}_I\|_1\le \rho n/2$. Then for each fixed $q>0$,
$$
 p\ \le\ C_q\,\mathbb E\Delta^q + C e^{-c n}.                 \tag{1}
$$
If $\mathbb E[\Delta\mid H,z]\le B/n$ uniformly, then
$$
 p\ \le\ C\exp[-c n/(1+B)].                                  \tag{2}
$$
Here and below $c,C$ denote positive constants that can change between displays. The constants in (1) and (2) are uniform over mark laws, couplings and $B\ge0$, which may vary with $n$. It suffices in (2) to have the conditional bound on the finer states used in the proof. The theorem applies in particular to deterministic maps. One may fix an arbitrary independent random seed, use a deterministic map for both inputs and then average (1), or (2) with uniform $B$.

For actual set outputs one can couple the **entire output distributions** to minimize expected symmetric difference. Thus any algorithm succeeding with probability bounded below has expected optimal transport cost $\Omega(n)$ under one switch, with cost measured in changed memberships. This conclusion allows unrestricted computation. Its hypothesis on success is essential.

**Corollary 2 (low algebraic degree).** Use real polynomials of degree at most $D$ in the edge indicators, with coefficients allowed to depend on an independent seed. Degree is algebraic degree, independent of evaluation time. All norm and boundedness assumptions concern only the specified input ensemble.

1. For scores $f\in\mathbb R^n$ with $\mathbb E\|f\|_2^2\le \Gamma n$, let $z_i$ be a fixed $K$-Lipschitz function of $f_i$ into $[0,1]$. Then
   $$
     p\le C K^2\Gamma D/n+C e^{-c n}.
   $$
   In particular the usual low-degree rounding rule is covered. Take vertices with $f_i\ge1$, delete those in fully selected edges, and count as errors both deleted vertices and scores strictly between $1/2$ and $1$. If the remaining set reaches $\tau n$ with at most $\rho n/2$ errors, clipping $2f_i-1$ into $[0,1]$ witnesses the event for $p$.
2. For scores themselves in $[0,1]$ on all inputs of the ensemble, taking $z=f$ gives also $p\le C\exp[-c n/(1+D^2)]$. This includes exact Boolean output polynomials.
3. For $z_i=\mathbf{1}_{\{f_i\ge0\}}$, with arbitrary magnitudes and no margin, $p\le C D/\sqrt n+C e^{-c n}$. This assertion uses the external Boolean-cube sensitivity theorem specified in Section 7. The other assertions are independent of it.

In particular, normalized scores with bounded $\Gamma,K$ and $D=o(n)$ have **vanishing success probability**. Thresholds of degree $o(\sqrt n)$ have the same obstruction under the cited sensitivity theorem. Even a small fraction of arbitrary edits to the tentative answer is allowed as in Theorem 1.

**Corollary 3 (local rules and sharpness).** Suppose each membership is a function of a radius-$R$ neighborhood in the vertex adjacency graph with the induced hyperedges, vertex identities and input-independent randomness. With $M=d(k-1)$ the probability of success is at most $C\exp[-c n/M^R]$ for $M\ge 2$. For every $\varepsilon$ as above, a constant-radius rule, also representable by Boolean polynomials of degree bounded independently of $n$, produces an independent set of size at least $(1-\varepsilon)gn$ with probability tending to one. This gives the same leading threshold in all the classes just described.

**Corollary 4 (adaptive access).** Allow arbitrary preprocessing into $b_0$ bits of input-dependent advice. Given the advice, each output bit may separately query the entire incident edge lists of up to $t$ adaptively chosen vertices anywhere in the input. No other input-dependent information is shared between these computations. Input-independent randomness can be shared freely. Then
$$
 p\le C\,2^{b_0}\exp[-c n/(1+t)].
$$
In particular, with no advice, every $t=o(n)$ gives vanishing success. With advice, success bounded below requires $(b_0+1)(t+1)=\Omega(n)$.

The main issue is to pass from a forbidden pattern along correlated configurations to a bound even for algorithms successful only occasionally. We prove that every collection of sufficiently good marked states has appreciable probability of leaving the collection or making a large jump, down to exponentially small masses. We then apply this to a sequence of decreasing quality requirements. A separate decomposition into independent switches on the simple input space translates the result to algebraic degree.

## 2. Configurations and proposals

Use $N=nd$ distinguishable stubs ($d$ per vertex), $m=N/k$ labelled blocks of $k$ ordered slots, and a uniform bijection from slots to stubs. A set is independent even in a defective configuration if no block has all its vertex labels in the set. Write $\mathcal S$ for the configurations in the desired ensemble. Each allowed hypergraph has $(d!)^n m!(k!)^m$ presentations.

We first show that $\Pr(\mathcal S)$ is bounded below for fixed $k,d$. In the bipartite incidence multigraph count cycles of lengths 2 and 4, using individual matched pairs as edges. A parallel pair is a 2-cycle. Absence of both kinds guarantees even the linear ensemble. For $j=1,2$ the mean count for length $2j$ is
$$
 \frac{(n)_j(m)_j [d(d-1)k(k-1)]^j}{2j(N)_{2j}}
 \longrightarrow \lambda_j=\frac{[(d-1)(k-1)]^j}{2j}
$$
with falling factorials. Choose alternating vertices and blocks, then ordered distinct incident places at each, dividing out starting side-preserving rotations and reversal (for a parallel pair the two orders). For fixed $t$, the $t$-th factorial moment of the total tends to $(\lambda_1+\lambda_2)^t$. Vertex-disjoint choices give this by the same count with successive exclusions of $O_t(1)$ vertices and places. Any consistent overlap pattern with $v$ total nodes on both sides and $e$ distinct matched pairs contributes $O(n^{v-e})$. An overlapping component contains two distinct cycles and has more edges than nodes, and every component has at least as many edges as nodes. There are finitely many patterns. Inconsistent matches have probability zero. The alternating inclusion-exclusion bounds, first for fixed truncation and then with truncation increasing, give probability tending to $\exp[-\lambda_1-\lambda_2]$ for zero cycles of these lengths.

The unrestricted walk swaps the stubs at two independent uniform slots. Its proposals are independent of the initial bijection. From any allowed configuration the probability of an invalid proposal is $O(1/n)$ uniformly. In the graph of blocks meeting in a vertex, maximum degree is at most $k(d-1)$. Two blocks at distance greater than two can trade one end without a repeated vertex or a new multiple intersection with a third block. Indeed no third block meets both originals, and the modified pair stays disjoint. Only boundedly many choices of the second block per first block remain. Rejecting invalid proposals gives the switch of Theorem 1 and preserves the uniform conditional law by symmetry.

## 3. A forbidden pattern uniform over slot rearrangements

Define
$$
 b=1+\varepsilon/2,\quad s=\lceil bgn\rceil,\quad
 u=(b-a)^{k-1}-1>0,\quad
 h=2+\left\lceil\frac{b+1}{a u}\right\rceil .
$$
Take any $h$ deterministic partitions of the $N$ slots into $k$-blocks. Use the **same** uniform assignment of stubs for every partition. With probability at least $1-e^{-c n}$ there are no $S_1,\ldots,S_h$, each independent in its corresponding partition and of size $s$, satisfying, for $2\le i\le h$,
$$
 U_{i-1}=\bigcup_{j<i}S_j,\qquad
 x_i=|S_i\setminus U_{i-1}|/(gn)\in[a,2a].                    \tag{3}
$$
The constant is uniform in the partitions, even with coincident blocks.

For a fixed tuple, record the $h$ membership bits of each vertex. First give slots independent marks with the empirical law of these bit vectors on the $n$ vertices. Conditioning on exact counts (each vertex type count multiplied by $d$) gives the required joint mark law, by exchangeability. Conditioning costs at most $(N+1)^{2^h}$ in probability ratios. Indeed the prescribed multinomial counts at their mean maximize the mass. Moving one count from a surplus type to a deficit type increases mass by the multinomial ratio, ignoring zero-probability types. There are at most the stated number of count vectors.

Let $y=s/(gn)$ and put $x_1=y$, $U_0=\varnothing$. For each block at time $i$ flag the event that all its labels are in $S_i$ and at least one is outside $U_{i-1}$. Its product-law probability is
$$
 p_i=g^k[y^k-(y-x_i)^k].
$$
Independence of all sets requires avoidance of all flags. Connect flags on intersecting blocks of slots. The maximum degree is at most $J=k(h-1)$. Two flags on identical blocks cannot both occur, by the later flag's fresh-label requirement. On different intersecting blocks their joint probability is at most $(hyg)^{k+1}$ since at least $k+1$ distinct slots must have nonzero marks and $hyg<1$ for large $d$.

For clarity, the avoidance estimate needs no positive association. Let $p_*=(yg)^k$ and take $2Jp_*\le1/2$. Conditional on avoidance of any other subcollection, each flag has probability at most $2p_*$. Induct on the size of the conditioning collection. Separate its neighbors from the rest. The rest are jointly independent of the flag, and given avoidance of the rest, avoidance of the neighbors has probability at least $1-2Jp_*$ by induction if there are neighbors. This proves the bound, with positivity of every avoidance probability following successively since $2p_*<1$. For a lower bound, condition first on avoidance of the nonneighbors. Each joint event of the flag and one neighbor then has probability at most twice its unconditional probability. To see this, remove from the conditioning the at most $J$ flags meeting that neighbor, use disjoint slots for independence, and bound the cost of restoring them by $(1-2Jp_*)^{-1}$. Subtract the sum of these joint probabilities from $p_i$ and use that the conditional probability of avoiding the neighbors is at most one. Thus the conditional flag probability is at least $p_i-2J(hyg)^{k+1}$. Multiplying avoidance probabilities sequentially gives a log upper bound in the actual model of
$$
 O_{h}(\log(N+1))-\frac{nd}{k}\sum_{i=1}^h p_i+
                   \frac{nd}{k}2hJ(hyg)^{k+1}.                \tag{4}
$$

For fixed integer fresh counts the number of tuples is at most
$$
 \binom ns \prod_{i=2}^h \left(\binom n{x_i gn}\,2^{hs}\right)
$$
where the factor $2^{hs}$ is used **in each** product term to choose old vertices. There are at most $(n+1)^{h-1}$ count choices. Using $\binom n\ell\le(en/\ell)^\ell$, $\log(1/g)=L-(\log L)/r$ and $d g^{k-1}=L$, the log of the first moment divided by $ngL$ is at most
$$
 y-y^k/k+\sum_{i=2}^h
 \left(x_i-\frac{y^k-(y-x_i)^k}{k}\right)
 +O_{k,h,a}((1+\log L)/L+g)+o_n(1).                            \tag{5}
$$
Here $o_n(1)$ is for fixed $d$, and the constants are uniform over the allowed counts. To verify the sign even for $x_i=2a$, the average of $t^{k-1}$ on $[y-x_i,y]$ is at least $(y-x_i/2)^{k-1}$ by convexity. Thus each summand is at most $-a u$. The leading expression is at most $b+o_n(1)-(h-1)a u\le -1+o_n(1)$. Taking $d$ sufficiently large and then $n$ sufficiently large proves (3).

In particular this holds simultaneously for all increasing $h$-tuples of times up to any fixed constant times $n$ along the unrestricted walk, with exponentially small exceptional probability. Condition on the slot transpositions. They give deterministic partitions pulled back to time zero, and the union bound costs only a polynomial. Starting uniformly in $\mathcal S$ costs at most a constant factor. This argument uses the unrestricted proposals even if a later application will discard walks with defects.

## 4. Escape in linear time

Let $\delta=g/(4d)$ and $W=2\lceil 2N/\delta^2\rceil$. Start the unrestricted walk at **any** configuration and fix **any** $U$ of size at most $hs$. After $W$ steps the probability of an independent subset of $U$ of size at least $gn$ is at most $e^{-c n}$, uniformly in this starting data.

Couple the walk $X$ to a walk $Y$ starting uniformly at random. At each step choose the same uniform slot $i$ and same independent uniform stub $j$ for both walks. In each, exchange the occupant of $i$ with stub $j$. Each marginal is correct since the position of $j$ is a fresh uniform slot conditional on the present. Let $D_0$ denote the current number of disagreeing slots. This number cannot increase. Slot $i$ becomes matched, and the only other places touched are the two positions of $j$. If $j$ was matched, those positions coincide and at most one match there is lost, which is possible only if $i$ was mismatched. If $j$ was unmatched neither position was matched. In particular if both $i$ and $j$ were unmatched the count drops by at least one. This event has probability $(D_0/N)^2$.

Until the count falls to at most $\delta N$, the probability of a drop is at least $\delta^2$. The chance of still exceeding $\delta N$ after $W$ steps is bounded by $\Pr(\mathrm{Bin}(W,\delta^2)<N)$, by using a fresh uniform number to sample the drop indicator at each step. This is at most $\exp[N-(1-e^{-1})W\delta^2]$ by applying Markov's inequality to the negative exponential. Outside this exception at most $gn/4$ blocks differ. An independent subset as above for $X$ would yield one of size $\lfloor gn/2\rfloor$ for $Y$, by deleting at most one vertex per changed block to break all new violations and trimming. For any fixed subset of that size the uniform probability of independence is at most
$$
 (N+1)^2 \exp\left[-\frac{nd}{k}
           \left(\frac{\lfloor gn/2\rfloor}{n}\right)^k\right]
$$
by the two-type conditioning argument in Section 3 on disjoint blocks. The union bound costs at most $2^{hs}$. The negative term has magnitude asymptotic to $ngL/(k2^k)$ as $n$ grows, enough for all sufficiently large fixed $d$. This proves escape without requiring exact mixing of the permutation.

**Path consequence.** Put $T=(h-1)W$. Start uniformly in $\mathcal S$, use unrestricted proposals, and at each time allow an arbitrary nonanticipating procedure to choose a size-$s$ independent set $S(t)$ or to fail. The procedure may have memory and use private randomness, with future proposals still independent uniform slot pairs. The probability of choosing sets throughout $0,\ldots,T$ with
$$
 |S(t)\triangle S(t+1)|\le agn\quad(0\le t<T)                \tag{6}
$$
is at most $e^{-c_0 n}$ for some $c_0>0$ uniform in the procedure.

Indeed, select the time-zero set. After each selection use the union $U$ of the sets selected so far, waiting at most $W$ steps for the first time the current set has at least $agn$ vertices outside $U$. Initially there are none outside, so (6) gives at most $2agn$ at first passage. If there is no passage and no failure, the endpoint contains more than $s-agn\ge gn$ vertices of $U$. This is exponentially unlikely conditional on the history up to the selection time by escape, since it implies the existence of a large independent subset there. Selection times are stopping times, and we use the bound before imposing any future success or small-change event. A union bound over at most $h-1$ waits and the simultaneous estimate (3) prove the consequence. In particular there is no union bound over all possible adaptive choices of $U$ in the escape argument.

## 5. From paths to a success bound

Lift the input to a uniform configuration in $\mathcal S$ and sample its mark. Denote this joint law by $\mu$. On a valid proposal use the specified coupling conditional on the present mark to sample the next one. On an invalid proposal hold the entire state. This transition $P$ is reversible for $\mu$ by pairing each ordered slot proposal with its reverse, including for states with the same underlying hypergraph. Zero-mass states can be omitted. The projected switch does not depend on the mark. The following argument also works if the mark law depends on the presentation and the couplings obey this same reversal rule on presentations.

For analysis only, define an error score
$$
 F(H,z)=\min_{I\ \mathrm{independent\ in}\ H}
 \left( (\tau-|I|/n)_+ +\|z-\mathbf{1}_I\|_1/n \right).
$$
Success implies $F\le\rho/2$. Across a valid switch at most two new edges appear. Removing at most two vertices from a minimizing set gives a candidate at the new state, whence in both directions
$$
 |F'-F|\le \Delta+4/n.                                      \tag{7}
$$
At any state with $F\le\rho$ choose a minimizer by a fixed tie rule. It has size at least $(\tau-\rho)n\ge s$ for large $n$. Keep the first $s$ vertices in label order. For two such states with $\Delta\le\rho$, the untrimmed sets differ in at most $3\rho n$ places. Keeping the first $s$ increases this bound by at most a factor two. Indeed among common vertices the two retained portions are prefixes of the same list, so their discrepancy is bounded by the total retained noncommon count. Thus the trimmed sets satisfy (6), since $6\rho<ag$.

For any subset $A\subseteq\{F\le\rho\}$ of joint states, put $p_A=\mu(A)$. Keep only transitions with both endpoints in $A$, valid proposal and $\Delta\le\rho$, forming a nonnegative substochastic kernel $K_A$. Killing is done proposal by proposal, preserving reversibility. Its survival probability from $A$ under $\mu$ satisfies
$$
 \langle \mathbf{1}_A,K_A^T\mathbf{1}_A\rangle_\mu \le e^{-c_0 n}. \tag{8}
$$
Until killing, the unrestricted walk and the proposed moves coincide. The trimmed choices are nonanticipating. After killing one can continue unrestricted proposals and report failure. Section 4 applies, even though conditioning the walk on survival would bias its proposals.

For $p_A>0$ the left side of (8) is at least
$$
 p_A\left(\langle\mathbf{1}_A,K_A\mathbf{1}_A\rangle_\mu/p_A\right)^T .
$$
This is Jensen's inequality on the real eigenvalues of the self-adjoint kernel with weights given by the squared components of $\mathbf{1}_A/\sqrt{p_A}$. The evenness of $T$ ensures convexity. Since $T\le C_0n$, if $p_A\ge e^{-c_0 n/2}$ the one-step survival fraction is at most $\exp[-c_0/(2C_0)]$. Smaller masses can be absorbed in an additive error. Invalid proposals contribute at most $O(1/n)p_A$ by Section 2. Consequently for a constant $\eta>0$, with $X,X'$ denoting successive joint states under the switch that holds on invalid proposals,
$$
 \eta p_A\le
 \Pr[X\in A,\ (X'\notin A\ \text{or}\ \Delta>\rho)]
       +e^{-c_0 n/2}.                                       \tag{9}
$$
For example take half of $1-\exp[-c_0/(2C_0)]$ once $n$ is large enough.

Set $p_t=\Pr(F\le t)$. For $t\le\rho$ and $0<w\le\rho$, (7), (9) and stationarity yield
$$
 (1+\eta)p_t\le p_{t+w+4/n}
     +\Pr[F\le t,\ \Delta>w]+e^{-c_0 n/2}.                  \tag{10}
$$
In fact a crossing with $\Delta\le w$ lands in the layer $t<F'\le t+w+4/n$. This layer estimate is what permits small initial success probability.

Start at $t_0=\rho/2$, use $w_j=\rho/[4(j+1)(j+2)]$, $t_{j+1}=t_j+w_j+4/n$ for $J_0=\lfloor\rho n/16\rfloor$ steps. The sum of widths is at most $\rho/4$ and the finite-size terms add at most $\rho/4$. Iterating (10) with $\theta=(1+\eta)^{-1}$ bounds $p_{t_0}$ by
$$
 \theta^{J_0}+\sum_{j=0}^{J_0-1}\theta^{j+1}
       (w_j^{-q}\mathbb E\Delta^q+e^{-c_0 n/2}).
$$
The geometric weights sum against every fixed polynomial growth rate, proving (1). For (2) take $w=(1+2B/\eta)/n$. When $w\le\rho$ the jump term in (10) is at most $\eta p_t/2$. Iterate with factor $(1+\eta/2)^{-1}$ for $\lfloor\rho/[2(w+4/n)]\rfloor$ steps. This gives (2), enlarging the prefactor for a zero step count or $w>\rho$, when $n/(1+B)$ is bounded. This completes Theorem 1.

## 6. Independent switch coordinates on simple inputs

Let $l=\lfloor m/2\rfloor$. Independently choose a uniform matching of $l$ pairs of distinct blocks, leaving one unmatched when needed. In each paired block pick one uniform slot, independently. For each pair the elementary move exchanges its two picked stubs. With a uniformly chosen pair this samples the switch conditional on distinct blocks, up to irrelevant order. Within-block moves do not change hypergraph scores.

Fix the matching and picked slots. Form a graph of pairs by joining pairs whose unions of vertex labels intersect. The graph is unchanged under **any** of the elementary exchanges, since each pair preserves its entire multiset of stubs. Its maximum degree is at most $2k(d-1)$, so a fixed-order greedy coloring uses at most $R_*=1+2k(d-1)$ colors. Use the same coloring on every orientation of the exchanges.

Fix a color. Group presentations by the unordered stubs of each picked pair in that color, holding everything else fixed, including the other colors' orientations. Within a group, the allowed orientations form a product of either one or two choices per pair. Indeed blocks in different pairs of this color have disjoint vertex supports under either orientation. Simplicity and, if required, linearity can be checked within a pair and against the fixed blocks, independently for each pair. The coloring itself imposes no further condition by its invariance. A nonempty group is therefore a uniform Boolean cube in its free choices under the conditional configuration law. A move in a fixed coordinate is rejected. A free coordinate flips one bit. Every edge indicator on this cube is affine in its bits since it equals the sum of its block occurrences, each depending on at most one bit. Thus degree $D$ remains at most $D$ after restriction and multilinearization.

For a scalar polynomial $f$ on a uniform cube, the sum over coordinates of the mean squared change under flipping one bit is
$$
 4\sum_A |A|\widehat f(A)^2\le4D\,\mathbb E f^2.
$$
Here products of subsets of the independent signs form an orthonormal basis, and flipping a bit changes exactly the terms containing it. Apply the inequality coordinatewise to vector scores, average over groups for each color, sum colors and divide by $l$. One may sum over the same $R_*$ color indices including empty colors in each group. Since $l=\Theta(n)$ for fixed $d,k$, this proves
$$
 \mathbb E\|f(H)-f(H')\|_2^2
 \le (4R_*D/l)\,\mathbb E\|f(H)\|_2^2.                       \tag{11}
$$
No extension of $f$ to defective inputs enters this inequality. For Lipschitz clipping, $\Delta^2\le K^2\|f(H)-f(H')\|_2^2/n$. Apply (1) with $q=2$, then average over the seed to get Corollary 2.1.

For the bounded-score assertion we need a **pointwise** estimate. At a point of any cube take those coordinates whose individual flip increases a given scalar $[0,1]$-valued polynomial. Flip each of them independently with probability $t$. The expected polynomial $Q(t)$ has degree at most $D$ by multilinearity, takes values in $[0,1]$ on $[0,1]$, and $Q'(0)$ is the sum of the increases. For $D\ge1$, $|Q'(0)|\le D^2$. Here is a short proof. Map to $P(x)=2Q((1-x)/2)-1$ and interpolate at $x_j=\cos(j\pi/D)$ for $0\le j\le D$. At $1$ the derivative of the $j$-th Lagrange basis polynomial has sign $(-1)^j$, by counting negative factors in the denominator for $j>0$ and using the positive derivative for $j=0$. The sum of their absolute derivatives equals the derivative at $1$ of the polynomial with values $(-1)^j$ there, namely $\cos(D\arccos x)$ by the cosine recurrence. This derivative is $D^2$ by the small-angle limit. Since $|P|\le1$, interpolation gives the claim. The decreasing flips have the same bound by complementing the score. Constants have zero variation. Thus at each allowed presentation, summing over the colors gives mean normalized absolute change at most $2R_*D^2/l$ after averaging pairs and matching. This gives Corollary 2.2 by (2).

## 7. Thresholds, adaptive access and local rules

The only extra input for Corollary 2.3 is Theorem 1 of [Average sensitivity of polynomial threshold functions, September 2026](https://github.com/openai/math/blob/main/preprints/Average-Sensitivity-of-Polynomial-Threshold-Functions-September-25-2026/main.pdf). We use the stated theorem as an external preprint result. On the uniform $v$-dimensional sign cube, the sum of flip probabilities of a real degree-at-most-$D$ polynomial's sign, with zero counted positive, is at most $8D\sqrt v$ for $1\le D\le v$. The trivial bound $v$ suffices for $D>v$, and constants and zero-dimensional cubes give zero. For each output bit the conditional cubes in Section 6 have $v\le l$. Summing over colors and averaging over pairs gives $\mathbb E\Delta\le 8R_* D/\sqrt l$. Equation (1) with $q=1$ proves the assertion. No assumption about mass near the threshold is used.

For Corollary 4, fix the randomness and one advice string. Treat each membership computation as a decision tree of depth at most $t$, with incident lists in canonical order. Complete undefined branches arbitrarily and truncate at $t$ if necessary. Given $H$, follow the actual query path for each bit. Its answer can change under a switch only if a queried vertex belongs to a chosen original block, since both replacement edges use vertices in the union of those blocks. Each block is marginally uniform and a specified vertex belongs to it with probability $d/m=k/n$. Thus for each output bit the conditional probability of change is at most $2kt/n$, even with adaptive queries. Average over bits to apply (2) with $B=2kt$. Any successful preprocessing chooses one of the $2^{b_0}$ strings. A union bound before averaging over the seed proves the result.

For a local rule, fix all randomness. A switch changes edges on at most $2k$ vertices. A vertex whose radius-$R$ ball avoids those vertices in both graphs sees the same labeled neighborhood. At most $4k(1+M+\cdots+M^R)$ memberships can change. The claimed upper bound follows from (2). The same proof permits arbitrary input-independent shared labels. This gives vanishing success for $M^R=o(n)$.

### Matching lower construction

Use independent uniform priorities in $[0,1]$ and process vertices in increasing order, accepting a vertex unless it completes an edge. The decision depends recursively only on lower-priority neighbors. Return a vertex in the local version only if there is no strictly decreasing path of length $R$ from it in the adjacency graph and the recursion accepts it. This uses a radius-$R$ ball. On the absence of such paths the recursion has depth less than $R$, all necessary incident edges are visible, and it agrees with full greedy. Thus the output is always independent. Priority ties on finite inputs can be broken by vertex label. At any vertex the probability of a decreasing path of length $R$ is at most $M^R/(R+1)!$, since decreasing paths have distinct vertices.

On the infinite regular incidence tree (with vertex degrees $d$ and block degrees $k$) all such recursions are almost surely finite by this bound. Let $y(t)$ be the probability of acceptance by time $t$ in a branch with the parent edge removed. Conditioning on the vertex priority, the $d-1$ descendant edges have independent subtrees up to that time. Before the vertex arrives, its incident edges cannot obstruct any children, so
$$
 y'(t)=(1-y(t)^r)^{d-1},\quad y(0)=0,\qquad
 p_{\rm root}=\int_0^1(1-y(t)^r)^d\,dt
             =\int_0^{y(1)}(1-w^r)\,dw .
$$
With $z_*=(1-\varepsilon/4)g$ the time needed for $y$ to reach $z_*$ is bounded by
$$
 \int_0^{z_*}(1-w^r)^{-(d-1)}dw
 \le z_* \exp[(d-1)z_*^r/(1-z_*^r)]=o_d(1).
$$
Indeed $\log z_*=-L+O(\log L)$ and the positive exponent is $((1-\varepsilon/4)^r+o_d(1))L$. Thus $p_{\rm root}\ge z_*(1-z_*^r)>(1-\varepsilon/2)g$ for sufficiently large $d$. Choose fixed $R=R(d,r,\varepsilon)$ so the path error is less than $\varepsilon g/4$.

For fixed radius, one or two distinct prescribed roots have disjoint tree neighborhoods with probability $1-O(1/n)$, with disjointness relevant for two roots. In the configuration model expose one more layer than needed, matching each new place uniformly to unused places on the opposite side. Only boundedly many nodes and places are exposed. An encounter with an already discovered node on a new match has conditional probability $O(1/n)$. Conditioning on $\mathcal S$ preserves the error order by Section 2. On the tree event the local decisions have the tree law and for two roots are independent over priorities. The limiting mean fraction selected therefore exceeds $(1-3\varepsilon/4)g$ and its variance tends to zero by the two-root estimate. This proves the lower claim. A random priority permutation is sufficient, and even using fixed vertex label order gives the same size law by relabelling invariance.

Finally, with priorities fixed, explore all incident edges at the vertices needed to learn this neighborhood, including boundary vertices if needed. A transcript specifies only a bounded number of present edges, since degree and radius are fixed. The product of their edge indicators certifies the transcript on the promised domain. At every fully explored vertex the listed $d$ incident edges exhaust its possibilities. Use a deterministic exploration order and sum the products over accepting transcripts, which are disjoint as events on that domain. This gives bounded-degree Boolean scores. Direct exploration is polynomial time.

## 8. Relation to the card and scope

The [live problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-014518/) asks for arbitrary polynomial time. See the [posing paper, p. 156, concluding questions](https://arxiv.org/pdf/2611.20167#page=156). The many-set, fresh-vertex counting strategy is related to [Optimal Low-Degree Hardness of Maximum Independent Set](https://arxiv.org/abs/2010.06563) and [The Low-Degree Hardness of Finding Large Independent Sets in Sparse Random Hypergraphs, Definition 1.2, Theorem 1.6 and Section 3.2](https://arxiv.org/pdf/2404.03842). The latter uses independent edge variables and an impossibility statement with a small allowed failure probability. Its uniformity parameter corresponds to $k$ here. For a different search problem with a vanishing-success low-degree conclusion, see [Strong Low Degree Hardness for Stable Local Optima in Spin Glasses](https://arxiv.org/abs/2501.06427).

The contributions claimed here are the uniform rearrangement bound with exact regularity, its combination with linear-time approximate coupling and reversible exit estimates for low-probability success, and the switch-cube estimates intrinsic to simple inputs. The lower construction identifies the leading constant and is included for completeness. Apart from the explicitly isolated threshold-function theorem, the proofs above use elementary counting, probability, calculus and finite-dimensional linear algebra. No computational-hardness conjecture or transfer from an independent-edge model is assumed.

A polynomial-time map can have large one-switch sensitivity. For example, parity of a count of edges of a specified type can control many output bits at once. The bounds give a necessary instability for successful algorithms and no general time bound on producing such instability. They leave open whether any polynomial-time procedure can reach a fixed factor above one in the question's iterated limit. The finite checks accompanying this text are diagnostic and do not establish the asymptotic estimates.

