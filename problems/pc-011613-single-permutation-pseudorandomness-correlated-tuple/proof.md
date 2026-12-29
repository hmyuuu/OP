# From one dense permutation to correlated tuples

**PC-11613 (PC-011613) · Full Solution**

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## 1. Statement and method

**Answer.** Yes. Suppose the one-permutation bias bound in the question is
$P(T,1+\log M)\rho^\alpha$ on $\rho$-dense permutations of size $M$, with $\alpha>0$ and a fixed polynomial $P$. Take a nondecreasing polynomial majorant for $P$ if necessary. In the coherent query model of the [problem card](https://openrsi.foundation/openrsi-physics/commons/p/PC-011613/), the tuple bias is at most

$$
 \operatorname{poly}(1+T,1+\log n)\,\delta^{\min(\alpha,1/2)},
 \qquad n=\sum_i N_i .
$$

For fixed tuple length this has the requested dependence on the individual logarithms. The assumption concerns all query algorithms, with unrestricted computation between queries. The implication answers the question in [*QMA vs. QCMA and Pseudorandomness*, §4.3, Conjectures 4.4 and 1.5](https://arxiv.org/pdf/2411.14416#page=21) with the quantifiers on the card. The proof below gives the estimates used in the reduction.

Write $\Omega=\prod_i S_{N_i}$, let $U$ be uniform on it, and let $f=D/U$ for the tested joint law $D$. A **fiber** specifies distinct cards at specified output positions within each component. Equivalently, it specifies partial bijections. Inverse specifications describe the same collection of events. If there are $s_i$ positions in component $i$, the density assumption gives

$$
  \mathbb E_U[f\mid F]\le \left(\prod_i (N_i)_{s_i}\right)^\delta
     \le \exp\left(\delta \log n \sum_i s_i\right).                 \tag{1}
$$

All logs without a base are natural. Trivial domains can be kept as inert coordinates. Assume $n\ge2$, since otherwise there is no bias.

**Why whole-component conditioning fails.** For $m\ge2$, take the uniform law on pairs in $S_2\times S_m$ with matching signs. If either factor has at least two positions free, a swap of two free positions pairs the two sign possibilities, so the fiber has its uniform probability. Otherwise both permutations are determined and the probability ratio is at most two. This gives (1), including its first inequality, with $\delta=\log 2/\log(2m!)\to0$. Yet revealing the second component determines the first, for which the conditional density parameter must be at least one.

**Idea.** Run a continuous-time random transposition shuffle on each component. Its independent edge schedules can be represented by bits. Reweight the whole random experiment to give the desired joint output law. A single permutation can supply the bits using comparisons of disjoint pairs of images. Prescribing $k$ images can affect at most $k$ edge schedules. Thus the key is to control the expected value of $f$ after the shuffle even with arbitrary schedules on $k$ edges.

The key estimate is (10) below. Its proof uses successive doublings of a moment on fibers. When passing from a lower moment to a higher one, we allow a few more prescribed positions in the lower moment. A graph with small nonconstant eigenvalues keeps the cumulative number of positions linear in $k$ up to logarithms. This permits direct use of (1) without any assumption on the law conditional on a full component.

## 2. Graphs and deletion of positions

Use the parameters

$$
 L=\lceil\log_2(2n)\rceil,\quad J=16L,\quad
 \epsilon=(100J)^{-1},\quad b=8L(100J)^2,\quad d=2b .
$$

In each component of size $m$, take a $d$-regular undirected multigraph with adjacency matrix $A$ satisfying
$\|A/d-\mathbf 1\mathbf 1^\top/m\|_{2\to2}\le\epsilon$.
Loops count twice in the degree. Ignore loops in the dynamics. Edges, including parallel copies, have individual indices.

For existence, identify the vertices with $\mathbb Z/m\mathbb Z$. For each of $b$ independent uniform shifts $a$, insert one undirected edge from every $x$ to $x+a$. The normalized eigenvalue on each nonconstant Fourier character of frequency $r$ is the average of $b$ independent mean-zero numbers $\cos(2\pi r a/m)$ in $[-1,1]$. A centered variable in this interval has exponential moment at $t$ at most $\cosh t\le e^{t^2/2}$ by convexity and the power series. The two-sided tail at $\epsilon$ is thus at most $2e^{-b\epsilon^2/2}$ by exponential Markov bounds. A union bound over at most $n$ frequencies gives $2ne^{-4L}<1$. Fix such graphs once, independently of the law. They can be hardwired in a query algorithm.

Mark $k_i$ nonloop edges in component $i$, with $k=\sum_i k_i$. A component with $m=N_i\le64Jk_i$ is treated as entirely prescribed. For all others use the budgets

$$
 s_i(j)=4j k_i,\qquad 0\le j\le J .
$$

In the entirely prescribed components put $s_i(j)=m$ at every level. A level $j$ fiber specifies **at most** $s_i(j)$ positions in each component. In particular, the unrestricted space is always allowed. These budgets have $\sum_i s_i(J)\le64Jk$.

**Deletion lemma.** Given a level $j<J$ fiber, one can enlarge the set of its prescribed positions to fit level $j+1$ so that the remaining induced graphs have only unmarked edges. On each nonempty remaining vertex set $R$, the combinatorial Laplacian $\mathcal L_R$ of the induced graph satisfies

$$
 \langle v,\mathcal L_R v\rangle\ge (1/2-\epsilon)d\|v\|_2^2
             \quad\text{if }\sum_{x\in R}v_x=0.                  \tag{2}
$$

Indeed, remove everything in the entirely prescribed case. Else start the deleted set $S$ with the given positions and both endpoints of every marked edge. This costs at most $(4j+2)k_i$ positions. Keep deleting vertices with at least $d/2$ incidences into the current deleted set. If $k_i=0$ nothing is removed. Otherwise, at the first time the number of additional deletions reached $2k_i+1$, the set $B$ of those additional vertices and the current $S$ would satisfy

$$
 |S|\le (4J+1)k_i<m/4,\qquad
 |B|/2 \le \mathbf 1_B^\top (A/d)\mathbf 1_S
 \le |B||S|/m+\epsilon\sqrt{|B||S|}.
$$

This implies $|B|\le16\epsilon^2|S|<k_i$, a contradiction. The final size fits the next budget. The internal degrees are at least $d/2$, and the zero extension of $v$ is mean zero on the original graph. Bounding its adjacency quadratic form by $\epsilon d\|v\|_2^2$ proves (2). Loops cancel in the Laplacian.

## 3. A uniform entropy inequality on the remaining permutations

Here are details with loose constants. For a nonnegative random variable $Y$ use
$\operatorname{Ent}(Y)=\mathbb E[Y\log Y]-(\mathbb E Y)\log(\mathbb E Y)$, with $0\log0=0$.
On a product of uniform permutations of the remaining sets in (2), let $\tau_e$ transpose the cards at the endpoints of edge $e$ and define

$$
 \mathcal E(g)=\frac{1}{2d}\sum_e\mathbb E[(g\circ\tau_e-g)^2],
 \qquad C=10^6 L^3 .
$$

We will use

$$
           \operatorname{Ent}(g^2)\le C\,\mathcal E(g).            \tag{3}
$$

The scaling $1/d$ uses the original degree even after deletions. A component with at most one remaining position has zero entropy. It suffices to handle a single component of remaining size $u\ge2$. Indeed, entropy tensorizes by the chain rule and convexity of the entropy functional in $Y$ (from the log-sum inequality). Concretely, for independent coordinates $X,Z$, the term $\operatorname{Ent}_X(\mathbb E_Z Y)$ is at most $\mathbb E_Z\operatorname{Ent}_X(Y)$, and the other term is $\mathbb E_X\operatorname{Ent}_Z(Y)$. We may take $g\ge0$ by absolute values.

### 3.1 Complete graph comparison by revealing cards

Write $D_{xy}=\mathbb E[(g\circ\tau_{xy}-g)^2]$ under the uniform permutation. We first prove

$$
 \operatorname{Ent}(g^2)\le \frac{2\log u+4}{u}
                               \sum_{x<y}D_{xy}.                  \tag{4}
$$

On $r\le u$ equiprobable points, any nonnegative $h$ satisfies
$\operatorname{Ent}(h^2)\le (2\log u+4)\operatorname{Var}(h)$.
Normalize $\mathbb E h^2=1$, omitting the zero case. The function $z^2\log z^2-z^2+1$ vanishes to first order at 1 and has second derivative at most $2\log u+4$ on $(0,\sqrt u]$. Use continuity at zero and $\mathbb E(h-1)^2\le 2\operatorname{Var}(h)$.

For a fixed order, reveal cards position by position. Telescope the expected values of $z\log z$ for the successive conditional means $z$ of $g^2$. At the next position $x$ with $r$ positions left, the conditional entropy increment uses $h(a)^2=\mathbb E[g^2\mid\text{prefix},\,a\text{ at }x]$. To compare $h(a)$ and $h(a')$, couple the completions by swapping $x$ with the position of $a'$. This is a bijection between the two sets of completions. The reverse triangle inequality for the two $L^2$ norms bounds their squared difference by the mean squared change of $g$. Averaging over independent uniform $a,a'$ and using the variance identity, the increment averaged over prefixes is at most

$$
 (2\log u+4)\frac1{2r}\sum_{y\text{ still left},\,y\ne x}D_{xy}.
$$

Now average over a uniform reveal order. Each ordered pair occurs at stage $r$ with probability $(r-1)/(u(u-1))$. Summing its coefficients $1/(2r)$ over $r=2,\ldots,u$ with these probabilities gives at most $1/(2u)$. This proves (4).

### 3.2 Routing transpositions in the induced graph

Put $Q=I-\mathcal L_R/(2d)$. This is symmetric stochastic, with nonnegative spectrum since $\mathcal L_R\le 2d I$ by the sum of squared edge differences. By (2) the nonconstant eigenvalues of $Q$ are at most $7/8$. For $\ell=32L$, every entry of $Q^\ell$ is at least $1/(2u)$, since the entrywise deviation from $1/u$ is at most $(7/8)^\ell\le1/(2n)$.

For each ordered pair $x,y$, route mass $1/u$ by sampling an $\ell$-step walk from $x$ conditional on ending at $y$. The mass on any walk is at most twice its unconditioned probability starting from $x$. Count each parallel edge separately, with probability $1/(2d)$ per direction per step. Starting one unconditioned unit from each vertex leaves unit mass at each vertex at every step. Thus the expected routed use of each undirected nonloop edge is at most $2\ell/d$.

Erase loops in each walk to get a simple path. Swapping along that path and then back, omitting the last edge on the way back, exchanges its endpoints. A telescoping sum and Cauchy–Schwarz bound $D_{xy}$ by $2\ell$ times the sum of the $D_e$ for the swaps used, since each intermediate permutation is uniform. Each traversed edge is used at most twice per path. Consequently

$$
 \frac1u\sum_{x<y}D_{xy}\le\frac{8\ell^2}{d}\sum_e D_e .
$$

Equations (4) and $16\ell^2(2\log u+4)\le C$ give (3). This proof also applies when the remaining cards have any prescribed set of distinct names.

## 4. A shuffle with arbitrary schedules on marked edges

On every unmarked nonloop edge run an independent Poisson process of rate $1/d$. At a ring swap the endpoint cards. On each marked edge allow **any fixed finite list** of ring times, with a fixed tie order. Let $W_t$ denote the tuple of permutations taking initial positions to final positions in time $t$. Set

$$
 H=32LCJ,\qquad \eta=n^{-10}.
$$

We prove a bound uniform in all the prescribed schedules. For a nonnegative function $h$ write

$$
 M_{p,j}(h)=\max_{F\text{ at level }j}
                     (\mathbb E_U[h^p\mid F])^{1/p}.
$$

To compute $\mathbb E[f(W_t\pi)]$ as a function of the starting tuple $\pi$, start from $h_0=f$ at the terminal end and evolve backwards for elapsed time $v$ up to $t$. Between prescribed swaps, the function evolves according to

$$
 \partial_v h_v=\frac1d\sum_{e\text{ unmarked}}(h_v\circ\tau_e-h_v).       \tag{5}
$$

Here $\tau_e$ acts by left multiplication. In a time increment $\Delta$ the probability of two or more rings is $O(\Delta^2)$ for a fixed finite graph, and the probability of exactly one ring and that on a given unmarked edge is $\Delta/d+O(\Delta^2)$. This gives (5). At a prescribed swap precompose with that transposition, processing ties in reverse order. Thus $h_t(\pi)=\mathbb E[f(W_t\pi)]$.

Every $M_{p,j}$ for $p\ge1$ is nonincreasing in this evolution. Each deterministic left action permutes the collection of fibers at each level. Averaging such actions contracts the maximum norm by convexity. In particular the bounds at $p=1$ in (1) hold throughout, and $\|h_v\|_\infty\le|\Omega|$.

### 4.1 A differential inequality across two levels

Fix $p\ge2$ and $j<J$. Let $F$ attain the maximum of the $p$-th conditional moment at the current time, and put

$$
 A_F=\mathbb E_U[h_v^p\mid F]=M_{p,j}(h_v)^p,\qquad
 B=M_{p/2,j+1}(h_v).
$$

Write $\mathbb E_F$ for the conditional uniform mean. Every edge term in the derivative of this maximizing moment is nonpositive individually. In fact

$$
 p\,\mathbb E_F[h_v^{p-1}(h_v\circ\tau_e-h_v)]
 \le\mathbb E_{\tau_e F}h_v^p-\mathbb E_Fh_v^p\le0.                \tag{6}
$$

This allows us to keep just the induced edges from the deletion lemma. Further condition within $F$ on the cards at all extra deleted positions, giving subfibers $G$ at level $j+1$ with the induced uniform product space as their free positions. The deleted positions are chosen from the specified positions and the marked graph alone, before revealing the extra cards.

Each retained transposition preserves every such $G$. For $a=h_v$ and $b=h_v\circ\tau_e$, its contribution to the derivative of the moment on $G$ is $p\,\mathbb E_G[a^{p-1}(b-a)]/d$. Exchanging $a,b$ and averaging rewrites this as $-p\,\mathbb E_G[(a-b)(a^{p-1}-b^{p-1})]/(2d)$. For nonnegative $a,b$ we have

$$
 (a-b)(a^{p-1}-b^{p-1})\ge
 \frac{4(p-1)}{p^2}(a^{p/2}-b^{p/2})^2.
$$

This follows by Cauchy–Schwarz applied to the integral of $z^{p/2-1}$ between $a$ and $b$. Using (3) on each $G$ now gives, with averaging over the conditional subfibers of $F$,

$$
 \partial_v A_F\ \le\
 -\frac{4(p-1)}{p}\,\mathbb E_{G\mid F}\mathcal E_G(h_v^{p/2})
 \ \le\ -\frac{4(p-1)}{pC}\,\mathbb E_{G\mid F}
                                   \operatorname{Ent}_G(h_v^p).  \tag{7}
$$

For $Y=h_v^p$ and $a_G=\mathbb E_G Y$ we have

$$
 \operatorname{Ent}_G(Y)\ge
 a_G\log\frac{a_G}{(\mathbb E_G\sqrt Y)^2}
 \ge a_G\log\frac{a_G}{B^p}.
$$

For the first inequality apply concavity of log under the probability with density $Y/a_G$ to $\sqrt{a_G/Y}$ on its support. A zero mean contributes zero. Jensen's inequality over $G$ then lower bounds the mean entropy in (7) by $A_F\log(A_F/B^p)$.

The maximum is over finitely many fibers, and every maximizing fiber satisfies (7) with this last bound. The maximum is locally absolutely continuous between prescribed times, and is unchanged at those times. Its value is positive since the unconditional mean is one. Dividing by $p A_F$ yields, almost everywhere,

$$
 \frac{d}{dv}\log M_{p,j}(h_v)
 \le -\frac{4(p-1)}{pC}
       \left(\log M_{p,j}(h_v)-\log M_{p/2,j+1}(h_v)\right).       \tag{8}
$$

The use of the maximum in (6) is important. The swaps entering deleted positions need not preserve individual conditional laws.

### 4.2 Iteration

Initially, and throughout,
$\log M_{1,J}\le 64Jk\delta\log n$ by (1).
Use $J$ successive intervals of length $32LC$, with $(p,j)=(2^a,J-a)$ on interval $a$, for $1\le a\le J$. If the preceding norm has log at most $b_0$ at the start, it stays so. Integrating (8) with rate at least $2/C$ and using $\log|\Omega|\le n\log n$ shows that the next log norm at the end is at most $b_0+e^{-64L}n\log n$. Hence

$$
 \log\|h_H\|_\infty
 \le 64Jk\delta\log n
        + J e^{-64L}n\log n + 2^{-J}n\log n.                     \tag{9}
$$

The last term converts the unconditional $2^J$ norm to the maximum on a uniform space of size $|\Omega|$. The last two terms sum to at most $\eta$. For instance use $L\le n$, $n\log n\le n^2$, $e^{-64L}\le(2n)^{-64}$ and $2^{-J}\le(2n)^{-16}$. By contraction this gives, for all $t\ge H$,

$$
 \boxed{\displaystyle
   \sup_{\pi\in\Omega}\mathbb E[f(W_t\pi)]
          \le \exp(64Jk\delta\log n+\eta).}                      \tag{10}
$$

When $k=0$, all budgets are zero. The proof then needs only $\mathbb E_U f=1$ and $f\ge0$. It applies in particular to $|\Omega|$ times any point indicator.

## 5. Changing the joint law and reading finitely many bits

Run two independent, fully random halves of length $H$, starting at identity, and write $W=W^{(2)}W^{(1)}$. Let $\mathbb P$ denote the base experiment. Each half has law with density at most $e^\eta\le1+2\eta$ relative to $U$, by the point-indicator case of (10). Write $q$ for the density of $W$. Then

$$
                1-4\eta^2\le q\le1+2\eta .                       \tag{11}
$$

For the upper bound simply average the upper bound for one half. For the lower bound, write each half-density as $1+2\eta-r_i$ with $r_i\ge0$ of uniform mean $2\eta$. Expand the convolution. The constant and linear terms give $1-4\eta^2$ and the remaining convolution of nonnegative functions is nonnegative. This works on the whole product group.

Define a second experiment $\mathbb P_*$ by the likelihood ratio

$$
          \frac{d\mathbb P_*}{d\mathbb P}
                         = \frac{f(W)}{q(W)}.                    \tag{12}
$$

It has total mass one and $W$ has exactly law $D$. There is no computational requirement on sampling this law. The algorithm will use the same decoder in both experiments.

Two consequences will be useful.

* For any event depending on only one half of the randomness, its probability under $\mathbb P_*$ is at most twice that under $\mathbb P$. Indeed, conditional on that entire half, the other half makes the density of $W$ at most $1+2\eta$. Use (11) and $\mathbb E_U f=1$ to bound the conditional mean of (12) by $(1+2\eta)/(1-4\eta^2)\le2$.
* Fix the entire randomness of any $k$ indexed edges, over both halves. The other edge schedules remain independent Poisson processes in the base experiment. By (10) at time $2H$ and (11), the conditional mean of (12) is at most

$$
 \frac{\exp(64Jk\delta\log n+\eta)}{1-4\eta^2}
       \le\exp(64Jk\delta\log n+2\eta).                          \tag{13}
$$

Here and below a conditional statement about entire schedules holds almost surely. Bound (10) itself allows even deterministically prescribed schedules. The first consequence avoids charging a rare decoding error against the possibly very large maximum of $f$.

### 5.1 Finite records for the schedules

Let

$$
 B_0=\lceil\log_2(2+nd(H+1))\rceil,\qquad
 K=16(H+B_0),\qquad w=64B_0 .
$$

For every indexed nonloop edge in each half, generate a Poisson count of mean $H/d$ by applying the quantile map to an independent uniform real in $[0,1)$. Use the next independent uniform reals as the times divided by $H$, one for each ring. Sorting the times gives the required process. Indeed the conditional multinomial allocation of a Poisson count into disjoint time intervals gives independent Poisson counts with means proportional to their lengths. Generate these reals by independent fair binary expansions under $\mathbb P$. Null binary ambiguities have no effect under (12).

Keep the first $w$ bits of the uniform variable used for the count and of each of the first $K$ time variables per record, even if some are unused. Denote the total number of kept bits by $m_0$. It is at most $nd(K+1)w$. We have $d=O(L^3)$, $H=O(L^5)$, $B_0,w=O(L)$ and $K=O(L^5)$, hence $m_0=O(nL^9)$.

The finite decoder reads the count using the midpoint of its binary cell, capped at $K$. This is a finite lookup table of capped quantiles, independent of the oracle. Times are ordered by cell index with deterministic ties. Given an input card, inspect the records incident to its current position, find the earliest incident ring after the current time, move across that edge and repeat, finishing when there is no such ring. Handle a tie by using the full ordered event index. Start the next half at the resulting position. For inverse evaluation, run backwards from the given output through the halves in reverse order, always taking the previous incident ring. Limit the number of moves to $K$ per half, allowing one last inspection to certify completion. Use a fixed legal default on overflow.

### 5.2 Simultaneous correctness and query cost

Call a half bad if any of the following occurs in the base construction.

1. An edge has more than $K$ rings or some trajectory starting at a vertex makes more than $K$ moves.
2. Some count cell meets a threshold between two different capped count values.
3. Among all the time variables kept in that half, including unused ones, some two occupy the same cell.

For the first test, each edge count is dominated by a Poisson of mean $H$. Each individual card also moves at rate at most one, because the total incident nonloop rate is at most one. Equivalently its position chain has generator $-\mathcal L/d$ on the original graph, and can be run by a rate-one clock with transition matrix $I-\mathcal L/d$, including self transitions. This gives the same domination for the number of actual moves. The reverse paths are precisely the forward paths traversed in reverse. Independence between cards is unnecessary.

If $X$ is Poisson of mean $H$, then $\mathbb E 2^X=e^H$, so $\Pr[X>K]\le e^H 2^{-K}\le2^{-16B_0}$. There are at most $nd+n\le2^{B_0}$ counts and trajectories to test. Each count has at most $K$ thresholds, with at most one half-open cell containing each. There are at most $ndK\le2^{3B_0}$ time uniforms and also at most that many thresholds, using $B_0\ge4$ and $ndK\le16(B_0+1)2^{B_0}$. By a union bound, the bad probability per half is at most

$$
       2^{-15B_0}+2^{3B_0-w}+2^{6B_0-w}\le\eta.                  \tag{14}
$$

Outside the two bad events, all counts, chronological comparisons and forward and inverse evaluations are simultaneously correct. The probability that at least one half is bad is at most $2\eta$ under $\mathbb P$ and $4\eta$ under $\mathbb P_*$ by the first consequence of (12).

A single evaluation reads at most $2(K+1)d(K+1)w$ bits before uncomputation. A bounded classical decision procedure of this kind is reversible with constant-factor query overhead by retaining its history, copying the answer into the target by XOR, and reversing. Pad the branches to equal query length with dummy reads and uncompute them as well. The direction and component may be in superposition. Even on a bad seed the resulting value queries are unitaries. If in-place permutation calls are used, compute the image into a fresh register, swap, and erase the old input by inverse evaluation. On good seeds this restores all ancillas, and on bad seeds one may simply retain the extra registers. All operations remain unitary. Thus the query cost per call is $\operatorname{poly}(L)$ and there is no accumulation of stochastic error with $T$ because the good event is simultaneous.

## 6. One permutation supplies all the bits

Choose $M$ to be the least power of two at least $\max(2m_0,2)$. Thus $\log M=O(L)$. Under a uniform permutation $\sigma$ of $[M]$, use

$$
            X_j=\mathbf 1\{\sigma(2j-1)<\sigma(2j)\},
                       \qquad 1\le j\le m_0 .
$$

Swapping the inputs of each disjoint pair independently proves that these are independent fair bits. Supply the kept bits of §5.1 by $X$, in fixed order. Each bit needs just two forward evaluations and their uncomputation.

For precision about the law of $\sigma$, first draw a uniform permutation and use independent fair bits for all discarded tails and unused infinite streams of the base construction. This realizes $\mathbb P$ with the stated distribution of all schedules. Change the measure on this enlarged space by (12). Let $\nu$ be the resulting marginal law of $\sigma$. Only $\sigma$ is given as an oracle. All latent randomness serves to define and analyze $\nu$.

Consider any event $E$ specifying $r\ge1$ distinct input-output pairs, consistent as a partial bijection. Its base probability is $1/(M)_r$. At most $r$ comparison pairs touch a specified input. Mark all indexed edges having any kept bit from such a pair, so $k\le r$. Under the base law conditional on $E$, **all comparison bits of unmarked edges are still independent fair bits, independent of those on the marked edges**. Indeed any subset of their disjoint input-pair swaps preserves $E$ and the marked comparisons, and toggles exactly that subset. Independent tails are also unaffected. This argument applies even when a specification touches only one input in a pair. Conditioning further on the marked streams therefore permits (13), with the same proof as under the original base law. We obtain

$$
              \nu(E)\le (M)_r^{-1}\exp(64Jr\delta\log n+2\eta).    \tag{15}
$$

An inverse specification is exactly such a partial bijection with the two columns exchanged. Inconsistent specifications have zero probability.

For $\delta\ge n^{-2}$ we have $\eta\le\delta$. For $1\le r\le M$, the average of the first $r$ terms of the decreasing sequence $\log M,\ldots,\log 1$ is at least the full average, which is at least $(\log 2)/2$ since $M!\ge 2^{M-1}$ and $M\ge2$. Thus (15) proves the card's single-permutation density condition in both directions with parameter

$$
             \rho=\frac{2}{\log 2}(64J\log n+2)\delta.            \tag{16}
$$

In particular every restriction size is covered, including a complete specification.

## 7. Bias and limiting cases

For $n^{-2}\le\delta\le1$ and $\rho\le1$, compile the original algorithm into a single-permutation algorithm using the decoder. Its number of queries is $O(T L^{14})$, since $d(K+1)^2 w=O(L^{14})$. Under $\nu$ its acceptance probability differs from the target under $D$ by at most $4\eta$ by (12) and (14). Under uniform $\sigma$ it differs from the target under $U$ by at most $2\eta+2\eta$, accounting for decoding and the total variation distance in (11). The one-permutation assumption gives

$$
 \operatorname{bias}\le
  P(T\operatorname{poly}(L),1+\log M)\rho^\alpha + 8\eta .
$$

Here $\rho=O(L^2\delta)$ and $\eta\le\delta$. If $\rho>1$, the trivial bound $1\le\rho^\alpha$ suffices. For $0\le\delta<n^{-2}$, (1) on points gives $f\le|\Omega|^\delta$, hence

$$
 \operatorname{bias}\le\|D-U\|_{\rm TV}
 \le 1-|\Omega|^{-\delta}\le\delta n\log n\le\sqrt\delta\log n .
$$

The second inequality follows by integrating $\min(f,1)\ge f/|\Omega|^\delta$. This includes $\delta=0$. Parameters $\delta\ge1$ are trivial. Since $\log n\le\log(\#\text{components})+\max_i\log N_i$, these estimates prove the theorem. $\square$

**Scope.** The argument proves the implication. The one-permutation conjecture remains a hypothesis. The graph and count tables are fixed independently of the oracle, and the proof makes no efficiency claim about preparing the reweighted distribution or the gate complexity of the decoder.
