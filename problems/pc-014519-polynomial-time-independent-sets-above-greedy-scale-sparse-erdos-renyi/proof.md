# Degree information and the greedy barrier for independent sets

**PC-14519 · Partial Result**

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

**Abstract.** How much of a sparse random graph must be visible to the computation of each membership bit of a large independent set? We give the algorithm the entire degree sequence and even a common phase of adaptive row queries. If each positive answer can then be certified with at most $q$ full rows, the probability of beating the greedy scale by a fixed factor is at most $C\exp(-cn/q)$. We also prove conditional low-degree bounds that allow unrestricted fitting of a final linear classifier in a growing dimension. The main geometric estimate bounds the chance of adjacent successful outputs staying close under a random block of degree-preserving switches. The computational restrictions remain essential to these conclusions.

## 1. Results

Let $G\sim G(n,d/n)$, let $\rho=\log(d)/d$, $L=\rho n$, and use natural logarithms. Fix $0<\varepsilon\le 1/2$. For larger improvements the bound for $1/2$ suffices. Put

$$
 a=\varepsilon/8,\qquad \delta=a/100,\qquad h=a\delta/16,\qquad b=a/32.
$$

All results hold for every sufficiently large **fixed** $d$ depending on $\varepsilon$, then all sufficiently large $n$. Constants $C,c>0$ can change between bounds and depend only on $d,\varepsilon$. Large means at least $(1+\varepsilon)L$. Success requires an actual large independent set.

### What the algorithm gets for free

The algorithm sees **all labelled degrees**, all adjacency rows of vertices with degree outside $[(1-\delta)d,(1+\delta)d]$, and up to $\lfloor hL\rfloor$ further full rows of its choice, adaptively. A row is the whole labelled neighbor set. This common transcript can be processed arbitrarily and shared by all output coordinates. Random coins are allowed. Fix all coins in defining the maps below. One can also choose among $J$ different algorithms after inspecting the entire input, with a factor $J$ in the probability bounds. In particular each choice can have its own preprocessing. There is no computational time restriction within these models.

### Theorem 1. Exponential bound with local certificates

Consider any family $\mathcal S$ of successful inputs. For $x\in\mathcal S$ write $I_x$ for the large independent set and let $A_x$ be any prediction with $|A_x\triangle I_x|\le bL$. Nothing is required off $\mathcal S$. For each $v\in A_x$ suppose there are nonnegative weights $w_{vu}(x)$ satisfying

$$
 \sum_{u:\ \mathrm{row}_u(x)\ne\mathrm{row}_u(y)}w_{vu}(x)\ge 1
 \quad\text{whenever } y\in\mathcal S
 \text{ has the same transcript and }v\notin A_y.
 \tag{1}
$$

Suppose $\sum_{v\in A_x,u} w_{vu}(x)\le nq$ throughout $\mathcal S$, where $q\ge 1$. Then

$$
                         \Pr(G\in\mathcal S)\le C\exp(-c n/q).
 \tag{2}
$$

Thus the condition is one-sided, fractional, and only on the successful inputs. Here a certificate means information sufficient to force the same positive answer on other inputs in the family. For ordinary certificates, give each row of the certificate weight one and all others weight zero. The theorem also bounds the probability of success **and** low cost by restricting the family. In particular the following consequences hold.

* Each output bit can use a separate, fully adaptive computation probing rows at arbitrary labels, with shared coins and transcript. Charge only queries for bits predicting 1. The rows actually read certify that bit by replay, so unit weights there suffice. The computations can be different for every bit. A joint procedure also qualifies if such certificates exist. A query revealing a whole row has unit cost. Graph-dependent state beyond the common transcript must be accounted for in the certificates.
* Even if a membership bit on this promise is given by a separate randomized row algorithm correct with probability at least $2/3$ for each promised input, take three times the probability of querying row $u$ at $x$ as its weight. Couple the two runs with the same coins. Different answer probabilities require hitting a differing row with probability at least $1/3$. This interpretation uses fixed target bits on the promise.
* With $q=o(n)$ the probability goes to zero even with $o(n/q)$ bits of arbitrary graph-dependent advice. For a single scheme of success probability bounded below, the total certificate cost must be $\Omega(n^2)$ on a positive fraction of inputs, by choosing a sufficiently small constant multiple of $n$ for $q$. The linear scale per bit is attainable with unrestricted time by reading every row and solving exactly, on graphs admitting a large set. The typical existence assertion here uses the optimum asymptotic in the [problem statement](https://openrsi.foundation/openrsi-physics/commons/p/PC-014519/) and is unnecessary for the lower bound.

### Theorem 2. Polynomials conditional on the free data

On each transcript separately let $f=(f_v)_{v\le n}$ be real scores. Each score is a sum of functions each of at most $D$ rows, with arbitrary dependence on the transcript, for an integer $D\ge1$. This includes degree-$D$ polynomials of adjacency indicators, and arbitrary depth-$D$ row decision trees by summing over leaves. The sums need only agree with the scores on simple graphs in that transcript.

1. Suppose the scores **predict with margin** on success, meaning
   $(2{\bf1}_{v\in I_x}-1)f_v(x)\ge 1$ except at most $bL$ coordinates. Set $M_2=\mathbb E\|f(G)\|_2^2/n$, including algorithm randomness. For all integers $1\le k\le c_0 n$ with $c_0=c_0(d,\varepsilon)>0$ sufficiently small,
   $$
    \Pr(\mathrm{success})\le C\left[e^{-ck}+\frac{k}{n}(1+D M_2)\right].
    \tag{3}
   $$
   In particular $M_2=O(1)$ and $D=o(n)$ give $O((D/n)\log(en/D))$. If $\|f(x)\|_2^2\le M n$ on **every simple input**, the bound improves in the low-degree regime to
   $$
    \Pr(\mathrm{success})\le C\exp\!\left(-\frac{cn}{1+M D^2}\right).
    \tag{4}
   $$
   This last estimate controls simultaneous selection from large lists.
2. Without any margin, coefficient or norm bound, let $A_x=\{v:f_v(x)\ge0\}$ and permit $|A_x\triangle I_x|\le bL$ on success. For fixed $D$,
   $$
    \Pr(\mathrm{success})\le C_D n^{-1/2^{3BD}}\log n,\qquad B=\lceil 2d\rceil .
    \tag{5}
   $$
   The elementary proof also gives $o(1)$ for $D=o(\log\log n)$. A known average sensitivity estimate, if invoked, improves (5) to $n^{-1/2+o(1)}$ for fixed $D$.

### Theorem 3. Arbitrarily fitted linear classifiers

Give each vertex a vector $z_v\in\mathbb R^p$ of scores as in Theorem 2, including a constant 1 coordinate. For **each input separately**, allow an arbitrary choice of $\theta\in\mathbb R^p$ after seeing the entire graph, with no restriction on how the weights are found or represented. Even the probability that there **exist** such weights and a large independent set $I$ satisfying
$$
          |\{v:\langle\theta,z_v\rangle\ge0\}\triangle I|\le bL/2
          \tag{Fit}
$$
is $o(1)$ if $pD=o(\log\log n)$. Using the external sensitivity theorem specified in §7 gives $n^{-1/2+o(1)}$ as an upper bound whenever $pD=o(\sqrt{\log n/\log\log n})$. This includes cutting a score ranking at an arbitrary graph-dependent rank, with ties resolved by label, by adding one fixed label coordinate for infinitesimal perturbations on each finite input.

An unrestricted polynomial-time computation can read the graph once, store arbitrary shared state and compute its answers jointly. It need not have small certificates or low degree on the conditional spaces, or use a low-dimensional linear classifier of such features. Whether any such computation beats greedy by a fixed factor remains open.

### Relation to previous bounds

[Optimal Low-Degree Hardness of Maximum Independent Set](https://arxiv.org/abs/2010.06563), especially Proposition 2.3, supplies the sequential overlap idea. [Strong Low Degree Hardness for Stable Local Optima in Spin Glasses](https://arxiv.org/abs/2501.06427v2), Lemma 3.15 and Corollary 3.16, already gives a path argument and vanishing success for sublinear degree on the product ensemble with its score and rounding hypotheses. We do not claim that baseline. [Local algorithms for independent sets are half-optimal](https://arxiv.org/abs/1402.0485) treats local algorithms. [Optimal Hardness of Online Algorithms for Large Independent Sets](https://arxiv.org/abs/2504.11450) studies irrevocable online decisions. Here probes may jump anywhere and there is no arrival order.

The contributions proposed here are the success-only fractional certificate bound (2) with the free information above, the conditional score bounds (3)–(5), and the adaptive fitting result for (Fit). The proof develops the overlap obstruction **inside degree and exposure classes**, uses a short switch walk with an exponential fixed-set estimate, and exploits random subcubes of simple graphs. A conditional second-moment argument localizes stability to the success event. Compressing a fitted classifier on a random sample then removes the dependence on arbitrary real weights. All proofs except the explicitly optional stronger rates are self-contained.

There is a real distinction from product-input low degree. For example the sign $(-1)^{|E|}$ is free from the degrees. In the orthonormal product basis at bias $p=d/n$, its squared spectral mass through level $o(n)$ equals $\Pr[\mathrm{Bin}(\binom n2,4p(1-p))\le o(n)]$ by multiplying the single-bit expansions. This vanishes by the mean and variance. A bounded-second-moment score of such degree cannot predict this sign with unit margin on $1-o(1)$ of inputs, by Cauchy–Schwarz on the exceptional set and on the spectral projection. The example separates the representations. Its usefulness for finding independent sets plays no role.

## 2. Reduction to a uniform pairing

Let $H$ denote the exceptional-degree vertices and $D_i$ the original degrees. Except with probability $e^{-\Omega(n)}$,

$$
                   \sum_{i\in H}(d+D_i)\le h d L.
 \tag{6}
$$

Indeed the mean per vertex is $O(d e^{-c_\delta d})$, by the binomial exponential moment bound and Cauchy–Schwarz. Explicitly $\mathbb E e^{tD_i}\le\exp((n-1)p(e^t-1))$ and taking $t=\log(1\pm\delta)$ gives exponential tails for large $n$. Also $\mathbb E(d+D_i)^2=O(d^2)$. This makes the total mean at most half the threshold. Changing one edge changes the sum by at most $K=10(d+1)$, including crossings of either cutoff. Reveal edges in order. Each martingale difference is $(X-p)u$ with $|u|\le K$ determined by the past. For $0<t\le 1/K$ its conditional exponential moment is at most $\exp(2t^2pK^2)$ by Taylor's inequality. Multiplying and choosing a sufficiently small constant $t>0$ gives (6). The event is common to all strategies.

Fix a transcript satisfying (6). Let $R$ be the vertices whose rows were not exposed. The deleted vertices number at most $2hL$ and have total degree at most $3hdL$. Write $r_i$ for residual degrees in $R$, $N=\sum_{i\in R}r_i$, and $W=\{i\in R:r_i\ge(1-2\delta)d\}$. Losing more than $\delta d$ neighbors accounts for at most $3hL/\delta$ vertices. Thus
$$
 |[n]\setminus W|\le aL,\quad r_i\le B,\quad
 (1-3\delta)dn\le N\le (1+\delta)dn,
 \tag{7}
$$
where for the lower bound use $a\rho\le\delta$. Given these data the remaining graph is uniform simple with degrees $r_i$. Every completion has the same edge count and gives precisely the same adaptive transcript by replay.

Use $N$ distinct stubs, $r_i$ of label $i$, assigned by a uniform permutation to $N$ slots paired in fixed edge places $(1,2),(3,4),\ldots$. The induced graph conditional on simplicity is uniform as required, since every simple realization has the same number of assignments. We work with the **unconditioned** permutations, declaring nonsimple states unsuccessful. A simple state is interpreted by restoring the exposed rows. The probability $\sigma$ of simplicity is at least a constant $\sigma_B>0$ uniformly for large $N$.

Here is a counting proof of this last fact. Equivalently pair the stubs uniformly. Let the defect be the number of loops plus the sum over distinct label pairs of multiplicity in excess of one (positive part). Its mean is $O_B(1)$ by counting candidate loops with probability $1/(N-1)$ and candidate pairs of parallel edges with probability $1/((N-1)(N-3))$ per specified pairing. There are $O_B(N)$ and $O_B(N^2)$ candidates respectively. At least half the mass has defect at most some integer $K_B$. At defect $1\le j\le K_B$ fix a bad edge by a deterministic rule. Select an ordinary nonloop edge of multiplicity one outside both endpoint labels and their neighborhoods, and reconnect across the two edges in a fixed orientation. At least $N/4$ choices exist as only $O_B(1)$ are excluded. This removes one defect and creates none. In reverse the two stubs of the former bad edge have equal or still adjacent labels. There are at most $N B(B+1)$ ordered choices and their current partners determine the reverse switch. Thus counts at defect $j$ are at most $4B(B+1)$ times the counts at $j-1$. Summing to $K_B$ proves the claim.

## 3. Walk and two geometric estimates

Choose an integer $1\le k\le\rho^2 N/10^7$. One transition chooses a uniform matching of $k$ disjoint pairs of **slots**, and independently swaps the two stubs at each pair with probability $1/2$. This matching is independent of the fixed edge places. The walk is stationary and reversible from a uniform permutation. Equivalently choose a uniform perfect matching $P$ of slots and activate a uniform $k$-subset $J_0$ of its pairs. Conditional on $P,J_0$, the stubs outside active slots and the unordered pair of stubs in each active pair, the two endpoints are independent uniform orientations of the active pairs. We will use this fact even for very rare success events.

Set
$$
 \ell=\lceil(1+4a)L\rceil,\quad m=1+\lceil4/a^2\rceil,\quad
 R_0=\lceil N/k\rceil,\quad T=2mR_0 .
$$
Use times $0,\ldots,T$. Whenever successful, label the state by $S_x$, the first $\ell$ labels of $I_x\cap W$ in numerical order, possible by (7). At all other states use any fixed $\ell$-set in $W$. Write $F=L\log d$.

### 3.1. Sequential overlap obstruction

With probability $1-e^{-\Omega(n)}$ there are no increasing times $t_1,\ldots,t_m$ and independent $\ell$-sets $S_j\subseteq W$ at those times for which
$$
                a L\le |S_j\setminus\bigcup_{i<j}S_i|\le 2a L
                  \qquad(2\le j\le m).
 \tag{8}
$$

Fix the entire schedule of slot permutations, independent of the starting assignment. Pull each edge matching back to initial slots. For fixed sets put $s=\ell/L$ and $t'_j=|S_j\setminus\bigcup_{i<j}S_i|/L$. Give a stub its type, the membership vector of its label in the $m$ sets. Temporarily assign types independently to slots with the empirical proportions. Conditioning on exact counts recovers their correct law at a cost at most $(N+1)^{2^m}$. Indeed the empirical counts are a multinomial mode, as moving one unit from a count above its mean to one below increases probability, and there are at most that many count vectors.

For each distinct unordered slot edge in the union of the matchings, take one bad event that both endpoint types belong to a common set at a time using that edge. Let $\mu$ be the sum of these probabilities. For an edge at time $j$, count only pairs of types in $S_j$ with at least one endpoint new to the union. These contributions on repeated edges are disjoint across times. For a new mass $x$ within total mass $y$ the contribution $2xy-x^2$ increases in each argument on $0\le x\le y$. Each vertex in $W$ supplies at least $(1-2\delta)d$ stubs. Consequently
$$
 \mu\ge \frac{N}{2}\left(\frac{(1-2\delta)d L}{N}\right)^2
             \left[s^2+\sum_{j=2}^m(2s t'_j-(t'_j)^2)\right].
 \tag{9}
$$

Here is an elementary dependence bound. The union has maximum degree at most $m$. The probability a slot belongs to any set is at most $u=4m\rho$ by (7). Order the distinct edges. For an edge $e$, first condition on avoidance of earlier edges disjoint from $e$. Its endpoints are still independent with their original laws. For any earlier neighbor edge the third slot, conditional on all other slots under this avoidance, has probability at most $u/(1-mu)$ to be in any set. Indeed the restrictions incident to it exclude mass at most $mu$ by a union bound. Even given the bad event at $e$, this estimate holds. Subtract the at most $2m$ possible neighboring violations and divide by the conditional probability of avoiding those neighbors, which is at most one. For $mu\le 1/2$ this lower bounds the conditional bad probability by $(1-4mu)\Pr(e\text{ bad})$. Multiplication gives an avoidance bound $\exp(-(1-4mu)\mu)$.

The log of the number of set choices at fixed sizes is bounded by
$$
 \log\binom n\ell+\sum_{j=2}^m
 \left(\log\binom n{t'_j L}+m\ell\log 2\right)
 \le F\left(s+\sum_{j=2}^m t'_j+o_d(1)\right).
$$
Use $\binom nr\le(en/r)^r$, with $m,a$ fixed. The times, sizes and conditioning cost add $O_{a,d}(\log n)$ to the logarithm. In units of $F$, (9) after the dependence loss has coefficient at least $(1-a/4)/2$ for large $d$, since $(1-4mu)(1-2\delta)^2/(1+\delta)\ge1-a/4$. Now $1+4a\le s\le1+5a<2$ and $(1-a/4)(s-t'_j/2)\ge1+2a$. Each later set costs at least $2a^2$ more than its entropy in these units. The initial entropy is at most 2. This proves (8) with exponential room, uniformly in the schedule.

### 3.2. Escape from a past union

Given any initial permutation and any fixed $U\subset W$ of size at most $m\ell$, after $R_0$ steps the probability that $U$ contains an independent subset of size $\lceil L/2\rceil$ is $e^{-\Omega(n)}$ or smaller. The bound is uniform, so $U$ may be selected using the entire past up to the start of these steps.

Fix one such subset, with $r$ stubs. By (7), $\rho/3\le r/N\le2\rho$. First use independent elementary moves, each selecting two distinct uniform slots and swapping with probability $1/2$. Let $y$ count edges internal to the subset, $z=N/2-r+y$ external edges and $l=r-2y$ crossing edges. The probabilities of increasing and decreasing $y$ by one are respectively
$$
        \frac{l(l-1)}{N(N-1)},\qquad \frac{4yz}{N(N-1)} .
 \tag{10}
$$
An increase needs opposite types of endpoints of two different crossing edges, a decrease one endpoint each of an internal and an external edge. Other moves preserve the count.

Write $\beta=(r/N)^2$ and $H_0=\lfloor\beta N/256\rfloor$. For $y\le H_0$ the increase probability is at least $\beta/8$ since $l\ge r/2$ and $l-1\ge r/4$ for large $n$. The decrease probability is at most $4y/N\le\beta/64$. Thus the conditional expectation of $2^{-y_{\rm next}}$ is at most $(1-\beta/32)2^{-y}$ there, and at most $2^{-H_0}$ above the cutoff. Iterating for $kR_0\ge N$ moves yields
$$
 \Pr(y_{\rm end}=0)\le e^{-\beta N/32}+(32/\beta)2^{-H_0}
                    \le e^{-\beta N/1024}
$$
for all sufficiently large $n$, using $\beta\ge\rho^2/9$ at fixed $d$.

Condition on disjointness of the sampled pairs within each successive block of $k$ elementary moves. This gives exactly our walk. Per block the probability is
$$
 \prod_{i=0}^{k-1}\frac{(N-2i)(N-2i-1)}{N(N-1)}
 \ge \exp(-4k^2/N).
$$
For example apply $\log(1-x)\ge-2x$ for $x\le1/2$ to the two factors for each $i$ and use $(k-1)/(N-1)\le k/N$. The cost over $R_0$ blocks is at most $e^{8k}$. The fixed-subset probability is therefore at most $e^{-\rho^2 N/20000}$. Even multiplying by $2^{m\ell}$ gives the claimed estimate since $\rho^2N\ge(1-3\delta)L\log d$.

### 3.3. A bound on one successful transition

Call a pair good if both endpoints succeed and $|S_x\triangle S_y|\le aL$. The probability of a path of $T$ good transitions is at most $e^{-c n}$. Indeed apply §3.2 simultaneously for every increasing tuple of at most $m-1$ previous times with their label union, measured $R_0$ steps after the last time, when within the horizon. There are only polynomially many tuples and the labels are functions of past and present states. On a good path begin at zero. At each stage start from the last chosen time, when the difference from the union is zero. Within $R_0$ steps the difference must reach $aL$, since otherwise the independent label at the endpoint would contain at least $\lceil L/2\rceil$ vertices of the union. At the first crossing it is at most $2aL$ by the step bound. This produces (8) and contradicts §3.1 outside the two exponentially unlikely events.

Let $K$ be the transition matrix with entries for nongood pairs zeroed. It is symmetric in the uniform probability space. For $p_1$ the stationary probability of a good pair, convexity of the even power and the spectral theorem give
$$
      p_1^T=\langle 1,K1\rangle^T\le \langle1,K^T1\rangle\le e^{-c n}.
$$
Since $T\le4mN/k$ we obtain
$$
                         \sqrt{p_1}\le e^{-c k}.
 \tag{11}
$$

We use the following consequence repeatedly. An endpoint test may depend on the endpoint and the common conditioning data of §3, including the active pairs. If two passing endpoints always make a good pair, its probability of passing under a stationary permutation and fresh matching is at most $\sqrt{p_1}$, by conditional independence and Jensen's inequality for the square. Passing always requires simple success. In particular if the test discards probability at most $\eta$ **given simplicity**, conditional success on this transcript is at most
$$
                    \eta+\sigma_B^{-1}e^{-ck}.
 \tag{12}
$$
If it instead retains a constant fraction of each successful state's matching choices, the exponential term alone suffices up to a constant. The tests can depend on successful inputs in ways that would be unavailable to an algorithm.

We will use a truncation fact. For two sets of size at least $\ell$ in $W$, taking the first $\ell$ elements can give symmetric difference at most twice the larger of the original one-sided differences. Among elements common to both sets the two retained portions are prefixes in the same order, so one contains the other. This proves the bound by considering the side with fewer retained common elements. Intersecting with $W$ first never increases the original one-sided differences.

## 4. Proof of Theorem 1

Use the endpoint test of simple success together with
$$
 \sum_{v\in A_x}\sum_{u\in Z_x}w_{vu}(x)\le aL/8,
$$
where $Z_x$ consists of labels at active slots and their fixed edge partners, in the endpoint assignment. Only rows in $Z_x$ can change across the transition. Each label has at most $B$ stubs, so at a fixed endpoint the probability of belonging to $Z_x$ is at most $4Bk/N$. This is an endpoint estimate even when weights depend on the full graph. The expected sum is at most $4Bk n q/N$. For $k=\lfloor\lambda n/q\rfloor$ with sufficiently small constant $\lambda>0$, this is at most $aL/16$ and $k\le\rho^2N/10^7$ by (7). Thus at least half the matching choices pass at every success.

If both pass, (1) implies $|A_x\setminus A_y|\le aL/8$, and likewise in reverse. For the true sets each direction loses at most another $2bL$. Truncation gives $|S_x\triangle S_y|\le 2(a/8+2b)L\le aL$. Apply (11) and the conditional square argument, obtaining conditional success at most $2\sigma_B^{-1}e^{-ck}$. When the floor is zero, or bounded, increase the constant in (2). Average over transcripts and coins and add the exceptional probability in (6). A union bound over any predetermined list of $J$ schemes proves the advice claim, without conditioning the random graph on the advice value.

## 5. Simple subcubes of switch orientations

The issue for Theorem 2 is that the score bounds apply only to simple graphs. We explain how to use ordinary Boolean cubes without extending those bounds to loops or parallel edges.

Take a full uniform matching $P$ of the $N$ slots, and condition on the unordered stub pair in each transposition pair. There are $M_0=N/2$ independent orientation bits. Mark an edge place if some orientation gives a loop there. For each pair of distinct edge places mark both if some orientation makes them parallel nonloops. Declare every transposition pair touching a marked edge place unsafe. This rule is invariant under the entire cube. Fix all unsafe bits. Any resulting subcube containing a simple state is entirely simple, since every potential violation has all its participating slots fixed.

**Claim.** For every fixed simple assignment, the expected number of unsafe pairs over $P$ is $O_B(1)$.

For one edge place, an internal pairing of its two slots only permutes its labels. With no internal pairing, the partner slots are uniform distinct outside it. For each switch pattern making a change the chance to create a loop is $O_B(1/N)$ by exposing the last incoming label. Sum over the constant number of patterns and edge places.

For two edge places, consider the four slots. At most $O_B(N)$ pairs of places share a label initially, among $O(N^2)$ pairs in total. With no internal pair among the four, the outside partners are a uniform sample without replacement. A prescribed alignment of two parallel edges requires two equalities on disjoint pairs of slots. If the original labels are disjoint, each equality must involve an incoming label, and the probability for a fixed switch pattern is $O_B(1/N^2)$ by exposing a last incoming slot in each equality. For initially intersecting edges at least one such equality is necessary by simplicity, giving $O_B(1/N)$. With exactly one internal pair, an event of probability $O(1/N)$, initially disjoint labels stay distinct under the internal permutation alone. At least one incoming match is still needed with conditional probability $O_B(1/N)$. For initially intersecting edges bound that conditional probability by one. Two internal pairs have probability $O(1/N^2)$. There are only constantly many alignments and patterns. Summation proves the claim, as each witness marks at most four transposition pairs.

Select the active $k$-subset independently of the orientations. Given simplicity the probability it hits any unsafe pair is $O_B(k/N)$ by the claim. Discard all such choices. For clarity, conditioning a uniform assignment on simplicity is uniform on each simple subcube after fixing the matching, unordered pairs and unsafe bits. The active subset was sampled independently, so estimates averaged over choices avoiding unsafe pairs may use **unconditional** inclusion probability $k/M_0$ as an upper bound for the joint event of avoidance and inclusion of any particular bit.

Each residual row restricted to such a cube depends on at most $3B$ bits. Each of its stubs has a bit deciding its position and at most two bits deciding its potential neighbors at the opposite slots. Previously exposed entries are fixed. Therefore a score on the cube has multilinear degree at most $r=3BD$. The same conclusion would hold if imposed directly on these restrictions.

## 6. Proof of Theorem 2

### 6.1. A common center and the second-moment estimate

On active choices avoiding unsafe pairs let $g$ be the mean vector over all active orientations with other orientations fixed. This is common to both endpoints. Test for simple success, avoidance, and
$$
                              \|f(x)-g\|_2^2\le aL/8 .
$$
If both pass then $\|f(x)-f(y)\|_2^2\le aL/2$. A changed membership correct with unit margin at both ends contributes at least 4. Thus $|I_x\triangle I_y|\le (a/8+2b)L$, sufficient by truncation.

On the simple cube use independent signs for bits. The products of distinct signs form an orthonormal basis by independence and counting. Averaging over active bits removes precisely monomials touching the active set. The expected squared distance to $g$ over uniform orientations is the sum of squared coefficient norms removed. Each monomial is touched with probability at most $rk/M_0$. Consequently the expectation with the avoidance indicator, conditional on the transcript and simplicity, is at most
$$
          (rk/M_0)\,\mathbb E[\|f\|_2^2\mid\text{transcript, simple}].
$$
Markov's inequality, (12), the unsafe cost and (7) now give (3) upon averaging, including (6). For bounded $M_2$ take $k$ a sufficiently large constant times $\log(en/D)$ rounded up when $D=o(n)$.

### 6.2. Pointwise stability for uniformly bounded scores

Use the same test. Fix a simple endpoint and a matching $P$. On its simple cube freeze unsafe bits even if chosen, and for integer $0\le j\le M_0$ define $Q(j)$ as the expected squared distance from the original score vector after choosing $j$ pairs uniformly and independently refreshing the selected safe bits. This means the subset is uniform of size $j$ and the replacement bits are independent. We have
$$
  Q(0)=0,\qquad 0\le Q(j)\le4Mn,\qquad \deg Q\le 2r .
$$
Indeed expand the squared distance in sign monomials. A monomial on $s'$ safe bits survives in expectation with factor $\binom{M_0-j}{s'}/\binom{M_0}{s'}$, polynomial in $j$.

For completeness a polynomial $Q$ of degree at most $t\ge1$ on $[0,M_0]$ satisfies $\sup|Q'|\le (4t^2/M_0)\sup|Q|$. On $[-1,1]$ interpolate at $x_i=\cos(i\pi/t)$ for $0\le i\le t$. The Lagrange basis derivatives at 1 have signs $(-1)^i$ by the product formula (the first derivative for $i=0$ is positive). Their absolute sum equals the derivative at 1 of the polynomial $\cos(t\arccos x)$, namely $t^2$ by taking the limit. This is a polynomial by the cosine recurrence. Reflect for the other endpoint. At any point use it as endpoint of a subinterval of length at least $M_0/2$ and rescale. If $t^2\le M_0/4$, comparison to the nearest grid point then bounds $\sup|Q|$ by twice the grid maximum. With $t=2r$ this gives
$$
                       Q(k)\le 32 M n\, t^2 k/M_0 .
$$

For $M$ below $\rho/2$ there is no success by the margin. Otherwise if $t^2>M_0/4$ the exponent in (4) is bounded by a constant depending only on $d,\varepsilon$, so the result follows by increasing $C$. In the remaining case choose $k=\lfloor\lambda n/(1+M D^2)\rfloor$ with small constant $\lambda>0$ and handle zero as in §4. On avoiding unsafe bits the squared distance to $g$ is bounded by the mean squared distance to the refreshed score by Jensen. Thus at any fixed successful input the discarded fraction is at most $O_B(k/N)+8Q(k)/(aL)$ after averaging over matchings, using the uniform upper bound on $Q(k)$. Make it at most $1/2$. The same conditional square argument as in §4 gives (4). Here $M$ is a common bound for all coin choices.

### 6.3. Signs without margins

Use the vector of predicted signs $F_v=2{\bf1}_{f_v\ge0}-1$ in place of scores in §6.1. It has unit margin on the required coordinates. For a Boolean sign function $H$ on an orientation cube let $\mathcal I(H)$ be its total influence, the sum over bits of the probability of a change on flipping the bit. In the sign basis
$$
                        \mathcal I(H)=\sum_A |A|\widehat H(A)^2
$$
by taking squared half-differences. Thus the expected squared distance to the center, including avoidance, is bounded by $k/M_0$ times the sum of the total influences of all $n$ predicted signs, averaged over the simple cubes.

Here is a short proof of the elementary sensitivity estimate (see also [Bounding the Sensitivity of Polynomial Threshold Functions](https://arxiv.org/abs/0909.5175)). Pad to $M_0$ variables with dummy bits. Let $I_r$ be the maximal total influence of signs of degree at most $r$ on this cube. For $H=\mathrm{sign}(p)$ and multilinear $p$, put $H_i=\mathrm{sign}(\partial_i p)$ with ties positive. Since a sign change in bit $i$ has direction $H_i$, conditioning on the other bits gives
$$
 \mathcal I(H)=\mathbb E H(x)\sum_i x_i H_i(x).
$$
By Cauchy–Schwarz the square is bounded by $M_0+\sum_{i\ne j}\mathbb E x_i x_j H_i H_j$. Conditional on the other bits, the product term factors into the half-difference of $H_i$ in $j$ and that of $H_j$ in $i$, since $H_i$ is independent of $x_i$. Its absolute value is at most the indicator that $H_i$ changes with $j$. Thus $I_r^2\le M_0(1+I_{r-1})$, and $I_0=0$ yields $I_r\le2M_0^{1-2^{-r}}$ by induction.

Apply (12) to get $C[e^{-ck}+k/N+k M_0^{-2^{-r}}]$ on each admissible transcript, with $C,c$ independent of $r$. Average using (6) and (7). This proves (5) by taking $k$ a sufficiently large constant times $\log n$. It still vanishes for $D=o(\log\log n)$ since $2^r=(\log n)^{o(1)}$. Optionally, [Theorem 2 of arXiv:1210.1283](https://arxiv.org/abs/1210.1283) gives $I_r\le M_0^{1/2}(\log M_0)^{O_r(1)}$ for fixed $r$ and hence the sharper rate stated after (5). Ties can also be removed by a sufficiently small positive shift on each finite cube.

## 7. Proof of Theorem 3

### 7.1. Compressing a fitted rule

Fix the graph and features for now. On any nonempty finite set of vertices, each attainable sign pattern $y_i\in\{-1,1\}$ can be made strict by a small positive change of the intercept and then rescaled to satisfy $y_i\langle z_i,w\rangle\ge1$. Among feasible weights take the one of smallest Euclidean norm. It exists by compactness after intersecting with a sufficiently large closed ball. It is in the span of the rows of the tight constraints. Indeed, shrinking any nonzero orthogonal component a little preserves tight equalities and all finitely many strict inequalities, and decreases the norm.

Choose a basis of those rows, write $Z$ for the matrix of the corresponding **unsigned** features, $y$ for the column of their signs, and $s$ for the number of rows, $1\le s\le p$. Then $Zw=y$ and $w$ lies in the row span, giving $w=Z^\top(ZZ^\top)^{-1}y$. The signs of its predictions equal those of the polynomial scores
$$
                g_v=z_v^\top Z^\top\operatorname{adj}(ZZ^\top)y
                \tag{13}
$$
because the Gram determinant is positive. Here $\operatorname{adj}$ denotes the adjugate. This expression defines scores on *all* graphs when indices and signs are fixed, including graphs where the chosen rows are dependent. Products of sums of functions of at most $D$ rows expand by taking unions of row sets. Thus (13) has the form in Theorem 2 with parameter at most $2sD$, since its feature degree is at most $2+2(s-1)$. On $u$ fixed vertices the number of attainable patterns is at most $(2u+1)^p$, by encoding the signed basis as a padded list. No bound on the number of possible real weights is needed.

### 7.2. Reducing the list before the union bound

Fix a witness to (Fit) on each graph where possible, independently of an auxiliary sample. Write $\xi=b\rho/2$. Sample
$$
        t=\left\lceil \xi^{-1}\big(p\log(2n+1)+\log 2\big)\right\rceil
$$
vertex indices uniformly with replacement, independently of the graph and all algorithms. Label them by the witness classifier. Conditional on this graph, the probability any classifier agreeing on the sample disagrees with that classifier on more than $\xi n$ vertices is at most $(2n+1)^p e^{-\xi t}\le1/2$. Apply §7.1 to the sample. Its compressed rule agrees there and is itself a linear classifier on the full vertex set. Thus with probability at least $1/2$ some signed list drawn from the sample gives (13) whose positives differ from the witness independent set by at most $bL$.

Now fix just the sampled **indices**, and enumerate $(2t+1)^p$ or fewer signed lists, ignoring the empty list. These candidates are fixed schemes on random graphs, all signs included. For each candidate the successful set of graphs can be defined by existence of an independent set with the allowed error, choosing any witness there. We can use §6.3 because it never required the witness itself to be computed by the score function. Consequently the probability in Theorem 3 is at most
$$
  2(2t+1)^p\, C\left(e^{-ck}+ k/n + k n^{-2^{-6BpD}}\right)
  \tag{14}
$$
by averaging over the sampled indices, using $M_0\ge n$ for large fixed $d$. For $pD=o(\log\log n)$, take $k=\lceil A\log n\rceil$ for a sufficiently large constant $A$. The log list size is $O(p\log(p\log n))$, whereas $2^{-6BpD}\log n=(\log n)^{1-o(1)}$. This proves the self-contained assertion.

For the optional strengthening use [Theorem 2 of arXiv:1210.1283](https://arxiv.org/pdf/1210.1283) directly on the simple cubes. For degree $r\ge2$ on $M_0$ variables the total influence bound is
$$
     \sqrt{M_0}\,(\log M_0)^{O(r\log r)}2^{O(r^2\log r)} .
$$
For $r=6BpD=o(\sqrt{\log n/\log\log n})$ this is $n^{1/2+o(1)}$. Substitution in §6.3 replaces the last term of (14) by $k n^{-1/2+o(1)}$, and the list size is $n^{o(1)}$. This gives the stated rate.

## 8. Limits of the result

The common transcript exposes a linear number of rows at fixed $d$, with a small coefficient. Extending it to an arbitrary unrestricted preprocessing pass would invalidate the argument, since the residual conditional graph could then be deterministic. The proof also needs a mechanism for two successful endpoints of one transition to have close outputs. Arbitrarily large shared memory computed from all rows or a high-degree map can defeat this step. No relationship forcing either restriction from a polynomial running time is assumed or proved. The original yes-or-no problem therefore remains open.
