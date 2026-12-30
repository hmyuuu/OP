# A sharp sensitivity barrier for independent sets in linear regular hypergraphs

**PC-14517 (PC-014517) · Partial Result**

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## 1. Statement

Write $k=r+1$, where $r\ge2$ is fixed, and put

$$
 L=\frac{\log d}{r},\qquad \rho=(L/d)^{1/r}.
$$

All logs are natural. Fix $0<\epsilon\le 1/2$. Take $d$ sufficiently large depending on $r,\epsilon$, then $n$ sufficiently large depending on $r,\epsilon,d$, with $k\mid nd$. Constants $c,C>0$ below may depend on these three fixed parameters and may change between displays. The input is uniform over **labelled linear $d$-regular $k$-graphs on $[n]$**. This class is nonempty for all such orders, as proved below. Set

$$
 N=nd,\qquad a=1+\epsilon,\quad s=\lceil a\rho n\rceil,\qquad h=\epsilon/4.
$$

Success means returning an independent set of size at least $s$. Smaller positive choices of $\epsilon$ cover arbitrary larger improvements.

One step of the input walk holds with probability $1/2$. Otherwise choose two incidences independently and uniformly with replacement and exchange their vertex endpoints. Reject a result outside the class by staying put. Write $H,H'$ for a stationary step. Thus a move modifies at most two edges. For any algorithm, even computationally unbounded, let $\mu_H$ denote its output law on subsets, encoding an explicit failure as the empty set. Define

$$
 S=\mathbb E_{H,H'} \min_{(A,B)\,\text{coupling of }\mu_H,\mu_{H'}}
                  \mathbb E |A\triangle B|.
$$

The minimization is separate for each pair of inputs. Write $p$ for the joint success probability over the input and any algorithmic randomness.

**Theorem 1 (sensitivity and locality).** We have

$$
 \boxed{\quad p\le C S/n+\exp(-cn).\quad}                                      \tag{1}
$$

If for every step a coupling exists with $|A\triangle B|\le B_0$ almost surely, where $1\le B_0\le h\rho n/4$, then

$$
                    p\le \exp(-c n/B_0).                                      \tag{2}
$$

In particular, constant success forces $\Omega(n)$ mean Hamming change even under optimal coupling. No consistency among the pairwise couplings is required.

For a radius-$t$ message-passing rule, take one hop to traverse a hyperedge. Allow arbitrary fixed IDs and shared randomness independent of the instance. More generally, suppose the joint output law on any set of vertices depends only on their labelled radius-$t$ views. With $b=r(d-1)>1$, such a rule has

$$
                 p\le \exp(-c n/b^t)\qquad\text{if } b^t=o(n).                 \tag{3}
$$

In particular $t\le(1-\delta)\log_b n$ gives $\exp(-\Omega(n^\delta))$ for fixed $0<\delta<1$. The joint-law assumption concerns all subsets, not just individual marginals. A global selection among $M$ such candidate sets has success at most $M$ times the bound if it must return one of them.

**Theorem 2 (polynomial scores on the promise).** Use edge indicators as coordinates. A randomized vector $F$ of real polynomials of total degree at most $D$ has coefficients independent of the input, possibly correlated with one another. Suppose

$$
                   \mathbb E\|F(H)\|_2^2\le \xi n .
$$

Only the promised distribution enters this normalization. Count a success whenever **there exists** an independent set $A$ of size at least $s$ such that at most $\eta n$ vertices violate the following requirements,

$$
        F_v\ge1\quad(v\in A),\qquad F_v\le1/2\quad(v\notin A),
        \qquad 0\le\eta\le h\rho/8.
$$

Even with this latitude,

$$
                   \boxed{\quad p\le C\xi D/n+\exp(-cn).\quad}                 \tag{4}
$$

This covers exact Boolean outputs and rounding that allows a small ambiguous band population and a small number of repairs, within the combined budget. The same bound, with different constants, holds if a set is formed using fresh independent uniform $[0,1]$ thresholds on the scores and an arbitrary repair changes at most $h\rho n/16$ bits. We also allow polynomials in the more informative permutation matrix of a uniformly presented configuration conditional on validity (§2).

In particular for bounded normalization, degree $o(n)$ gives $o(1)$ success. Conversely, for the target $(1-\epsilon)\rho n$ a constant-radius randomized rule with Boolean polynomial outputs of degree bounded in terms of $r,d,\epsilon$ succeeds with probability tending to one (§9). This identifies the leading constant for these restricted models.

**Corollary 3 (centralized circuits).** Suppose the $n$ output bits are computed from the edge indicators by a circuit of size $M$ and depth $q$ of unbounded fan-in AND and OR gates, with literals of either sign. Here size counts gates, depth counts AND/OR layers, and constants and input-independent random bits are allowed. Set $W=\lceil\log_2(4N^2(M+n^k+1))\rceil$. Then

$$
                      p\le C(64W)^q/n+e^{-cn}.                                \tag{C}
$$

In particular polynomial size and success bounded away from zero require depth at least $(1-o(1))\log n/\log\log n$. These circuits can read the entire input. The proof in §8.1 uses random restrictions on the same families of valid switches.

**Scope.** This resolves a restricted algorithmic direction of the [card](https://openrsi.foundation/openrsi-physics/commons/p/PC-014517/). It does not bound unrestricted polynomial time or give an upper bound of $(1+o(1))\rho n$ on the independence number. All upper bounds concern success on a specified distribution supported entirely on the promise, hence also constrain worst-case guarantees. The order of limits matters.

### Relation to the literature

* [arXiv:2611.20167](https://arxiv.org/pdf/2611.20167), Theorems 1.1–1.3, the deterministic algorithm discussion on p. 5 and the Concluding Remarks on p. 156, gives the benchmark and asks the question. See also [arXiv:2606.18171](https://arxiv.org/abs/2606.18171), Theorem 1.1, for uncrowded inputs.
* Counting vertices outside the preceding sets in a tuple follows the multi-overlap method. [arXiv:2404.03842](https://arxiv.org/pdf/2404.03842), Theorem 1.6 and §3, proves a low-degree obstruction for independent Bernoulli hyperedges. That theorem uses a small failure probability hypothesis. Conditioning that model on exact regularity cannot simply transfer such a result.
* [arXiv:2501.06427](https://arxiv.org/pdf/2501.06427), Lemma 3.1 and §3.3.1, develops the reversible-chain method for strong hardness, including independent sets in sparse $G(n,d/n)$ graphs. We use the same spectral principle. For earlier graph-local bounds see [arXiv:1402.0485](https://arxiv.org/abs/1402.0485). The tree greedy computation in §9 is included for sharpness and is related to [arXiv:2005.00064](https://arxiv.org/abs/2005.00064).
* For related sensitivity and locality lower bounds for graph optimization see [Sensitivity Lower Bounds for Approximation Algorithms](https://noahrfleming.github.io/papers/Sensitivity.pdf), especially Corollary 6.8 and §8. Here the perturbation preserves regularity and linearity, and the target uses the absolute density of the card.
* The Boolean-cube ingredient of §8.1 is classical. See [The average sensitivity of bounded-depth circuits](https://www.sciencedirect.com/science/article/pii/S0020019097001312). We include an elementary version to specify the depth dependence and its transfer to this promise.
* The proposed contributions here are the overlap estimate uniform in the spacings of a **linear regular** switch walk, the quantitative success bound from returning to successful states, and the degree estimate using only the norm on valid configurations. Together they give (1)–(4) and the circuit bound (C). The cited results provide context. No hardness conjecture, asymptotic enumeration theorem, or result about the typical maximum independent set is assumed.

## 2. Configurations and safe switches

Use $N$ slots partitioned into $N/k$ labelled blocks of $k$ slots. Place the $N$ distinct stubs $(v,i)$, $v\in[n]$, $1\le i\le d$, in them by a uniform permutation $X$. Its bipartite incidence multigraph joins each block to the vertices of its stubs. Validity means no parallel incidences and no 4-cycle. This is exactly the promise, since $k\ge3$. Each valid hypergraph has
$(N/k)!(k!)^{N/k}(d!)^n$ presentations. Uniformity conditional on validity follows.

Here is a short justification that the validity probability stays bounded below for fixed $d,k$. Count cycles of length $2\ell$, $\ell=1,2$, with individual stubs and slots distinguished, a double incidence counting as a 2-cycle. Their respective means are

$$
 \frac{(n)_\ell(N/k)_\ell[(d)_2(k)_2]^\ell}
 {2\ell (N)_{2\ell}}\ \longrightarrow\
 \lambda_\ell=\frac{[(d-1)(k-1)]^\ell}{2\ell},
$$

where $(x)_j$ is the falling factorial. Choose ordered vertex and block lists, choose two ordered half-edges at each, and divide by the $2\ell$ traversals starting on the vertex side. For the $j$-th factorial moment of the total cycle count, vertex-disjoint tuples similarly contribute $(\lambda_1+\lambda_2)^j+o(1)$. Every consistent overlapping tuple of distinct cycles has a union with more edges than vertices, counting both sides. A component containing two different cycles has cycle rank at least two. Each of finitely many types with $v$ vertices and $e$ incidences contributes $O(n^{v-e})$, since its specified matches have probability $1/(N)_e$. Inconsistent tuples contribute zero. Applying the two finite inclusion-exclusion truncations and then increasing the truncation order gives validity probability tending to $\exp(-\lambda_1-\lambda_2)>0$.

Let $P$ be the lazy transposition kernel on all permutations, using the coin and two independent uniform slots of §1. Let $R$ be the rejection walk on valid permutations. Both are symmetric, with their respective uniform stationary laws. The projection of $R$ gives the walk of §1. We will use a uniform constant $C_0=C_0(d,k)$ in two ways.

**Safe-switch observation.** Fix a valid permutation and some disjoint pairs of slots such that every subset of their switches is valid. Form the union of all possible incidences, keeping the original options and adding the crossed options. Its maximum degree is at most $\Delta=2\max(d,k)$. For two unused slots, if the two endpoint sets of their original incidences are at graph distance greater than 3 in this union, their switch may be added to the family.

Indeed, for any preceding choice remove the two original incidences $(u,A),(v,B)$ and insert $(u,B),(v,A)$, with capital letters denoting blocks. The four endpoints are distinct. A parallel incidence or a 4-cycle involving just one new incidence would supply a path of length 1 or 3 between the two endpoint sets. A 4-cycle using both new incidences would require both removed incidences, absent because the preceding choice was valid and the slots were unused. This proves the observation.

For fixed first slot at most $C_0=2\Delta(1+\Delta+\Delta^2+\Delta^3)$ second slots are too near, by counting incidences at vertices of the two balls. In particular a step of $P$ from validity exits with probability at most $C_0/N$. Since its holding probability is at least $1/2$, on valid states

$$
                 R(x,y)\le(1+2C_0/N)P(x,y).                                   \tag{5}
$$

The same comparison for powers has the factor raised to the power, by summing over paths.

## 3. A comparison uniform over arbitrary time gaps

We need an upper bound with subexponential loss even for very long gaps. For each integer $t\ge1$ there is a random slot permutation $\sigma_t$, independent of the initial assignment, such that uniformly on valid $x,y$,

$$
                 R^t(x,y)\le e^{o(n)}\Pr(x\sigma_t=y).                         \tag{6}
$$

Here $x\sigma$ denotes moving the entries by the slot permutation. The error is uniform in $t$.

Take $T_0=\lceil N(\log N)^6\rceil$. Up to $T_0$ use (5) and the product of the $P$-increments. For longer gaps we give a direct pointwise estimate. Couple two $P$-walks $X,Y$, starting from a fixed permutation and a uniform permutation. Use the same coin and on an active step use $(i,j)$ for $X$ and $(i,\pi(j))$ for $Y$, where $Y_{\pi(j)}=X_j$ before the step. Each marginal is correct. Position $i$ agrees afterwards, including coincident indices. If $j$ agreed then $\pi(j)=j$ and the number of disagreements is unchanged. If $j$ disagreed then $\pi(j)$ also disagreed, so the count cannot increase, and falls by at least one if $i$ disagreed too.

While the count exceeds $q=\lceil N/(\log N)^2\rceil$, the chance of a drop is at least $1/(2(\log N)^4)$. Thus the probability of still exceeding $q$ at $T_0$ is bounded by the probability of fewer than $N$ successes in $T_0$ independent trials of this last probability. This domination follows by thinning the conditional drop events until the target is reached and continuing with independent trials thereafter. The mean is at least $N(\log N)^2/2$, giving $\exp(-\Omega(N(\log N)^2))$ by the binomial lower tail bound. A radius-$q$ Hamming ball of permutations contains at most $(q+1)N^q=e^{o(n)}$ permutations. Consequently

$$
 P^{T_0}(x,y)\le (q+1)N^q/N!+\exp(-\Omega(N(\log N)^2))
             \le e^{o(n)}/N!.
$$

Apply (5) over the last $T_0$ steps of the $R$-walk and average over their starting state. This proves (6) with uniform $\sigma_t$ in the long case. All subexponential losses use fixed $d,k$.

It follows that at any fixed number of specified increasing times the joint law of the stationary $R$-walk is dominated by $e^{o(n)}$ times the law obtained from a uniform unrestricted initial assignment and independent slot permutations in the successive gaps. This uses §2 for the initial comparison and multiplies (6) only once per gap. Conditioning on the latter permutations **in the dominating model** leaves one uniform assignment observed through several partitions of the same slots.

## 4. A forbidden tuple across partitions

Choose a fixed integer $m\ge2$ so large that

$$
          (m-1)h\big((a-2h)^r-1\big)>a+1.                                    \tag{7}
$$

For arbitrary fixed increasing times $t_1,\ldots,t_m$, we bound by $e^{-c_1 n}$, uniformly in the times, the probability of finding sets $I_j$ of size $s$, each independent at its respective time, with

$$
        h\rho n\le u_j:=|I_j\setminus\textstyle\bigcup_{i<j} I_i|
                    \le2h\rho n\qquad(2\le j\le m).                           \tag{8}
$$

Here $c_1>0$ depends only on $r,d,\epsilon$. Independence on an unrestricted configuration means that no block has every entry in the set.

By (6) it suffices to use any $m$ fixed partitions of the $N$ slots into blocks of size $k$ and a single uniform stub assignment. First fix the vertex sets. Color a stub by the vector of memberships of its vertex in the sets $I_j$. Under uniform placement the colors are i.i.d. from their empirical frequencies conditioned on their exact counts. This conditioning costs at most $(N+1)^{2^m}$ in a probability upper bound. Indeed the prescribed counts are a multinomial mode, since moving one unit from a count above its prescription to a deficient one increases the probability by the factorial formula. Zero-frequency colors can be dropped. There are at most that many count vectors.

Under i.i.d. colors take one bad event per block of partition $j$. It requires all entries in $I_j$ and at least one in $I_j\setminus\bigcup_{i<j}I_i$. Put $u_1=s$ and $z=s/n$. Its probability is

$$
                       q_j=z^k-(z-u_j/n)^k.
$$

Independence at all times excludes all these events. Each event shares slots with at most $B=k(m-1)$ others. If the same block occurs in two partitions the corresponding events are disjoint, by the fresh entry required at the later time. Two different intersecting blocks have at least $k+1$ slots in their union. For each such slot pick one of the blocks containing it. The joint event requires membership in that block's specified set of frequency $z$, so its probability is at most $z^{k+1}$.

For clarity, the needed avoidance estimate does not require increasing events. When $2Bz^k\le1/2$, for any event $E$ and any list of other events conditioned absent,

$$
 \Pr(E)-2Bz^{k+1}\ \le\ \Pr(E\mid\text{list absent})\ \le\ 2\Pr(E).           \tag{9}
$$

For the upper bound, induct on the list size. Separate it into neighbors and nonneighbors. Given the nonneighbors absent, $E$ has unchanged probability, and absence of all the neighbors has probability at least $1-2Bz^k$ by induction and a union bound if any neighbors are present. This also establishes positivity by adding events one at a time, with $2z^k<1$. For the lower bound, still conditioned on absence of the nonneighbors, subtract from $\Pr(E)$ the joint probabilities with each listed neighbor $F$. To bound each, remove from that conditioning the at most $B$ events meeting $F$. Those left avoid both supports, and restoring the removed conditions costs a factor at most two by the upper bound and a union bound. The joint term is thus at most $2z^{k+1}$. Dividing the resulting nonnegative joint probability by a denominator at most one proves the lower bound, trivially also when the displayed lower estimate is negative.

Expose absence successively and use $1-x\le e^{-x}$. The logarithm of the fixed-tuple probability, including the type cost, is at most

$$
 2^m\log(N+1)-\frac Nk\sum_{j=1}^m q_j
                  +\frac Nk\,2mBz^{k+1}.                                     \tag{10}
$$

For $j\ge2$, the mean value bound and $d\rho^r=L$ give

$$
                 \frac Nk q_j\ge d(z-u_j/n)^r u_j
                             \ge L(a-2h)^r u_j .
$$

Drop the first saving. For given $u_j$ the tuple count is at most

$$
                  {n\choose s}\prod_{j=2}^m 2^{ms}{n\choose u_j}.
$$

The old part is chosen from at most $ms$ vertices. Using $\log(1/\rho)=L-(\log L)/r\le L$, its log count is bounded by

$$
         (s+\textstyle\sum_{j\ge2}u_j)(L+\log(e/h))+(m-1)ms\log2 .
$$

There are only $(n+1)^{m-1}$ size choices. After division by $n\rho L$, the error term of (10) tends for fixed $d$ to $2mBa^{k+1}\rho/k$. The extra entropy terms contribute $O_{m,h}(1/L)$ in this limit. Hence the upper limit of the normalized log union bound is at most

$$
           a-(m-1)h((a-2h)^r-1)+O_{m,h,k}(1/L+\rho).
$$

This is strictly negative for all sufficiently large $d$ by (7). The proof includes partitions with identical blocks or arbitrary partial overlaps. The loss in (6) does not change the conclusion.

## 5. Separation from an earlier small universe

Uniformly from **any** valid starting assignment, for any fixed $U\subseteq[n]$ of size at most $ms$, after any $t\ge4N$ steps of $R$ the probability that $U$ contains an independent set of size $w=\lceil s/2\rceil$ is at most $e^{-c_2 n}$. It suffices to prove this for the last $4N$ unrestricted steps, since (5) costs only a constant for these steps.

Fix a $w$-set $W\subseteq U$. Mark its $M=dw=xN$ slots at the beginning of those steps, $x=w/n$, and denote that initial slot set by $A$. Let $Z$ be the number of its stubs back in $A$ at the end. A slot's expected occupancy evolves toward $x$ with multiplier $1-1/N$ per lazy step, by conditioning on the chosen indices. Thus

$$
       \mathbb E Z=M[x+(1-x)(1-1/N)^{4N}]\le M/4
$$

for $x\le1/8$. Changing a single step changes at most four final positions because subsequent permutations preserve Hamming distance. Bounded differences gives

$$
                   \Pr(Z>M/2)\le \exp(-M^2/(512N)).
$$

Here and below the bounded differences estimate for independent inputs with coordinate ranges $c_i$ is $\exp(-2t^2/\sum c_i^2)$ for an upward deviation $t$. It follows by exposing the inputs successively, using the conditional centered exponential moment bound $\exp(\lambda^2 c_i^2/8)$ for each martingale increment and optimizing $\lambda$. The moment bound follows by integrating the second derivative of the log moment generating function, a tilted variance at most $c_i^2/4$. The binomial tail in §3 also follows by applying Markov's inequality to $e^{-X}$ for a binomial $X$ of mean $\mu$, using $\mathbb E e^{-X}\le e^{-(1-e^{-1})\mu}$ at $X\le\mu/2$.

Given $Z\le M/2$ and its exact value, the occupied slots outside $A$ are uniform of size $M-Z$, by permutation symmetry within $A^c$. At least $N/k-M\ge N/(2k)$ whole blocks lie outside $A$ for large $d,n$. Compare to independent Bernoulli slots there with parameter $(M-Z)/(N-M)\ge x/2$, conditioning on their total, a mode as in §4. The chance of avoiding all these whole blocks is at most

$$
                 (N+1)\exp\big[-N(x/2)^k/(2k)\big].
$$

There are at most $2^{ms}$ choices of $W$. Relative to $n\rho$, the two savings in the exponents have limiting coefficients $d\rho a^2/2048$ and $L(a/4)^k/(2k)$. Both diverge with $d$, whereas the cost tends to $ma\log2$. This proves the claim.

## 6. From forbidden tuples to a success bound

Use any stationary finite reversible chain $Y$ with a configuration coordinate $X$ which evolves by $R$ even conditional on the full past of $Y$. The stationary marginal of $X$ must be uniform on valid assignments. We will use either $R$ itself or a lift carrying random output sets. Write $\pi$ for the stationary law on the full states. Discard states of zero stationary probability. A set $G$ of successful states is equipped with a deterministic choice $I(y)$ of an independent $s$-set on each $y\in G$. Put $p=\pi(G)$.

**Path bound.** There are $\beta,\gamma>0$ such that, up to time $\lfloor e^{\beta n}\rfloor$, the probability of a sequence of successful checkpoints

$$
 0=t_0<t_1<\cdots<t_J,\quad
 |I(Y_{t_{i+1}})\triangle I(Y_{t_i})|\le h\rho n                              \tag{11}
$$

is at most $e^{-\gamma n}$ whenever $J\ge4N(m-1)$. There is no additional restriction on the gaps.

To see this, exclude first the tuples in §4 over all choices of $m$ times. Next, for all choices of $j\le m-1$ earlier successful times and one later time at least $4N$ beyond the last of them, exclude the event that the union of their $j$ chosen sets contains an independent $w$-set at the later time. At fixed times condition on the entire history through the last earlier time. The union is then fixed and §5 applies by the projection property. The total cost of both exclusions is bounded by
$m(1+\lfloor e^{\beta n}\rfloor)^m e^{-\min(c_1,c_2)n}$.
Choose $\beta$ sufficiently small. This union argument handles times selected after seeing the path.

On the complement start with $I(Y_0)$. After selecting a checkpoint, let $U$ be the union selected so far. By the $4N$-th subsequent checkpoint at least $4N$ steps have elapsed. At that end the independent set has fewer than $w$ vertices in $U$, so more than $h\rho n$ are new. At the selected checkpoint the new count was zero. Take the first crossing of $h\rho n$, which has at most $2h\rho n$ new vertices by (11). Repeating at most $m-1$ times produces (8), a contradiction. The same argument works with fewer checkpoints provided each selection still has a checkpoint at elapsed time $4N$ or more within its allotted next group. In particular for spacing $\ell$ it suffices to have $J\ge(m-1)\lceil4N/\ell\rceil$.

**Return argument.** Suppose $f$ is a Euclidean vector on the full state space, and for successful $y,y'$,

$$
    \|f(y)-f(y')\|_2^2\le\theta n
          \ \Longrightarrow\ |I(y)\triangle I(y')|\le h\rho n                 \tag{12}
$$

for a fixed $\theta>0$. Then

$$
            p\le C\,\mathbb E_\pi\|f(Y_1)-f(Y_0)\|_2^2/(\theta n)+e^{-cn}.     \tag{13}
$$

Here is the argument including the cost of gaps between successes. Assume $p>0$. Denote by $\tau$ the first positive return to $G$ and by $Q$ the return kernel on $G$. Every starting state in $G$ returns almost surely by finite reversibility on its component. Path reversal gives detailed balance with the restriction of $\pi$. We need two inequalities,

$$
 \sum_{y\in G}\pi(y)\mathbb E_y\tau\le1,\qquad
 \sum_{y\in G}\pi(y)\mathbb E_y\|f(Y_\tau)-f(y)\|^2
       \le\mathbb E_\pi\|f(Y_1)-f(Y_0)\|^2.                                  \tag{14}
$$

For the first, sum the probabilities of $Y_0\in G,\tau>t$ for $t\ge0$. By stationarity in a two-sided chain these become disjoint events specifying the last visit through time zero. For the second, extend $f|_G$ to a function $g$ by taking the expected boundary value at first hit, and set it to zero on components missing $G$. With $K$ the chain kernel, $(1-K)g=0$ off $G$ and $(1-K)g=(1-Q)f|_G$ on $G$. Hence the left side of the second inequality is $2\langle g,(1-K)g\rangle_\pi$. The cross term with $f-g$ vanishes, and $1-K$ is positive semidefinite by the squared-difference identity. This proves (14).

Let $J=4N(m-1)$, even, and $H_*=\lfloor e^{\beta n}/J\rfloor$. Keep in $Q$ only returns taking at most $H_*$ steps with endpoint squared change at most $\theta n$. Call this substochastic kernel $Q_*$. Both restrictions are symmetric under path reversal. In the inner product for $\pi(\cdot\mid G)$, set $\kappa=\langle1,Q_*1\rangle$. By (14),

$$
       p(1-\kappa)\le 1/H_*+\mathbb E_\pi\|f(Y_1)-f(Y_0)\|^2/(\theta n).
$$

The probability of starting in $G$ and making $J$ consecutive retained returns is

$$
          p\langle1,Q_*^J1\rangle\ \ge\ p\kappa^J.
$$

This follows by spectral decomposition and convexity of $x^J$ on the real line for even $J$. By (12) and the path bound the probability is at most $e^{-\gamma n}$. Either $p\le e^{-\gamma n/2}$ or $\kappa\le e^{-\gamma/(8d(m-1))}<1$. Since $1/H_*$ is exponentially small this proves (13). This is where the linear dependence on the mean squared change enters.

## 7. Arbitrarily coupled outputs

For valid configurations $x,x'$ joined by $R$, choose a coupling $\nu_{xx'}$ of the two output laws, using the transpose for the reverse step and the identical coupling for a hold. On states $(x,A)$ with positive conditional mass, take transition

$$
       R(x,x')\,\nu_{xx'}(A,B)/\mu_{H(x)}(A)
          \quad\text{to }(x',B).
$$

The joint stationary law is uniform on configurations times their conditional output laws. Detailed balance is immediate from symmetry, and summing over $B$ gives $R(x,x')$ irrespective of $A$. Thus the path bound applies to this lift. This construction does not require a joint random seed realizing all couplings.

Take the successful states from §1, and $I$ the first $s$ elements in vertex order of the output. Truncation of two sets of size at least $s$ increases symmetric difference by at most a factor two. Indeed deleting an element and filling its place, or inserting one and evicting the last, changes at most two entries. Go by single insertions to the union and then by deletions to the other set. With $f(x,A)=\mathbf{1}_A$, condition (12) holds for $\theta=h\rho/2$. Taking minimizing couplings and using (13) proves (1).

For (2) use the almost surely bounded couplings instead and take
$\ell=\lfloor h\rho n/(2B_0)\rfloor$. At successive observations $\ell$ steps apart, even if there are intermediate failures, the full outputs change by at most $\ell B_0$. Thus when both observations succeed the truncated sets change by at most $h\rho n$. The lifted chain $K$ is lazy since holds keep the output, hence positive semidefinite by writing $K=(1+K')/2$ with $K'$ reversible stochastic. For $J$ the least even integer at least $(m-1)\lceil4N/\ell\rceil$, the probability of success at all $J+1$ observations is at least $p^{J+1}$. In detail,
$\langle\mathbf{1}_G,K^\ell\mathbf{1}_G\rangle_\pi\ge p^2$ by the constant eigenspace and positivity. Restrict $K^\ell$ to $G\times G$ and use the same power inequality as in §6 with normalized mean at least $p$. The observation horizon is $O(n)$. The spaced path bound gives $p^{J+1}\le e^{-\gamma n}$, which implies (2) since $J+1=O(n/\ell)$ and $\ell=\Omega(n/B_0)$.

For (3) there are at most $2k$ vertices on the affected edges together. Outside the balls of radius $t+1$ about these vertices in both inputs, the views are unchanged. Each ball has size at most $1+dr\sum_{j=0}^{t}b^j$, by counting paths that do not return along the last hyperedge. Couple the identical joint marginal outside those balls exactly, then sample the remaining coordinates conditionally. This gives $B_0=O_{r,d}(b^t)$. The assertion about $M$ candidates is a union bound.

## 8. A degree bound using only valid inputs

The following step is needed because an arbitrary polynomial can be large on invalid configurations. Suppose $F$ is a vector of polynomials of degree at most $D'$ in the slot-by-stub permutation matrix evaluated on valid permutations. Then

$$
      \mathbb E_R\|F(X')-F(X)\|^2
         \le C_{d,k}\frac{D'}{N}\mathbb E_{\rm valid}\|F(X)\|^2.               \tag{15}
$$

In this section freeze any coefficients. An edge indicator on the promise is the sum over blocks and all bijections from its $k$ vertices to the block's slots of the product of the $k$ indicated vertex-presence bits in those slots. Each bit is the sum of permutation entries over the vertex's stubs. There is at most one such block and assignment, so $D'=kD$ suffices for edge polynomials.

Choose independently of the uniform valid $X$ an ordered matching $M$ of $l=\lfloor N/4\rfloor$ disjoint uniform slot pairs, sequentially without replacement. Write $X^e$ for flipping pair $e$, and call $(X,M)$ good if every subset of flips is valid. Conditional on any $X$ and first pair whose flip is valid,

$$
                    \Pr(\text{good}\mid X,e_1)\ge c_0(d,k)>0.                 \tag{16}
$$

At each subsequent step, provided goodness so far, there are at least $N/2-1$ choices of the second slot after the first, and at most $C_0$ forbidden by the sufficient distance test of §2. Multiplying $l-1$ factors of at least $1-4C_0/N$ proves (16) for large $n$.

For fixed $M$, good assignments are a union of full Boolean cubes under flipping. On each, entries of the permutation matrix are affine functions of individual switch bits or constants. In uniform sign coordinates the restriction of $F$ has a multilinear expansion in products of at most $D'$ distinct signs. Orthogonality gives

$$
   \mathbb E_{\rm cube}\sum_{e\in M}\|F(X^e)-F(X)\|^2
             =4\sum_S |S|\|\widehat F(S)\|^2
             \le 4D'\mathbb E_{\rm cube}\|F(X)\|^2 .
$$

Average over good cubes, weighted by their original masses, then over $M$. The left side with the goodness indicator is at least
$l c_0\,\mathbb E_{X,e}[\mathbf{1}_{\{X^e\ {\rm valid}\}}\|F(X^e)-F(X)\|^2]$
by pair exchangeability and (16), with $e$ uniform among distinct pairs. In this expression invalid pairs contribute zero without evaluating $F$ there. The right side is at most $4D'\mathbb E_{\rm valid}\|F(X)\|^2$. Laziness and repeated indices only decrease the one-step change. This proves (15).

For the margin rule of Theorem 2 fix a deterministic witnessing set at each success, for example the lexicographically first one, then truncate to $s$. Before truncation two witnesses differ in at most $2\eta n+4\|F-F'\|^2$ entries, by the score gap of $1/2$ outside their exceptional vertices. Thus (12) holds for $f=F$ and $\theta=h\rho/16$. Apply (13) and (15) and then average over the coefficients. This gives (4), without requiring the normalization separately for each seed.

For independent uniform thresholds $U_v$ take the bit $1_{\{F_v\ge U_v\}}$. Put $\delta=h\rho/128$. At any fixed input and scores, the number of coordinates within $\delta$ of their threshold has mean at most $2\delta n$ and exceeds $4\delta n$ with probability at most $e^{-c n}$ by bounded differences. Exclude such states from success. Freeze the thresholds and the coefficients. Between remaining successes, the raw Hamming distance is at most $4\delta n+\|F-F'\|^2/\delta^2$, using the near-threshold coordinates of the first state. Add at most $h\rho n/8$ for the two repairs and multiply by two for truncation. This gives (12) for $\theta=\delta^2h\rho/8$. Apply the same argument and average, restoring the exponentially small exceptional probability. A repair may be chosen by arbitrary search for a witness. Unrestricted discontinuous thresholding without a margin or independent threshold noise is outside the claim.

### 8.1. Applying the switch cubes to centralized circuits

For a Boolean function on a uniform cube write $\mathcal I$ for the sum over bits of the probability that flipping the bit changes the answer. A decision tree of depth $t$ gives $\mathcal I\le t$, since only queried bits can be pivotal on an input. Under a restriction leaving each bit free independently with probability $\lambda$ and fixing the rest to fair independent bits, the expected $\mathcal I$ of the restricted function equals $\lambda\mathcal I$. For each bit this follows by conditioning on it being free and then filling the other free bits uniformly.

Consider an OR of conjunctions of width at most $w\ge1$. Under a restriction with $\lambda=1/(64w)$, the probability that the following decision tree has depth at least $t$ is at most $2\cdot4^{-t}$. The dual holds by complementation. Remove inconsistent terms and duplicate literals. Take the first term not falsified, in fixed order. Return zero if none exists and one if this term is already satisfied. Otherwise query all its free bits in order, as one block, and recurse.

If depth is at least $t\ge1$, choose deterministically a path reaching that length and take whole query blocks through the first crossing. Say there are $j\ge t$ queried bits. Encode the restriction by fixing these formerly free bits block by block to satisfy their respective terms, and recording for each bit its position within its term, its answer on the chosen path and a flag ending its block. There are at most $(4w)^j$ records for fixed $j$. To decode, find the first satisfied term, read the positions of its block and replace those bits by the actual path answers. Repeat. At each stage every earlier term was already falsified by the original fixed bits or preceding path answers. The current term is satisfied because all its then-free bits are in this block. Thus decoding recovers the queried bits, which are finally set back to free. The ratio of original to encoded restriction probabilities is $(2\lambda/(1-\lambda))^j$. Summing over records and lengths bounds the tail by

$$
              \sum_{j\ge t}(8w\lambda/(1-\lambda))^j\le2\cdot4^{-t}.
$$

Freeze the circuit randomness and restrict to a good cube of §8. A slot contains a specified vertex according to a switch literal or a constant. Thus each edge indicator is an OR of width-$k$ conjunctions by the block representation in §8. Restrict with free probability $1/(64k)$ and build the indicated trees. Then for each gate depth $1,\ldots,q$ further restrict the remaining bits, independently with free probability $1/(64W)$. Provided all trees at preceding levels have depth at most $W$, each gate at the new level is expressible as an OR of width-$W$ conjunctions or the dual. For an OR use paths to accepting leaves in its input trees, and for an AND use the dual representation from rejecting leaves. This works for skipped levels since restrictions can only prune an earlier tree. Negated inputs are handled by interchanging leaves.

At each stage conditional on earlier good stages use the proved tail bound. The probability that any earlier tree exceeds $W$ before a specified output's own stage is at most $2(M+n^k)4^{-W}$, by summing over trees, each constructed once. On failure the output influence is at most the number $l\le N$ of bits. Otherwise the expected depth at that output's stage is at most $\sum_{t\ge1}2\cdot4^{-t}=2/3$, and later restrictions can prune its tree. Constants cause no difficulty. Draw the schedule of restrictions even on failure. The total expected final influence per output is at most 2. The composed free probability is $(64k)^{-1}(64W)^{-q}$, so the original cube influence is at most $128k(64W)^q$ per output.

Sum over the $n$ outputs. The resulting sum is exactly the expected sum over switch bits of Hamming changes. Average with the goodness indicator and apply the same lower comparison $l c_0$ as in (15). Thus the expected one-step Hamming change is at most $128kn(64W)^q/(l c_0)$. Coupling with the same frozen coins and then averaging gives the same upper bound on $S$. Equation (1) proves (C). For $M=n^{O(1)}$, $\log(64W)=\log\log n+O(1)$, which gives the claimed depth consequence.

## 9. Attainment from below on the same distribution

Here are details to establish the leading constant without a separate algorithmic theorem. Order vertices by independent continuous uniform priorities and greedily accept unless completing a full edge. A decision at $v$ uses only earlier neighbors, recursively. The chance that a decreasing path of length $t$ starts there is at most $(dr)^t/(t+1)!$ by the union bound on simple paths in the vertex adjacency graph. Thus decisions are well defined almost surely on the infinite regular hypertree, whose incidence graph is the infinite bipartite tree of degrees $d,k$. On finite inputs use the following radius rule. If such a path exists from $v$, output zero there. Otherwise compute its exact greedy decision recursively. To test a possible blocking edge one needs to recurse only when every other vertex has earlier priority. The radius-$t$ view suffices. This returns a subset of the true greedy set.

On the hypertree, delete the parent edge at a vertex, and let $y(u)$ denote its probability of acceptance by time $u$ in that branch. Conditioning on its arrival, earlier children cannot be blocked by an edge containing the later parent. Their branch events are independent. Thus

$$
 y'(u)=(1-y(u)^r)^{d-1},\quad y(0)=0,\qquad
 P_{\rm root}=\int_0^1(1-y(u)^r)^d\,du
             = y(1)-y(1)^{r+1}/(r+1).
$$

For $z=(1-\epsilon/3)\rho$,

$$
   \int_0^z(1-x^r)^{-(d-1)}\,dx
      \le z(1-z^r)^{-(d-1)}
      =\exp\{[-1+(1-\epsilon/3)^r+o(1)]L\}=o(1).
$$

This uses $\log\rho=-L+(\log L)/r$ and $dz^{2r}=o(1)$. The integral to $y(1)$ equals one. Since $v-v^{r+1}/(r+1)$ is increasing on $[0,1]$, for large $d$ the root probability exceeds $(1-\epsilon/2)\rho$. Choose fixed $t=t(d,r,\epsilon)$ making the discarded-path probability below $\epsilon\rho/8$.

For fixed $t$ the incidence neighborhood of one uniform vertex is a tree to the required depth with probability $1-O_{d,k,t}(1/n)$. Two distinct uniform vertices have disjoint such trees with the same error. Indeed breadth-first exposure of the unrestricted matching reveals a bounded number of partners, with only a bounded number of stubs or slots at already discovered nodes at each step. Include one extra layer for boundary information. Condition on validity using §2. On these trees the priority calculation has the same law as at the infinite root, independently for two disjoint trees. The retained density therefore has variance $O_{d,k,t}(1/n)$ and limiting mean above $(1-\epsilon)\rho$. Chebyshev's inequality proves the claimed high probability. A uniform random ordering gives the same finite priority comparisons.

Finally for fixed priorities each radius computation can be implemented by a decision tree of bounded depth in the **number of present edges it reveals**. At each expanded vertex enumerate candidate lists of its $d$ incident edges. On the promise the product of the listed edge indicators certifies the entire list by regularity. Recurse in a deterministic exploration order for the finitely bounded radius. The sum of products for accepting transcripts represents the bit on the promise since exactly one transcript applies. Its degree is bounded by $d$ times the bounded number of expanded vertices. The local algorithm itself simply reads incidence lists and runs in polynomial time for fixed parameters, with squared output norm at most $n$.

## 10. Boundary and reproducibility

Equations (1)–(4) and (C) give necessary conditions on a solution of the card. For example, a deterministic solution valid on every instance would have to change a linear number of output vertices on average under the switch above. A polynomial-time algorithm can in principle exhibit precisely such discontinuity. These results give neither a general time lower bound nor an extremal family closing the existential gap. The unrestricted question remains open here.

The companion verifier checks finite combinatorial identities, comparisons and deliberate mutations, including a certificate of strict asymptotic rate inequalities for illustrative parameters. It is independent evidence for specific steps. The quantified arguments, including the passage to large fixed $d$ and then large $n$, are mathematical proofs above.
