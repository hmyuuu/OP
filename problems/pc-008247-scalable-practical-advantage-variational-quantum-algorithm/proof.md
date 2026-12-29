# How much room does classical recovery need around a QAOA output cluster?

**Partial Result for [PC-8247](https://openrsi.foundation/openrsi-physics/commons/p/PC-008247/)**

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## Abstract

The quantum approximate optimization algorithm (QAOA) with one layer may put appreciable mass near an unknown string even though no individual outcome has appreciable probability. We give a classical algorithm that converts this mass into a candidate at arbitrarily small **fixed relative** loss in Hamming radius. The algorithm needs only objective evaluations and can dispense with the trained angles. For constant mass, extensive radius and bounded objective alphabet it has optimal worst-case classical query complexity $\Theta(n)$ at constant confidence in a nontrivial range. We also give an input-linear work bound in a local cost model.

A worst-case guarantee needs room for this increase in radius. With inverse-polynomial mass and inner radius $n/4$, **every** prescribed $o(n)$ additive enlargement admits counterexamples to a general polynomial-query classical guarantee. Even with the whole inner ball optimal and the enlarged ball acceptable, a two-setting variational algorithm succeeds with $n^{o(1)}$ shots on our promise family, while polynomially many classical evaluations have negligible success. The construction uses moment cancellation between Hamming shells, a random sign function with a controlled Fourier spectrum, and a parity map. This is an oracle separation. Giving the classical solver an explicit representation of the oracle could change the answer entirely.

## 1. Comparison and scope

Write $B_r(c)$ for the closed binary Hamming ball. Minimize an integer cost accessible by classical evaluation $0\le C(x)\le M$, with $M$ polynomially bounded. Use

$$
 |\psi_{\beta,\gamma}\rangle =
 (e^{-i\beta X})^{\otimes n} e^{-i\gamma C(Z)} |+\rangle^{\otimes n},
 \qquad P_{\beta,\gamma}(x)=|\langle x|\psi_{\beta,\gamma}\rangle|^2 .
$$

Here $C(Z)$ is diagonal with entries $C(x)$. One layer can include a very expensive diagonal computation. We separate its cost from the surrounding gates. Fix a checkable success threshold $T$ and a public deterministic repair algorithm $F$, possibly the identity. Require for some **unknown** $c,\beta,\gamma$ that

$$
 P_{\beta,\gamma}(B_r(c))\ge\eta,\qquad
 C(F(x))\le T\quad\text{for every } x\in B_R(c). \tag{1}
$$

The promise can be stronger than mere successful quantum optimization. It can hold with exponentially many different useful strings. Neither the algorithm nor its analysis requires that all good outcomes be clustered, or that the conditional law on a ball be sparse or close to product. The delivered item is an actual scored string. **Both solvers must attain the same $T$.** The enlarged radius describes how far the guarantee for $F$ extends. The public parameters include $r,\epsilon$, a lower bound $0<\eta\le1$, and $0<\delta<1$. Use rational accuracy parameters and include their representation lengths in bit costs.

**Theorem 1 (classical recovery).** For integers $1\le r\le n/2$, $0<\epsilon\le1$, $R\ge\lfloor(1+\epsilon)r\rfloor$, and (1), there is a classical randomized algorithm attaining $C\le T$ with probability at least $1-\delta$. For fixed $\epsilon$ the work is polynomial in $n,M,\eta^{-1},\log(1/\delta)$ and the costs of evaluation and repair. No angles, training data or quantum samples are inputs. For $\eta,\epsilon,r/n$ bounded below by positive constants, constant $M$ and identity repair, $O(n\log(2/\delta))$ classical evaluations suffice. At $r=n/4$ and $0<\epsilon\le1/2$ fixed this is optimal in $n$ at fixed confidence above $1/2$ for e.g. $\eta=1/2$ and $M=7$.

**Theorem 2 (necessity in the query model).** Let $h(n)\ge0$ be any integer function with $h(n)=o(n)$. On an unbounded sequence of lengths divisible by four there are distributions of integer objectives with $M=7$, $r=n/4$, $R\ge r+h(n)$, $F$ the identity, $\{C=0\}=B_r(c)$ and $\{C\le1\}=B_R(c)$. Every promised instance satisfies (1) with $\eta\ge1/n$ for large sizes. A single uniform prescription given the public size parameters trains one layer by comparing measured costs at two settings and outputs an optimum with probability at least $1-\delta$ in $n^{o(1)}\log(2/\delta)$ shots. Every classical algorithm using polynomially many adaptive value queries, even with unrestricted intervening computation, has average success $n^{-\omega(1)}$ at **the easier target** $C\le1$. In particular it cannot meet the same worst-case success requirement. Algorithms are independent of the random instance before access. Even revealing the better angle will not rescue them.

The sharp distinction concerns a polynomial guarantee across **inverse-polynomial** masses, at extensive radius. We leave open the optimal dependence on $\epsilon,\eta$ and the corresponding boundary when mass is bounded below by a constant.

**Theorem 3 (exact radius for local circuits).** Suppose the outputs split into $a$ classes with the bits in each class mutually independent, allowing arbitrary dependence across classes. If the joint law gives a Hamming ball mass $\eta$ or more, the product of its one-bit marginals gives the **same ball** mass at least $\eta^a/a$. Thus on bounded-degree, bounded-arity integer cost problems with a fixed number of standard QAOA layers, (1) with $R=r$ and $\eta\ge1/\operatorname{poly}(n)$ suffices for polynomial-time classical recovery, including a search over unknown shared angles. This applies also to $r=0$. Section 4 proves this separate result and gives an application to explicit constraint optimization. Sections 5–8 prove Theorem 2. Section 9 accounts for hardware and §10 gives a finite query certificate.

### Relation to existing work

* [Simulating Quantum Circuits with Sparse Output Distributions](https://arxiv.org/abs/1310.6749), especially Theorems 2 and 10 and the treatment of product unitaries, supplies the important precedent of finding heavy **points** from additive marginals. For $r=0$ that machinery already suffices at known angles. We need to find a useful string when only a **ball** is heavy. The random restriction and conditional rounding below do this without finding a heavy atom.
* [Quantum speedups in solving near-symmetric optimization problems by low-depth QAOA](https://arxiv.org/abs/2411.04979), [Fault-tolerant cost of shallow QAOA on near-symmetric optimization problems](https://arxiv.org/abs/2609.39922) §IV and [Sampling from Pauli Representations of Quantum States](https://arxiv.org/abs/2612.06260) §III B and Appendix H illustrate why specialized classical competitors matter. Our upper bound requires neither permutation symmetry nor a particular polynomial profile around the solution.
* [The Power of Depth in QAOA](https://arxiv.org/abs/2612.17208), especially §§1.3, 3 and 5, already establishes a much stronger exponential oracle separation without our ball requirement. We use the familiar mixer phase correction and sparse objective modification, and give a different hard distribution to impose **one complete Hamming ball** of optima with a larger acceptable ball. Random affine target sets in a general oracle separation do not give this geometric conclusion.
* The motivating [enhanced SAT solver study](https://www.nature.com/articles/s43588-026-01007-8) uses classical reduction. We discuss its [preprint equations (4), (7), (10), (12)](https://arxiv.org/html/2508.08869v1) separately below. No extrapolation of its measured exponents is used.

The contribution claimed here is the pair of radius results, the exact-radius transfer for local circuits, and their resource consequences. The individual marginal, Fourier and concentration tools have substantial prior art.

## 2. From mass to a list using additive marginal estimates

First take arbitrary $P$ and suppose a subroutine can return additive estimates of $P(X_S=b)$ for any subset $S$ and pattern $b$. We will also call it with one extra coordinate. Write $D(x)=d_H(x,c)$ and fix

$$
 L=\left\lceil(4/\epsilon)\left\lceil\log_2(16/(\epsilon\eta))\right\rceil\right\rceil,\quad
 t=\lceil Ln/r\rceil,\quad a=(1-r/n)^t,\quad
 \tau=\epsilon\eta a/16,\quad u=\epsilon r\tau/(64n).
$$

Sample $t$ coordinates uniformly with replacement and let $S$ be their distinct indices. Consider, only for analysis, the event $A=\{X_S=c_S\}$. Its probability $p$ depends on $S$. Define

$$
 Y=\mathbb E_P[((1+\epsilon/2)r-D(X)){\bf1}_A].
$$

A fixed point at distance $d$ survives with probability $(1-d/n)^t$. The part inside $B_r$ therefore contributes at least $\epsilon r\eta a/2$ to $\mathbb E_S Y$. For $d/r=v\ge1+\epsilon/2$ the negative contribution in absolute value per unit of probability is at most

$$
 ra\,v\exp[-L(v-1)]\le2ra\,e^{-L\epsilon/2}\le ra\epsilon\eta/8.
$$

Here the ratio of survival probabilities is at most $\exp[-t(d-r)/(n-r)]$, and $v\exp[-L(v-1)]$ decreases for $v\ge1$. Hence $\mathbb E_S Y\ge 3\epsilon r\eta a/8=6r\tau$. Since $Y\le 3rp/2\le 3r/2$, with probability at least $\tau$ we have $Y\ge2r\tau$. On that event

$$
 p\ge\tau,\qquad \mathbb E[D(X)\mid A]\le(1+\epsilon/2)r. \tag{2}
$$

Moreover $a\ge 2^{-2L-1}$ by concavity of $\log_2(1-z)$ on $[0,1/2]$ and $tr/n\le L+1/2$. Thus even at subextensive $r$ the probability bound has no exponential dependence on $n/r$.

**One trial.** Search the prefix tree in a fixed order on $S$. Keep a child when its estimated probability is at least $\tau/2$. Cap each level at $\lceil4/\tau\rceil$ survivors, abandoning an overflowing trial. With errors at most $u$, any prefix of $c_S$ in (2) survives, and each retained prefix has mass at least $\tau/4$. Disjointness at each level ensures the cap. For each retained pattern $b$ estimate its mass $p_b$ and all $m_i=P(X_S=b,X_i=1)$, treating pinned bits directly. Skip denominators below $\tau/2$. Independently set each unpinned output bit to 1 with probability the clipped ratio $\widehat m_i/\widehat p_b$ rounded to within $u$ on a dyadic grid. Retain pinned values.

For $b=c_S$, the sum of errors in the unrounded probabilities is bounded by

$$
 \frac{2}{\tau}\left(\sum_i|\widehat m_i-m_i|+n|\widehat p_b-p_b|\right)\le4nu/\tau. \tag{3}
$$

This uses $m_i\le p_b$ and contraction under clipping. **Average** absolute numerator error at most $u$ suffices. Expected distance is affine in the bit probabilities even for a correlated conditional distribution. By (2)–(3) and $nu+4nu/\tau\le \epsilon r/4$, the new expected distance is at most $(1+3\epsilon/4)r$. Markov's inequality gives success at radius $\lfloor(1+\epsilon)r\rfloor$ with probability at least $\epsilon/(4(1+\epsilon))\ge\epsilon/8$. This proves a list guarantee for a fixed unknown center. Apply $F$, score every candidate, and keep the best. Nothing requires identifying the correct pattern.

In a trial we need at most $H=32(n+1)\lceil1/\tau\rceil$ estimates at a given angle pair including all levels and leaves. Use fresh estimates at adaptive calls with conditional failure probability at most $1/(4H)$. Given a good mask, all required accuracies then hold with probability at least $3/4$. A lower bound $\tau\epsilon/16$ on trial success leaves room for the finite precision choices below. Use $\lceil16\ln(2/\delta)/(\tau\epsilon)\rceil$ independent trials, or any larger integer bound. If no candidate is returned use a default string. The total probability budget leaves $\delta/2$ for implementing bounded-time random draws.

## 3. Implementing the classical competitor

### 3.1 A two-evaluation estimator

For a requested pattern $b$ on $s$ bits, put $U=e^{-i\beta X}$. Draw a uniform complement $w$ and independent uniform $s$-bit strings $v,v'$. In the appropriate coordinate order use the real part of

$$
 Z=2^s \exp[-i\gamma(C(v,w)-C(v',w))]
 \prod_{j=1}^s U_{b_jv_j}\overline{U_{b_jv'_j}}. \tag{4}
$$

Summing out the unobserved output by unitarity gives precisely $\mathbb E Z=P_{\beta,\gamma}(X_S=b)$. Row normalization gives $\mathbb E|Z|^2=1$, including unbalanced mixers. A worst-case absolute bound $2^s$ in place of this second moment would ruin the small-radius algorithm.

### 3.2 Removing the optimizer

Only one angle pair needs to work. Denote by $D_*$ any known upper bound on $|C(x)-C(x')|$ for strings differing in at most $\min(n,t+1)$ positions. We can always use $M$. For every marginal used here,

$$
 |p_{\beta,\gamma}-p_{\beta',\gamma'}|
 \le 2(t+1)|\beta-\beta'|+D_*|\gamma-\gamma'|.
$$

For $\beta$, the mixer on the complement cancels and the generator on the requested bits has norm at most $t+1$. For $\gamma$ use (4), $|e^{ix}-e^{iy}|\le|x-y|$ and $\mathbb E|Z|\le1$. On $[0,2\pi]^2$ use grids with mesh at most $u/(16(t+1))$ and $u/(8(D_*+1))$, respectively. For example one can cover $[0,7]^2$ by rational steps. Search every pair, returning the best scored answer. The grid pair nearest the unknown one has bias at most $u/4$ for **every** requested probability. This argument does not assume the ball probability itself is insensitive to angles.

For that pair, average $\lceil128/u^2\rceil$ independent copies of (4) per batch. By Chebyshev the probability of statistical error exceeding $u/2$ is at most $1/32$. Take the median of an odd number of batches at least $2\lceil\log_2(4H)\rceil+1$ to achieve the preceding failure budget, by summing over subsets of at least half the batches. Allow $u/4$ absolute arithmetic error per copy. There is no need to trust the estimates for the other pairs because candidates are checked. For $G$ grid pairs and $J$ trials the evaluation count, before scoring and repair, is

$$
 O(GJH u^{-2}\log(2H)),\qquad
 G=O((t+1)(D_*+1)u^{-2}).
$$

There are at most $GJ\lceil4/\tau\rceil$ repairs and scores. This bound can be large. Its significance is polynomial scaling and independence of the training method, including offline training. If a randomized, adaptive procedure gets a hit in one of at most $Q$ fresh shots with probability $b_0$ in a specified inner ball, conditioning on histories and taking a union bound gives some setting with mass at least $b_0/Q$ (or use the maximum by compactness). For a fixed union of $K$ possible inner balls use $b_0/(QK)$ and the corresponding repair promise. No such inference is justified if the output is obtained by jointly decoding many shots with no individual ball hit.

For completeness (4) has a polynomial bit implementation. Take rational grids and accuracies. Approximate each real and imaginary component of each unit-modulus-or-smaller factor by dyadics with complex error at most $u2^{-s}/[32(2s+1)]$, then multiply these dyadics exactly. Telescoping and $(1+x)^j\le e^{jx}$ give error below $u/4$ after scaling. Real trigonometric arguments have magnitude at most $O(M+1)$ and Taylor truncation with the factorial remainder at degree $O(M+s+\log(1/u)+1)$ suffices (use $k!\ge(k/e)^k$). Round ratios by rational comparisons. Sampling uniform indices via rejection from the next binary range takes fewer than two attempts in expectation. Capping at $\lceil\log_2(2Jt/\delta)\rceil+1$ attempts per index loses at most $\delta/2$ over all masks shared across the grid. Dyadic rounding uses bounded random bits. These costs are polynomial for fixed $\epsilon$.

### 3.3 An extensive cluster needs only linear queries at constant parameters

Let $\eta,\epsilon,r/n$ have positive constant lower bounds. Then $t,\tau^{-1},u^{-1}$ are bounded constants. With bounded $M$ there are constantly many grid points. Simply enumerate every pattern on $S$ and use one batch of $\lceil1024/u^2\rceil$ samples per probability. For the one relevant pattern and grid pair the expected absolute statistical error of each mean is at most $u/32$, hence so is the expectation of its average over coordinates. By Markov and a union bound, the denominator and the average numerator statistical errors are both at most $u/2$ with probability at least $7/8$. Including bias and arithmetic error, (3) applies. The same trial count works without a $\log n$ factor. This proves the stated linear upper bound.

For the matching lower bound take uniform $c$, $r=n/4$, $R=\lfloor(1+\epsilon)r\rfloor\le3n/8$. Set $C=0$ inside $B_r(c)$, $C=1$ on the remaining part of $B_R(c)$ and elsewhere use $C_0$. Writing $I$ for the first $3n/4$ indices, define

$$
 C_0(x)=4+((|x_I|+2(c_I\cdot x_I))\bmod 4).
$$

Here and below $|x|$ is Hamming weight and dot products in signs are binary. At $(\beta,\gamma)=(-\pi/4,\pi/2)$ the unmodified circuit returns $c_I$ on the first block by the identity in §7. The other $n/4$ bits are uniform at **all** angles since their input remains a mixer eigenstate. Thus every outcome at the selected angles is inside $B_r(c)$ before modification.

Modifying the cost on a fraction $f=2^{-n}|B_R(c)|$ of a uniform superposition changes the output state in norm by at most $2\sqrt f$. Here $f\le e^{-n/32}$ by the fair-coin tail bound. Thus (1) holds with $\eta=1/2$ for large $n$. At every angle pair, each individual outcome has probability at most $(2^{-n/8}+2\sqrt f)^2$. Even a search over all angles for an inverse-polynomial point mass will fail. A deterministic $Q$-query tree has at most $6^Q$ leaves. Each leaf's proposed answer covers at most fraction $f$ of possible centers, so success is at most $6^Q f$ even after averaging over random coins. This proves $\Omega(n)$ for $T=1$.

## 4. Consequences for explicit optimization

### 4.1 Proof of Theorem 3 by cyclically exchanging classes

More generally let $D(x)=\sum_i h_i(x_i)$ be any sum of one-bit scores, and suppose $P(D\le r)\ge\eta$. Take $a$ independent copies $X^0,\ldots,X^{a-1}$ of the **joint** output for analysis. Write $j(i)$ for the class of bit $i$, numbered from zero. Form $a$ strings by

$$
 Y^t_i=X_i^{(t+j(i))\bmod a},\qquad 0\le t<a.
$$

For each fixed $t$ the law of $Y^t$ is the product of the one-bit marginals. Different classes come from independent copies, and within each class the bits are already independent. Pointwise,

$$
 \sum_t D(Y^t)=\sum_t D(X^t).
$$

With probability at least $\eta^a$ all original scores are at most $r$. On that event at least one new score is at most $r$. The union bound over $t$ proves the claim. No independence between the new strings is needed. Taking $h_i(x_i)={\bf1}_{x_i\ne c_i}$ proves the ball result, with no knowledge of $c$ needed for drawing from the product. For this product sampler the exponent is necessary in general. Take $a$ identical copies of one Bernoulli bit in one string, each in its own class, and test for the all-zero string with original probability $\eta$. The product law has success exactly $\eta^a$.

For fixed shared angles in a $p$-layer circuit, join two variables in the interaction graph when they share a cost term. Its maximum degree $D_0$ is bounded for bounded arity and bounded occurrence. Backwards conjugation of a single output projector through a mixer does not enlarge support. In one phase layer the factors commute, so one may cancel all terms disjoint from the support at entry to that layer. The backwards support therefore lies within graph radius $p$. Color the graph joining vertices at distance at most $2p$ greedily, using at most

$$
 a=1+\sum_{j=1}^{2p} D_0^j
$$

colors (empty classes allowed). Same-color backwards supports are disjoint. Conjugation preserves products and the input is product, so every simultaneous outcome probability on a color factors. For the light-cone principle see [the original QAOA analysis](https://arxiv.org/abs/1411.4028), §§II–III. The exchange of classes transfers **lower** bounds on rare hits to a constructible distribution.

To dispense with the angles, assume the same integral range bound $M$ as in §1. Use a grid on $[0,7]^{2p}$ of mesh at most $\eta/[4p(n+M+1)]$ for $p\ge1$. Telescoping the unitaries with generator norms at most $n$ and $M$ gives state error at most $\eta/4$ at the nearest grid point. Hence by expanding a projector expectation the ball mass there is at least $\eta/2$. Set $s=(\eta/2)^a/a$. Assume the bounded-occurrence terms are given explicitly. Each one-bit marginal can be computed within $s/(2n)$ by contracting the constant-size backwards circuit, with dyadic probabilities rounded within that total allowance. Use polynomial precision as in §3.2. Coupling each coordinate with a common uniform draw bounds total variation of the product by $s/2$, so success after repair is at least $s/2$ per draw there.

In detail there are $O((1+p(n+M+1)/\eta)^{2p})$ grid points with an absolute constant inside the power. At each, compute $n$ such marginals once and use $\lceil(2/s)\ln(1/\delta)\rceil$ independent full strings, repairs and scores. This proves the polynomial claim for fixed $p,D_0$ without requiring any quantum training transcript. If a setting is supplied, one can drop the grid and use $s=\eta^a/a$. Large color counts can make this bound expensive. The argument does not apply to the unrestricted oracle phase in Theorem 2 or to dense reconstructions that destroy within-class independence. The additive score used in this proof is distance to the unknown center. A general sum of overlapping clauses need not be preserved by the exchange.

### 4.2 Explicit work and repair

**Local costs and total work.** Suppose $C$ sums $m$ integer terms of constant arity and bounded magnitude, with at most $\Delta$ occurrences per bit. Use a list of terms with random-access indices, including the cost of building incidence lists. Then $D_*=O((t+1)\Delta)$. For the one-layer algorithm of §3.3 with fixed positive $\eta,\epsilon,r/n$, linear work suffices if $\Delta$ is bounded or the allowed $\gamma$ interval is $[0,O(1/\Delta)]$ for $\Delta\ge1$. The grid in §3.2 now has constant size. This also works for a supplied constant list of settings.

For one pattern, pair and sample index, draw $x$ uniform and $x'$ with the pinned input coordinates resampled and the complement shared. For each unpinned $i$, resample just $x'_i$ afresh from that base $x'$ to obtain the second input for $S\cup\{i\}$. The first input is always $x$. These have exactly the required pair laws. The cost changes for all these alternatives take a single pass over incidences, restoring the base each time. Independence across coordinates was not used in (3). Full evaluation, all variations, rounding, scoring and linear-time repair therefore use $O(n+m)$ word operations per trial, with constants depending on the promises. In the indicated scaled interval the phase arguments in (4) are bounded, so fixed accuracy takes a bounded number of word operations with $O(\log(n+m+2))$-bit words and fixed precision constants. This is an expected work bound with ordinary unbiased index draws. For arbitrary supplied settings with large phase arguments one may instead charge polynomial logarithmic precision overhead. Thus, in the stated bounded or scaled regime with explicit output of $n$ bits, even an ideal device has no growing work advantage over this upper bound for $m=O(n)$ in a model charging per bit delivered. For larger $m$ a similar comparison to a circuit touching every term requires charging per term. Constants and parallel time are separate issues.

**A sufficient repair condition for positive one-in-three SAT.** Use the number of violated triples as score. Fix an integer $1\le b\le n$. Consider a $d$-regular instance, $d>0$, with a satisfying string $c$. Assume for every nonempty variable set $A$ of size at most $b$ that more than $d|A|/2$ clauses meet $A$ exactly once. Only the structural promise is needed. The solver does not receive $c$. Set $R<b/2$. If errors from $c$ are on $A$, each singly hit clause is violated. Some erroneous variable has more than half its incidents singly hit, so flipping it strictly improves the score. Any sequence of strictly improving single flips from distance at most $R$ starts with score at most $dR$ and cannot reach distance $b$, where score exceeds $db/2$. It must end at $c$. For fixed $d$ a queue of improving bits with local updates takes linear work since there are at most $m$ improvements and each changes only a bounded neighborhood. Thus for fixed $d$ and a fixed number of layers, if a circuit places inverse-polynomial mass within distance $R$ of $c$, Theorem 3 gives a polynomial-time classical solver for **exact satisfiability** at the same confidence. This is a sufficient condition only. We make no distributional assertion about benchmark formulas.

**After parity reduction.** The enhanced SAT construction cited in §1 writes the original bits as $x=Ly\oplus v$ over $\mathbb F_2$ and mixes single bits in the free coordinates $y$. At depth one our general algorithm applies directly to a cluster in $y$, charging for reduction, evaluation at $Ly\oplus v$, and reconstruction. A dense $L$ can destroy Hamming proximity. There is a separate way to use a cluster in the original $x$ at $\beta=\pm\pi/4$, even for dense $L$.

In fact every event $x_S=b$ is $Ay=b'$ for a known binary matrix and right side. Its indicator is the average over uniform row selectors $a$ of $(-1)^{a\cdot b'}(-1)^{(A^Ta)\cdot y}$. In the expectation of the latter character, conjugating $Z^{A^Ta}$ by the product mixer gives a signed tensor of $Y$ and $I$ at these two angles. This is a basis permutation with known phases. For the uniform-amplitude pre-mixer state with phase $f(z)=e^{-i\gamma C_{\rm red}(z)}$, write the conjugated operator as $|z\rangle\mapsto \xi(z)|z\oplus A^Ta\rangle$. A uniform $z$ gives the estimator

$$
 (-1)^{a\cdot b'}\,\xi(z)f(z)\overline{f(z\oplus A^Ta)} .
$$

Its magnitude is one. Taking real parts implements every original-coordinate marginal needed by §2, including inconsistent or dependent row selections. Search $\gamma$ with the full reduced cost range as difference bound. Round in **original** coordinates and apply the original repair, which need not preserve the relaxed equations along its path. This gives the polynomial guarantee with reduction costs included for a given or efficiently constructed map. It does not cover unrestricted searches over maps or the many-layer experiments. The product-rotation VQE of preprint equation (10) already has independent logical bits with probabilities $\sin^2(\theta_i/2)$, so its computational-basis measurement shots can simply be drawn classically and mapped forward.

## 5. A distribution on shells with very small nonconstant Fourier coefficients

Here begins the proof of Theorem 2. We first need a distribution on $m$ bits that puts appreciable mass far into a binomial tail, yet is almost invisible to **every nonempty parity**. A single shell would leak even its parity. We place corrections on two parity classes and use interpolation to cancel all low orders within each class.

The following parameters are local to the oracle construction. Choose integers $j\ge7$, $q=2^j$, $k\ge q^2$, and define

$$
 \ell=2^{16q^2},\quad m=k\ell^2,\quad d=qk\ell,\quad
 w=m/2-d,\quad \lambda=2^{-(50+2j)k},\quad \rho=2^{-8q^2 k}.
$$

For $e=0,1$, put $u_e=w-e$ and $v_{ie}=m/2+i\ell-e$ for $0\le i<k$. The two sets of nodes have opposite parities. Let $b_s=2^{-m}\binom ms$, and define a signed change to the fair binomial law on weights by

$$
 \pi_s=b_s+\frac{\lambda}{2}\sum_{e=0}^1
 \left({\bf1}_{s=u_e}-\sum_{i=0}^{k-1} a_i{\bf1}_{s=v_{ie}}\right),
 \qquad
 a_i=\prod_{0\le h<k,\ h\ne i}\frac{-qk-h}{i-h}. \tag{5}
$$

The coefficients interpolate at $-qk$ from $0,\ldots,k-1$. For each $e$ the correction sums to zero against every polynomial of degree less than $k$, by applying the Lagrange formula after the affine change of scale. In particular $\sum_s\pi_s=1$.

We give explicit estimates to check positivity and the intermediate Fourier orders.

1. All nodes are distinct in $[0,m]$ and within $d+1\le m/8$ of $m/2$, since $\ell\ge16(q+1)$. Also $m+1\le 2^{34k}$, using $q^2\le k$ and $\log_2 k\le k$. For $0\le a\le m/8$,
   $$
   b_{m/2\pm a}\ge(m+1)^{-1}2^{-12a^2/m}.
   $$
   Indeed the mode is at least $1/(m+1)$ and each successive ratio at step $h$ is at least $1-4h/m$. Use $\ln(1-x)\ge-2x$ for $0\le x\le1/2$, $\sum_{h=1}^a h\le a^2$ and $\ln 2\ge2/3$.
2. The denominator in $|a_i|$ is $i!(k-1-i)!\ge (k-1)!/2^{k-1}$. The numerator is at most $((q+1)k)^{k-1}$. Using $s!\ge (s/e_{\rm nat})^s$, where $e_{\rm nat}=\exp(1)<3$, gives $|a_i|\le(24q)^{k-1}\le q^{2k}$. Each compensating node has binomial mass at least $2^{-46k}$ by part 1 since its offset is at most $k\ell$. The change there has magnitude at most $2^{-50k}/2$. Thus (5) is a probability law and $\sum_{s\le w}\pi_s\ge\lambda$.
3. At every changed node, $(d+1)^2/m\le(13/12)q^2 k$ since $d\ge32$. Thus $b_s\ge 2^{-(34+13q^2)k}$.

Let $\mu$ choose weight $s$ with probabilities $\pi_s$ and then a uniform string of that weight. Define $K(a)=\mathbb E_{Y\sim\mu}(-1)^{a\cdot Y}$. A character of order $t=|a|$ has conditional mean on a shell

$$
 P_t(s)=\binom mt^{-1}\sum_{v=0}^t(-1)^v\binom sv\binom{m-s}{t-v}.
$$

This follows by averaging over the support of the character. It is a polynomial in $s$ of degree at most $t$, and $P_{m-t}(s)=(-1)^sP_t(s)$. By (5) and the separate parity corrections, $K(a)=0$ for $0<t<k$ and $m-k<t\le m$. For all other nonzero orders, characters of the same order have equal expectation. Parseval in the normalization of these expectations gives

$$
 \binom mt |K(a)|^2\le \sum_b |K(b)|^2
 =2^m\sum_y\mu(y)^2=\sum_s\pi_s^2/b_s
 \le 1+2^{(34+13q^2)k}.
$$

Unchanged shells contribute at most one, and $\sum_s\pi_s^2\le1$. Since $\binom mt\ge\binom mk\ge(m/k)^k=2^{32q^2 k}$ and $1+(34+13q^2)k-32q^2 k\le-16q^2 k$, we have

$$
 \boxed{\quad |K(a)|\le\rho\quad(a\ne0),\qquad \mu(B_w(0))\ge\lambda.\quad} \tag{6}
$$

The small Fourier bias in (6), as opposed to cancellation of a few low moments alone, will control adaptive queries.

## 6. Turning the distribution into a sign oracle

Choose a uniform hidden $z\in\{0,1\}^m$. Write $\mu_z(y)=\mu(y\oplus z)$ and $\chi_y(u)=(-1)^{u\cdot y}$. Take independent standard real normals $g_y$ and set

$$
 G(u)=\sum_y\sqrt{\mu_z(y)}\,g_y\chi_y(u),\qquad f(u)=\operatorname{sign}G(u).
$$

Every $G(u)$ is standard normal and distinct coordinates have covariance $\chi_z(u\oplus v)K(u\oplus v)$ of magnitude at most $\rho$. Only the **finite sign table** is part of the oracle. Gaussian variables are a proof device for a distribution of tables.

Use the uniform inner product on functions of $u$, write $\widehat f(y)=2^{-m}\sum_u f(u)\chi_y(u)$ and let $\Pi$ be orthogonal projection onto the characters with $d_H(y,z)\le w$. Set $p=\mu_z(B_w(z))$. At each $u$, the projected Gaussian has covariance $p$ with $G(u)$. Subtracting $pG(u)$ leaves a jointly Gaussian residual independent of $G(u)$, so

$$
 \mathbb E\langle \Pi f,\Pi G\rangle=p\sqrt{2/\pi},
 \qquad \mathbb E\|\Pi G\|^2=p.
$$

Cauchy–Schwarz over both the table and the Gaussians yields $\mathbb E\|\Pi f\|^2\ge (2/\pi)p\ge\lambda/2$. As $0\le\|\Pi f\|^2\le1$, the event

$$
 {\cal E}=\left\{\sum_{d_H(y,z)\le w}|\widehat f(y)|^2\ge\lambda/4\right\} \tag{7}
$$

has probability at least $\lambda/4$, for every $z$. Use the joint law conditioned on $\mathcal E$ to define the promise distribution. We will bound classical success **before** conditioning, then pay at most $4/\lambda$. Efficient generation of tables is not asserted.

## 7. Objective and quantum procedure

Use the public integers

$$
 B=\left\lceil\frac{2^{qk}}{4w}\right\rceil,\qquad
 n=4Bw,\qquad r=Bw=n/4,\qquad R=r+\lfloor Bd/2\rfloor .
$$

Since $4w<2^{qk}$, $2^{qk}\le n<2^{qk+1}$. Use $m$ disjoint groups of $B$ bits, followed by $n-mB=B(m-4d)$ padding bits. Let $A$ map an input to the $m$ group parities. Then $A^T y$ repeats each bit $B$ times and appends zero padding. An independent fair bit $b$ determines the hidden center $c=A^T z\oplus b{\bf1}_n$. Here $d/m=q/\ell\le1/16$, so $R\le 3n/8$ and $n-mB>R$.

Define $s(u)=(1-f(u))/2$. Use

$$
 C_0(x)=4+((|x|+2s(Ax))\bmod4),\qquad
 C(x)=\begin{cases}
 0 & d_H(x,c)\le r,\\
 1 & r<d_H(x,c)\le R,\\
 C_0(x)&\text{otherwise}.
 \end{cases} \tag{8}
$$

Only $C$ is queried. At $\gamma=\pi/2$, $e^{-i\gamma C_0(x)}=(-i)^{|x|}f(Ax)$. At $\beta=\pi/4$ the mixer matrix element between $x$ and $y$ is $2^{-n/2}(-i)^{|y\oplus x|}$. Hence the unmodified output amplitude is

$$
 (-i)^{|y|}\,2^{-n}\sum_x(-1)^{|x|}(-1)^{x\cdot y}f(Ax).
$$

Thus at **positive** mixer angle the Fourier output is complemented. At $\beta=-\pi/4$ the amplitude instead is $i^{|y|}2^{-n}\sum_x(-1)^{x\cdot y}f(Ax)$. The latter normalized sum vanishes off $\operatorname{im}A^T$ by cancellation in fibers of $A$, and equals $\widehat f(v)$ at $y=A^Tv$ by surjectivity. The correct setting is $\beta=(2b-1)\pi/4$. At this setting (7) gives probability at least $\lambda/4$ in $B_r(c)$, since the distances there scale by $B$. The other setting has all padding bits wrong and cannot hit $B_R(c)$.

Switching to $C$ changes the state in Euclidean norm by at most $2e^{-n/64}$, since a uniform input has probability at most $e^{-n/32}$ in a ball of radius $3n/8$. The estimate follows by the exponential moment bound $\cosh u\le e^{u^2/2}$ for independent fair signs. For all sufficiently large parameters $2e^{-n/64}\le\sqrt{\lambda}/32$. By the triangle inequality for projected vectors, the good setting now has zero-cost probability at least $\lambda/16$ and the bad one has acceptable probability at most $\lambda/1024$.

**Training and final use.** Use $N=\lceil(256/\lambda)\ln(4/\delta)\rceil$ independent shots per setting, or round up using a rational upper bound for the logarithm. Minimize empirical mean of the measured loss $\mathbf1_{C(x)>0}$ over these two settings, then run the chosen circuit for $N$ fresh shots and return the lowest measured cost. The phase uses $C$ itself, and the measured variational loss is a threshold function of that same cost. If single-shot probability errors for zero cost are at most $\lambda/1024$ and scoring is exact, the two success probabilities are respectively at least $\lambda/32$ and at most $\lambda/256$. With threshold $\lambda/64$ the good-setting count falls below or ties this threshold times $N$ with probability at most $e^{-N\lambda/256}$ by the binomial half-mean lower tail bound. For the bad setting the exponential moment at one gives at most $\exp[-N\lambda/64+(e_{\rm nat}-1)N\lambda/256]\le e^{-N\lambda/256}$. The probability of a final miss given correct training is at most $e^{-N\lambda/32}$. The union bound proves the claimed confidence. In the ideal case a fixed setting would suffice were $b$ given. This deliberately small training problem also permits a nonadaptive two-setting portfolio. The separation is due to the quantum samples.

## 8. Lower bound against adaptive classical evaluations

Give the solver even the bit $b$. First ignore (7) and run it against $C_0$, recording every query and the final output. Until a first visit to $B_R(c)$ the actual run and this run agree for fixed coins and table. Thus actual success at $T=1$ implies that one of these at most $Q+1$ candidates in the unmodified run meets the ball. This includes outputs that were never queried.

Replace $f$ for a moment by independent fair signs indexed by $u$. In this experiment the entire candidate list is independent of $z$. For any fixed candidate and given $b$, each of the $m$ group distances to the corresponding part of $c$ is an independent variable taking values $a_i,B-a_i$ with equal probability, for some $0\le a_i\le B$. Each has mean $B/2$ and range at most $B$. Ignoring the padding distance can only help. Since $R\le mB/2-Bd/2$, the fair-sign exponential moment bound gives

$$
 \Pr_z[x\in B_R(c)]\le e^{-d^2/(2m)}=e^{-q^2 k/2}. \tag{9}
$$

Indeed the centered sum has moment generating function at $t$ bounded by $\exp(mt^2B^2/8)$, and one optimizes the lower-tail bound at $t=2d/(mB)$. We pay a factor $Q+1$ for the whole list.

**Why adaptation does not break the replacement.** Fix $z,b$ and the coins. On a path of the $C_0$ decision tree, reveal the sign at each new $Ax$ once, reusing it on repeats. A specified consistent path imposes a single orthant on $l\le Q$ distinct Gaussian coordinates, since the next query is fixed by previous answers. Their covariance matrix has diagonal one and off-diagonal entries bounded by $\rho$ from (6). All eigenvalues lie in $[1-v,1+v]$ for $v=Q\rho<1$, by the row sum bound. The density at $x\in\mathbb R^l$ is bounded above by

$$
 (2\pi)^{-l/2}(1-v)^{-l/2}\exp[-\|x\|^2/(2(1+v))].
$$

Integration over the path orthant gives at most $2^{-l}((1+v)/(1-v))^{l/2}$. Its independent-sign probability is $2^{-l}$. Summing this **multiplicative** bound over successful paths for the fixed $z$ and then averaging costs no factor for the number of possible transcripts. With (7) restored we obtain

$$
 \Pr[\text{classical success}]
 \le\frac4\lambda
 \left(\frac{1+Q\rho}{1-Q\rho}\right)^{Q/2}
 (Q+1)e^{-q^2 k/2}. \tag{10}
$$

Conditioning may make the signs highly dependent. That is why the orthant argument precedes conditioning.

**Choosing the sequence.** For each increasing $j$, first fix $q,\ell$. Then $d/m=q/\ell$ is fixed, and $Bd/(2n)=q/[8(\ell/2-q)]>0$ is independent of $k$. Choose $k\ge q^2$ sufficiently large for $h(n)\le\lfloor Bd/2\rfloor$, increasing $n$ at each step. This works however slowly $h(n)/n$ tends to zero. In fact $(R-r)/n\to0$. Along this sequence

$$
 \log_2 n=qk+O(1),\quad
 \log_2(1/\lambda)=(50+2j)k=o(\log n),\quad
 \log_2(1/\rho)=8q^2 k=\omega(\log n).
$$

For any fixed polynomial query bound, $Q^2\rho=o(1)$ so the ratio factor in (10) is $1+o(1)$. The exponential tail dominates every polynomial in $n$. Meanwhile $\lambda/16\ge1/n$ eventually, and the quantum shot count has the stated scaling. This proves Theorem 2. The choice of subsequence is an existence statement. If desired one may take the whole public two-parameter family and select the indicated subsequence for each claimed uniform guarantee.

## 9. What the comparison charges

| Item | Explicit clustered instances, Theorem 1 | Promise oracle, Theorem 2 |
|---|---|---|
| Input and design | Charge reduction, construction of $C,F$, term lists and any supplied settings. The competitor can bypass angle training entirely. | Public size parameters and one given three-bit value oracle. No learned instance advice. |
| Training | Section 3 includes the grid, every marginal estimate, restarts and final selection. A quantum training budget counts every cost or gradient shot. | $2N$ measured trials, two counters, one comparison, no gradients. |
| Preparation and measurement | Quantum shots need $n$ initializations, the phase implementation, $n$ rotations, measurement and scoring. The competitor uses classical draws. | Per shot use $n$ Hadamards, compute $C$ into three clean bits, apply the phase with fixed single-bit phases, uncompute, mix and read $n$ bits. |
| Output | Return the best repaired and rescored assignment at $T$. | $N$ fresh trials. At most $6N$ coherent oracle calls and $3N$ classical scoring calls in total, plus $O(nN)$ elementary work for fixed confidence outside the oracle and $O(n+\log N)$ working bits/qubits beyond its implementation. |

For a reversible implementation of work $W$ per query the oracle procedure would charge $O(N(W+n))$ work plus scoring and any construction cost. A supplied oracle and its inverse suffice, or use a self-inverse XOR value oracle. The required rotations at the two settings are Clifford operations. The diagonal oracle itself may be extremely costly. The random sign tables can be enormous, and the proof gives no efficient physical implementation, no advantage with explicit access to their construction, and no claim that this artificial optimization problem has practical utility. A polynomial bound on the expected number of classical queries at constant success would also contradict (10), by truncation at a sufficiently large constant times the expectation.

The quantum bounds assume fresh independent preparations and reliable classical control. A sufficient error budget is total variation error at most $\lambda/1024$ per shot in §7. For example the sum of half diamond-norm implementation errors over all operations, including preparation, oracle uses and readout, can be bounded by this quantity by telescoping. Under a union bound for $g$ faulty locations, per-location failure probability at most $\lambda/(1024g)$ suffices. A fixed physical error rate without protection need not meet this. Theorems 1 and 3 concern the ideal distribution. If only noisy inner-ball probability $\eta$ is known and the noise changes probabilities by at most $\eta/2$, use $\eta/2$ in the corresponding ideal theorem. No conclusion about unrestricted noise-assisted optimization follows.

The results address the benchmark's comparison at matched output quality and confidence for restricted circuit families. Neither a polynomial-time competitor with potentially large constants nor an oracle query separation settles the end-to-end practical question. For a useful explicit family beyond the upper bound one still needs a uniform circuit construction, evidence against the strongest applicable classical solvers, and an implementation-level resource comparison.

## 10. A finite certificate with separated query budgets

The asymptotic parameters in §5 are intentionally loose. Here is a separate, finite instantiation using the same proof with sharper bounds. It gives a reproducible integer check on both sides of the comparison. Its numbers are far outside a practical regime.

Use
$$
 m=2^{48},\quad d=24\cdot2^{24},\quad \ell=2^{21},\quad
 k=8,\quad B=2^{48},\quad \lambda=2^{-88},\quad \rho=2^{-232}.
$$
Take $w=m/2-d$, $n=4Bw$, $r=Bw$, $R=r+Bd/2$. In (5) replace $qk$ by $d/\ell=192$. The verifier computes the following bounds from the nodes.

* The binomial mode is at least $1/(4\sqrt m)$. Indeed at least $3/4$ of the mass is at distance less than $\sqrt m$ from the mean by the variance $m/4$, and there are at most $2\sqrt m$ such integers here. Using the ratio estimate of §5, each compensation node has mass at least $2^{-38}$ and each absolute correction is smaller. All changed nodes have mass **before correction** at least $2^{-7000}$.
* For $1\le t\le10$ compute $\sum_s(\pi_s-b_s)P_t(s)$ exactly, using only the 18 changed nodes. This is zero through order 7 and at most $\rho$ in magnitude at orders 8–10. Check the same sums with extra factor $(-1)^s$ for the opposite orders (also check the alternating sum at $t=0$). The recurrence used is
  $$
  P_0=1,\quad P_1=(m-2s)/m,\quad
  (m-t)P_{t+1}=(m-2s)P_t-tP_{t-1}.
  $$
  It follows by multiplying the elementary symmetric sum of order $t$ in $m$ signs by their sum, counting repeated and new indices, then normalizing.
* For $10\le t<m/4$, $|m-2s|+t\le m-t$ at every changed node. Thus the larger absolute value at orders 9 and 10 bounds all successive orders up to $m/4$ at that node. The sum of these maxima weighted by absolute corrections is below $\rho$, covering both ends of the order range. In the middle, Parseval gives $(1+2^{7000})/2^{m/2}<\rho^2$ as a bound on squared bias, since $\binom m{m/4}\ge4^{m/4}$. This certifies (6) for every character.
* With $Q=2^{112}$, $Q^2\rho\le1/256$. The likelihood factor in (10) is below two by $\ln((1+v)/(1-v))\le4v$ for $v\le1/2$. Using the general exponent $-d^2/(2m)$ from (9), the last exponential in (10) is $e^{-288}<2^{-288}$. Hence the success bound at $T=1$ is strictly below $2^{-84}$, using $Q+1<2^{113}$. In contrast take $\delta=1/3$ and replace $\ln 12$ by 3 in §7. Then $N=3\cdot2^{96}$, and $9N<2^{101}$ total coherent and scoring calls attain at least $2/3$ success even at $T=0$. Here $e^3>12$ follows already from the Taylor sum through degree three. Oracle calls of different kinds are charged one unit each in this comparison.

The verifier uses integer exponents for the large bounds. It also evaluates smaller underlying identities independently, including the direct complex amplitudes with the changed cost, and executes deliberately invalid variants. These computations certify the reported finite arithmetic and test the formulas. The analytical reductions, probability inequalities and asymptotic quantifiers are proved in the text.
