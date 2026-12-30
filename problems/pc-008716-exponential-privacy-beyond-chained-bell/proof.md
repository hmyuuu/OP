# Accepted-output moments and public hashing for an order Bell test

**PC-8716 (PC-008716) · Partial Result**

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## 1. Results and scope

Consider the two-setting, three-outcome CGLMP inequality in order form. All settings, the pass flag and the hash seed can be public. We prove the following results for the two reused devices and the prefix constraints of the [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-008716/).

* The maximum **accepted collision mass** of Alice's string for any fixed measurement of Eve, averaged over all settings and Eve's outcome, is exactly a binomial lower tail, for every block length and loss budget. The outcome string is subnormalized by acceptance **before** squaring. The proof allows both devices to retain arbitrary memory. We also obtain the exact asymptotic spectrum of powers greater than one, and a sharp smooth entropy rate.
* With the loss threshold \(q=1/5\), the honest qutrit implementation with \(5\%\) white noise rejects with probability at most \(\exp(-n/5000)\). Against **any** post-transcript choice from \(M\) measurements of Eve, with arbitrary outcome spaces and classical processing, a public linear hash has secrecy error
  \[
  \Delta\ \le\ \tfrac12\sqrt{M\,\Pr\{\mathrm{Bin}(n,1/4)\le n/5\}}
  \ \le\ \tfrac12\sqrt M\,2^{-n/200}.
  \]
  Thus \(M\le 2^{n/200}\) gives \(\Delta\le 2^{-n/400}/2\). The same bound uses a fractional covering cost or the real dimension of the accepted response vectors in place of the literal count. The dimension result allows infinitely many incompatible measurements.
* We separate the dependence of Eve's choice on the settings from its dependence on the seed. With bounded dependence on settings, an explicit higher-moment hash tolerates **any prescribed exponential rate** of measurement choices by increasing a constant in the seed length. A combinatorial family can tolerate all but an arbitrarily small positive rate of the entire seed length in this bound. Section 8 states the quantifiers, including the cost of dependence on the settings.
* Section 9 gives an exact weighted approximation problem (11) for the **unrestricted** secrecy error, and explicitly analyzes a **one-round memory attack** (pointed out in maintainer review on issue #13904, cf. [Arnon-Friedman and Ta-Shma, 1211.1125](https://arxiv.org/abs/1211.1125) and [Salwey and Wolf, 1601.07833](https://arxiv.org/abs/1601.07833)) showing that **this specific protocol (public settings $u$, public seed $s$, one-bit linear hash) is NOT exponentially secure against an unrestricted post-transcript no-signaling Eve**: its unrestricted secrecy error is at least $\Omega(1/n)$. Consequently, the bounded post-transcript measurement-family theorems in Sections 6–8 should be read as sharp conditional security guarantees identifying the exact resource barrier (exponential measurement count $M$, exponential response-span dimension $R_0$, or exponential seed-routing multiplicity $G$, enforced quantitatively by the rank lower bound in Section 6) that any unrestricted memory attack must cross.

### Model

Write \(U=(X^n,Y^n)\) for independent uniform setting pairs in \(\{1,2\}^2\), independent of the devices before the experiment. Let \(A_i,B_i\in\{0,\ldots,d-1\}\). We allow \(d\ge3\) in the classical bounds. The honest example takes \(d=3\). For each input \(z\) of Eve there is a law of \(A^n,B^n,E\) given the settings. Its \(AB\) marginal \(P\) is the same for all \(z\). The law of \(E,A_{\le i},B_{\le j}\) depends only on \(z,X_{\le i},Y_{\le j}\), also for empty prefixes. This is time-ordered no-signaling (TONS). All arguments below apply to finite Eve outputs and by integration to arbitrary outcomes. For instance, for each fixed \(z\) the finitely many submeasures indexed by device inputs and outputs have densities against the common law of \(E\). The prefix identities hold simultaneously almost everywhere.

For fixed \(z,e\), conditional on any positive-probability joint history through round \(i-1\), the next-round law is an ordinary bipartite no-signaling box. The denominator is independent of both current inputs, the joint numerator is independent of later inputs, and the two one-output numerators use prefix lengths \((i,i-1)\) and \((i-1,i)\). This argument also gives fresh uniform current settings given the past at fixed \(z,e\). We use this implication only in the forward direction. A general strategy depending on both complete local histories need not be TONS.

The trusted processor computes the test on the collected data and releases just the flag, all settings and an independent uniform seed \(S\). No correctness of a second key held by Bob is assumed. One can run this as randomness generation with two isolated laboratories. The key is a function of the raw Alice string and the public seed. Eve may choose her input after learning the transcript. Comparisons to ideal keep the entire transcript, Eve marginal and abort branch unchanged and replace the accepted bit by an independent fair bit. We denote this total variation distance by \(\Delta\). It equals pass probability times conditional distance when pass probability is positive. A conditional guarantee for protocols passing with probability at least \(\alpha>0\) follows by division by \(\alpha\). There is no claim of a bound uniform under conditioning on arbitrarily rare acceptance.

## 2. Test and honest realization

Loss is the indicated event for the uniformly sampled pair.

| \(x,y\) | Loss |
|---|---|
| \(1,1\) | \(A_1<B_1\) |
| \(1,2\) | \(B_2<A_1\) |
| \(2,2\) | \(A_2<B_2\) |
| \(2,1\) | \(B_1\le A_2\) |

Subscripts in this table denote settings. This is the [Zohren–Gill order form](https://arxiv.org/abs/quant-ph/0612020) of CGLMP, with a strictly three-valued comparison at \(d=3\). For example the win matrix for \(1,1\) has three different rows and rank three. The inequality uses ordered multi-outcome events, outside the binary Braunstein–Caves chained family. A deterministic assignment cannot satisfy \(B_1\le A_1\le B_2\le A_2<B_1\). The classical minimum loss \(1/4\) is attained by constant zero. Let \(L\) be the number of losses. Pass iff \(L\le l=\lfloor qn\rfloor\).

Use independent copies of
\[
 \rho_\nu=(1-\nu)|\Phi_3\rangle\langle\Phi_3|+\nu I_9/9,\qquad
 |\Phi_3\rangle=3^{-1/2}\sum_{j=0}^2 |jj\rangle .
\]
For Alice and Bob respectively the normalized basis vectors have components
\[
 3^{-1/2}\exp(2\pi i j(a+\alpha_x)/3),\qquad
 3^{-1/2}\exp(2\pi i j(-b+\beta_y)/3)
\]
with \(\alpha=(0,1/2)\), \(\beta=(1/4,-1/4)\). Orthogonality follows by summing third roots of unity. The pure probability is
\[
 \frac1{27}\left|\sum_{j=0}^2 \exp(2\pi i j(a-b+\alpha_x+\beta_y)/3)\right|^2.
\]
Summing the four loss regions and dividing by four gives
\[
 p_0=(11-8/\sqrt3)/36,\qquad
 p_\nu=(1-\nu)p_0+\nu\,5/12 .
\]
For the noise term, the three strict comparisons contain three cells each, the weak comparison six. The exact verifier derives the probabilities directly from the state and projectors. At \(\nu=1/20\), \(p_\nu<19/100\). Consequently \(q=1/5\) gives the stated completeness by the bounded-difference estimate below. More generally every \(\nu<(1/4-p_0)/(5/12-p_0)\) permits \(p_\nu<q<1/4\).

We will use this elementary concentration estimate. For a variable in \([0,1]\) of conditional mean \(m\), the conditional log moment generating function of \(V-m\) vanishes with its first derivative at zero. Its second derivative is a variance under exponential reweighting, at most \(1/4\) by comparison with the midpoint. Hence it is at most \(s^2/8\) at real \(s\). Iteration and Markov's inequality at \(|s|=4\epsilon\) give either one-sided tail at deviation \(n\epsilon\) bounded by \(\exp(-2n\epsilon^2)\), also for successive conditional means.

## 3. Cycle decomposition

Use vertices in four layers \(B_1,A_1,B_2,A_2\), one per outcome, and direct all edges to the next layer cyclically. Give an edge its joint probability at those settings. No-signaling says incoming and outgoing flow coincide at each vertex. Each layer sends one unit. Following positive edges until a vertex repeats gives a simple directed cycle. Subtract its minimum edge flow and repeat. This eliminates at least one edge per iteration and gives a convex decomposition into cycles normalized to one unit per layer.

Such a cycle visits \(k\) distinct vertices in each layer, \(1\le k\le d\), each outgoing edge carrying \(1/k\). In each setting pair, Alice is uniform on \(k\) letters and the pair is determined by Alice's letter. Some edge must lose by the cyclic order inequalities. Thus its average loss is at least \(p_k=1/(4k)\). This is exact. For every \(j=0,\ldots,k-1\), follow the three non-strict edges at value \(j\), then return to layer \(B_1\) at \(j+1\bmod k\). Only the wrap loses. These cycles are ordinary NS boxes. Independent products of them obey every prefix constraint. This argument also recovers the two-input vertex structure in [Barrett et al., Theorem 1](https://arxiv.org/abs/quant-ph/0404097).

## 4. Exact finite collision theorem

For fixed \(z,e\) define the subprobability
\[
 p_{u,e,z}(a)=\Pr(A^n=a,\ L\le l\mid U=u,E=e,z).
\]
Here and below averages over \(e\) are taken under its law at the indicated fixed input. For \(r>1\) put
\[
 F_r(n,l)=\sup_{P,z}\ \mathbb E_{u,e}\sum_a p_{u,e,z}(a)^r,
\]
where the supremum includes extensions satisfying the model. Write \(D(n,l)=\Pr(\mathrm{Bin}(n,1/4)\le l)\), extended by zero for negative budgets and one for \(l\ge n\).

**Theorem 1.** For every \(n,l\),
\[
 F_r(n,l)=D(n,l)\quad\text{if}\quad
 r\ge 1+\max_{2\le k\le d}\frac{\log((1-p_k)/(1-p_1))}{\log k}.
 \tag{1}
\]
In particular this includes \(r=2\). For \(d=3\) the cutoff is \(1+\log_2(7/6)\).

**Proof.** Condition on Eve and on the joint past. For a fixed current setting pair and fixed future settings, the accepted vector on remaining Alice strings is linear in the current box when all continuation kernels are held fixed. For null histories let the continuation be arbitrary legal one-step boxes. Jensen's inequality upper bounds its power sum by the average over the cycles in Section 3. This is a calculation with continuation kernels, without any assumption that individual continued components satisfy full prefix constraints.

For one cycle the \(k\) possible first Alice letters index disjoint blocks, each with a single Bob continuation, scaled by \(1/k\). Apply a uniform inductive bound \(H(n-1,l-\ell)\) on the average power sum of the continuation with immediate loss \(\ell\). Averaging the \(4k\) edges and using monotonicity in \(l\) gives the valid recursion
\[
 H(n,l)=\max_{1\le k\le d} k^{1-r}
 [(1-p_k)H(n-1,l)+p_k H(n-1,l-1)],\qquad
 H(0,l)={\bf1}_{l\ge0}.
 \tag{2}
\]
Monotonicity follows by induction. For (1) both coefficients are dominated by their \(k=1\) values, so \(H=D\). The independent constant-zero strategy has a point mass on each passing setting string and zero elsewhere, giving equality. If the cutoff fails, the optimal one-loss-edge cycle for a maximizing \(k\) beats \(D(1,0)\) at \(n=1,l=0\). The cutoff for a statement at all lengths is sharp. \(\square\)

One cannot replace the quantity on the left by the guessing probability just by dropping the square. The result concerns the power of the accepted vector. In particular no step factors a guess that can depend on the entire setting string.

## 5. Exact asymptotic spectrum and smoothing

All logarithms in exponents involving \(\exp\) are natural. For \(0<q<1/4\) and every \(r>1\),
\[
 \lim_{n\to\infty}\frac1n\log F_r(n,\lfloor qn\rfloor)
 =\min_{0<v\le1}\left\{-q\log v+
 \max_k\log\left[k^{1-r}(1-p_k+p_kv)\right]\right\}.
 \tag{3}
\]
Indeed, for each \(v\) the bound \(H(n,l)\le v^{-l}[\max_k k^{1-r}(1-p_k+p_kv)]^n\) follows directly from (2).

For the reverse direction set \(s=\log v\) and \(f_k(s)=(1-r)\log k+\log(1-p_k+p_ke^s)\). The maximum of the \(f_k(s)-qs\) is convex, tends to infinity at \(-\infty\), and has positive left derivative \(1/4-q\) at zero, since \(k=1\) alone maximizes there. At an interior minimizer the active derivatives bracket zero, by taking left and right derivatives of a finite maximum. Thus there are weights \(w_k\) on at most two active indices summing to one with
\[
 \sum_k w_k b_k=q,\qquad b_k=\frac{p_ke^s}{1-p_k+p_ke^s}.
\]
Run the one-loss-edge cycles in deterministic blocks of lengths \(n_k=w_kn+O(1)\) totaling \(n\), omitting zero weights. At fixed settings every possible Alice string has the same prior mass \(\prod k^{-n_k}\) and determines the loss count. The averaged power sum equals \(\prod k^{(1-r)n_k}\) times the ordinary pass probability. In block \(k\) require exactly \(j_k=n_k b_k+O(1)\) losses, rounding down and if needed subtracting a bounded number to ensure \(\sum j_k\le\lfloor qn\rfloor\). All positive-weight blocks grow and \(0<b_k<1\).

For \(j\) successes in \(m\) trials at parameter \(p\), the probability is between \(\exp[-mD_{\rm KL}(j/m\Vert p)]/(m+1)\) and \(\exp[-mD_{\rm KL}(j/m\Vert p)]\). This follows by changing parameter to \(j/m\), where \(j\) is a mode by ratios of consecutive terms. Here \(D_{\rm KL}(a\Vert p)=a\log(a/p)+(1-a)\log((1-a)/(1-p))\) with the continuous endpoint convention. Substituting \(D_{\rm KL}(b_k\Vert p_k)=b_k s-\log(1-p_k+p_ke^s)\) proves equality in (3). In particular \(D(n,\lfloor qn\rfloor)\) has exponent \(-D_{\rm KL}(q\Vert 1/4)\).

### Sharp smooth rate for a fixed measurement

Define \(h_d(q)\) as the least average of \(\log_2 k\) over weights on \(1,\dots,d\) with average \(p_k\le q\), for \(p_d<q<1/4\). It is the polygonal line through \((p_k,\log_2 k)\), since these lie on the strictly convex decreasing curve \(-\log_2(4p)\). In particular \(h_3(1/5)=2/5\).

For every \(0<h<h_d(q)\) and fixed \(z\) there are nonnegative subdistributions \(g_{u,e,z}\le p_{u,e,z}\) such that
\[
 \max_a g_{u,e,z}(a)\le 2^{-nh},\qquad
 \mathbb E_{u,e}\|p_{u,e,z}-g_{u,e,z}\|_1\le \exp(-2n\eta^2),
 \tag{4}
\]
where \(\eta=\min\{\sum w_kp_k:\sum w_k\log_2 k\le h\}-q>0\), with probability weights in the minimum. For \(q=1/5,h=1/5\), \(\eta=1/40\).

To prove this, simulate each successive conditional kernel by drawing its cycle before the fresh settings, then sampling one of its \(k_i\) possibilities. This is a classical representation for analysis at fixed \(z,e\). The loss indicators have conditional means at least \(p_{k_i}\) after the cycle draw. Retain only accepted paths with \(\sum_i\log_2 k_i\ge nh\). The discarded accepted paths have sum of conditional means at least \(n(q+\eta)\) and actual losses at most \(nq\). The concentration proof in Section 2 applies with the intermediate cycle draws included. For fixed settings and fixed target string \(a\), pre-sample the random choices of cycles at every possible history independently according to the kernels. In each resulting tree there is at most one path matching \(a\), since its Bob letters are forced. The probability of a retained matching path is \(\prod_i k_i^{-1}\le 2^{-nh}\). Averaging over trees proves (4).

This rate cannot be increased for a uniform guarantee of the form (4). For any \(h>h_d(q)\), choose weights with average loss strictly below \(q\) and average log size strictly below \(h\), by continuity and a small admixture of \(k=d\) if needed. Independent optimal cycles in rounded deterministic blocks pass with probability tending to one, while at every setting string their support has size \(2^{nh'+O(1)}\) for some \(h'<h\). A cap \(2^{-nh}\) retains vanishing mass. Eve can be trivial here. This sharpness statement concerns the smooth raw distribution.

## 6. What is paid for Eve's choice

Let \(f_s(a)\in\{-1,1\}\) be the sign of the extracted bit. A fixed measurement, called a parent \(j\), gives a decomposition of the **same** \(P\) into subnormalized TONS laws, labeled by its outcome \(e\). In the simplest case these are Eve's actual choices. For this parent define
\[
 b_j(u,s)=\mathbb E_{e|j}\left|\sum_a p_{u,e,j}(a)f_s(a)\right|.
\]
The factor for total variation is \(1/2\), as is seen by writing the two subprobabilities of the bit. The absolute value implements the best classical use of the outcome, including knowledge of the entire public transcript.

Consider a strategy whose accepted-branch observation at each \(u,s\) can be simulated by choosing a parent \(j\) with probabilities \(\pi_j(u,s)\) and classically processing its outcome. The simulation must reproduce the joint law with the raw data at this cell, including its pass mass. It suffices to reproduce the accepted marginal with \(A^n\). Giving Eve both the parent index and the unprocessed outcome is safe. This covers deterministic routing, classical randomization and groups of measurements having a common refinement. One may also bound the worst case by first picking a best measurement in each cell up to arbitrary precision, since there are finitely many public cells. All parent families below can be taken finite for that case. Define
\[
 M=\sum_j\max_{u,s}\pi_j(u,s),\quad
 B=\sum_j\max_u\mathbb E_s\pi_j(u,s),\quad
 G=\max_u\sum_j\max_s\pi_j(u,s).
 \tag{5}
\]
All three are at least one. The bounds hold for any such representation, so one can optimize over representations. When the routing depends only on the seed, \(B=1\). When arbitrary routing uses a menu of size \(m_0\), \(M\le m_0\). When routing is deterministic, \(G\) counts the largest number of distinct parents used at one fixed setting string. The pass flag may determine which routing to use. Its value is fixed on the branch being bounded.

We have
\[
 2\Delta\le \mathbb E_{u,s}\sum_j\pi_j(u,s)b_j(u,s).
 \tag{6}
\]
If Eve has an initial classical label independent of settings and seed with conditional TONS extensions, the estimates may be applied separately and averaged. No limit on this initial alphabet is needed.

### Public linear hash with all settings released

Encode Alice's raw string injectively as \(m=\lceil n\log_2 d\rceil\) bits, for instance by its base-\(d\) index. Take uniform \(s\in\{0,1\}^m\) and use \(f_s(a)=(-1)^{s\cdot\mathrm{enc}(a)}\) over the binary field. Orthogonality gives
\(\mathbb E_s|\sum_a p(a)f_s(a)|^2=\sum_a p(a)^2\), including the zero seed. By Jensen's inequality over \(e\), Theorem 1 and (6) with Cauchy–Schwarz under the routing probabilities,
\[
 4\Delta^2\le \mathbb E_{u,s}\sum_j\pi_j(u,s)b_j(u,s)^2
 \le M D(n,l).
 \tag{7}
\]
This permits the choice to depend jointly on every setting and the seed. For \(q=1/5\), the binomial generating function at \(v=3/4\) gives
\[
 D(n,l)\le [(15/16)^4(5/4)]^{n/5}<2^{-n/100}
\]
for \(n\ge1\), since \([(15/16)^4(5/4)]^{20}<1/2\). For general \(q\) exponential secrecy follows whenever \(\limsup n^{-1}\log M < D_{\rm KL}(q\Vert 1/4)\). This is a sufficient rate for hashing. The exactness of (1) does not assert tightness of (7).

### Dimension in place of a finite menu

There is a second bound that makes no assumption about common parents. For any **fixed** Eve measurement and any fixed binary decision on its outcome, represented by a sign \(d_e\), form the real array
\[
 r(u,a)=\mathbb E_{e|z}\ d_e\,p_{u,e,z}(a).
\]
Let \(R_0\) be the dimension of the real linear span of all these arrays for the given extension. Allow all measurements and all decisions, even if different ones are used at different public cells. Then for the public linear hash
\[
 4\Delta^2\le R_0 D(n,l).
 \tag{7a}
\]
Indeed the functions \(v(u,s)=\sum_a r(u,a) f_s(a)\) lie in a space of dimension at most \(R_0\). Each has squared norm at most \(D(n,l)\) in uniform \(L^2(u,s)\), by Parseval and Theorem 1. In an orthonormal basis \(\phi_i\) of that space, pointwise Cauchy–Schwarz bounds **every** \(|v(u,s)|\) by \(\sqrt{D(n,l)\sum_i|\phi_i(u,s)|^2}\). Take the supremum at each cell, then average and use concavity of the square root. The best binary decision at that cell is included since it can be frozen as one of the decisions in the family. This proves (7a).

More precisely, choose one sign-oriented decision and measurement for each cell \(c\) and let a square matrix have entries \(H_{cc'}=v_c(c')\) on the \(J_0\) public cells. Its diagonal gives twice the average distinguishing advantage when summed and divided by \(J_0\). The squared sum of all entries is at most \(J_0^2D(n,l)\). Hence a strategy attaining distance \(\Delta\) requires \(\operatorname{rank}H\ge4\Delta^2/D(n,l)\), by the same subspace argument on just its rows. This applies directly to the unrestricted problem as a necessary condition, even if every cell uses a different measurement: in particular, any unrestricted attack achieving inverse-polynomial bias \(\Delta = \Omega(1/n)\) (such as the one-round memory attack in Section 9) **must** exploit an exponentially high-dimensional family of incompatible post-transcript measurements with \(\operatorname{rank}H = \Omega(n^{-2} 2^{n/100})\). If each function has a uniform pointwise approximation of error \(\xi\) in one \(R\)-dimensional space, the same proof gives \(2\Delta\le\xi+\sqrt R(\sqrt{D(n,l)}+\xi)\) by the triangle inequality.

## 7. An explicit higher-moment hash

Take any integer \(t\ge1\). Use public signs \(f_S(a)\) that are unbiased and \(2t\)-wise independent. For example embed the raw indices in a field of \(2^m\) elements, sample \(2t\) independent uniform coefficients of a polynomial of degree at most \(2t-1\) and take one fixed nonzero binary linear coordinate of its value. Existence of the field follows by taking the roots of \(X^{2^m}-X\) in a splitting field. They are distinct by the derivative and closed under arithmetic by the Frobenius identity. Interpolation at any at most \(2t\) distinct points is surjective, hence the evaluations are uniform independent. There are \(2tm\) public random bits.

For nonnegative \(g\) with mass at most one and cap \(2^{-nh}\),
\[
 \mathbb E_s|\textstyle\sum_a g(a)f_s(a)|^{2t}
 \le (2t-1)!!\,(\textstyle\sum_a g(a)^2)^t
 \le (2t)^t2^{-nht}.
\]
Only even multiplicities survive the expansion, and each surviving term is counted by at least one pairing of its positions. Replace \(p\) by \(g\) from (4) in (6). The discarded term is at most \(B\exp(-2n\eta^2)\), by averaging over seeds first for each \(u,j\). For the retained term apply the \(2t\)-power Jensen inequality under \(u,s,j,e\), then bound each \(\pi_j(u,s)\) by \(\max_s\pi_j(u,s)\) at fixed \(u\). This proves
\[
 2\Delta\le B\exp(-2n\eta^2)+\sqrt{2t}\ G^{1/(2t)}2^{-nh/2}.
 \tag{8}
\]
In the numerical example \(h=1/5\), if \(B\le\exp(n/1600)\) and \(G\le 2^{Rn}\) choose any fixed integer \(t>5R\). Both terms then decay exponentially. In particular a measurement selected by the seed alone can have any prescribed finite rate \(R\), with arbitrary subsequent **classical** use of all settings. The order \(t\) is selected in the protocol before the experiment. It cannot be taken after an unrestricted strategy has been chosen.

## 8. A family tolerating nearly the full seed rate

Here is a stronger existence result at the price of an inefficient table. Fix any seed rate \(\sigma>0\) and a fixed \(h,\eta\) as in (4). There is a single sequence of public hash families indexed by \(m_s=\lceil\sigma n\rceil\) bits giving, for every fixed \(0<\epsilon<\sigma\), exponential secrecy for all strategies satisfying
\[
 B\le \exp(n\eta^2),\qquad G\le 2^{(\sigma-\epsilon)n}.
 \tag{9}
\]
The inputs can all be public as in (6). In the variant releasing only the flag and seed, every routing by those data has \(B=1\), and the result still holds with the indicated restriction on \(G\). The bit uses no private seed in either variant.

Let \(N=d^n,\ J=2^{m_s}\). For every integer \(\lceil\sqrt n\rceil\le b\le\min(nh/8,m_s/3)\), set
\(K=2^{\lfloor nh/2\rfloor}\), \(T=2^{3b}\), \(a_0=2^{-b}\).
Take a table of independent fair signs, one row per seed and one column per raw string. For every \(K\)-subset of columns and every \(T\)-subset of rows require the absolute average on that rectangle to be at most \(a_0\). The failure probability is at most
\[
 2N^K J^T\exp(-KT a_0^2/2)
\]
for each \(b\) by the concentration bound applied to rescaled signs and a union bound. Here \(T a_0^2\ge 2^{\sqrt n}\) and \(K a_0^2\ge 2^{nh/4-1}\), while \(\log N,\log J=O(n)\). The bound tends to zero even summed over the \(O(n)\) choices of \(b\). For all sufficiently large \(n\) take the first sign table in lexicographic order satisfying all these conditions. For small lengths where the condition is impossible use any table. Existence and the finite search definition require no random oracle. For a given gap use \(b=\lfloor\delta n\rfloor\) with \(0<\delta<\min(h/8,\epsilon/4)\) in this same table.

If a retained subdistribution \(g\) in (4) has mass less than \(2^{-nh/2}\), charge this entire mass. Otherwise its normalization has all probabilities at most \(1/K\), and is a convex combination of uniform laws on \(K\)-subsets. Indeed any two coordinates strictly between zero and \(1/K\) can be perturbed oppositely until one hits an endpoint, splitting the vector into two simpler ones. Exactly one interior coordinate is impossible by the total mass. Thus for this normalized law fewer than \(T\) rows have signed mean above \(a_0\) and fewer than \(T\) below \(-a_0\). This argument applies for each \(u,j,e\) separately. Even though the exceptional rows can vary with \(e\), summing their weights in (6) costs at most \(2TG/J\), since \(\pi_j\) is chosen before the parent outcome. Therefore
\[
 2\Delta \le B e^{-2n\eta^2}+2^{-nh/2}+a_0+2TG/J.
 \tag{10}
\]
All terms decay exponentially under (9). For example in the flag-and-seed variant, along any subsequence with advantage \(2^{-o(n)}\), the minimum number of parents with seed-only routing must be \(2^{\sigma n-o(n)}\) in exponential order. Indeed any positive rate gap on a further subsequence would contradict (10), and one parent per seed always suffices. No bound in this argument rules out a separate incompatible choice at every seed.

## 9. An exact criterion without a measurement bound

Here the hash family is fixed and all \(u,s\) are public. Use real arrays indexed by \((u,a,b)\) of complete input and output strings. Let \(V\) be the linear subspace defined by all prefix marginal equalities, including equality of total masses across \(u\). A normalized nonnegative array in \(V\) has mass one at every \(u\). Set \(W=V^\perp\) for the ordinary unweighted dot product, so \(W\) is spanned by differences of indicators of the same output prefix at two settings agreeing on the associated input prefixes. For a target cell \((u,s)\) write
\[
 c_{u,s}(u',a,b)={\bf1}_{u'=u}\,{\bf1}_{L(u',a,b)\le l}\, f_s(a).
\]
Then the worst case over **all** TONS extensions is exactly
\[
 2\Delta_{\rm worst}
 =\max_{P\in V,\ P\ge0,\ P\ \mathrm{normalized}}\ 
 \mathbb E_{u,s}\ \min_{w\in W}
 \sum_{u',a,b} P(u',a,b)\,|c_{u,s}(u',a,b)-w(u',a,b)|.
 \tag{11}
\]
Additional linear constraints on the marginal data can be imposed in the outer maximum. In particular the inner sum runs over **all** setting strings with no extra normalizing factor.

To prove the identity, fix the marginal \(P\). In one cell, optimally sign Eve's outcomes according to the sign of their contribution to the accepted bias. This amounts to a binary split \(P_+,P_-\) into nonnegative arrays in \(V\) with sum \(P\). The difference \(D'=P_+-P_-\) belongs to \(V\) and satisfies \(|D'|\le P\). Conversely these constraints suffice by \(P_\pm=(P\pm D')/2\). All cellwise splits are jointly allowed in one extension by indexing separate Eve inputs by the cells, each with the same marginal. This uses precisely the prefix model. Thus each optimal doubled distance contribution is \(\max_{D'\in V, |D'|\le P}\langle c,D'\rangle\).

For completeness, choose a matrix \(R\) with kernel \(V\). Dualizing the constraints \(RD'=0\) with free multipliers \(y\) and \(\pm D'\le P\) with nonnegative multipliers \(v^\pm\) gives \(R^\top y+v^+-v^-=c\), minimizing \(\langle P,v^++v^-\rangle\). For fixed \(y\) the positive and negative parts attain the componentwise minimum. Finite linear programming duality applies because zero is feasible and the box is bounded. This proves (11), including when \(P\) has zeros. In particular any choice of prefix differences approximating the signed acceptance tests with exponentially small weighted error uniformly in \(P\) would suffice. The formula exposes why optimizing over measurements separately after publication cannot be replaced by a fixed-measurement entropy theorem.

### One-round memory attack against unrestricted Eve (protocol not exponentially secure)

In fact, as pointed out during maintainer review (issue #13904; cf. [Arnon-Friedman and Ta-Shma, 1211.1125](https://arxiv.org/abs/1211.1125) and [Salwey and Wolf, 1601.07833](https://arxiv.org/abs/1601.07833)), the protocol studied here—which releases all settings \(u\) and the hash seed \(s\) and outputs a one-bit linear hash \(f_s(A)\)—is **not** exponentially secure against an unrestricted post-transcript no-signaling Eve; its secrecy error is at least \(\Omega(1/n)\):

1. **Feasible TONS decomposition of the honest 5%-noise product box.** Every entry of the single-round honest \(5\%\)-white-noise qutrit box \(P_{\rm hon}(a,b|x,y)\) is at least \(0.05/9 = 1/180\). For Eve input \(z = (i, u, s)\) and binary outcome \(e \in \{+,-\}\), let the devices run the honest i.i.d. box \(P_{\rm hon}\) in every round \(t \ne i\). In round \(i\), given Alice's earlier outputs \(a_{<i}\), let \(a_i^+(a_{<i}, u, s), a_i^-(a_{<i}, u, s) \in \{0,1,2\}\) respectively maximize and minimize the conditional expectation \(M_i(a_{<i}, a_i) := \mathbb E_{\rm hon}[f_s(A) \mid A_{<i} = a_{<i}, A_i = a_i, U = u]\). For all four setting pairs \((x_i, y_i) \in \{1,2\}^2\), define the round-\(i\) conditional law by shifting probability \(e \cdot \frac{1}{180}\) from \((a_i^-, b_i = 0)\) to \((a_i^+, b_i = 0)\).
2. **Prefix constraints and marginal preservation.** Because every entry of \(P_{\rm hon}\) is at least \(1/180\), both \(e = \pm\) laws are nonnegative. Because both shifted outcomes share \(b_i = 0\) and sum to zero, Bob's marginal is unchanged for every \((x_i, y_i)\). Because the shift is identical across all four settings \((x_i, y_i)\) and depends only on past Alice outputs \(a_{<i}\) (and the fixed Eve input \((i,u,s)\)), all time-ordered no-signaling prefix constraints hold identically. Averaging over uniform \(e \in \{+,-\}\) recovers the exact honest \(5\%\)-noise product box \(P_{\rm hon}^{\otimes n}\), which passes the acceptance test with probability at least \(1 - e^{-n/5000}\).
3. **\(\Omega(1/n)\) secrecy error via the Doob martingale identity.** Let \(M_k = \mathbb E_{\rm hon}[f_s(A) \mid A_{\le k}, U = u]\) be the Doob martingale of \(f_s(A)\) under the honest product box. For every nonconstant linear hash \(f_s\) (occurring with probability \(1 - 2^{-m}\)), the variance identity gives \(\sum_{i=1}^n \mathbb E[(M_i - M_{i-1})^2] = \operatorname{Var}_{\rm hon}(f_s(A)) = \Omega(1)\). Since \(|M_i - M_{i-1}| \le 2\), we have \(\mathbb E|M_i - M_{i-1}| \ge \frac{1}{2}\mathbb E[(M_i - M_{i-1})^2]\), and at every history \(a_{<i}\) the range \(\max_{a_i} M_i - \min_{a_i} M_i\) is at least \(|M_i - M_{i-1}|\). Thus for the best round \(i = i(u, s)\), the shift of \(\pm 1/180\) induces an unconditioned bias of \(\Omega(1/n)\) on \(f_s(A)\); subtracting the exponentially small abort mass \(e^{-n/5000}\) leaves total variation secrecy error \(\Delta_{\rm worst} = \Omega(1/n)\).

**What the bounded-family theorems establish in light of this attack.** This attack confirms that the general unrestricted protocol of PC-8716 cannot be achieved by releasing all settings and applying a public linear hash to the CGLMP order test. Instead, our results establish: (i) the exact finite-round accepted collision mass \(\Pr[\mathrm{Bin}(n,1/4)\le n/5]\) and sharp smooth raw min-entropy rate \(2/5\) bits/round for any fixed Eve measurement under arbitrary TONS memory (Theorems in §§4–5); (ii) exponential privacy amplification whenever Eve's post-transcript measurement family satisfies an explicit complexity bound (\(M \le 2^{n/200}\), response dimension \(R_0 \le 2^{n/200}\), or bounded seed-routing \((B, G)\) in §§6–8); and (iii) by the rank lower bound of Section 6, an explicit structural explanation of why the one-round memory attack succeeds only by indexing exponentially many incompatible \((i,u,s)\)-dependent measurements (\(\operatorname{rank} H = \Omega(n^{-2} 2^{n/100})\)).

## 10. Position relative to the sources

* [Arnon-Friedman and Ta-Shma, 1211.1125](https://arxiv.org/abs/1211.1125) discuss the chained test and memory, and [Salwey and Wolf, 1601.07833](https://arxiv.org/abs/1601.07833), Corollary III.9, discuss majority and adaptive one-round perturbations; as shown in Section 9, the same one-round memory mechanism yields \(\Omega(1/n)\) secrecy error against our specific CGLMP linear-hash protocol when Eve's post-transcript measurements are unrestricted. [Brunner et al., Bell nonlocality](https://arxiv.org/abs/1303.2849), the discussion of privacy amplification on p. 34 of the preprint, explicitly distinguishes other Bell inequalities.
* [Ramanathan, Banacki and Horodecki, 2108.08819](https://arxiv.org/abs/2108.08819), Section II, analyze public weak sources and a different noise regime. [Ramanathan, Liu and Wu, 2506.17020](https://arxiv.org/abs/2506.17020), Theorem 1 and discussion, separate raw guessing from privacy amplification. No accumulation assumption from that work is used here.
* The order game and bases are from [Zohren and Gill](https://arxiv.org/abs/quant-ph/0612020), equations (3)–(7), also [Zohren et al.](https://arxiv.org/abs/1003.0616), equations (6)–(9). The cycle proof uses the two-input structure also classified in [Barrett et al.](https://arxiv.org/abs/quant-ph/0404097). No claim of optimizing the quantum value is needed.

**Summary of status.** Our specific public-setting linear-hash protocol is **not** exponentially secure against an unrestricted post-transcript TONS Eve (Section 9 proves secrecy error \(\Omega(1/n)\) via the reviewer's one-round memory attack). The general existence question of PC-8716—whether *some* other non-chained Bell protocol achieves exponential TONS privacy amplification against unrestricted Eve—remains open. Our positive theorems establish exact accepted collision moments, sharp fixed-measurement smooth raw entropy, the exact unrestricted LP criterion (11), and exponential extraction strictly under the bounded post-transcript measurement-family conditions (7), (7a), (8), or (9) (together with the exponential rank barrier \(\operatorname{rank} H \ge 4\Delta^2 / D(n,l)\) that any unrestricted attack must cross).

