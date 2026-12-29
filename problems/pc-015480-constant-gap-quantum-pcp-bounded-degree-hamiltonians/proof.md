# Bounded occurrence by separating degree scales in local Hamiltonians

**PC-15480 (PC-015480) · Partial Result**

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

**Abstract.** We reduce general constant-gap local Hamiltonians to bounded occurrence, with the same qubit locality. For any fixed additive tolerance the reduction uses linearly many output qubits and terms in the input term count. It preserves the set of realizable tuples of local marginals to that tolerance in average trace distance, after averaging over realizations of each term. A shifted partition controls the cost of removing entanglement across degree scales. Sampling whole-band replicas then admits a common decoder for every output state. We also give a matching order-of-width example for the ideal grid construction and a separate reduction to bipartite two-local interactions. The reverse reduction establishes an equivalence of hardness questions. Unconditional QMA-hardness remains open.

## 1. Result and scope

Consider an explicit list of nonempty or empty supports $S_1,\ldots,S_m$ on qubits, $m\ge1$, $|S_j|\le k$, with $k\ge1$. Repetitions count. Keep the order of the tensor factors of each support. Write $d_v=\#\{j:v\in S_j\}$ and suppress unused qubits. Thus $\sum_v d_v\le km$. For an assignment of effects $0\preceq h_j\preceq I$ to the supports put

$$
 H=\frac1m\sum_{j=1}^m h_j,\qquad e(H)=\lambda_{\min}(H).
$$

Identities outside a specified support are implicit. Use trace distance $T(X,Y)=\tfrac12\|X-Y\|_1$ and the metric
$\Delta(x,y)=m^{-1}\sum_j T(x_j,y_j)$ on tuples of local states. In particular the energy functional of any assignment of effects is 1-Lipschitz in this metric, by the variational characterization of trace distance.

**Theorem 1 (bounded occurrence).** For every fixed $k$ and rational $0<\eta\le1$, a uniform classical randomized polynomial-time map on **supports alone** produces $C$ ordered realizations $S'_{jt}$ of each $S_j$, $1\le t\le C$. There are at most $k(1+C)m$ output qubits and every one occurs at most $D$ times. The following constants suffice.

$$
 W=\left\lceil k(3k+5)/\eta\right\rceil,\quad
 \xi=\eta/2^{k+1},\quad C=\left\lceil 8(3k+6)/\xi^2\right\rceil,\quad
 D=\left\lceil 64k C\,4^W/\eta\right\rceil .
$$

Write $x_j(\rho)=\rho_{S_j}$ and $y_j(\omega)=C^{-1}\sum_t\omega_{S'_{jt}}$, using the specified identifications. The map has two guarantees.

1. For every random tape and every input state $\rho$, some output state $\omega$ satisfies $\Delta(x(\rho),y(\omega))\le\eta$.
2. With probability at least $15/16$ there is an explicit marginalization channel $\mathcal D$ such that **every** output state $\omega$ satisfies $\Delta(y(\omega),x(\mathcal D\omega))\le\eta$.

Consequently, putting exactly $h_j$ at every realization of $S_j$ and averaging the $Cm$ terms gives $H'$ with

$$
 e(H')\le e(H)+\eta\quad\text{always},\qquad
 e(H')\ge e(H)-\eta\quad\text{with probability at least }15/16.
 \tag{1}
$$

The good event works simultaneously for all choices of the effects. The first guarantee is existential and need not be a channel. In particular, the proof never requires copying an unknown quantum witness.

**Corollary 2.** For an input promise gap at least a fixed $\varepsilon>0$, choose a fixed rational $0<\eta\le\min(1,\varepsilon/4)$. Output the thresholds $a+\eta,b-\eta$. Their separation is at least $\varepsilon/2$. YES inputs map to YES on every tape and NO inputs map to NO with probability at least $15/16$. Locality is unchanged. Thus the general constant-gap conjecture in the card's averaged-effects convention and its bounded-degree version are equivalent under bounded-error, decision-preserving quantum reductions. Here success means producing a promised instance with the right answer. Different successful runs may produce different instances. Section 6 gives the composition details.

This addresses the reverse implication identified in the [problem statement](https://openrsi.foundation/openrsi-physics/commons/p/PC-015480/). It leaves open the unconditional QMA-hardness of either problem. It gives no amplification from an inverse-polynomial input gap. Appendix A further reduces the bounded-degree problem to bipartite two-local instances.

### Why group by degree?

Many occurrences of a qubit can come from the same few entangled interactions. Splitting each site independently could destroy even Bell pairs. Instead, we find a partition into degree bands for which a mixture of states factoring **between entire bands** suffices on the specified supports. A high band can be separated by learning about it on cheaper, lower-degree qubits. The key estimate charges each observation according to the largest degree it disturbs. Summing the charges over shifted boundaries gives an error independent of the number of scales.

We then replicate entire bands. Selecting one replica per band defines a valid state on the original qubits, even if all replicas were entangled. This gives an exact decoder for the average over selections. Sparse random samples approximate that average uniformly, and a repair step enforces a worst-case degree bound.

## 2. A cut with degree-dependent measurement costs

Let $A,B$ partition the active qubits at some stage, with all earlier groups already removed from each support. Write $U_j=S_j\cap A$, $V_j=S_j\cap B$ for the current portions. Use original degrees as upper bounds on the remaining incidences. Let $L>0$. For a crossing term ($U_j,V_j$ both nonempty) put $d_j^-=\max_{v\in V_j} d_v$.

**Lemma 3.** Given any state $\rho$ of $AB$, there is a finite ensemble of product states $\alpha_z\otimes\beta_z$ with average $\sigma$ such that

$$
 \sum_j T(\rho_{U_j V_j},\sigma_{U_j V_j})
 \le L|A|+\sum_{j\ \mathrm{crossing}}
 \min\{1,\,2\cdot3^k\sqrt{k d_j^-/L}\}.
 \tag{2}
$$

The left side uses distance to the ensemble average. Individual branches may be far from the original state.

*Proof.* On one qubit use the six effects and reconstruction matrices

$$
 F_{P,s}=(I+sP)/6,\qquad G_{P,s}=(I+3sP)/2
 \quad (P=X,Y,Z,\ s=\pm1).
$$

The effects sum to $I$. Substituting $I,X,Y,Z$ shows $M=\sum_{P,s}\operatorname{tr}(F_{P,s}M)G_{P,s}$. Each $G$ has eigenvalues $2,-1$. Tensoring and using the triangle inequality gives $\|M\|_1\le3^r\sum_x|\operatorname{tr}(F_x M)|$ on $r$ qubits, where $F_x$ denotes the product effect.

Let $X_R$ denote the classical outcomes on a set $R$ in the hypothetical full product measurement. Use natural logarithms. Start with $S=\varnothing$ in $B$. As long as an untouched crossing term ($V_j\cap S=\varnothing$) satisfies

$$
 I(X_A:X_{V_j}\mid X_S)>2k d_j^-/L ,
 \tag{3}
$$

adjoin its $V_j$ to $S$. This is a choice from a fixed classical law, using conditional mutual information averaged over the conditioning variable. It does not branch on any realized outcome. Each step adds a new site. The chain rule bounds the sum of the left sides over the chosen terms by $H(X_A)\le |A|\log 6<2|A|$ for $A\ne\varnothing$. The number of term indices touched, including noncrossing ones, is at most

$$
 \sum_{v\in S}d_v\le\sum_{j\ \mathrm{chosen}} k d_j^- \le L|A|.
$$

This also holds for an empty selection. Charge each touched term distance at most one.

Physically measure only $S$, record $z$, and replace the measured sites by fixed qubits. Let $\tau_z$ be the resulting conditional state of $AB$. Take $\alpha_z=(\tau_z)_A$, $\beta_z=(\tau_z)_B$, with the measurement probabilities. On untouched supports the average of $\tau_z$ has the original marginal by trace preservation on $S$. If a support is entirely on one side, taking the product of the two conditional marginals keeps that marginal unchanged. For an untouched crossing support, product measurement on it in $\tau_z$ has exactly the conditional law of $(X_{U_j},X_{V_j})$ given $X_S=z$, since the measurements are disjoint. On $\alpha_z\otimes\beta_z$ it has the product of those conditional marginals.

For classical laws $p,q$, $\|p-q\|_1\le\sqrt{2D_{\rm KL}(p\|q)}$. Indeed, group outcomes by the sign of $p-q$ using log-sum. The binary divergence as a function of its first probability has second derivative $1/[u(1-u)]\ge4$ and vanishes with zero slope at equality. The endpoints follow by limits. Reconstruction, convexity, this inequality, Cauchy–Schwarz and the chain rule now give

$$
 \begin{aligned}
 T(\rho_{U_j V_j},\sigma_{U_j V_j})
 &\le 3^k\sqrt{2 I(X_{U_j}:X_{V_j}\mid X_S)}\\
 &\le 3^k\sqrt{2 I(X_A:X_{V_j}\mid X_S)}
 \le 2\cdot3^k\sqrt{k d_j^-/L}.
 \end{aligned}
$$

Here we relaxed the factor $1/2$ from trace distance. The stopping condition supplies the last inequality. Capping by one proves (2). $\square$

## 3. The shifted partition

Set $b_v=\lfloor\log_4 d_v\rfloor$ for active qubits. For a shift $s\in\{0,\ldots,W-1\}$, group all qubits with $q\le b_v<q+W$ into a band $A_q$ for each integer $q\equiv s\pmod W$. The lower endpoint $q$ is the grid boundary, even for a partly empty band. Process nonempty bands from high to low. At a cut, $A=A_q$ and $B$ consists of all qubits with $b_v<q$. Only $q\ge1$ need be cut. Use $L=4^q$.

For each crossing support choose a vertex $v(j,q)$ of maximum degree in $V_j$ with fixed tie breaking. Set $K=3k+2$ and $f(r)=\min(1,2^{K-r})$ for integers $r\ge1$. Since $d_v<4^{b_v+1}$ and $4\cdot 3^k\sqrt k\le 2^{3k+2}$, the second charge of (2) is bounded by $f(q-b_{v(j,q)})$. Define an explicitly computable cost

$$
 U_s=\sum_{\substack{q\equiv s\bmod W,\ q\ge1\\ A_q\ne\varnothing}}
 \left(4^q |A_q|+\sum_{j\ \mathrm{crossing\ at}\ q} f(q-b_{v(j,q)})\right).
 \tag{4}
$$

A support crosses at $q$ exactly when it meets both $A_q$ and the union of lower bands. A term may have met earlier bands too. Including the first cost for a cut with no lower sites is harmless.

**Lemma 4.** The shift minimizing (4) has $U_s\le\eta m$. For that same shift and every $\rho$, a convex combination $\pi$ of products over whole bands satisfies $\Delta(x(\rho),x(\pi))\le\eta$.

*Proof.* Across all shifts each integer boundary occurs once. For each $v$, its share of first charges is at most $\sum_{q=1}^{b_v}4^q\le4d_v/3$. For each incidence $(j,v)$ its share of second charges is at most $\sum_{r=1}^{\infty}f(r)=K+1$. Indeed a charge to $v$ requires $q>b_v$ and at each such $q$ there is at most one charge to this incidence. Hence

$$
 \sum_s U_s\le (4/3+K+1)\sum_v d_v\le k(3k+5)m .
$$

Divide by $W$. In particular the chosen grid is independent of the state and the matrices.

Apply Lemma 3 to the highest band and all lower bands. In each resulting branch keep the factor on the highest band, then apply the next cut to the conditional lower state, and continue. To see the error bound, at any step fix a branch of the earlier cuts. Its previous factors are tensor-multiplied by the active state before replacement and by the new ensemble average afterwards. Taking the marginal of the fixed previous factors gives a trace-one positive tensor factor, which leaves the trace distance unchanged. Convexity averages the bound over earlier branches without increasing it. The triangle inequality then sums (2) over all cuts and gives at most $U_s$ in unnormalized distance. Any final band is kept intact. $\square$

Only integer binning, support counting, dyadic arithmetic and minimization of (4) enter the algorithm. The information tests and the ensembles are used solely in the proof.

## 4. Replication, sampling and repair

Use a minimizing shift, breaking ties by the least shift. For each nonempty band allocate

$$
 R_q=4^{\max(q,0)}
$$

disjoint replicas of the entire band. These are physical registers, with no equality tests. For $v\in A_q$ we have $R_q\le d_v<4^W R_q$. The initial number $N$ of output qubits is at most $\sum_v d_v\le km$.

For an initial output state $\omega_0$ define $\mathcal D_0$ by independently selecting a uniform replica of each band, keeping those registers, relabeling, and discarding the rest. Average over the selections. This is a channel. In particular, testing any single original support in $\mathcal D_0\omega_0$ is equivalent to choosing a fresh uniform replica **per band met by that support**, then testing its factors there. The marginals so averaged come from one common original state.

The actual output is built as follows.

1. For every $(j,t)$ independently, select a uniform replica for each band met by $S_j$. Within a band, all the sites of this occurrence use that one replica. Denote the resulting support by $T_{jt}$ and put $M=Cm$.
2. Count occurrences of each initial output qubit in the list $T_{jt}$. Mark every occurrence touching any qubit whose count exceeds $D$. For each marked occurrence move its **entire support** to a private fresh set of qubits in the same order. Use $S'_{jt}=T_{jt}$ for unmarked occurrences. Keep even the now unused initial registers. The final channel $\mathcal D$ discards all private registers and applies $\mathcal D_0$.

Each count after repair is at most $D$, as the previously overfull sites lose all occurrences and private sites have degree one. There are at most $N+kM$ qubits. All choices use an exact number of fair bits since $R_q$ is a power of four. For fixed parameters the number of occurrences is linear in $m$, with $O(k\log(m+1))$ random bits per occurrence. Only incidences and labels need to be processed. Matrices are copied verbatim when constructing $H'$.

**Forward direction, every tape.** In one branch of Lemma 4 write the band product as $\bigotimes_q \alpha_q$. Put $\alpha_q^{\otimes R_q}$ on the replicas. Every unmarked occurrence has the correct marginal of this product, including all within-band correlations. Put a separate copy of the branch's $S_j$ marginal on each private set for $j$. Mix the resulting states with the probabilities of Lemma 4. This realizes $y(\omega)=x(\pi)$ exactly, proving the first guarantee of Theorem 1.

**Repair cost.** Fix an occurrence and one endpoint, conditioning on that occurrence's selections. If the site is a replica of $v\in A_q$, its expected count from other occurrences is $(C d_v-1)/R_q<C4^W$. For its full count to exceed $D$, at least $D$ other occurrences are necessary. By Markov's inequality and a union bound, the probability that the occurrence is marked is at most $kC4^W/D\le\eta/64$. For the fraction $F$ marked,

$$
 \Pr[F>\eta/2]\le 1/32.
 \tag{5}
$$

Let $y^0_j(\omega_0)=C^{-1}\sum_t(\omega_0)_{T_{jt}}$, with $\omega_0$ the initial-register marginal of the final state $\omega$. For every $\omega$, $\Delta(y(\omega),y^0(\omega_0))\le F$, since each changed occurrence costs at most one. The argument requires no independence after marking.

## 5. Uniform control of the sampled marginals

We give an elementary matrix moment argument. If $Y_1,\ldots,Y_M$ are independent, centered, Hermitian contractions of dimension $d$ and $1\le p\le M$ is an integer, then

$$
 \Pr\!\left[\left\|\frac1M\sum_iY_i\right\|\ge u\right]
 \le d\left(\frac{4p}{Mu^2}\right)^p,\qquad u>0 .
 \tag{6}
$$

In the expansion of $\mathbb E\operatorname{tr}(\sum_iY_i)^{2p}$ every word with a singleton index vanishes by conditioning on the other matrices, even for noncommuting factors. Each other word has trace of absolute value at most $d$ and uses $\ell\le p$ distinct indices. Choose the first-occurrence positions, their labels, then at most $\ell$ possibilities for each remaining position. The number of words is at most

$$
 \sum_{\ell=1}^p {2p\choose\ell}M^\ell\ell^{2p-\ell}
 \le 4^p (Mp)^p ,
$$

because $M\ge p$ and $M^\ell p^{2p-\ell}\le (Mp)^p$. The trace of the even power dominates the corresponding power of the norm. Markov's inequality proves (6).

For each $j$ choose any signed Pauli string $P_j$ on $S_j$ (allow identity) and put $E_j=(I+P_j)/2$. There are at most $2^{(2k+1)m}$ lists of choices. Write $E_{jt}$ for the effect on $T_{jt}$, embedded in the initial registers, and $Y_{jt}=E_{jt}-\mathbb E E_{jt}$. These variables are independent for a fixed list. They are centered Hermitian contractions since both terms lie in $[0,I]$. Their averages against $\omega_0$ satisfy

$$
 \operatorname{tr}\!\left(\omega_0\,\frac1M\sum_{j,t}Y_{jt}\right)
 =\frac1m\sum_j\operatorname{tr}\left(E_j\left[y^0_j(\omega_0)-x_j(\mathcal D_0\omega_0)\right]\right).
 \tag{7}
$$

The expectation term is exact by the selection rule for $\mathcal D_0$.

Take $p=(3k+6)m\le M$, $u=\xi$, $d=2^N$ in (6). The base $4p/(M\xi^2)$ is at most $1/2$. Thus with failure probability at most

$$
 2^{(2k+1)m}2^{km}2^{-p}=2^{-5m}\le 1/32,
 \tag{8}
$$

the absolute value of (7) is at most $\xi$ for all choices and all states of the initial registers.

To convert to distance, for a traceless Hermitian difference $B$ on $r\le k$ qubits, Pauli orthogonality gives

$$
 \tfrac12\|B\|_1
 \le\tfrac12\sqrt{2^r\operatorname{tr}(B^2)}
 =\tfrac12\sqrt{\sum_{P\ \mathrm{unsigned}}|\operatorname{tr}(PB)|^2}
 \le 2^k\max_{P\ \mathrm{signed}}\operatorname{tr}((I+P)B/2).
$$

Choose a maximizing signed string independently for each difference on the right of (7). The good event is simultaneous, so this choice may depend on the state and the tape. It follows that $\Delta(y^0(\omega_0),x(\mathcal D_0\omega_0))\le2^k\xi=\eta/2$. Combining (5) and (8) proves the second guarantee. Minimizing the Lipschitz energy functional in the two directions proves (1). $\square$

**Economy for a fixed Hamiltonian.** If only (1) is wanted, use $E_j=h_j$ directly, $p=(k+5)m$, $u=\eta/2$, and $C=\lceil32(k+5)/\eta^2\rceil$ with the same formula for $D$. There is only one list in (8), and (7) controls its energy error directly. This reduces the sample count without changing the partition or locality.

## 6. Decision reductions and bounded error

The map uses a single output instance. A uniform quantum algorithm can supply its independent fair bits. The threshold calculation in Corollary 2 follows from (1). If thresholds in $[0,1]$ are required, cases $a<0$ or $b>1$ can first be sent to a fixed NO or YES instance, respectively, since the input is promised and $0\le e(H)\le1$. If both inequalities occur, there are no promised inputs. The converse direction simply forgets the degree restriction.

For clarity, suppose that a reduction to the general problem succeeds with probability only $2/3$. Direct composition already succeeds with probability at least $(2/3)(15/16)=5/8$. Here is a way to exceed $2/3$ even under the convention that the final reduction must output one classical instance and the earlier reduction may return unrelated strings on failure. We use the ordinary explicit rational matrix encoding (real and imaginary parts rational). Syntactically invalid outputs and those failing the fixed locality, effect or threshold-gap checks are replaced by a fixed valid instance. Effect checks use principal minors in constant dimension. Handle trivial thresholds as above. This sanitization requires no promise oracle.

Fix a rational lower bound $0<g\le1$ on the source promise gap in the general problem. In each valid instance replace every $h_j$ by $(h_j+(1-c)I)/2$, where $c=(a+b)/2$. The resulting average $G$ has minimum at most $1/2-g/4$ in the YES case and at least $1/2+g/4$ in the NO case. On $t$ disjoint copies, for an odd constant $t\ge400/g^2$, form the effect of a strict majority of tests returning one. Explicitly enumerate the $m^t$ tuples of term indices and, in each tuple, sum the tensor products of the chosen effects (outcome one) and their complements (outcome zero) over majority-one strings. Each local matrix lies in $[0,I]$, on at most $kt$ qubits. The average is precisely the majority polynomial in the $t$ commuting copy operators $G_i$. In a tensor eigenbasis its eigenvalue is a majority probability of independent Bernoulli variables with the respective eigenvalues as parameters. This probability is coordinatewise increasing, so its minimum uses the minimum in every copy. Variance at most $1/(4t)$ for the sample mean bounds the wrong tail by $4/(tg^2)\le1/100$.

Now perform 300 independent runs of the source reduction, applying the preceding normalization to each. Take their equal-weight disjoint average, whose minimum is the average of the minima. To realize equal weights, repeat lists to a common length given by the product of their lengths, polynomial because the run count is constant. The fraction of successful runs is at least $3/5$ except with probability at most $1/[4\cdot300(2/3-3/5)^2]=3/16$ by Chebyshev. On that event the YES minimum is at most $0.406$ and the NO minimum is at least $0.594$, even with arbitrary failed-run minima in $[0,1]$. Use thresholds $41/100,59/100$ and apply Corollary 2 once, after this construction. Total failure is at most $3/16+1/16=1/4$. These constants are solely to justify composition. The support reduction itself does not change $k$ or inspect matrix entries.

Neither the reduction nor this composition claims a fixed output string on all successful tapes, a coherent encoding of eigenvectors, or preservation of the physical spectral gap above the ground space.

## 7. A limitation of the shifted grid

The order $1/W$ for the width dependence cannot in general be improved for this particular ideal replication rule, already at $k=2$. Here the **ideal** Hamiltonian is the exact average over unrestricted independent choices of one replica per band, before sampling or repair.

**Proposition 5.** For each positive integer $W$ there is an instance for which every shift with width $W$ increases the minimum of the ideal Hamiltonian by at least $1/(16W)$.

*Proof.* Let $\Phi$ be the projector onto $(|00\rangle+|11\rangle)/\sqrt2$. For $i=0,\ldots,W-1$ take $4^{W-1-i}$ disjoint pairs $(x,y)$ of type $i$. On each pair use $4^i$ occurrences of $I-\Phi$ and $3\cdot4^i$ occurrences of $|1\rangle\langle1|_y/12$. The two degrees are $4^i,4^{i+1}$ and $m=W4^W$. The Bell vector costs $4^i/8$ on that pair in the unnormalized sum.

For each shift exactly one type is split across a boundary $q=i+1$. Its higher endpoint has $R=4^{i+1}\ge4$ replicas. For one fixed lower replica, the average of the Bell projectors with those $R$ upper replicas has norm at most $(R+1)/(2R)$. Indeed, let $V_a$ insert a normalized Bell vector at the lower site and upper site $a$, leaving the other upper sites free. For $a\ne b$, $V_a^*V_b$ is $1/2$ times a relabeling isometry by contraction of the shared qubit. Thus the block Gram matrix of the row $[V_1\ \cdots\ V_R]$ has identity diagonal and off-diagonal blocks of norm $1/2$. Its quadratic form on blocks $u_a$ is at most

$$
 \tfrac12\sum_a\|u_a\|^2+\tfrac12\left(\sum_a\|u_a\|\right)^2
 \le (R+1)\sum_a\|u_a\|^2/2 .
$$

The sum of projectors has the same norm as the Gram matrix. Averaging over lower replicas keeps the bound. The split pair therefore costs at least $4^i(1-5/8)=3\cdot4^i/8$ even ignoring the positive fields. Its increase over the original minimum is at least $4^i/4$. No other pair can decrease below its own minimum by the exact decoder. The original minima add since the pairs are disjoint. Dividing the increase for the entire split type by $m$ gives $1/(16W)$. $\square$

This is a limitation of using one shifted grid and averaging over band replicas. It imposes no lower bound on other reductions, including decompositions chosen separately on disconnected components.

## 8. Relation to prior work

- [Quantum PCPs: on Adaptivity, Multiple Provers and Reductions to Local Hamiltonians, p. 5 after Lemma 1.1 and footnote 3](https://arxiv.org/pdf/2403.04841#page=5) distinguishes interaction degree from normalization. Here both the input and output use averages of effects. A linear number of terms alone would allow a vertex in every term.
- [Product-state Approximations to Quantum Ground States, Lemmas 16 and 21 and §7, equations (78)–(82)](https://arxiv.org/pdf/1310.0017#page=32) develops the informationally complete measurement and conditioning method, including a high/low split in a two-local planar setting. The present cut preserves joint states on both sides, prices information by the largest lower degree touched, and sums these prices over shifts for arbitrary hypergraphs. This distinction also allows repeated strongly entangled pairs.
- [Hamiltonian Sparsification and Gap-Simulations, §3.3 and Appendix J](https://arxiv.org/pdf/1804.11084) studies stronger requirements on ground-space simulation and coherent encodings. Our forward map is an existence proof about local marginals. [Many Hamiltonians Are Sparsifiable, §1](https://arxiv.org/pdf/2605.02211) studies multiplicative sparsification for particular families. Theorem 1 controls additive errors on averaged realization marginals while changing registers.
- [Derandomised tensor product gap amplification for quantum Hamiltonians](https://arxiv.org/abs/2510.01333) and [Gap Amplification for Local Hamiltonians with Combinatorial Soundness](https://arxiv.org/abs/2610.04952) pursue amplification. The first faces locality growth on iteration and the second counts violations by positive expectation. An additive degree reduction at fixed locality does not remove either obstacle. [NLTS Hamiltonians from Good Quantum Codes](https://arxiv.org/abs/2206.13228) concerns low-energy circuit depth, a different conclusion from a promise reduction.

The proposed contribution is the combination of the shifted cut estimate, joint band replication and uniform local-marginal comparison, with the grid limitation above. The references locate the techniques and scope. They cannot certify priority.

## Appendix A. Reduction all the way to a bipartite two-local instance

Bounded-degree locality reduction with extensive energy error is known. See [Simulation of Many-Body Hamiltonians using Perturbation Theory with Bounded-Strength Interactions, Theorem 1](https://arxiv.org/pdf/0803.2686#page=2) and the discussion of its degree hypothesis in [Quantum PCPs, §1.4, p. 9](https://arxiv.org/pdf/2403.04841#page=9). We give a direct argument here so that the constants, rational description, incidence count and unweighted average can all be checked in the card's convention.

**Proposition 6.** For fixed $k,D$ and rational $0<\delta\le1$, there is a deterministic polynomial-time transformation of a degree-$D$ input $H$ as in Section 1 with rational real and imaginary matrix entries to an average $H_2$ of effects on at most two qubits, with bipartite interaction graph and bounded degree. It computes rationals $\gamma,\lambda$ with $\lambda>0$ depending only on $k,D,\delta$ and $\gamma$ allowed to depend on the input, such that

$$
 \gamma+\lambda e(H)\ \le\ e(H_2)\ \le\ \gamma+\lambda(e(H)+\delta).
 \tag{9}
$$

In this appendix $H,m,k,D$ refer to the input **after** degree reduction. A constant gap $g$ is preserved as a positive constant by choosing $\delta\le g/2$ and thresholds $\gamma+\lambda(a+\delta),\gamma+\lambda b$. Thus, under the same reduction convention, the existence question is equivalent even to its restriction to bipartite two-local instances with possible one-site fields.

### A.1. Producing a Pauli product by a parity sum

Expand each $h_j$ in Pauli strings, keeping the terms of different occurrences separate. All coefficients are real rationals in $[-1,1]$ for rational input, since a coefficient is the normalized trace against a Hermitian unitary. Write $c_0$ for the sum of identity coefficients. For each nonidentity string $P=\prod_{i=1}^r P_i$ with nonzero coefficient $c$, the $P_i$ are one-qubit Paulis on distinct qubits and $1\le r\le k$. Put $t=1/(2k)$, $\chi(s)=\prod_i s_i$ and

$$
 A_s=I+t\sum_i s_i P_i,\qquad
 b_r=\tfrac12\sum_{s\in\{\pm1\}^r}\frac{1}{1+t\sum_i s_i},\qquad
 l_r=\tfrac12\sum_{s\in\{\pm1\}^r}\frac{\chi(s)}{1+t\sum_i s_i}.
$$

We have $I/2\preceq A_s\preceq3I/2$. In a joint eigenbasis of the $P_i$, multiplying each $s_i$ by its corresponding eigenvalue gives

$$
 \sum_{\chi(s)=\sigma} A_s^{-1}=b_r I+\sigma l_r P .
 \tag{10}
$$

The sign of $l_r$ is $(-1)^r$ and it is nonzero. Expand the reciprocal as the absolutely convergent series $\sum_{n\ge0}(-t\sum_i s_i)^n$. In the parity-weighted sign sum only monomials with every exponent odd survive. They all have $n\equiv r\bmod 2$, have positive multinomial factors, and already occur for $n=r$.

Choose $\sigma=-\operatorname{sign}(c l_r)$ and $w=|c|/|l_r|$. For each sign vector of this parity introduce a private mediator qubit $g$ with $n_g=|1\rangle\langle1|_g$ and one-site Pauli $X_g$. Write $w_g=w$, $A_g=A_s$. With a small rational $u>0$ to be fixed, take the unnormalized sum

$$
 K_{\rm med}=\sum_g w_g(n_g A_g+uX_g),\qquad
 \beta=c_0+\sum_{c,P} w b_r .
$$

The sum defining $\beta$ runs once per nonzero nonidentity string occurrence. From (10),

$$
 -\sum_g w_g A_g^{-1}=m H-\beta I .
 \tag{11}
$$

There are at most $mB$ mediators for $B=(4^k-1)2^{k-1}$. Each weight is bounded by $V=\max(1,\max_{1\le r\le k}|l_r|^{-1})$. At most $DB$ mediators involve any one original qubit, so each mediator shares original sites with at most $J=kDB$ others.

### A.2. Controlling noncommuting overlaps

For each $g$ one has the positive block matrix in the mediator basis

$$
 \begin{pmatrix}u^2 A_g^{-1}&uI\\ uI&A_g+u^2 A_g^{-1}\end{pmatrix}\succeq0 .
$$

For example, subtract $u^2 A_g^{-1}$ from the lower-right block and the Schur complement is zero. Consequently $K_{\rm med}\succeq u^2(mH-\beta I)$ with identities on mediators. This lower bound requires no commutation between different blocks.

For the upper bound start with a ground vector of $H$ and all mediators in $|0\rangle$. Insert mediators in any order by a unitary $U_g$ controlled by the spectral value $a$ of $A_g$, rotating $|0\rangle_g$ to

$$
 (|0\rangle_g-(u/a)|1\rangle_g)/\sqrt{1+u^2/a^2}.
$$

Use the real rotation with angle $-\arctan(u/a)$, so $\|U_g-I\|\le2u$. Immediately after insertion the expectation of $n_g A_g+uX_g$ is the expectation, just before insertion, of

$$
 \frac{-u^2 A_g^{-1}}{I+u^2 A_g^{-2}}\ \preceq\ -u^2 A_g^{-1}+8u^4 I
$$

by scalar evaluation on $a\ge1/2$. The population $\langle n_g\rangle$ is at most $4u^2$ and is unchanged by every later rotation.

To compare with the starting vector, use $\|U^* O U-O\|\le 2\|O\|\|U-I\|$.

- Each earlier overlapping rotation changes the expectation of $A_g^{-1}$ by at most $8u$. After multiplication by $u^2$ this costs at most $8u^3$.
- Each later overlapping rotation $U_h$ commutes with $X_g$ and $n_g$. Its change to the block expectation is bounded by $\langle n_g\rangle\|U_h^*A_gU_h-A_g\|\le4u^2\cdot6u=24u^3$. This uses that the operator difference commutes with $n_g$.
- Disjoint rotations have zero cost in these comparisons.

Summing these estimates, for $0<u\le1$ the trial energy is at most $u^2(me(H)-\beta)+mBV(8+32J)u^3$. Choose $u=\min(1/2,\delta/[BV(8+32J)])$. Thus

$$
 u^2(me(H)-\beta)\le\lambda_{\min}(K_{\rm med})
 \le u^2(me(H)-\beta+m\delta).
 \tag{12}
$$

The rotations are only a variational argument. The reduction computes no eigenvectors.

### A.3. Normalizing the interactions

For each mediator take the $r$ two-site summands $w_g n_g(I/r+t s_iP_i)$ and the field $w_g uX_g$. Their sum is its block of $K_{\rm med}$. Their individual norms are at most $2V$. Pad with zero scalar summands to exactly $mB(k+1)$ summands. Replace each summand $Q$ by $(Q+2VI)/(4V)$ on its own support, then take their average. A scalar can equivalently use a private spectator qubit. This gives effects with maximum degree at most $\max(DB,k+1)$ and every two-site interaction joins an original qubit to a mediator. From (12) the constants in (9) are

$$
 \lambda=\frac{u^2}{4VB(k+1)},\qquad
 \gamma=\tfrac12-\lambda\beta/m.
$$

For fixed parameters all sign sums use constant-size lists and all output entries and thresholds have polynomial bit length. This proves Proposition 6. $\square$
