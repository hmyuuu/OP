# Where fixed depolarization rules out sampling hardness

**PC-9986 · Partial result.** I obtain an unconditional classical sampling region and an obstruction to one proposed route to hardness outside that region. I do not decide the existence question at small fixed noise.

## Results and comparison

Use the noise convention $`D_s(\rho)=s\rho+(1-s)I\,\mathrm{Tr}(\rho)/2`$, where $s=1-p$. Total variation (TV) is half the $\ell_1$ distance. As usual for uniform simulation, assume the channel matrices and the noise rate can be approximated to $b$ bits in time polynomial in $n,b$. This excludes encoding uncomputable advice in a real constant.

**Theorem 1.** Start from $n$ zero qubits. Apply $d$ matchings of two-qubit unital quantum channels, with independent $D_s$ on every qubit after each matching, including idle qubits. Measure all qubits in the computational basis. For arbitrary pairings there is a randomized classical sampler taking time polynomial in $n,1/\epsilon$ with TV error at most $\epsilon$ in each of the following regions. Endpoints in the table are inclusive, and the decimals are exact rationals.

| Maximum depth | Sufficient $p$ | Auxiliary last-measurement probability $w$ at that endpoint |
|---:|---:|---:|
| 2 | 0 | — |
| 3 | 0.199666 | 0.226324 |
| 4 | 0.273874 | 0.030424 |
| 5 | 0.327377 | 0 |
| 6 | 0.354554 | 0 |
| 7 | 0.369281 | 0 |
| 8 | 0.378337 | 0 |
| 9 | 0.384376 | 0 |
| 10 | 0.388637 | 0 |
| 11 | 0.391771 | 0 |
| 12 | 0.394153 | 0 |
| 13 | 0.396009 | 0 |
| 14 | 0.397486 | 0 |
| 15 | 0.398682 | 0 |
| 16 | 0.399665 | 0 |
| Any polynomial depth | 0.40695027 | unused |

The last row even allows **arbitrary two-qubit trace-preserving quantum channels** with runtime polynomial in the gate count and $1/\epsilon$. The bounds are sufficient. For depths 3 through 16 the threshold of the particular graph and measurement test below is within $10^{-6}$ of the stated rate. The limiting threshold of the forward graph is within $10^{-8}$ of the last row. These are limits on the method. The computational phase boundary remains unknown.

**Theorem 2.** Consider the nonadaptive triorthogonal magic-state projection specified in Part II. It includes omitting the intermediate syndrome-dependent correction from the protocol in [Bravyi and Haah, Appendix A](https://arxiv.org/abs/1209.2426), with arbitrary fixed diagonal Clifford phases. Suppose the projection has $k$ logical outputs and each raw $T|+\rangle$ receives independent depolarization of rate $`p>0`$. After the projection allow even adaptive stabilizer processing with $k$ final outputs. For any acceptance event based on the records, let $P$ be its probability and $F=\langle T|^{\otimes k}\rho_{\rm acc}|T\rangle^{\otimes k}$ the conditional overlap. Then

```math
 PF\ \le\ \left(\frac{1+1/\sqrt2}{2}\right)^{kp/(2-p)} .
```

Thus for $k=\omega(\log n)$, a branch of inverse-polynomial probability cannot have even constant joint fidelity. This bound allows unrestricted classical use of all the syndromes and requires no bound on block size. It concerns preparation of a resource state. A bound on this fidelity alone cannot rule out hardness of a measured distribution.

The starting point is the unrestricted-connectivity question in [Nelson et al., §1.3](https://arxiv.org/abs/2610.00548). Their sampler exploits geometric locality above a noise-dependent depth. Here the graph may have arbitrary growth and the restriction is instead on the noise for a given depth. [Go, Oh and Jeong, Theorem 4 and Remark 1](https://arxiv.org/abs/2607.20804) transfer a conjecture for ideal random circuit sampling at noise $O(\log n/(nd))$, which vanishes with $n$. Their architecture and average-case hypotheses matter. [Nguyen's Simons Institute talk](https://simons.berkeley.edu/talks/quynh-nguyen-harvard-university-2025-05-28) describes polyloglog depth, which does not provide a fixed $d$.

For a quantitative comparison, the elementary two-qubit entanglement-annihilation argument gives $p\ge 1-1/\sqrt3\approx 0.422650$ at arbitrary depth, as also follows from [Filippov, Rybár and Ziman](https://arxiv.org/abs/1110.3757). Using the single-wire mixture of §1 independently everywhere gives $`p>4/9`$ by the subcritical condition $`3q<1`$ on the other three ports at each visited gate. Part I improves on both sufficient conditions by starting quantum connections less frequently than it continues them. The last measurement gets a separate treatment at small depth. The comparison is with these two explicit benchmarks.

## Part I. Sampling with a sparse random graph of quantum connections

A channel is called unital when it sends $I$ to $I$. We may pair idle wires by identity operations, padding with a dummy wire if necessary. All larger rates than a certified $p_0$ are covered by composing every gate at its output with $`D_{(1-p)/(1-p_0)}^{\otimes2}`$ before applying the certified noise. This preserves unitality. At depths one and two, each prefix probability is a contraction of a graph of maximum degree two after absorbing the initial and final tensors into the gates. Paths and cycles of constant bond dimension contract in linear time. Sequential conditional sampling suffices.

### 1. Two local decompositions

We use the two-qubit positive partial transpose (PPT) criterion of [Horodecki, Horodecki and Horodecki](https://arxiv.org/abs/quant-ph/9605038). For completeness, a positive two-qubit matrix with positive partial transpose is a sum of positive product matrices. For positive definite $R$, minimize $\mathrm{Tr}(R(A\otimes B))$ over positive $2\times2$ matrices of determinant one. A minimum exists since the objective bounds $`\mathrm{Tr} A\,\mathrm{Tr} B`$ from below by a positive multiple and each trace is at least two. Filtering by $A^{1/2}\otimes B^{1/2}$ and normalizing gives maximally mixed marginals, by varying either factor as $A^{1/2}\exp(tH)A^{1/2}$ with traceless Hermitian $H$, and likewise for $B$. PPT is preserved by local filters. Local unitary rotations implement the proper rotations of the Pauli axes, so a real singular value decomposition with one possible signed singular value gives the form
$`(I\otimes I+\sum_{j=1}^3 c_j \sigma_j\otimes\sigma_j)/4`$.
In the Bell basis the three Pauli products have all sign triples of product $-1$, and partial transpose flips the $Y$ sign. Positivity of both matrices gives $\sum |c_j|\le1$. This is a mixture of the maximally mixed state and equal or opposite correlated eigenstates along individual Pauli axes. Undo the filters. For singular $R$ take a limit after adding $\eta I$. The normalized separable set is compact since at most 16 product terms suffice by eliminating affine dependencies in real dimension 15.

Set

```math
 q=(3s-1)/2,\qquad t=(3s^2-1)/2 .
```

All nontrivial endpoints used here have $`1/\sqrt3<s<1`$, so $`0<t\le q^2\le q<1`$, with $q^2-t=3(1-s)^2/4$.

* **Inputs already connected to other wires.** On each output independently use the identity with probability $q$, otherwise measure a uniformly random Pauli axis and prepare the observed eigenstate. The latter map is $D_{1/3}$ by its action on the Pauli basis, giving exactly $D_s$ in expectation. A measured wire is disconnected from the rest conditional on the classical record.
* **Two separate one-qubit inputs.** Let $R$ be the two-qubit output before noise. With probability $t$ retain $R$ as a pair. Otherwise sample a product decomposition of $(D_s^{\otimes2}(R)-tR)/(1-t)$. This is valid for every $R$. Positivity follows by expansion since $t\le s^2$. For PPT it suffices by linearity to take a pure input in Schmidt form $\alpha|00\rangle+\beta|11\rangle$, $\alpha,\beta\ge0$. The partial transpose has unchanged nonnegative outer diagonal entries and a middle block with diagonal $(1-s^2)/4$ and off-diagonal $(s^2-t)\alpha\beta\le(1-s^2)/4$, before normalization.

The pair probability $t$ is optimal for a universal decomposition of the second kind. A Bell input has noisy Bell overlap $(1+3s^2)/4$, whereas a product state has overlap at most $1/2$. This proof also gives the elementary arbitrary-depth separable sampler at $s\le 1/\sqrt3$ by setting the retention probability to zero and adding extra noise if needed.

### 2. A terminal measurement that rarely joins two states

For the finite rows with $d\ge3$, stop the forward simulation at layer $L=d-1$, **before** its noise. Combine that noise with the final gate $\Phi$, its noise, and the measurement. For each outcome $`x\in\{0,1\}^2`$ put $P_x=|x\rangle\langle x|$, let $\bar x$ flip both bits, and abbreviate $D=D_s^{\otimes2}$. The effect on the two incoming wires is

```math
 M_x=D\Phi^\dagger D(P_x)=cI+aD(R_x)-bD(R_{\bar x}),\quad
 R_x=\Phi^\dagger(P_x),
```

where $c=(1-s^2)/4,\ a=s(1+s)/2,\ b=s(1-s)/2$. This follows by expanding the two binary readout flips. The $R_x$ form a POVM and each has trace one by unitality.

The following rational inequalities suffice for separability of every $`M_x-wR_x`$ and are checked in the verifier.

```math
\begin{split}
 &0\le w<1,\quad w\le as^2,\quad c\ge b(1+s)^2/4,\\
 &U=(4c+a(1-s^2)-b(1+s^2))/2\ge0,\qquad
 U^2\ge (as^2-w)^2+(bs)^2 .
\end{split} \tag{1}
```

Indeed $`aD(R_x)-wR_x\ge0`$, and $D(R_{\bar x})$ has norm at most $(1+s)^2/4$ by expanding the depolarizations and bounding each reduced state by identity. For PPT test a unit vector in Schmidt form with parameters $z=|\alpha^2-\beta^2|$ and $u=2\alpha\beta$, $z^2+u^2=1$. Write $W$ for its partially transposed projector. Local changes of Schmidt basis only conjugate the matrices in the eigenvalue calculation, since depolarization is covariant. The eigenvalues of $aD(W)-wW$ are

```math
 \frac{a(1+s^2)-2w\ \pm 2(as-w)z}{4},
 \qquad \frac{a(1-s^2)\ \pm 2(as^2-w)u}{4}.
```

The first pair is nonnegative. The largest eigenvalue of $D(W)$ is $(1+s^2+2sz)/4$, since $s^2u\le s^2$. By self-adjointness of $D$, the trace against $W$ is therefore nonnegative if the minimum comes from the first pair, using $c\ge b(1+s)^2/4$. For the second pair it is at least

```math
 [U-(as^2-w)u-bs z]/2\ge0
```

by (1). This proves the claim.

The universal minimum $w$ for this particular residual $`M_x-wR_x`$ is

```math
 w_{\min}=\max\{0,as^2-\sqrt{U^2-(bs)^2}\}.
```

Indeed $2U=1-s^3\ge 2bs$ and $c\ge b(1+s)^2/4$. Conversely if $`0\le w<w_{\min}`$, choose a unitary gate so that $R_x$ projects onto $(|01\rangle-|10\rangle)/\sqrt2$ and $R_{\bar x}$ onto $|00\rangle$. These are orthogonal and can be completed to a basis. Choose the witness with $\alpha\ge\beta\ge0$ and $(u,z)$ proportional to $(as^2-w,bs)$. The second-pair lower expression above is then attained and strictly negative. This also proves necessity at the scale used below.

Independently for each last gate, with probability $w$ measure the POVM $`(R_x)_x`$, otherwise use the separable POVM $`((M_x-wR_x)/(1-w))_x`$. For a separable POVM, refine each effect into a sum of product effects. A classical simulator can sample the joint refined label using the two current states, then condition each remaining state separately by partial trace against its local effect. This does not require a physical local implementation of the POVM. If the two wires were in one component, update that component jointly. Thus only the $w$-coin can require joining components.

### 3. Random graph and a bound on its dependent edges

Make one vertex per gate in layers $1,\dots,L$. For the last row of the table take $L=d$, omit the terminal procedure, and measure each output locally after the last noise. At all earlier layers the two output ports point up to the next layer. At layer $L$ in the finite-depth procedure, the final pairs give horizontal edges between output ports, each retained independently with probability $w$. Parallel edges are allowed and loops can be ignored.

For each vertex below $L$, toss two independent Bernoulli $q$ bits on its output ports and an independent Bernoulli $t/q^2$ bit. Call it a seed if all three bits are one. Construct the retained vertical edges from bottom to top.

* With no retained incoming edge, use the second decomposition of §1. Retain both output edges precisely for a seed.
* With at least one retained incoming edge, use the first decomposition, retaining the outputs whose respective port bits are one.

The graph coins can all be sampled before generating any quantum measurement outcomes. The two cases are valid because an unretained incoming wire is a separate single-qubit state conditional on the record. An incoming retained wire need not really be entangled. Keeping that designation only increases the work. A gate joins the states carried by its retained incoming wires even when both outgoing wires are subsequently cut. Thus throughout the simulation all quantum states can be stored as density matrices on pieces of the connected components of this **undirected** retained graph, plus separate qubits. Conditioning on the classical record handles all classical correlations across cuts. For a component of $m$ vertices only $O(m+1)$ qubits need ever be held jointly.

Let $h_0=0$ and define

```math
 h_i=t+(q-t)h_{i-1}(2-h_{i-1}),\qquad
 v_i=t+(q^2-t)h_{i-1}(2-h_{i-1}).                         \tag{2}
```

These bound the probabilities that a specified output, or both outputs, respectively, are retained at layer $`i<L`$. The edge events are increasing functions of independent bits. Two decreasing events have intersection probability at least the product, by induction conditioning on one bit at a time (the two conditional means vary in the same direction). Thus the chance at least one input is retained is at most $1-(1-h_{i-1})^2$. Conditioning on that event gives (2).

Here is the additional fact needed to control whole components. For a fixed root and any set of marked vertices in its component, there exists a tree connecting them, with leaves only among the marks and root, for which the following local requirements have **disjoint witnesses**.

1. At a vertex with an incoming vertical tree edge, require the port bits for all outgoing vertical tree edges. This costs $q$ per outgoing edge.
2. At a vertex with no incoming vertical tree edge, require actual retention of its outgoing vertical tree edges. The cost is at most $h_i$ for one and $v_i$ for two. If there are none, the factor is one.
3. Require the independent coin for each horizontal tree edge, of cost $w$.

To see this, for each nonseed vertex with any retained outgoing vertical edge, choose one retained incoming edge. These choices form an undirected forest because the orientation is acyclic and indegree is at most one. Extend this forest to a spanning tree in the component. Prune to the minimal subtree containing the root and marks. At a vertex in case 2 with outgoing edges, a seed witnesses the requirement immediately. Otherwise its chosen parent lies in a pruned branch. Follow chosen parents back to a seed, using the corresponding port bits. These extra branches for distinct vertices are disjoint since the original graph of chosen and added tree edges was a tree. All other witnesses use only their own vertex bits or horizontal coins.

For clarity, the probability that a given tree has these disjoint witnesses is at most the product of the costs. Here is a proof of the increasing-event disjoint-occurrence inequality used in this step. For two increasing events $A,B$ write $C=A\square B$ for existence of disjoint sets of one-bits forcing them. First suppose every bit probability is at most $1/2$. Slice on the last bit of probability $r$, using subscripts 0 and 1. Then $`C_0=A_0\square B_0`$, and $C_1$ is contained in the union of $`A_1\square B_0`$ and $`A_0\square B_1`$, whose intersection contains $C_0$. Induction gives

```math
 \Pr(C)\le (1-2r)a_0 b_0+r(a_1 b_0+a_0 b_1)
 \le \Pr(A)\Pr(B),
```

where $`a_j=\Pr(A_j), b_j=\Pr(B_j)`$. The last difference is $`r^2(a_1-a_0)(b_1-b_0)`$. Larger bit probabilities strictly below one can be realized by ORs of independent smaller bits, preserving disjoint witnesses. Deterministic bits can be deleted. Iterate for finitely many events, since unions of their witnesses force disjoint occurrence of the corresponding group. This gives the needed form of the [van den Berg–Kesten inequality](https://www.cambridge.org/core/journals/journal-of-applied-probability/article/abs/inequalities-with-applications-to-percolation-and-reliability/C6084209E58C01DDC8CA9221862C0AD8).

### 4. Exponential tails and the threshold test

For a root $o$, expand $\mathbb E(1+x)^{|C(o)|-1}$ over subsets of marked vertices other than $o$, paying $`x>0`$ per mark. Apply the preceding tree bound and sum over all eligible trees. For an upper bound, unfold the graph into a tree of port choices without immediate backtracking, allowing repeated underlying vertices in different branches. Every actual embedded tree occurs there. Give a vertex its local cost in §3, charging each horizontal coin when traversing its edge away from the root. Every nonroot leaf is marked, and an internal nonroot vertex can be marked or unmarked.

More explicitly, form polynomials for the contribution of a nonroot vertex reached by a particular port. Choose a subset of the other ports for its children. Multiply the local cost by $w$ for each horizontal child edge and by the children's variables. Multiply by $x$ for the empty subset and $1+x$ otherwise. Sum the terms. These polynomials have nonnegative coefficients and zero constant term at $x=0$. Iterating from zero bounds sums for trees of increasing height. The root uses all its ports, is unmarked and may have no child.

Denote by $F_i$ the variable on arrival upwards at layer $i$, by $D_i'$ the variable on arrival downwards, and by $H$ the variable on arrival along a horizontal edge. Write $D_0'=0$. The linear part $J$ at $x=0$, with each left side denoting the corresponding row applied to the variables, is

```math
\begin{array}{ll}
 F_i \gets D_{i-1}'+2qF_{i+1} & (2\le i<L),\\
 D_i'\gets 2qD_{i-1}'+v_iF_{i+1} & (1\le i<L),\\
 F_L\gets D_{L-1}'+2wH,\qquad H\gets 2D_{L-1}'+wH .
\end{array}                                                        \tag{3}
```

For example, on descending to a vertex and going back up its other outgoing port the cost is $v_i$, since both outgoing edges must be retained. Continuing down uses one outgoing port bit and either incoming edge. On ascending and turning down, both incident edges are incoming and neither is paid for at that vertex.

It suffices to have a positive vector $z$ with $`Jz<z`$ entrywise. At a sufficiently small positive multiple $\lambda z$, the terms of order $\lambda^2$ and higher fit the strict slack, then some $`x>0`$ still works by continuity. Iteration is bounded by $\lambda z$. The root polynomial is finite there, proving a constant bound on the exponential moment, uniformly in the circuit size. All constants can be obtained by halving positive rationals and checking the polynomial inequalities. With $N$ vertices, a union bound gives probability at most $\epsilon/3$ of any component exceeding $O(\log(N/\epsilon))$ vertices. Abort on that event. This costs at most $\epsilon/3$ in TV.

For fixed depth use the following scalar elimination to test (3).

```math
 B_1=v_1,\qquad B_i=v_i+\frac{4q^2 B_{i-1}}{1-B_{i-1}}
 \quad (2\le i<L).
 \tag{4}
```

Require each $`B_i<1`$ and

```math
 B_{L-1}(1+3w)<1-w .                                                 \tag{5}
```

Indeed, solve $z=\mathbf{1}+Jz$ bottom up. Initially $`D_1'=1+B_1 F_2`$. If $`D_{i-1}'=c_i+B_{i-1}F_i`$, solve $`F_i=(1+c_i+2q F_{i+1})/(1-B_{i-1})`$. Substituting gives $D_i'$ as a positive constant plus $`B_i F_{i+1}`$. At the top eliminate $H=(1+2D_{L-1}')/(1-w)$. The coefficient multiplying $F_L$ on the right is $B_{L-1}(1+3w)/(1-w)$. This gives a positive solution under (4)–(5), and reversing the argument shows the strict conditions are necessary for a positive solution. A strict supersolution also implies a solution by summing the iterates of $J$ on $\mathbf{1}$ after scaling that supersolution. Since $B_i$ increases with $i$ while the tests hold, each row covers smaller depths.

For the arbitrary-depth row **no terminal decomposition is needed**. Use the forward method to the last gate and process the last noise and measurement locally. Take

```math
 p=40695027/10^8,\qquad h_*=8938973/10^8,\qquad
 v_*=t+(q^2-t)h_*(2-h_*).
```

Direct rational substitution gives

```math
 t+(q-t)h_*(2-h_*)<h_*,\qquad
 2q<1,\qquad v_*<(1-2q)^2 .
```

Thus every $`v_i\le v_*`$. Without horizontal edges the two uniform rows are bounded by $F\gets 2qF+D'$, $`D'\gets v_* F+2qD'`$. Take $F=1$ and $D'$ strictly between $`v_* /(1-2q)`$ and $1-2q$. This works independently of depth. Under the same strict inequalities, the full polynomials are bounded uniformly using cost one for leaves and branching vertices and the displayed linear bounds for one-child terms. The last row uses no unitality.

**Sharpness for this graph test.** With fixed $L$, $`t>0`$ and the indicated coin rules, failure of (4)–(5) precludes a uniform bound even on the expected component size over all pairings. To see this, use the tree of all allowed port choices out to a large radius. On a simple path the off-path ancestor trees supplying retention at its local minima are disjoint, so the products in §3 are exact, using (2) with equality. In particular a path's internal weights are precisely (3). Its endpoints contribute strictly positive weights (a source with one outgoing edge costs $h_i$, a sink costs one, and horizontal edge costs are charged on traversal). Drop $H$ when $w=0$. Summing the expected number of reached vertices in successive shells therefore sums powers of $J$ on a strictly positive endpoint vector, with the first step paid by the root. If finite from every starting type, the sum gives a positive strict supersolution. Every arrival type is available from some root by a positive-cost first step. Hence for some root the truncated expectations are unbounded when the test fails. These finite trees are realizable to any prescribed radius plus $L+2$ extra layers of graph distance for all necessary ancestors. Give each tree vertex its own gate in its indicated time layer, pad the layers to a common sufficiently large width, and match the unused output and input ports between consecutive layers arbitrarily. Pair unused top ports arbitrarily. The interior neighborhoods already have all their ports assigned. This proves the assertion. The obstruction applies specifically to the uniform component estimate for this rule.

**How close the certificates are to the graph thresholds.** For each finite row of depth 3 through 16 the verifier also substitutes a rate smaller by $10^{-6}$. It rounds (2) and (4) down for this test. Either a slope reaches one, or the graph would require $`w<(1-B_{L-1})/(1+3B_{L-1})`$ while even that upper endpoint lies below $w_{\min}$. All these tests are monotone in noise in the relevant range. In fact the recursions for $`h_i,v_i`$ interpolate between $t$ and $q,q^2$, respectively, all increasing in $s$, and (4) increases in its arguments. Also

```math
 2w_{\min}=\max\{0,s^3+s^4-\sqrt{(1-s^3)^2-s^4(1-s)^2}\}.
```

The radicand decreases on $`0<s<1`$, since its derivative is $-2s^2(1-s)(3+5s)$. Thus these brackets concern the best choice of a common $w$ within this rule.

For the forward graph take $w=0$ and let $`h_\infty,v_\infty`$ be the limits in (2). The increasing bounded iteration converges, and $h_\infty$ is the unique positive fixed point by the quadratic equation and $`t>0,\ q>t`$. For $`2q<1`$, the limiting criterion for all fixed depths is $v_\infty\le(1-2q)^2$. Indeed if this holds then $`B_i\le 1-2q<1`$ inductively. If it fails and all slopes were below one, their increasing limit would be strictly below one by (4) and would solve

```math
 v_\infty=B-\frac{4q^2B}{1-B}\le (1-2q)^2 ,
```

where the right bound is the maximum over $`0\le B<1`$. For $2q\ge1$ the slopes grow by at least $t$ at each step while below one. At $p=0.40695026$ direct substitution of $h=0.08938976$ gives $`h<t+(q-t)h(2-h)`$, hence $`h<h_\infty`$, and $`t+(q^2-t)h(2-h)>(1-2q)^2`$. This proves the last bracket. The upper endpoint uses strict slack, so it works also when depth grows with size. The argument for the lower endpoint only needs one sufficiently large fixed depth.

### 5. Bit complexity

Here are implementation details to avoid any real-arithmetic assumption. All local searches below have constant dimension. Choose inverse-polynomial accuracy $\eta$ per gate or measurement, small enough that $O(N\eta)\le\epsilon/3$ with the fixed local dimension constants included.

* Approximate each channel by a rational trace-preserving completely positive map (also unital when needed). One can mix in $O(\eta)$ completely depolarizing noise first, then round its real Pauli transfer matrix to a sufficiently fine rational grid, preserving the fixed identity row and, when needed, column. The Choi matrix gains an eigenvalue margin proportional to $\eta$, larger than the rounding error in norm. In fixed dimension entrywise $O(\eta)$ approximation gives $O(\eta)$ trace-norm error even with an ancilla, by expanding in matrix units and bounding each input block by the full trace norm.
* For a separate-input gate, approximate the separable residual by a rational mixture of at most 16 product states using a grid of Bloch vectors in the unit ball and simplex weights. A mesh $O(\eta)$ suffices by shrinking slightly toward zero before rounding. Exhaustive search to entrywise tolerance costs $\mathrm{poly}(1/\eta)$. The retained state $R$ is computed directly. Each cut feeds a separate rational state of bounded description size to the next gate.
* For the terminal separable POVM use the same grid on the normalized effects, which have trace one. If each effect is approximated within operator norm $\eta$, dividing all four by $1+4\eta$ makes their sum at most identity. Take the residual as an abort effect of norm $O(\eta)$. No state update is needed after abort. The error including the remaining systems is $O(\eta)$, since the trace norm of the partial trace against an effect difference is bounded by its operator norm on normalized input states, by trace duality.
* Conditional on each sampled history, the stored density matrices and outcome probabilities can be computed by rational arithmetic. Bit sizes stay polynomial. In unnormalized form every history is a tensor contraction of local rational entries and initial factors. Products of common local denominators suffice, and summing exponentially many terms adds only polynomially many bits. A normalized component is a ratio of such entries, with each earlier factor used once in its history. Upon a cut one stores the prepared qubit separately. The local grid replacement on isolated inputs starts a new bounded-size rational description. When two components are conditioned on a refined product effect, each uses its own local factor. Matrices on logarithmic-size components have polynomially many entries.
* The local errors add by replacing successive simulation steps while keeping the remaining continuation ideal, which acts linearly on the averaged state. This comparison can first be done without the graph cutoff. The graph law is unchanged by grid approximations. Sampling a polynomial number of finite rational choices by rounding their cumulative probabilities to a binary grid (keeping zero masses zero) to total error at most $\epsilon/3$ gives a worst-case polynomial time bound, including the cutoff. The depth-two contraction argument uses the same rational approximation and bit bounds.

This completes Theorem 1.

## Part II. A limitation of nonadaptive triorthogonal error detection

### 6. Protocol and the random offset

Work over $\mathbb F_2$, writing $`u*v`$ for componentwise product. Use $m$ physical sites. Let a full row rank binary matrix have even rows spanning $H$ and $k$ odd rows defining $`L(a)=\sum_{j=1}^k a_j\ell_j`$. Put $G=H\oplus L(\mathbb F_2^k)$. Assume triorthogonality, meaning pairwise overlaps of distinct rows and triple overlaps of distinct rows are even. By multilinearity, including repeated indices,

```math
 \sum_i g_i x_i x'_i=\sum_j b_j a_j a'_j
 \quad\text{for }g=h_0+L(b),\ x=h+L(a),\ x'=h'+L(a')\in G .
 \tag{6}
```

In particular $H$ annihilates the triple form on $G$.

The input is $m$ copies of $|T\rangle=(|0\rangle+e^{i\pi/4}|1\rangle)/\sqrt2$, each independently depolarized. For a binary space $S$, $Z(S)$ denotes the commuting Pauli products with supports in $S$, and likewise for $X(S)$. Measure $Z(G^\perp)$, obtaining a coset $y+G$. Permit a fixed diagonal Clifford on the sites, then measure $X(H)$ and decode the $k$ logical qubits. Equivalently translate the coset to $G$, use coordinates $x=h+L(a)$, measure the $h$ register in the Fourier basis over $H$, and keep $a$. Translating changes a fixed diagonal Clifford only by a Pauli and a scalar. The choice of representative changes the decoded state only by a Pauli and phase when using the corresponding coordinates. There is no intermediate syndrome-dependent change of the measured operators. After both measurements allow stabilizer ancillas, Clifford unitaries, Pauli measurements, discarding qubits, randomization and acceptance, all conditioned on the available records.

The coset is uniform because all computational diagonals are uniform. For analysis draw $y$ uniformly on all $m$ bits, including a uniform choice within its coset. A raw depolarized equatorial state is exactly a mixture of the undamaged state with probability $1-p$ and a fully $Z$-dephased one with probability $p$. Thus choose an independent subset $E$ by including each site with probability $p$, and apply $Z(e)$ for a uniformly random vector $e$ supported on $E$. We may reveal $E$, but not $e$, to the final decoder. The coset law remains uniform even conditional on $E,e$.

Define a symmetric bilinear form on $G$ by

```math
 B_y(x,x')= B_0(x,x')+\sum_i y_i x_i x'_i,                           \tag{7}
```

where the fixed form $B_0$ will be specified below. Conditional on $y,e$, the coordinate state has amplitudes proportional to

```math
 A_y(x)(-1)^{e\cdot x}, \qquad
 A_y(x+h')=\gamma(y,h')\,A_y(x)(-1)^{B_y(h',x)}
 \quad(h'\in H),                                                     \tag{8}
```

where the unit scalar is independent of $x$.

Indeed write $\omega=e^{i\pi/4}$. The raw phase is $`\omega^{|x+y|}=\omega^{|y|}\omega^{|x|}i^{-\sum y_i x_i}`$, with binary vector addition and integer weights. For $h'\in H$, the ratio contributed by $\omega^{|x|}$ is $`\omega^{|h'|}(-1)^{|x*h'|/2}`$. The overlap is even by (6) with repeated arguments. The exponent modulo two is linear in $x$ and in $h'$ separately, since the correction to additivity is a triple overlap vanishing by (6). On $H\times H$ it is symmetric. Extend this bilinear form on $H\times G$ symmetrically to $G\times G$, choosing its remaining logical block arbitrarily. Add the fixed diagonal Clifford's bilinear form to obtain $B_0$. Such a phase is a product of $i^{x_i}$, $`(-1)^{x_i x_j}`$ and constant phases in physical coordinates, so its ratios have exactly the indicated symmetric bilinear dependence, with translation changing only the scalar in (8). Finally the ratio from $`i^{-\sum y_i x_i}`$ contributes $`(-1)^{\sum y_i h'_i x_i}`$ up to a scalar. This proves (8).

### 7. Hidden phase errors force logical symmetries

For fixed $y,E$ define a subspace

```math
 V(y,E)=\{a:\ \exists\,x\in L(a)+H,\ x|_E=0,\ B_y(x,H)=0\},\qquad
 r(y,E)=k-\dim V(y,E).
 \tag{9}
```

After **each** Fourier outcome on $H$, the conditional state averaged over the hidden $e$ commutes with every $Z(z)$ for $z\in V(y,E)^\perp$.

To verify this, the functional $h+L(a)\mapsto z\cdot a$ vanishes on the kernel of $`x\mapsto (B_y(x,\cdot)|_H,x|_E)`$. It is consequently a linear combination of the coordinates of that map, so

```math
 z\cdot a=B_y(h',x)+e'\cdot x
```

for some $h'\in H$ and $e'$ supported on $E$. Multiply the unnormalized logical amplitude for a fixed Fourier outcome by $(-1)^{z\cdot a}$. In its sum over $h$, equation (8) translates $h$ by $h'$ and replaces $e$ by $e+e'$, up to a global phase including the Fourier character. The density matrices summed over $e$ are unchanged. Using unnormalized amplitudes automatically includes the syndrome likelihoods. Thus the assertion holds even with postselection.

**Persistence under later processing.** Count independent commuting Pauli symmetries modulo scalar phases. Starting with $r$ such symmetries on $k$ qubits, every individual branch of the allowed later processing on $k'$ qubits has at least $r+k'-k$ such symmetries. Clifford conjugation preserves the count and adjoining a pure stabilizer ancilla adds one per qubit. For a measurement of a Pauli $P_0$, retain the subgroup commuting with $P_0$. If this loses a generator, $P_0$ was outside the original group, and the projected state gains $P_0$ as a new symmetry. This covers both outcomes. On discarding one qubit, consider the binary projection of the symmetry space onto the two Pauli coordinates of that site. If its rank is at most one, take its kernel. If its rank is two, keep the inverse image of a one-dimensional line, losing one generator. All kept restrictions on the remaining sites commute and are symmetries by partial trace. In the rank-two case no nontrivial original symmetry could be supported on that single site since it would anticommute with some other symmetry. Thus restriction is injective on the kept space. This proves the count by induction. Random choices can be conditioned on throughout.

Write $c_T=(1+1/\sqrt2)/2$. A state with $r$ independent commuting Pauli symmetries has overlap at most $c_T^r$ with $|T\rangle^{\otimes k}$. Indeed it is block diagonal in the simultaneous eigenspaces, so it suffices to bound the squared projection of the target onto any one block. Expand that projector as an average over the $2^r$ signed Paulis. A Pauli of weight $j$ has absolute expectation at most $2^{-j/2}$.

To bound the weight sum, extend the binary isotropic row space of these Paulis to dimension $k$ by adjoining commuting independent rows until maximal (the symplectic orthogonal has dimension $2k-r$ at rank $r$). By row operations and site permutation its $X$-part is $`\left(\begin{smallmatrix} I_l&A\\0&0\end{smallmatrix}\right)`$. The bottom $Z$-rows are $[BA^{\mathsf T}\ \ B]$ by commutation, with $B$ invertible by independence. Selecting the first $l$ $X$-columns and the last $k-l$ $Z$-columns thus gives an injective projection, one column per site. On the original space choose $r$ independent columns from these. Each $r$-bit string occurs once and its weight lower bounds the Pauli weight. Averaging gives $c_T^r$ as claimed.

### 8. An offset function with uniform values

The key is to control the codimension $r$ even when the projection uses many more physical than logical sites. For $a\in V(y,\varnothing)$ define

```math
 \beta_y(a)=B_y(x,x)
 \quad\text{for any }x\in L(a)+H\text{ with }B_y(x,H)=0 .
```

This is well defined. Two choices differ by $h\in H$ with $B_y(h,H)=0$, so $B_y(h,h)=0$. A symmetric form in characteristic two has a linear diagonal. By (6), replacing $y$ by $y+L(b)$ leaves $V(y,\varnothing)$ unchanged and adds $b\cdot a$ to $\beta_y(a)$.

Choose a function $`f:\mathbb F_2^m\to\mathbb F_2^k`$ by extending this functional to all $a$ for one representative of each coset modulo $L(\mathbb F_2^k)$, then imposing $f(y+L(b))=f(y)+b$. This is consistent and $f(y)$ is exactly uniform. The construction is only for analysis and need not be efficient.

On the subcube obtained by varying $`y|_E`$, $V(y,E)$ is constant. For every $a$ in it, the same representative $x$ from (9) works at every point of the subcube, and $B_y(x,x)$ is constant there. Thus the possible $f$-values on the subcube lie in a single affine space of dimension $r(y,E)$. If $y'$ resamples the bits of $y$ in $E$ independently and uniformly, the conditional collision probability is at least $2^{-r(y,E)}$, by Cauchy–Schwarz given $`E,y|_{E^c}`$.

### 9. Collision bound and conclusion

For completeness the needed Boolean noise inequality is proved here. On the uniform cube let $T_\lambda$ independently keep each bit with probability $\lambda$ and otherwise resample it. For $`1<u\le2`$,

```math
 \|T_{\sqrt{u-1}}g\|_2\le\|g\|_u
```

for real functions. On one bit this says

```math
 a^2+(u-1)b^2\le
 \left((|a+b|^u+|a-b|^u)/2\right)^{2/u}.
```

For $a=1,b=t$, let $M$ be the mean of $|1\pm t|^u$. The second derivative of $M^{2/u}$ away from $\pm1$ is at least
$`2(u-1) M^{(2-u)/u}\,\mathrm{mean}(|1\pm t|^{u-2})\ge 2(u-1)`$
by Jensen. The first derivative is continuous and zero at zero. Integrate twice and use homogeneity and continuity. The inequality tensorizes by applying the one-bit estimate in the last variable and moving its $L^u$ norm outside the other $L^2$ norm by Minkowski ($2/u\ge1$), then using induction in the other variables.

Put $\rho=1-p$. The resampling pair above has operator $`T_\rho=T_{\sqrt\rho}^2`$, self-adjoint under uniform measure. For the indicators $`g_b=1_{\{f=b\}}`$, use $u=1+\rho$ to get

```math
 \mathbb E\,2^{-r(y,E)}
 \le\Pr[f(y)=f(y')]
 =\sum_b\|T_{\sqrt\rho}g_b\|_2^2
 \le 2^k(2^{-k})^{2/(1+\rho)}
 =2^{-kp/(2-p)} .
```

Set $`\theta=-\log_2 c_T\in(0,1)`$. The pointwise overlap bound in §7, even after summing over accepted outcomes only, gives

```math
 PF\le\mathbb E\,c_T^{r}
 \le(\mathbb E\,2^{-r})^\theta\le c_T^{kp/(2-p)}
```

by concavity. This proves Theorem 2.

If later faults in a fixed Clifford implementation are independent Pauli faults, they may even be revealed to the decoder. Propagating them through the Clifford operations just relabels Pauli outcomes and shifts the final Pauli frame. This observation applies when the fault-free network realizes the stated instrument, with just the stated records or redundant labels. Independent depolarization after a raw preparation layer is exactly the noise used here. The omitted intermediate correction of [Bravyi and Haah](https://arxiv.org/abs/1209.2426) changes the phase according to the measured offset and is outside the proof.

More generally, let the decoder reduce the number of outputs from $k$ to $k-\ell$, and allow a choice, made using the first syndrome, among $M$ fixed intermediate diagonal Cliffords or Pauli translations followed by such Cliffords. Then

```math
 P F_{k-\ell}\le M\,c_T^{kp/(2-p)-\ell}.
```

Indeed §7 loses at most $\ell$ generators, and each fixed choice can be analyzed with acceptance restricted to records selecting it. Thus a polynomial menu and discarding $o(k)$ logical qubits still cannot give inverse-polynomial joint success and fidelity for $k=\omega(\log n)$ at fixed $`p>0`$. The bound becomes vacuous for a decoder keeping only a small selected subset of a much larger block.

### 10. Example where high acceptance forces first-order conditional error

Take the 15 sites labelled by nonzero $v\in\mathbb F_2^4$, with $H$ the evaluations of linear functions on those sites and the sole odd row the all-ones vector. Use no intervening phase correction. This is the 15-to-1 triorthogonal example, up to a final one-qubit Clifford. The nonzero even words have weight eight, and two distinct nonzero even words intersect in four positions. Triple overlaps of distinct coordinate rows have size two. In particular $B_0(H,G)=0$.

With hidden dephasing flags and acceptance tending to one as $p\to0$, the **conditional** infidelity satisfies

```math
 \liminf_{p\to0}\frac{1-F}{p}\ \ge\ (1-c_T)\frac{4830}{2048}>0.
```

This statement allows the protocol after both measurements to depend on $p$.

Indeed $`M=\sum_v y_v vv^{\mathsf T}`$ is uniform among symmetric binary $4\times4$ matrices. The single-coordinate and two-coordinate vectors already span that matrix space through their outer products. The logical representative $x_v=1+z\cdot v$ obeys $B_y(x,H)=0$ exactly when $Mz=\mathrm{diag}(M)$. A single erased site $v_0$ also requires $z\cdot v_0=1$. By changing coordinates take $v_0$ to be the first basis vector. Write $`M=\left(\begin{smallmatrix}a&u^{\mathsf T}\\u&C\end{smallmatrix}\right)`$. With $z=(1,z')$ the remaining equations reduce to $Cz'=\mathrm{diag}(C)+u$, since multiplying this equation by $(z')^{\mathsf T}$ gives the first-row condition $u^{\mathsf T} z'=0$.

For each $C$ exactly $2^{\mathrm{rank}(C)}$ choices of $u$ work. The ranks $0,1,2,3$ of symmetric three-by-three matrices have counts $1,7,28,28$. Rank one gives the seven nonzero outer products. For rank two choose one of seven radical lines and a nonsingular symmetric form on the two-dimensional quotient, of which there are four by testing the determinant. Subtraction gives the last count. The number of four-by-four matrices with no solution is therefore $2(512-1-14-112-224)=322$. Hence for each site the probability that $`r(y,\{v_0\})=1`$ is $322/1024$.

Let $A_0(y)$ be the acceptance probability at the given offset without errors. Its average tends to one because $P\to1$ and $\Pr(E=\varnothing)\to1$. On a singleton flag the hidden phase error is zero with probability $1/2$, so acceptance there is at least $A_0(y)/2$. For the offsets counted above every accepted branch, averaged over the hidden error with its correct likelihood, has infidelity at least $1-c_T$ by §7. Summing just those contributions gives

```math
 P(1-F)\ \ge\
 \frac{(1-c_T)p(1-p)^{14}}2
 \left(\frac{15\cdot322}{1024}-15\,\mathbb E_y[1-A_0(y)]\right).
```

This proves the displayed limit.

For comparison, if intermediate feedback is allowed, translate the coset and cancel $`i^{-\sum y_i x_i}`$ by sitewise phase gates before the $X$ checks, as in the mechanism of [Bravyi and Haah, Appendix A](https://arxiv.org/abs/1209.2426). The ideal phases on $H$ are then one and on the odd coset are $\omega^{-1}$, convertible to the target by a final phase gate. A $Z$ error has $X$ syndrome equal to the sum of its site labels. No weight-one or weight-two error has zero syndrome. Accepting only zero syndrome gives acceptance $1-O(p)$ and conditional infidelity $O(p^3)$ for raw input noise alone, since the equivalent independent phase-error rate is $p/2$. The intermediate change of measurement is essential to this comparison.

## What remains open

A TV approximation within $\delta$ can erase a branch of probability at most $\delta$ altogether by redistributing its mass. Theorem 2 quantifies why simply waiting for successful nonadaptive distillation of many magic states in the specified scheme cannot justify an inverse-polynomial TV reduction. It leaves open schemes which use the noisy output directly, including hard distributions with low state fidelity. Theorem 1 leaves $d\ge3$ and sufficiently small constant $p$ available for the existential question. Neither result supplies a hard uniform family or a sampler throughout that remaining region.

## Verification scope

The accompanying standard-library verifier checks the displayed finite-depth and depth-independent certificates with exact rationals, including outward rounding in (2)–(4). It checks all marked sets of size at least two in a six-vertex graph with dependent edges, all offsets and erased sets in a six-site triorthogonal example, and all 1,024 cosets and 15 single-site flags in §10. It also runs four deliberate negative controls. Run the Python script without optimization. The accompanying text log is its standard output. The all-size proofs above carry the asymptotic claims.

