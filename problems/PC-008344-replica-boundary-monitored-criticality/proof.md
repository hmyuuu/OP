# What replica boundary measurements can distinguish at a monitored critical point

**PC-8344 · Partial solution.** The results below classify a specified family of boundary experiments. They include exact critical exponents in a local measurement-only Clifford circuit. The largest unresolved step is the classification of boundary renormalization-group fixed points of generic hybrid circuits.

## Results and conventions

Let a boundary operation put qubits in a register which no longer evolves. Condition on the Born record, leaving the register in a pure state. A label is one complex matrix $M$ on $q$ copies of a qubit, repeated independently at every marked qubit in an arc. It specifies a contraction of copies. We impose a test motivated by a uniform boundary with no change of label. **Using just one label on the entire register must give exactly 1 on every pure test state in the specified class, for every register size.** No positivity, linearity over a finite field, or gate assumption is imposed on the matrix. This normalization is a restriction on the problem. In particular it leaves out many physical boundaries with their own surface free energies.

The two classes of test states below are products of signed computational-basis GHZ states, and all pure qubit stabilizer states. A tuple is distinguished if some assignment of its labels to qubits gives a different contraction on a test state. The critical exponents use curves in a half-annulus with the two straight sides marked. Write $t=\log(R/r)$ for its logarithmic length. Under the logarithm map the strip width is $\pi$. Thus a factor $\exp(-Xt+o(t))$ has the strip normalization of a boundary weight $X$, with no factor of two. All information units use natural logarithms unless bits are specified.

* For GHZ products the complete invariant of a tuple is a list of set intersection sizes. A pair has one parameter $w$, its normalized intersection. In the critical triangular-site model constructed below, the exponent of the **mean** contraction is

```math
     X(w)=\frac{3}{2\pi^2}\arccos^2\!\left(\frac{\sqrt{3w}}2\right)-\frac1{24},
     \qquad 0\le w\le1.                                      \tag{1}
```

  The coefficient from **averaging the negative log** is $-\sqrt3\log w/(4\pi)$ for $`w>0`$. Both statements take the mesh limit first. Even a reversible four-copy operation commuting with every replica relabeling yields $w=5/8$, impossible for any one pair of replica permutations at any copy number.
* For all pure stabilizer probes the normalized matrices are precisely the stochastic Lagrangian indicators. A complete invariant of a tuple is an isometry class of subspaces, detectable by finitely many graph-state experiments. Every pair reduces to a power of purity, including pins outside the permutation group. An eight-label experiment at four copies escapes **every** assignment of permutations, even with extra replicas. It can be distinguished using GHZ products alone.
* An exact record-entropy inclusion-exclusion gives the crossing observable without keeping quantum ancillas. In this contrast we prove a sharp weak-dephasing scale $L^{-2/3}$ at fixed aspect ratio in the triangular model (Section 7). A signed combination of $m+1$ permutation measurements isolates a second sequence of boundary exponents $m(2m-1)/3$ in the other channel of the half-annulus.

The terms *label*, *exponent* and *fixed point* have different roles here. The classification is operational. The exponents are proved limits for specified observables. Their identification with lowest coupled BCC weights uses the usual strip interpretation. No claim that all these labels give inequivalent local conformal boundary states follows from one partition function.

## 1. Circuit and a record identity

Fix the geometry of a measurement-only Ising circuit. Start from $|+\rangle$ on each wire, measure selected $ZZ$'s, and interrupt wires by projective $X$ measurements. Close every active wire with a recorded $X$ measurement. Each $X$ in the interior ends one segment and starts another in the recorded $X$ eigenstate. Join segments at each measured $ZZ$. Call the resulting graph $G$, with $b$ vertices (segments) and $c$ connected components. Repeated edges are allowed. At selected locations $H$ use a fresh $|0\rangle$ pointer and a CNOT controlled by the wire in the $Z$ basis. Keep the pointers outside the dynamics. Discarding them implements complete $Z$ dephasing at those locations. Write $c(H)$ for the number of components with at least one pointer.

**Record theorem.** For this fixed schedule every allowed record has probability $2^{-D_H}$, where

```math
                  D_H=2(b-c)+c(H).                           \tag{2}
```

Conditioned on the record, each touched component contributes one independent pointer state

```math
  2^{-1/2}\bigl(|u\rangle+(-1)^e|\bar u\rangle\bigr),\qquad
      \bar u=u\oplus{\bf 1}.
```

Consequently the Shannon entropy of the recorded outcomes, in bits, is $D_H$.

**Proof.** Expand in one computational bit per segment. The two endpoint overlaps with $X$ eigenstates give a factor $1/2$ and a sign linear in that bit. This works also when a recorded $X$ supplies both the ending bra and the next ket. A $ZZ$ outcome imposes an affine parity equation. For a consistent record these equations leave exactly one freely flippable bit in each connected component, by propagation along a spanning tree. Inconsistent records have zero weight. A pointer simply copies a bit. The two assignments in an untouched component sum to zero or to a signed 2. For a touched component they give two orthogonal strings related by complementation, with relative sign as stated. The squared norm of any nonzero output is therefore

```math
                 2^{-2b}4^{c-c(H)}2^{c(H)}.
```

Completeness of the measurements proves the claim including the normalization. The derivation permits segments to be retired in time order. It also works when the entire network is prepared at once with separate $|+\rangle$'s. $\square$

For the square spacetime graph of [Kumar et al., Sec. III B and Fig. 3](https://arxiv.org/abs/2310.03078), uncut vertical edges form a forest of chains. Thus $`b=N_s-N_{vb}`$, $c=N_c$. Equation (2) proves their Eq. (11) with the stated final $X$ closure. Isolated fresh segments at the end add equally to $b,c$. With an open final quantum output, use a pointer for each output followed by an $X$ readout of the old wire. Each such readout adds one fair bit, since the pointer copies the computational value. Equivalently subtract the number of these readouts from (2) for the original open-output record. This endpoint convention matters.

For disjoint arcs $A,B$ let $C_{AB}$ count components hitting both. Apply (2) to four schedules with identical bulk. Exactly

```math
      D_A+D_B-D_{A\cup B}-D_\varnothing=C_{AB}
       = S(\rho_A)/\log 2,                                   \tag{3}
```

where on the right keep all the $A,B$ pointers and no others. A shared GHZ factor has two equal Schmidt coefficients and the other factors are local. The left side uses just classical record entropies in the dephasing experiments. If geometry is random the entropies here are **conditional on geometry**. Compute the contrast at fixed geometry before applying any nonlinear function to it. The same inclusion-exclusion over any nonempty list of arcs counts components touching them all, by applying the ordinary union formula to the sets of components.

One local realization of any bounded row-width nearest-row graph uses two buffers on a line. Make a fresh $|+\rangle$ for each new vertex, measure exactly the edge parities within its row and to the preceding row, copy any designated boundary values and close the preceding row in $X$ after its last use. Interleave old and new qubits by column. Horizontal and nearest-column diagonal edges then have bounded range and can be scheduled in a bounded number of layers per row. Empty sites can be omitted or isolated without taps. This implements the triangular lattice with an independent fair coin at each vertex and edges present exactly when both endpoints are occupied. Coins are sampled as schedule randomness. Only occupied boundary sites get taps. Cluster connectivity is exactly critical triangular site percolation. This is a measurement-only bulk with a constant number of qubits per column. One can sweep toward a straight final edge, or cut out the finite half-annulus used below. No universality assertion relating site percolation to square bond percolation is needed.

## 2. All normalized labels for the cluster experiment

Use $q\ge1$ integer **marked** copies, $n=2^q$, $V=\mathbb F_2^q$ and ${\bf1}$ the all-ones vector. At a qubit $i$ the row and column of $M_i$ are $x,y\in V$. On a normalized register state the measured number is

```math
      W=\langle\psi|^{\otimes q}\left(\bigotimes_i M_i\right)
                                      |\psi\rangle^{\otimes q},
                                                               \tag{4}
```

regrouped by physical qubit. Arcs with no taps are absent, while a tapped identity is a trace on each copy. These choices can give different results.

**Classification.** The normalized GHZ labels are exactly the indicator matrices of sets $T\subset V^2$ satisfying

```math
   |T|=n,\qquad |x|\equiv |y|\pmod2\ \ ((x,y)\in T),\qquad
    T+({\bf1},{\bf1})=T,                                      \tag{5}
```

where $|x|$ denotes Hamming weight. With a prescribed label $T_j$ on each arc put

```math
       w_J=n^{-1}\left|\bigcap_{j\in J}T_j\right|\quad(J\ne\varnothing),
       \qquad w_\varnothing=1.
```

For a component $K$ let $J(K)$ be precisely the distinct arcs it hits. Then

```math
                     W=\prod_K w_{J(K)}.                       \tag{6}
```

In particular all record signs and the number of contacts within each arc drop out. Two tuples agree for every such probe if and only if all $w_J$ agree.

**Proof.** On an unflipped all-plus-sign GHZ of size $l$, the one-label test reads $`\sum_{x,y} M_{xy}^l=n`$ for every positive integer $l$. These are the power sums of $n$ ones padded with zeros to $n^2$ entries. They determine the multiset even over the complex numbers. Indeed the formal logarithm of $`\prod_{xy}(1-zM_{xy})`$ is the negative sum of those powers times $z^l/l$, so the polynomial is $(1-z)^n$. The minus-sign test on a single qubit gives $\sum_T(-1)^{|x|+|y|}=n$, proving the parity condition. The two-site plus state with string $01$ gives $|T\cap(T+({\bf1},{\bf1}))|=n$. Conversely, in (4) a single signed GHZ gives the sum over $x,y$ of

```math
   n^{-1}(-1)^{e(|x|+|y|)}
   \prod_i M_i(x+u_i{\bf1},y+u_i{\bf1}).
```

Conditions (5) give (6). A single GHZ touching just one site of every arc in $J$ measures $w_J$ itself, proving necessity. Such a state can be made by parity measurements along a connected chain with all other outputs closed. $\square$

**Enumeration and symmetry.** Mod out the even-parity pairs by simultaneous complement. The resulting set $\Omega$ has $2^{2q-2}$ elements. All labels are subsets of size $2^{q-1}$ of $\Omega$. A simultaneous $S_q$ relabeling permutes the coordinates of $x,y$ together. For invariant labels take the coefficient

```math
          [z^{2^{q-1}}]\prod_{O\in\Omega/S_q}(1+z^{|O|}).       \tag{7}
```

Select the corresponding orbits to construct the labels. For independent ket and bra permutations use $`S_q\times S_q`$ in (7). This distinguishes two meanings of replica symmetry. A fixed permutation matrix normally breaks the symmetry. An invariant mixture of such matrices is a different experiment, and in general fails the one-label test if mixed independently at each site.

For simultaneous relabeling the orbits can also be indexed by the counts of $00,01,10,11$ in the paired words, identified under complementation, with even total off-diagonal count. For independent relabeling use just the two weights identified with their complements. The first counts, with the stabilizer subclass proved in Section 5, are

| $q$ | GHZ simultaneous | GHZ independent | all stabilizer | stabilizer simultaneous | permutations |
|---:|---:|---:|---:|---:|---:|
|1|1|1|1|1|1|
|2|6|2|2|2|2|
|3|3|2|6|1|6|
|4|12|2|30|2|24|
|5|10|4|270|1|120|

For pairs the possible overlaps without a symmetry restriction are every $j/2^{q-1}$, $0\le j\le 2^{q-1}$ when $q\ge2$. This follows by replacing arbitrary elements of a subset by fresh ones. For symmetry-restricted pairs use one factor
$1+x^{|O|}+y^{|O|}+(xyz)^{|O|}$ per orbit and extract $x^{2^{q-1}}y^{2^{q-1}}$. The exponent of $z$ is the intersection size in $\Omega$. These are counts of matrices or ordered pairs before quotienting by the operational equivalence (6).

### A reversible symmetric family

Let $q$ be even. On the marked copies flip all bits if the input weight belongs to a set of layers $`F\subset\{0,\ldots,q\}`$ invariant under $k\mapsto q-k$. This is a real, Hermitian involution $U_F$, commutes with $S_q$, and satisfies (5). Against the identity

```math
             w=1-2^{-q}\sum_{k\in F}\binom qk .                 \tag{8}
```

In fact this exhausts simultaneous-invariant **basis bijections** satisfying (5) at even $q$. A permutation-equivariant bijection sends a word to one with the same coordinate stabilizer. For a nonconstant word the output must be constant on each of its two index blocks and cannot be constant globally. Hence it is that word or its complement. The constant words map among themselves. Equivariance and bijectivity force the stated layer rule. At odd $q$ the parity test leaves only the identity. By adding paired layers one at a time the maximum step in (8) tends to zero, since the central binomial probability is $O(q^{-1/2})$. Thus symmetric reversible operations alone give a dense set of overlaps.

For $`q=4,F=\{2\}`$, six strings move and ten stay, giving $w=5/8$. In contrast, for replica permutations $\pi,\sigma$, agreement requires the input to be constant on cycles of $\pi^{-1}\sigma$, giving $w=2^{\#\mathrm{cycles}-q}$. Taking all layers gives $w=0$, an exact no-connection test with $0^0=1$. A simple implementation uses $X^{\otimes 2}$ at $q=2$.

### Physical readout and the replica limit

An ancilla controlling the product of the $U_F$'s, prepared in $|+\rangle$ and read in $X$, measures (4). General matrices in (5) can be expanded in Pauli strings and measured termwise on identical conditional copies, with the known scalar coefficients. This is an existence protocol. It may take exponentially many samples, including postselection to reproduce a given record. In the cluster circuit (2)–(6) allow purely classical reconstruction from geometry or conditional record entropies. Using a boundary measurement on copies does not assert that the matrix itself is a single-copy quantum channel.

Here is an explicit Born convention. For schedule $g$ and outcomes $m$, let $p_m=p(m\mid g)$ and restrict sums to positive probabilities. With $k$ blocks of $q$ copies plus one Born spectator, $Q=1+qk$. At finite size the replicated sums for a marked block in every group and for no mark are

```math
       Z(k)=\mathbb E_g\sum_m p_m^{1+qk}W_m^k,\qquad
       Z_0(k)=\mathbb E_g\sum_m p_m^{1+qk}.
```

For $`W_m>0`$, continuing these explicit powers gives
$`-\partial_k\log(Z/Z_0)|_0=\mathbb E_{\rm Born}[-\log W_m]`$.
Putting the mark in just **one** group at positive integer $k$ instead gives the explicit sum with $W_m$ in place of $W_m^k$, whose value at zero is $`\mathbb E_{\rm Born}W_m`$. This latter prescription permits zeros. Both quantities also exist directly without replicas. Formula (1) uses the latter. The former gives the entropy-type response per block. Differentiation in $Q$ instead of $k$ introduces $1/q$ for this choice of blocks. We neither infer a unique analytic continuation from integer data nor exchange a thermodynamic limit with replica differentiation. In particular the symmetry in (7) concerns the marked copies.

## 3. Exact decay in the measurement-only critical model

In the upper half-annulus $`r<|z|<R`$ use the critical site schedule of Section 1. Tap the two straight boundary arcs (the real intervals) and close everything else. Use the triangular-lattice hexagonal cell approximations and left and right sites of [Jiang and Yao, Sec. 2.1](https://arxiv.org/abs/1612.01803v3). Keep $R/r=e^t$ fixed and enlarge both radii by $\tau\to\infty$. Write $C_\tau$ for the number of distinct occupied clusters meeting both arcs. It counts short-way crossings of the logarithmic strip. By (6) the conditional measurement is $W=w^{C_\tau}$.

We will prove, with $\langle\cdot\rangle_t$ denoting the mesh limit,

```math
 \begin{split}
 -\lim_{t\to\infty}t^{-1}\log\langle w^C\rangle_t&=X(w),\\
 \lim_{t\to\infty}t^{-1}\langle C\rangle_t&=\frac{\sqrt3}{4\pi},\\
 \lim_{t\to\infty}t^{-1}\mathrm{Var}_t C&=
                   \frac{\sqrt3}{2\pi}-\frac{9}{4\pi^2}.
 \end{split}                                                   \tag{9}
```

The last two limits give the mean and the fluctuation amplitude of the record contrast in bits. The first is a strictly decreasing function of $w$ on $[0,1]$. Hence all *different pair responses* remain separated by their mean exponents in this critical model.

### From clusters to paths

For a hexagonal-cell topological rectangle with two designated opposite sides, let $T$ be the maximum number of site-disjoint occupied crossings. Let $C$ count distinct occupied crossing clusters. At fair independent coloring,

```math
                         C\ \overset{d}{=}\ \lceil T/2\rceil.   \tag{10}
```

Indeed $C\ge m$ is equivalent to $2m-1$ disjoint crossings in alternating colors starting and ending occupied. In one direction a vacant crossing separates its neighbors. Conversely choose one simple crossing from each of $m$ different occupied clusters and order them across the rectangle. Between each successive pair the two occupied chains cannot be joined by an occupied path. The hexagonal-cell crossing alternative gives a vacant crossing between them running from designated side to designated side. To see the alternative, explore the occupied cells connected to the first chain inside that region. The frontier on the side of the second chain separates the chains, and the adjacent unexplored-side cells are vacant and form an edge-connected crossing, since three cells meet at an interior vertex. The separating paths for different gaps can be taken disjoint. One uses free sides with no external wiring.

For any prescribed ordered color sequence the probability of disjoint crossings is the same as for all occupied, by the color-switching result of [Smirnov and Werner, Sec. 3, Remark 2](https://arxiv.org/abs/math/0109120). The switch explores the extremal crossing from one side, leaving the cells strictly beyond it fair and independent. Flipping that region changes the next required color without changing the already explored crossing. Iteration gives the ordered-sequence equality. Thus $\Pr(C\ge m)=\Pr(T\ge 2m-1)$. This argument keeps the odd threshold. Even a single full occupied row can have $T=C=1$. Identifying twice the cluster count with a general path count would lose the endpoint correction. We use no exact factor-of-two identification from the second proof in Sec. 5 of Jiang and Yao.

### External probability inputs

We use the following specific established results, so the continuum part is a deduction from percolation theorems. In the notation of [Jiang and Yao, Propositions 3 (first assertion), 5, 6 and Theorem 2](https://arxiv.org/abs/1612.01803v3), occupied sites are yellow and have passage cost 1, vacant sites cost 0.

1. $T_\tau$ across the straight sides is the minimum passage cost between the semicircles. For each fixed $t$ it converges in distribution and in moments to $N(e^{-t})$. The external blue convention on the outer rim requires no change to the interior product law.
2. Write $N_t=N(e^{-t})$. In the unit half-disk exploration by chordal $\mathrm{SLE}_6$ from $-1$ to 0, take the successive cuts separating 0 alternately from the right and left extremities of the remaining real interval. Reflect the remaining domain about this interval to form a domain containing 0. Then $N_t$ is the greatest cut index whose reflected domain still contains the disk of radius $e^{-t}$. The reflected conformal radii are $\exp(-S_j)$ where $`S_0=0,\ S_j=Z_1+\cdots+Z_j`$ for independent identically distributed positive increments with

```math
        M(\lambda)=\mathbb E e^{\lambda Z_i}
          =\frac{\sqrt3}{2\cos(\pi\sqrt{1/36+2\lambda/3})},
                  \qquad \lambda<1/3.                         \tag{11}
```

   The mean and variance of $N_t$, divided by $t$, tend respectively to $\sqrt3/(2\pi)$ and $2\sqrt3/\pi-9/\pi^2$.

It follows that the entire limiting two-arc response is
$`\langle w^C\rangle_t=\mathbb E[w^{\lceil N_t/2\rceil}]`$.
For the first two moments of $C$, use uniform integrability from the higher moments in input 1. The rounding error in (10) is bounded by $1/2$ under this distributional representation. Its variance is bounded and its covariance with $N_t$ is $O(\sqrt t)$ by Cauchy–Schwarz. This proves the last two lines of (9). It also proves the typical coefficient stated above without differentiating (1).

### Evaluating the generating function

Put $`J(t)=\max\{j:S_j\le t\}`$. The distance to the nearest boundary is between one quarter of the conformal radius and that radius, by [Koebe's theorem](https://arxiv.org/abs/math-ph/0312056) and monotonicity. Consequently for $`t>\log4`$

```math
                   J(t-\log4)\le N_t\le J(t).                 \tag{12}
```

For $`0<w<1`$, put $a=\sqrt w$. Rounding bounds $w^{\lceil N_t/2\rceil}$ between $`a\,a^{N_t}`$ and $a^{N_t}$. Thus (12) reduces the exponent to that of $g(t)=\mathbb E a^{J(t)}$. There is a unique $h\in(0,1/3)$ with $a M(h)=1$, by (11) and positivity.

For $`0<\lambda<h`$, sum the geometric tail identity and use the exponential bound on each summand to obtain

```math
   g(t)=(1-a)\sum_{j\ge0}a^j\Pr(S_{j+1}>t)
        \le \frac{(1-a)M(\lambda)e^{-\lambda t}}{1-aM(\lambda)}.
```

For the other direction change each increment law by the factor $a e^{hZ}$. Under this probability law the mean $\mu_h$ is finite and positive. Fix $`\eta>0`$, let $l=\lfloor (1+\eta)t/\mu_h\rfloor$ and keep just $j=l-1$ in the sum. Under the changed law $`t<S_l<(1+2\eta)t`$ has probability tending to 1 by the law of large numbers. Undoing the tilt gives

```math
             g(t)\ge (1-a)a^{-1}e^{-h(1+2\eta)t}(1-o(1)).
```

Letting $\lambda\uparrow h$ and $\eta\downarrow0$ gives the limit. Solving $aM(h)=1$ gives (1). At $w=1$ the answer is zero by normalization. At $w=0$ the no-crossing probability equals that of a vacant radial crossing, of exponent $1/3$ by [Smirnov and Werner, Sec. 3, Eqs. (3), (6)–(7)](https://arxiv.org/abs/math/0109120). Equivalently one can finish directly using (11)–(12). The product for cosine gives

```math
 M(\lambda)=\prod_{j\ge0}(1-\lambda/b_j)^{-1},\qquad
 b_j=\tfrac32((j+\tfrac12)^2-\tfrac1{36}).
```

This is the transform of a sum of independent exponentials of rates $b_j$, convergent since $`\sum 1/b_j<\infty`$. Uniqueness of the transform gives $`\Pr(Z_1>t)\ge e^{-b_0 t}`$, while the exponential bound works up to $b_0=1/3$. Apply (12) to the event $N_t=0$. This completes (9).

Here are values in the strip convention. The second column is the observed weight per crossing, the third the weight inferred from the mean observable.

| Operation opposite identity | $w$ | $X(w)$ |
|---|---:|---:|
| Uniform trace | 1 | 0 |
| Flip weight-two words at four copies | $5/8$ | 0.05969720 |
| One transposition | $1/2$ | 0.08467072 |
| Three-cycle or two disjoint transpositions | $1/4$ | 0.14998965 |
| Four-cycle | $1/8$ | 0.19947105 |
| Complement every word at two copies | 0 | $1/3$ |

The entropy response for one transposition is instead $\sqrt3\log2/(4\pi)=0.095538\ldots$, matching the analytic entanglement coefficient of [Kumar et al., Sec. III E](https://doi.org/10.1103/PhysRevB.109.014303) in their model. When identical sides have zero ground weight and additive surface terms, (3) in a symmetric long strip yields $`2h_{f|a}=h_{a|b}`$ for these dephasing records. In detail the two mixed strips each contribute $h_{f|a}$, and the two uniform strips contribute zero, with the bulk, surface and central terms canceling. This interpretation of an individual mixed-strip coefficient requires the strip expansion and identical-side assumptions. The contrast and (9) do not. Nothing here sets that ratio in a generic Clifford circuit.

## 4. A second channel using only permutation marks

Now tap the two semicircular ends of a half-annulus. Let $C_{\rm rad}$ count occupied clusters joining them. Use the approximation of [Smirnov and Werner, Sec. 3](https://arxiv.org/abs/math/0109120) with radii $\rho,\rho e^t$, taking $\rho\to\infty$ first. Define $`P=\mathrm{Tr}\rho_A^2=2^{-C_{\rm rad}}`$ in each trajectory. For any $m\ge1$ measure the polynomial

```math
                    B_m(P)=\prod_{i=0}^{m-1}(1-2^iP).
```

This uses powers $P^j$ obtained from $j$ swaps on disjoint copy pairs, including the constant term. Identity spectators let every term use $2m$ copies. The polynomial expansion uses signed postprocessing. The polynomial vanishes for $`C_{\rm rad}<m`$, and otherwise lies between $`\prod_{i=1}^m(1-2^{-i})>0`$ and 1. By (10), the probability of the surviving event is the probability of $2m-1$ disjoint prescribed-color radial arms. The cited Eqs. (3), (6)–(7) give a conformally defined limit for each such probability with exponent $j(j+1)/6$ at $j=2m-1$. The mean of $B_m$ itself has a mesh limit, by expressing the bounded increasing sequence $B_m(2^{-k})$ as a sum of its nonnegative, summable increments times the tail indicators $`{\bf 1}_{C_{\rm rad}\ge k}`$. Hence

```math
       -\lim_{t\to\infty}t^{-1}\log\langle B_m(P)\rangle_t
                       =\frac{m(2m-1)}3 .                     \tag{13}
```

The first three exponents are $1/3,2,5$. This is a selection of boundary propagation sectors by cancellation. It does not count $m$ new elementary boundary states. A degree $`<m`$ polynomial that cancels those same $m$ distinct purity values must vanish identically, so the degree is optimal within polynomial filters.

One can even keep a fixed inner lattice radius $r$ large enough for $2m+1$ arms, with the semiannulus discretized as in [Du, Gao, Li and Zhuang, Theorem 1.1 and Sec. 2.4](https://arxiv.org/abs/2205.15901). For outer lattice radius $R\to\infty$ their alternating half-plane arm estimate and the alternating-path part of (10) give

```math
  \mathbb E B_m(P)= B_m(2^{-m})\,c_{2m-1,r}
            R^{-m(2m-1)/3}\big(1+O(R^{-\eta})\big)
```

for some $`\eta>0`$. Here $`c_{j,r}>0`$ is the amplitude for $j$ alternating arms with the first color prescribed. Indeed replacing the filter by $`B_m(2^{-m}){\bf1}_{C_{\rm rad}\ge m}`$ makes an error at most $\Pr(C_{\rm rad}\ge m+1)$, whose arm exponent is strictly larger. This variant uses a different order of scales from (13).

## 5. A classification for arbitrary pure qubit stabilizer probes

This section applies at finite size, including at any critical tuning. It covers pure conditional outputs of Clifford circuits with Pauli measurements, stabilizer preparations and Clifford ancilla operations, including the two banks obtained by retaining outgoing qubits and feeding new Bell halves at the edges as in [Kumar et al., Fig. 1(c)](https://arxiv.org/abs/2310.03078). The remaining system must be included or projected to a pure conditional output. A mixed state after tracing a third party need not obey the pure two-bank formula.

### Necessity and sufficiency for one label

Write $z=(x,y)$, $B(z,z')=x\cdot x'+y\cdot y'$ over $\mathbb F_2$, and $u=({\bf1},{\bf1})$. Then the full one-label list is

```math
  M=1_T,\qquad T\le\mathbb F_2^{2q},\qquad
  \dim T=q,\quad u\in T,\quad |x|-|y|=0\pmod4\quad(z\in T).
                                                               \tag{14}
```

Here $1_T$ is a matrix indexed by $(x,y)$. These are the usual stochastic Lagrangian labels of the Clifford commutant. See [Gross, Nezami and Walter, Sec. 4](https://arxiv.org/abs/1712.08628), in particular Lemma 4.5 and Theorem 4.10 for commutation and the count $\prod_{i=0}^{q-2}(1+2^i)$. The following argument proves the one-label characterization directly.

All signed GHZ states are stabilizer, so (5) already holds. Test $(|0\rangle+i|1\rangle)/\sqrt2$. Each summand $i^{|y|-|x|}$ must be 1 because their average over $T$ is 1. Test the two-qubit graph state $CZ|++\rangle$. The mean over $T^2$ of $(-1)^{B(z,z')}$ must be 1. Thus the span of $T$ is self-orthogonal and has dimension at most $q$ by nondegeneracy of $B$. Its size is at least $2^q$, so $T$ equals its span and $T=T^\perp$. Complement stability gives $u\in T$.

Conversely (14) implies $T=T^\perp$ by polarizing the weight congruence, using $|a+b|=|a|+|b|-2|\mathrm{supp}(a)\cap\mathrm{supp}(b)|$. The phase gate on all copies commutes with $1_T$ by the congruence and the Hadamard does by binary Fourier inversion. Indeed conjugating by $H^{\otimes q}$ gives entries $`2^{-q}\sum_{z\in T}(-1)^{B(z,z')}=1_{T^\perp}(z')`$. These gates generate one-qubit Cliffords up to phase. A CNOT between sites bearing the same label preserves the product matrix since $(z,z')\mapsto(z,z+z')$ preserves $T^2$. A product of computational zeros has uniform-label response 1. The graph-state argument just below gives sufficiency as well.

**Simultaneous symmetry inside (14).** If $T$ is invariant under coordinate transpositions on both words, then for every $(x,y)\in T$, $`x_i+x_j=y_i+y_j`$ for every $i,j$. Otherwise adding the transposed vector produces weight two on just one side, contradicting (14). Hence $y=x$ or $x+{\bf1}$. Besides the diagonal $D$, the only possibility occurs at even $q$, namely

```math
 \{(x,x): |x|\ \text{even}\}
       \ \cup\ \{(x,x+{\bf1}): |x|\equiv q/2\pmod2\}.          \tag{15}
```

Indeed the non-diagonal coset must satisfy the displayed parity by (14). Its difference space is contained in the even diagonal and has dimension $q-1$, proving equality. Directly (15) satisfies all tests. For $q\ge2$ neither choice is invariant under independent ket and bra permutations. For $q\ge4$ even, transpose a 1 and 0 on one side of a weight-two diagonal element, and for $q=2$ the two choices are interchanged. For $D$ one can use any nonconstant diagonal element.

### Complete tuple invariant and a finite bound on tests

On $u^\perp$ the function

```math
          f(x,y)=(|x|-|y|)/2\pmod2
```

is quadratic with polar form $B$, is unchanged by adding $u$, and descends to $E=u^\perp/\langle u\rangle$. The descended form is nondegenerate in the sense that its polar form is, since the original restriction has radical $\langle u\rangle$. Write $r_0=q-1$. The images $`L_i=T_i/\langle u\rangle`$ are totally singular subspaces of dimension $r_0$ in dimension $2r_0$, each its own orthogonal complement. This is the finite geometry also used in [Magni and Turkeshi, Prop. 1](https://arxiv.org/abs/2612.25366). Define

```math
      C_0=\bigcap_{i=1}^p L_i,\qquad
      E_* = C_0^\perp/C_0,\qquad A_i=L_i/C_0 .
```

The quadratic form descends again, with nondegenerate polar form. The $A_i$'s span $`E_*`$, since $`(\sum L_i)^\perp=C_0`$. They each have dimension $`\dim(E_*)/2`$.

**Tuple theorem.** Two ordered lists of $p$ labels give identical (4) on every pure stabilizer probe with every site assigned a label from the list if and only if their reduced quadratic spaces admit an isometry carrying each $A_i$ to the corresponding $A'_i$. This works even across two copy numbers $q,q'$. For necessity it suffices to compare all simple graph states with $p\max(q-1,q'-1)$ vertices, with the same number of vertices assigned to each label. At zero vertices the invariant is trivial.

Here are details of the stabilizer reduction used in the proof. For an $l$-qubit pure stabilizer, represent its $l$ independent commuting Pauli generators as rows of a binary matrix of pairs of $X,Z$ columns. Commutation means the rows span an isotropic space for $`\sum_i(a_i b'_i+b_i a'_i)`$. The columns on any $k$ sites have rank at least $k$, since the row combinations vanishing there form an isotropic space on $l-k$ sites of dimension at most $l-k$. Thus one can choose one column from each pair independently so the chosen columns form a basis. For clarity, the selection lemma follows by induction. For a proper nonempty tight subcollection, first choose a basis there and apply induction in the quotient to the others, whose rank condition follows by adjoining the tight set. With no such tight subcollection, choose any nonzero column in the last pair and quotient its span out. All remaining nonempty subcollections had at least one spare dimension. The one-pair case is immediate.

Local Hadamards move the chosen columns to the $X$ part. Row reduction makes that part the identity, commutation makes the $Z$ part symmetric, and local phase gates clear its diagonal. Local $Z$'s fix generator signs. The resulting state on the simple graph $G$ of this adjacency matrix is $`2^{-l/2}\sum_s(-1)^{\sum_{ij\in G}s_i s_j}|s\rangle`$, verified by its generators $`X_i\prod_{j\sim i} Z_j`$. All local changes preserve (4) for (14). This also explains why testing graph states is sufficient.

For a graph with vertex labels $i(v)$, expanding (4) now gives

```math
     W_G=\mathbb E_{a_v\in A_{i(v)}}\,
        (-1)^{\sum_{\{v,v'\}\in G}B(a_v,a_{v'})},             \tag{16}
```

with independent uniform choices. The expansion first sums over $T_{i(v)}$ with factor $2^{-q}$ per vertex. Both quotients preserve every pairing and map uniform measures to uniform measures. Equal labels everywhere give 1. Isometric lists plainly give equal responses.

Conversely, vary all graph edges on the prescribed vertex list. These responses are all binary Fourier coefficients of the random list of pairings $`B(a_v,a_{v'})`$ for $`v<v'`$. They determine its law since the characters sum to zero on every nonzero difference. Diagonals vanish. With positive probability the chosen vectors span every $A_i$ individually. For that sample the pairing matrix has rank $`\dim E_*`$, since the vectors span $`E_*`$ and its polar form is nondegenerate. This is the maximal possible rank, so equality of laws implies equal reduced dimensions. The same matrix occurs for a spanning sample of the second space, as its rank forces the full span. Linear relations among the sampled vectors are exactly the kernel of the matrix in each space. Sending the first sample pointwise to the second therefore defines a linear isomorphism preserving $B$. It preserves the quadratic form too, since all sampled vectors have quadratic value zero and the polar form determines the value on any sum of them. Each $A_i$ maps into the corresponding $A'_i$ by the choice of the first sample, hence onto it by dimension. This proves the theorem.

### Two banks and information content

For a pair set $`d=q-\dim(T_1\cap T_2)\in\{0,\dots,q-1\}`$. The reduced spaces $`A_1,A_2`$ are complementary and pair perfectly in dimension $d$ each. Choosing dual bases shows that $d$ completely specifies their isometry class. In graph form let $F$ be the binary adjacency block between banks. Summing the right-bank variables in (16) forces $F^\mathsf{T}$ to kill each of the $d$ left coordinate vectors. It follows that

```math
       W=2^{-d\,\mathrm{rank}_2 F}
        =(\mathrm{Tr}\rho_A^2)^d
        =\exp[-d S(\rho_A)].                                  \tag{17}
```

For the latter identities, edges within banks only change local phases in the Schmidt matrix. Its remaining entries are proportional to $(-1)^{x^\mathsf{T}Fy}$. There are $2^{\mathrm{rank}_2 F}$ distinct orthogonal rows each with the same multiplicity, giving equal nonzero reduced eigenvalues. A single Bell pair distinguishes all $d$. All values occur by using one $(d+1)$-cycle against identity and padding with fixed points.

Thus the typical entropy coefficient for any such Clifford pair is exactly $d$ times that for one swap if the latter exists, with the per-block convention above. This holds sample by sample before any fitting or replica limit. The exponent of the **mean** is the purity moment exponent of order $d$, which need not be linear in $d$. In particular a lone extra Clifford commutant label cannot furnish a new two-bank test beyond these powers. For arbitrary pure states, including Haar trajectories, ordinary permutation labels give $`\prod_{\gamma}\mathrm{Tr}\rho_A^{|\gamma|}`$ over cycles of the relative permutation, by summing common Schmidt indices. The flat-spectrum simplification is then unavailable.

## 6. A criterion for replacing several labels by permutations

A particularly simple family consists of the identity $D$ and distinct labels at $d=1$ from it. For every nonzero even word $v\in V$, define

```math
       T_v=\{(x,x+bv): b\in\mathbb F_2,\ x\cdot v=b\,|v|/2\pmod2\}.
                                                               \tag{18}
```

These matrices are real symmetric. For $|v|=2$ they are swaps. At $q=4,v=1111$ the operator is
$(I+X^{\otimes4})(I+Z^{\otimes4})/2$, twice the projector onto two positive Pauli checks. Thus the experiment below requires only swaps, traces and those checks. The scale factor 2 per projector must be included.

Formula (18) satisfies (14) by the weight identity. Conversely any neighbor of $D$ meets $D$ in a hyperplane with normal $v$, even because it contains $u$. The pairings with this hyperplane force $x+y$ to be a multiple of $v$, and the weight congruence fixes the other coset exactly as in (18). With two or more different labels, a common pair is necessarily diagonal. Hence the cost $`-\log_2 w_J`$ on a shared GHZ component is

```math
             \mathrm{rank}_{\mathbb F_2}\{v:T_v\in J\}
                   \quad (|J|\ge2),                           \tag{19}
```

with zero cost for singletons. In particular all distances from $D$ are 1 and between different neighbors are 2.

**Criterion.** This family can be matched by a tuple of replica permutations at some copy number on all pure stabilizer probes if and only if its binary rank function is graphic. Explicitly, there must be a simple graph with one edge for each $v$ such that every subset has the same rank as the corresponding vectors $`e_i+e_j`$ for its edges. Every simple binary vector configuration occurs as a family (18) by appending one parity bit to each vector.

**Proof.** Multiply all proposed permutations on the same side by the inverse of the base permutation to make it the identity. This leaves (4) unchanged because a global permutation fixes identical copies. Pair costs force all other permutations to be distinct transpositions. Formula (19), using the base as well, forces the graph rank function on all subsets.

For sufficiency, equal binary rank functions identify the spans of the two normal configurations by a linear isomorphism matching vectors. Indeed choose corresponding bases. The coordinates of any other vector are determined by which basis elements it can replace while preserving full rank. In the reduced space of Section 5 the image $A_D$ of the diagonal is dual to the span of the normals, by evaluation $x\cdot v$. Its kernel before reduction is exactly the common intersection. The dual isomorphism therefore matches the hyperplanes $`A_D\cap A_{T_v}`$.

Any isomorphism of these base spaces extends to a quadratic isometry. To see this choose a basis $e_i$ of the base and polar-dual partners $f_i$ with $`B(e_i,f_j)=\delta_{ij}`$, possible by nondegeneracy. Add multiples of $e_i$ to $f_j$ for $`i<j`$ to eliminate all $`B(f_i,f_j)`$, then add the appropriate multiple of $e_j$ to $f_j$ to make its quadratic value zero. The two resulting bases have identical quadratic data. Each hyperplane of the base has just one other maximal singular extension. Mod out the hyperplane inside its orthogonal complement and one obtains a binary hyperbolic plane with exactly two singular lines (in adapted coordinates the quadratic form is $xy$). The isometry must therefore take each neighbor to its assigned neighbor. Apply the tuple theorem. $\square$

**Four-copy obstruction.** Take all seven nonzero even words of length four. Their total rank is three. Seven distinct transpositions of rank three are impossible at *any* copy number. In a connected graph on $a+1$ vertices the edge vectors span the even subspace of dimension $a$, by summing edges along paths, and there are at most $a(a+1)/2$ edges. Summing over components gives at most $3\cdot4/2=6$ for rank three. The obstruction is sharp within this seven-neighbor family. Deleting any one word leaves a configuration isomorphic to the six weight-two words, because linear changes of basis act transitively on the seven nonzero vectors. Those six are exactly the edges of the complete graph on four vertices. With extra replicas even the full seven-neighbor **pair data** are easily matched by seven distinct swaps, for example edges of a path on eight vertices. The joint measurement supplies the missing information.

### Detecting the obstruction at criticality

There is a way to see (19) using only averages with separated macroscopic arcs. More generally suppose every $`w_J>0`$ and put $`b(J)=-\log_2 w_J`$, $b(\varnothing)=0$. For arc subset $I$, tap exactly those arcs and set $Y(I)=-\log_2 W(I)$. For each $J$ with $|J|\ge2$ let $N_J$ count clusters meeting all arcs of $J$, including clusters also reaching other arcs. Then at fixed geometry

```math
 \sum_{I\subseteq J}(-1)^{|J|-|I|}Y(I)
       =N_J\sum_{I\subseteq J}(-1)^{|J|-|I|}b(I).              \tag{20}
```

Indeed each component contributes $b(I\cap J(K))$. A missed arc cancels its terms in pairs. When all are hit the component contributes exactly the second sum. Use (2) to measure $N_J$ by record inclusion-exclusion. After averaging, division by $\mathbb E N_J$ and subset inversion recover the whole cost function. Inversion just sums the recovered differences over subsets, since every proper subterm has coefficient $(1-1)^l=0$ for some $`l>0`$.

For concreteness place the disjoint arcs on one side of a fixed macroscopic rectangle, each of positive length with positive gaps, in the triangular model. There is a mesh-independent lower bound on $\mathbb E N_J$ for sufficiently fine meshes. Require an occupied horizontal crossing of a middle band spanning the rectangle, and an occupied vertical crossing from the marked side to beyond the band in a fixed-width column under each arc. They intersect by planarity. Each probability is bounded below by the critical rectangle crossing bounds, and the intersection probability is at least their product by positive association. See [Werner, Secs. 1.2–1.3](https://arxiv.org/abs/0710.0856). There is also a uniform upper bound. Between any two chosen arcs leave a vertical slab contained in their gap, spanning the height. An occupied path between the arcs must cross it horizontally, an event of probability at most $1-\epsilon$ by a vacant vertical crossing. Distinct clusters give disjoint witnesses, so the [BK inequality for increasing events](https://arxiv.org/abs/1105.3862) gives $\Pr(N_J\ge k)\le(1-\epsilon)^k$. Thus (20) is stable under mesh refinement. In particular the normalized differences are exactly mesh-independent, and even without division some mean contrast differs by a nonvanishing amount whenever the cost functions differ. This establishes distinguishability without assuming a general multipoint scaling-limit theorem. It concerns a fixed simultaneous assignment of labels, and does not rule out reconstructing an individual statistic by combining many separate permutation experiments.

## 7. Sharp scale for a single-copy dephasing experiment

There is a physical boundary perturbation for which one can prove which response survives. Keep the triangular half-annulus of Section 3 at **fixed** $`t>0`$, with inner radius $L$ in lattice units. At every occupied site on straight arc $i=A,B$ apply independently the unrecorded channel

```math
           \rho\longmapsto (1-p_i)\rho+p_i Z\rho Z
```

before closing the site. These rates can depend on $L$. Let $D_I^{(p)}$ be the Shannon entropy in bits of the visible record at fixed geometry with this noise on the indicated arcs only. Set

```math
  I_L=D_A^{(p)}+D_B^{(p)}-D_{A\cup B}^{(p)}-D_\varnothing ,
  \qquad s_i=\min(p_i,1-p_i).
```

Write $\pi(L)$ for the probability a specified boundary site in the homogeneous critical triangular half-plane has an occupied arm to distance $L$, and $K_L=L\pi(L)\asymp L^{2/3}$.

**Theorem.** In expectation over schedules, with $C_L$ the shared-cluster count,

```math
 \begin{array}{rcl}
 \mathbb E(C_L-I_L)\to0 &\Longleftrightarrow&
               K_L\min(s_A,s_B)\to\infty,\\
 \mathbb E I_L\to0 &\Longleftrightarrow&
               K_L\min(s_A,s_B)\to0 .
 \end{array}                                                    \tag{21}
```

In particular every fixed $`0<p_A,p_B<1`$ gives the full response in the mesh limit, including the same $\langle w^C\rangle_t$ from $w^{I_L}$ at $`0<w\le1`$. Equivalently one may replace $K_L$ by $L^{2/3}$ in both tests. The scale separating the two behaviors is $1/K_L$. We do not require an exact amplitude for $\pi(L)$ or claim a limit function at a fixed multiple of this scale. This theorem concerns the contrast of four entropies, leaving room for different surface terms of the channels.

### Exact noise calculation

A hidden $Z$ flips the $X$-closure parity of its component. At fixed geometry let $k_i(K)$ count contacts of component $K$ on arc $i$ and $`a_i(K)=|1-2p_i|^{k_i(K)}`$ (zero contacts give 1). Write $g(a)=H_2((1-a)/2)$ with $H_2$ the binary entropy in bits. Then

```math
       D_I^{(p)}=D_\varnothing+
               \sum_K g\left(\prod_{i\in I}a_i(K)\right).
                                                               \tag{22}
```

Indeed in the expansion of Section 1 without pointers, the allowed records must have a prescribed relative sign in each component to avoid cancellation. Hidden flips change these prescriptions by their componentwise parity. Each parity vector of positive probability gives a disjoint set of $2^{D_\varnothing}$ equiprobable records by the same squared-norm computation, and every flip history with that vector gives the same conditional law. The parities are independent and their biases multiply, proving (22).

A shared component contributes $J(a,b)=g(a)+g(b)-g(ab)$ to $I_L$, all others zero. This is the conditional entropy of two independent binary variables with biases $a,b$ given their XOR. It lies in $`[0,\min(g(a),g(b))]`$, is positive if $`a,b<1`$, and equals 1 at $a=b=0$. In particular $`0\le I_L\le C_L`$. It suffices to control boundary contacts of shared clusters.

### Boundary contacts at criticality

We give details because a growing *mean* contact count alone cannot justify the strong-noise side of (21). For any fixed aspect ratio and every $`\varepsilon>0`$ there exist $`0<c_\varepsilon<M_\varepsilon<\infty`$ such that, with probability at least $1-\varepsilon$ for all large $L$, **every** shared cluster has between $`c_\varepsilon K_L`$ and $`M_\varepsilon K_L`$ contacts on **each** tapped side.

Use the sharp half-plane one-arm estimate of [Du, Gao, Li and Zhuang, Theorem 1.1](https://arxiv.org/abs/2205.15901), quasi-multiplicativity in [Smirnov and Werner, Sec. 3, Eq. (4)](https://arxiv.org/abs/math/0109120), and the rectangle crossing lower bounds and positive association in [Werner, Secs. 1.2–1.3](https://arxiv.org/abs/0710.0856). These give

```math
  \pi(L)\asymp L^{-1/3},\qquad
  \pi(d)\le c (L/d)^{1/3}\pi(L)
          \quad(1\le d\le L).                                 \tag{23}
```

For precision, a one-arm probability between a fixed sufficiently large inner semicircle and distance $L$ is comparable to $\pi(L)$. For the lower comparison open a fixed inner half-ball and use positive association. The theorem for one arm gives the first estimate and hence the second. By the lower product bound in quasi-multiplicativity, the radial arm probability from radius $\delta L$ to any fixed positive multiple of $L$ is at most a constant times $\pi(L)/\pi(\delta L)=O(\delta^{1/3})$ for sufficiently large $L$. Constant changes in radii and boundary rounding preserve the bounds. The straight sides follow a horizontal lattice row, with the half-plane translated to that row.

Since each shared contact requires an arm to distance comparable to $L$, (23) bounds the expected total on each side by $`O_t(K_L)`$. Markov's inequality gives the upper assertion. Also, except on an event of arbitrarily small probability, no shared contact is within $\delta L$ of any arc endpoint if $\delta$ is small. Indeed such a contact needs the preceding radial arm centered at that endpoint in the full half-plane extending the domain.

**A local event.** In a fresh half-plane semiannulus of radii $r,8r$ centered on a boundary site, with probability at least $`b>0`$ there are at least $c r\pi(r)$ sites of the right interval $[3r,4r]$ connected within the semiannulus to the negative real side. The constants are uniform for large $r$, and the reflected assertion holds as well. To prove this, count those sites by $U$. Each eligible $x$ has connection probability at least $c_1\pi(r)$. Require an arm of length $r$ at $x$, an occupied half-circuit around $x$ between radii $r/4,r/2$, an occupied vertical crossing in a column of half-width $r/16$ about $x$ from height 0 to $5r$, another vertical crossing in $[-4r,-3r]$ over the same heights, and a horizontal crossing of $[-5r,5r]\times[3r,4r]$. The half-circuit connects the arm to the first column, and the top crossing connects both columns. These paths fit inside the semiannulus. All auxiliary probabilities are bounded below by rectangle crossings and positive association (the half-circuit uses three overlapping rectangles). For two sites distance $d$ apart the joint probability is at most $c_2\pi(d)^2$ by their disjoint necessary arms out to $d/3$, with bounded distances absorbed in the constant. Hence

```math
 \mathbb E U\ge c_3 r\pi(r),\qquad
 \mathbb E U^2\le c_4 r\left(1+\sum_{d\le r}\pi(d)^2\right)
                    \le c_5(r\pi(r))^2
```

by (23) and $\sum_{1\le d\le r}d^{-2/3}=O(r^{1/3})$. Cauchy–Schwarz on $U\ge \mathbb E U/2$ gives the asserted probability.

**Exposing one side at a time.** Draw the planar site graph in a disk, with short disjoint terminal stubs from the eligible sites to the two marked sides in boundary order. Only occupied sites can be used. The stubs put all sites in the interior, so a simple crossing from one side to the other cuts the disk into two regions. Designate one lateral region as the explored side. Select the extremal occupied crossing nearest that side, then repeat in the region strictly beyond the chosen path, deleting the chosen path and its explored side. Stop if none remains. The following elementary properties explain this choice.

* For two simple crossings, the frontier of the face of their union adjacent to the explored lateral side supplies a simple crossing in their union weakly nearer that side than both. Indeed trace the face between the nearer terminal stubs on the two marked sides, dropping any detours returning to the same vertex. The face is on the near side of both cuts. Iteration among the finitely many crossings yields the extremal path. Its selection is determined by its being open and the absence of any strictly nearer path in its closed near region. Any competitor leaving that region that could change the selection would already give a nearer path there by the same frontier construction. Thus conditioning on the chosen path leaves the sites strictly beyond it independent fair variables. This holds for every realized prefix by induction. No conditioning on later success or on the final number of paths is made.
* Each shared cluster is represented by some chosen path. In fact a crossing of a different cluster is disjoint from the chosen path and cannot lie on the near side by extremality, so it survives. The number chosen is bounded by the maximum number of site-disjoint crossings, tight at fixed aspect by Section 3, input 1.

Condition on such a prefix ending in a path with endpoint $x$ away from the corners. Take $k$ disjoint half-annuli centered at $x$ with deterministic radii of order $`\delta L\,16^{-j}`$, $1\le j\le k$, outer radius eight times the inner radius. Choose $\delta$ small enough that each lies in the domain locally along the straight edge and the path's other endpoint is outside. Complete the untouched side to a fresh product sample by independently resampling all remaining sites of the annuli outside that side, including path sites. Apply the local event with its starting interval on the untouched side of the terminal stub. Every successful connecting path from that interval to the other side of $x$ must hit the selected cut. Up to its first hit it uses only untouched sites. The hit itself is occupied in the original configuration. Consequently all its counted starting sites are connected to the selected cluster in the original sample. Equivalently one may append the terminal stubs to both ends of each local connection to see the forced intersection, including the case of a starting site already on the cut.

Conditional failure at all $k$ scales is bounded by $(1-b)^k$ by independence in the fresh completion. At any successful scale the number of contacts is at least a positive constant depending on $\delta,k$ times $K_L$, by monotonicity of $\pi$. Apply the same argument at both ends. First discard the small corner probability and truncate the number of selected paths at a fixed large $m_0$. The union bound over the first $m_0$ selections costs at most $2m_0(1-b)^k$ in addition to the truncation error, by conditioning only on the prefixes that exist. Choose $k$ large and then $L$ large. This proves the contact assertion.

### Finishing the scale proof

At fixed aspect $C_L$ is uniformly integrable by (10) and input 1 of Section 3. Also $\Pr(C_L\ge1)$ is bounded below by a positive constant, by rectangular crossings along a fixed corridor between the arcs. On the contact event the biases are bounded above by $`\exp(-2s_i c_\varepsilon K_L)`$. When both $`s_iK_L`$ diverge, each contribution approaches 1 uniformly there. When the smaller tends to zero, on that side $`1-a_i\le2s_iM_\varepsilon K_L`$ so every contribution tends uniformly to zero. Uniform integrability controls the exceptional event, proving sufficiency.

Conversely, if along a subsequence the smaller $`s_iK_L`$ stays bounded by $D$, on the contact event that bias is at least $`\exp(-4DM_\varepsilon)>0`$ for large $L$, using $s_i\to0$ there. Thus each contribution is bounded away from 1. If both $`s_i K_L`$ stay bounded below by a positive constant along a subsequence, both biases are bounded away from 1 and $J$ is bounded below by a positive constant by continuity. In either case choose $\varepsilon$ less than half the lower bound on crossing probability. This proves necessity in (21). The generating-function conclusion follows by boundedness and continuity, or the Lipschitz bound $`|w^x-w^y|\le|\log w|\,|x-y|`$ for nonnegative $x,y$ and $`0<w\le1`$.

## 8. Comparison and limitations

[Kumar et al.](https://doi.org/10.1103/PhysRevB.109.014303) study free edges, dissipation, and an entanglement experiment with Bell ancillas. Their Eqs. (9), (11), (14), Table I and Appendix B are the relevant comparisons. The new scope relative to that proposal is an exact finite proof with arbitrary dephasing contacts, a classification under an explicit normalization test, a criterion for when several Clifford labels exceed permutation data, and implementations and critical limits for a wider class of marked observables. Equation (2) does not claim the general equivalence of depolarization and dephasing, or prove a separate internal-hull ansatz.

Several ingredients have close precedents. In particular the function in (1) is consistent with existing loop calculations. In [Lang and Büchler, Eqs. (23)–(24)](https://arxiv.org/abs/2006.09748), set the background parameter to $1/3$ and the relative loop weight to $\sqrt w$. Their $e=\pi^{-1}\arccos(\sqrt{3w}/2)$ gives exactly (1). See also [Jacobsen and Saleur](https://arxiv.org/abs/0711.3391) and the two-boundary cluster fugacities in [Dubail, Jacobsen and Saleur, Sec. 5](https://doi.org/10.1016/j.nuclphysb.2008.12.023). The point here is the classification and circuit realization of the weights, the distinction between the two Born averages, and a probabilistic derivation in a controlled lattice model. The percolation exponents and the notion of weighting crossing loops are prior results. The boundary contact dimension $2/3$ is also familiar, see [Schramm and Smirnov](https://arxiv.org/abs/1101.5820). Section 7 uses control of the number of contacts of every crossing cluster to derive two necessary and sufficient conditions on physical channel strengths.

The commutant labels, their geometry, purity multifractality, and the use of graph states to compute permutation observables also predate this argument. Besides the sources in Section 5 see [Li et al., Sec. IV C and Appendix F](https://arxiv.org/abs/2110.02988) and [Akella, Gadde and Pandey](https://arxiv.org/abs/2601.16258). The converse tests in Sections 2 and 5, finite bound on graph probes, and the graph criterion in Section 6 describe which boundary data the indicated experiments distinguish. These comparisons concern the scope of the results. No priority claim is intended.

The full question remains open here. The normalization condition excludes arbitrary boundary interactions, memory, and surface terms. Some probes require processing several copies of a conditional state. The stabilizer theorem concerns all allowed pure probes, which can distinguish more than a particular ensemble after averaging. The triangular circuit is a percolation critical point, with the cluster ordering transition of a measurement-only Ising system. We have not derived (1) for the original square-bond lattice, found the full operator spectra or fusion rules, or proved boundary RG convergence for general Haar or hybrid Clifford criticality. An enumeration just by integer $S_Q$ cycle types would miss (8) and the simultaneous obstruction (19), and on the other hand overcount the pure Clifford pair responses (17).

## Reproduction

The verification run used Python 3 with optimization disabled and the following command in the workspace root.

~~~sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1 python3 -B -S verify_all.py > verification_output.txt
~~~

The standalone verifier uses only the standard library. It enumerates the parity and $X$ amplitudes of every simple four-vertex graph with every subset of taps plus a repeated-tap test, applies sequential projectors on 256 two-row schedules, builds (14) by binary subspace extension through five copies, checks the four-copy pair and seven-neighbor results, tests the dephasing law on 360 exact histograms, checks the path exploration on all 512 colorings of a small rhombus, and independently compares cluster and minimum-passage distributions on three triangular rhombi. It also checks the filter polynomials by rational arithmetic. The decimal evaluations of (1) are sanity checks. The finite tests do not certify the external probability theorems or infinite limits. Negative controls include a false pathwise version of (10) and the false assumption that each tap adds one independent record bit.

STATUS: PARTIAL
