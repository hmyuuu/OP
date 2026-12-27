# What can one access through three closed Lugano ports?

**A partial result for [Physics Commons PC-393](https://openrsi.foundation/openrsi-physics/commons/p/PC-000393/).** The results below concern finite-dimensional process matrices and specified models of access. They do not constitute a physical realization of a violation or a no-go theorem for every possible physical notion of a laboratory.

## Results at a glance

Mix the tripartite Lugano process with an arbitrary source of three classical input bits independent of the outgoing systems. Write $v$ for the Lugano weight and $n_i$ for the **unconditional** weight of the source emitting string $i$, so $`v+\sum_i n_i=1`$. Put $0=000$ when denoting a string, $`e_A=100,e_B=010,e_C=001`$, $`s=\sum_k n_{e_k}`$, and $`d=(v-2n_0)_+`$. The whole family is purifiable.

| Question | Exact answer |
|---|---|
| Can some choice of ordinary local quantum instruments violate a causal inequality, allowing shared randomness but no extra shared entanglement? | Yes iff $`v>2n_0+s`$. |
| Can the actual process at these ports be implemented deterministically by a quantum circuit with quantum control of order (QC-QC)? | Yes iff $v\le 2n_0$. Classical control already suffices there. |
| What is the largest probability of exact implementation on a final success flag, with the deterministic parent in QC-QC? | $2/(2+d)$. Classical control attains it too. |

For uniform noise an unassisted violation is possible exactly above **$5/13$** visibility, while deterministic QC-QC implementation is possible up to and including **$1/5$**. The difference occurs even for diagonal qubit processes. The two tests ask different things of an early party. Its reported outcome may depend on its setting. The system delivered to it must be supplied before the circuit can use its outgoing system.

At $v=n_{100}=1/2$ an extra Bell pair shared by A and C activates a violation. A finite family of experiments at that point produces causal correlations **iff** the auxiliary bipartite correlations used in it are Bell-local. A causal inequality below has bound zero and attains $1/10$ with rational probabilities and no selection of trials in the mathematical model.

For the **full unitary extension** of ideal Lugano, including coherent past and future, the optimal final-flag probabilities are $1/4$ in parallel, $1/3$ in a fixed sequential order, $2/5$ with adaptive classical order, and $2/3$ with quantum control. At retained fraction $`p>0`$, the least worst-case operational error with quantum control is $(1-2/(3p))_+$, in particular $1/3$ without discarding trials. These are restrictions on using the black boxes once. A future flag cannot turn a conditional violation into an unconditional experiment.

## 1. Variables, process and purification

Use the convention of [Wechs, Branciard and Oreshkov, Eqs. (4)–(6) and Fig. 5](https://doi.org/10.1038/s41467-023-36893-3), with renamed variables. Each laboratory $k$ receives a qubit $I_k$ and returns a qubit $O_k$. Let $i$ and $o=(a,b,c)$ be the respective computational-basis strings. The freely chosen settings $x$ and recorded reports $u$ are separate classical variables. No other information leaves or enters a slot during its use. A lab may retain a private record.

```math
 w(a,b,c)=((1-b)c,(1-c)a,(1-a)b),\qquad
 L(i|o)=[i=w(o)],\qquad Z_t(i|o)=[i=t].
```

Brackets denote indicators. The target is

```math
 W(i|o)=vL(i|o)+\sum_t n_t Z_t(i|o),\qquad v,n_t\ge0. \tag{1}
```

These are diagonal process matrices with diagonal entries $W(i|o)$ in the unnormalized Choi convention. Equivalently, the process measures each outgoing system in the indicated basis and prepares basis inputs according to the table, in the sense of the following contraction rule. For product instruments $`\mathcal M^k_{u_k|x_k}`$, define

```math
 M_k(u_k,o_k|x_k,i_k)=
 \langle o_k|\mathcal M^k_{u_k|x_k}(|i_k\rangle\langle i_k|)|o_k\rangle .
```

The report probabilities are $`\sum_{i,o}W(i|o)\prod_k M_k(u_k,o_k|x_k,i_k)`$. With a shared ancillary state replace the product by the joint probability for the local instruments on that state and the indicated basis inputs. All measurements and preparations here specify operations mathematically. This contraction by itself does not prescribe a way to close a physical loop.

**Purification.** For $f=w$ or $f(o)=t$, use the permutation

```math
 U_f |p\rangle_P |o\rangle_O
       = |p\oplus f(o)\rangle_I |o\rangle_F. \tag{2}
```

The key property is that for any $o\ne o'$ there is a $k$ with $`o_k\ne o'_k`$ and $`f_k(o)=f_k(o')`$. For one bit changed this follows from the absence of self-dependence. For two changed bits, the common bit fixes one of the other two components of $w$ to zero. For three, each image has Hamming weight at most one. Constant maps have the property trivially.

This proves more than bijectivity. Insert arbitrary local unitaries $`V_k:I_k R_k\to O_k S_k`$ with ancillary spaces. The induced map from $P R$ to $F S$ has entries

```math
 T_{o,\sigma\,;\,p,\rho}=
 \prod_k (V_k)_{o_k,\sigma_k\,;\,p_k\oplus f_k(o),\rho_k}.
```

In a row inner product with different $o,o'$, the separating slot gives zero by row orthogonality after summing over $`p_k,\rho_k`$. For equal $o$, the sum gives $[\sigma=\sigma']$. The map is square, hence unitary. This includes local dilations with private environments, padding as necessary. Preparing $p=0$ and discarding $F$ yields precisely the corresponding diagonal table. For (1), control these unitaries on an extra past label, copy that label through unchanged to the future, and prepare it in a superposition with the square roots of the weights. The linked map is block unitary, and discarding the future removes the cross terms. This is a process purification in the sense of [Araújo et al.](https://arxiv.org/abs/1611.08535). It also ensures normalization when ancillary systems are entangled.

## 2. Exact causal-inequality threshold for unassisted instruments

A causal behavior is a mixture of sequential strategies. The first party is selected independently of the settings. Each visited party may use its own setting and the preceding history, then choose the next party using the information available so far. For finite alphabets one may presample all random coins and work with deterministic trees. This includes dynamic orders as in [Abbott et al.](https://arxiv.org/abs/1608.01528).

### Reduction to one test

Use the **read-and-prepare** instruments. Each party reports the received bit and emits its setting bit, so the behavior is exactly $W(i|x)$. For this family that single behavior decides whether *any* unassisted test can violate a causal inequality.

Indeed a local stochastic kernel $M_k$ is a mixture of tables giving an outgoing bit $`g_k(i_k)`$ and report $`h_k(i_k)`$ for each input, with the table selected locally using $x_k$. For fixed tables put $`b_k=g_k(0)`$. The unique solution of $i=w(g(i))$ is $w(b)$. Its weight is at most one, so moving from $b$ to $g(w(b))$ changes at most the one coordinate $k$ where $w_k(b)=1$. That component stays one by absence of self-dependence, and no other component can become one. Uniqueness follows from the separating property applied to two distinct putative outgoing strings, since equal received bits at the separating slot would force equal outgoing bits.

For a static source the input stays $t$ regardless of the tables. Thus sampling $W(i|b)$ and reporting $`h_k(i_k)`$ gives the exact joint distribution for the original instruments. Local preprocessing and postprocessing preserve the tree model. Shared randomness can be conditioned on and averaged. This argument covers arbitrary finite local instruments, including private ancillas, and it makes no simultaneous-outcome assumption for entangled measurements.

### Necessity and sufficiency

The known inequality $I_1$ in [Wechs et al., Eq. (6)](https://arxiv.org/abs/2201.11832), in this notation, reads

```math
 P(0|0)\ \le\ \sum_k\big(P(0|e_k)+P(e_k|e_k)\big). \tag{3}
```

For a deterministic tree reporting all zeros at setting zero, flip just the last party's setting. The previous reports stay zero and the last report is unrestricted. This proves (3). The left minus right on (1) is $v-2n_0-s$.

Here are matching constructions. A **port tree** sends a bit to the next party before seeing that party's outgoing bit. It is a special case of a behavior tree for the read-and-prepare test.

* The unnormalized table $2L+Z_0$ is a sum of three port trees. Choose each possible first party once and deliver zero. For A first, if $a=0$, deliver zero to B next, then $b$ to C. If $a=1$, deliver zero to C next, then $1-c$ to B. Rotate for the other choices. Only the first input can be wrong. At a nonzero image exactly one tree replaces the one by zero, and at a zero image all three are correct.
* The table $L+Z_{100}$ is a sum of two behavior trees. The following rows specify the reports in ABC order. The first party always reports zero.

| First | Condition | Subsequent order | Reports |
|---|---|---|---|
| B | $b=0$ | C then A | $(a\lor c,0,0)$ |
| B | $b=1$ | A then C | $(a,0,1-a)$ |
| C | $c=0$ | A then B | $(1-a,a,0)$ |
| C | $c=1$ | B then A | $(1-ab,0,0)$ |

At each setting the two reports as a multiset are $w(a,b,c),100$, by substitution. Rotate for the other two singleton sources. Some reports use the reporting party's own setting, which is allowed for behaviors.

Consequently $n_0$ can absorb $2n_0$ of Lugano weight, and each $`n_{e_k}`$ can absorb $`n_{e_k}`$. Use as much of each pair as needed, leaving the remaining static sources unchanged. This proves sufficiency throughout $v\le 2n_0+s$, including equality. With $n_t=(1-v)/8$ the boundary is $v=5/13$.

## 3. Actual ports, coherent order and heralding

By QC-QC we mean the single-use circuit class of [Wechs, Dourdent, Abbott and Branciard](https://doi.org/10.1103/PRXQuantum.2.030335). Controls can carry coherent alternatives for which lab is next. The circuit has no access to a laboratory's setting, readout, code or inverse. All trials are included in a deterministic circuit. For a heralded circuit we demand **equality of the success submap to $p$ times the target** on the same interfaces. The flag may be obtained at the end. In particular $p$ is independent of the inserted trace-preserving maps. A tested conditional histogram for a few settings would be a weaker specification.

### Why the diagonal of a deterministic circuit is a port tree mixture

Here is the short argument, specifying the part of the QC-QC definition that matters. Fix the global past and discard the global future. In the matrix description of QC-QC there are positive blocks $R_{S,k}$ on the input and output ports of the set $S$ already used and the input of $k\notin S$. They obey the following conservation equations, with tensor factors placed in party order. These are [Proposition 7′, Eq. (A10)](https://arxiv.org/abs/2101.08796).

```math
 \sum_k \mathrm{Tr}\,R_{\emptyset,k}=1,\qquad
 \sum_{k\notin S}\mathrm{Tr}_{I_k}R_{S,k}
     =\sum_{j\in S}R_{S\setminus\{j\},j}\otimes\mathbb 1_{O_j}.
 \tag{4}
```

The second equality is for nonempty proper $S$. At the full set the right side equals the deterministic process. Equivalently, in a routed circuit the incoming squared norms in the orthogonal control sectors for the last call sum to the outgoing squared norms for the next call, by isometry. Histories inside a sector may interfere.

Take the computational diagonal of each block. At a partial record $`(S,i_S,o_S)`$ use the left-side summands before summing over $k,i_k$ as nonnegative weights for choosing $k,i_k$. Normalize by their sum, choosing arbitrarily at zero mass. The root has mass one. Induction on $|S|$ gives exactly the right-side mass for each merged partial record, because after delivering $i_j$ the new outgoing bit $o_j$ is unconstrained. At the full set this recovers the diagonal. This constructs a stochastic port tree without measuring any history in the actual circuit. Conversely a mixture of port trees implements its diagonal process by basis preparation and measurement with classical routing. Thus for a diagonal target this reduction loses nothing.

### A tight bound

Every port tree mixture $T$ obeys

```math
 T(0|0)\le\sum_k T(0|e_k). \tag{5}
```

Repeat the last-party argument for (3). The last input has already been supplied when the last outgoing bit changes, so **all three** inputs stay zero. Equation (5) requires the stated instruments and ports. The two behavior trees realizing $`W_*`$ below give a counterexample to (5) as an inequality on unrestricted reports.

Write $`D(R)=R(0|0)-\sum_k R(0|e_k)`$. Although $D(T)\le0$ for port trees, every normalized process diagonal $R$, even one violating (5), satisfies the opposite bound $D(R)\ge-2$. To see this, let $R_k$ denote the marginal on bit $i_k$. With the other two parties constantly preparing zero, changing the outgoing bit of $k$ cannot change its own input marginal. More explicitly, compare constant preparation of zero at $k$ with the channel which reads $i_k$ and emits one exactly when $i_k=0$. Normalization of both gives

```math
 R_k(0|0)+R_k(1|0)=1=R_k(0|e_k)+R_k(1|0).
```

It follows that

```math
 \sum_k R(0|e_k)\le\sum_k R_k(0|0)
 =3-\mathbb E_{R(\cdot|0)}|i|\le2+R(0|0),
```

where $|i|$ denotes Hamming weight. The constant source $Z_0$ saturates this bound.

For an exact heralded implementation the deterministic diagonal is $T=pW+(1-p)R$. When $`p<1`$, the normalized failure diagonal $R$ is nonnegative and normalized for every tuple of channels by subtraction. It need not itself be realizable by a deterministic circuit. Thus

```math
 0\ge D(T)\ge p(v-2n_0)-2(1-p),
```

also valid for $p=1$ directly by (5). For $v\le2n_0$ the port construction in Section 2 implements the target deterministically. Otherwise $W+(d/2)Z_0$ has zero $D$ and is a nonnegative combination of the port trees of Section 2. Normalize it by $1+d/2$, then keep precisely the desired subtable. Explicitly, record the prepared and measured bits $(i,o)$ internally and accept with probability

```math
 \frac{W(i|o)}{W(i|o)+(d/2)Z_0(i|o)}
```

on nonzero entries. The circuit is dephased at the ports, so the accepted process matrix really is $W/(1+d/2)$, including on arbitrary instruments and ancillas. This proves the optimum $2/(2+d)$ and the deterministic threshold $1/5$ for uniform noise. For ideal Lugano at least one third of trials must be discarded in any exact such simulation.

## 4. Activation by an entangled pair at a causal, purifiable point

Take $`W_*=(L+Z_{100})/2`$. Section 2 proves causality for every unassisted experiment on $`W_*`$. The following experiment tests how that conclusion changes with a shared resource. No communicating side channel is added.

### Experiment

Use settings $`x\in\{0,1,q\}`$, $`y\in\{0,1\}`$, $`z\in\{0,1,*\}`$ for A, B, C respectively. Write $i,j,k$ for the individual incoming bits and $T=(i,j,k)$. Reports are $(i,t),j,(k,r)$. All three labs first read their process input in the computational basis.

* A emits $x$ for a numerical setting and sets $t=0$. At $q$, A measures its auxiliary system with choice $i$, reports result $t$ and emits $t$ for binary results. The result for choice zero is binary. For a larger choice-one alphabet, emit zero on choice one.
* B emits $y$.
* C emits zero at either numerical setting and measures its auxiliary system with choice $z$ for result $r$. At $`*`$ it emits one and sets $r=0$.

Denote the normalized nonsignalling auxiliary distribution by $N_m(t,r|z)$, where $m$ is A's measurement choice. Write $N_C(r|z)$ for its C marginal. The quantum experiment below uses measurements of a shared state. The algebraic equivalence only needs nonsignalling. The auxiliary systems are ignored locally when the corresponding measurement is unused. At $q,1,z$ for numerical $z$ the only possibly nonzero rows of the joint law are

```math
\begin{aligned}
 P(001,t,r|q,1,z)&=\tfrac12[t=0]N_0(t,r|z),\\
 P(010,t,r|q,1,z)&=\tfrac12[t=1]N_0(t,r|z),\\
 P(100,t,r|q,1,z)&=\tfrac12 N_1(t,r|z).
\end{aligned} \tag{6}
```

In particular, the bit emitted by A on receiving one is immaterial here. For numerical $x$, $T$ has law $`W_*(\cdot|x,y,[z=*])`$ and $r$ has its independent marginal.

### Equivalence to Bell locality

For this experiment the **complete behavior is causal iff $N$ is Bell-local**. The statement also works with any finite number of numerical C measurement choices that emit zero, and finite report alphabets for $r$ and A's choice-one result. A Bell-local model is a mixture of product response laws with the mixture independent of the measurement choices.

One direction follows from Section 2 by taking the shared hidden variable as common randomness. For the other, presample a deterministic tree from a putative causal model. For $y=1$, let $G$ denote trees going B first with report $j=0$, then A. Let $H$ denote C first. Their weights are independent of $x,z$ and the events are disjoint.

Fix one numerical C choice, called 0. At settings $(0,1,0)$, $T=001$ has mass $1/2$. An A-first tree producing it would give $i=0$ at $`(0,0,*)`$, which always gives $100$. A tree with C before A producing it would give $k=1$ at $(1,1,0)$, also impossible. Hence $G$ has weight at least $1/2$. For each numerical $z$, at $(1,0,z)$ the event $T=010,r$ has mass $N_C(r|z)/2$. Any A-first or B-first tree producing this event would contradict $T=100$ at $`(1,0,*)`$. Thus $H$ has weight at least $1/2$.

Both weights must be $1/2$. At each numerical $z$, all of $H$ therefore reports $k=0$ with $r$ distributed as $N_C(r|z)$ conditionally on $H$, independent of the other settings. By (6) the same conditional $r$ marginal holds in $G$ at $q,1,z$. There, row $001$ is wholly in $G$ and row $010$ wholly in $H$.

Define a joint distribution $`J_z(t_0,t_1,r)`$ by splitting the $100$ row of (6). Use twice its subprobability with $t=t_1$ in $G$ for $t_0=1$, and twice its subprobability in $H$ for $t_0=0$. The $(t_1,r)$ marginal is $N_1$. Subtracting row $001$ from the $G$ marginal and row $010$ from the $H$ marginal gives $N_0$ for $(t_0,r)$. The $`(t_0,t_1)`$ marginal is independent of $z$. Indeed in $G$ the event $i=1,t=t_1$ occurs before C and coincides almost surely with the selected $100,t_1$ entry. In $H$ use subtraction from the nonsignalling A marginal of $N_1$. Sampling $`(t_0,t_1)`$ from this common marginal and letting C sample from the conditional distribution of $r$ constructs a Bell-local model. This proves the equivalence.

### A linear causal inequality valid away from the ideal support

Take all outcomes binary in each individual register. Write $P_{xyz}(E)$ for event probabilities, $`D=\{i=1,t=0\}`$, and use concatenated setting labels. Define

```math
\begin{aligned}
 \mathcal B={}&P_{010}(T=001)-P_{00*}(i=0)-P_{110}(k=1)\\
 &+\sum_{z=0,1} P_{10z}(T=010,r=1)-2P_{10*}(T\ne100)\\
 &-P_{q10}\big((r=1)\lor(\bar D\land j=0)\big)\\
 &-P_{q11}\big(D\lor(k=0\land r=1)\big).
\end{aligned} \tag{7}
```

Every causal behavior satisfies **$\mathcal B\le0$**. In fact the first line is at most $\Pr(G)$ by the same exclusions used above, now charging their probabilities. Each summand of the second line less one copy of the penalty is at most $\Pr(H,k=0,r=1\text{ at }z)$. These statements hold tree by tree even for arbitrary outputs. In $G$, whether $D$ occurs at $q,1,z$ is independent of $z$. If false, the event charged at $q10$ occurs because $j=0$. If true, the event charged at $q11$ occurs. Each contribution from $H$ is covered at its corresponding numerical $z$, disjointly from $G$. This proves the inequality without any assumption of qubits, auxiliary measurements, or vanishing errors for the tested behavior.

Put $`E_{mz}=\sum_{t,r}(-1)^{t+r}N_m(t,r|z)`$. For the specified experiment, substitution gives

```math
 2\mathcal B=1-\sum_z N_C(1|z)
  -N_0(0,0|0)-N_1(1,0|0)-N_1(0,0|1)+N_0(0,1|1).
```

Expanding binary probabilities and cancelling the one-party marginals yields

```math
 8\mathcal B=-E_{00}-E_{01}+E_{10}-E_{11}-2. \tag{8}
```

Thus the excess of this CHSH expression over two is converted directly into a causal-inequality violation.

For the explicit rational example take $(|00\rangle+|11\rangle)/\sqrt2$, with A measuring $Z,X$ respectively and C measuring $(-3Z+4X)/5,(-3Z-4X)/5$, where $Z,X$ here denote Pauli observables. Eigenvalue $+1$ is bit zero. The real-plane correlators are $(-3,-3,4,-4)/5$, giving $\mathcal B=1/10$. The two subtracted union probabilities in (7) are $23/40,13/40$. For an auxiliary state mixed with maximally mixed noise at Bell visibility $\eta$, the same measurements give $(14\eta/5-2)/8$, positive for $`\eta>5/7`$. This visibility concerns only the auxiliary state. The diagonal process remains fixed at $`W_*`$.

**Full-rank example.** Keep the ideal Bell pair and instead add uniform noise to the process. Set $`W_\epsilon=(1-\epsilon)W_*+\epsilon\sum_t Z_t/8`$. For each static input in lexicographic order, substitution in (7) gives the scores

```math
 \tfrac1{20}(-90,-80,-60,-90,-22,-81,-61,-80).
```

Indeed the input triple is fixed in all terms. In the last two terms $r$ is fair, $D$ is impossible for $i=0$, and for $i=1$ one uses $`N_1(0,0|0)=N_1(1,0|1)=9/20`$. Averaging gives $-141/40$. Hence

```math
 \mathcal B(W_\epsilon)=(4-145\epsilon)/40.
```

For $`0<\epsilon<4/145`$ the process is full rank, remains purifiable and satisfies the strict unassisted condition $`v<2n_0+s`$, yet the same assisted test violates a causal inequality. For example $\epsilon=1/50$ gives $11/400$. This endpoint is for this test and these measurements only.

## 5. Preserving the full unitary, including phase information

Now require the process (2) for $f=w$ itself, with arbitrary quantum $P$ and retained $F$. This is the unitary in the time-delocalized proposal, up to register convention. Write $J_U=|U\rangle\!\rangle\langle\!\langle U|$ for its unnormalized Choi matrix, obtained by vectorizing the matrix from $P O$ to $I F$. Success requires $pJ_U$, including all cross terms, before the user inserts the laboratory operations. This implies the correct action on all instruments, entangled extensions and reference systems by linearity.

### Quantum control and deterministic error

A general observation gives both an upper bound and a synthesis method. For any number $m$ of named qubit slots and any $`f:\{0,1\}^m\to\{0,1\}^m`$ satisfying the separating property of Section 1, let

```math
 \gamma(f)=\max_{T\ \mathrm{port\ tree\ mixture}}\min_o T(f(o)|o).
```

The maximum exists over the convex hull of finitely many deterministic trees. The optimal QC-QC heralding probability for $U_f$ equals $\gamma(f)$. The same optimum holds for its diagonal reduction, where classical control suffices.

For the upper bound, set $p_{\mathrm{past}}=0$, discard the future and apply (4) to the parent. Success forces probability at least the heralding rate on the correct row for every $o$. For a diagonal target, accepting correct rows and thinning them to the minimum attains that rate.

For the coherent construction, write a maximizing mixture as trees $h$ of weights $\lambda_h$, with predicted strings $m_h(o)$. Prepare the superposition of labels with amplitudes $\sqrt{\lambda_h}$. Reversibly compute the tree decisions from that label and earlier outgoing bits. Deliver $`p_k\oplus m_{h,k}`$ to the chosen slot. Store its outgoing qubit in the corresponding future register, using computational-basis control without measuring it. Keep the route history coherently, so each step is an isometry on the reachable sectors. The order register always identifies the visited set and next unvisited party, as required for QC-QC. At the end all decision workspace can be uncomputed from $h,o$. With the slots open the resulting isometry on basis columns is

```math
 |p,o\rangle \longmapsto
 \sum_h\sqrt{\lambda_h}\,|p\oplus m_h(o),o\rangle |h\rangle .
```

For each $o$ let $g_o$ be the vector of amplitudes on labels with $m_h(o)=f(o)$ and zero elsewhere. Controlled on the **retained** register $o$, apply the success bra $`\sqrt{\gamma}\langle g_o|/\|g_o\|^2`$ on the label. Its norm is at most one. If $\gamma=0$ take the zero operation. The output amplitude is exactly $\sqrt{\gamma}$ for every column, with no remaining label or measurement of $o$ on success. A contraction is physically completable by using the positive square root of its complementary effect for failure. This proves the claim.

For Lugano, $\gamma=2/3$. The zero-guess trees in Section 2 attain at least this much on every column. For the upper bound, average correctness over the six nonconstant settings. Even in a behavior tree, for either value of the first party's setting, exactly one of the three possibilities requires that party to report one and two require zero. Thus at most four of six settings can be fully correct. Equivalently one can use (5) for the noise-free process. In the coherent construction one can take just two correct labels for every $o$ and project onto their equal superposition, even on columns where three labels are correct.

**Sharp error versus retention.** Define operational error as the supremum of output trace distance (half trace norm of the difference) over normalized single-use tests. These include preparing the past, attaching arbitrary local instruments with ancillary states, and retaining output records. Each test maps normalized processes linearly to density matrices. Allow one final success flag of constant probability $`p>0`$, requiring the successful submap divided by $p$ to be a normalized process. Compare this process to the target without further conditioning. For either the full unitary or the diagonal reduction the optimum in QC-QC is

```math
 \epsilon_{\min}(p)=\max\{0,1-\gamma(f)/p\}. \tag{9}
```

Indeed the parent has some column with unconditional correctness at most $\gamma$. With past zero, a read-and-prepare test on that column has conditional correctness at most $\gamma/p$, whereas the ideal prediction is certain. This also gives the lower bound if $p$ is merely a guaranteed minimum retention on those columns.

For $p\le\gamma$, thin the exact success branch. For $`p>\gamma`$, keep all exact successes and, independently, the fraction $(p-\gamma)/(1-\gamma)$ of failures. For the unitary, the resulting normalized process is

```math
 (\gamma/p)J_U+(1-\gamma/p)J_{\mathrm{fail}},
```

where the normalized failure is positive and normalized for every test by subtraction. The distance is at most $1-\gamma/p$, since the trace distance of states is at most one. The diagonal construction works identically. For ideal Lugano this gives error $1/3$ at full retention and $1/6$ at $p=4/5$. A simulated sample with $`p>2/3`$ must therefore have errors even with optimally chosen coherent routes.

### Why a classical record of order costs more

Use the probabilistic classical-control model in [Wechs et al., Proposition 13](https://arxiv.org/abs/2101.08796). Arbitrary quantum memory is allowed, but complete order histories have separate positive Choi contributions. Equivalently the classical decisions are recorded irreversibly. This restriction matters even if the user never reads the history. Since the successful sum is rank one, every positive success term for an order $\pi$ is $`p_\pi J_U`$. A vector orthogonal to its range has zero expectation in every term, which proves the assertion.

Test with past zero, read every input, and replace the outgoing systems by predetermined bits $o$. For A first, let $`u=p_{ABC},\,v'=p_{ACB}`$. Write $b_r$ for the unconditional probability of calling A first and delivering bit $r$ there. Before the second call, for fixed $r,a$, the masses for the pair (next party, delivered bit) cannot depend on either remaining outgoing bit. If a pair is required for correctness on even one completion of $o$ in that order, its mass must be at least the corresponding $p_\pi$. The required pairs follow directly from $w$.

| $r$ | $a$ | B second, possible bits | C second, possible bits |
|---|---|---|---|
| 0 | 0 | 0 | 0, 1 |
| 0 | 1 | 0, 1 | 0 |
| 1 | either | 0 | 0 |

Consequently

```math
 b_0\ge\max(u+2v',2u+v'),\qquad b_1\ge u+v'.
```

Their sum is at least $5(u+v')/2$. Sum over cyclic choices of first party to get $p\le2/5$. For a fixed order one of the two terms is zero and the bound becomes $1/3$. In parallel one must cover four possible input strings before seeing any outgoing bit, giving $1/4$.

**Attainment with coherence within each order.** For A first, coherently prepare a first XOR mask $r$ with squared amplitudes $3/5,2/5$ and send $p_A\oplus r$. Store $a$ coherently. Given $r,a$, prepare an equal superposition over the three or two pairs in that row. Measure only the next-party label, preserving $r,a$ and the second mask coherently within that label. Every feasible pair together with its first mask has amplitude $1/\sqrt5$ before normalization of this classical branch. Apply the second mask to the corresponding past bit. The last mask is known from the two preceding outgoing bits because $w$ has no self-dependence. After the last call retain $o$ in $F$, project onto the correct masks, and erase the masks reversibly using $o$. For each of the two classical orders there is exactly one successful path per column, with the same real amplitude $1/\sqrt5$. Thus the two Kraus operators are both $U_w/\sqrt5$.

For fixed ABC use first-mask probabilities $2/3,1/3$. Keep only the B column of the table and allocate amplitude $1/\sqrt3$ to every allowed mask pair. When $r=a=0$ one extra path of the same amplitude is marked failure. Complete all calls also on failure. In parallel prepare a uniform superposition of the four possible masks, apply them, check against $w(o)$, and uncompute on success. These give respectively $U_w/\sqrt3$ and $U_w/2$. All checks of correct masks are done jointly without exposing the mask values to an environment on success.

## 6. Relation to PC-393 and prior results

The [live statement](https://openrsi.foundation/openrsi-physics/commons/p/PC-000393/) asks for accessible laboratories in an experiment. The distinction between setting, report and physical port originates in the [process-matrix framework of Oreshkov, Costa and Brukner](https://doi.org/10.1038/ncomms2076). The Lugano function is the known AF/BW example, as discussed in [Baumeler and Wolf](https://arxiv.org/abs/1507.01714) and [Steffinlongo and Dourdent](https://arxiv.org/abs/2502.15579). Its reversible completion and the possibility of simulating processes by postselection are established background, including [Araújo, Guérin and Baumeler](https://arxiv.org/abs/1706.09854). The [two-slot reversibility theorem](https://arxiv.org/abs/2003.05682) excludes bipartite purifiable violations. It does not apply to the three-slot completion here.

Several distinctions are material to the interpretation.

* [Wechs, Branciard and Oreshkov](https://arxiv.org/abs/2201.11832) identify time-delocalized subsystems on which Charlie's operation acts once. In the time-local description of their Fig. 5, an early use can be followed by conditional reversal and reapplication. Requiring a replaceable physical slot with no access to the inverse places a restriction on that description. The results above leave the subsystem identity intact. In particular, if an alternative implementation offered the same interfaces through a deterministic QC-QC, a read-and-prepare test would immediately contradict (5). Even approximating the ideal process within operational error strictly below $1/3$ is impossible there.
* [Salzger and Vilasini, Theorem 2, Example 6 and Section 7](https://arxiv.org/abs/2605.08351) already map their process-box protocols to behaviorally equivalent QC-QCs. In their fine-grained treatment Charlie can receive non-vacuum messages at two distinct times for some operations, violating their acting-once condition. [Seabrook et al.](https://arxiv.org/abs/2611.31365) study verification of laboratory closure in a photonic device-independent setting and explain the difficulty for cyclic implementations. Neither the optical monitoring assumptions nor a unique identification of physical subsystems follows from a table of reports. Applying the numerical port bounds to a different physical model requires a mapping preserving the specified operations and ports. A purely behavioral simulation suffices only for behavioral bounds.
* [Steffinlongo and Dourdent](https://doi.org/10.1103/9jss-yf1c) show how a switch can simulate the associated SHIFT task. Their discussion includes resolving Charlie into past and future parties. Fixing one task or changing the parties leaves open whether all three original instruments can be plugged in freely. Likewise, a success flag generated in the future may select correlations even when its **rate** is setting independent. Counting all trials is essential.
* The deterministic QC-QC no-violation result is already in [Wechs et al., Appendix E](https://arxiv.org/abs/2101.08796), with related circuit results by [Purves and Short](https://arxiv.org/abs/2101.09107). The distinction between a causal model and causal separability, including noisy examples, has precedents in [Feix, Araújo and Brukner](https://arxiv.org/abs/1604.03391). [Oreshkov and Giarmatzi, Section III D and Eq. (59)](https://arxiv.org/abs/1506.05449) already give entanglement activation using a different process built from noncommuting Pauli operators. Activation in general is not a novelty claim here.

The contributions argued here are the matching noise criteria and heralding cost for (1), the Bell-locality equivalence and explicit activation inequality for a **diagonal purifiable** process, and the coherent extension bounds under the specified access models. No priority claim beyond the comparisons above is needed. The classification for arbitrary static noise in Section 2 concerns unassisted instruments. Section 4 does not classify every entanglement-assisted member of (1). The existence of a physical closed-lab realization outside the stipulated circuit assumptions remains open in this analysis.

## 7. Reproducibility

Run `python3 verify_all.py` with Python 3 and no optimization flag. The companion `verification_output.txt` contains the captured standard output. No packages, random seeds or network access are needed.

The verifier tests the separating property, permutations and fixed points, enumerates 1,536 deterministic port schedules including duplicate tables, and checks the explicit decompositions. Its independent causal maximization for a sum of conditional scores uses the recursion

```math
 V(h)=\max_{k\ \mathrm{unvisited}}\ \sum_{x_k}\max_{u_k} V(h,k,x_k,u_k).
```

A leaf returns its score coefficient. The outer maximum must precede seeing $x_k$, and subsequent choices may depend on the whole history. Order need not be stored in the cache because the leaf score uses only the assignments. This proves the exhaustive search covers adaptive orders. The verifier computes the example from real projectors with rational arithmetic, checks (8) on local and extremal nonsignalling binary boxes, checks mask budgets, and compares the successful maps on all $64^2$ basis matrix units per construction. Negative controls include a phase error invisible to probabilities on basis states. The analytic arguments above establish the continuum statements and the circuit-model assumptions.
