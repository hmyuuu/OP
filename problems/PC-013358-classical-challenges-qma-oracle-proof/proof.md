# What classical challenges can bind in a quantum oracle proof

**PC-13358 · Partial result.** The unrestricted question for explicit QMA circuits remains open here. I give two lower bounds. The first concerns an explicit, unrelativized family of two-basis tests and the proposed replacement of the block-return step. The second concerns black-box access to the QMA verifier.

* For a single encoding that permits honest extraction of the whole logical word in either basis, I exhibit a cheating prover for later affine tests. With exact honest operations, on some incompatible pair of rank- $r$ tests its rejection probability is at most

```math
  \frac{(2^r-1)(2^q-1)}{2^k-1},
```

  where $k$ is the logical length and $q$ is the number of proof qubits accessed in extraction. Thus even **one parity per basis** requires $q\ge k-O(1)$ for constant soundness gap. The rank dependence is sharp up to an additive constant in queries for the stated family. There is also a linear lower bound for a family using just **one coordinate** per basis.
* The obstruction survives two relaxations. Section 3.1 allows one requested parity bit per run and limited instance dependence of the encoding. **Section 3.2 requires no readout at all.** If one fixed encoding supports honest checking on every passing subspace with vanishing branch error, then touching $s$ of its $m$ transmitted wires requires $s\log(3em/s)=\Omega(k)$ for a uniform constant rejection gap. This holds even if all later proof messages can be read in full.
* For black-box verification of an $n$-qubit marked state, a gap $g$ with $T$ verifier calls to the controlled reflection requires $2^q T^2\ge g^2 2^n/4$. This allows arbitrary interaction with long quantum proof messages and adaptive classical questions. The order is attainable for every marked state. There is a classical-oracle separation already for a relativized NP language.

## Relation to the question

[Sun and Vidick, *Probabilistically Checking Quantum Proofs, with Interaction*](https://arxiv.org/abs/2606.09588), §§1.2.5–1.4, 4, 8–9, achieve polynomial communication and polylogarithmic queries. Their verifier gives back portions of the witness. A logical function can be checked after global measurement extraction (in particular Lemma 8.10 and Definitions 9.2–9.4). The question asks to dispense with the outgoing quantum systems. [Sun and Vidick, *Quantum Interactive Oracle Proofs*](https://arxiv.org/abs/2601.12874), §6, use EPR halves established by the verifier. That private resource is absent here. All qubits in a prover-supplied entanglement resource count as proof qubits when accessed.

The first group of bounds concerns a **common encoding for several possible tests**. Each execution uses a fresh state. Sections 2 and 3 exploit what the honest parties can learn, while §3.2 only uses acceptance on the passing subspaces. No assumption about efficient cheating is made. The second bound quantifies the need to use the description of the QMA verification circuit in a general construction. Neither bound proves an unrelativized class separation.

Throughout, messages from the verifier are classical unless explicitly discussing a tradeoff with quantum returns. The verifier has independent private ancillas and coins. There is no initial shared resource except what is sent as proof. As in the direct wire count of [§4 of the June paper](https://arxiv.org/pdf/2606.09588), a query budget counts the proof qubits on which the verifier acts. Classical adaptive choice of the next positions is allowed. A coherent operation on multiple proof wires counts all those wires. An address superposition accessing an arbitrary long register at unit cost would be a different model. One may charge a wire only on its first use if retained. All spaces below are finite dimensional.

## 1. A common counting lemma

Fix the verifier's other inputs, including any external oracle. Use fixed message registers as in the source, so there is no uncharged side channel such as prover-chosen message lengths. Suppose the verifier touches at most $q$ distinct incoming qubits on every path. Consider a simulation in which it receives independent maximally mixed proof qubits whenever it first touches fresh positions. Untouched positions can be omitted. Call this the **mixed simulation**.

For every event determined on the verifier's side,

```math
   \Pr_{\rm real}[\text{event}]\ \le\ 2^q\,\Pr_{\rm mixed}[\text{event}]. \tag{1}
```

One can stop at an intermediate time and perform an additional measurement of the verifier's private registers. A further form of (1) will be important. Suppose the initial proof $A$ and prover memory $B$ start in an arbitrary joint state. Fix the prover operations, with a final local output $x$ on the prover side. Write $E_x$ for the resulting POVM on $AB$. Then for some POVM $(M_x)$ on $B$,

```math
                     E_x\ \preceq\ 2^q I_A\otimes M_x. \tag{2}
```

The prover may use the classical questions in producing $x$. Outcomes such as abort can be assigned to a default label.

**Proof.** Refine the verifier's classical paths to include all measurement branches needed to fix the wire choices, messages and final event. On path $t$, feed the fixed sequence of outgoing classical messages to the prover without conditioning its state on any verifier measurements. Generate its replies, keeping previously sent proof registers aside. This produces a normalized state on the $m_t\le q$ touched wires after tracing out the rest, or a subnormalized state $S_{t,x}$ when additionally selecting the prover's output $x$. This ordering is valid because with a fixed classical transcript each verifier operation on earlier replies commutes with later operations on the prover's remaining memory. It works for entangled replies. Probability weights of the verifier's branches are included **only** in its path effect $F_t\succeq 0$ on the touched wires.

The joint probability is $`\mathrm{Tr} F_t S_{t,x}`$. Since $`S_{t,x}\preceq I\mathrm{Tr} S_{t,x}`$, it is at most

```math
       2^{m_t} \underbrace{2^{-m_t}\mathrm{Tr} F_t}_{p_t}
                          \mathrm{Tr} S_{t,x}.
```

Here $p_t$ is precisely the mixed path probability. Summing without a prover output proves (1). For (2), $\mathrm{Tr}S_{t,x}$ depends only on the marginal on $B$, by trace preservation after summing out all sent proof wires. Denote its POVM by $M_{t,x}$. The mixture $`M_x=\sum_t p_t M_{t,x}`$ is a POVM, since the paths used for (2) include all verifier outcomes. The probability bound on every input state gives the operator inequality. This proof charges neither the length of a classical question nor the number of possible question transcripts. The coefficient $2^q$ in (1) is attained by testing a specified $q$-bit string for equality.

## 2. The commitment and the tests

Use $d=2^k$, $1\le r\le k$, $R=2^r$. All binary matrices and dot products are over $\mathbb F_2$. Write $|z_Z\rangle=|z\rangle$ and $`|x_X\rangle=d^{-1/2}\sum_z(-1)^{x\cdot z}|z\rangle`$.

Here are the exact hypotheses.

1. A fixed isometry $V:\mathbb C^d\to A\otimes B$ encodes one logical input. The first message is $A$. The prover keeps $B$. Any single-input channel can be purified this way by retaining the environment, which the honest prover may ignore. A fixed public random choice independent of the test instance may select $V$, as discussed below.
2. **Readout.** For each $`W\in\{Z,X\}`$ there is an honest interaction with at most $q$ proof queries after this commitment. On $V|x_W\rangle$ the prover can output $x$ with mean error at most $\epsilon$ over uniform $x$. No success conditioned on a rare postselection is used. For example, the prover can retain its classical measurement reports and decode them, or read an honest coherent record locally at the end. This is an existence assumption about an honest readout. Its output need not be sent in full or read by the verifier. The readout can be a separate experiment from the checks below.
3. **Checking.** The test instance consists of full-row-rank matrices $`L_Z,L_X\in\mathbb F_2^{r\times k}`$ with $`L_Z L_X^T=I_r`$, and targets $`b_Z,b_X\in\mathbb F_2^r`$. A fresh uniform $W$ is revealed after $A$, before any further prover action. There can be arbitrary verification and interaction thereafter. On the encoding of each $|z_W\rangle$ with $`L_Wz=b_W`$, an honest continuation passes this branch with probability at least $1-\delta$. The continuation is a channel on the prover's share with the public inputs and interaction. In fact a mean guarantee over these $z$ suffices. The verifier need not reveal the test matrices to the prover during readout. The bound on cheating even permits unlimited further checking resources. The universal requirement is that the same $V$ works across this family. Public instances may be known from the start as long as that requirement holds.

These hypotheses model testing a function on a logical measurement of an arbitrary witness. In particular, honest **branch** correctness is important, including on inputs that would fail a different branch. It does not follow from decision completeness alone.

Let $P_W$ project onto the span of the passing $W$-basis vectors. The ideal rejection Hamiltonian is

```math
                       H=I-(P_Z+P_X)/2 .
```

Its minimum eigenvalue is $(1-2^{-r/2})/2$. Indeed, in the $Z$ basis $P_X$ is the signed average of translations by $L_X^T a$, with signs $(-1)^{a\cdot b_X}$. All nonidentity translations take the passing $Z$ coset off itself. Thus $`P_ZP_XP_Z=P_Z/R`$. For two nonzero projections $P,Q$, $`\|P+Q\|=1+\|PQ\|`$ by taking the row operator from $\mathrm{ran}P\oplus\mathrm{ran}Q$ that adds its two arguments. Its Gram matrix has identity diagonal and off-diagonal norm $`\|PQ\|`$. This proves the energy claim. These are explicit polynomial-size Boolean tests, of the two-basis form used for global constraints in [§5 of the June paper](https://arxiv.org/pdf/2606.09588). No QMA-hardness for this small family is claimed.

**Theorem 1.** Choose a uniform compatible ordered pair of matrices as above and independent uniform targets. There is a cheating strategy, starting with the **same** first marginal for all these instances, whose mean rejection probability is at most

```math
 \left(\sqrt\delta+2\sqrt\epsilon+
       \sqrt{\frac{(R-1)(2^q-1+\epsilon)}{d-1}}\right)^2. \tag{3}
```

Consequently some instance has at most this rejection. If a universal procedure must reject every such instance with probability at least $`g>(\sqrt\delta+2\sqrt\epsilon)^2`$, then

```math
  q\ \ge\ \log_2\!\left(1-\epsilon+
         \frac{d-1}{R-1}(\sqrt g-\sqrt\delta-2\sqrt\epsilon)^2\right). \tag{4}
```

Thus the cost is at least $k-r-O(1)$ for fixed positive slack. The distribution of tests used to derive this bound is independent of the encoding. One can average also over public encoding coins drawn independently, with the same error bounds for each choice. The bad test can be fixed before those coins are drawn.

### 2.1. Complementary readout limits the verifier's information

Fix the test basis, say $Z$, and use the $X$ readout. Put $`u_x=V|x_X\rangle`$, $`v_z=V|z_Z\rangle`$. Define

```math
 \widehat u_x=\sqrt{E_x}u_x,\qquad
 \widehat v_z=d^{-1/2}\sum_x(-1)^{x\cdot z}\widehat u_x,\qquad
 D_z=\mathrm{Tr}_B|\widehat v_z\rangle\langle\widehat v_z|,\quad
 \tau=d^{-1}\sum_z D_z .
```

Here $E_x$ is the effect on $AB$ of the honest $X$ readout. By orthogonality of the Walsh transform and $(1-\sqrt a)^2\le 1-a$ on $[0,1]$,

```math
 d^{-1}\sum_z\|v_z-\widehat v_z\|^2
 =d^{-1}\sum_x\|u_x-\widehat u_x\|^2\le\epsilon,\qquad
 1-\epsilon\le\mathrm{Tr}\tau\le 1. \tag{5}
```

There is a **single** positive matrix $S$ such that

```math
                D_z\preceq S\quad\text{for all }z,\qquad
                \mathrm{Tr} S\le 2^q . \tag{6}
```

To see this, by (2) write $`\widehat u_x=(I\otimes\sqrt{M_x})\eta_x`$ with $`\|\eta_x\|^2\le 2^q`$. Indeed multiply $\sqrt{E_x}$ on the left by the support inverse of $I\otimes\sqrt{M_x}$ and use (2) to bound the squared operator norm. The range inclusion also follows from (2). For $a\in A$, the row of operators $`[(-1)^{x\cdot z}\sqrt{M_x}]_x`$ is a contraction since its product with its adjoint is $I$. Thus

```math
 \langle a|D_z|a\rangle\le d^{-1}\sum_x\|(\langle a|\otimes I)\eta_x\|^2 .
```

The right side defines the desired $S$. This argument uses the whole readout word, even though the subsequent test may ask for just one bit.

### 2.2. Averaging over affine constraints

For a uniform full-rank $L$ and uniform $b$, set

```math
 D_{L,b}=(R/d)\sum_{Lz=b}D_z,\quad
 Q_\tau(Y)=\mathrm{Tr}(\tau^{-1/2}Y\tau^{-1/2}Y)
```

for Hermitian $Y$ supported on $\tau$. All inverses act on the support. Each matrix marginal of the compatible pair is uniform, since for every full-rank $L$ the number of right inverses is exactly $2^{(k-r)r}$. A distinct pair $z,z'$ has equal images with probability $(d/R-1)/(d-1)$, by symmetry of nonzero differences. Expanding the quadratic form with $\mathbb E D_{L,b}=\tau$ gives

```math
 \mathbb E Q_\tau(D_{L,b}-\tau)
  =\frac{R-1}{d-1}\left(d^{-1}\sum_z Q_\tau(D_z)-\mathrm{Tr}\tau\right)
  \le\frac{R-1}{d-1}(2^q-1+\epsilon). \tag{7}
```

For the inequality replace the last $D_z$ in each trace by $S$ from (6), then average the first $D_z$ to $\tau$. This bounds the average by the trace of $S$ on the support.

For clarity, we prove the matrix estimate needed to use (7). If $D\succeq0$ is supported on $\tau$, then

```math
             \|\sqrt D-\sqrt\tau\|_2^2\le Q_\tau(D-\tau) , \tag{8}
```

where $`\|\cdot\|_2`$ on matrices denotes the Hilbert–Schmidt norm. Write $Y=D-\tau$, $T_s=\tau+sY$, $`0\le s<1`$, on the support of $\tau$. Differentiate $`(\sqrt{T_s})^2=T_s`$. In the instantaneous eigenbasis of $T_s$ the derivative of the square root has entries $`Y_{ij}/(\sqrt{\lambda_i}+\sqrt{\lambda_j})`$. This also follows by implicit differentiation since the indicated linear map is invertible. Its squared norm is at most $`Q_{T_s}(Y)/4`$. From $T_s\succeq(1-s)\tau$ we have $T_s^{-1/2}\preceq(1-s)^{-1/2}\tau^{-1/2}$, by integrating the order-reversing resolvent using $`a^{-1/2}=\pi^{-1}\int_0^\infty t^{-1/2}(a+t)^{-1}\,dt`$. Increasing either positive weight $C,D'$ in $\mathrm{Tr}(C Y D' Y)$ can only increase the trace. Thus the derivative norm is at most $\sqrt{Q_\tau(Y)}/(2\sqrt{1-s})$. Integration to $1$ and continuity prove (8). Zero support is trivial.

### 2.3. Turning closeness into a single cheating commitment

For positive matrices let $h(\rho,\sigma)$ be the minimum Euclidean distance of purifications on a common sufficiently large ancillary space, without normalizing subnormalized matrices. A canonical purification is the vectorized square root, whose first marginal is the given matrix. Any two purifications of the same matrix differ by an ancillary unitary after padding, by Schmidt decomposition. Consequently either endpoint can be fixed in taking the minimum, the triangle inequality holds by aligning the middle purifications, and $`h(\rho,\sigma)\le\|\sqrt\rho-\sqrt\sigma\|_2`$.

Let $`\rho_z=\mathrm{Tr}_B|v_z\rangle\langle v_z|`$, $`\omega=d^{-1}\sum_z\rho_z`$ and $`\rho_{L,b}=(R/d)\sum_{Lz=b}\rho_z`$. The state $\omega=\mathrm{Tr}_B(VV^\dagger/d)$ is independent of the basis. Purify each average by keeping an orthogonal label $z$ on the prover side. Equation (5) then gives

```math
 h(\omega,\tau)^2\le\epsilon,\qquad
 \mathbb E h(\rho_{L,b},D_{L,b})^2\le\epsilon .
```

Combine (7), (8) and the triangle inequality in root mean square to obtain

```math
 \left(\mathbb E h(\omega,\rho_{L,b})^2\right)^{1/2}
 \le 2\sqrt{\epsilon}+
       \sqrt{(R-1)(2^q-1+\epsilon)/(d-1)}. \tag{9}
```

The same proof uses the $Z$ readout for an $X$ test.

The adversary sends the verifier half of a purification of $\omega$, retaining the entire purifying system. When $W$ is revealed it applies a local unitary aligning this purification to the honest labeled purification of $`\rho_{L_W,b_W}`$ as well as possible. It runs the corresponding honest continuation, ignoring the extra label. On the target purification the rejection probability is at most $\delta$, since tracing out the label gives the honest mixture. For the actual purification the **square root** of rejection is at most $`\sqrt\delta+h(\omega,\rho_{L_W,b_W})`$ by applying the contraction given by the square root of the rejection effect. This argument concerns the entire continuation, including any later proof of proximity. It works even if the verifier acts privately on $A$ before revealing the independently chosen basis, since those operations commute with the aligning unitary. Taking root mean squares proves (3). In particular, closeness is used only on the verifier's marginal. The adversary never needs to learn the verifier's private measurements.

**Tradeoff with returned systems.** If honest readout also receives $u$ quantum wires from the verifier, replace $q$ in (3)–(4) by $q+2u$. For this readout analysis only, have the honest prover send $u$ extra EPR halves and teleport each outgoing wire. The verifier touches at most $u$ additional source wires and $u$ EPR halves. Bell measurement followed by the two classical outcomes and a Pauli correction implements the identity even on entangled inputs, by expansion in the Bell basis. This is a simulation of an honest POVM, with the EPR preparation internal to the fixed honest strategy. Soundness of teleportation with maliciously supplied pairs is never assumed. The actual cheating continuation uses the original protocol. In particular for $r=1$ a reusable extractor with polylogarithmic queries needs $\Omega(k)$ outgoing qubits under these hypotheses.

### 2.4. Sharpness in rank

Here is an upper bound for exactly this family, with public encoding coins independent of the tests. Set $m=k-r+1$. Choose a uniformly random ordered basis of the binary space of $Z$ parity vectors. Let $S_0$ be the span of the first $m$ vectors and $K$ the span of the rest. Apply the reversible binary coordinate change whose rows are those vectors, send the first $m$ logical qubits to the verifier, keep the others. Thus the accessible $Z$ parities are $S_0$ and the accessible $X$ parities are $K^\perp$, by the inverse-transpose rule (apply the coordinate change to the Walsh sum). The verifier measures its $m$ positions in the selected basis and tells the prover the results. The honest prover measures its remaining positions and inverts the corresponding basis change to obtain the full word. This is exact on every input. The verifier directly tests all implied equations whose parity vectors are accessible. Honest passing inputs incur no rejection.

Let $U$ and $J$ be the row spaces of $L_Z$ and $L_X$. For each $S_0$, select a nonzero $a\in U\cap S_0$, which exists by dimension. Since $`L_ZL_X^T=I_r`$, $a\notin J^\perp$. An accessible $X$ equation anticommutes with $a$ unless $a\in (J\cap K^\perp)^\perp=J^\perp+K$. For a uniform complement $K$ of $S_0$, each vector outside $S_0$ lies in $K$ with probability $2^{-m}$, by the graph description of complements as linear maps into $S_0$. No nonzero vector of $S_0$ lies in $K$. The union bound on $a+J^\perp$ therefore gives failure probability at most $2^{k-r-m}=1/2$. When the pair exists its two signed Pauli observables anticommute and square to $I$, so the sum has norm $\sqrt2$. The conditional rejection averaged over $W$ is at least $(1-1/\sqrt2)/2$ for every initial state, including one chosen after seeing the coins. The overall gap is at least $(1-1/\sqrt2)/4$. Sampling a basis by rejection from random square matrices succeeds with probability $\prod_{i=1}^k(1-2^{-i})\ge 1/4$ per try (bound the tail after the first factor by $1-\sum_{i\ge2}2^{-i}$). A fixed polynomial cutoff with identity fallback costs an exponentially small change in the gap. Gaussian elimination and reversible linear maps are efficient.

This upper bound enforces the required branch completeness and a constant rejection on the incompatible tests. It makes no claim of binding every bit of a dishonest report. Equations (3)–(4) and this construction locate the threshold at $k-r+O(1)$ for that task. At $r=1$, reading all $k$ qubits also directly implements a binding measurement.

## 3. Variants of the measurement interface

### 3.0. Restricting both tests to a single coordinate

Under the hypotheses of §2, suppose instead that checks are required only for $`L_Z=L_X=e_i^T`$ (each standard coordinate $i$) and all pairs of target bits. The honest readout requirement is unchanged. Write $C=2^q$. For each positive integer $\ell$ there is such an instance with cheating rejection at most

```math
 \left(\sqrt\delta+2\sqrt\epsilon+
      \left[\frac{C(2\ell-1)!!}{k^\ell}\right]^{1/(4\ell)}\right)^2. \tag{10}
```

In particular $\ell=q+1$ makes the last term at most $(4(q+1)/k)^{1/4}$. Fixed positive slack again requires $\Omega(k)$ queries. This avoids any need for long parity predicates in the obstruction.

To prove it, keep (5) and (6). For each $i$, set $`Y_i=d^{-1}\sum_z(-1)^{z_i}D_z`$ and let $H_i$ be its Hermitian sign, with operator norm at most one. Put $`F(z)=\sum_i(-1)^{z_i} H_i`$. Then

```math
  \left(\sum_i\|Y_i\|_1\right)^{2\ell}
  =\left(\mathbb E_z\mathrm{Tr} F(z)D_z\right)^{2\ell}
  \le\mathbb E_z\mathrm{Tr} F(z)^{2\ell}D_z
  \le C(2\ell-1)!!\,k^\ell .
```

The first inequality is scalar Jensen applied to the eigenvalues of each $F(z)$ weighted by $D_z/d$, padding missing probability by zero. For the last, use $D_z\preceq S$ against the positive even power. Only words in which every index occurs evenly survive the sign average. Each has operator norm at most one. Pairing positions and labeling pairs overcounts such words by a total of at most $(2\ell-1)!! k^\ell$ terms. No commutation is needed.

For positive $D,\tau$ one has $`\|\sqrt D-\sqrt\tau\|_2^2\le\|D-\tau\|_1`$. Indeed in an eigenbasis of $B_0=\sqrt D-\sqrt\tau$, with eigenvalues $s_j$, the diagonal of $`D-\tau=\sqrt D B_0+B_0\sqrt\tau`$ is $`s_j(\sqrt D+\sqrt\tau)_{jj}`$. Its absolute sum is at least $`\sum_j s_j^2`$ and at most the trace norm. Here $`D_{e_i^T,b}-\tau=(-1)^b Y_i`$. Use the last two estimates instead of (7)–(8) in the purification argument, averaging over uniform $i$ and targets. This proves (10).

A simpler limiting case concerns a pure code block at the verifier with the prover's initial memory independent of the input. If all subsets of size at most $q$ have identical reduced states across codewords, then every classical path in a fixed readout has the same probability on every codeword. Indeed its effect sees only the fixed subset for that path and the independent memory. The best full-word success for uniform basis labels is then $1/d$. A code detecting all errors of weight at most $q$ has this marginal property because every operator on such a subset compresses to a scalar on the code. Theorems (3) and (10) additionally allow arbitrary quantum splitting of the logical input.

### 3.1. Even a single requested bit can suffice for the obstruction

We now drop full-word readout, allow the honest readout bit to be at **either** party, and allow the encoding to depend partly on the instance. Use just the rank-one tests, writing their parity vectors as $`h_Z,h_X`$ with $`h_Z\cdot h_X=1`$. Keep branch correctness from §2. For each public instance select one of at most $J$ fixed encoding isometries. Think of this as allowing $\log_2 J$ bits of instance dependence in the encoding. All operations after commitment may depend on the full instance.

Suppose in each basis $W$, on an encoding of $|x_W\rangle$, a fixed honest interaction for that instance can produce the bit $h_W\cdot x$ with error at most $\epsilon$ averaged over uniform $x$. For example, an honest answer to the actual parity predicate, correct also on failing inputs, gives this bit by removing the known target. No access to the other parities is required of the selected procedure. Let $m$ bound the size of $A$, and let $s\le m$ bound the number of distinct wires of $A$ touched during such a readout. Later proofs can be arbitrarily long. Set

```math
                      D=\sum_{i=0}^s 3^i {m\choose i}.
```

**Theorem 1b.** Some incompatible test has a cheating strategy with rejection at most

```math
 \left(\sqrt\delta+2(1+\sqrt 2)\sqrt\epsilon+
                    \frac{J\sqrt{Dd}}{d-1}\right)^2. \tag{12}
```

Consequently, for a constant gap with fixed positive slack over the error term,

```math
             s\log_2(3em/s)+2\log_2 J\ \ge\ k-O(1) \tag{13}
```

with the first term interpreted as zero at $s=0$. For polynomial $m$ in $k$ and $J=2^{o(k)}$ this excludes polylogarithmic queries. For $m=O(k)$ it gives $\Omega(k)$, and for $`m=k\,\mathrm{polylog}(k)`$ it gives $\Omega(k/\log\log k)$. In (13) we used $D\le(3em/s)^s$, obtained by weighting the binomial sum with $(s/(3m))^i$ and bounding $(1+s/m)^m\le e^s$.

**Proof.** Use the uniform distribution of compatible rank-one instances. Fix a most frequent encoding and condition on its set of instances $\mathcal C$, of probability $p\ge 1/J$. For a test in basis $Z$ use the $X$ readouts of instances in $\mathcal C$. Every $X$ parity vector $h$ has conditional probability $w_h\le 1/((d-1)p)$ since the unconditional marginal is uniform over nonzero vectors. Let $F_h$ be the conditional mean, given $h$, of the observable that returns the sign of the honest bit. It is the difference of the two POVM effects on $AB$, a Hermitian contraction. Put $F_h=0$ for absent labels.

A path of the readout touches at most $s$ positions of $A$, and its effect acts as identity outside those positions on $A$. To see this, fix the classical transcript and pull the final effect back through the verifier and prover circuits. No operation on that path involved the untouched positions. Thus the Pauli expansion of $F_h$ on $A$ uses at most the $D$ strings of weight at most $s$, with arbitrary operator coefficients on $B$. This argument also works for returned initial wires if all such wires are counted in $s$.

With $u_x$ as in §2.1 define the Hermitian contractions

```math
       G_x=\sum_h w_h(-1)^{h\cdot x} F_h,\qquad \widehat u_x=G_x u_x .
```

These are mathematical linear combinations, with no coherent execution of a classical interaction assumed. Readout correctness yields $`d^{-1}\sum_x\langle u_x|G_x|u_x\rangle\ge 1-2\epsilon`$. Since $`(I-G_x)^2\preceq 2(I-G_x)`$, the mean squared approximation error is at most $4\epsilon$. Walsh orthogonality gives

```math
        \sum_x G_x^2=d\sum_h w_h^2 F_h^2\preceq \lambda I,
                 \qquad \lambda=\frac{d}{(d-1)p}.
```

Write $`G_x=\sum_P P\otimes B_{x,P}`$ using the indicated Pauli strings. Orthogonality under normalized trace and Cauchy–Schwarz on the sum of at most $D$ vectors give

```math
  N_x=2^{-m}\mathrm{Tr}_A G_x^2
       =\sum_P B_{x,P}^\dagger B_{x,P},\qquad
  G_x^2\preceq D I_A\otimes N_x,\qquad \sum_x N_x\preceq\lambda I_B.
```

Pad $A$ to $m$ wires if necessary. Use the proof of (6) with $G_x$ in place of $\sqrt{E_x}$ and $N_x/\lambda$ in place of $M_x$. The row is still a contraction, and the common bound now has $\mathrm{Tr} S\le D\lambda$. This explains why mere ability to answer separate parity questions is useful.

For these fixed smoothed matrices the unconditional mean of $`Q_\tau(D_{L,b}-\tau)`$ over rank-one tests is at most $D\lambda/(d-1)$ by (7), dropping the subtracted trace. Conditioning on $\mathcal C$ increases this upper bound by at most $1/p$. The unconditional purification error between $\omega$ and $\tau$ is at most $2\sqrt\epsilon$. For **each** half-size coset the analogous error is at most $2\sqrt{2\epsilon}$ because the average squared vector error on half the inputs is at most twice the global average. Thus (8) and the same purification strategy give (12), since $\sqrt{D\lambda/((d-1)p)}\le J\sqrt{Dd}/(d-1)$. The other basis uses the same set $\mathcal C$. This proves the theorem.

The selection argument above is for a deterministic public selector. For independent public encoding coins and a selector fixed given the coins, the analogous asymptotic lower bound also holds under uniform conditional error guarantees. In fact, for **each** cell of mass $p_i$ the same root mean square rejection estimate holds with last term $a/p_i$, where $a=\sqrt{Dd}/(d-1)$. Truncate the rejection norm at one. Writing $b=\sqrt\delta+2(1+\sqrt 2)\sqrt\epsilon$, the overall root mean square is at most

```math
          b+\left(\sum_i p_i\min(1,a/p_i)^2\right)^{1/2}
          \le b+\sqrt{Ja},
```

omitting empty cells. This holds also after averaging the squared rejection norms over coins, giving (13) for fixed positive slack.

### 3.2. Fixed encoding with no readout assumption at all

Here is a different obstruction. Even if an honest interaction never produces a decoded outcome or an answer bit, a fixed commitment cannot support all these branch checks with few accesses to the initial message. We now bound the cost of the **entire check on the initial message**. Later messages may be accessed without limit.

**Theorem 1c.** Fix a single encoding $V$ and the rank-one family of §2. Assume only items 1 and 3 there. The honest continuation can depend arbitrarily on the instance and the basis. It is fixed across the inputs to that branch. Suppose $m$ is the number of wires of $A$ and $s$ bounds the number of distinct wires of $A$ touched on a path. Pad to $m\ge1$. If

```math
       \delta=o(1),\qquad s\log(3em/\max(1,s))=o(k),
```

then the mean optimal cheating rejection over the uniform compatible instances tends to zero. In particular a constant uniform gap requires $s\log(3em/\max(1,s))=\Omega(k)$ for vanishing branch error. This holds also for independent public encoding coins with uniform bounds.

We give finite estimates. The proof splits according to how much of a random basis label the first register can identify. If it identifies little in both bases, the purification attack works directly. Otherwise we isolate a part where it can identify a label. A local check approximately preserves this part, even if the prover holds the rest of an arbitrary entangled encoding.

For each basis take $`u_z=V|z_W\rangle`$, $`\rho_z=\mathrm{Tr}_B|u_z\rangle\langle u_z|`$ and $`\omega=d^{-1}\sum_z\rho_z`$. Consider the positive operators

```math
          R_z=\omega^{-1/2}\rho_z\omega^{-1/2}/d,\qquad
          p_W=d^{-1}\sum_z\mathrm{Tr} R_z\rho_z .
```

They sum to the support projection of $\omega$ and can be completed to a measurement. Fix $`0<\eta<1`$. If both $p_W\le\eta$, use (7) with the actual $\rho_z$ and $\tau=\omega$. Its equality gives mean quadratic error $(dp_W-1)/(d-1)$ for a random parity coset. Thus (8) and §2.3 give mean cheating rejection at most

```math
                    (\sqrt\delta+\sqrt{d\eta/(d-1)})^2. \tag{14}
```

Otherwise suppose $`p_Z>\eta`$, exchanging the basis names if necessary. Henceforth $`u_z,\rho_z,R_z`$ refer to $Z$. We need an operator on $A$ that favors label $z$ yet almost commutes with every possible branch effect. Use natural logarithms in this construction. Put

```math
 w=\frac{\max(1,s)}{3m},\quad C=(1+3w)^m,\quad
 \lambda=d^{-1/2},\quad L=\ln(1+C/\lambda),\quad
 a=\frac{\ln(1+1/\lambda)}{L},\quad
 \Lambda=D w^{-s/2},
```

where $D=\sum_{i=0}^s3^i{m\choose i}$. For all unsigned tensor Paulis $P$ (letters $I,X,Y,Z$) let $|P|$ count nonidentity letters. Set

```math
 T_z=\sum_P w^{|P|}P R_z P,\qquad
 F_z=L^{-1}\ln(I+T_z/\lambda).
```

These are filters for constructing a cheating state, with no efficiency restriction. We have $`\sum_z T_z\preceq C I`$, $0\preceq F_z\preceq I$, and

```math
             F_z\succeq a R_z,\qquad
             \sum_z F_z^2\preceq \frac{C}{\lambda L}I. \tag{15}
```

Indeed $`T_z\succeq R_z`$. The log is operator monotone by integrating $(1+t)^{-1}I-(X+tI)^{-1}$ for positive definite $X$ over $t\ge0$ to obtain $\ln X$. The scalar log lies above the chord between eigenvalues 0 and 1 of the argument $R_z$ in $\ln(1+R_z/\lambda)$. For the second inequality use $`F_z^2\preceq F_z\preceq T_z/(\lambda L)`$.

**Commutator estimate.** Tensor operators on $A$ with $I_B$ implicitly. For every Hermitian contraction $M$ of Pauli degree at most $s$ on $A$, with arbitrary coefficients on $B$,

```math
        \|[F_z,M]\|\le \kappa,\qquad
        \kappa=\frac{2e\max(1,\ln\Lambda)}{L}. \tag{16}
```

Write $S=T_z+\lambda I$. For $|Q|\le s$, conjugating the sum defining $T_z$ by $Q$ permutes the Paulis up to phases, changing each weight exponent by at most $s$. Thus $Q S Q\preceq w^{-s}S$ and $`\|S^{1/2}Q S^{-1/2}\|\le w^{-s/2}`$. Each Pauli coefficient of $M$ has norm at most one, being a normalized partial trace of $(Q\otimes I)M$ (an average of diagonal blocks). Consequently $`\|S^{1/2}M S^{-1/2}\|\le\Lambda`$, and similarly with the exponents reversed by adjunction.

For completeness, $f(t)=S^t M S^{-t}$ is entire, has norm at most one on the imaginary axis and at most $\Lambda$ on the two lines $\Re t=\pm 1/2$, since imaginary powers are unitary. On the positive half-strip $0\le\Re t\le1/2$, multiply each unit-vector matrix element by $\exp(-2t\ln\Lambda+\xi(t^2-1/4))$ for $`\xi>0`$. Its modulus is at most one on the vertical edges and tends uniformly to zero at large imaginary height, since $f$ is bounded on the strip. The maximum modulus principle on rectangles followed by $\xi\downarrow0$ bounds $`\|f(t)\|`$ by $\Lambda^{2\Re t}$. Apply the same argument to $f(-t)$ on the other side. On the circle of radius $1/(2\max(1,\ln\Lambda))$ the bound is $e$. Cauchy's derivative estimate on all matrix elements gives (16) because $`f'(0)=[\ln S,M]`$.

**The cheating input.** Write $`g_z=\|F_z u_z\|^2`$. Its uniform mean $\mu$ is at least $\mu_0=(a\eta)^2$ by (15) and Cauchy–Schwarz. For an instance $H$ write $\mathbb E_+$ for the uniform mean over $`h_Z\cdot z=b_Z`$ and $`\mu_H=\mathbb E_+ g_z`$. This is a random half-coset average. By scalar Walsh orthogonality,

```math
        \mathbb E_H(\mu_H-\mu)^2
          =\frac{\mathbb E_z g_z^2-\mu^2}{d-1}\le \frac{\mu}{d-1}.
```

In fact the deviation is the nonzero Fourier coefficient indexed by $h_Z$, times $(-1)^{b_Z}$. The probability that $`\mu_H<\mu/2`$ is at most $4/((d-1)\mu_0)$. On the other instances prepare the mixed state on $AB$

```math
                  \frac{\mathbb E_+ F_z|u_z\rangle\langle u_z|F_z}{\mu_H}.
```

Send $A$, keep $B$, and follow the honest strategy of the selected branch. The first message can depend on the public instance, as is allowed in a soundness attack. This argument uses public tests, even though the earlier purification attack used a test-independent first marginal.

Let $`M_Z,M_X`$ be the rejection effects on $AB$ of the two honest continuations for this instance. They have degree at most $s$ on $A$ by the path argument of §3.1. They are positive contractions. For a branch $W$, Cauchy–Schwarz bounds the rejection on the displayed state by

```math
             \left(\mathbb E_+\|M_W F_z u_z\|^2/\mu_H\right)^{1/2}. \tag{17}
```

For $Z$, the numerator's square root is at most $\sqrt\delta+\kappa$ by (16), $`M_Z^2\preceq M_Z`$ and branch correctness.

For $X$, put $v=z+h_X$, $\sigma=(-1)^{b_X}$. The vector $`u_z+\sigma u_v`$ is twice $`V P_X|z_Z\rangle`$. Since $`\mathrm{Tr}(P_X V^\dagger M_X V P_X)\le d\delta/2`$, averaging the squared norm of $`M_X(u_z+\sigma u_v)`$ over all $z$ gives at most $2\delta$. Restriction to the passing $Z$ coset costs at most a factor two. Two applications of (16) give

```math
 \|M_X F_z u_z\|\le
       \|M_X(u_z+\sigma u_v)\|+\|F_z u_v\|+2\kappa .
```

Under the joint average over $H$ and the passing $z$, the pair $(z,v)$ is uniform over ordered distinct labels. Indeed the uniform $b_Z$ makes $z$ uniform independently of the parity vectors, and $h_X$ is uniform nonzero. Therefore $`\mathbb E_H\mathbb E_+\|F_z u_v\|^2\le C/(\lambda L(d-1))`$ by (15). Combining the two branches of (17), allowing rejection one on the exceptional instances, gives mean rejection at most

```math
 \frac{4}{(d-1)\mu_0}+
 \sqrt{\frac{2}{\mu_0}}\left(2\sqrt\delta+2\kappa+
                     \sqrt{\frac{C}{\lambda L(d-1)}}\right). \tag{18}
```

Under the size hypothesis $\ln C=o(k)$, $\ln\Lambda=o(k)$, $L\sim(k/2)\ln 2$ and $a\to1$. Hence for any fixed $`\eta>0`$ (18) tends to zero, while the limsup in (14) is at most $\eta$. Let $\eta$ decrease to zero. The estimates hold uniformly for each public choice of encoding, so averaging gives the coins claim. This proves Theorem 1c.

For an explicit rate put $`b_* = 1+s\ln(3em/\max(1,s))`$ and $`t_*=\sqrt\delta+b_*/k`$. In the vanishing-error regime of the theorem, choose $`\eta=\sqrt{t_*}`$. Then $`\kappa=O(b_*/k)`$, $\mu_0$ is of order $`t_*\ge 1/k`$, and the terms in (18) containing $1/(d-1)$ are exponentially small even after division by $\mu_0$. Together (14) and (18) give mean rejection $`O(\delta^{1/4}+\sqrt{b_*/k})`$.

**Why the restriction matters.** If the encoding can depend freely on the pair of parities, choose a binary basis whose first row is $h_Z$ and whose other rows span $h_X^\perp$. This is a basis because $`h_Z\cdot h_X=1`$. The first row of the inverse transpose is then $h_X$. Apply this change of coordinates before sending the state. Measuring just the first qubit in the announced basis implements the corresponding parity test, and the anticommuting pair guarantees the ideal constant rejection gap on every state. This bypasses Theorem 1c for this simple family. Theorem 1c also uses branch correctness on the full passing subspaces. A QMA decision protocol can dispense with that interface.

## 4. Black-box verification without the reusable-encoding hypothesis

This section starts over with arbitrary single-prover protocols. The verifier knows $n$ and has controlled access either to $I$ or to $R_\psi=I-2|\psi\rangle\langle\psi|$ on $N=2^n$ dimensions, for an unknown unit vector $\psi$. The prover may know $\psi$. The QMA verification with an $n$-qubit witness is a single controlled call and an eigenvalue-sign measurement. We count **external calls** $T$ separately from **proof accesses** $q$.

This uses the marked-state problem of [Aaronson and Kuperberg, *Quantum Versus Classical Proofs and Advice*](https://arxiv.org/abs/quant-ph/0604056). [Barhoush, *Quantum State Search with Classical Interactive Advice*](https://arxiv.org/abs/2610.25657) considers arbitrary classical interaction and bounds the effect of the total classical advice length. Here proof replies can be quantum and remain available as long oracles. The key parameter below is the number of wires accessed. For purely classical advice the exponential dependence on $q$ below can be much weaker than bounds specific to classical advice.

**Theorem 2.** Suppose completeness on each marked oracle exceeds soundness on the identity by $`g>0`$. Then

```math
                         g\le 2T\sqrt{2^q/N}. \tag{11}
```

It suffices to have completeness averaged over an ensemble with $\mathbb E|\psi\rangle\langle\psi|=I/N$. No efficiency assumption on the prover or its initial message is needed.

**Proof.** For each $\psi$, freeze that yes-prover strategy, including all its internal knowledge, and run it against a verifier using the identity. It is an allowed no-prover strategy. In this reference run let $p_j(\psi)$ be the probability of projecting the verifier's $j$-th query onto the active control and state $\psi$ just before the call. Pad unused calls by a disabled control. In the mixed simulation of the identity run the verifier's state is independent of $\psi$. Applying (1) to the projection gives

```math
                        \mathbb E_\psi p_j(\psi)\le 2^q/N .
```

Replacing just this call by a controlled reflection changes trace distance by at most $2\sqrt{p_j(\psi)}$ on the full state, as seen by purifying and taking the Euclidean norm of the difference. Here trace distance is half the trace norm. Use hybrids with the first $j$ calls identity and the remaining calls marked, so the state before the changed call is the reference state. The remaining joint channels cannot increase the distinguishing advantage, since any final effect pulls back to an effect. Sum, average and apply Cauchy–Schwarz. This proves (11). In particular polynomial $T$ and constant $g$ force $q\ge n-O(\log n)$.

**Classical oracle consequence.** Take $\psi$ to be a uniformly random computational basis vector. The same proof applies to a classical bit oracle for a set of size zero or one, queried coherently. The bit flip differs from identity only at the marked address and has difference norm at most two there. In a larger oracle use the projection onto the active length and address. There is a single classical oracle $O$ such that the tally language

```math
        \{1^n:\ \exists y\in\{0,1\}^n,\ O(y)=1\}
```

is in $\mathrm{NP}^O$ and has no uniform relativized protocol of the requested kind. Enumerate clocked polynomial-time verifiers with explicit polylogarithmic query caps and rational completeness/soundness thresholds separated by a positive gap. For each take a fresh length larger than all previously fixed lengths, large enough to violate (11) for its clock and thresholds. Set all other fresh lengths accessible within the clock to zero. At the chosen length one of the empty or singleton choices must defeat the verifier. Fix that choice and freeze everything through the maximum accessible length. Fill any remaining strings by zero. At each stage an unbounded cheating prover may hardwire its strategy, so future oracle choices outside the verifier's reach do not alter the optimal acceptance. Ordinary uniform bounded protocols with constant gap admit such clocks, caps and rational thresholds. This is a relativization barrier, including for classical witness languages. It does not identify a hard explicit QMA circuit.

### 4.1. Matching order in (11)

For a classical singleton the prover supplies $q\le n$ prefix bits and the verifier searches the remaining $2^{n-q}$ addresses. We give the stronger matching order for **every quantum target**. Set $\beta=2^{q-n}$ for $0\le q\le n$. The verifier uses $O(\beta^{-1/2})$ calls and touches $q$ qubits, with perfect soundness and constant completeness. When $1/\beta$ is polynomial the honest strategy runs in quantum polynomial time given polynomially many copies of $\psi$ as a suitable witness.

The verifier chooses a random real unitary $U$ consisting of independent random binary coefficients for all phase monomials of degree at most two (including the constant), followed by the normalized Walsh transform. In other words the diagonal signs are $(-1)^{f(x)}$ for a uniform multilinear quadratic-or-lower polynomial $f$. Send the coefficients classically. Let $\Pi_0$ select the subspace fixing the first $n-q$ bits to zero, $\Pi=U^\dagger\Pi_0 U$, and $p=\langle\psi|\Pi|\psi\rangle$.

The signs are four-wise independent. For up to four distinct points and one designated point, there is a polynomial of degree at most two equal to one there and zero at the others. Translate the designated point to the origin. A linear functional can take value one on two distinct nonzero differences since they are independent over $\mathbb F_2$. Use one plus this functional, multiplied if necessary by one plus a functional that handles the remaining difference. Thus the evaluation map is onto. For each transformed amplitude its second moment is $1/N$ and its fourth absolute moment is at most $3/N^2$ by expanding and retaining only paired sign indices (each pairing contributes at most $`(\sum_x|\psi_x|^2)^2/N^2`$ in absolute value). By Cauchy–Schwarz on pairs of squared amplitudes,

```math
       \mathbb E p=\beta,\qquad \mathbb E p^2\le 3\beta^2,\qquad
       \Pr[p\ge\beta/2]\ge 1/12.
```

The last inequality follows by bounding the contribution below threshold by $\beta/2$ and applying Cauchy–Schwarz to the rest.

The prover applies $U$ to fresh witnesses and projects onto $\Pi_0$ until success, for at most $\lceil 2/\beta\rceil$ trials. It sends the remaining $q$ qubits, sending a default state on failure. When $p\ge\beta/2$ it succeeds with probability at least $`1-e^{-1}>1/2`$. The verifier appends the fixed zeros and inverts $U$, obtaining $\Pi|\psi\rangle/\sqrt p$ upon success. Choose with equal probabilities to test immediately or to first perform a uniform number $`j\in\{0,\ldots,M-1\}`$ of iterations, with $M$ the smallest power of two at least $2/\sqrt\beta$. Each iteration applies $R_\psi$ followed by $2\Pi-I$. The final test measures the negative eigenspace of the oracle by one controlled call with a $|+\rangle$ control measured in the $X$ basis. The identity can never pass.

For $`p>1/2`$ immediate testing suffices. Otherwise, conditional on $p\ge\beta/2$, put $\sin^2\theta=p$. In the normalized directions of $\Pi\psi$ and $(I-\Pi)\psi$, the target has coordinates $(\sin\theta,\cos\theta)$. Multiplying the two reflections rotates the starting first vector by $2\theta$ per iteration towards the second. The final success is $\sin^2((2j+1)\theta)$. Its average over $j$ equals

```math
          \tfrac12-\frac{\sin(4M\theta)}{4M\sin(2\theta)}\ge 3/8,
```

since $\sin(2\theta)=2\sqrt{p(1-p)}\ge\sqrt\beta$. Altogether completeness is at least $(1/12)(1/2)(1/2)(3/8)=1/128$. This proves the claimed order for constant gap. No amplification that would change the proof-access count is needed.

## 5. Scope and reproducibility

The first lower bounds apply to a proposed way of replacing global measurement extraction. For polynomial-size fixed encodings with vanishing branch error, polylogarithmic access to the initial message lets an unbounded prover pass some incompatible tests with probability tending to one. The proofs do not require an efficient algorithm for preparing the cheating state. The rank-one tests are public, the basis is still chosen after the initial message, and the commitment is the output of one channel on an arbitrary logical state. The proofs do not apply in general to protocols tailored to a single explicit QMA circuit, protocols with a different setup interaction, or protocols whose only honest guarantee is acceptance on a suitable yes-witness. The black-box obstruction allows those more general interactions but requires oracle access to the verification problem. The original existence question for explicit circuits is unresolved by these results.

Run the included verifier in the deliverable directory with

~~~sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1 python3 -B -S verify_all.py
~~~

It uses standard-library integer and rational arithmetic. The finite checks cover an adaptive Bell-measurement example of (2), all compatible affine test matrices and targets through three logical qubits, the complement construction, a noncommuting smoothing example, the weighted variance and square-root inequalities, even moments, the single-bit Fourier calculation, Pauli filtering and the two-reflection calculation. The logarithm intervals use the positive series for $`2\,\mathrm{arctanh}((x-1)/(x+1))`$ with an upper bound from a geometric tail. Three deliberately false controls undercount a query, discard the parity pairing condition and replace quadratic phases by linear phases. The script rejects optimized Python. These examples check the calculations in finite dimensions. The general claims rely on the proofs above.
