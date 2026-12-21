# A succinct quantum argument by comparing consecutive measurement records

**PC-14334. Alternative proof and honest-prover preparation guarantee.** Assume succinct computationally swap-binding commitments to quantum states (QSCs) in the sense of Gunn, Ju, Ma and Zhandry. For every QMA promise problem there is a plain-model argument with quantum communication, negligible completeness and soundness errors, and both total communication and verifier quantum work bounded by

```math
                    \mathrm{poly}(\lambda)\mathrm{polylog}(n+2).
```

Here $`n`$ is the input length, $`\lambda`$ is the security parameter, classical verifier computation is polynomial in $`n+\lambda`$, and soundness is against polynomial-size quantum strategies on instances of any polynomially bounded length in $`\lambda`$, as usual for computational soundness. We use the nonuniform model with polynomial-size quantum advice for both binding and soundness. The honest prover is polynomial time given polynomially many copies of a good witness for the original QMA verifier. In particular the decision version for BQP needs no witness. There is no claim of blindness, classical verification, or a polylogarithmic bound on classical preprocessing.

The question is [Sun–Vidick, TCC, DOI 10.1007/978-3-032-12296-4_14](https://doi.org/10.1007/978-3-032-12296-4_14), numbered 1.10 in the [full version](https://arxiv.org/abs/2601.12874). The information-theoretic starting point here is their later [interactive PCP construction, §§2, 5, 8–10](https://arxiv.org/abs/2606.09588). We use their idea of returning small blocks of a quantum locally testable code and replacing them with reported measurement results.

The problem with a direct appeal to the [GJMZ quantum Kilian theorem](https://arxiv.org/abs/2210.05138) is that an earlier commitment may later go back to the prover. Even an excellent extraction of the initial proof need not preserve the prover's ability to continue. Following the same strategy as [#2856](https://github.com/OpenRSI-Foundation/physics-commons/issues/2856), we assign a numerical score to each checkpoint using an efficient, destructive readout experiment. To compare consecutive scores, we extract **only the roots held in common**, with a small signed comparison incorporated in the objective of the rewinding procedure. The readouts use only operations gated on valid openings. This lets the swap-binding reduction implement the comparison itself. Each comparison starts afresh from an actual protocol prefix. There is no recursion through the rounds.

## Comparison with accepted Physics Commons issue #2856

**Shared result and protocol.** Bo Chen’s [accepted solution #2856](https://github.com/OpenRSI-Foundation/physics-commons/issues/2856) already establishes the plain-model QMA argument and its delegation application under the same succinct swap-binding assumption, with the same asymptotic communication and verifier quantum work. Both allow auxiliary quantum input under matching security conventions. Neither requires a random oracle, a separate hash assumption, one-way functions or the quantum PCP conjecture. We claim no improvement in these assumptions or costs.

The [earlier protocol](https://github.com/bochencs/pc14334-succinct-qma-argument-swap-binding-qsc/blob/c5fb3028702dd9ab6ae0a174bec0e67d028a2e48/PROOF.md?plain=1#L56-L64) and §2 below commit to CSS blocks before the basis choice, return one root per transition for replacement by a measurement-report root, and open only for a terminal point, row or final classical proximity test. The [earlier soundness proof](https://github.com/bochencs/pc14334-succinct-qma-argument-swap-binding-qsc/blob/c5fb3028702dd9ab6ae0a174bec0e67d028a2e48/PROOF.md?plain=1#L171-L214) already compares neighboring cuts by protecting only unchanged trees. It compares a complemented earlier readout and a later readout against common data, then telescopes the bounds. We use the same strategy, including validity-gated oracle swap binding and a fresh argument from each actual prefix. The incremental contributions concern **honest preparation and the proof of extraction**.

* **Prover input (§1).** [Chen’s theorem and §1](https://github.com/bochencs/pc14334-succinct-qma-argument-swap-binding-qsc/blob/c5fb3028702dd9ab6ae0a174bec0e67d028a2e48/PROOF.md?plain=1#L3-L23) assume the prover receives copies of an exact common-kernel witness for the reduced relation. This gives perfect completeness in the ideal circuit model. We start with copies of a good witness for the original bounded-error verifier and construct the state used by the protocol. For a BQP decision circuit this construction requires no supplied witness. We allow negligible completeness error.
* **Effect-based repair (§§3 and 5).** [Chen’s §3](https://github.com/bochencs/pc14334-succinct-qma-argument-swap-binding-qsc/blob/c5fb3028702dd9ab6ae0a174bec0e67d028a2e48/PROOF.md?plain=1#L66-L76) uses binary projective tests. His [readout and workspace analysis](https://github.com/bochencs/pc14334-succinct-qma-argument-swap-binding-qsc/blob/c5fb3028702dd9ab6ae0a174bec0e67d028a2e48/PROOF.md?plain=1#L127-L158) use a private bit guess and a separate zero-workspace test for the additional experiments. Here the score is an arbitrary efficient binary experiment’s effect on the persistent state. An independently sampled projective measurement may have up to three outcomes. This lets us preserve point validity while directly recording invalid, valid zero or valid one. The evaluator gets fresh work on each invocation.
* **One extraction per iteration (§4).** [Chen’s §4](https://github.com/bochencs/pc14334-succinct-qma-argument-swap-binding-qsc/blob/c5fb3028702dd9ab6ae0a174bec0e67d028a2e48/PROOF.md?plain=1#L91-L125) archives every newly reached node on a direct win and compares node-indexed hybrids over the run. Here each success with a missing protected leaf adds just the first missing node on one such path. We compare skipping and performing that swap through the current repair and one score evaluation. The comparison ends before another archive update. For paths missing the challenged node, [Chen’s oracle program](https://github.com/bochencs/pc14334-succinct-qma-argument-swap-binding-qsc/blob/c5fb3028702dd9ab6ae0a174bec0e67d028a2e48/PROOF.md?plain=1#L107-L119) already selects the identity and the [accompanying audit](https://github.com/bochencs/pc14334-succinct-qma-argument-swap-binding-qsc/blob/c5fb3028702dd9ab6ae0a174bec0e67d028a2e48/AUDIT_REPORT.md?plain=1#L38-L40) describes bypassing the node. We spell out the complementary operation outside the oracle that still executes the requested test on those paths, including on coherent superpositions of requests.

## 1. Inputs from prior theorems and their precise uses

We spell out the imported facts so that the argument below needs no general interactive oracle proof compiler.

### Commitments

Use [GJMZ, Definitions 4.2, 4.4 and 6.1, Theorems 5.3, 5.6 and 6.2, Claims 5.4–5.5](https://arxiv.org/abs/2210.05138). Domain extension gives an efficient public unitary

```math
             K:M A\longrightarrow C D,\qquad |M|=2s,\quad |C|=s
```

in qubit counts, with $`s,|D|=\mathrm{poly}(\lambda)`$, using zero ancillas $`A`$. A valid opening lies in the image of $`A=0`$. Write $`\Pi=K(I\otimes |0\rangle\langle0|_A)K^\dagger`$. No hiding property is needed. One-time secure quantum encryption with classical key shorter than the quantum message suffices. It follows from post-quantum OWFs and is not known to imply them. This is the Microcrypt comparison of the question. We claim no unconditional strict separation.

Here is the consequence of oracle swap binding used below. On a valid $`CD`$ provided by a circuit with arbitrary side information, a challenger keeps $`C`$ and returns $`D`$. In world zero the pair is unchanged. In world one the challenger first decodes, swaps $`M`$ into private zero storage $`L`$, and re-encodes. The circuit can repeatedly supply $`D`$ and side registers $`R`$. On each call the challenger decodes $`CD`$, acts only if $`A=0`$, and re-encodes. The action is a specified efficient unitary $`O`$ on $`M,R`$ in world zero and on $`L,R`$ in world one. Both calls are identity on the invalid subspace. The two output bit probabilities differ negligibly. One fixed $`O`$ can be multiplexed by a program and controls in $`R`$, including a choice of inverses. This is exactly the use of GJMZ Theorem 6.2. The challenger is only a security experiment. There is no protocol oracle or setup.

### Two classical predicates on complementary measurements

For the instance, form polynomial-size classical predicates $`f_Z,f_X`$ on the same $`k`$ bits. Let $`P_W`$ project onto outcomes accepted by $`f_W`$ in the product $`W`$-basis, $`W\in\{Z,X\}`$. We need

```math
 \begin{array}{ll}
 {\rm YES}:& \text{one efficiently prepared state passes each test with probability }1-\mathrm{negl}(n+\lambda),\\
 {\rm NO}:& (P_Z+P_X)/2\ \preceq\ (3/4) I .
 \end{array}                                                    \tag{1}
```

Here and below one may pad the instance with $`\lambda`$ ignored symbols and use size $`N=n+\lambda+2`$.

**Preparation from the original witness.** Use the bounded-error argument of [Sun–Vidick, Theorem 5.4](https://arxiv.org/pdf/2606.09588#page=25) with the circuit and clock of [Ma–Natarajan, §§4–5](https://arxiv.org/pdf/2509.24390#page=11). Any fixed locality suffices. This choice matters because the existence of a classical many-one reduction to a satisfiable Hamiltonian alone does not provide an efficient way to prepare its witness.

Start with the verifier for the given problem and input. Amplify by running polynomially many copies coherently on separate registers and computing a majority bit reversibly (use the midpoint threshold for a general gap). On a product of good original witnesses, concentration gives negligible rejection in $`N`$. On a NO instance the acceptance effect is diagonal in a product eigenbasis of the individual acceptance effects. Each eigenvalue is a threshold probability for independent trials with individual probabilities at most the original soundness bound. This gives the same tail bound even for entangled inputs.

The prover can use an unknown complex witness directly even though the clock construction uses real gates. In the [real simulation of a gate](https://arxiv.org/pdf/quant-ph/0301040#page=2), replace $`U`$ by $`\mathrm{Re}(U)\otimes I+\mathrm{Im}(U)\otimes XZ`$ using one shared extra qubit. The prover appends $`(|0\rangle-i|1\rangle)/\sqrt{2}`$, an eigenstate of $`XZ`$ of eigenvalue $`i`$, so the original witness is acted on by $`U`$. Leave this qubit unconstrained at input. The other eigenspace runs the conjugate circuit, which has the same soundness bound, and the output measurement ignores the extra qubit. Thus even an arbitrary joint input cannot increase the NO bound. Approximate the real gates to negligible total error by [Toffoli and Hadamard gates](https://arxiv.org/pdf/quant-ph/0205115#page=2), pairing each Hadamard with one on an unused ancilla. Ma–Natarajan’s Lemmas 4.1–4.3 now give a circuit with gates alternately diagonal in $`X`$ and $`Z`$.

Write the resulting gates as $`U_1,\ldots,U_L`$ and let $`|\eta\rangle`$ be the input just described, including the prescribed ancillas. The prover prepares

```math
 \frac{1}{\sqrt{L+1}}\sum_{s=0}^{L}
   U_s\cdots U_1|\eta\rangle\otimes|\widehat{s}\rangle ,
```

where the empty prefix is identity. Pad by identities so that $`L+1`$ is a power of two while preserving the alternation. Prepare a uniform superposition of the binary times, reversibly compute each unary string $`|1^s0^{L-s}\rangle`$ and erase the binary time by subtracting the unary weight. Apply each gate controlled by its unary bit, then apply Hadamards to the even clock positions to obtain the good clock states of Ma–Natarajan §4.3. The format, propagation and input terms vanish. By §4.4 of that paper the output penalty is the amplified rejection probability (including compilation error) divided by $`L+1`$. The NO analysis needs only bounded soundness. This is the bounded-error use of the clock construction, with no need for a perfectly accepting witness.

In detail, let the rejection Hamiltonian be the average of $`m`$ projectors diagonal individually in $`Z`$ or $`X`$, with NO minimum at least $`\gamma=1/\mathrm{poly}(N)`$ and YES energy negligible. Let $`R_W`$ project onto passing *every* term of layer $`W`$. The terms in a layer commute. Then

```math
 H\preceq (I-R_Z)+(I-R_X),\qquad I-R_W\preceq mH.
```

In a NO instance $`\|R_ZR_X\|^2\le 1-\gamma`$, by restricting the first inequality and $`H\succeq\gamma I`$ to the range of $`R_X`$. Use $`t=\lceil 2/\gamma\rceil`$ copies and $`P_W=R_W^{\otimes t}`$, i.e. a single predicate checking the entire layer on all copies. The product norm is at most $`e^{-1}<1/2`$. For projections $`P,Q`$, $`\|P+Q\|\le1+\|PQ\|`$, by forming the block Gram matrix of the map $`(u,v)\mapsto Pu+Qv`$. This proves (1), with YES loss at most $`tm`$ times the base energy. There is no long term challenge.

Prepare each of the $`t`$ histories from fresh inputs, then apply the efficient CSS encoding below. Repeat with fresh inputs for every execution in §7. The product of the amplification count, $`t`$ and the repetition count is polynomial in $`N`$. Thus the only quantum input supplied to the QMA prover consists of polynomially many copies of the original witness. For **BQP decision delegation**, start with the decision circuit on the public instance and initialized ancillas. The same preparation, including any fixed extra qubit, is then entirely local to the prover. No witness for the circuit or for a reduced relation is supplied.

### CSS code and classical proximity proof

Use the CSS family of [Nguyen–Pattison, Definitions 2.2–2.4, Theorem 3.3 and §6.4.2](https://arxiv.org/abs/2411.03632), also used in [Sun–Vidick, Theorem 2.18 and Fact 2.19](https://arxiv.org/abs/2606.09588). Choose block length $`M=\mathrm{poly}(N)`$, at least $`N`$, with $`K_0\ge k`$ logical qubits, padding the logical state and ignoring the extra decoded bits. This is possible by constant rate and bounded growth. Write $`H_W`$ for checks of the $`W`$ outcomes and $`C_W=\ker H_W`$. The rate is bounded below by $`c>0`$, row and column weights by a constant $`\Delta`$, and distance is $`M/\mathrm{polylog} M`$ or better. A random row rejects $`y`$ with probability at least

```math
                       \rho\,d(y,C_W)/M,\qquad \rho\ge1/\mathrm{polylog} M. \tag{2}
```

There is a polynomial-time syndrome decoder correcting errors of weight up to $`aM`$, $`a\ge1/\mathrm{polylog} M`$, modulo the opposite checks. Indeed, set the syndrome error and the other type of data error to zero in [Nguyen–Pattison, Definition 3.2 and Theorem 3.3](https://arxiv.org/abs/2411.03632). The decoder with last parameter zero leaves stabilizer-reduced weight zero in the indicated radius. This is the only decoder guarantee used here.

Here are the precise decoding conventions. On $`C_Z`$ the logical label $`\ell_Z`$ is the quotient by $`\mathrm{row} H_X`$, and analogously for $`X`$. Choose dual bases of the two quotients for the binary dot product. Use the CSS encoding taking a computational basis string to the uniform superposition on its coset. Binary Fourier transformation then takes the logical Hadamard basis to the corresponding uniform $`X`$-cosets, by character orthogonality. Define

```math
        d_W(y)=\ell_W(y+e_W(H_Wy)),
```

where $`e_W`$ is a deterministic syndrome correction, with any linear-system solution substituted if the decoder fails to return a vector of that syndrome. For $`u\in C_W`$ and $`d(y,u)\le aM`$, $`d_W(y)=\ell_W(u)`$. Indeed, the correction plus $`y+u`$ is in the opposite row space. We evaluate $`f_W`$ on the first $`k`$ logical bits throughout.

For **any** physical state, the two distributions of $`d_W`$ obtained by measuring it in the two bases are the logical measurement distributions of one state. To see this, measure both commuting check syndromes, apply the $`X`$ correction for the $`Z`$ syndrome and the $`Z`$ correction for the $`X`$ syndrome, and decode the code space. For a fixed $`W`$, the projectors for the events $`d_W(y)=b`$ commute with all syndrome measurements. In the $`W`$ basis the opposite stabilizers translate by opposite rows, preserving both syndrome and label. Given the syndromes, the bit-flipping correction realizes the shift in the displayed formula and the phase correction does not affect outcome probabilities. This proves the assertion, including with external entanglement.

Use a classical circuit-value PCP of proximity with perfect completeness, polynomial proof length and efficient proof generation on satisfying inputs. At relative distance at least $`h`$ from all satisfying inputs, the rejection probability is at least $`1/2`$, with $`\mathrm{poly}(1/h,\log M)`$ nonadaptive queries for the polynomial-size circuits here. This follows from [Ben-Sasson et al., Robust PCPs of Proximity](https://doi.org/10.1137/S0097539705446810), in the form of [Sun–Vidick, Theorem 2.23](https://arxiv.org/abs/2606.09588). Expand the constant-query decision tree of a base test if needed, then repeat independently $`O(1/h)`$ times. We allow the randomness to grow with repetition. The circuit on input $`y`$ tests

```math
                       y\in C_W\quad\text{and}\quad f_W(\ell_W(y))=1.       \tag{3}
```

If necessary the circuit first checks the syndrome before evaluating the label.

## 2. The protocol

Choose an inverse power of two $`h\le 1/128`$ with $`1/h=\mathrm{polylog} M`$, sufficiently small that $`4h\le a,\ h\le\rho`$ and that the proximity theorem applies. Partition the $`M`$ coordinates into $`r=h^{-4}`$ nearly equal nonempty blocks. Take $`M`$ sufficiently large by constant padding. Make $`h`$ small enough that each block has size at most $`hM`$ and a random row of either matrix hits any specified block with probability at most $`h^2/2`$. Indeed at least $`K_0`$ columns of each matrix are nonzero, since every zero column gives an independent unit vector in the kernel which must be in the opposite row space by distance greater than one. There are at least $`cM/\Delta`$ rows. A block hits a fraction at most $`2\Delta^2h^4/c`$. All choices can be fixed from the family bounds. These inequalities hold eventually for a sufficiently high fixed power of $`\lceil\log_2 M\rceil`$ in $`1/h`$, rounded up to a power of two.

A block is committed as a binary tree, padding to the next power of two. Each leaf commits to a qubit padded with zeros to $`2s`$ qubits. Each internal node commits to its two child commitments. The prover keeps all $`D`$'s and sends the root $`C`$. Opening any set of coordinates supplies the $`D`$'s on the union of paths, once per node. The verifier inverts $`K`$ from the top down, rejects nonzero $`A`$'s, and uses the first payload qubit at each requested leaf. Unused payload padding is ignored. A returned root permits the honest prover to reverse the whole corresponding tree.

1. The prover sends the $`r`$ roots for a CSS encoding of the state in (1). The verifier chooses a fair $`W`$ and announces it. Checkpoint 0 is before any further prover operation (operations depending on $`W`$ can be folded into the next response).
2. On continuing from checkpoint $`i<r`$, the verifier returns exactly root $`i+1`$ of the original blocks. The prover recovers that block, measures in $`W`$, and sends a replacement tree root for its result bits in the computational basis. This gives checkpoint $`i+1`$. At checkpoint $`r`$ the prover also sends a separate tree root for a classical proximity proof for (3), prepared from all measurement results. It may send a dummy proof if the predicate fails.
3. Choose one of $`2(r+1)+1`$ tests uniformly and privately before starting, stop at its checkpoint, send just the opening request, and decide immediately. The two tests at each checkpoint are **point**, asking for a uniform coordinate and checking only opening validity, and **row**, asking for a uniform row of $`H_W`$ and checking its parity. Read unreplaced qubits in $`W`$, replacement bits in $`Z`$. The additional test at $`r`$ is **proximity**, opening all input and proof positions of the classical proximity test in $`Z`$. In every test reject invalid openings. Test type, coins and positions may all be disclosed at the stopping point.

The stopping choice has no observable effect on any prefix before stopping. Verification of a local predicate can be represented as a projection on the opened payloads, even when the actual verifier measures individual qubits. The analysis will use this representation only for acceptance probabilities.

**Completeness.** For a fixed basis the block measurements and any remaining parity measurement have the same outcome law as reading coordinates from one full basis measurement. The result belongs to $`C_W`$ with certainty. The correct logical predicate holds except with negligible probability by (1). Tree inversion is exact, and the proximity proof has perfect completeness. Thus the honest failure probability is negligible.

## 3. A measurement and repair lemma

We give details to allow the quantity being preserved to be an arbitrary efficient effect, including a readout procedure with internal measurements. This is a variant of the estimation and repair method of [Chiesa–Ma–Spooner–Zhandry](https://doi.org/10.1109/FOCS52979.2021.00014) used by [GJMZ, §8](https://arxiv.org/abs/2210.05138).

The distinction between the score and the intervening measurement is useful here. In [#2856, §§3–4](https://github.com/bochencs/pc14334-succinct-qma-argument-swap-binding-qsc/blob/c5fb3028702dd9ab6ae0a174bec0e67d028a2e48/PROOF.md?plain=1#L66-L89), both direct and additional questions are binary projectors on an enlarged state. In [§6 there](https://github.com/bochencs/pc14334-succinct-qma-argument-swap-binding-qsc/blob/c5fb3028702dd9ab6ae0a174bec0e67d028a2e48/PROOF.md?plain=1#L145-L158), a dedicated test bounds the cost of projecting the additional experiments’ work onto zero for analysis. Here, if $`U_F`$ purifies the scored experiment and $`P_{\rm acc}`$ checks its output, we use the compression

```math
 F=(I\otimes\langle 0|)U_F^\dagger P_{\rm acc}U_F(I\otimes|0\rangle).
```

This need not be a projector. Its fresh work belongs to the experiment, while the prover’s workspace remains part of the persistent state. In §4 we estimate the weighted effect (5) but disturb the state with a local test alone. In §5 we estimate point validity but disturb with the three-outcome measurement of validity and value. We preserve an expected score, with no guarantee of recovering the input state.

Let $`F`$ be the effect of an efficient binary experiment on a persistent system $`\mathcal H`$, so $`0\le F\le I`$. Clean work for this experiment is separate. For any inverse-polynomial $`\epsilon>0`$ there is a procedure with the following properties.

* It first estimates the score, leaving a state $`\sigma`$ on $`\mathcal H`$ and a classical estimate. In expectation $`{\rm tr}(F\sigma)\ge {\rm tr}(F\tau)-\epsilon`$ for input $`\tau`$.
* It then allows an independently sampled projective measurement $`(D_j)_{j=1}^b`$ on $`\mathcal H`$, $`b\le3`$, with its outcome recorded. It repairs the state, keeping the record. The expected final score is at least $`{\rm tr}(F\tau)-\epsilon`$.
* The procedure has polynomial cost in the circuit sizes and $`1/\epsilon`$. It uses only the purified experiment, its inverse, the coherent projective measurement and its inverse, controls of these, and operations on fresh work and records. In particular it does not reflect about the input state.

**Proof.** Use a unitary implementation of the diluted effect $`I/4+F/2`$, by accepting outright with probability $`1/4`$, rejecting outright with probability $`1/4`$, and otherwise running the experiment. Pull its acceptance projector back through the unitary to obtain $`J`$. Let $`P`$ project onto its clean work. For each eigenvector $`v`$ of $`F`$ of eigenvalue $`p`$, $`u=v|0\rangle`$ satisfies $`PJPu=q u`$, $`q=1/4+p/2`$. The plane spanned by $`u`$ and $`(Ju-qu)/\sqrt{q(1-q)}`$ has $`P=\mathrm{diag}(1,0)`$ and

```math
                J=\begin{pmatrix}q&\sqrt{q(1-q)}\\
                         \sqrt{q(1-q)}&1-q\end{pmatrix}.
```

The planes from an orthonormal eigenbasis are mutually orthogonal, by $`J^2=J`$ and the compression identity.

Make a coherent estimator $`V`$ by alternating the two projective measurements, starting with $`J`$, retaining fresh outcome bits and treating the initial $`P`$ bit as 1. The indicators of equal consecutive bits are independent Bernoulli variables of mean $`q`$ in each plane, by the matrix just displayed. From $`m`$ transitions form $`s`$, the empirical mean rescaled by $`z\mapsto 2z-1/2`$ and clipped to $`[0,1]`$. Continue alternating until $`P`$ accepts, allowing at most $`l`$ extra attempts at $`P`$ and then flagging failure. Each such attempt succeeds with conditional probability at least $`1/4`$. On every returned history the persistent vector is $`v`$ times a scalar depending only on $`p`$ and the history. For parameters $`d,\nu>0`$ choose $`m,l`$ polynomial in $`1/d,1/\nu`$ so the probability of failure or $`|s-p|>d`$ is at most $`\nu`$, using variance at most $`1/m`$ after rescaling and the tail $`(3/4)^l`$. The estimator is implemented unitarily by storing paths, including stopped paths, with no erasures.

Use this estimator first, reading the history and discarding work. On failure use estimate zero. In expectation the score drops by at most $`\nu`$ because every successful history acts diagonally by a scalar on each eigenspace. Also $`\mathbb E s\ge {\rm tr}(F\tau)-d-\nu`$. For a fresh estimator workspace define

```math
 Q_s=V^\dagger[\,\text{returned and estimate at least }s-2d\,]V.
```

On the pre-disturbance state with this fresh work zero, the mean probability of failing $`Q_s`$ is at most $`2\nu`$. Indeed, for the two estimates on successfully returned paths one may condition on the same spectral value, since their history operators are scalar on each eigenspace. The first failure can be charged in full.

Now measure $`D_j`$, with the new work zero. For the observed $`j`$ put $`B_j=D_j\otimes |0\rangle\langle0|`$ on this enlarged space. Try $`Q_s`$ up to $`L`$ times, inserting a binary $`B_j`$ measurement after each failed attempt before the next try. Stop on success, apply $`V`$ and discard estimator work. On total failure just discard work.

We verify both error estimates for this repair. First, on input in $`Q_s`$ before the disturbance, the probability mass from a given $`j`$ that fails all attempts is at most $`1/L`$. To see it, diagonalize $`Q_s B_j Q_s`$ on its range space inside $`Q_s`$, including its zero eigenspace in $`Q_s`$. For eigenvalue $`x`$, the contribution per squared amplitude is

```math
                 x(1-x)\,[1-2x(1-x)]^{L-1}\le 1/L.                  \tag{4}
```

The first factor is selecting $`B_j`$ and then missing $`Q_s`$. Starting in the complementary line, measuring $`B_j`$ without selecting an outcome and missing $`Q_s`$ again costs $`x^2+(1-x)^2`$. The plane calculation is the same as above, with endpoints contributing zero. The inequality follows because $`Lz(1-z)^{L-1}\le1`$ is a binomial probability for $`z=2x(1-x)`$. For general input, decompose a purification into $`Q_s`$ and its complement. The squared norm of the sum of two failure vectors is bounded by twice the sum of squared norms. The measurement on clean work selects the $`B_j`$'s, whose sum is at most identity even on the separated components. Thus total failure is at most $`2b/L+4\nu`$ on average.

Second, after a successful try the mass on $`F`$-eigenvalues below $`s-3d`$, summed over all success histories, is at most $`2L\nu`$. For any vector $`z`$ with clean work, $`VQ_sz`$ has squared mass in that low subspace at most $`\nu\|z\|^2`$, directly from the estimator tails and orthogonal returned eigenvectors. This applies on the first try. On later tries, a vector $`w`$ after missing $`Q_s`$ obeys $`Q_sw=0`$. The two possible success vectors before applying $`V`$ are $`Q_s B_jw`$ and $`Q_s(I-B_j)w=-Q_s B_jw`$. Both use the clean-work bound on $`B_jw`$. Summing over prior histories at each try gives the asserted estimate.

Consequently the final score loses at most

```math
                   4d+(5+2L)\nu+2b/L .
```

For example take $`d=\epsilon/16,\ L=\lceil 24/\epsilon\rceil,\ \nu=\epsilon/(8(5+2L))`$. This proves the lemma. All proofs by pure vectors allow an untouched purification. The construction also works with test-dependent extra registers that have arbitrary contents, provided they are included in $`\mathcal H`$, outside the estimator's fresh work.

## 4. Extracting under a chosen objective

We formalize the local interface to the commitments. Fix a purification of the prover once for the entire proof, including unitary extensions of every continuation and response on all inputs. Use a fixed polynomial-size register space including all its future workspace. Treat those wires as persistent, initially in their prescribed state but with no restriction on their later contents. A response on classical request $`u`$ is a unitary $`U_u`$ on the prover's wires yielding $`D`$'s in specified slots. Extra ancillas used by the prover are part of these wires. Validity and any acceptance predicate are then an actual projective measurement after tree decoding. Pulling the projector back, including through $`U_u`$, gives a projector on the persistent system with the right original probability. No projection onto initial prover workspace is inserted. In particular the single readout defined in §5 for a checkpoint will be the same circuit in both adjacent comparisons.

Fix a set of **protected trees**. Their roots are unavailable to the response unitaries. Other systems, even other commitments, can be included among the remaining wires. We permit the following gates, with controls or inverses.

* Free operations on the remaining wires and fresh work, leaving protected storage alone.
* Run a response, decode specified paths, apply a unitary on requested leaf data and work **only if all the requested nodes are valid**, then undo decoding and response. The middle operation acts trivially on node validity ancillas. It can compute an acceptance flag or a flag for a valid opening of a specified bit value. All path sets are specified from external labels, possibly in superposition. Unprotected registers may also be checked as part of the operation.

In particular a test has a projector for success implying validity, implemented by a controlled flag of this type. Failure flags can use a free bit flip. We only use path operations with no access to unused children in their middle operation. Request labels are read-only controls during each such gate. Define ill-formed labels to act by identity. Implement each gated flag by XOR into its target, with any internal scratch uncomputed. These conventions define the gate on the full space, even when the estimate circuit or its inverse calls it with nonzero flags. A binary projector flag $`D\otimes X+(I-D)\otimes I`$ also permits a test for $`D`$ conjoined with clean estimator work, by controlling that flag on the work being zero. This implements the binary $`B_j`$ measurement in §3 without separately measuring cleanliness.

Maintain an ancestor-closed set $`E`$ of extracted protected nodes. Each such node has a separate external payload $`L_j`$, initially made by swapping its decoded message out for zeros. **Augmented gates** still decode the physical commitment at every reached node and check its ancilla. At an extracted node they use the external payload for the next children or leaf data, ignoring the physical decoded message. They reverse all decoding after the gated operation. The storage at rest consists of the original roots and the $`L_j`$'s. In particular a child of an extracted node has its own fixed commitment slot in the parent's external payload. External storage is also protected from free operations. A reached extracted leaf participates in an augmented point validity check as identity on its external data.

Let $`T`$ be the success probability of a random local test as above, drawn from a fixed efficient distribution. Let $`B`$ be the acceptance probability of **any** efficient binary experiment built from the permitted gates. It may contain many tests, coherent estimation and repair, and reversible classical computation. Interpret $`T,B`$ as effects or their scores on the indicated state. In particular, an augmented $`B`$ uses exactly the same circuit with all path gates augmented. Set

```math
                       F=(1-w)T+wB,\qquad 0<w<1.                  \tag{5}
```

**Extraction lemma.** For inverse-polynomial accuracy $`\xi>0`$ there is an ensemble of states and sets $`E`$ with augmented mean scores $`\bar T,\bar B`$ such that, writing subscript in for the original experiment,

```math
 (1-w)\bar T+w\bar B\ \ge\ (1-w)T_{\rm in}+w B_{\rm in}-\xi,\qquad
 \Pr[\text{test succeeds and some requested protected leaf is outside }E]\le\xi.       \tag{6}
```

A fresh test is used on the ensemble. The statement holds for sufficiently large security parameter for each polynomial-size strategy family. Its cost in the reduction is polynomial in the parameters, the circuit sizes and $`1/\xi`$.

**Proof.** Let $`D_*`$ be the total number of protected nodes. Perform $`J_*=\lceil (D_*+1)/\xi\rceil`$ iterations. Use §3 with the current augmented $`F`$, accuracy $`\xi/(4J_*)`$, and the binary projective measurement of an independently sampled local test from $`T`$. At each iteration save conceptually the distribution just after estimation and **before** the local test. On success, if some requested protected leaf has not been extracted, take the first unextracted node on one such path, using a fixed ordering. Extract just this one node and use the new augmented gates for the repair, including for the disturbance projector in that repair. Record the sampled request and result classically. A failed test or a fully covered success leaves $`E`$ unchanged.

Here is the justification of the change in score for **one iteration**. Compare the expected score immediately after repair, evaluated by running the current version of (5) once, with and without that single extraction. The preceding state is the same in both experiments. Up to selecting a node $`j`$ the two coincide. If selected, its commitment $`C_j`$ is a root or already in a fixed external slot because its parent was previously extracted. Apply the response unitary for the successful test again. The pair $`C_j,D_j`$ is valid with certainty. Indeed the pulled-back success projector implies this, and decoding ancestors does not act on this fixed slot or the $`D_j`$ slot. Send the pair to the oracle swap-binding challenger, receive $`D_j`$ back, and undo the response. World zero implements no extraction. World one has performed precisely the swap into a new $`L_j`$.

**Simulation through repair and one score evaluation.** Fix the selected node $`j`$. The challenger keeps $`C_j`$. For each subsequent path gate let $`u`$ be the unchanged request label and $`S(u)`$ the union of its paths. Use one fixed efficient unitary $`O`$ as in §1. Its program registers specify $`j`$, the previously extracted set, the gate, its direction, the controls and $`u`$. Only the effective message and side registers are arguments to $`O`$. The response and inverse response act outside the oracle. The same program works for every choice of node, so the reduction need not predict which node the test will select.

* **Paths reaching $`j`$.** After the response, route the designated opening wire to the oracle as $`D`$. The oracle itself enforces validity at $`j`$, acting as identity on $`A_j\ne 0`$. On the valid subspace, $`O`$ decodes the other requested nodes, using the effective message to supply children of $`j`$ when needed. It checks the remaining validity conditions, applies the joint leaf and work operation if they all pass, and undoes the other decodings. Ancestors use separate physical slots because their extracted messages already supply the fixed child slots. The same call handles a union containing both a path through $`j`$ and disjoint paths, so a failed check anywhere disables the joint operation. The challenger supplies the live message in world zero and the stored message in world one.
* **Paths missing $`j`$.** If $`j\notin S(u)`$, the oracle program is identity. The simulator executes the **entire requested path operation outside the oracle** under this complementary control. It decodes the requested union, checks its own validity conditions, applies the requested operation on success, and reverses the decoding. For example, a valid point request in a sibling subtree must still flip its validity flag even if the current opening at $`j`$ would be invalid. The shared ancestors are already extracted, and the unused child slot holding $`C_j`$ is untouched. No check at $`j`$ can gate this branch.

For a superposition of labels, compute membership in $`S(u)`$ reversibly. Route the chosen opening on the reaching branch and a dummy opening on the missing branch by controlled permutations. On the latter branch the identity program makes the oracle identity on both validity subspaces. Undo the routing, run the outside operation on the missing branch and uncompute the selector. These two controlled operations implement the required gate on each label without measuring the label. The same construction implements inverses and controlled flags in the purified score and repair circuits. It never reads $`L_j`$ directly.

Thus the two worlds implement repair with the old and updated gates respectively, followed by a single evaluation of the corresponding effect (5). No further extraction is simulated after this challenge. In particular this comparison needs no argument about how a later archive update acts on a challenged subtree, unlike the full-run hybrids of [#2856, §4](https://github.com/bochencs/pc14334-succinct-qma-argument-swap-binding-qsc/blob/c5fb3028702dd9ab6ae0a174bec0e67d028a2e48/PROOF.md?plain=1#L105-L121).

Hence the difference of expected scores is negligible by §1. On branches selecting no node the comparison is identical (one may use a dummy valid pair). There is no conditioning on a rare selection in the security bound. More explicitly, write $`p_t`$ for the actual expected score before iteration $`t`$, $`p'_t`$ just after estimation, and $`q_t`$ for the expected score after repair if that iteration alone skips extraction. With $`e=\xi/(4J_*)`$, §3 gives

```math
                   p'_t\ge p_t-e,\qquad q_t\ge p_t-e.
```

Write $`\delta_t=p_{t+1}-q_t`$. These differences are uniformly negligible over the polynomial index range, since a nonuniform circuit can choose a maximizing index, simulate all earlier actual extractions locally, and use the challenger only at that index. The experiment after a real swap need not satisfy the statistical hypotheses for repairing the old score. Instead we used the statistical guarantee only for $`q_t`$. Thus

```math
       \frac{1}{J_*}\sum_{t=1}^{J_*} p'_t
       \ \ge\ p_1-J_* e-\sum_{t=1}^{J_*}|\delta_t|\ \ge\ p_1-\xi .
```

This gives the first inequality of (6) for the ensemble sampled at a uniform saved time, implemented by stopping there without copying any quantum state.

For the second inequality, let $`I_t`$ indicate a successful local test with a requested protected leaf outside the current $`E`$. In a continuing run every such event adds exactly one node, possibly an internal node, and there are no other additions. Consequently

```math
  \Pr[\text{uncovered success at the sampled time}]
     = \frac{1}{J_*}\mathbb E\!\left[\sum_{t=1}^{J_*} I_t\right]
     \le \frac{D_*}{J_*}\le \xi .
```

The equality holds because the saved state precedes the fresh request. This counts nodes in place of the leaf count in [#2856, (2)](https://github.com/bochencs/pc14334-succinct-qma-argument-swap-binding-qsc/blob/c5fb3028702dd9ab6ae0a174bec0e67d028a2e48/PROOF.md?plain=1#L91-L103), where a direct win archives all newly reached nodes. This proves (6).

Only (6) is claimed. In particular a root that will be released cannot be used freely inside the comparison if it was designated protected.

## 5. A readout score that survives the comparison

Fix a basis and checkpoint. Let $`V_i`$ denote the point success effect there (including its random address). The following experiment defines $`A_i`$, a number in $`[0,1]`$ when evaluated on the actual checkpoint state. It is never run by the verifier.

Run $`J=\lceil M/\xi\rceil`$ iterations of §3 with score $`V_i`$, accuracy $`\xi/(2J)`$, and at each iteration a uniform point request. The projective disturbance has three outcomes, invalid, valid zero and valid one, with the appropriate physical basis at that coordinate. These projectors are implemented by gated flags as in §4. Record the first valid bit at each position. At the end fill never-read positions by zero to get $`z`$. Output $`f_W(d_W(z))`$. All iteration counts are fixed. Purify the entire experiment when used within §4, with separate work for its recorded history. In particular no physical decoded qubit is retained by this procedure.

Two properties apply also on arbitrary augmented states.

1. The expected fraction of never-read positions is at most

```math
                              1-V_i+2\xi.                           \tag{7}
```

Here $`V_i`$ on the right is the initial validity score of this run. At each pre-test time expected validity is at least $`V_i-\xi`$ by §3. A uniform requested position not previously read either fails validity or is newly recorded. Averaging over the times, the latter event has probability at most $`M/J`$. The final missing fraction can only be smaller.
2. On protected extracted leaf data the experiment is diagonal in the designated product basis. More precisely, those data may be measured first for analyzing its output law, and whenever such a coordinate is validly read, it reports that fixed bit. Validity operations ignore these payloads, and the only other accesses are the two bit projectors controlled by them. All estimation and repair operations obey this same restriction, including their inverses. This is true even if the remaining prover and storage registers are entangled with the leaf data.

The second property lets us analyze two different readouts conditional on the **same** classical outcomes when they agree on the protected bases. For example, one may first measure these payloads, then consider the marginal law of each experiment on the conditional remaining state. A classical coupling of the two conditional output laws suffices. There is no requirement to run them both on one copy. For the two incompatible bases at checkpoint zero we apply the property separately on one common premeasurement density matrix.

## 6. Soundness

Suppose on a NO instance that every test conditional on each $`W`$, on the actual prefix leading to it, succeeds with probability at least $`1-h^{16}`$. We derive a contradiction. All prefix states below are obtained on the continuing branch, without making earlier test measurements. Write $`A_{i,W}`$ for the actual readout scores at accuracy $`\xi=h^{16}`$. In every application of (6) take

```math
                             w=h^8,\qquad \xi=h^{16}.
```

The test $`T`$ is an equal mixture of at most four of the actual tests. From (6),

```math
 1-\bar T\le \frac{w+2h^{16}}{1-w}\le 2h^8,\qquad
 B_{\rm in}\le \bar B+2h^8 .                                      \tag{8}
```

Thus for each component test, failure is at most $`8h^8`$ and success with a missing protected leaf has probability at most $`4h^{16}`$. In particular for a component point test the expected fraction of all coordinates that are protected but missing is at most $`9h^8`$. From (7), the mean fraction unread in a corresponding augmented readout is also at most $`9h^8`$. All these bounds are on the ensemble, without selecting a particular favorable state.

### A common estimate for rows

Protect either all the data blocks or all except one block $`S`$. Measure the first qubit of every extracted protected data leaf in its designated basis, and fill the missing and excluded positions with zeros to form $`y`$. When the corresponding row test is a component, we have

```math
                        \Pr[d(y,C_W)\ge hM]\le 18h^6.              \tag{9}
```

For each fixed $`y`$ in this event, (2) gives violation mass at least $`h^2`$. Even after discarding rows meeting $`S`$, the violation mass is at least $`h^2/2`$ **on that word**. A violated row avoiding $`S`$ either includes a missing protected position, or its successful-opening parity is necessarily wrong. More formally, for a fully extracted such row the success projector is bounded above by the passing-parity projector on the external qubits, since validity and the free response do not touch these data. For a row with missing positions, charge failure or success with a missing position. Averaging gives $`(h^2/2)\Pr[\text{far}]\le 8h^8+4h^{16}`$. No assumption that the missing set is independent of the word is used.

Except with probability $`9h^7`$ each, the protected missing count and the unread count are at most $`hM`$, by Markov's inequality. On both good events, a corresponding readout string $`z`$ differs from $`y`$ on at most $`3hM`$ positions, counting the entire excluded block if present. If (9)'s far event does not occur, take $`u\in C_W`$ within $`hM`$ of $`y`$. Then $`d_W(z)=d_W(y)=\ell_W(u)`$ by $`4h\le a`$. These comparisons use property 2 in §5.

### Start

The initial state is independent of the basis coin. Protect all original trees. Use $`T`$ uniform over point and row, each with a fresh fair basis. Use $`B`$ that chooses a fair basis and runs $`A_{0,W}`$. For each basis the augmented readout therefore agrees with $`f_W(d_W(y))`$ except with probability at most $`18h^6+18h^7\le 20h^6`$.

Use the ensemble of extracted qubits, inserting a fixed physical zero at each missing coordinate, to define one $`M`$-qubit state (with the classical extraction pattern retained as side information). In the $`X`$ basis the inserted zeros need not give outcome zero. If at most $`hM`$ are missing, the measurement word from that state is still within $`2hM`$ of the same $`u`$ on the good events just used. Thus the same error bound compares the readout directly with decoding the actual measurement of this one state. By CSS compatibility from §1 and (1), then (8),

```math
                  (A_{0,Z}+A_{0,X})/2\ \le\ 3/4+20h^6+2h^8 .       \tag{10}
```

### A transition

Fix $`W`$ and $`i<r`$. Let $`U`$ implement the continuing transition on the full persistent system, including receiving the old root, producing the replacement, and, at the last transition, producing the proximity root too. With purification and idle wires it is unitary. **Exclude the whole changing block** $`S=i+1`$ from protection on both sides. All other data roots are protected. In particular $`U`$ is free relative to them. Neither the returned commitment nor the new commitment is the subject of a swap argument in this comparison.

Start at the actual state at $`i`$. Use $`T`$ uniform over the point and row at $`i`$ and the point at $`i+1`$, the last pulled back by $`U`$. Use the binary experiment

```math
                   B_{\rm in}=(1-A_{i,W}+A_{i+1,W})/2.
```

It flips a fair coin and either complements the first readout or runs $`U`$ followed by the second readout. This is permitted by §4. For the post-transition test the free part includes $`U`$ and the post-transition response. For its readout we may work on the state after $`U`$, since $`U`$ touches no protected storage. This is precisely where efficient evaluation of the score with gated accesses is necessary.

Apply (8) and (9). The word $`y`$ on the protected overlap, padded as above, is common to both experiments. With probability of exception at most $`18h^6+3\cdot9h^7\le 20h^6`$, it is near a codeword and the protected missing count and both unread counts are small. Both readouts then give the same predicate value. In detail their marginal output probabilities can be coupled as in §5, as $`U`$ commutes with measurement of the protected external leaves. Consequently $`\bar B\le(1+20h^6)/2`$, giving

```math
                         A_{i+1,W}-A_{i,W}\le 4h^8+20h^6.           \tag{11}
```

### End

At $`r`$ protect all replacement trees and the proximity proof tree. Take $`T`$ to mix point and proximity equally and $`B`$ to complement $`A_{r,W}`$. Measure the extracted data and proof payloads in $`Z`$, filling holes by zero, obtaining $`y,\pi`$. The ideal proximity test on this pair fails with probability at most $`8h^8+4h^{16}\le9h^8`$. On fully covered requests its acceptance projector dominates the real one, and uncovered successes are charged by (6). By proximity soundness the probability of having no satisfying input of (3) within $`hM`$ is at most $`18h^8`$. On the remaining event, except for missing and unread tails of total probability at most $`18h^7`$, the readout string is within $`3hM`$ of such a satisfying codeword. Its decoded predicate must accept. Hence

```math
                         1-A_{r,W}\le 18h^8+18h^7+2h^8.             \tag{12}
```

Averaging over the basis, (10)–(12) imply

```math
                 1/4\le 20h^6+2h^8+h^{-4}(4h^8+20h^6)+20h^8+18h^7 ,
```

which is false for $`0<h\le1/128`$. This contradiction proves that some conditional test fails with probability at least $`h^{16}`$. All reductions have polynomial size. In particular a readout uses repair of just point validity, the outer extraction uses repair of a score that can call readout, and this depth is independent of $`r`$. The negligible computational losses fit inside the chosen accuracies. Nonuniformity also allows a worst offending prefix, basis or transition to be selected for infinitely many security parameters, so the bounds apply simultaneously for sufficiently large parameters.

## 7. Costs, amplification, and comparison

One execution has NO rejection probability at least

```math
                  g=\frac{h^{16}}{2(2(r+1)+1)} .
```

Independent sequential repetition with fresh verifier state, accepting only if all accept, $`\lceil\lambda/g\rceil`$ times gives soundness at most $`e^{-\lambda}`$ up to negligible implementation errors. Conditional on earlier acceptance, the residual prover state is permitted quantum advice for a single execution. Thus no independence of prover behavior or efficient preparation by postselection is needed. The YES loss stays negligible by the union bound. Sampling and circuit approximations can be made negligible with polynomial overhead in $`\lambda`$ and $`\log N`$ for the verifier's small quantum operations. For instance uniform finite classical choices can use capped rejection sampling, and the reduction may approximate its polynomial-size unitary circuits to negligible total error. The proofs use ideal operations with this slack understood.

A run exchanges $`O(r)`$ roots, one opening request of polylogarithmic size in $`N`$, and at most $`\mathrm{polylog} N`$ paths of length $`O(\log N)`$, with $`\mathrm{poly}(\lambda)`$ qubits and quantum gates per node. Classical calculations, including construction of the predicates, parity checks and proximity verifier, are polynomial. The repetition factor is $`\mathrm{poly}(\lambda,\log N)`$. Since $`\log N=O(\log(n+2)+\log(\lambda+2))`$, this gives the advertised bounds. The argument covers the usual polynomial-size regime with security parameter independent in the cost formula. It does not extrapolate polynomial-time binding to provers running for superpolynomial time in $`\lambda`$.

The suggested [Bartusek–Liu–Malavolta route](https://arxiv.org/abs/2606.10408) uses oblivious state preparation for verification and a separate collapsing-hash compiler for compression. Merely changing the preparation step leaves that compiler assumption in force. [Bartusek–Malavolta](https://arxiv.org/abs/2609.35633) obtain quantum-succinct blind delegation from OWFs and use collapsing hashes for succinct QMA arguments. [Chiesa–Hu](https://arxiv.org/abs/2609.37429) use online extraction in the quantum random oracle model for their more general compilation. The argument here is specific to the robust classical labels of the returned-block protocol. It does not construct oblivious state preparation, online extraction, a general QIOP compiler, or a quantum PCP. The positive claim rests on (6) and on comparing the actual marginal scores via the common protected blocks.

**Verification scope.** The accompanying standalone verifier checks finite identities and parameter implications used in the proof. It does not certify the asymptotic cryptographic reduction or the imported theorems. Those parts require mathematical review.
