# Seven protected qubits versus eight classical bits for a one-pass test

## Result and scope

For [Physics Commons PC-5038](https://openrsi.foundation/openrsi-physics/#commons/p/PC-5038), consider **space at a single information bottleneck**. A processor gets two successive inputs. Between them it can retain only the specified memory. The classical competitor has unlimited time, computation and temporary workspace on either side. Its memory cap includes every channel by which information about the first input can reach the second stage. We charge the quantum processor its **peak physical qubit count throughout**, including any ancillary qubits.

For the finite Hidden Matching distribution and protected-memory architecture below, the **minimum is seven physical qubits** for mean one-shot success at least 0.999. The minimum classical memory is **eight bits**. Four logical qubits suffice. The worst costs per preparation are four logical CCZ gates and 28 physical CCZ gates, with no magic states. A complete classically checked run takes at most five seconds in the specified timing model. Its honest acceptance exceeds 0.999 and its acceptance for *any* seven-bit classical strategy is below 0.001. These analytic bounds assume ancilla-free Pauli product measurements, native CCZ and predominantly phase noise at a total rate of at most $10^{-4}$ per location. Section 4 specifies the hardware contract.

**Family minimum.** Seven is also the least physical count giving strict memory advantage at this one-shot target over the entire class defined in Section 3, allowing the vertex count, label distribution, matching distribution and solver to vary. The class includes independent fair labels and uniform perfect matchings, as well as the smaller ensemble constructed here.

This solves a restricted version. It leaves open the minimum across other tasks and architectures and does not show faster computation or smaller total equipment than an unrestricted classical computer. With repeated access to the input, a classical solver simply chooses an edge and reads two bits. The isolated memory interval is essential. The second, independent-device criterion below checks an observable that depends on the claimed edge. Its costs are separate.

## 1. Inputs, protocol and isolation

Write bit vectors as integers with bit zero least significant. Addition is XOR. The dot product is binary. Vertex and mask operations are over the binary field unless specified otherwise. The vertices are the 16 four-bit vectors.

* The first input is a uniform table x with x(0) = 0 and even total parity. Equivalently, sample all 14 coefficients of a multilinear polynomial in four bits of degrees 1, 2 and 3 independently and uniformly. These monomials vanish at zero and have even weight. Independence follows by evaluating on subsets in increasing size, which gives a triangular matrix with diagonal ones. The table space has dimension 14.
* The second input is a random perfect matching M independent of x, described below. Output **one** edge {i,j} of M and a bit b. The classical verifier checks membership and b = x(i) + x(j). Bad syntax, abstention and timeout fail. There is no choice of a new challenge after seeing an outcome.

The input source and verifier are separate from the solver. They may keep the inputs but give the solver no access to x after the handoff. Allow public coins independent of both inputs. Privately generated records from the first stage cannot accompany the block. Fixing them leaves the same input distribution. There is no prior entanglement with the receiver. In every trial use fresh independent inputs, with no second input available to the first stage even through control signals. A fixed-clock interface clears or disconnects all first-stage instructions, coefficient registers, controller records, timing channels, probe states and environments. Only the protected block crosses. The same rule limits a classical message to at most $2^c$ possible states for c bits, including any side information. Unrestricted computation includes arbitrary preprocessing independent of the fresh inputs. Isolation and randomness are trusted experimental conditions.

### A matching implementable by two cuts and one shift

1. Draw u uniformly from the masks 1 through 14. Split by u·v into two halves.
2. Independently in each half choose a nonzero linear form on its translation space, uniformly from seven choices. Represent it by w modulo the span of u, excluding the zero coset. Use the smaller representative after discarding 15. This only fixes how the two parts of the half are named. Split by w·v into two planes of four vertices.
3. In that half sample an ordered pair of **distinct** nonzero vectors a0,a1 uniformly from the two-dimensional common kernel of u and w, giving six choices. In plane j pair each v with v + a_j.

All 14 × 42² = 24,696 descriptions are equiprobable. In one half the partner of a fixed vertex is uniform among its seven alternatives. For a given nonzero difference, three of the seven forms annihilate it and then the chosen direction equals it with probability 1/3. At most seven of the 14 first cuts keep any given pair together. Thus

```math
\max_e \Pr[e\in M]\le 1/14. \tag{1}
```

## 2. A finite classical lower bound

Here is the key property of this small distribution. Each edge e defines the linear functional L_e(x) = x(i) + x(j). For **every** set E of edges of functional rank r less than 8,

```math
\Pr[M\cap E=\varnothing]\ \ge\ \alpha(8-r),\qquad \alpha=9/686. \tag{2}
```

**Proof.** Partition all 16 vertices into the connected components of E, including singletons. If there are h parts, the ordinary binary incidence rank is 16 − h. Indeed a spanning tree generates every even vector on its component, by adding paths. Restriction to the input space loses precisely one dimension if every part has even size and zero otherwise. The annihilator of the input space is spanned by the all-ones vector and the unit vector at 0. Of its three nonzero elements only the all-ones vector has even weight. It belongs to the incidence span exactly in the stated case. Thus r = 16 − h − 1{all parts even}. In particular the exceptional case with r < 8 has eight pairs. Avoiding every within-part pair suffices.

For reproducibility here are the two small enumeration lemmas and the full loops defining their proofs. In a half identified with the binary three-cube the minimum numbers of avoiding choices among 42, by largest part size 1,2,3,4, are respectively **42, 23, 14, 9**. Only the induced partition matters. A change of affine coordinates can interchange the plane names, which preserves the uniform ordered pair law. For a set of size k = 5,6,7,8 in the four-cube the minimum numbers of first cuts leaving at most four of that set on either side are **13, 12, 8, 4**, respectively.

```text
For each partition of {0,...,7} into parts of size at most four
    Generate once by taking the least remaining vertex with 0..3
    other remaining vertices in every possible way and recursing.
    Count triples (w,a,b) with 1 <= w,a,b <= 7, a != b,
    w dot a = w dot b = 0 for which every v lies in a different
    part from v XOR (a if w dot v = 0 else b).
    Minimize the count for each largest part size.
For k = 5,...,8 and every k-subset S of {0,...,15}
    Count u in 1,...,14 with k-4 <= sum(v in S) (u dot v) <= 4.
    Minimize for each k.
```

These loops cover 3,795 partitions and all subsets of the four indicated sizes. The executable proof checks both tables. Here is how they imply (2).

* If the largest part k is at most four and r ≤ 6, there are at most 12 forbidden pairs since each part of size s costs s−1 ranks and contributes at most 2(s−1) pairs. For r = 7 there are at most 13 pairs by filling two parts of size four and one of size two, or eight pairs in the exceptional case. Equation (1) and a union bound suffice in both cases.
* Otherwise k ≤ 8 and the second largest part has size at most four. For every usable cut the two independent halves give at least 9² avoiding choices. For k = 8,7,6 the first-cut counts are at least 4,8,12, respectively, and 8−r ≤ 9−k. This gives (2) since 4 × 9²/(14 × 42²) = 9/686.
* For k = 5 the same calculation works if r ≥ 5. If r = 4 all other parts are singletons. One side on a usable cut has at most three of the five vertices. Use 13 × 14 × 9 choices, which exceeds 4 × 4 × 9². This proves (2).

**From ranks to arbitrary randomized classical solvers.** Fix all coins and any previous history. For one or two independent inputs in parallel let m denote the number of copies. Allow a *joint* message of c bits and joint access to all second inputs. For each message of positive probability, condition on it. For each copy give edge e cost d_e in [0,1/2], the smaller posterior probability of its two parity values. The full tuple of second inputs is independent of all first inputs and the message, so no decoder can have smaller conditional error on an edge it selects. The error for that copy is at least the expectation of the minimum cost in its matching.

In increasing order of cost greedily take eight independent functionals, skipping dependent ones. This is possible since the 15 edges from vertex zero reveal the entire 14-dimensional input. At each threshold t, the number taken up to t is the rank of the edges costing at most t, capped at eight. By (2), integrating the probability that the minimum exceeds t from 0 to 1/2 gives a lower bound of α times the sum of the eight selected costs. This step allows even a decoder that chooses the easiest edge after inspecting the entire matching.

For each message predict the more probable value of each of these 8m functionals. Their sum of costs is the posterior expected number wrong. For a fixed message these predictions are simultaneously true on exactly a fraction $2^{-8m}$ of the **unconditioned** inputs, by independence of linear forms across disjoint copies. The union over all messages covers at most $2^{c-8m}$. Thus, averaging over the actual messages and restoring randomness,

```math
\Pr[\text{at least one wrong}]\ \ge\ \frac1m\sum_{i=1}^m \Pr[\text{copy }i\text{ wrong}]
\ \ge\ \frac{\alpha}{m}(1-2^{c-8m}). \tag{3}
```

For one copy and seven bits the error is at least 9/1372. With eight bits, store the relative labels of nine fixed vertices using one as reference. Every perfect matching contains an edge internal to these nine, so this always wins. For two copies and 14 pooled bits, (3) gives 27/5488. No conjecture about the best classical algorithm is needed.

## 3. Physical lower bound including degenerate codes

The architecture requires the fault-free handoff to be in one fixed code subspace per choice of public coins. It must exactly correct any one physical Z error, including the no-error case, on **all** states in the subspace. There are no free classical syndrome or code labels at the interface. This is a biased-noise block protection requirement. It does not require exact correction of bit flips. Hardware timing and the small probability of non-phase faults are specified below.

First consider any noiseless D-dimensional message, even a mixed state $\rho_x$. Write $`\sigma=\mathbb{E}_x\rho_x`$ and $`\Delta_e=\mathbb{E}_x[(-1)^{L_e(x)}\rho_x]`$. Work on the support of σ. All 120 pair characters are nonconstant and mutually orthogonal. A single pair or the nonempty symmetric difference of two distinct pairs has even size at most four, hence cannot be a nonzero vector in the annihilator above. Applying the elementary sum-of-squares inequality for orthonormal projections to each entry of $\sigma^{-1/2}\rho_x$, including the constant character, gives

```math
1+\sum_e \mathrm{tr}(\Delta_e\sigma^{-1}\Delta_e)
\le {\mathbb E}_x\mathrm{tr}(\sigma^{-1}\rho_x^2)\le D.
```

The last inequality uses $`\rho_x^2\le\rho_x`$. For a fixed matching write $F_{e,b}$ for the positive measurement effects, summing to identity. Invalid outputs can be replaced by valid guesses for an upper bound. The conditional bias of success is the sum of $`(-1)^b\mathrm{tr}(F_{e,b}\Delta_e)`$. By matrix Cauchy–Schwarz each absolute term is bounded by

```math
\sqrt{\mathrm{tr}(F_{e,b}\sigma)
       \mathrm{tr}(F_{e,b}\Delta_e\sigma^{-1}\Delta_e)}.
```

Sum by scalar Cauchy–Schwarz, using that the first factors under the roots sum to one and that the two effects for each edge sum to at most identity. Average over M by concavity of square root and apply (1). Hence

```math
 2P_{\rm win}-1\le\sqrt{(D-1)/14}. \tag{4}
```

Now take an encoding isometry V into q physical qubits. Denote the errors by E_0 = I and E_i = Z_i. Exact recovery implies V†E_i†E_j V = g_ij I. To see necessity, purify the recovery into an isometry. On each erroneous codeword it returns the original logical state tensored with an environment state independent of that logical state, by purity and linearity on superpositions. Taking inner products proves the formula. This is the [Knill–Laflamme criterion](https://arxiv.org/abs/quant-ph/9604034).

Let s be the rank of g. The span of the errored code has dimension sD, since its Gram matrix on logical basis states is g tensored with identity. Let B be the computational basis support of the whole code. The span of the operators E_i V has dimension s as well, by their trace Gram matrix. A linear combination vanishes precisely when the same combination of the functions 1 and (−1) raised to z_i vanishes on B, by considering each nonzero row of V. Choose a basis of these functions starting with 1. The remaining s−1 signs distinguish points of B because they determine every coordinate sign. The errors are diagonal and do not enlarge B. Consequently

```math
 sD\le |B|\le 2^{s-1},\qquad D\le 2^q/(q+1),
```

by monotonicity of 2^(s−1)/s for 1 ≤ s ≤ q+1. This argument allows degeneracy.

For q ≤ 6 this gives D ≤ 9, so (4) gives success less than 0.9. Even a fault before the handoff that somehow improves performance cannot close the gap. The architecture gives 28 pre-handoff ticks including transfer and at most one report per qubit per tick. By a union bound the extra success is at most 2 × 6 × 28 × 0.0001 = 0.0336. Equivalently couple to an ideal encoder with the same arbitrary downstream decoder, which is already covered by (4). Thus six carriers cannot meet the target. The protection and isolation conditions are used here. In particular this is not a bound on unencoded quantum memory.

### Minimum over a class of Hidden Matching tests

Allow any even number N ≥ 2 of vertices. The first input specifies binary labels. Require that the distinct unordered pair signs have zero means and be pairwise orthogonal under the first-input law. These conditions hold for independent fair labels, even with one fixed reference label, and for the ensemble in Section 1. Allow any independent second-input distribution on perfect matchings satisfying

```math
 \max_e\Pr[e\in M]\le \frac{7}{5(N-1)}.
```

This permits 40% above the uniform edge marginal. Require only the valid-edge and correct-parity output rule. Retain the same hardware contract, including the pre-handoff time cap, and the 0.999 mean success target. Strict advantage means that no classical message of as many bits as the peak carrier count reaches the target.

Suppose q ≤ 6 carriers suffice for strict advantage. Relative labels on any N/2+1 vertices win with certainty using N/2 bits, so N ≥ 2q+2. The derivation of (4) uses only orthogonality, zero means and the edge marginal. Thus the squared positive part of the ideal success bias is bounded by

```math
 \frac{7(\lfloor 2^q/(q+1)\rfloor-1)}{5(2q+1)}.
```

For q from 0 through 6 the dimension bounds are 1,1,1,2,3,5,9. The last display never exceeds 56/65. Even granting the largest pre-handoff fault allowance gives success at most

```math
 \tfrac12(1+\sqrt{56/65})+0.0336 <0.999.
```

This contradicts the target. Our test qualifies since 1/14 ≤ 7/75, and Sections 2 and 4 prove strict advantage. Thus **seven is the class minimum**, with no restriction to a particular phase preparation or matching measurement in the converse. This conclusion concerns mean one-shot success for the solver with classical verification. The finite experiment for our witness also meets the five-second limit, while the lower bound grants unlimited classical computation. It does not minimize the independent verifier over the class.

## 4. Seven-qubit implementation

### Device contract

Use seven fully connected two-level carriers with disjoint parallel operations, preparation of |+⟩, Z, CZ, CCZ, and native projective measurements of products of one to four X's or one to four Z's. These measurements preserve each eigenspace and consume no ancillary qubits. Classical outputs are available by the next tick. Each tick takes 10 microseconds including feedforward. The 28th tick is an idle handoff. Only the carriers can store quantum information between ticks. Readout hardware is a resettable meter with no independent qubit register. The count would change if measurements or gates had to be synthesized with additional carriers. This is a specified prospective machine. For context, [Royer, Puri and Blais](https://arxiv.org/abs/1802.10112) analyze a resonator proposal for two- and four-qubit parity checks, and [Levine et al.](https://arxiv.org/abs/1908.06101) demonstrate three-qubit entangling operations. Neither source establishes this combined device contract.

There is one independent fault location per carrier per tick, including preparation, gates and idles, and one more per classical measurement bit. The fault flags are drawn independently of the ideal quantum record. Each location has error probability at most 0.0001, so a three-leg gate has total fault probability at most 0.0003. A regular fault applies Z to that carrier after the operation, or flips that report. Within the total rate allow up to 0.0000001 per location for other faults, counted pessimistically as failure. Simultaneous gate-leg errors are covered by the independent locations or must be charged to the rare-fault budget. Meters are ideal projectors apart from this model. The classical computer, fresh random bits, reset and isolation are trusted. Different runs use fresh noise. The construction corrects a single regular circuit fault. In simultaneous measurements a report flip changes only the classical bit and leaves the projected state intact. A single bit flip may defeat it.

### Encoding and phase preparation

Use the matrices with rows given as seven-bit masks

```math
 G=(11,21,38,71),\qquad H=(89,106,116).
```

Here, for example, 11 has bits 0,1,3 set. G has rank four and its kernel is the row space of H of rank three. The columns of H are the seven distinct nonzero three-bit vectors. Encode logical |v⟩ as the uniform superposition of the eight |z⟩ with Gz = v. The three X checks have masks the rows of H. A phase error with mask f has syndrome Hf, so zero and all seven single errors are distinguishable and reversible. This is the binary Hamming code in the X basis.

Prepare seven plus states in one tick. Apply the phase $(-1)^{x(Gz)}$ to each |z⟩. This yields the encoding of

```math
 |\psi_x\rangle=\tfrac14\sum_v (-1)^{x(v)} |v\rangle .
```

The logical polynomial uses at most 4 Z, 6 CZ and 4 CCZ gates. Compile by evaluating x(Gz) at the 128 addresses and doing the binary subset transform. For each bit i, XOR the value at every address missing i into the address with i inserted. The transform is its own inverse because the individual bit transforms commute and square to identity. It converts truth tables to monomial coefficients by subset summation. Degree cannot increase under linear substitution and reduction of squared bits. Apply each enabled monomial on its physical support. The maximum physical counts over the 16,384 inputs are 7 Z, 21 CZ and **28 CCZ**, by enumeration in the verifier. No approximate rotations, state injection, factories or postselection are used.

Pad all schedules to one Z tick, seven CZ ticks and eighteen CCZ ticks. For CZ tick i = 0,...,6 pair i−j with i+j modulo seven for j = 1,2,3. Each pair occurs once by its unique midpoint. For CCZ each parenthesized group below gives the disjoint support masks in one tick. These lists contain each weight-three mask exactly once. Disable absent terms.

```text
(7,56)  (11,52) (19,44) (35,76) (67,28) (13,82)
(21,74) (37,88) (69,42) (25,98) (41,84) (73,50)
(49,70) (81,38) (97,14) (22,104) (26,100) (112)
```

### Second input and readout

A logical Z product for mask l uses the physical mask Gᵀl. For l = 1,...,14 this has weight at most four, which explains the excluded cut. A logical X shift by a uses X on any mask t satisfying Gt = a. Choose the minimum-weight representative, breaking ties by integer value. The maximum weight is three, checked over 15 nonzero shifts. Only one branch of the matching needs to be executed.

1. Measure the Z product for u three times, majority decode its report, and do the same for w in that half. This costs six ticks. Select the shift a of the resulting plane.
2. In each of three rounds measure in sequence the three X checks and X on t. Convert the syndrome to the unique mask f of weight at most one with that syndrome. XOR t·f into the shift report, using 0 for eigenvalue +1 and 1 for −1. Majority decode the three corrected reports to get b. This costs twelve ticks.
3. Measure each physical Z three times in parallel across carriers. Take bitwise majority z. Return the unordered pair Gz, Gz+a and b. This costs three ticks.

In the ideal state the first two cuts leave four equal-magnitude amplitudes. Translation by a exchanges endpoints in each pair and commutes with both cuts. Its eigenvalue on that pair's superposition is (−1) raised to the parity of the endpoints. Equivalently, on each edge the measurement resolves the vectors (|i⟩ ± |j⟩)/√2. Final Z readout identifies the pair. Each matching edge occurs with probability 1/8 and its reported parity is exact.

For a single regular fault, phase errors commute through the whole diagonal preparation and the cuts. A wrong cut report or final Z report is removed by the three votes. To analyze a phase fault during the X measurements, commute it forward through the remaining projectors, reversing the affected eigenvalue labels since a Pauli either commutes or anticommutes with a measured product. The joint record thus couples to the ideal record with the signs modified only after the fault. Every complete round before the fault decodes correctly. Every complete round after the fault has the corresponding syndrome and the shift sign correction is exact. At most one round straddles the fault or contains a wrong report. None of these X reports changes the later measurement bases. The final phase commutes with the Z readout. Hence all regular single faults preserve the **joint ideal edge and bit law**. In particular no trial is discarded when the syndrome is nonzero.

Counting all 49 ticks gives 7 × 49 carrier locations and 6 + 12 + 21 reports, a total of 382. By domination by independent Bernoulli faults and a union bound on the rare faults, the probability on which the ideal coupling can fail is at most

```math
 1-(1-p)^{382}-382p(1-p)^{381}+382\cdot10^{-7}
 <0.000747735<\epsilon=3/4000,\qquad p=10^{-4}. \tag{5}
```

This proves the attainable one-shot bound, including fault-tolerant preparation, storage and readout. The lower bound in Section 3 then makes the carrier count exact for this test.

## 5. Two verification criteria

### Deterministic classical verification

The verifier retains its own polynomial and matching. It checks the two cuts and shift for one endpoint, tests that the second is the prescribed partner, and evaluates the 14 monomials at both endpoints to check the XOR. There is no false acceptance of a wrong answer. Repeated fresh challenges and (3) supply the evidence for a memory advantage.

### Independent quantum reproduction

Fix the answer before any second-device work and reject a malformed or nonmatching pair. For the committed edge e = {i,j} use the logical observable

```math
 A_e=|i\rangle\langle j|+|j\rangle\langle i|,\qquad
 \langle\psi_x|A_e|\psi_x\rangle=(-1)^{L_e(x)}/8.
```

The independent trusted device has a fresh, private feed from the input source. It reruns the same full measurement on fresh preparations of the **same** input. Score zero for other edges and +1 or −1 according to parity for e. This is the spectral measurement of A_e with a refinement of its zero outcome. Its ideal expectation has a fixed nonzero magnitude. A second device needs to recover the sign, with no requirement to reproduce a specific random edge in every shot.

Use 256 runs. If at least seven scores have one sign and at most six have the other, estimate the mean as that sign times 1/8. Otherwise reject. Accept only agreement with the committed sign. A shot has correct nonzero sign with probability at least (1−ε)/8 by the fault-pattern coupling, and incorrect sign with probability at most ε. With B(n,k,p) denoting the probability of at most k successes in n independent Bernoulli trials of parameter p, the probability of failing to recover the true sign, including indecision, is at most

```math
 B(256,6,(1-\epsilon)/8)+\binom{256}{7}\epsilon^7
 <\delta=8\cdot10^{-9}. \tag{6}
```

This applies even to an adversarially selected valid edge because the answer is fixed before the independent noise and measurements. The estimate exploits the promise of two known possible means. It is a reproduction check for a classically checkable task, with no claimed hardness for the verifier. Agreement of two untrusted devices would not give this guarantee.

Two ways to count the second device are useful.

* **Dedicated verifier.** The solver has seven carriers and a permanently independent verifier has another seven. In (3) the comparator has seven solver bits. The external verifier does not enter the solver's memory. A classical solver freely using 14 bits would solve a single copy exactly.
* **Reciprocal verification.** Draw two challenges independently with replacement, one for each seven-carrier device. Neither answer can depend on verification results. After **both** answers are committed, reset both devices and switch to trusted verification control. Each device verifies the other's answer. The two fresh-input computations can be scheduled together with a common handoff, with first-input and second-input processing separately isolated on each device. Charge both devices in full. Even a pooled classical solver with 14 bits across this common handoff is covered by (3). Reject a trial if either check fails. This variant assumes both devices can be trusted in the verification phase, with reset, independent control and no retained state from their solver roles. It would be inappropriate if the hardware itself could collude during verification.

For the latter architecture each device independently solves one task, with the same 0.999 per-task one-shot target. Seven per device is necessary in this separate solver design. No claim is made about optimal joint quantum encodings for two tasks.

## 6. Finite run, compilation and timing

Use independent fair bits. Per challenge draw 14 input bits and a uniform index below 24,696 by taking the first valid 15-bit integer in 24 attempts. Consume all attempts at fixed time and count total failure as a lost trial. Conditional on success the index is uniform, decoded in radices 14,42,42. Timeout probability is below $2^{-48}$, hence below $10^{-12}$. The verifier samples privately and releases only the prescribed input at each stage. It can prepare the matching controls in advance on the disconnected receiving side. All verification shots reuse the particular challenge, with no additional chance for the solver to answer.

Use n fresh trials and accept at most k failed trials, with parameters in the table. For m copies and d = 0 for deterministic checking or d = δ for reproduction, the honest failure rate per trial is at most h and the classical failure rate at least c₀ where

```math
 h=m(\epsilon+d+10^{-12}),\qquad
 c_0=\frac{\alpha}{m}(1-2^{-m})-md .
```

Here (3) uses c = 7m. A bad input draw causes rejection, never a soundness gain. The bounds hold conditional on arbitrary past history for a fresh trial. Comparing the conditional failure probability at each step to a fresh uniform variable therefore bounds honest rejection by 1−B(n,k,h) and classical acceptance by B(n,k,c₀). The binomial bounds include classical preprocessing and adaptive strategies between trials. Independent verifier noise and the memory cap must hold at every trial.

| Check | n | k | Peak physical qubits | Honest rejection at most | Classical acceptance at most |
|---|---:|---:|---:|---:|---:|
| Classical | 4,096 | 11 | 7 | 0.000089 | 0.000448 |
| Dedicated reproduction | 4,096 | 11 | 14 | 0.000089 | 0.000448 |
| Reciprocal reproduction | 10,000 | 28 | 14 | 0.000853 | 0.000720 |

The timing model starts with calibrated devices. Allow 0.5 seconds per complete experiment for software loading, controller checks and fixed tables. Allow 1 millisecond per circuit invocation, consisting of 490 microseconds of live time and up to 510 microseconds for classical work, reset, loading, delivery, communication, recording and checking. In the two-solver variant synchronize the initial circuits, conservatively charging both slots and using separate controllers. Only the 49 charged ticks occur with live state. The deadline assumes the following explicit interface speeds.

* A 100 MHz controller per device and verifier executes one elementary 32-bit word operation per cycle, with word logic, parity, indexing, counters and small integer division. Fixed input-independent masks and gate lists can be stored directly. Setup includes constructing the 128-entry G map, syndrome and representative tables, and the 14 × 42 half options. Even scanning all 128 masks for each of 16 shifts and all 16 candidate directions for each first and second cut needs under a million elementary operations at 100 per candidate. The setup allocation is 50 million cycles per controller.
* Per invocation reserve 40,000 cycles for classical processing. One implementation packs a 14-bit vector of monomial evaluations for each of the 16 vertices in setup. Prepare the 128-bit truth table by lookup, AND and parity with the coefficient word. Use 448 subset XOR updates, then address the 63 gate enables according to the schedule. Allow 20 instructions each for the 128 entries, 448 updates and 63 enables. Selecting a description takes at most 24 candidate tests and three radix extractions followed by table lookup. Even allowing 100 operations each for 27 such steps, 49 tick records, 39 report bits and 32 additional words of checking and counters stays under 40,000 cycles. The 49 tick records include control work that can also be performed during the live ticks. Only simple majority, syndrome, mask and branch selections are needed during live feedforward. Each next-tick selection fits within 100 cycles of the 1,000-cycle tick.
* The remaining 110 microseconds are budgeted for reset and I/O, including a trusted source of 374 fresh bits per new challenge and local control links. For specificity assume at most 50 microseconds for reset and fixed overhead plus up to 4,096 bits at 100 Mbit/s per slot. This covers the random bits, input, matching, gate enables, records and decisions. A fixed handoff switch is included in the transfer tick. No access to a remotely stored first input is needed by the solver. These latencies are assumptions. The verifier's input store, readout meters, classical electronics, and the off-line proof checker are not additional solver qubits.

| Check | Total invocations | Logical CCZ at most | Physical CCZ at most | Deadline including setup |
|---|---:|---:|---:|---:|
| Classical | 4,096 | 16,384 | 114,688 | 5 s |
| Dedicated reproduction | 1,052,672 | 4,210,688 | 29,474,816 | 1,080 s |
| Reciprocal reproduction | 5,140,000 | 20,560,000 | 143,920,000 | 5,400 s |

Each run has n × m × (1 + number of verification shots per answer) invocations. The independent-device variants use eight logical qubits across two devices. For the classical check the logical count is four. Failure to meet timing or isolation invalidates the corresponding performance claim.

## 7. Comparison and reproducibility

[Babbush et al., Sections on verifiability and concrete instances](https://arxiv.org/abs/2511.09124) distinguish efficient answer checking and independent reproduction. The two criteria above apply to a fresh-output relation and a specified expectation value, respectively. [Khattar et al., Section IV B](https://arxiv.org/abs/2510.10967v2) estimate about 800,000 physical qubits for an optimized polynomial-intersection workload under a surface-code model. [Yan, Sections II–IV](https://arxiv.org/abs/2608.15963) proposes a heuristic Clifford-obfuscation test. Neither workload has the present space restriction. The seven-qubit theorem does not supersede either proposal on its own terms. The supplied problem statement and linked papers are the basis of comparison. The public [problem page](https://openrsi.foundation/openrsi-physics/#commons/p/PC-5038) did not expose a separate proposal text in the retrieved view.

The underlying task is one-way [Hidden Matching of Bar-Yossef, Jayram and Kerenidis](https://doi.org/10.1137/060651835). [Kretschmer et al.](https://arxiv.org/abs/2509.07255) demonstrate a different time-separated task with 12 qubits and a much larger classical lower bound. [Gülbahar, Table I](https://arxiv.org/abs/2612.20125) reports superconducting experiments with 10 data qubits and also a 12-qubit storage variant using heralding. These are empirical results on different scoring tasks. Here acceptance is binary and no heralded filtering is permitted.

[Niroula et al., Table II and Appendices A–D](https://arxiv.org/abs/2511.03689) compile a partial-matching streaming problem with explicit edge updates. Their much larger overheads include different noise, gates and a different data model. Here the matching has a compact second input. Their stream requires a separate calculation.

[Anselm et al., Sections 1.2 and 6](https://arxiv.org/abs/2610.05585) use polynomial phase encodings and single-shift matchings, and identify finite-size optimization as an issue. Their Theorem 6.4 starts at 22 variables. This test uses four variables and a different matching ensemble. In fact for a single common shift on four bits, storing relative labels on the six vertices 0,1,2,4,8,15 costs five bits and covers every nonzero difference. Thus simply shrinking the single-shift circuit would not beat seven classical bits. The two cuts, rank estimate (2), finite memory converse and protected circuit together give a matching physical bound for the stated variant.

Run `OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1 python3 -I -B verify_all.py` using only the standard library. The verifier performs exact finite checks and rational tail bounds, rounds displayed upper bounds upward and rejects optimized Python. Its two negative controls deliberately shorten syndrome repetition and overlap gate supports. The captured standard output is in `verification_output.txt`. The computations check the combinatorics, arithmetic, phase compiler, masks, schedules and fault-decoding identities. They do not certify a device, the assumed isolation or optimality outside the stated model.
