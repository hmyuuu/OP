# A classical compiler for the Sun–Vidick block and proximity tests

**PC-13359.** This addresses the supplied question about retaining the local checks with a fully classical verifier. The proposed hash ingredient is used for communication compression and authenticated openings. A separate basis-hiding ingredient certifies measurement.

## Result and scope

**Theorem.** Assume oblivious state preparation (OSP) and collapsing hash functions, secure against polynomial-size quantum circuits with quantum advice. There is a plain-model interactive argument for the QMA protocol of [Sun and Vidick (SV), §§8–10](https://arxiv.org/abs/2606.09588). All messages and the verifier are classical. For input length $n$ and security parameter $\lambda$, the bounds are

```math
  {\rm communication}\le p(\lambda,\log(2+n)),\qquad
  {\rm verifier\ time}\le (1+n)p(\lambda,\log(2+n))
```

for a fixed polynomial independent of the witness size and the running time of the QMA computation. The honest prover runs in quantum polynomial time given polynomially many copies of a valid witness. Both errors are negligible in $\lambda$, with computational soundness. As in the underlying cryptographic theorems, security is for every polynomially bounded family of instances $n\le {\rm poly}(\lambda)$. The resource bounds do not replace an arbitrary power of $n$ by a power of $\lambda$.

Here *direct* has the following concrete meaning. The compiler takes the CSS checks, block partition, logical maps, Hamiltonian predicates and classical proximity verifier used by SV. It replaces the initial quantum register and its block returns by a test of a **single measured word**, and runs the local tests on that word and the prover's reports. The only circuit-to-Hamiltonian reduction is the original one for the QMA instance. The extra game checks measurement behavior independently of the energy predicate. In the two-layer version in §5, the quantum measurement protocol is independent of the instance except for the physical length. Its last confidential message precedes the SV reports and proximity proof. The classical verifier checks the sampled parities and proximity predicates itself on authenticated bits.

The main compilation changes the schedule. A second version in §4 retains the block order and SV's three branches. The main version reveals the entire measured word to the prover early, batches the block reports, and checks all the original prefix/suffix checkpoints with shared random rows. We prove soundness even with this extra information. We use an auxiliary compiled Pauli test and the communication machinery of [Bartusek, Liu and Malavolta (BLM)](https://arxiv.org/abs/2606.10408). We do not claim a simulation of arbitrary quantum returns, a generic compiler for all qIOPs, or a construction from collapsing hashes alone.

In OSP a classical client inputs a private basis bit $b$, learns a bit $s$, and leaves an honest quantum receiver with the state $H^b|s\rangle$ up to negligible error. An efficient malicious receiver's views for the two bases are computationally indistinguishable. Here $H$ is the Hadamard gate.

The assumption replaces the QHE component of [Metger, Natarajan and Zhang (MNZ), Definition 2.13 and Theorem 7.5](https://arxiv.org/abs/2404.19754) by OSP, keeping collapsing hashes. There is a formal implication in this direction. Give a server the encryption of the basis bit, have it homomorphically measure half of a fresh EPR pair in that basis, and have it send back the classical ciphertext of the result. Classical decryption gives the client's bit. Correctness with auxiliary input makes the retained half the corresponding BB84 state, and ciphertext privacy gives basis hiding. This only needs the indicated small evaluation circuit. Independently, [Bartusek and Khurana](https://arxiv.org/abs/2411.04234) construct interactive OSP already from plain trapdoor claw-free functions. No homomorphic evaluation is used below. This is a weakening in required functionality and in the sense of implication, with **no strict separation** claimed.

## 1. Input to the compiler

Write $W=Z,X$ for the computational and Hadamard bases. In both, bit zero labels eigenvalue $+1$. All vectors of bits use addition over $\mathbb F_2$. We use an SV dual-basis test with uniform $W$, a conditionally sampled classical index $j$, and a polynomial-time bit predicate $f_{W,j}$ on $k$ logical measurement outcomes. One means reject. For every logical state on a NO input,

```math
 \Pr_{W,j,\;u\gets{\rm Meas}_W(\sigma)}[f_{W,j}(u)=1]\ \ge g .
 \tag{1}
```

On YES inputs an efficiently obtainable state has rejection probability negligible in $\lambda$. Extra logical wires may be ignored. We give the proof for $g=1/4$, and keep $g$ in the estimates.

**Why this form suffices for QMA.** We recall the standard input theorem used here, [SV, Theorem 5.4](https://arxiv.org/abs/2606.09588), using the circuit construction of [Ma and Natarajan, §§4–5](https://arxiv.org/abs/2509.24390). There is a polynomial list of local bad projectors, each diagonal in one of the two bases. We use only constant locality, so six-local terms from Ma and Natarajan suffice regardless of the five-local notation in SV. In the NO case their sum is at least $\gamma I$ for a known inverse polynomial $`\gamma>0`$. In the YES case a history state has negligible energy for the sum. For clarity, Ma and Natarajan state their completeness theorem for perfect completeness. The bounded-error use in SV follows by first amplifying the verifier on independent copies. Use a threshold halfway between the completeness and soundness promises. Independent valid copies give exponentially small completeness error by concentration. The acceptance effect is the threshold polynomial in commuting single-copy effects on distinct registers. In a tensor eigenbasis on a NO instance each eigenvalue is a classical tail probability for independent trials with individual probabilities bounded by the soundness promise. This gives exponentially small soundness even against entangled inputs. The history superposition satisfies the clock, propagation and initialization terms exactly, and the output term has expectation the rejection probability divided by the number of clock times. The NO analysis only needs bounded soundness. The history state is made coherently by preparing a uniform clock, applying controlled circuit prefixes and writing the good clock encoding. In particular, the reduction requires no ground-state search.

One can start with a real Hadamard/Toffoli verifier by [universality](https://arxiv.org/abs/quant-ph/0301040), pairing each single Hadamard with a Hadamard on an unused wire for the paired gate set in that construction. For a complex input verifier, realification replaces each gate $A+iB$ by $I\otimes A+J\otimes B$, $`J=\left(\begin{smallmatrix}0&-1\\1&0\end{smallmatrix}\right)`$. The extra witness qubit in a $+i$ eigenstate of $J$ works with the original witness. The two eigenspaces implement the verifier and its conjugate and have the same maximum acceptance. Approximate to sufficiently small constant total error before amplification. Choose the amplification parameter at least linear in $n+\lambda$.

Here is an elementary specialization of the two-layer amplification in SV Definition 5.5 that also removes the need to transmit a long final challenge. Let $P_W$ be the product of the good projectors of layer $W$, and let $l\ge 1$ bound the number of terms in either layer. They commute within a layer, so $`(I-P_Z)+(I-P_X)\succeq(\gamma/l)I`$ on NO instances. For two orthogonal projections $P,Q$ (each self-adjoint and idempotent), $`\|P+Q\|\le1+\|PQ\|`$, with equality when both are nonzero. Indeed use the row operator $[P\ Q]$ on ${\rm ran}(P)\oplus{\rm ran}(Q)$. Its two Gram products are $P+Q$ and a block matrix with identity diagonals and off-diagonal blocks $PQ,QP$ restricted to these ranges. Thus $`\|P_ZP_X\|\le1-\gamma/l`$, taking $`0<\gamma/l\le1`$. With $t=\lceil l/\gamma\rceil$ copies, acceptance is the expectation of

```math
 (P_Z^{\otimes t}+P_X^{\otimes t})/2 .
```

Its norm is at most $`(1+e^{-1})/2<3/4`$ on NO instances. On YES instances the union bound within a layer and over copies gives negligible rejection. These are just the two predicates checking the entire selected layer on all copies, with $j$ empty. The rest of the proof also permits the randomized predicates of SV. No assumption of product structure is made on NO inputs.

**CSS data.** Use $M$ physical qubits with checks $`H_Z,H_X`$ satisfying $`H_ZH_X^T=0`$. Put

```math
 C_W=\ker H_W,\quad S_W={\rm row}(H_{\bar W}),\quad
 d_W=\min_{c\in C_W\setminus S_W}|c|,\quad d=\min_W d_W .
```

Here $\bar W$ is the opposite basis and $|c|$ is Hamming weight. Take the logical $W$-Paulis with rows $K_W$ in $\ker H_{\bar W}$, paired by $`K_Z K_X^T=I`$. They are obtained by choosing dual quotient bases by Gaussian elimination. On $C_W$, the map $K_W$ has kernel $S_W$. The CSS encoder fixes logical Pauli signs to be positive. For example, the encoding of computational basis label $u$ is the uniform superposition on $`K_X^T u+S_Z`$. This is efficient by reversible linear algebra. A physical $W$-measurement of an encoded state lies in $C_W$ and its $K_W$ image has the logical $W$-measurement law.

For a uniform row $h$ of $H_W$ assume

```math
 |h|\le w,\qquad
 \Pr[h z=1]\ge \rho\,{\rm dist}(z,C_W)/M ,
 \tag{2}
```

with distance **in bits**. [Dinur, Lin and Vidick, Corollary 3.9](https://arxiv.org/abs/2402.07476), in the form used by [SV, Theorem 2.18](https://arxiv.org/abs/2606.09588), supply explicit constant-rate CSS codes with $w=O(1)$, $d/M,\rho=\Omega(1/\log^3 M)$. One may take conservative known lower bounds for $d,\rho$ throughout. Choose enough capacity for all logical wires. The lengths of the circuits and the code can be padded to depend only on $n,\lambda$, with unused logical wires ignored. For a polynomial-time code generator whose precise output size requires running it, §5 describes how to certify these sizes succinctly.

**Classical proximity test.** For fixed $W,j$ use the SV circuit-value PCPP on the set

```math
 {\cal A}_{W,j}=\{v:H_Wv=0,\ f_{W,j}(K_Wv)=0\}.
```

It has perfect completeness with an efficient proof generator, and acceptance at most $1/2$ on every report farther than $\tau M$ from this set, for every proof. Use [SV, Theorem 2.23](https://arxiv.org/abs/2606.09588) independently $O(1/\tau)$ times with $`0<\tau\le d/(4M)`$ below the theorem's threshold and $1/\tau=O(M/d)$. This costs $O(1/\tau)$ queries and $O(\log T/\tau)$ random bits for circuit size $T$. We charge all the independent coins. An adaptive constant-query base test can be expanded to its entire constant-size binary decision tree for each repetition. Thus the query lists and constant-size decision tables depend only on public data and coins. The circuit uses the logical map on codewords only. As in SV's introduction this incorporates both the prover's energy bit being zero and verification of its claim. For the branch convention of SV Definition 10.2 we simply require both checks together.

## 2. The local test after an early measurement

We first analyze a classical experiment with a physical state $\omega$ fixed before $W$. Measure all of it in basis $W$ to get $y$. Give the prover $W,j,y$ and even arbitrary side information. It supplies a report $x$ in the same blocks as SV and a PCPP $\pi$ before the test coins. Write the partition as $`B_1,\ldots,B_r`$, with maximum size $`m<d`$. Define

```math
 D_i=(x+y)|_{B_i}\quad\text{extended by zeros},\qquad
 y^{(i)}=y+\sum_{a\le i} D_a \quad (0\le i\le r).
```

These are exactly the words seen by the SV local tester when it uses reports on returned blocks and measures the remaining positions in $W$. In particular $y^{(0)}=y$ and $y^{(r)}=x$. Honest block measurements commute across blocks, so early measurement preserves the honest law. We prove soundness afresh for the changed order.

**One logical state for both bases.** Choose a minimum-weight solution $e_W(s)$ to $H_We=s$ for each attainable syndrome, breaking ties deterministically. Define

```math
 L_W(z)=K_W(z+e_W(H_Wz)).
```

This map is used only in the analysis. There exists a single channel $\mathcal D$, independent of $W$, for which

```math
 L_W({\rm Meas}_W(\omega))\ \stackrel{\rm law}=\ {\rm Meas}_W(\mathcal D(\omega)).
 \tag{3}
```

Measure the commuting $Z$- and $X$-stabilizers to get $`s_Z,s_X`$, apply $`X(e_Z(s_Z))Z(e_X(s_X))`$ and decode the code space. Each correction clears its syndrome and commutes with the opposite type of check. To prove (3), pull a logical measurement back through these steps. Before correction the measured logical bits are the eigenvalue bits of the rows of $K_W$, shifted after correction by $`K_We_W(s_W)`$. Their spectral projections and the $W$-syndrome projections commute with all stabilizers. Summing out the opposite syndrome is therefore exact. The joint law of the remaining logical bits and syndrome before correction is the law of $`(K_W z,H_W z)`$ in a physical $W$-measurement. This proves (3) for arbitrary mixed states. Neither the honest prover nor a reduction algorithm has to find the minimum-weight representatives.

**One row tests the entire sequence.** Sample $h$ as in (2) and check $h y^{(i)}=0$ for every $0\le i\le r$. Equivalently check

```math
 h y=0,\qquad h D_i=0\quad\text{for each block touched by }h .
 \tag{4}
```

This uses at most $2w$ bits, from $x,y$ on the support of $h$. There is no loop over the other blocks. In particular, the same row may be used at every checkpoint.

**Lemma.** Suppose $`f_{W,j}(L_W(y))=1`$ but $x$ is within $\tau M$ of ${\cal A}_{W,j}$. The rejection probability of (4) is at least

```math
 \alpha=\frac{\rho\,\min\{d-m,d-\tau M\}}{(w+1)M}.
 \tag{5}
```

*Proof.* Abbreviate $`C=C_W,S=S_W`$. Let $a_0={\rm dist}(y,C)$, $`a_i={\rm dist}(D_i,C)`$ for $i\ge1$. Use $`c_0=y+e_W(H_Wy)`$ and choose nearest $c_i\in C$ to $D_i$. If some $c_i\notin S$ for $i\ge1$, then $`a_i\ge d-|D_i|\ge d-m`$. Otherwise $`c_0+\sum_{i\ge1}c_i`$ is in the same logical coset as $c_0$. A nearest $v\in{\cal A}_{W,j}$ has a different logical label. Their difference is in $C\setminus S$, hence

```math
 d \le |v+c_0+\textstyle\sum_{i\ge1} c_i|
 \le |v+x|+a_0+\textstyle\sum_{i\ge1}a_i
 \le \tau M+a_0+\textstyle\sum_{i\ge1}a_i ,
```

so $`a_0+\sum_{i\ge1}a_i\ge\min(d-m,d-\tau M)`$. By (2) the expected number of failed equations in (4) is at least $`\rho(a_0+\sum_{i\ge1}a_i)/M`$, and pointwise this number is at most $w+1$ times the rejection indicator. This proves (5). $\square$

Take $m\le d/2$ or the smaller blocks already used in SV. Repeat (4) independently $\lceil 1/\alpha\rceil$ times, and run the proximity test. Require every check to pass. For **each** fixed bad $W,j,y$, the probability of rejection for **any** reports is at least $1/2$. Indeed a far report fails the PCPP with this probability, and a near report survives the rows with probability at most $e^{-1}$. For an honest encoded state take $x=y$ and use the honest PCPP whenever $y\in{\cal A}_{W,j}$. The total query count is

```math
 O\!\left(\frac{w(w+1)M}{\rho d}+\frac{M}{d}\right)
   = O(\log^6(2M))
 \tag{6}
```

for the quoted parameters, independent of the number of blocks. All finite uniform choices of non-power-of-two size in the protocol can use bounded rejection sampling with negligible truncation error. Draw from the next power of two up to $\lambda$ times per choice, rejecting the execution if none is in range.

This gives a sharp threshold for unrestricted partitions in the following sense. A block containing the support of a weight- $d_W$ logical word can be changed by that word while passing every parity check, even with exact codewords at both ends. A predicate distinguishing the two labels can then accept the changed report. Only checking the two endpoints would also allow a logical change split across many small blocks. The intermediate SV checks matter in this experiment.

## 3. Producing the measured word with a classical verifier

We give the full soundness argument for the particular measurement interface we need. It uses the Pauli braiding part of [BLM, Protocols 2–4 and Lemma 49](https://arxiv.org/abs/2606.10408), originating in [MNZ](https://arxiv.org/abs/2404.19754). There is no mixed-basis test. The extraction below uses an exact intertwining for one basis and a squared-norm estimate for the other.

First allow polynomial-length classical messages. By [BLM, Definition 38, Remark 39, Theorem 40 and Claim 41](https://arxiv.org/abs/2606.10408), OSP gives a blind classical delegation protocol. For a fixed public circuit and private classical input, the honest classical output at the client is correct up to negligible error with arbitrary entangled reference. For any efficient server the marginal server states at the end, including its transcript, for any two same-length private inputs are computationally indistinguishable. The rounds are polynomial in $\lambda$ and circuit depth. We use only these guarantees, in particular no honesty guarantee for delegated answers of a malicious server.

Use one padded circuit for all the following hidden Alice questions. Honest input registers are the encoded state and $M+1$ EPR halves, with the other halves reserved for Bob. Alice and Bob denote successive stages of **one** prover. Run Alice by blind delegation and recover her classical answer at the verifier. Only then send the clear Bob question. A basis question $W$ always has the same format with answer $v\in\mathbb F_2^M$. Honest Bob measures the last $M$ halves in $W$. The verifier chooses the two modes with equal probability.

* **Data.** Alice teleports the encoded state through the last $M$ pairs by parallel Bell measurements, returning corrections $p,q$ in the convention $X(p)Z(q)$. Send Bob an independent uniform $W$. After receipt of $v$ form

```math
     y=v+p\ \ (W=Z),\qquad y=v+q\ \ (W=X).
```

  Only now release the data to the prover for §2. The teleportation identity gives precisely the desired measurement law for the honest prover up to negligible error.
* **Calibration.** Sample independent uniform $a,b\in\mathbb F_2^M$. Write $`Z_a=Z(a),X_b=X(b)`$ for honest Pauli strings. If $a\cdot b=0$, Alice measures these two commuting reflections jointly, reporting eigenvalue signs. Ask Bob a uniform $W$ and compare the corresponding sign with $(-1)^{a\cdot v}$ for $Z$ or $(-1)^{b\cdot v}$ for $X$.
  
  If $a\cdot b=1$, choose one of the six lines uniformly, then one of its three cells uniformly, independently of Alice's answer. Alice is told the line and $a,b$, and reports three signs. The grid below uses an extra pair, with $`Z_*,X_*`$ acting on its first half. Tensor factors on different systems commute.

```math
  \begin{array}{ccc}
     A=Z_* & B=Z_a & C=AB\\
     D=X_b & E=X_* & F=DE\\
     G=-AD & H=-BE & I'=-CF
  \end{array}
```

  Line products are $+1$ on rows and $-1$ on columns. Within a line the entries commute. Enforce the product by computing the third answer from the first two. For cells $B,D$, Bob just gets $Z,X$, respectively, and his sign is computed by the same parity rule. Otherwise he gets $a,b$ and the cell, without the line, and returns its sign. Accept on agreement. The honest observables are real symmetric and give agreement on EPR pairs.

All data and calibration messages are padded as necessary **before** the clear Bob question so that no branch is leaked by their lengths. After missing or ill-formed answers one may fill defaults and run to completion, charging any explicit abort as rejection. Every indicated joint Pauli measurement can be implemented by a constant number of sequential controlled-string measurements. Fan out each control coherently by a CNOT tree, use parallel controlled one-qubit factors with the global Pauli phase on the control, then undo fanout and read the control in the Hadamard basis. This gives logarithmic depth per string, including overlapping strings measured sequentially. Private question bits can be fanned out in the computational basis and used to select local factors, signs and whether to do Bell measurements, all within polylogarithmic depth. Preparing the encoded witness belongs to the prover outside delegation.

### Calibration estimate

Dilate all Bob response measurements to efficient projective measurements on a common space with fresh ancillas. Write $P_u^W$ for the projections for a basis answer and

```math
 Z'(a)=\sum_u(-1)^{a\cdot u}P_u^Z,\qquad X'(b)=\sum_u(-1)^{b\cdot u}P_u^X .
```

These are exact representations separately within either basis. Write $\xi$ for the post-Alice marginal in data mode, prior to Bob, and $`\|T\|_\xi^2={\rm Tr}(T^\dagger T\xi)`$. If calibration rejects with probability $\delta$ conditional on calibration, then

```math
 {\mathbb E}_{a,b}\|Z'(a)X'(b)-(-1)^{a\cdot b}X'(b)Z'(a)\|_\xi^2
 \le 104^2\delta+{\rm negl}(\lambda).
 \tag{7}
```

Here are details to make the robustness and the computational use of blindness explicit. For fixed $a,b$ and a line $\ell$, let $\xi_\ell$ be the post-Alice marginal for that question and let $\delta_\ell$ be the mean mismatch probability over the cells on that line. In the joint state keeping Alice's classical signs, the distance of a Bob reflection $R$ from its reported sign is $2\sqrt{p_R}$ where $p_R$ is that cell's mismatch probability. On this state a product of two Bob reflections differs from the signed third by norm at most $`2\sum_{\ell\ {\rm cells}}\sqrt{p_R}\le 6\sqrt{\delta_\ell}`$, by telescoping against the commuting classical signs. This works in either order.

The resulting norm of the difference of **Bob-only** words transfers to $\xi$ with negligible additive error. Indeed its square for a difference of two signed unitaries is two minus twice the real part of a unitary expectation, efficiently measurable by a Hadamard test. The same observation applies to differences with a common suffix. For any difference $T$ of two signed words, and any Bob reflection $R$ from line $\ell$,

```math
 \|TR\|_\xi\le\|T\|_\xi+4\sqrt{3\delta_\ell}+{\rm negl} .
 \tag{8}
```

Transfer both norms to the line state, replace the rightmost reflection by its classical sign using $`\|T\|\le2`$, and remove the sign from the norm. This is the needed control for right multiplication. No transfer conditional on a hidden answer is used. The negligible errors can be uniform over $a,b,\ell$ and the bounded word choices by nonuniform security, since otherwise an offending sequence of questions and words can be hardwired. Taking square roots preserves negligibility.

For odd $a\cdot b$ use the grid letters for **Bob's** reflections, with $B=Z'(a),D=X'(b)$. Each step below is an estimate in the state-dependent norm.

```math
 ADBE\ \sim\ -GBE\ \sim\ GH\ \sim\ I'\ \sim\ -CF\
 \sim\ -ABF\ \sim\ -ABDE .
```

The six line substitutions use each line once. Strip the common left $A$ and cancel the final $E$ using (8) on $(DB+BD)E$ and $E^2=1$. There are four uses of (8), two for suffix $BE$, one for $F$ and one for this cancellation. With $\delta_{a,b}$ the mean of the six $\delta_\ell$, the total is at most

```math
 (36+16\sqrt{18})\sqrt{\delta_{a,b}}+{\rm negl}
 \le 104\sqrt{\delta_{a,b}}+{\rm negl}.
```

For even $a\cdot b$ both products approximate the same product of Alice signs, giving the commutator bound $8\sqrt{\delta_{a,b}}+{\rm negl}$ by the same two-sign calculation. Squaring and averaging proves (7).

### Extracting the two distributions

Define an isometry on Bob's space by

```math
 V=\sum_u |u\rangle\otimes X'(u)P_u^Z .
```

It is isometric by orthogonality of the first register and completeness of the $Z$-measurement. It intertwines that measurement exactly. For the other basis, the group law for $X'$ and Fourier orthogonality give

```math
\begin{aligned}
 \|VX'(b)-(X(b)\otimes I)V\|_\xi^2
 &=\sum_u\|P_u^Z X'(b)-X'(b)P_{u+b}^Z\|_\xi^2\\
 &= {\mathbb E}_a\| Z'(a)X'(b)-(-1)^{a\cdot b}X'(b)Z'(a)\|_\xi^2 .
\end{aligned}
```

The first line follows by factoring $X'(u)$ on each output slice, the second by expanding the projections in characters. A second Parseval identity in $b$ changes the average of the left side to
$`\sum_v\|VP_v^X-(\Pi_v^X\otimes I)V\|_\xi^2`$, where $\Pi_v^W$ are the ideal physical basis projections. This is a bound on full answer amplitudes, without a factor $2^M$.

Let $\xi_{p,q}$ be Bob's subnormalized states conditional on the two classical correction strings, so $`\sum_{p,q}\xi_{p,q}=\xi`$. Define a physical state

```math
 \omega=\sum_{p,q} U_{p,q}\,{\rm Tr}_{\rm aux}(V\xi_{p,q}V^\dagger)\, U_{p,q}^\dagger,
 \qquad U_{p,q}=X(p)Z(q).
```

This is one state before the independent basis choice. It does not require honest corrections or independence between corrections and Bob. Its measurement law is the ideal law above with the same classical bit flips as in data mode.

Let $\beta$ be the probability, in data mode, of $`f_{W,j}(L_W(y))=1`$ with the actual answers. Purify each $\xi_{p,q}$ with its subnormalization and stack the output vectors in orthogonal slots labelled by $p,q,W,j,v$, weighted by square roots of the question probabilities. The actual vectors use $VP_v^W$, the ideal ones $(\Pi_v^W\otimes I)V$. The squared distance of the stacks is at most $104^2\delta/2+{\rm negl}$ by (7), since $Z$ has zero error. Restricting to labels with a bad corrected outcome contracts this distance. By (1) and (3) the restricted ideal stack has norm at least $\sqrt{g}$. Thus

```math
 \sqrt g\ \le\ \sqrt\beta+104\sqrt{\delta/2}+{\rm negl} .
 \tag{9}
```

Although the selection of bad slots uses a possibly inefficient coset decoder, this last step is purely mathematical. The computational indistinguishability tests used in (7) involved only efficient Bob words.

## 4. Soundness before compression and a first succinct implementation

Run §3 with a polynomial-length classical transcript, followed in data mode by §2 with the computed $y$ and the full classical report and proof. Choose any fresh index $j$ conditionally on $W$, independently of the measurement transcript, and make it available before the report. There is no secrecy requirement after the last Bob answer, apart from freshness of the local test coins after the report. In particular the preceding verifier randomness may then be disclosed. Even disclosure of arbitrary auxiliary data at that point cannot increase the conditional survival bound in §2.

For a total strategy with default answers on abort, write $R$ for the rejection probability. Then $R\ge\delta/2+\beta/4$. By Cauchy–Schwarz in (9),

```math
 R\ \ge\ \frac{g}{104^2+4}-{\rm negl}
 \ \ge\ \frac{1}{43280}-{\rm negl}.
 \tag{10}
```

An early abort counted as rejection cannot improve acceptance. Honest rejection is negligible by the two-layer test, the encoded measurement law, and the correctness of blind delegation. Only the measurement step has more than constantly many rounds, bounded by ${\rm poly}(\lambda,\log M)$.

Already this gives a **black-box route to the claimed parameters**. Apply [BLM, Theorem 18](https://arxiv.org/abs/2606.10408) to this classical interactive protocol with public input the original instance and a fixed machine description, and inverse-polynomial error, say $1/\lambda^2$ for sufficiently large $\lambda$. We only use its acceptance-probability guarantee, allowing abort as rejection. Its hypotheses are succinct collision-resistant commitments and state-preserving succinct NP arguments of knowledge, both from collapsing hashes, plus OSP for an entirely classical verifier. The theorem preserves honest completeness up to negligible loss and increases achievable acceptance by at most $O(1/\lambda^2)$. Its costs for $s$ rounds are $`s\,{\rm poly}(\lambda,1/\epsilon)`$ bits and $s(1+n){\rm poly}(\lambda,1/\epsilon)$ verifier time, with a fixed polynomial. Here the simulated oracle reads are precisely (4) and the proximity queries. This proof of existence does not require a composition theorem for a compressed verifier followed by another protocol.

### Variant retaining the SV message order and three test branches

Here is a more literal option if the order of the local tests is important. Preserve the block order of [SV, Definitions 8.6–8.7, 9.4 and 10.2](https://arxiv.org/abs/2606.09588). Use the very same measurement stage through Bob's full basis answer. This time the verifier keeps the corrected word private and sends $`y|_{B_i}`$ in place of the returned quantum block, receiving $`x|_{B_i}`$ before sending the next block. This replacement works for the honest prover because its only needed action on a returned block is measurement in $W$. After the last report send $j$, receive the claimed bit $`b_*`$ and its proximity proof, now for the set of codewords with predicate $`b_*`$. In data mode choose one test with probability $1/3$ each.

1. Test a checkpoint by (2) on $y^{(i)}$, with probability $1/2$ on zero and $1/(2r)$ on each $1\le i\le r$. Use at least one fresh row.
2. Check the PCPP for the claimed value.
3. Require $`b_*=0`$.

The hidden stopping test can be scored at the end because the measured suffix and each prefix report are immutable. The continuation through all rounds is identical up to any chosen checkpoint, and later messages cannot change its score. All test choices and coins can be sampled after the messages.

For a fixed bad outcome in (9), a claim $`b_*=1`$ loses with probability at least $1/3$, and a claim $`b_*=0`$ with a far report loses with probability at least $1/6$. For a claim $`b_*=0`$ with a near report, (5) says that a random row fails at **some** checkpoint with probability at least $\alpha$. Independently selecting a checkpoint catches at least one such failure with probability at least $\alpha/(2r)$. Hence conditional rejection is at least

```math
 \kappa=\min\{1/6,\alpha/(6r)\},\qquad
 R\ge\delta/2+\kappa\beta/2\ge \frac{g}{104^2+2/\kappa}-{\rm negl}.
```

This is inverse polylogarithmic for the SV parameters. Take $\kappa_0$ to be a conservative inverse-polylogarithmic lower bound on $\kappa$ computed just from the padded size bounds, without generating the code. With $r={\rm polylog}(M)$ returns, use BLM Theorem 18 with $\epsilon=\kappa_0/\lambda^2$. Repeat sequentially $\lceil\lambda/\kappa_0\rceil$ times. The costs still have the claimed form and both errors are negligible by the argument of §6. Thus even the single-checkpoint rule suffices. The batched version removes the loss from sampling a checkpoint and the $r$ separate payload deliveries. Neither analysis needs to assume that the prover actually lacks information about the unreleased suffix.

## 5. Keeping the SV queries outside communication compression

Return to the batched version. Here the verifier actually receives the local openings in the clear. We separate the cryptographic work for the quantum register from the instance-specific checks.

The short prefix delivers the mode and, for data, $W,y$ to the prover. Its result is later certified by a calibration proof or a classical basis and Merkle root for $y$. A generic claim about the distribution of a root would be insufficient to justify continuing with its holder. We describe the cut in the [BLM §5.4 compiler](https://arxiv.org/abs/2606.10408) and give the reduction for the continuation explicitly.

### Ingredients used as theorems

We spell out the security interfaces. They are the cryptographic inputs to this proof.

1. A collapsing hash is a keyed compressing function for which measuring an input after measuring its hash is computationally undetectable in the collapsing experiment. We use the standard consequences in BLM §3.3–3.4, Claim 9 and Definition 11. There are succinct collision-resistant commitments and a classical succinct state-preserving argument of knowledge for NP. For a relation of time $T'$ and statement length $N'$, the latter communicates ${\rm poly}(\lambda,\log T')$ bits with verifier time $\widetilde O(N')+{\rm poly}(\lambda,\log T')$. For any inverse-polynomial tolerance $e$ its polynomial-time extractor simulates the transcript and residual prover, including an arbitrary reference, within computational error $e$, returning a valid witness on acceptance except with unconditional probability $e+{\rm negl}$. It has efficient honest proving given a witness. For conventional NP soundness, the same bound with arbitrarily small inverse-polynomial $e$ suffices.
2. We use the chosen-input committed secure function sampling (SFS) step of BLM Definition 19, Lemmas 20–21 and §§5.4–5.5, with their Theorem 14 to make it classical. If the verifier has a short private seed $s$ and the commitments to a string $m$ known to the prover, the prover obtains $F(s,m)$. As in that compiler the string may be a tuple committed componentwise. Against a QPT prover, the interaction can be simulated up to inverse-polynomial error allowing abort, with the simulator receiving the actual function value on the committed preimages in place of access to the secret seed. The guarantee includes the generating environment's reference and the verifier's private input, so a subsequent efficient experiment can use these. The cost is a fixed polynomial in the security parameter, inverse tolerance and private input length, with the verifier time also multiplied by the short program-description length, allowing the public commitment list as in BLM §5.4. This is the per-message simulation used in their Lemma 25. We need no privacy after all prefix messages have been committed.
3. Use binary Merkle trees with fixed arity, length and position conventions, padding to powers of two and distinct encodings of leaf bits. The root of a known word and a valid path to a different bit at a fixed location yield a hash collision by descending from the equal root to a node with unequal children. The same argument applies to two different words with one root. This is an efficient reduction when the original word is available. We ensure precisely that availability below. Hash keys are sampled independently of the initial prover advice.

### Protocol

* **Public dimensions.** Use padded sizes computable from the input length, or have the prover supply the binary sizes $M,k$, proof lengths and any other needed bounds, with a succinct NP argument for the deterministic size computation from the input. In the latter case the verifier checks format and magnitude against public polynomial caps first. Include any needed $W$-specific proof size by padding to a common maximum. All algorithms below are fixed uniform programs. Their running-time bounds have short binary descriptions.
* **Measurement only.** Run §3 up to and including Bob's response with the BLM message compilation. More explicitly, use a private $\lambda$-bit seed expanded by a quantum-secure pseudorandom generator as in BLM §5.4. Pad to fixed rounds with dummy messages, starting and ending with prover messages. For each long prover message $m_i$, obtain $`c_i={\rm Com}(m_i)`$ and a state-preserving succinct argument of knowledge of its preimage. For each intervening verifier message use chosen-input committed SFS on its program $`F_i(s,m_1,\dots,m_i)`$. This program reconstructs the prefix verifier from the seed and earlier messages. No program in this step needs the input circuit, check matrices, or PCPP. After Bob's final commitment and knowledge argument, use one **last SFS** to deliver to the prover a padded string giving the mode and, for data, $W,y$, calculated from the committed transcript. The verifier keeps the seed secret for one more step. This last use has the cost of one additional verifier message in BLM (equivalently append a dummy last prover message).
* **Reports.** Send a fresh Merkle key. The prover sends a root $U$ for the fixed-length concatenation of $x,\pi$ and proves knowledge of the word under that root by the NP primitive. Use a dummy word on calibration. Use the two-layer form of §1, so there is no $j$ to send. For randomized predicates instead include $j$ in the final SFS payload, sampled with a disjoint portion of the expanded private tape. Pad the proof to a common upper bound. Reveal the short seed for generating this challenge only with the prefix seed after $U$ (one may use the prefix seed itself with fixed tape offsets).
* **Authenticate the result.** Only **after** this knowledge argument reveal the prefix seed and a fresh independent Merkle key for $y$. The prover announces either calibration success, or data with $W$ and a Merkle root $Y$. Require a succinct state-preserving argument of knowledge of a transcript opening every $c_i$ for which deterministic replay with that seed gives exactly this announcement. For data the replay computes the corrected word and its root under the fresh key. For calibration it must pass the selected test. This is the BLM final output argument with a short specified output. It never needs the report or its proof as a witness. End on calibration success.
* **Local verification.** Only now send independent fresh coins for (4) and the PCPP tests. Have the prover supply the row supports, block indices and the PCPP query addresses and decision tables, with a succinct NP argument that this list is exactly the deterministic output of the public query generator on the input, basis and coins. Include any public challenge seed in that computation. This is a computation about addresses and local rules only, with **no** witness word or PCPP in the computation. The verifier requests or accepts the listed bit openings under $Y,U$, checks the paths and runs (4) and the local decision tables itself. It enforces the prescribed lengths, indices and number of answers and rejects on any failure. If query generation is already sufficiently fast it may be run by the verifier directly.

The coins for rows, including a polynomial-in- $\lambda$ truncation bound, and the PCPP coins have short total length by §2. A row with support on several blocks only needs the indices of those blocks. Even when the reduction to the dual-basis problem is expensive, the deterministic query generator has polynomial running time in $n+\lambda$. Its description consists of a fixed program, the actual input and short parameters. The prover can generate its entire computation and the NP argument efficiently.

### Why the continuation is sound

Use the per-message hybrids of BLM Lemma 25 **through the last output proof**, retaining the later local interaction as part of the distinguishing experiment. Here are the details that matter for this use.

* In chronological order substitute the state-preserving extractor for each message preimage argument, storing its classical $m_i$. On a rejecting transcript reject. On acceptance without a valid preimage charge the extraction error. Replace the following SFS by its simulator, using the actual verifier message on the stored preimages. These replacements apply before proceeding to the next message. The environment can keep the seed, classical preimages, public keys and all other reference registers. Subsequent real protocol steps, including seed revelation, Merkle verification and the final decision, are efficient continuations. The original verifier need never provide its seed to the simulator during the prefix. A reduction playing the long-message protocol forwards the extracted messages and supplies the returned verifier messages to the SFS simulators.
* Simulate the last SFS using the long verifier's final payload. Extract the word under $U$ **before revealing the seed**. The same state-preservation guarantee applies with the earlier records retained as reference. Now use the stored seed in the hybrid to replay the long computation. At this stage replace the output proof by its state-preserving extractor. On acceptance its opening transcript equals the stored one except for extraction error or a collision in some $c_i$. Both candidate preimages are present in the same efficient experiment, so the collision-resistance argument applies even to a prover with quantum memory. Thus on surviving data transcripts $Y$ is the root of the **actual corrected** $y$ computed using the stored messages, and $W$ is the actual basis. Surviving calibration transcripts really passed. The witness from the final argument is essential to this step.
* Adaptive public statements are covered by the auxiliary-input guarantee, or by hardwiring a worst statement and its conditional advice in the nonuniform formulation. Except for NP soundness error the public size and query computations are correct. Except for a Merkle collision all valid openings equal the bits of the stored strings. This holds regardless of the later prover state, even if it supplies only a selected subset of valid openings and aborts otherwise. In particular, no rewinding for each queried bit or conditioning on successful extraction is involved.
* For $s_0$ prefix rounds choose all simulation and extraction errors sufficiently small inverse polynomials so their total is $O(1/\lambda^2)$, for example use per-step distinguishing and failure budgets $1/(\lambda^3(1+s_0)^2)$ and the corresponding internal precisions in BLM. The number of steps and inverse precisions are bounded by fixed polynomials in $\lambda,\log M$. This is sequential composition of the BLM message simulators and the NP extractors, each acting on the current prover with the rest retained, without nested extraction of earlier rounds. The cost is polynomial. Every collision argument is made in an efficient hybrid with forward-generated records. For the prefix commitment key, the reduction can take the public key from the collision experiment, as the extracted-message simulation does not use a trapdoor.

There is one subtlety about pseudorandomness. First perform those hybrids **with** the seed. Upper bound acceptance by stopping the hybrid just after extracting the word under $U$, before seed disclosure. On surviving executions simply compute the real calibration result, or evaluate the two local tests with fresh coins directly on the stored $y,x,\pi$. The preceding argument shows the probability in this experiment dominates actual acceptance up to the stated errors. Later aborts only reduce acceptance. All prefix messages to this stopping point are simulated from the long verifier's outgoing messages, including the last payload, without needing its seed.

The stopped experiment is an efficient bit test of an external random tape. It runs the long verifier on that tape, feeding each response to the corresponding simulator. It can therefore replace the expanded tape by true random coins up to negligible error, **without** disclosing a seed of a supposedly uniform tape or computing $L_W$. The simulated QPT prover interacting with this long verifier receives only the prescribed messages and sends the stored report and proof. It is a strategy of §4, possibly with additional aborts. The earlier size proof can be simulated locally beforehand, rejecting wrong sizes except for its soundness error. Equation (10) now bounds acceptance. This explains why both the final SFS payload and the ordering of the seed disclosure were specified.

Honest correctness follows by the same stopped experiment with honest commitments and SFS correctness. The last payload lets the honest prover form its report and PCPP before disclosure. For each actual seed the later replay proof and Merkle openings are honest on successful executions. Honest local success on the expanded tape differs negligibly from that on a uniform tape by the efficient test just described. The use of pseudorandomness can change a completeness probability negligibly, which suffices.

## 6. Costs, amplification and comparison

For the explicit version, the measurement prefix and replay argument use only a fixed polynomial in $\lambda,\log T$ bits, including the commitment list and BLM auxiliary protocols. Here $T$ is a polynomial upper bound on the sizes and generation times of all underlying objects. The two additional kinds of short NP statements are preimage statements and statements certifying dimensions or query generation. The latter include at most the original $n$ bits plus short parameters and lists. The verifier processes $O(\log^6(2M))$ openings, each costing $O(\log T)$ sibling digests. An NP invocation for a long computation can always include the locally available public padding $1^{n+\lambda}$ to keep its relation polynomially balanced. No padding has to be transmitted. Even charging a quasilinear scan for each invocation gives total communication ${\rm poly}(\lambda,\log T)$ and verifier time $(1+n){\rm poly}(\lambda,\log T)$ per execution. Program descriptions and $\log T$ suffice, since the prover performs the long deterministic computations. We have $T\le(n+\lambda+2)^{O(1)}$ for each fixed QMA verifier. The fixed compiler, delegation depth, explicit query count and universal NP protocols determine the exponents of the succinct bounds. Constants depending on a fixed verifier can equivalently be handled by retaining $\log T$ and the program length as parameters. All long messages, SFS computations, witness preparations, classical proofs and trees cost the honest prover only polynomial time.

For the ordered variant, after compression the per-execution rejection bound is at least $c\kappa_0$ for some absolute $`c>0`$ and sufficiently large $\lambda$. Its repetition count thus gives soundness at most $\exp(-c\lambda)$ by the conditional argument below.

Both batched implementations have eventual soundness at most $1-1/100000$ per execution by (10) and the vanishing compilation loss. Repeat sequentially $\lambda$ times with fresh randomness, requiring every execution to accept. For soundness, a residual state after any successful prefix is allowed as polynomial quantum advice, regardless of whether the state is easy to prepare. An excessive conditional probability at some position infinitely often would give a one-execution nonuniform strategy by hardwiring that position and its conditioned advice. Thus the all-success probability is at most $(1-1/100000)^\lambda$ eventually, taking the slack in the constant. For completeness the union bound suffices. Use fresh witness copies for the honest repetitions. This proves the theorem.

**What is gained.**

* [SV §1.4 and Definition 10.2](https://doi.org/10.4230/LIPIcs.CCC.2026.4) motivate a direct classical compilation. The new local estimate (5) replaces round-by-round extraction here. It is a bound for shared rows on a **measured** word, and does not assert the same bound for an arbitrary original quantum interaction. It handles early disclosure of the full measured word, removes the need for any efficient error decoder, and charges no factor for the number of returned blocks. The honest verifier still has a classical proximity test on codewords, including the energy predicate.
* [BLM, Theorem 55](https://doi.org/10.1007/978-3-032-25336-1_16) already give classical succinct QMA arguments with these assumptions and asymptotics. Their QMA construction tests mixed bases and evaluates a Hamiltonian predicate on corrected outcomes. Here their cryptographic machinery and pure-basis calibration are reused. The instance-specific soundness proof is (3)–(5) on SV's reports and proximity proof. The two-basis isometry gives (9) using only the pure questions. The result concerns the route to the argument, with no priority claim for the general feasibility or complexity bounds. The prefix still processes polynomial-size words internally. The honest prover still performs polynomial work and participates in auxiliary rigidity tests.
* [Bartusek and Malavolta, Theorem 1.1](https://arxiv.org/abs/2609.35633) use collapsing hashes alone with quantum communication. [Chiesa and Hu, Theorem 8.1 and Appendix A](https://arxiv.org/abs/2609.37429) directly compile public-query qIOPs in the quantum random oracle model using quantum commitments and a quantum verifier. Here the verifier is classical and the oracle is absent. We use the schedule special to common-basis SV measurements. We do not obtain their generality or remove OSP. A requirement of **only** collapsing hashes, or of *no* auxiliary compiled nonlocal test at all, would be stronger than the stated QHE-replacement question and is left open by this proof.

## 7. Reproduction and limits of verification

Run **python3 verify_all.py** with Python 3. The accompanying output records the deterministic finite checks. The verifier exhausts $2^{18}$ word pairs for each of two bases and two block sizes on the nine-qubit Shor code. It compares all checkpoint failures to the batched equations, checks both rejection bounds, verifies (3) as operator equalities, and checks the two Fourier identities for three small projective measurement examples. Five negative controls require rejection of false statements concerning endpoints, oversized blocks or a flipped grid sign. They do not certify asymptotic cryptographic security, the imported coding and PCPP theorems, or the general proof. The argument above states the external inputs and supplies the compilation and soundness reductions.

