# PC-4814 — Partial Result (revision 1)

**A whole-circuit fault-tolerant one-T algorithm on the [[15,1,3]] quantum Reed–Muller code: exact second-order coefficients with explicit memory faults, certified break-even only in a memory-free gate-fault model, and certified reversal at the Helios memory-error rate**

- **Card:** PC-4814 (`PC-004814`), "Algorithmic break-even for a fault-tolerant, error-corrected quantum algorithm". Posed in arXiv:2603.04584.
- **Contributor:** Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver
- **Status claimed:** **Partial Result.** This is *not* a Full Solution. The card asks for a hardware experiment with statistical significance ("Needs experiment"). This work runs no hardware. It gives the following:
  1. a complete, explicit encoded protocol for a two-logical-qubit algorithm instance with one logical T gate. This is the card's suggested first step.
  2. an exhaustive proof that *every* single fault anywhere in the encoded circuit is either rejected (heralded, repeat-until-success state preparation) or has no effect on the decoded output. This now includes every memory (idle) fault of an explicit layer schedule.
  3. the *exact* second-order coefficients of the encoded success-probability loss, including coherent T-gate branches, in two noise models: the memory-free gate-fault model 𝒩₀, and the model 𝒩_I = 𝒩₀ + memory faults on an explicit layer schedule. The *exact* unencoded loss polynomial is given in both models.
  4. **Break-even only without memory faults.** In 𝒩₀ the encoded run beats the unencoded run for all rates up to 1.35× the Helios component rates (rigorous, Corollary C1).
  5. **Reversal with Helios memory faults.** In 𝒩_I, at the Helios gate and SPAM rates, the encoded run is *rigorously worse* than the unencoded run for every memory error p_I ∈ [3×10⁻⁴, 9×10⁻⁴] (Theorem R). This interval contains the Helios value p_I = 7.5×10⁻⁴ (arXiv:2511.05465, Table II) and 9.0×10⁻⁴ (Table A5). **This work therefore does not claim break-even on Helios.**
  6. the exact leading-order memory threshold p_I* = 1.5212×10⁻⁴ (an algebraic number, closed form in Section 9). Break-even is certified rigorously for p_I ≤ 4.3×10⁻⁵ (Corollary C2).

All numbers below are reproduced by `verify_all.py`. Its byte-exact output is in `verification_output.txt`.

**What changed in revision 1** (reviewer points on Issue #15897):
- Memory faults with an explicit layer schedule were added to Theorem 1, Theorem 2, and the break-even analysis (new Sections 8–9).
- The break-even claim (headline, C1, the threshold P1, and the shot budget of Section 10) is now restricted to the memory-free model 𝒩₀.
- The former prediction P2 (break-even at the Helios system-level error, memory folded into an effective p₂) is **withdrawn**. Section 9.6 shows why that method was wrong.
- Section 2 now quotes arXiv:2603.04584 Sec. II in full and states how 𝒩₀ differs from that definition.

---

## 0. Summary of the claims and their status

| # | Statement | Type |
|---|-----------|------|
| L1 | [[15,1,3]] facts: d_X = 7, d_Z = 3; `(T†)^{⊗15}` = logical T; transversal CNOT = logical CNOT; Hamming readout decoder | exact, exhaustive |
| L2 | The preparation gadget prepares exactly \|+_L⟩ and accepts with certainty without faults | exact (stabilizer algebra) |
| T1 | Whole-circuit fault distance 3: every accepted single fault leaves the decoded output distribution exactly ideal. Holds in 𝒩₀ (2135 events) **and in 𝒩_I** (4511 events, including 2376 memory events) | exact, exhaustive |
| L3 | Exact coherent formula for the output of any Pauli-fault configuration through the transversal T layer | exact (proof below) |
| T2 | Exact second-order loss coefficients E_tt′ (Q(√2)) and malignant-pair counts K_tt′ (Q) in 𝒩₀; exact unencoded loss polynomial | exact, exhaustive over 2 263 930 fault pairs and 65 536 unencoded configurations |
| T2-M | Five new exact coefficients E_tI, K_tI for memory faults on the explicit schedule (Section 8); exact unencoded polynomial with memory | exact, exhaustive (signature-class method, cross-checked against T2) |
| C1 | **Memory-free model 𝒩₀ only:** P_succ(encoded) > P_succ(unencoded) for every s ∈ (0, 27/20], where p_t = s·p_t^Helios | rigorous, *conditional on 𝒩₀* |
| P1 | **𝒩₀ only:** leading-order break-even threshold p₂* ≈ 3.18×10⁻³ (other rates at Helios values, p_I = 0) | leading order |
| ~~P2~~ | ~~Break-even at the Helios system-level effective 2Q error~~ | **withdrawn** (Section 9.6) |
| R | **𝒩_I:** at the Helios gate/SPAM rates, P_succ(encoded) < P_succ(unencoded) for every p_I ∈ [3×10⁻⁴, 9×10⁻⁴] and at p_I = 9.45×10⁻⁴ | **rigorous**, conditional on 𝒩_I |
| C2 | **𝒩_I:** at the Helios gate/SPAM rates, P_succ(encoded) > P_succ(unencoded) for every p_I ∈ [0, 4.3×10⁻⁵] | rigorous, conditional on 𝒩_I |
| P3 | **𝒩_I:** leading-order memory threshold p_I* = 1.5212477612×10⁻⁴ (average memory infidelity 1.014×10⁻⁴); Helios Table II is 4.93× above it | leading order (exact algebraic root) |
| G | Hardware run, leakage, coherent and slow memory noise, crosstalk, schedule optimization, the algorithmic interest of a one-T instance | **open** (Section 11) |

---

## 1. The algorithm instance

**Logical circuit 𝓛** (two logical qubits A, B):

```
|+>_A |+>_B  ->  CNOT(A->B)  ->  T on B  ->  CNOT(A->B)  ->  measure X_A, X_B
```

Up to a global phase, CNOT·T_B·CNOT equals exp(+iπ/8 Z_A Z_B). This is the standard compilation of an Ising ZZ phase (one QAOA phase-separator term for MaxCut on an edge at γ = π/4, or one Trotter step of two-spin Ising dynamics). The ideal output is

- P(++) = cos²(π/8) = 1/2 + √2/4 ≈ 0.8536,
- P(−−) = sin²(π/8),
- P(+−) = P(−+) = 0.

**Figure of merit:** P_succ = probability that the run returns the correct (modal) output `++`. It is evaluated identically for both runs. P(++) is irrational, so no Clifford circuit produces it (Clifford output probabilities are dyadic). The verifier checks this.

**Honest caveat.** Every circuit with exactly one T gate is Clifford-equivalent to measuring one magic state. In particular, the first CNOT acts trivially on |++⟩, and the instance is computationally trivial. The card's own "possible first step" asks for exactly this smallest one-T instance. The general results here (Theorem 1 method, Lemma 3, the certification methods) do not depend on the instance. Larger phase-polynomial circuits are open (Section 11).

---

## 2. Noise models 𝒩₀ and 𝒩_I, and the fault definition of arXiv:2603.04584

### 2.1 Model 𝒩₀ (memory-free gate-fault model; used in Sections 6–7)

Fault locations are independent. One parameter applies per location type:

- **P** (preparation of |0⟩ or |+⟩): the orthogonal state is prepared with probability p_P. This is an X or Z flip after preparation.
- **M** (single-qubit measurement): the outcome is flipped with probability p_M.
- **1** (single-qubit gate, here only the 15 physical T† gates): X, Y, or Z after the gate, each with probability p₁/3.
- **2** (CNOT): each of the 15 non-identity two-qubit Paulis after the gate, with probability p₂/15.

𝒩₀ has **no idle/memory, transport, leakage, or crosstalk faults.**

### 2.2 Correction: 𝒩₀ is *not* the fault definition of arXiv:2603.04584 Sec. II

The original submission quoted Sec. II of arXiv:2603.04584 only in part. The full text (checked in the arXiv source of v2, 19 Nov 2026) is:

> "For the purposes of this work, we say that a circuit gadget or protocol is fault tolerant if every mid-circuit error propagates to a correctable error at the end of the protocol. Here mid-circuit errors include single-qubit errors after single-qubit gates, two-qubit errors after two-qubit gates, and single-qubit memory errors."

v1 (4 Mar 2026) has the same second sentence word for word; its first sentence reads "a circuit, gadget, or protocol". So the two fault sets differ:

| fault type | 𝒩₀ (original) | arXiv:2603.04584 Sec. II | 𝒩_I (this revision) |
|---|---|---|---|
| 1Q error after 1Q gate | yes | yes | yes |
| 2Q error after 2Q gate | yes | yes | yes |
| single-qubit memory error | **no** | **yes** | yes (explicit schedule, Section 8) |
| preparation / measurement flip | yes | not listed | yes |

Consequences:
- 𝒩₀ is a strictly gate-only model. The original sentence "this is the circuit-level model of … the definition in arXiv:2603.04584 Sec. II" was wrong, and it is withdrawn.
- Theorem 2 (𝒩₀), Corollary C1, and P1 are statements about 𝒩₀ only. They do not transfer to the Sec. II fault set. The verifier shows this: the second-order coefficients of 𝒩_I contain five new terms E_tI.
- 𝒩_I contains every Sec. II fault type. Theorem 1 holds in 𝒩_I (Section 8.3). So the encoded protocol is single-fault tolerant also under the Sec. II definition, with the explicit schedule. This holds for the whole computation, not only per gadget.
- Sec. II defines fault tolerance per gadget. It also says that whole-computation fault tolerance needs extended rectangles or correlated decoding. Theorem 1 is the whole-computation property for this instance.

### 2.3 Model 𝒩_I (used in Sections 8–9)

𝒩_I = 𝒩₀ plus one **memory location** per live qubit per two-qubit-gate layer, on the explicit schedule of Section 8.1. At a memory location, X, Y, or Z occurs, each with probability p_I/3. A sensitivity check with pure dephasing (Z with probability p_I) is in Section 9.7.

### 2.4 Rates from the primary source

All values are checked against the arXiv source of arXiv:2511.05465 ("Helios: A 98-qubit trapped-ion quantum computer", Ransford et al.).

- **Abstract and Table II:** average infidelities 2.5(1)×10⁻⁵ (1Q), 7.9(2)×10⁻⁴ (2Q), 4.8(6)×10⁻⁴ (SPAM). The depolarizing probability is p = (d+1)/d × average infidelity. So p₁ = (3/2)·2.5×10⁻⁵ = 3.75×10⁻⁵ and p₂ = (5/4)·7.9×10⁻⁴ = 9.875×10⁻⁴. SPAM is split equally: p_P = p_M = 2.4×10⁻⁴ (an assumption).
- **Table II, "Transport idle — Linear memory error rate — 5(1)" (×10⁻⁴).** Sec. III B 4 ("Transport idle memory errors") defines the depth-n memory error as "the average infidelity per qubit after randomly pairing all qubits, performing the transport and cooling operations that would be required to apply 2Q gates on all pairs (but no actual gate operations), and repeating this process n times". So the rate is per qubit per two-qubit-gate layer. As a Pauli probability: **p_I = (3/2)·5.0×10⁻⁴ = 7.5×10⁻⁴.** This is the reviewer's value.
- **Table A5 (Transport-1QRB), transport depth 1: average infidelity 6.0(3)×10⁻⁴** (leakage 4.4(2)×10⁻⁴). As a Pauli probability: **p_I = 9.0×10⁻⁴.** Appendix C 3 of the Helios paper uses this depth-1 value in its own component-level prediction of ε_eff,2Q.
- Table II also lists a quadratic memory parameter 0.7(2)×10⁻⁴ (slow noise). Sec. III B 4 says that leakage, at 4.0(2)×10⁻⁴ per transport, "accounts for nearly all of the linear memory error". 𝒩_I models neither the quadratic term nor leakage as such (Section 11).

---

## 3. Code facts (Lemma 1)

Qubit q ∈ {0,…,14} carries the label v = q+1 ∈ {1,…,15} (a nonzero 4-bit vector).

- X-type generators: r_i = {v : v_i = 1}, i = 1..4 (weight 8).
- Z-type generators: the r_i and r_i ∩ r_j (weight 4); 10 in total.
- X_L = X^{⊗15}, Z_L = Z^{⊗15}.

C4 = span(r_i) is the simplex code. C5 = C4 + ⟨1⟩ is the X-stabilizer group of |+_L⟩. C_Z = span(Z generators) is a [15,10,4] code.

**Lemma 1 (checked exhaustively).**
- (a) The generators commute. k = 1. d_Z = 3 and d_X = 7.
- (b) The codewords of |0_L⟩ have weight ≡ 0 (mod 8), and those of |1_L⟩ have weight ≡ 7 (mod 8). So `(T†)^{⊗15}` acts as diag(1, e^{−7iπ/4}) = diag(1, e^{iπ/4}) = T_L.
- (c) Transversal CNOT preserves both codes. It maps X_L^A → X_L^A X_L^B and Z_L^B → Z_L^A Z_L^B.
- (d) X readout of a block gives 15 bits. The decoder computes the Hamming syndrome (XOR of the labels of the flipped bits). It flips that bit, and outputs the parity. This corrects every single flip, and every weight-2 flip pattern produces a logical flip.

---

## 4. The encoded protocol 𝓔

Each logical qubit uses one block of 20 physical qubits: 15 data qubits plus 5 verification qubits. In total there are 40 qubits, 134 CNOTs, 15 T† gates, 229 gate/SPAM fault locations, and 2135 gate/SPAM single-fault events.

**4.1 Preparation gadget for |+_L⟩** (0-based indices; data qubits 0–14, ancillas 15–19).

1. Prepare pivots {0,3,5,7,10} in |+⟩ and all other data qubits in |0⟩.
2. Run the 30 encoder CNOTs (control, target), in this order:
   (10,13) (3,12) (10,11) (0,11) (5,14) (0,1) (10,1) (5,8) (10,4) (10,8) (3,6) (7,6) (10,6) (3,9) (3,2) (7,9) (7,4) (0,2) (5,4) (5,2) (0,13) (3,13) (3,8) (7,1) (7,12) (7,14) (0,12) (5,9) (5,11) (0,14).
3. **Z check** (detects X errors). Ancilla 15 in |0⟩. CNOTs from data 6, 3, 11, 14 into 15. Measure Z on 15. The support {6,3,11,14} is a weight-4 element of C_Z.
4. **X check 1** (detects Z errors), with flag. Ancilla 16 in |+⟩, flag 17 in |0⟩. Apply CX(16,6), then CX(16,17), then CX(16,·) onto 7, 11, 3, 14, 10, then CX(16,17), then CX(16,2). Measure X on 16 and Z on 17. The support is {6,7,11,3,14,10,2} ∈ C5, weight 7.
5. **X check 2**, with flag. Same pattern with ancilla 18, flag 19, and the support in order 14 | 13, 8, 0, 7, 5 | 6. The support is in C5, weight 7.
6. **Accept** iff all five verification outcomes are trivial. Otherwise discard and repeat (repeat-until-success; heralded). Both blocks are prepared in parallel. A rejection in either block restarts the joint attempt.

**Lemma 2 (stabilizer algebra, checked).**
- The encoder output has stabilizer group ⟨C5 (X-type), C_Z (Z-type)⟩, so it is exactly |+_L⟩.
- Without faults, every verification outcome is deterministic and trivial.
- After verification the ancillas are disentangled, and the data state is still |+_L⟩.

**4.2 Logical part.** Block A and block B are each prepared by 4.1. Then:
1. Transversal CNOT, A_j → B_j for j = 0..14.
2. Transversal T† on B_j (this is logical T).
3. Transversal CNOT, A_j → B_j.
4. Transversal X measurement of all 30 data qubits. Each block is decoded with the Hamming decoder of Lemma 1(d).

There are no QEC cycles between the logical gates. Correction is done once, by decoding at the logical measurement. The only postselection is the heralded preparation verification, as the card allows.

**Discard rate in 𝒩₀.** The first-order rejection probability per joint attempt (both blocks) is exactly 26 p_P + 10 p_M + (1288/15) p₂. At the Helios rates this is 9.34 %. With memory faults it is much larger (Section 9.5).

---

## 5. Pauli propagation through the transversal T layer (Lemma 3)

All operations except the T layer are Clifford. Pauli faults therefore propagate as Pauli frames. For the T layer, T†XT = (X−Y)/√2 = X(I − iZ)/√2.

**Lemma 3.** Let a Pauli-fault configuration F be given. Let Ψ be the ideal pre-measurement state.

(i) Let P_before be the Pauli accumulated before the T layer. Let a be its X part on the data of block B. Then a can be replaced by any a′ ∈ a + C5. The reason: the ideal state at the T layer is |+_L⟩_A|+_L⟩_B (the logical CNOT fixes |++⟩), and X^c stabilizes it for c ∈ C5.

(ii) The total error operator is E = P′ · 2^{−|a′|/2} Σ_{S⊆a′} η^{|S|} Z′^S, with η = −i. Here P′ is a single Pauli, the same for all S. Z′^S is Z_S on B after T, conjugated by the second CNOT (so it is Z on A_j and B_j for j ∈ S).

(iii) In the X basis, P′ contributes a string shift and a string-dependent sign that is the same for all S. Z′^S only shifts strings. So the probability of a readout string s is

  P(s) = 2^{−|a′|} |Σ_S η^{|S|} Ψ(s ⊕ z₀ ⊕ β_S)|².

(iv) Group the branches S by their syndrome class σ (the pair of Hamming syndromes). Within one class, all strings differ by Hamming codewords. Even codewords are Z stabilizers. Odd codewords are logical Z_L. So the decoded logical output is

  P(ℓ) = 2^{−|a′|} Σ_σ |⟨ℓ| O_σ |ψ_L⟩|²,  where O_σ = Σ_{S∈σ} η^{|S|} Z_A^{f_A(S)} Z_B^{f_B(S)}.

Here f(S) is the decoded logical flip of branch S. In the logical X basis, ψ_L(00) = (1+ζ)/2 and ψ_L(11) = (1−ζ)/2, with ζ = e^{iπ/4}.

*Proof.* (i) X^c Ψ = Ψ. (ii) Expand Π_{j∈a′} X_j(I+ηZ_j) and move all common Paulis to the left; this changes only a global phase. (iii) and (iv) follow from the coset structure of the code states in the X basis: each block's X-basis support is C_Z or its odd coset, with uniform amplitudes, and the decoder is constant on syndrome classes up to the logical flip. ∎

Lemma 3 applies to any Pauli configuration, so it applies unchanged to memory faults. The verifier checks, for every accepted fault pair, that the computed distribution sums exactly to 1 and that every pair whose branches agree has exactly the loss of its flip.

---

## 6. Theorem 1 (whole-circuit single-fault tolerance)

**Theorem 1.** In 𝓔, consider any single fault: any Pauli at any CNOT, preparation, T, or memory location, or any measurement flip, in either preparation gadget, in a verification circuit, in the transversal gates, or in the readout. Each such fault either flips a verification outcome (the attempt is discarded) or leaves the decoded logical output distribution exactly equal to the ideal one.

*Proof.* In 𝒩₀ the verifier enumerates all 2135 single-fault events: 1324 are rejected and 811 are accepted, and all 811 are benign. In 𝒩_I (Section 8.3) it enumerates all 4511 events (2135 gate/SPAM + 2376 memory): 2528 are rejected and 1983 are accepted, and all 1983 are benign. Benign means: by branch classification and by the exact formula of Lemma 3. ∎

The gadget-level property of the card also holds for each gadget:
- **Preparation:** every accepted single fault leaves an error on at most one data qubit, up to stabilizers. This holds for all 805 gate/SPAM events of the gadget. It also holds for all 1903 events of the layered gadget with its 366 memory locations.
- **Transversal CNOT, T, readout:** a single internal fault leaves a one-qubit error per block.

**A subtlety this design had to solve.** Suppose a preparation gadget only bounds the X weight and the Z weight *separately*. An example is X_i Z_j with i ≠ j. Such an error is correctable for the CSS code, so it satisfies the card's gadget-level wording. But it is *not* safe here. The transversal T turns X_i into X_i Z_i. The second CNOT then copies Z_i into block A, where it meets Z_j and causes a logical error. So the preparation gadget must guarantee a single-qubit Pauli (X and Z on the same qubit). Negative control N9 exhibits an earlier gadget with exactly this failure: 52 harmful single faults.

---

## 7. Theorem 2 and Corollary C1 — **memory-free model 𝒩₀ only**

Let L_E = cos²(π/8) − P_succ(𝓔). The run is conditioned on acceptance of both preparations. Let L_U = cos²(π/8) − P_succ(unencoded).

**Theorem 2 (𝒩₀; exact coefficients; exhaustive over all 2 263 930 pairs of fault events at distinct locations).**
- (a) L_E = Σ_{t≤t′} E_tt′ p_t p_t′ + O(p³). The exact coefficients, in Q(√2), are:

| t,t′ | E_tt′ | ≈ |
|------|-------|---|
| P,P | 2 + (49/4)√2 | 19.32 |
| P,M | 98 + 49√2 | 167.30 |
| P,1 | (98/3)√2 | 46.20 |
| P,2 | 1711/20 + (21649/240)√2 | 213.12 |
| M,M | 105 + (105/2)√2 | 179.25 |
| M,1 | 140 + 70√2 | 238.99 |
| M,2 | 4927/15 + (1991/12)√2 | 563.11 |
| 1,1 | (70/3)√2 | 33.00 |
| 1,2 | 1456/15 + (1624/15)√2 | 250.18 |
| 2,2 | 373921/1800 + (45739/300)√2 | 423.35 |

  No accepted pair has negative loss.

- (b) There are 237 684 malignant accepted pairs (some branch fails). Their weighted count gives the logical-failure coefficients K_tt′: 94, 392, 392/3, 9166/15, 210, 280, 14254/15, 140/3, 5656/15, 194948/225 (same order as above).
- (c) The unencoded run is enumerated exactly over all 65 536 fault configurations, in exact Q(ζ₈) state-vector arithmetic. Its first-order loss coefficients are u_P = u_M = 2cos²(π/8) = 1 + √2/2, u₂ = (8/15)(1+√2), and u₁ = √2/3. The full loss polynomial L_U(s), of degree 7, is computed exactly.

**Rigorous inequality.** Let F be the random fault set. Every accepted configuration with ≤ 1 fault has loss 0 (Theorem 1). Every configuration has loss ≤ cos²(π/8). Also P(F = given set) ≤ Π q_ℓ, P(≥3 faults) ≤ e₃(p) ≤ Λ³/6, and P(accept) ≥ 1 − Λ_prep. Therefore

  L_E ≤ [ Σ_{t≤t′} E_tt′ p_t p_t′ + cos²(π/8) Λ³/6 ] / (1 − Λ_prep),

where Λ = Σ_ℓ p_ℓ over all 229 locations and Λ_prep is the same sum over preparation-gadget locations. At the Helios rates, Λ = 0.1521 and Λ_prep = 0.1147.

**Corollary C1 (certified, memory-free model 𝒩₀ only).** Set p_t = s·p_t^Helios for the four types P, M, 1, 2, and set p_I = 0. Then for **every s ∈ (0, 27/20]**,

  L_U(s)·(1 − Λ_prep s) − Σ E p p · s² − cos²(π/8) Λ³ s³/6 > 0.

Hence P_succ(𝓔) > P_succ(unencoded) *in 𝒩₀*. *Proof:* the left side divided by s is a polynomial with Q(√2) coefficients. It is bounded below on 400 subintervals of [0, 27/20] by exact rational interval arithmetic, using 1.4142135623 < √2 < 1.4142135624. The method does not certify s = 7/5. ∎

**Scope.** C1 is a statement about a device without memory errors. It does **not** hold for Helios. With the Helios memory error the inequality reverses (Theorem R, Section 9.4).

At s = 1 in 𝒩₀: leading-order encoded loss 6.30×10⁻⁴, unencoded loss 2.11×10⁻³, ratio 0.299.

**P1 (𝒩₀ only, leading order).** Keep p₁, p_P, p_M at the Helios values and p_I = 0. Then the leading-order encoded and unencoded losses are equal at p₂* = 3.18×10⁻³ (average 2Q infidelity r₂* = 2.55×10⁻³). With K instead of E: p₂* = 1.61×10⁻³ (r₂* = 1.29×10⁻³).

---

## 8. Explicit layer schedule and memory faults (model 𝒩_I)

### 8.1 The schedule

A **layer** is one round of two-qubit gates on disjoint qubits. Inside layer ℓ the order is:
1. prepare the qubits whose first CNOT is in layer ℓ;
2. apply one memory location to every **live** qubit;
3. apply the single-qubit gates of layer ℓ;
4. apply the CNOTs of layer ℓ;
5. measure the verification qubits whose last CNOT is in layer ℓ.

A qubit is live in layers first(q) … end(q). For a verification qubit, end(q) is its last CNOT layer. For a data qubit, end(q) is the final layer. Each live qubit gets one memory location per layer, whether or not it acts in a gate in that layer. This follows the Helios definition of the depth-1 memory error, where every qubit is transported in every layer. It is also the reviewer's model.

The CNOTs of a preparation block are placed **as late as possible (ALAP)** at the minimum depth D = 24 of the fixed gate order. Both blocks use the same layers. The transversal gates start only after both verifications: layer 25 is the first transversal CNOT; layer 26 is the transversal T† on block B followed by the second transversal CNOT. Then all 30 data qubits are read out.

Layer table of one block ("c>t" = CNOT control c, target t):

```
L01: 10>13            L09: 5>2 3>13 7>1 6>15     L17: 18>19
L02: 10>11            L10: 3>8 7>12 5>9 16>6     L18: 18>13
L03: 3>12 0>11        L11: 7>14 5>11 3>15 16>17  L19: 18>8
L04: 0>1 3>6          L12: 0>12 11>15 16>7       L20: 18>0
L05: 5>14 10>1 7>6 3>9 L13: 0>14 16>11           L21: 18>7
L06: 5>8 10>4 3>2 7>9 L14: 14>15 16>3            L22: 16>10 18>5
L07: 10>8 7>4 0>2     L15: 16>14                 L23: 16>17 18>19
L08: 10>6 5>4 0>13    L16: 18>14                 L24: 16>2 18>6
L25: transversal CNOT A_j -> B_j
L26: transversal T† on B_j, then transversal CNOT A_j -> B_j; X readout
```

First live layer of data qubits 0–14: 3, 4, 6, 3, 6, 5, 4, 5, 6, 5, 1, 2, 3, 1, 5. Verification qubits 15–19 are live in layers (9–14), (10–24), (11–23), (16–24), (17–23).

**Counts.** 396 memory locations per block, **792 in total**. 366 of the 396 are in the preparation layers. The ASAP schedule of the same depth needs 814. The verifier checks that moving any single CNOT of the ALAP schedule does not lower the count.

**The unencoded run uses the same convention.** Layer 1: memory on both qubits, CNOT. Layer 2: memory on both qubits, T, CNOT. Then X readout. That gives 4 memory locations.

### 8.2 Equivalence of the layered circuit

The layered circuit keeps the order of operations on every qubit, so it is a linear extension of the original circuit. Therefore the unitary is the same, and every gate/SPAM fault propagates in the same way. The verifier checks the per-qubit sequences, the disjointness of CNOTs in each layer, and that the T-branch propagation is unchanged. A memory Pauli on qubit q in layer ℓ is the same as a single-qubit Pauli right after the previous operation on q. Its signature is computed directly.

### 8.3 Theorem 1 in 𝒩_I

The 792 memory locations give 2376 memory events. Together with the 2135 gate/SPAM events there are 4511 events. 2528 are rejected. 1983 are accepted, and every one of them gives exactly the ideal output distribution. So Theorem 1 holds in 𝒩_I.

### 8.4 Theorem 2-M (exact second-order coefficients with memory)

The coefficients are computed by **signature classes**. A signature is (verification flips, X part at the T layer, readout flips). It is linear over GF(2). Two events with equal signatures cancel, and give loss 0. So it is sufficient to:
- sum class weights;
- enumerate pairs of distinct classes with equal verification flips;
- subtract the pairs of events at the same location.

The method is exact. As a cross-check, the method on the layered circuit restricted to gate/SPAM events reproduces every E_tt′ and K_tt′ of Theorem 2, which was found by brute force over 2 263 930 pairs.

**Theorem 2-M.** In 𝒩_I, L_E = Σ_{t≤t′} E_tt′ p_t p_t′ + O(p³) with t, t′ ∈ {P, M, 1, 2, I}. The ten coefficients without I are those of Theorem 2. The five new coefficients are:

| t,t′ | E_tt′ | ≈ | K_tt′ |
|------|-------|---|-------|
| P,I | 4043/6 + (16421/24)√2 | 1641.45 | 5212 |
| M,I | 7951/3 + (10641/8)√2 | 4531.41 | 27584/3 |
| 1,I | 812 + (7924/9)√2 | 2057.14 | 31276/9 |
| 2,I | 19501/6 + (1657271/720)√2 | 6505.35 | 74896/5 |
| I,I | 935401/72 + (1298939/144)√2 | 25748.47 | 602303/9 |

No accepted pair has negative loss. The first-order rejection weight per joint attempt is 26 p_P + 10 p_M + (1288/15) p₂ + (1204/3) p_I: 1204 of the 2376 memory events are rejected.

**Unencoded run with memory (exact).** The verifier composes the Pauli channels on the 2-qubit density matrix, with entries that are polynomials in (s, p_I) over Q(ζ₈). At p_I = 0 this polynomial equals the 65 536-configuration enumeration of Theorem 2(c) exactly. The memory coefficient is

  u_I = 2cos²(π/8) + √2/3 = 1 + (5/6)√2 ≈ 2.1785.

(Layer 1: Z or Y on either qubit flips one output, which gives loss cos² each, with weight 2/3 per qubit. Layer 2: Z or Y on A gives loss cos²; Z or Y on B flips both outputs, which gives loss cos² − sin² = √2/2. X is trivial in both layers, because the state is |++⟩ there.)

---

## 9. Break-even with Helios memory errors

All gate and SPAM rates are at the Helios component values of Section 2.4, unless stated.

### 9.1 Leading order at the Helios memory rates

| quantity | p_I = 7.5×10⁻⁴ (Table II) | p_I = 9.0×10⁻⁴ (Table A5) |
|---|---|---|
| encoded, Σ E p p | **2.110×10⁻²** | 2.867×10⁻² |
| encoded, Σ K p p | 5.27×10⁻² | 7.20×10⁻² |
| unencoded, Σ u p (first order) | 3.743×10⁻³ | 4.069×10⁻³ |
| unencoded, exact L_U | **3.732×10⁻³** | 4.057×10⁻³ |
| ratio encoded / unencoded (leading order) | **5.64** | 7.05 |

At 7.5×10⁻⁴ the encoded loss is made of: E_II p_I² = 1.448×10⁻² (memory–memory pairs), memory–gate cross terms 5.99×10⁻³, and the memory-free part 6.30×10⁻⁴. The reviewer's simple estimate (≈1.9×10⁻² against 3.7×10⁻³) has the right size. **The conclusion reverses.**

The cause is the schedule. The 30 data qubits stay live through all 26 layers. The two flagged X checks are serial: ancillas 16 and 18 each act in 9 CNOT layers. So in layers 15–24 almost all live qubits are idle. That gives 792 memory locations, against 134 CNOTs. At p_I = 7.5×10⁻⁴ the memory locations alone contribute Λ_I = 0.594 expected faults per run.

At p_I = 7.5×10⁻⁴, no p₂ ≥ 0 gives leading-order break-even. The difference L_U − L_E is negative at p₂ = 0 and decreases in p₂.

### 9.2 The exact leading-order memory threshold (P3)

With the other rates fixed, the leading-order difference is a quadratic in p_I:

  F(p_I) = Σ E p p − Σ u p = a p_I² + b p_I + c,

with
- a = E_II = 935401/72 + (1298939/144)√2,
- b = Σ_{t∈{P,M,1,2}} E_tI p_t − u_I = 1458139/480000 + (112672313/57600000)√2,
- c = Σ_{gate} E p p − Σ_{gate} u p = −317633687/460800000000 − (1071882997/1920000000000)√2.

a > 0 and c < 0, so F has exactly one positive root:

  **p_I* = (−b + √(b² − 4ac)) / (2a) = 1.5212477612×10⁻⁴.**

The verifier brackets the root to a width below 10⁻²¹ with exact sign tests of F in Q(√2). As an average memory infidelity this is r_I* = (2/3)p_I* = 1.014×10⁻⁴. Helios Table II (5.0×10⁻⁴) is **4.93×** above it. Below p_I*, leading order predicts break-even; above it, leading order predicts that the encoded run is worse.

Related exact values:
- conservative variant (every malignant pair is a full loss, K instead of E): p_I*(K) = 4.37×10⁻⁵;
- pure-memory threshold (all gate and SPAM rates 0): p_I = u_I/E_II = (−21174936 + 18724512√2)/62707535881 ≈ 8.461×10⁻⁵.

### 9.3 Corollary C2 (certified break-even for small memory error)

**Corollary C2.** In 𝒩_I, with p_t = p_t^Helios for t ∈ {P, M, 1, 2}, for **every p_I ∈ [0, 43/10⁶]**: P_succ(𝓔) > P_succ(unencoded).

*Proof.* As for C1, with three changes:
1. Λ(p_I) = Λ₀ + 792 p_I.
2. P(accept) ≥ 1 − R₁, where R₁ = 26 p_P + 10 p_M + (1288/15) p₂ + (1204/3) p_I. This is the union bound over rejecting events: by linearity a configuration is rejected only if some fault in it has a nonzero verification signature.
3. L_U(1, p_I) is the exact polynomial of Section 8.4.

The function g(p_I) = L_U(1,p_I)(1 − R₁) − Σ E p p − cos²(π/8) Λ³/6 is a polynomial in p_I with Q(√2) coefficients. It is positive on 200 subintervals of [0, 43/10⁶] by exact interval arithmetic. The method does not certify 44/10⁶. ∎

### 9.4 Theorem R (certified reversal at the Helios memory rate)

**Theorem R.** In 𝒩_I, with p_t = p_t^Helios for t ∈ {P, M, 1, 2}, for **every p_I ∈ [3×10⁻⁴, 9×10⁻⁴]**, and also at p_I = 9.45×10⁻⁴: P_succ(𝓔) < P_succ(unencoded).

The interval contains the Table II value 7.5×10⁻⁴ with its full ±1σ range [6.0, 9.0]×10⁻⁴, and the Table A5 value 9.0×10⁻⁴. The extra point 9.45×10⁻⁴ is Table A5 + 1σ.

*Proof.* Let N = Σ_{F accepted} P(F)·loss(F). Then L_E = N / P(accept).
- Accepted configurations with ≤ 1 fault have loss 0 (Theorem 1 in 𝒩_I).
- Every configuration has loss ≥ cos² − 1 = −sin²(π/8).
- A configuration with exactly the two events e, e′ at distinct locations has probability q_e q_e′ Π_{other ℓ}(1 − p_ℓ) ≥ q_e q_e′ Π_all, where Π_all = Π_ℓ (1 − p_ℓ). No pair has negative loss, so Σ_{|F|=2, acc} P(F) loss(F) ≥ Π_all · Σ E p p.
- So N ≥ Π_all · Σ E p p − sin²(π/8) · P(≥ 3 faults).
- P(accept) ≤ 1 − P(exactly one fault, and it is rejected) = 1 − Π_all Σ_{e rejected} q_e/(1 − p_ℓ(e)) ≤ 1 − Π_all R₁.

Hence

  L_E ≥ [Π_all Σ E p p − sin²(π/8) P(≥3)] / [1 − Π_all R₁]   (when the numerator is positive).

Π_all and P(0), P(1), P(2 faults) are computed per location type from exact binomial factors, with rational lower bounds (rounded down at 10⁻⁴⁰). On a subinterval [a, b] the verifier uses monotone bounds:
- Π_all(b) ≤ Π_all(p_I);
- Σ E p p at a, which is valid because every E_tt′ > 0;
- P(≥3) at b, because it increases with each rate;
- R₁ at a;
- an interval upper bound of the exact polynomial L_U(1, p_I).

All 60 subintervals of [3×10⁻⁴, 9×10⁻⁴] pass, and the point 9.45×10⁻⁴ passes. ∎

At p_I = 7.5×10⁻⁴: the certified lower bound is L_E ≥ 5.113×10⁻³, against L_U = 3.732×10⁻³. So the encoded run is worse by at least 1.38×10⁻³ in success probability. (Leading order says 1.74×10⁻².) Here Λ = 0.746, so the run is far from the perturbative regime. That is why Theorem R uses non-perturbative bounds and not only the leading order.

Between 4.3×10⁻⁵ (C2) and 3×10⁻⁴ (Theorem R) the rigorous status is open. The leading-order crossover p_I* = 1.52×10⁻⁴ lies in this gap.

### 9.5 Discard rate with memory

At p_I = 7.5×10⁻⁴ the first-order discard rate per joint attempt rises from 9.3 % to 39.4 %. The non-perturbative bounds are P(accept) ∈ [0.606, 0.813].

### 9.6 Why the former P2 was wrong (withdrawn)

The original P2 used the Helios system-level effective error ε_eff,2Q = 2.0(3)×10⁻³ (Sec. III C 1 and Table A8 of arXiv:2511.05465). It set p₂ = (5/4)·2.0×10⁻³ = 2.5×10⁻³. That effective error charges memory only to the **two qubits of each two-qubit gate**. Appendix C 3 of the Helios paper builds it from the 2Q gate error plus "2 (3/2) ε_mem". That is a good model for random circuits where every qubit acts in every layer. It is a bad model here. In 𝓔 most live qubits are idle in most layers: only 268 of the 792 live-qubit layer slots have a gate. The folded model predicted break-even (ratio 0.78). The explicit schedule gives ratio 5.64 at the Table II rate. Negative controls N14 (P2 folding) and N21 (memory only on gate-active qubits) show the difference.

### 9.7 Sensitivity checks

| variant | memory locations | p_I* (leading order) | ratio at p_I = 7.5×10⁻⁴ |
|---|---|---|---|
| ALAP schedule, depolarizing memory (main result) | 792 | 1.521×10⁻⁴ | 5.64 |
| ASAP schedule, depolarizing memory | 814 | 1.390×10⁻⁴ | 6.44 |
| ALAP schedule, pure dephasing (Z with probability p_I; u_I = 3/2 + (5/4)√2, E_II = 29151/2 + (29361/4)√2) | 792 | 1.718×10⁻⁴ | 4.47 |

The reversal at the Helios memory rate does not depend on these choices.

---

## 10. Experimental proposal and shot budget (restricted)

| item | value |
|------|-------|
| physical qubits | 40 (2 × [15 data + 5 verification]) |
| two-qubit gates | 134 CNOTs: 2 × 52 for preparation + 30 transversal |
| depth | 26 two-qubit-gate layers (24 preparation + 2 transversal) |
| memory locations | 792 (one per live qubit per layer) |
| non-Clifford | 15 physical T† gates (one transversal logical T) |
| mid-circuit measurements | 10 verification measurements, then heralded repeat-until-success |
| discard rate per joint attempt | 9.34 % without memory; 39.4 % (first order) at p_I = 7.5×10⁻⁴ |
| decoding | per-block Hamming lookup on the final X readout; no real-time feed-forward needed |
| unencoded comparison | 2 qubits, 2 CNOTs, 1 T, X readout, 4 memory locations; same figure of merit |

**Shot budget.** The budget applies only where the predicted gap L_U − L_E is positive. Per arm, at leading order, with Bernoulli variance 1/8:

| p_I | gap | shots for 3σ (5σ) |
|---|---|---|
| 0 (𝒩₀) | 1.479×10⁻³ | 1.03×10⁶ (2.86×10⁶) |
| 2.5×10⁻⁵ | 1.318×10⁻³ | 1.30×10⁶ (3.60×10⁶) |
| 5×10⁻⁵ | 1.124×10⁻³ | 1.78×10⁶ (4.94×10⁶) |
| 1×10⁻⁴ | 6.41×10⁻⁴ | 5.48×10⁶ (1.52×10⁷) |
| 7.5×10⁻⁴ (Helios Table II) | −1.74×10⁻² | **none: break-even cannot be shown** |

The original budget of 1.0×10⁶ (3σ) and 2.9×10⁶ (5σ) shots per arm is valid only for a device without memory errors. On Helios at the published memory rate, an experiment with this design would be expected to show the encoded run *losing*. To reach break-even with this design and schedule, the memory error per layer must drop by a factor of about 5, to r_I < 1.0×10⁻⁴. The Helios paper lists dynamical decoupling and faster transport as planned improvements (Sec. IV, Outlook). Alternatively, the gadget must be rescheduled or redesigned to have fewer idle qubit-layers (Section 11).

---

## 11. What is exact, what is approximate, and what remains open

**Exact (computer-verified, no floating point in any decision):**
- Lemma 1, Lemma 2, Lemma 3 (with the consistency checks), Theorem 1 in 𝒩₀ and 𝒩_I, Theorem 2 and Theorem 2-M coefficients, the unencoded polynomials with and without memory, the algebraic threshold p_I*, Corollary C1 *within 𝒩₀*, and Corollary C2 and Theorem R *within 𝒩_I*.

**Approximations and modeling assumptions:**
- Gate faults are independent depolarizing faults. Preparation and measurement faults are flip faults. SPAM is split equally.
- Average infidelity is converted to a depolarizing probability with the factor (d+1)/d (3/2 for memory).
- Memory is one Pauli channel per live qubit per two-qubit-gate layer (Section 8.1), with the Helios depth-1 value. A compiled Helios program may batch qubits differently. Qubits in storage may then accrue a different memory error per layer.
- Leakage is not modeled as such. Helios reports that leakage (4.0(2)×10⁻⁴ per transport) is most of the linear memory error. Leakage may be worse than a Pauli error (it can spread) or better (ternary measurement can herald it).
- The quadratic (slow-noise) memory term of Table II, 0.7(2)×10⁻⁴ per l², and coherent memory errors are not modeled. They add memory error. So they can only make the memory problem worse, unless they are suppressed by dynamical decoupling.
- Uncertainties of the Helios values are not propagated. Theorem R covers the full ±1σ range of the Table II memory value.
- P1 and P3 are leading-order statements.

**Open gaps:**
1. **No hardware data.** The card's question (statistical significance on a real device) is not answered.
2. **The rigorous gap 4.3×10⁻⁵ < p_I < 3×10⁻⁴.** A sharper third-order enumeration would narrow it. The leading-order crossover is p_I* = 1.52×10⁻⁴.
3. **A memory-aware design.** The two flagged X checks run in series, so the 30 data qubits idle for about 10 layers. Parallel checks with more ancillas, or a design with a shorter verification, would reduce the 792 memory locations. Finding a [[15,1,3]] design that breaks even at the Helios memory rate is open.
4. **Leakage, crosstalk, and mid-circuit-measurement crosstalk** are not in the coefficients.
5. **Algorithmic non-triviality.** One-T instances are Clifford-equivalent to measuring a magic state (Section 1). Multi-T phase-polynomial circuits are open. Without intermediate QEC, the pair counts grow with depth, and memory makes this worse.
6. **Optimality** of the encoder and verification circuits is not known.

---

## 12. Sources (checked online in the arXiv sources; no constants from memory)

- arXiv:2603.04584, Perlin et al., "Fault-tolerant execution of error-corrected quantum algorithms" (v1 4 Mar 2026; v2 19 Nov 2026). Sec. II: the fault-tolerance definition quoted in full in Section 2.2. The sentence that lists single-qubit memory errors is identical in v1 and v2. The abstract reports "near-break-even performance" with the Steane code.
- arXiv:2511.05465, Ransford et al., "Helios: A 98-qubit trapped-ion quantum computer" (7 Nov 2025).
  - Abstract and Table II: 2.5(1)×10⁻⁵ (1Q), 7.9(2)×10⁻⁴ (2Q), 4.8(6)×10⁻⁴ (SPAM); transport idle linear memory error rate 5(1)×10⁻⁴ and quadratic memory error parameter 0.7(2)×10⁻⁴.
  - Sec. III B 4 ("Transport idle memory errors"): definition of the depth-n memory error; leakage rate 4.0(2)×10⁻⁴ per transport.
  - Table A5 (Transport-1QRB): transport depth 1, average infidelity 6.0(3)×10⁻⁴, leakage 4.4(2)×10⁻⁴.
  - Sec. III C 1 and Table A8: ε_eff,2Q = 2.0(3)×10⁻³ (system level) and 2.2(1)×10⁻³ (component prediction); Appendix C 3: the formula ε_eff,2Q = (4/5)[(5/4)ε_avg,2Q + 2(3/2)ε_mem] and the 5/4 process/average-fidelity factor.
- Card "settled" items, read to confirm they do not already answer the card:
  - arXiv:2610.14202: distance-2 detection with postselection.
  - arXiv:2612.02257: integration demonstration on Bring's code; does not claim to beat unencoded.
  - arXiv:2607.24947: [[4,2,2]] detection only, no logical non-Clifford gate.
  - arXiv:2609.03194: Clifford benchmark only.
