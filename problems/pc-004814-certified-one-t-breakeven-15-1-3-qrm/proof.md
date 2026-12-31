# PC-4814 — Partial Result

**A whole-circuit fault-tolerant one-T algorithm on the [[15,1,3]] quantum Reed–Muller code, with exact second-order coefficients and a certified break-even condition under circuit-level noise**

- **Card:** PC-4814 (`PC-004814`), "Algorithmic break-even for a fault-tolerant, error-corrected quantum algorithm". Posed in arXiv:2603.04584.
- **Contributor:** Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver
- **Status claimed:** **Partial Result.** This is *not* a Full Solution. The card asks for a hardware experiment with statistical significance ("Needs experiment"). This work runs no hardware. It gives the following:
  1. a complete, explicit encoded protocol for a two-logical-qubit algorithm instance with one logical T gate. This is the card's suggested first step.
  2. an exhaustive proof that *every* single fault anywhere in the encoded circuit is either rejected (heralded, repeat-until-success state preparation) or has no effect on the decoded output. This is the gadget-level condition of the card, and also the stronger whole-computation condition for this instance.
  3. the *exact* second-order coefficients of the encoded success-probability loss, including coherent T-gate branches, and the *exact* unencoded loss polynomial, both in the same circuit-level noise model.
  4. a rigorous, computer-checked theorem: in that model, the encoded run beats the unencoded run for all rates up to 1.35× the published Helios component-level rates.
  5. a quantitative experimental plan: qubits, gates, discard rate, and shots needed.

All numbers below are reproduced by `verify_all.py`. Its byte-exact output is in `verification_output.txt`.

---

## 0. Summary of the claims and their status

| # | Statement | Type |
|---|-----------|------|
| L1 | [[15,1,3]] facts: d_X = 7, d_Z = 3; `(T†)^{⊗15}` = logical T; transversal CNOT = logical CNOT; Hamming readout decoder | exact, exhaustive |
| L2 | The preparation gadget prepares exactly \|+_L⟩ and accepts with certainty without faults | exact (stabilizer algebra) |
| T1 | Whole-circuit fault distance 3: every accepted single fault leaves the decoded output distribution exactly ideal | exact, exhaustive over 2135 fault events |
| L3 | Exact coherent formula for the output of any Pauli-fault configuration through the transversal T layer | exact (proof below) |
| T2 | Exact second-order loss coefficients E_tt′ (Q(√2)) and malignant-pair counts K_tt′ (Q); exact unencoded loss polynomial | exact, exhaustive over 2 263 930 fault pairs and 65 536 unencoded configurations |
| C1 | In noise model 𝒩: P_succ(encoded) > P_succ(unencoded) for every s ∈ (0, 27/20], where p_t = s·p_t^Helios | **rigorous** (exact interval arithmetic), *conditional on 𝒩* |
| P1 | Leading-order break-even threshold p₂* ≈ 3.18×10⁻³ (average 2Q infidelity ≈ 2.55×10⁻³), other rates at Helios values | leading order (not rigorous) |
| P2 | At the Helios *system-level* effective 2Q error 2.0×10⁻³ the leading order still predicts break-even (ratio 0.78), but outside the rigorous range | leading order (not rigorous) |
| G | Hardware run, memory/transport errors, leakage, crosstalk, the algorithmic interest of a one-T instance | **open** (Section 9) |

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

**Honest caveat.** Every circuit with exactly one T gate is Clifford-equivalent to measuring one magic state. In particular, the first CNOT acts trivially on |++⟩, and the instance is computationally trivial. The card's own "possible first step" asks for exactly this smallest one-T instance. The general results here (Theorem 1 method, Lemma 3, the certification method) do not depend on the instance. Larger phase-polynomial (IQP/QAOA-phase-separator) circuits use the same gate set ({prep |+⟩, transversal CNOT, transversal T/S, X readout}) and would make the algorithm non-trivial. Their analysis is open (Section 9).

---

## 2. Noise model 𝒩

Fault locations are independent. One parameter applies per location type:

- **P** (preparation of |0⟩ or |+⟩): the orthogonal state is prepared with probability p_P. This is an X or Z flip after preparation.
- **M** (single-qubit measurement): the outcome is flipped with probability p_M.
- **1** (single-qubit gate, here only the 15 physical T† gates): X, Y, or Z after the gate, each with probability p₁/3.
- **2** (CNOT): each of the 15 non-identity two-qubit Paulis after the gate, with probability p₂/15.

This is the circuit-level model of the card's gadget definition, and of the definition in arXiv:2603.04584 Sec. II: "single-qubit errors after single-qubit gates, two-qubit errors after two-qubit gates". The model has **no idle/memory, transport, leakage, or crosstalk faults** (Section 9). A single-qubit Pauli on an idle qubit is equal to a fault component right after the previous operation on that qubit. So Theorem 1 also covers single memory faults. The *second-order coefficients* do not include memory faults.

**Rates from the primary source** (checked verbatim against arXiv:2511.05465, "Helios: A 98-qubit trapped-ion quantum computer", abstract): "average infidelities of 2.5(1)×10⁻⁵ for single-qubit gates, 7.9(2)×10⁻⁴ for two-qubit gates, and 4.8(6)×10⁻⁴ for state preparation and measurement". The depolarizing probability is p = (d+1)/d × average infidelity, so:

- p₁ = (3/2)·2.5×10⁻⁵ = 3.75×10⁻⁵,
- p₂ = (5/4)·7.9×10⁻⁴ = 9.875×10⁻⁴.

The same 5/4 factor is used in the Helios paper itself. SPAM is split equally: p_P = p_M = 2.4×10⁻⁴ (an assumption).

The system-level scenario uses arXiv:2511.05465 Sec. III.3.1: "The effective 2Q gate error includes errors from 2Q gates, 1Q gates, and memory errors … We find ε_eff,2Q = 2.0(3)×10⁻³". This gives p₂ = (5/4)·2.0×10⁻³ = 2.5×10⁻³.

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

Each logical qubit uses one block of 20 physical qubits: 15 data qubits plus 5 verification qubits. In total there are 40 qubits, 134 CNOTs, 15 T† gates, 229 fault locations, and 2135 single-fault events.

**4.1 Preparation gadget for |+_L⟩** (0-based indices; data qubits 0–14, ancillas 15–19).

1. Prepare pivots {0,3,5,7,10} in |+⟩ and all other data qubits in |0⟩.
2. Run the 30 encoder CNOTs (control, target), in this order:
   (10,13) (3,12) (10,11) (0,11) (5,14) (0,1) (10,1) (5,8) (10,4) (10,8) (3,6) (7,6) (10,6) (3,9) (3,2) (7,9) (7,4) (0,2) (5,4) (5,2) (0,13) (3,13) (3,8) (7,1) (7,12) (7,14) (0,12) (5,9) (5,11) (0,14).
3. **Z check** (detects X errors). Ancilla 15 in |0⟩. CNOTs from data 6, 3, 11, 14 into 15. Measure Z on 15. The support {6,3,11,14} is a weight-4 element of C_Z.
4. **X check 1** (detects Z errors), with flag. Ancilla 16 in |+⟩, flag 17 in |0⟩. Apply CX(16,6), then CX(16,17), then CX(16,·) onto 7, 11, 3, 14, 10, then CX(16,17), then CX(16,2). Measure X on 16 and Z on 17. The support is {6,7,11,3,14,10,2} ∈ C5, weight 7.
5. **X check 2**, with flag. Same pattern with ancilla 18, flag 19, and the support in order 14 | 13, 8, 0, 7, 5 | 6. The support is in C5, weight 7.
6. **Accept** iff all five verification outcomes are trivial. Otherwise discard and repeat (repeat-until-success; heralded).

**Lemma 2 (stabilizer algebra, checked).**
- The encoder output has stabilizer group ⟨C5 (X-type), C_Z (Z-type)⟩, so it is exactly |+_L⟩.
- Without faults, every verification outcome is deterministic and trivial.
- After verification the ancillas are disentangled, and the data state is still |+_L⟩.

**4.2 Logical part.** Block A and block B are each prepared by 4.1. Then:
1. Transversal CNOT, A_j → B_j for j = 0..14.
2. Transversal T† on B_j (this is logical T).
3. Transversal CNOT, A_j → B_j.
4. Transversal X measurement of all 30 data qubits. Each block is decoded with the Hamming decoder of Lemma 1(d).

There are no QEC cycles between the logical gates. Correction is done once, by decoding at the logical measurement. Decoding corrects errors; it does not only detect them. The only postselection is the heralded preparation verification, as the card allows.

**Discard rate.** The first-order rejection probability per joint attempt (both blocks) is exactly 26 p_P + 10 p_M + (1288/15) p₂. At the Helios rates this is **9.34 %**.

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

**Consequences.**
- If all branches give the same logical flip f, the output is the ideal distribution shifted by f.
- If all branches give f = (0,0), the configuration is **benign**: the output is exactly ideal.

The verifier checks the following for every accepted fault pair:
- the computed distribution sums exactly to 1;
- every pair whose branches agree has exactly the loss of its flip; in particular, benign pairs have loss 0.

It also checks one hand-computed case where branches interfere.

---

## 6. Theorem 1 (whole-circuit single-fault tolerance)

**Theorem 1.** In 𝓔, consider any single fault: any Pauli at any CNOT, preparation, or T location, or any measurement flip, in either preparation gadget, in a verification circuit, in the transversal gates, or in the readout. Each such fault either flips a verification outcome (the attempt is discarded) or leaves the decoded logical output distribution exactly equal to the ideal one.

*Proof.* The verifier enumerates all 2135 single-fault events. 1324 are rejected and 811 are accepted. All 811 accepted events are benign, both by branch classification and by the exact formula of Lemma 3. ∎

The gadget-level property of the card also holds for each gadget:
- **Preparation:** every accepted single fault leaves an error on at most one data qubit, up to stabilizers. This holds for all 805 events of the gadget.
- **Transversal CNOT, T, readout:** a single internal fault leaves a one-qubit error per block.

**A subtlety this design had to solve.** Suppose a preparation gadget only bounds the X weight and the Z weight *separately*. An example is X_i Z_j with i ≠ j. Such an error is correctable for the CSS code, so it satisfies the card's gadget-level wording. But it is *not* safe here. The transversal T turns X_i into X_i Z_i. The second CNOT then copies Z_i into block A, where it meets Z_j and causes a logical error. So the preparation gadget must guarantee a single-qubit Pauli (X and Z on the same qubit). Negative control N9 exhibits an earlier gadget with exactly this failure: 52 harmful single faults.

---

## 7. Theorem 2 (exact second order) and Corollary C1 (certified break-even in 𝒩)

Let L_E = cos²(π/8) − P_succ(𝓔). The run is conditioned on acceptance of both preparations. Let L_U = cos²(π/8) − P_succ(unencoded).

**Theorem 2 (exact coefficients; exhaustive over all 2 263 930 pairs of fault events at distinct locations).**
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

- (b) There are 237 684 malignant accepted pairs (some branch fails). Their weighted count gives the logical-failure coefficients K_tt′: 94, 392, 392/3, 9166/15, 210, 280, 14254/15, 140/3, 5656/15, 194948/225 (same order as above). At the Helios rates, Σ K p p = 1.27×10⁻³. This is a leading-order bound on the probability that the decoded output is affected at all.
- (c) The unencoded run is enumerated exactly over all 65 536 fault configurations, in exact Q(ζ₈) state-vector arithmetic. Its first-order loss coefficients are u_P = u_M = 2cos²(π/8) = 1 + √2/2, u₂ = (8/15)(1+√2), and u₁ = √2/3. The full loss polynomial L_U(s), of degree 7, is computed exactly.

**Rigorous inequality.** Let F be the random fault set. Every accepted configuration with ≤ 1 fault has loss 0 (Theorem 1). Every configuration has loss ≤ cos²(π/8). Also P(F = given set) ≤ Π q_ℓ, P(≥3 faults) ≤ e₃(p) ≤ Λ³/6, and P(accept) ≥ 1 − Λ_prep. Therefore

  L_E ≤ [ Σ_{t≤t′} E_tt′ p_t p_t′ + cos²(π/8) Λ³/6 ] / (1 − Λ_prep),

where Λ = Σ_ℓ p_ℓ over all 229 locations and Λ_prep is the same sum over preparation-gadget locations. At the Helios rates, Λ = 0.1521 and Λ_prep = 0.1147.

**Corollary C1 (certified).** Set p_t = s·p_t^Helios for all four types. Then for **every s ∈ (0, 27/20]**,

  L_U(s)·(1 − Λ_prep s) − Σ E p p · s² − cos²(π/8) Λ³ s³/6 > 0.

Hence P_succ(𝓔) > P_succ(unencoded). *Proof:* the left side divided by s is a polynomial with Q(√2) coefficients. It is bounded below on 400 subintervals of [0, 27/20] by exact rational interval arithmetic, using 1.4142135623 < √2 < 1.4142135624. The method does not certify s = 7/5. ∎

At s = 1 (Helios component rates):
- exact leading-order encoded loss = 6.30×10⁻⁴;
- exact leading-order unencoded loss = 2.11×10⁻³;
- ratio = **0.299**.

**Predictions (leading order, not rigorous).**
- (P1) Keep p₁, p_P, p_M at the Helios values. Then the leading-order encoded and unencoded losses are equal at p₂* = 3.18×10⁻³. This corresponds to an average 2Q infidelity r₂* = 2.55×10⁻³. A conservative variant counts every malignant pair as a full loss (K instead of E). It gives p₂* = 1.61×10⁻³ (r₂* = 1.29×10⁻³). This is still above the Helios component rate.
- (P2) With the Helios system-level effective error (p₂ = 2.5×10⁻³, which includes 1Q and memory errors): the encoded loss is 3.16×10⁻³ and the unencoded loss is 4.06×10⁻³ (ratio 0.78). Break-even is still predicted at leading order. But here s = 2.53 is outside the certified range, and the higher-order terms (Λ ≈ 0.3) are not negligible.

---

## 8. Experimental proposal (what a hardware run would need)

| item | value |
|------|-------|
| physical qubits | 40 (2 × [15 data + 5 verification]) |
| two-qubit gates | 134 CNOTs: 2 × 52 for preparation + 30 transversal |
| non-Clifford | 15 physical T† gates (one transversal logical T) |
| mid-circuit measurements | 10 verification measurements, then heralded repeat-until-success |
| predicted discard rate | 9.34 % per joint preparation attempt (first order, Helios rates) |
| decoding | per-block Hamming lookup on the final X readout; no real-time feed-forward needed |
| unencoded comparison | 2 qubits, 2 CNOTs, 1 T, X readout; same figure of merit |
| shots for 3σ (5σ) separation of P_succ | 1.03×10⁶ (2.86×10⁶) per arm, from Bernoulli variance 1/8 and the leading-order gap 1.48×10⁻³ |

The shot count is large because the gap is about 10⁻³ and P_succ itself has variance 1/8 per shot. This is a real practical obstacle. It is not a modeling artifact.

---

## 9. What is exact, what is approximate, and what remains open

**Exact (computer-verified, no floating point in any decision):**
- Lemma 1, Lemma 2, Lemma 3 (with the consistency checks), Theorem 1, the coefficients of Theorem 2, the unencoded polynomial, and Corollary C1 *within model 𝒩*.

**Approximations and modeling assumptions:**
- Model 𝒩 has independent depolarizing gate faults and flip faults for preparation and measurement.
- Average infidelity is converted to a depolarizing probability with the factor (d+1)/d.
- SPAM is split equally between preparation and measurement.
- The Helios averages (over zones) are used as uniform per-gate rates. Their quoted uncertainties are not propagated. Only the central values are used.
- P1 and P2 are leading-order statements.

**Open gaps:**
1. **No hardware data.** The card's question (statistical significance on a real device) is not answered. That needs an experiment, about 10⁶ shots per arm.
2. **Memory, transport, leakage, crosstalk, and mid-circuit-measurement crosstalk** are not in the second-order coefficients. Theorem 1 still covers *single* memory faults (Section 2). The P2 scenario only folds them heuristically into an effective p₂. A schedule-resolved memory model for the Helios QCCD layout is open.
3. **Algorithmic non-triviality.** One-T instances are Clifford-equivalent to measuring a magic state (Section 1). Extending the analysis to multi-T phase-polynomial circuits (for example, a QAOA phase separator on a triangle) is open. These circuits use only transversal CNOT and T in this code. Without intermediate QEC, the transversal layers add pair counts that grow quadratically with depth. So deeper circuits will need interleaved verification or QEC cycles.
4. **Optimality.** The encoder and verification circuits were found by heuristic search. Smaller gadgets may exist. Hill-climbing reduced Σ K p p by about 5 % without a decisive gain.
5. The rigorous range (s ≤ 27/20) is limited by the crude three-fault tail bound Λ³/6. A sharper third-order enumeration would extend it.

---

## 10. Sources (checked online; no constants from memory)

- arXiv:2603.04584, Perlin et al., "Fault-tolerant execution of error-corrected quantum algorithms" (submitted 4 Mar 2026). The abstract reports "near-break-even performance" with the Steane code. Its Sec. II definition of gadget fault tolerance and its "extended rectangles or correlated decoding" remark motivate the card's stronger variant.
- arXiv:2511.05465, Ransford et al., "Helios: A 98-qubit trapped-ion quantum computer" (submitted 7 Nov 2025).
  - Abstract: 2.5(1)×10⁻⁵ (1Q), 7.9(2)×10⁻⁴ (2Q), 4.8(6)×10⁻⁴ (SPAM).
  - Sec. III.3.1: ε_eff,2Q = 2.0(3)×10⁻³, which "includes errors from 2Q gates, 1Q gates, and memory errors", and the 5/4 process/average-fidelity factor.
- Card "settled" items, read to confirm they do not already answer the card:
  - arXiv:2610.14202: distance-2 detection with postselection.
  - arXiv:2612.02257: integration demonstration on Bring's code; does not claim to beat unencoded.
  - arXiv:2607.24947: [[4,2,2]] detection only, no logical non-Clifford gate.
  - arXiv:2609.03194: Clifford benchmark only.
- Public GitHub tracker OpenRSI-Foundation/physics-commons: no issue or PR for PC-4814 / PC-004814 was found (read only).
