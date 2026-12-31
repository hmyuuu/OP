# PC-4814 — Partial Result: a one-T [[15,1,3]] design. Break-even is certified only without memory faults; with Helios memory errors the encoded run provably loses

**Card:** PC-4814 (`PC-004814`) — Algorithmic break-even for a fault-tolerant, error-corrected quantum algorithm
(https://openrsi.foundation/openrsi-physics/commons/p/PC-004814/, posed in arXiv:2603.04584)

**Contributor:** Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

**Status: Partial Result (revision 1).** This is not a Full Solution. The card asks for a hardware experiment, and no hardware was run. This work takes up the card's suggested first step: the smallest algorithm instance with one logical T gate. It gives a complete design, exact noise-model theory, and an honest answer for Helios: **with the published Helios memory error, this design does not reach break-even.**

## What changed in revision 1

1. **Memory faults with an explicit layer schedule** (reviewer point 1). The circuit now has an explicit 26-layer ALAP schedule with 792 memory locations: one per live qubit per two-qubit-gate layer. The rates come from arXiv:2511.05465, Table II (linear memory error 5(1)×10⁻⁴, so p_I = 7.5×10⁻⁴) and Table A5 (depth-1 value 6.0(3)×10⁻⁴, so p_I = 9.0×10⁻⁴). Theorem 1, Theorem 2, and the break-even analysis were redone with these faults.
2. **The break-even claim is restricted to the memory-free model 𝒩₀.** This applies to the headline, Corollary C1, the threshold P1, and the shot budget. The former P2 (break-even at the Helios system-level error) is **withdrawn**.
3. **Fault-model correction** (reviewer point 2). proof.md Section 2 now quotes arXiv:2603.04584 Sec. II in full. That definition includes single-qubit memory errors. The original model 𝒩₀ does not, so it is not the same definition.

## Results

1. **Protocol.** The instance is exp(iπ/8 Z⊗Z) on |++⟩, compiled as CNOT·T·CNOT, with X readout. Each logical qubit is one [[15,1,3]] block. Logical T and CNOT are transversal. The readout is decoded with a Hamming lookup. The only postselection is a heralded |+_L⟩ preparation: a 30-CNOT encoder, one weight-4 Z check, and two flagged weight-7 X checks. The design uses 40 qubits, 134 CNOTs, and 26 two-qubit-gate layers.
2. **Theorem 1 (exhaustive).** Every single fault is either rejected or leaves the decoded output distribution exactly ideal. This holds for all 2135 gate/SPAM events, and for all 4511 events including the 2376 memory events of the schedule. So the design is single-fault tolerant also under the Sec. II definition of arXiv:2603.04584.
3. **Lemma 3.** The exact coherent formula for Pauli faults through the transversal T layer.
4. **Theorem 2 and Theorem 2-M (exact second order).**
   - The ten gate/SPAM coefficients E_tt′ ∈ Q(√2) come from brute force over all 2 263 930 fault pairs.
   - Five new memory coefficients E_tI come from an exact signature-class method, which reproduces the ten gate/SPAM coefficients as a cross-check. For example, E_II = 935401/72 + (1298939/144)√2 ≈ 25748.
   - The unencoded loss polynomial is exact with and without memory. Its memory coefficient is u_I = 1 + (5/6)√2.
5. **Corollary C1 (𝒩₀ only, rigorous).** Without memory faults, the encoded run beats the unencoded run for all rates up to 1.35× the Helios component rates. This is a statement about a memory-free device only.
6. **Theorem R (𝒩_I, rigorous).** At the Helios gate and SPAM rates, the encoded run is **worse** than the unencoded run for every p_I ∈ [3×10⁻⁴, 9×10⁻⁴] and at 9.45×10⁻⁴. At p_I = 7.5×10⁻⁴:
   - leading-order losses: 2.11×10⁻² (encoded) and 3.73×10⁻³ (unencoded), ratio 5.6;
   - certified bound: L_E ≥ 5.11×10⁻³ > L_U.
7. **Memory threshold (P3, leading order, exact algebraic root).** p_I* = 1.5212×10⁻⁴, an average memory infidelity of 1.01×10⁻⁴. Helios Table II is 4.9× above it. Break-even is certified rigorously for p_I ≤ 4.3×10⁻⁵ (Corollary C2).
8. **Sensitivity.** The reversal also holds with an ASAP schedule (p_I* = 1.39×10⁻⁴) and with pure-dephasing memory (p_I* = 1.72×10⁻⁴).
9. **Experiment.** A positive shot budget exists only below p_I*. Examples: 1.0×10⁶ shots per arm for 3σ without memory, and 5.5×10⁶ at p_I = 10⁻⁴. At the Helios memory rate the predicted gap is negative, so no number of shots shows break-even with this design.

## Exact vs approximate vs open

- **Exact:** code facts, gadget correctness, Theorem 1 (with and without memory), the coefficients of Theorems 2 and 2-M, the unencoded polynomials, the algebraic threshold p_I*, and the certified inequalities C1, C2, and R *inside their noise models*.
- **Approximate:**
  - faults are depolarizing Pauli faults, and memory is one Pauli channel per live qubit per layer;
  - leakage, slow (quadratic) and coherent memory noise, transport details, and crosstalk are not modeled;
  - SPAM is split equally;
  - P1 and P3 are leading order.
- **Open:**
  - the hardware experiment;
  - the rigorous status for 4.3×10⁻⁵ < p_I < 3×10⁻⁴;
  - a memory-aware design with fewer idle qubit-layers (the serial flagged X checks dominate);
  - multi-T instances, because one-T circuits are Clifford-equivalent to magic-state readout;
  - gadget optimality.

See `proof.md`, Section 11.

## Files

- `proof.md` — full statement, proofs, the layer schedule, tables, sources, and open gaps.
- `REVISION_REPLY.md` — point-by-point reply to the reviewer.
- `verify_all.py` — standalone verifier. It uses only the Python standard library, makes no network calls, runs single-threaded, and decides everything with exact arithmetic (Fraction, GF(2), Q(ζ₈), and Q(√2) with rational bounds on √2). It has 66 positive checks and 22 negative-control mutations, and each mutation must be rejected. Mutations N13–N22 test the revision directly: dropping memory, the withdrawn P2 folding, a broken schedule, a shifted threshold, over-extended certificates, an unfair unencoded arm, memory only on gate-active qubits, and the 𝒩₀-versus-Sec.-II mix-up.
- `verification_output.txt` — the byte-exact stdout of the command below.

## Reproduce

```
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py
```

The run takes about 40 s on a laptop and exits 0 with `RESULT: ALL CHECKS PASSED`. To compare with the recorded output:

```
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py | cmp - verification_output.txt
```
