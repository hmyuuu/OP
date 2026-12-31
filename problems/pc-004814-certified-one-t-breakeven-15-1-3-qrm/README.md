# PC-4814 — Partial Result: a certified one-T break-even design on the [[15,1,3]] code

**Card:** PC-4814 (`PC-004814`) — Algorithmic break-even for a fault-tolerant, error-corrected quantum algorithm
(https://openrsi.foundation/openrsi-physics/commons/p/PC-004814/, posed in arXiv:2603.04584)

**Contributor:** Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

**Status: Partial Result.** This is not a Full Solution. The card asks for a hardware experiment, and no hardware was run. This work takes up the card's suggested first step: the smallest algorithm instance with one logical T gate whose encoded run could beat the physical run on a trapped-ion device. It solves that step completely at the level of design and noise-model theory.

## What is new

1. **A whole-circuit fault-tolerant protocol.** The instance is the two-qubit Ising ZZ phase exp(iπ/8 Z⊗Z) on |++⟩, compiled as CNOT·T·CNOT, with X readout. The figure of merit is P(++) = cos²(π/8). Each logical qubit is one [[15,1,3]] quantum Reed–Muller block.
   - Logical T is transversal (physical T† on all 15 qubits).
   - Logical CNOT is transversal.
   - The readout is transversal and decoded with a Hamming lookup. Errors are corrected, not discarded.
   - The only postselection is a heralded preparation of |+_L⟩. It uses a 30-CNOT encoder, one weight-4 Z check, and two flagged weight-7 X checks. The discard rate is reported.
   - The design needs 40 qubits and 134 CNOTs.
2. **Theorem 1 (exhaustive).** All 2135 single-fault events were enumerated. Every single fault anywhere in the circuit is either rejected or leaves the decoded output distribution *exactly* ideal. This satisfies the card's gadget-level condition. For this instance it also satisfies the stronger whole-computation condition.
   - The proof exposes a trap. A preparation gadget can be correct for X and Z errors *separately* and still fail after a transversal T. In that case X_i Z_j becomes uncorrectable. Negative control N9 shows a gadget with this failure.
3. **Lemma 3 (exact coherent T branches).** A Pauli fault before the transversal T splits into the branches X(I−iZ)/√2. The lemma gives the exact decoded output distribution for any fault configuration, including interference between branches with equal syndromes.
4. **Theorem 2 (exact second order).** All 2 263 930 pairs of fault events were enumerated. This gives the exact coefficients E_tt′ ∈ Q(√2) of the encoded loss cos²(π/8) − P_succ. The unencoded loss polynomial was computed exactly over all 65 536 configurations.
5. **Corollary (rigorous, in the stated noise model).** Rates are taken from the primary source (Helios, arXiv:2511.05465): p₂ = 9.875×10⁻⁴, p₁ = 3.75×10⁻⁵, p_P = p_M = 2.4×10⁻⁴. Scale all of them by s. Then the encoded run beats the unencoded run for every s ∈ (0, 27/20]. The proof uses exact interval arithmetic.
   - At s = 1 the leading-order losses are 6.30×10⁻⁴ (encoded) and 2.11×10⁻³ (unencoded). The ratio is 0.30.
   - The leading-order break-even threshold is p₂* ≈ 3.18×10⁻³ (average 2Q infidelity ≈ 2.55×10⁻³).
6. **Experimental budget.** The discard rate is 9.3 % per joint preparation attempt. A 3σ separation needs about 1.0×10⁶ shots per arm, and 5σ needs about 2.9×10⁶.

## Exact vs approximate vs open

- **Exact:** code facts, gadget correctness, Theorem 1, the coefficients in Theorem 2, the unencoded polynomial, and the certified inequality *inside the noise model*.
- **Approximate:** the noise model has independent depolarizing gate faults and flip faults for SPAM, with no memory, leakage, or crosstalk terms. SPAM is split equally. The system-level and threshold statements are leading order only.
- **Open:**
  - the hardware experiment itself;
  - schedule-resolved memory and transport errors (Theorem 1 already covers single memory faults);
  - algorithmically non-trivial multi-T instances, because one-T circuits are Clifford-equivalent to magic-state readout;
  - gadget optimality;
  - a sharper third-order tail.

See `proof.md`, Section 9.

## Files

- `proof.md` — full statement, proofs, tables, sources, and open gaps.
- `verify_all.py` — standalone verifier. It uses only the Python standard library, makes no network calls, runs single-threaded, and decides everything with exact arithmetic (Fraction, GF(2), Q(ζ₈), and Q(√2) with rational bounds on √2). It includes 12 negative-control mutations, and each one must be rejected.
- `verification_output.txt` — the byte-exact stdout of the command below.

## Reproduce

```
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py
```

The run takes about 15–25 s on a laptop and exits 0 with `RESULT: ALL CHECKS PASSED`. To compare with the recorded output:

```
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py | cmp - verification_output.txt
```
