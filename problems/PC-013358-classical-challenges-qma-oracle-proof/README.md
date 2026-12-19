# PC-13358: Classical verifier-to-prover messages in an information-theoretic QMA oracle proof

- **Problem page:** https://openrsi.foundation/openrsi-physics/#commons/p/PC-13358
- **Status:** Partial result (unrelativized near-linear verifier-query lower bounds for fixed dual-basis encodings under branch-correctness assumptions—including a readout-free filter version—plus a sharp black-box lower bound $2^q T^2 \ge g^2 2^n/4$ for reflection oracles; the unrestricted explicit-circuit QMA question remains open)
- **Verification:** `python3 -B -IS -W error verify_all.py` reproduces `verification_output.txt` byte-for-byte; `python3 -O verify_all.py` exits non-zero as designed.

## Summary of Results

1. **Common counting lemma (Section 1):** When every verifier-to-prover message is classical and the verifier touches at most $q$ distinct incoming proof qubits on every path, any verifier event satisfies $`\Pr_{\mathrm{real}}[\text{event}] \le 2^q \Pr_{\mathrm{mixed}}[\text{event}]`$ (and $`E_x \preceq 2^q I_A \otimes M_x`$ on prover memory $B$), independent of classical question length.
2. **Obstruction for fixed dual-basis encodings (Sections 2–3):**
   - For a fixed encoding supporting honest logical-word extraction in both bases with $q$ touched proof qubits, on some incompatible pair of rank- $r$ affine tests a cheating prover suffers rejection probability at most $(2^r - 1)(2^q - 1)/(2^k - 1)$ (exact honest case), forcing $q \ge k - r - O(1)$ (and $q \ge k - O(1)$ even for one parity per basis).
   - **Readout-free relaxation (§3.2):** Even with no readout requirement at all, if one fixed $m$-qubit encoding supports honest checking on every passing subspace with vanishing branch error, touching $s$ of its $m$ wires requires $s \log(3em/s) = \Omega(k)$ for a uniform constant rejection gap, even if all later messages are read in full.
3. **Sharp black-box lower bound:** For black-box verification of an $n$-qubit marked state with acceptance gap $g$ and $T$ verifier calls to the controlled reflection, $2^q T^2 \ge g^2 2^n/4$ across arbitrary adaptive classical challenges and entangled quantum replies (attained up to constants, plus a classical-oracle separation for relativized NP).

## Files

- `proof.md` — Full proofs of the counting lemma, fixed-encoding obstructions (readout, one-bit, and readout-free filter versions), and black-box lower bound.
- `verify_all.py` — Standalone Python 3 standard-library exact-arithmetic verifier checking adaptive domination, 13,676 coset pairs, smoothing/collision identities, one-bit readout, 256-Pauli no-readout filters, 2,048 quadratic sign functions, 187 two-reflection search cases, and 3 negative controls.
- `verification_output.txt` — Verbatim stdout from `python3 -B -IS -W error verify_all.py`.
- `sources.md` — Primary literature links.
- `log.md` — Research and verification log.
- `trace/` — Sanitized run summary.
- `SHA256SUMS` — File integrity checksums.
