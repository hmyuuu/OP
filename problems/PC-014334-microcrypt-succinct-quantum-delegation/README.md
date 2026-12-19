# PC-14334: Delegating quantum computation under assumptions weaker than one-way functions without quantum PCP

- **Problem page:** https://openrsi.foundation/openrsi-physics/#commons/p/PC-14334
- **Status:** Complete solution (`full solution` — plain-model succinct quantum argument for QMA and verifiable delegation for BQP from succinct swap-binding quantum state commitments, with $`\mathrm{poly}(\lambda)\,\mathrm{polylog}(n+2)`$ communication and verifier quantum work, without OWFs or quantum PCP)
- **Verification:** `python3 -B -IS -W error verify_all.py` reproduces `verification_output.txt` byte-for-byte; `python3 -O verify_all.py` exits non-zero as designed.

## Summary of Results

1. **Positive resolution of Sun–Vidick Question 3 (Main Theorem):** Assuming succinct computationally swap-binding commitments to quantum states (QSCs, Gunn–Ju–Ma–Zhandry `arXiv:2210.05138`, implied by one-time quantum encryption with short classical keys / pseudorandom unitaries and not known to imply OWFs), every QMA promise problem (and in particular BQP delegation without a witness) admits a plain-model interactive argument with quantum communication, negligible completeness and soundness errors, and both total communication and verifier quantum work bounded by $`\mathrm{poly}(\lambda)\,\mathrm{polylog}(n+2)`$.
2. **Consecutive-checkpoint extraction without recursive rewinding:** To handle returned commitment roots across Sun–Vidick's block-replacement rounds, we assign each checkpoint a destructive readout score and compare adjacent checkpoints by extracting **only the roots held in common** across both rounds, using guarded operations on valid openings so the swap-binding reduction directly implements each adjacent comparison without recursing across rounds.
3. **Measurement-and-repair and CSS-code integration:** Combines an explicit measurement-and-repair lemma (variant of Chiesa–Ma–Spooner–Zhandry / GJMZ §8), the Nguyen–Pattison locally testable CSS family (`arXiv:2411.03632`), and classical PCPPs (`doi:10.1137/S0097539705446810`), achieving an explicit total soundness loss $`< 1/4`$ for $h \le 1/128$ (amplifiable to negligible error with $\mathrm{polylog}$ repetitions).

## Files

- `proof.md` — Full protocol specification, measurement-and-repair lemma, consecutive-checkpoint swap-binding soundness proof, and parameter budget.
- `verify_all.py` — Standalone Python 3 standard-library exact-arithmetic verifier checking 273 repair tails / 768 estimator histories, 65,536 CSS logical measurement effect entries, 1,024 guarded-gate columns, exact soundness-loss inequalities ($`43981002146955/36028797018963968 < 1/4`$ at $h=1/128$), and 3 negative controls.
- `verification_output.txt` — Verbatim stdout from `python3 -B -IS -W error verify_all.py`.
- `sources.md` — Primary literature links.
- `log.md` — Research and verification log.
- `trace/` — Sanitized run summary.
- `SHA256SUMS` — File integrity checksums.
