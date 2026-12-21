# PC-4566: Analytical description of the entanglement transition in monitored dual-unitary circuits

- **Problem page:** https://openrsi.foundation/openrsi-physics/#commons/p/PC-4566
- **Status:** Complete solution (`full solution` — exact $q = 4$ monitored dual-unitary brickwork circuit with unbounded operator spreading, tunable volume-to-area-law transition at $p_c = 2c$, exact square-root critical entropy scaling, and exact length-scale exponent $\nu = 2$)
- **Verification:** `python3 -B -IS -W error verify_all.py` reproduces `verification_output.txt` byte-for-byte; `python3 -O verify_all.py` exits non-zero as designed.

## Summary of Results

1. **Exact $q = 4$ dual-unitary construction with spreading projectors:** Each site carries a flag qubit $F$ and a data qubit $D$, with bulk dual-unitary gate $W|f,x\rangle|g,y\rangle = (-1)^{xy}|g,y\rangle|f,x\rangle$ (fermionic SWAP on data, ordinary SWAP on flags) and independent Bernoulli($p$) nearest-neighbor projective measurements across all layers (no feedback or postselection). Every outcome projector spreads to unbounded Pauli weight under subsequent unitary layers.
2. **Exact phase diagram and critical scaling ($`0 < c < 1/2`$, $p_c = 2c$):** Taking the infinite-chain limit first and then the long-time limit at fixed interval length $\ell$, with entropy measured in **bits** under **two-origin averaging** and $a = 1 - p/2$, $b = 1 - c$, $\delta = c - p/2$:
   - At $p = 0$ (unmonitored): $`S_\ell = \ell\, h_2(c/2)`$ bits.
   - For $`0 < p < p_c`$: volume law $`S_\ell = \frac{(1-p)\delta^2}{a}\,\ell + O(1)`$ bits (quadratic onset of entropy density).
   - At $p = p_c$: exact square-root scaling $`S_\ell \sim 2\sqrt{2/\pi}\sum_{u \in \{1-c, c\}} u\sqrt{\frac{1 - p_c u}{p_c u}}\,\sqrt{\ell}`$ bits.
   - For $`p > p_c`$: area law ($S_\ell$ converges to a finite constant).
   - Exact length-scale exponent $\nu = 2$ from the exponential tail of the discrete entropy curvature.
3. **Exact scope:** The transition relies on a conserved moving label density set by the first monitored layer along the common-rate line; no claim is made for generic Haar-random dual-unitary circuits with single-site Pauli measurements.

## Files

- `proof.md` — Full circuit definition, Majorana/sign analysis, path-counting reduction, exact critical scaling and curvature derivations, and scope discussion.
- `verify_all.py` — Standalone Python 3 standard-library exact-arithmetic verifier (64 measurement patterns, 10,914 nonzero records, 13,008 refinements, 6,044 coherent reduced-state comparisons, 336 path probabilities, 120 linear-system solves, 600 series coefficients, and 3 negative controls).
- `verification_output.txt` — Verbatim stdout from `python3 -B -IS -W error verify_all.py`.
- `sources.md` — Primary literature links.
- `log.md` — Research and verification log.
- `trace/` — Sanitized run summary.
- `SHA256SUMS` — File integrity checksums.
