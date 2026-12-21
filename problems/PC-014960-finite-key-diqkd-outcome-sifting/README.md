# PC-14960: Finite-key security of photonic DI-QKD with outcome-dependent sifting

- **Problem page:** https://openrsi.foundation/openrsi-physics/#commons/p/PC-14960
- **Status:** Complete solution (`full solution` — finite, fixed-length composable DI-QKD certificate with correctness and abort-weighted secrecy errors $\le 2^{-64}$ for sequential devices with arbitrary memory, retaining both independent outcome-dependent discard lists and Alice's noisy preprocessing, with explicit positive-key regions for 87.5% heralded efficiency and 20 m / 80 m Liu et al. frequency targets)
- **Verification:** `python3 -B -IS -W error verify_all.py` reproduces `verification_output.txt` byte-for-byte; `python3 -O verify_all.py` exits non-zero as designed.

## Summary of Results

1. **Finite-key composable security with outcome-dependent sifting (Sections 1–6):** Using quantum probability estimation (accumulating the joint string including both public discard lists and paying for their full ordered sequence without any Markov condition on the public flags, addressing Sandfuchs & Wolf `arXiv:2306.07364`), we prove a finite fixed-length security certificate with correctness error $\le 2^{-64}$ and abort-weighted secrecy error $\le 2^{-64}$ against arbitrary sequential quantum devices with memory and no dimension or stationarity assumption.
2. **Certified positive-key regions in the 87.5% loss regime (Section 7):** With independent setting choices (schedule I), explicit linear half-spaces in observed counts certify:
   - **$8 \times 10^{10}$ secret bits** from $10^{15}$ trials in an 87.5%-efficiency independent-loss model (5% pair probability, vacuum otherwise) at Liu et al.'s 20 m parameters ($p = 0.96, q = 0.13$);
   - **$2 \times 10^{13}$ secret bits** from $10^{19}$ trials at a target within $2 \times 10^{-11}$ of Liu et al. Table VII (20 m) with $p = 0.998, q = 0.25$;
   - **$10^{17}$ secret bits** from $10^{24}$ trials for the 80 m target with $p = 0.99995, q = 0.39$;
   - **3,600,000 secret bits** from $1.44 \times 10^9$ trials under schedule B (`pair`).
3. **Quantified gap vs. outcome-independent sifting (Section 8):** Derives the exact difference of the two limiting lower bounds from Section 8, $`R_{\mathrm{ind}} - R_{\mathrm{sift}} = I(\text{raw pair}; \text{flags}) + (T - p^2)(1 - h(q))G + D_p - T D_1`$, giving certified gaps $0.00002729$ (20 m), $0.00000054$ (80 m), and $0.00040860$ (`weak`, 87.5% loss) bits per key-setting trial under that interpretation.

## Files

- `proof.md` — Full composable finite-key proof, exact matrix-witness chart reduction, positive-key half-space, parameter tables, and comparison with Liu et al. and outcome-independent sifting.
- `verify_all.py` — Standalone Python 3 standard-library exact-arithmetic verifier (3,193 certified boxes, 79,825 exact positive-definite coefficient checks, exact quantum realizability checks, all 9 finite-key parameter budgets, and 2 negative controls).
- `verification_output.txt` — Verbatim stdout from `python3 -B -IS -W error verify_all.py`.
- `sources.md` — Primary literature links.
- `log.md` — Research and verification log.
- `trace/` — Sanitized run summary.
- `SHA256SUMS` — File integrity checksums.
