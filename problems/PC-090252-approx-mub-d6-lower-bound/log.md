# Work Log · PC-90252 Lower Bound

- **2026-12-18 (20:07–20:18 UTC):** Independent research and derivation (Codex `gpt-6.3-astra`, `xhigh`).
  - Checked `arXiv:2611.06917v1` (p. 34 strong unextendibility, Theorem 3, §IV A, Supplement 5), `arXiv:math/0211449` (Sombra Lemma 1.3), `arXiv:1310.6617` (D'Andrea–Sombra sparse eliminant), and pinned `#2719` (`b5e0893`).
  - Reduced the phase torus from 50 to 42 variables (70 to 58 in the quartet-only case) using orthogonality to a reference column plus explicit modulus penalties; derived transfer constants `C_2 = 23,955,879,600` and `C_3 = 51,261,044,400`.
  - Expanded `302,971` monomials for the main residual (`863,251` quartet-only), proved exact normalized volume bounds and column-permutation multiplicity `K = 2880` (`69120`), and cross-checked at fourth roots of unity over Gaussian integers under all 120 row permutations.
  - Obtained `mu(6,4) > 1/sqrt(6) + 2^(-8*10^47)` (and simpler `2^(-10^52)` with `K = 1` and coarse volume; quartet-only `2^(-8*10^69)`).
- **2026-12-18 (20:18–20:33 UTC):** Independent read-only cross-model audit (Claude Code Opus 5.5, `xhigh`).
  - Verdict: `APPROVE_GRADE_A`, `P0_COUNT: 0`, `P1_COUNT: 0`.
  - Independently re-derived the transfer constants, checked the perturbation/multiplicity lemma for degenerate/continuous minima, re-implemented the residual expansion and volume integrals with a different data model, and replayed `verify_all.py` byte-for-byte.
  - Confirmed no newer `PC-90252` submissions on GitHub through `#3274`.
- **2026-12-19:** Pre-staging P2 polish pass.
  - Removed location tag from `sources.md`.
  - Updated D'Andrea–Sombra `(3.12)` page reference in `proof.md` from p. 20 to p. 21 and cited Proposition 3.13 and §5 (`d_A = 1`).
  - Replaced vacuous `--control zero` in `verify_all.py` with computational `--control multiplicity` (injects `K = 2881` and verifies rejection), standardized final line to `PASS`, re-ran `verify_all.py` and all three negative controls, exported allowlist-sanitized `trace/trace.jsonl`, and sealed `SHA256SUMS`.
