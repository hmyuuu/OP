# Work Log · PC-11709

All timestamps are UTC.

## Stage 1 — Initial derivation and witness (2026-12-18 23:45–23:54Z)

- Read the problem statement (`PC-11709`) and the primary source Siudzińska (`arXiv:1908.03917`, v1).
- Derived **Theorem 1** (general odd-prime Fourier Hessian $Q(\varphi)$ at any full-rank axis), **Corollary 1**, **Theorem 2** (closed-form qutrit minimum $`\sigma_3`$), **Lemma 3** (tensor-power block-diagonality), and **Theorem 3** (rational Choi-rank-9 counterexample $(19/50, 7/20, -6/25, -1/4)$ with pinned witness $(500, -4 - 51i\sqrt{3}, 51i\sqrt{3})^T$).
- Checked numerically with SymPy and `mpmath` (`verify_all.py`, 28 PASS lines).

## Stage 2 — Independent cross-model audit and Theorem 4 extension (2026-12-19 00:03–00:10Z)

- Read the full source papers (Siudzińska 2020, Siudzińska–Das–Bera 2021, Amosov 2022, Ji 2026, Nathanson–Ruskai 2007, Ruskai–Yard 2023, Brierley–Weigert–Bengtsson 2010) and verified no overlap with the Fourier quadratic form, closed-form $`\sigma_3`$, rational tuple, or vanishing-curvature locus.
- Replayed the Stage-1 script read-only (28/28 PASS lines matched byte-identically) and identified four groups of fixes (applied during Stage 3 packaging):
  1. **Theorem 2 derivation cross term:** changed printed $`-\mathrm{Re}(zB)`$ to $`-2\,\mathrm{Re}(zB)`$ (the theorem statement and code already had the right factor of $2$).
  2. **Entropy rounding and units:** corrected the inward-rounded upper bound on $S$ to outward-rounded $S < 0.96291736550959878$ nats and wrote the bit conversion explicitly ($`R_a = \log_2 d - H_{\mathrm{nat}}(q_a)/\ln 2`$).
  3. **Scope and prior-art attribution:** excluded the identity Weyl operator from the multiplier rule, restricted Theorem 1 / Corollary 1 to full-rank axes ($`-\frac{1}{d-1} < \lambda < 1`$), defined $\kappa(0) = d$, distinguished the qutrit Ji boundary slice ($\lambda = -1/2$) and Siudzińska's common-sign condition, credited Nathanson–Ruskai Theorem 10 and Ruskai–Yard Lemma 8 / Theorem 2, and separated the linear $X$ and second-order $Y$ cross-term arguments in Lemma 3.
  4. **Controls and pure-stdlib certification:** replaced non-CP algebraic test tuples with strictly CP admissible controls, omitted unimplemented random-sample remarks, pinned both witness vectors explicitly, and enforced nonzero exit on failed controls.
- Contributed **independent pure-stdlib rational interval verification** (mixing all nine Weyl conjugations over $`\mathbb{Q}(i\sqrt{3})`$, `2*atanh` with explicit tail bounds, cubic bisection to $< 10^{-69}$), the **explicit open-ball bound** ($`\|\delta\lambda\|_\infty < 10^{-7}`$), and **Theorem 4** — the certified Choi-rank-9 positive-curvature counterexample $(33/100, 81/250, -7/100, -19/100)$ with $`\sigma_3 > 0.001308`$ beaten by $(30, -3 + 5i\sqrt{3}, -6 - 4i\sqrt{3})^T / \sqrt{1068}$ by $> 0.0007101$ bits.

## Stage 3 — Packaging and intake audit fixes (2026-12-19 02:31–03:05Z)

- Applied all audit corrections and consolidated everything into a single deterministic Python 3.10+ stdlib verifier `verify_all.py` covering exact $`\mathbb{Q}(\omega_3)`$ and $`\mathbb{Q}(\omega_5)`$ Weyl/off-diagonal identities, exact polynomial identities for Theorems 1–2, rigorous interval certification of both Commons benchmarks (using exact integer vector $`\varphi = |1\rangle + |4\rangle`$ at $d = 5$), Theorems 3 and 4, the open ball, exact $16 \times 16$ 2-copy block-diagonality (Lemma 3), admissible CP controls, `-O` refusal, and `--fail-control`.
- Ran twice under `OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1 python3 -B -IS -W error verify_all.py`: byte-identical output (~1.2 s, ~19 MB peak RSS); `--fail-control`, `-O`, and unrecognized flags all exit `1`.
- Exported sanitized traces for both contributing sessions (`trace/01_solver.jsonl` and `trace/02_extension.jsonl`).
