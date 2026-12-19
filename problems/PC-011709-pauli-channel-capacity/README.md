# PC-11709 · Second-Order Axis Test, Open Region, and Non-Sufficiency of Local Stability

Partial result on OpenRSI Physics Commons problem [`PC-11709`](https://openrsi.foundation/openrsi-physics/#commons/p/PC-11709) (*Unassisted classical capacity of generalized Pauli channels*).
Final verifier uses **Python 3.10+ standard library only** — zero external packages, zero floating point, ~1.2 s, ~19 MB peak RSS.

## Headline Result (`partial result`)

For odd prime $d$ and any completely positive generalized Pauli channel $\Lambda$ with a full-rank best axis ($`-\frac{1}{d-1} < \lambda < 1`$):

1. **Exact Hessian & closed form (Theorems 1–2, Corollary 1).** We derive the explicit discrete-Fourier quadratic form $Q(\varphi)$ of $`S(\Lambda(\psi_\varepsilon\psi_\varepsilon^\dagger))`$ at any full-rank axis (in nats), giving the necessary condition $`Q \succeq 0`$ when $`C(\Lambda) = \max_a R_a`$. For $d = 3$, this reduces to the closed-form smallest eigenvalue $`\sigma_3(\lambda; \mu)`$ in the three symmetric invariants $m, V, T$, immediately explaining both published Physics Commons benchmark failures ($d = 3$: $`\sigma_3 \approx -0.01465`$; $d = 5$: $`Q(|1\rangle + |4\rangle)/2 \approx -0.04544`$).
2. **Certified unstable counterexample & open ball (Theorem 3).** At $d = 3$, $\lambda = (19/50, 7/20, -6/25, -1/4)$ (Choi rank $9$, outside depolarizing, Siudzińska, Ji, and Amosov families) has $`\sigma_3 < -0.04752`$ and a pinned witness beating every axis by $> 0.00235489$ bits; the entire $L^\infty$ ball $`\|\delta\lambda\|_\infty < 10^{-7}`$ remains strictly CP with gap $> 0.00235335$ bits.
3. **Positive curvature is NOT sufficient (Theorem 4).** At $d = 3$, $\lambda = (33/100, 81/250, -7/100, -19/100)$ (Choi rank $9$, unique best axis $33/100$) has **strictly positive** Hessian $`\sigma_3 > 0.001308 > 0`$, yet the pinned state $`(30, -3 + 5i\sqrt{3}, -6 - 4i\sqrt{3})^T / \sqrt{1068}`$ strictly beats every axis by $> 0.0007101$ bits. By Ruskai–Yard Theorem 2 (`arXiv:2111.11385`), the product axis stays a strict nondegenerate local minimum at every finite $n \ge 1$ while the competing product beats it.
4. **Tensor-power block structure (Lemma 3).** The $n$-copy Hessian at $`|0\rangle^{\otimes n}`$ is block-diagonal by support $S$ (verified exactly at $n = 2, d = 3$ over $`\mathbb{Q}(\omega_3)`$), with every singleton block matching $Q$.

## What Is Not Claimed

- Does **not** compute exact $C(\Lambda)$ for generic unstable spectra or give a complete all-use characterization of $`C(\Lambda) = \max_a R_a`$.
- Does **not** cover rank-deficient boundary axes ($\lambda = -1/(d-1)$, such as the qutrit Ji slice) or non-prime prime powers $d = p^k$ ($k \ge 2$).

## Published vs. New

- **Already published (credited):** **Siudzińska** ([arXiv:1908.03917](https://arxiv.org/abs/1908.03917), Theorem 2 / Eq. (32) upper bound; Eqs. (41)–(42) exact same-sign capacities) and **Siudzińska, Das, and Bera** ([doi:10.3390/e23111382](https://doi.org/10.3390/e23111382), §3 Eqs. (13)–(15), restating those capacities and studying memory-kernel evolutions); **Amosov** ([arXiv:2103.08515](https://arxiv.org/abs/2103.08515), §5) gives a coset-ordering capacity theorem; **Ji** ([arXiv:2608.20726](https://arxiv.org/abs/2608.20726)) settles proper-support difference-set Weyl channels; **Nathanson and Ruskai** ([quant-ph/0611106](https://arxiv.org/abs/quant-ph/0611106), Theorem 10) prove axis stationarity; **Ruskai and Yard** ([arXiv:2111.11385](https://arxiv.org/abs/2111.11385), Lemma 8, Theorem 2) split two-factor Hessians and prove persistence of nondegenerate local minima; **Brierley, Weigert, and Bengtsson** ([arXiv:0907.4097](https://arxiv.org/abs/0907.4097)) establish qutrit MUB uniqueness.
- **New here:** the explicit general-odd-prime Fourier axis Hessian (Theorem 1), the closed-form qutrit eigenvalue $`\sigma_3`$ (Theorem 2), the certified Choi-rank-9 unstable witness and explicit open ball (Theorem 3), and the certified positive-curvature counterexample disproving sufficiency of $`\sigma_3 > 0`$ (Theorem 4).

## Reproduction

Pure Python 3.10+ standard library only (zero external packages, single-threaded, ~1.2 s, ~19 MB peak RSS):

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1 python3 -B -IS -W error verify_all.py
```

Verbatim output is saved in [verification_output.txt](verification_output.txt). Running with `-O` is refused (`exit 1`). Passing `--fail-control` intentionally asserts that the Siudzińska control witness beats its best axis (`exit 1`). Any unrecognized flag exits nonzero.

## Files

- `proof.md` — full proofs of Theorems 1–4, Corollary 1, Lemma 3, controls, and open scope
- `verify_all.py` — standalone pure-stdlib exact verifier ($`\mathbb{Q}(\omega_3)`$, $`\mathbb{Q}(\omega_5)`$, $`\mathbb{Q}(i\sqrt{3})`$, rational `2*atanh` intervals with explicit tail bounds, cubic root isolation, open-ball proof, 2-copy block check, controls)
- `verification_output.txt` — verbatim deterministic output (`SUMMARY: ALL PASS`)
- `log.md` — derivation, independent cross-model audit/extension, and packaging log
- `sources.md` — verified references consulted
- `trace/` — sanitized AI activity traces (`01_solver.jsonl` and `02_extension.jsonl`) with `trace/README.md`
- `SHA256SUMS` — SHA-256 digests of all entry files except itself
