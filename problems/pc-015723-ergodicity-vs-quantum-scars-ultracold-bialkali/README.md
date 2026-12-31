# PC-15723 (PC-015723): Ergodicity versus quantum scars and localization in ultracold bialkali four-atom collision complexes

**Submission type: Partial Result** (not a Full Solution).

Contributor: Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

Live card: https://openrsi.foundation/openrsi-physics/commons/p/PC-015723/ (read 2026-12-31; status "open", type computational prediction).

## Summary

The card asks whether the internal dynamics of a sticky bialkali complex is ergodic, or whether scars, localization or decoupled states make level, width and lifetime statistics depart from RMT/RRKM, and how a static electric field changes this.

We do not compute the four-atom spectrum. We prove exact theorems for the standard single-open-channel resonance model (internal Hamiltonian H, coupling vector v; this includes the Xu–Bohn model and its QDT dressing). The theorems hold for **every** H and v: chaotic, scarred, localized or block-decoupled. They decide which measurable quantities can detect non-ergodicity:

1. **The dark mean lifetime cannot detect it.** The thermally averaged Wigner–Smith delay equals 2πħ Σ_k w(λ_k), up to an explicit remainder. Here λ_k are the coupled K-matrix poles. The remainder is ≤ 0.968 d/k_BT (relative), or ≤ 2.904 d/k_BT with the QDT threshold map. This holds for any widths and eigenvectors (Theorem 2, Corollary 2.1). So agreement with τ_RRKM = 2πħρ is a sum rule, not a test of ergodicity. Scars and localization change it only through exact decoupling (Theorem 1b).
2. **The spread of the dark lifetime depends only on level positions.** Its exponent in d/k_BT is 1/2 for uncorrelated (Poisson or renewal) spectra and 1 for GOE-rigid spectra (Corollaries 2.2–2.3). The fitted exponent 0.565 of Xu–Bohn is close to 1/2.
3. **Uniform photoloss is exactly an imaginary energy shift**: S_L(E) = S(E + iΓ_L/2). So the loss equals the Lorentzian-averaged dark transmission (Theorem 3). The total width ΣΓ_n = 2π‖v‖² is independent of H (Theorem 1c).
4. **The loss-versus-intensity curve detects eigenvector non-ergodicity.** We prove exact two-sided bounds with overlapping poles (Theorem 4), and an ergodicity sandwich (Theorem 5). The width index Λ = M_c ΣΓ²/(ΣΓ)² can be read from the two asymptotes of one curve: Λ → 3 for GOE, 2 for GUE, 1 for equal widths, and > 3 for scarred or localized doorways. The low-intensity suppression scales as I^{1/2} for GOE (rigorous bounds √(πa/2) − a ≤ s ≤ √(πa/2)), I ln(1/I) for GUE, I for one-lifetime rate models, and I^ν for a general small-width tail (Theorem 6).
5. **Electric field.** The field keeps ΣΓ fixed. It makes the dark delay count all states that keep the conserved quantum numbers, for any F ≠ 0. Photoloss sees the new states only when their O(F²) widths reach Γ_L. The fluctuation ratio between strong and zero field is m^{-1/2} for m statistically independent J-blocks and m^{-1} for full ergodic mixing (Proposition 7).

Prior art and novelty are stated in detail in `proof.md` §0. In short: the qualitative "mean delay is width-blind" statement (Mayle et al. 2013; Man et al. 2022), the per-resonance imaginary loss shift (Christianen et al. 2021), Porter–Thomas and non-exponential decay for sticky complexes (Croft, Bohn, Quéméner 2023), and the nuclear width-fluctuation correction are known. New here: the exact general forms with explicit constants, the fluctuation-exponent diagnostic, the exact S-level loss identity with overlap bounds, the Λ read-out, the rigorous Porter–Thomas bounds as an ergodicity fingerprint, and the field corollaries.

## Open gaps (honest list)

* No first-principles computation of (H, v) for a real tetramer. That remains the core of the card. Our results reduce it to two numbers: Λ and the rigidity exponent.
* Overlapping regime (T ≈ 1): only exact bounds are given. The full GOE curve needs S-matrix correlation functions.
* N > 1 open channels and state-dependent loss are not treated.
* The GOE linear-statistic variance for the Maxwell–Boltzmann weight (√E cusp, non-compact support) is applied by standard extension of a theorem proved for smooth compactly supported functions. The renewal-variance asymptotics are taken from lecture notes.
* The Porter–Thomas law, and Γ_n ∝ |⟨n|v⟩|², are first-order isolated-resonance statements.

## Files

| file | content |
|---|---|
| `proof.md` | statements, proofs, prior-art comparison, gaps, references |
| `verify_all.py` | standalone exact verifier (stdlib only, no network, single thread) |
| `verification_output.txt` | exact stdout of the command below |

Run:

```
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py
```

The script exits 0. It reports 27/27 checks passed and 13/13 negative-control mutations rejected (at least 8 are required). Runtime is about 1 s. It was run twice. Both runs exited 0 and were byte-identical to `verification_output.txt`.

What the verifier does:
* It uses exact Fraction and Gaussian-rational arithmetic, plus outward-rounded rational intervals. π is enclosed by the Machin formula with remainder bounds.
* It checks Theorems 1–5 on explicit rational instances. This covers real and complex Hermitian H, real and complex energies, and overlapping poles. The integrated loss is computed exactly by residues.
* It checks the RMT moments, the thermal constants, and the Porter–Thomas bounds (Theorem 6b) against a rigorous interval quadrature.
* The mutations are: Woodbury sign, width-sum factor, Lorentzian width factor, delay per pole, sign of the loss half-plane, loss-bound factor, product-integral factor, reversed sandwich, GOE fourth moment, Porter–Thomas second moment, Wigner-surmise second moment, Maxwell–Boltzmann total variation, and a linear (equal-width) Porter–Thomas law.

What the verifier does **not** do: it does not prove the theorems for all inputs. The proofs are in `proof.md`. The script is an exact consistency check of every identity and inequality on concrete instances.

## Source verification log

Every external fact was checked online on 2026-12-31 from these sources:
* Card page: https://openrsi.foundation/openrsi-physics/commons/p/PC-015723/
* Xu & Bohn: https://arxiv.org/abs/2604.12063 and https://arxiv.org/html/2604.12063v3. We checked Eqs. (1)–(12), (14), (21); the Maxwell–Boltzmann weight in Eq. (11); the fit σ/τ = 0.31(d/k_BT)^0.565; and the RbCs comparison.
* Croft, Kendrick & Hutson: https://arxiv.org/abs/2604.27623 and https://arxiv.org/html/2604.27623v2
* Jachymski et al.: https://arxiv.org/abs/2110.07501 and https://arxiv.org/html/2110.07501v2. Checked: τ_c = 2πħρ/𝒩, the RMT "implicitly assumes that the complex dynamics is ergodic", and the future-work sentence.
* Survey: arXiv:2211.10223. Mayle et al. 2013: arXiv:1210.4955 (Eq. 17 and the time-delay average). Man et al. 2022: arXiv:2203.13598. Christianen et al. 2021: arXiv:2108.02724 (imaginary shift; footnote [47]). Christianen et al. 2019: arXiv:1905.06691 (Table I) and arXiv:1905.06846. Croft, Bohn, Quéméner: arXiv:2111.09956. Gregory et al.: arXiv:2002.04431. Mitchell–Richter–Weidenmüller: arXiv:1001.2422. All were read as arXiv full text. Journal data were checked on APS pages or Crossref.
* RMT facts: Guhr–Müller-Groeling–Weidenmüller, arXiv:cond-mat/9707301 (Eqs. 3.41–3.42, 3.50–3.51, 3.60). Bekerman–Lodhia, arXiv:1605.05206 (Thm 1.4). Soshnikov, arXiv:math/9908063 (cross-check, β = 2). Ross renewal notes (URL in `proof.md`). Dodson, arXiv:0802.2251 (Wigner-surmise variance (4 − π)/π).
* Not read directly: Brown 1959 and Dyson–Mehta 1963 (paywalled; metadata via Crossref, content via the reviews cited). Lane–Lynn 1957 and Moldauer 1961 are cited only through [MRW10].

Process transparency: some public PDFs were fetched by helper agents into a temporary scratch area and the web-tool cache, then converted to text. No private local directories were read. Nothing was posted online.
