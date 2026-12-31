# PC-15723 (PC-015723): Ergodicity versus quantum scars and localization in ultracold bialkali four-atom collision complexes

**Submission type: Partial Result** (not a Full Solution).

Contributor: Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

Live card: https://openrsi.foundation/openrsi-physics/commons/p/PC-015723/ (read 2026-12-31; status "open", type computational prediction).

## Revision 1 (2026-12-31)

This version answers the three review points on Issue #15907:
1. The criterion "Λ > 3 indicates eigenvector non-ergodicity" is withdrawn. `proof.md` Proposition 5.3 gives the exact finite-M mean and variance of Λ, the large-M limit, and finite-M thresholds with a certified false-alarm probability. The value 3 is now only the M → ∞ limit.
2. Proposition 7(d) now gives the general ratios √m ρ_{J_0}/ρ_tot and ρ_{J_0}/ρ_tot. m^{-1/2} and m^{-1} hold only for equal block densities, and that assumption is stated and discussed.
3. The prior-art section is corrected. Xu–Bohn Eq. (20), Fyodorov–Savin–Sommers 2005, Man et al. 2022 (Suppl. Sec. V.B.2) and Frye–Hutson 2019 are credited. Results they contain are no longer claimed as new.

## Summary

The card asks whether the internal dynamics of a sticky bialkali complex is ergodic, or whether scars, localization or decoupled states make level, width and lifetime statistics depart from RMT/RRKM, and how a static electric field changes this.

We do not compute the four-atom spectrum. We prove exact statements for the standard single-open-channel resonance model (internal Hamiltonian H, coupling vector v; this includes the Xu–Bohn model and its QDT dressing). The statements hold for **every** H and v: chaotic, scarred, localized or block-decoupled. They decide which measurable quantities can detect non-ergodicity:

1. **The dark mean lifetime cannot detect it.** That the averaged delay is width-blind is known (Frye–Hutson 2019; Mayle et al. 2013; Man et al. 2022; Xu–Bohn). We add explicit constants. The thermally averaged Wigner–Smith delay equals 2πħ Σ_k w(λ_k) up to a remainder. Here λ_k are the coupled K-matrix poles. The remainder is ≤ 0.968 d/k_BT (relative), or ≤ 2.904 d/k_BT with the QDT threshold map. This holds for any widths, eigenvectors and overlap (Theorem 2, Corollary 2.1).
2. **The spread of the dark lifetime depends on level positions only.** For independent resonances its scaling (d/k_BT)^{1/2} is Xu–Bohn's Eq. (20). We add the explicit leading coefficients (0.5642 for Poisson levels, 0.2949 for independent Wigner-surmise spacings). We also show that a GOE-rigid spectrum gives exponent 1 instead (Corollaries 2.2–2.3).
3. **Uniform photoloss is an imaginary energy shift**, S_L(E) = S(E + iΓ_L/2). This is standard (Fyodorov–Savin–Sommers 2005). We use it as a tool. New here are exact two-sided bounds on the integrated loss with overlapping poles (Theorem 4). The total width ΣΓ_n = 2π‖v‖² does not depend on H (elementary trace identity).
4. **The loss-versus-intensity curve gives the width index Λ = M_c ΣΓ²/(ΣΓ)².** Λ is read from the two asymptotes of one curve (Theorem 5, Corollary 5.2). For an ergodic (GOE, Porter–Thomas) doorway at finite M: E Λ = 3M/(M + 2), Var Λ = 24M²(M − 1)/((M + 2)²(M + 4)(M + 6)) < 24/M, and √M(Λ − 3) → N(0, 24). So P(Λ > 3) is about 27% at M = 20 and 46% at M = 1000, and "Λ > 3" is **not** a finite-M test. The revised test rejects ergodicity at false-alarm level α only if Λ ≥ c_α(M). Certified values: c_0.05 = 5.54 (M = 20), 4.47 (M = 100), 3.42 (M = 1000). GUE values are given too (Proposition 5.3). At low intensity the loss suppression scales as I^{1/2} for GOE (rigorous bounds √(πa/2) − a ≤ s ≤ √(πa/2)), I ln(1/I) for GUE, I for one-lifetime rate models, and I^ν for a general small-width tail (Theorem 6).
5. **Electric field.** The field keeps ΣΓ fixed. That any F ≠ 0 raises the averaged dark delay is Man et al. 2022 (Suppl. Sec. V.B.2). We bound the photoloss contribution of the new narrow poles by O(F²) (Proposition 7c). The ratio of relative dark-delay fluctuations, strong field to zero field, is √m ρ_{J_0}/ρ_tot for m independent J-blocks and ρ_{J_0}/ρ_tot for full mixing. Equivalently, n·r_F/r_0 = √m or 1, where n is the measured ratio of mean dark delays. The values m^{-1/2} and m^{-1} need equal block densities. For J_0 = 0 with ρ_J = (2J + 1)ρ_0 (the model of Man et al.) the ratios are m^{-3/2} and m^{-2} (Proposition 7d).

Prior art and novelty are stated in detail in `proof.md` §0. Known and not claimed: the width-blind mean delay (Frye–Hutson 2019; Mayle et al. 2013; Man et al. 2022), the independent-resonance spread (d/k_BT)^{1/2} (Xu–Bohn Eq. 20), uniform absorption as E → E + iΓ/2 for the whole S-matrix (Fyodorov–Savin–Sommers 2005), the per-resonance loss shift (Christianen et al. 2021), the immediate rise of the averaged delay under any J coupling (Man et al. 2022), Porter–Thomas and non-exponential decay for sticky complexes (Croft, Bohn, Quéméner 2023), scar effects on resonance widths (Kaplan 1999), and the nuclear width-fluctuation correction. New here, to our knowledge: the explicit remainder constants of the sum rule, the GOE rigidity exponent and the explicit spread coefficients, the overlap bounds on integrated loss, the Λ read-out with its finite-M null distribution and certified thresholds, the Porter–Thomas bounds as an ergodicity fingerprint, the loss bound for field-induced poles, and the general-density fluctuation-ratio test.

## Open gaps (honest list)

* No first-principles computation of (H, v) for a real tetramer. That remains the core of the card. Our results reduce it to two numbers: Λ and the rigidity exponent.
* Overlapping regime (T ≈ 1): only exact bounds are given. The full GOE curve needs S-matrix correlation functions.
* N > 1 open channels and state-dependent loss are not treated.
* The GOE linear-statistic variance for the Maxwell–Boltzmann weight (√E cusp, non-compact support) is applied by standard extension of a theorem proved for smooth compactly supported functions. The renewal-variance asymptotics are taken from lecture notes.
* The Porter–Thomas law, and Γ_n ∝ |⟨n|v⟩|², are first-order isolated-resonance statements.
* The finite-M Λ thresholds are certified upper bounds (moment method). Exact quantiles are known only by Monte Carlo. Measurement error of Λ is not included.
* Proposition 7(d) is proved for the level statistic L_w. Transfer to the measured delay needs the remainder R_w to fluctuate less than L_w; not proved. The block densities ρ_J of a real complex are not computed.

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

The script exits 0. It reports 39/39 checks passed and 20/20 negative-control mutations rejected (at least 8 are required). Runtime is about 2 s. It was run twice. Both runs exited 0 and were byte-identical to `verification_output.txt`.

What the verifier does:
* It uses exact Fraction and Gaussian-rational arithmetic, plus outward-rounded rational intervals. π is enclosed by the Machin formula with remainder bounds.
* It checks Theorems 1–5 on explicit rational instances. This covers real and complex Hermitian H, real and complex energies, and overlapping poles. The integrated loss is computed exactly by residues.
* It checks the RMT moments, the thermal constants, and the Porter–Thomas bounds (Theorem 6b) against a rigorous interval quadrature.
* Revision 1 checks. T9a–T9h: exact Dirichlet moments of Λ (partition sum, cross-checked by a brute-force composition sum), exact GOE/GUE mean and variance, CLT variance 24 and 4, 16 certified thresholds c_α(M) (exact Markov bounds), a seeded Monte Carlo reproduction of the reviewer's P(Λ > 3) ≈ 0.27 (M = 20) and 0.46 (M = 1000) with a 99.9% Hoeffding interval, the localized-doorway mean, and the Cantelli large-M bound. T10a–T10c: Proposition 7(d) ratios for general, equal and (2J + 1) densities. T11a: Theorem 3 equals the Fyodorov–Savin–Sommers result in their conventions.
* The mutations are: Woodbury sign, width-sum factor, Lorentzian width factor, delay per pole, sign of the loss half-plane, loss-bound factor, product-integral factor, reversed sandwich, GOE fourth moment, Porter–Thomas second moment, Wigner-surmise second moment, Maxwell–Boltzmann total variation, a linear (equal-width) Porter–Thomas law; and in Revision 1: Var Λ = 24/M exactly (M14), E Λ = 3 exactly (M15), Λ = 3 as a certified 5% threshold at M = 1000 (M16), "Λ > 3" as a 5% test at M = 20 (M17), m^{-1/2} for (2J + 1) densities (M18), independent blocks without variance addition (M19), and a factor-2 error in the FSS absorption formula (M20).
* The Monte Carlo checks (T9e, T9f) are statistical, not proofs. They use `random.Random` with a fixed seed, so the output is deterministic for a given CPython build.

What the verifier does **not** do: it does not prove the theorems for all inputs. The proofs are in `proof.md`. The script is an exact consistency check of every identity and inequality on concrete instances.

## Source verification log

Every external fact was checked online on 2026-12-31 from these sources:
* Card page: https://openrsi.foundation/openrsi-physics/commons/p/PC-015723/
* Xu & Bohn: https://arxiv.org/abs/2604.12063 and https://arxiv.org/html/2604.12063v3. We checked Eqs. (1)–(12), (14), (21); the Maxwell–Boltzmann weight in Eq. (11); the fit σ/τ = 0.31(d/k_BT)^0.565; and the RbCs comparison. Revision 1: we read Eqs. (15)–(20) (PDF of v3, Sec. III.A.2 "Distribution Width"): the central-limit argument with N ≈ k_BT/d independent resonances and σ_⟨Q⟩ ∼ τ_RRKM (d/k_BT)^{1/2}.
* Revision 1, new sources read on 2026-12-31: Fyodorov, Savin, Sommers, arXiv:cond-mat/0507016 v2 (Sec. 2, Eqs. (1)–(6): uniform absorption as E → E + iΓ/2 and R_γ = 1 − ΓQ_γ "at arbitrary value of Γ"). Man, Groenenboom, Karman, arXiv:2203.13598 v3 PDF with Supplemental Material (Sec. V, Eqs. (21)–(35), Sec. V.B.2 "Time delay distribution", ρ_J = (2J + 1)ρ_0). Frye & Hutson, arXiv:1907.10653 (text after Eq. (4)). Kaplan, arXiv:chao-dyn/9809013 (abstract only). Metadata and DOIs from the arXiv abstract pages.
* Croft, Kendrick & Hutson: https://arxiv.org/abs/2604.27623 and https://arxiv.org/html/2604.27623v2
* Jachymski et al.: https://arxiv.org/abs/2110.07501 and https://arxiv.org/html/2110.07501v2. Checked: τ_c = 2πħρ/𝒩, the RMT "implicitly assumes that the complex dynamics is ergodic", and the future-work sentence.
* Survey: arXiv:2211.10223. Mayle et al. 2013: arXiv:1210.4955 (Eq. 17 and the time-delay average). Man et al. 2022: arXiv:2203.13598. Christianen et al. 2021: arXiv:2108.02724 (imaginary shift; footnote [47]). Christianen et al. 2019: arXiv:1905.06691 (Table I) and arXiv:1905.06846. Croft, Bohn, Quéméner: arXiv:2111.09956. Gregory et al.: arXiv:2002.04431. Mitchell–Richter–Weidenmüller: arXiv:1001.2422. All were read as arXiv full text. Journal data were checked on APS pages or Crossref.
* RMT facts: Guhr–Müller-Groeling–Weidenmüller, arXiv:cond-mat/9707301 (Eqs. 3.41–3.42, 3.50–3.51, 3.60). Bekerman–Lodhia, arXiv:1605.05206 (Thm 1.4). Soshnikov, arXiv:math/9908063 (cross-check, β = 2). Ross renewal notes (URL in `proof.md`). Dodson, arXiv:0802.2251 (Wigner-surmise variance (4 − π)/π).
* Not read directly: Brown 1959 and Dyson–Mehta 1963 (paywalled; metadata via Crossref, content via the reviews cited). Lane–Lynn 1957 and Moldauer 1961 are cited only through [MRW10].

Process transparency: some public PDFs were fetched by helper agents into a temporary scratch area and the web-tool cache, then converted to text. For Revision 1 the arXiv PDFs were downloaded with curl into a scratch folder and converted with pdftotext; the public issue thread was read with the GitHub CLI. No private local directories were read. Nothing was posted online.
