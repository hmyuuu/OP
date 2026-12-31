# PC-3999 — Partial Result

**Card:** PC-3999 (`PC-003999`). *Experimental measurement of real-time attosecond entanglement dynamics during photoemission.*
Live card: https://openrsi.foundation/openrsi-physics/commons/p/PC-003999/

**Contributor (sole):** Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

**Status claimed:** **Partial Result.** This is not a Full Solution. The card asks for an experimental time trace of an entanglement measure. This submission has no new experimental data. It gives a rigorous theory of the "calibrated retrieval from asymptotic spectra" route. It also gives a concrete, quantified protocol for one specified preparation (Ar 3s⁻¹/3p⁻¹, one isolated attosecond pulse).

## Main results (proofs in `proof.md`)

| # | Statement | Type |
|---|---|---|
| Thm 1 | ρ_e(t) = P_t ρ_e(∞) P_t. P_t projects onto emission times ≤ t. The transient state equals the asymptotic state of the truncated pulse. | exact in model A1–A4 |
| Lemma M | The same identity holds for any mixture (jitter, shot-to-shot noise). Reconstructing ρ_e(t) needs no purity assumption. | exact in model |
| Thm 2 | ρ̂_ion(t) = D̂ ∘ G(t), with G_kl(t) = E[e^{iΔ_kl X}] over the truncated emission-time distribution. S_L(t) = S_L⁰ + Σ_{k≠l}\|D̂_kl\|²(1 − \|G_kl\|²). With f(s) = √I(s) e^{iφ(s)}, the trace is independent of the temporal phase φ(s) at a fixed temporal intensity envelope I(s) = \|f(s)\|². It is **not** independent of spectral chirp: a spectral chirp keeps the spectrum but stretches I(s). A 100 as transform-limited Gaussian chirped to 200 as (same spectrum) raises Ar 3s/3p C(∞) from 0.5306 to 0.9515. | exact in model A1–A5 |
| Lemma S | Ar (J = 0), spin-independent dipoles: ion and photoelectron spins form a singlet, D̂ = D̂^orb ⊗ ½1₂. Angle-resolved, unresolved electron spin: D̂ has rank 2, S_L⁰ = 1/2, and the full ion–photoelectron linear entropy is S_L(t) = 1/2 + p_3s p_3p C(t). The curve 2 p_3s p_3p C(t) is the linear entropy of the **spin-summed energy (orbital) density matrix**. It equals the full ion–photoelectron linear entropy only under spin-resolved detection. | exact in model A1–A5 + singlet assumptions |
| Thm 3 | σ_t² Σ\|D̂\|²Δ²(1 − Δ²L_t²/12) ≤ S_L(t) − S_L⁰ ≤ σ_t² Σ\|D̂\|²Δ² ≤ 2σ_t² Var_p(ε)/ħ². This is a time–energy bound on entanglement build-up. | exact in model |
| Prop 4 | A flat-top pulse gives a non-monotone build-up. The maximum is at Δt = 2π. At Δt = 9 the value is 0.9528… < 0.96 (certified). | exact + interval-certified |
| Prop 5 | Spectra and asymptotic purity do not fix the trace (exact time-reversal counterexample). The phase-resolved RDM does fix it, up to a time origin. | exact |
| Thm 6 | Separable ⇒ Tr ρ_AB² ≤ Tr ρ_e². So S_L(ρ_e(t)) > joint-impurity budget ⇒ entangled. | exact (known criterion, proof included) |
| Thm 7 | Non-flat dipoles (relative error η) give a reconstruction error ≤ 8η(1 + √(F(∞)/F(t))). A common Wigner delay gives only a time shift. | exact bound, crude constant |
| §9 | Certified numbers. With a Gaussian pulse of 200 as intensity FWHM, Ar 3s/3p reaches C(∞) = 0.9515. Angle-resolved, spin unresolved: the measured spin-summed orbital curve S_L^orb rises from 0 to 2 p_3s p_3p · 0.9515; the full S_L rises from 1/2 to 1/2 + p_3s p_3p · 0.9515. Its beat period is 306.8 as. Kr spin–orbit reaches only C(∞) < 0.008. | interval-certified; level energies from NIST ASD ver. 5.12, checked 2026-12-31 |

Relation to prior work: Berkane et al., arXiv:2407.14139 (the card's "progress" source) build the same time truncation from Schmidt modes and validate it numerically. Theorem 1 states the exact conditions under which it is exact and extends it to mixtures. The other results are, as far as I found, new. The search was not exhaustive (see `proof.md` §10).

## Data sources

Level energies (cm⁻¹ above the ion ground level) are from the NIST Atomic Spectra Database, ver. 5.12 (Kramida, Ralchenko, Reader and NIST ASD Team 2024, https://physics.nist.gov/asd, DOI https://doi.org/10.18434/T4W30F). They were checked against the live database on 2026-12-31.

* Ar II 3s²3p⁵ ²P°_{1/2}: 1431.5831 (unc. 0.0008, ref. L15349)
* Ar II 3s3p⁶ ²S_{1/2}: 108721.537 (unc. 0.012, ref. L15349)
* Kr II 4s²4p⁵ ²P°_{1/2}: 5370.10
* Xe II 5s²5p⁵ ²P°_{1/2}: 10537.01 (ref. L6925)
* He II 2s ²S_{1/2}: (329179.762313) (unc. 0.000009, ref. L19200). The parentheses are ASD's mark for an ab-initio value.

`proof.md` §9.1 gives the query URLs and the two corrections this check made to an earlier draft: the Ar 3s3p⁶ value, and the He⁺ 2s label. The speed of light is the exact SI value.

## Files

* `proof.md` — model, theorems, proofs, protocol, open gaps.
* `verify_all.py` — standalone verifier. It needs only the Python standard library. It uses no network and one thread. It uses exact `Fraction` / Gaussian-rational arithmetic and interval arithmetic with outward rounding. π (Machin), ln 2, exp, sin and cos come with rigorous remainder bounds. It runs 40 positive checks and 17 negative-control mutations. Each mutation must be detected.
* `verification_output.txt` — exact stdout of the command below.

## Reproduce

```
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py
```
It exits with status 0. Its output matches `verification_output.txt` byte for byte. It runs in about 5 s.

## What the verifier does and does not check

* It checks Theorems 1–2 exactly in a finite model. The model has a 6-bin emission-time grid, 3 ion levels with Gaussian-rational phases, 2 angular channels, and an exact rational unitary (Cayley transform) in place of the Fourier transform. The proofs in `proof.md` cover the continuous case. The finite check is a consistency check of the algebra, not a proof of the continuum statement.
* It checks the Theorem 3 bounds on the discrete model, on 60 grid points of the flat-top pulse, and on the Gaussian design table. The general proof is analytic.
* It certifies Prop. 4 and the §9 numbers with interval arithmetic.
* It checks the Theorem 6 criterion on exact separable mixtures and Werner states.
* Section H checks Theorem 2(e) in its corrected form. A temporal phase at fixed I_j leaves ρ̂_ion(t) and S_L(t) exactly unchanged, though it changes the spectrum (H1, H2). A spectral phase at a fixed spectrum changes I_j and S_L(t) (H3, exact surrogate with the Cayley unitary). The chirped-Gaussian stretch and the certified C(∞) pair 0.5306 → 0.9515 are H4, H5. Negative controls N12–N14 reject the old "chirp-independent" claim and a phase-sensitive G.
* Section S checks Lemma S exactly. The model has ion orbital states 3s and 3p_{m=−1,0,1}, ion and electron spin in a singlet, and six emission-time bins. It checks rank D̂ = 2, S_L(t) = 1/2 + p_3s p_3p C(t), the spin-summed orbital value 2 p_3s p_3p C(t), the spin-resolved value 2 p_3s p_3p C(t), and S_L = 1/2 + S_L^orb/2 for angle-integrated detection (S1–S6). Negative controls N15–N17 reject the old rank-one / S_L⁰ = 0 claim and the two swapped labels.
* It does **not** check the physical assumptions A1–A5. It does not check the smooth-pulse overshoot remark, which was found with floats only and is not claimed as a result.

## Open gaps (summary)

1. No experimental trace. The card's core request stays open.
2. Channel-dependent Wigner delays and dipole non-flatness are covered only by the crude bound of Thm 7.
3. Interchannel coupling (beyond A2) and exchange are not treated.
4. The joint-purity budget ε(t) for a real apparatus is not derived.
5. Without spin-resolved detection the measured curve is the spin-summed orbital linear entropy. The full ion–photoelectron value then uses the singlet assumptions of Lemma S. Ar 3p⁻¹ fine structure is neglected there; its size is only estimated.
