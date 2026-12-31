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
| Thm 2 | ρ̂_ion(t) = D̂ ∘ G(t), with G_kl(t) = E[e^{iΔ_kl X}] over the truncated emission-time distribution. S_L(t) = S_L⁰ + Σ_{k≠l}\|D̂_kl\|²(1 − \|G_kl\|²). The trace does not depend on XUV chirp. | exact in model A1–A5 |
| Thm 3 | σ_t² Σ\|D̂\|²Δ²(1 − Δ²L_t²/12) ≤ S_L(t) − S_L⁰ ≤ σ_t² Σ\|D̂\|²Δ² ≤ 2σ_t² Var_p(ε)/ħ². This is a time–energy bound on entanglement build-up. | exact in model |
| Prop 4 | A flat-top pulse gives a non-monotone build-up. The maximum is at Δt = 2π. At Δt = 9 the value is 0.9528… < 0.96 (certified). | exact + interval-certified |
| Prop 5 | Spectra and asymptotic purity do not fix the trace (exact time-reversal counterexample). The phase-resolved RDM does fix it, up to a time origin. | exact |
| Thm 6 | Separable ⇒ Tr ρ_AB² ≤ Tr ρ_e². So S_L(ρ_e(t)) > joint-impurity budget ⇒ entangled. | exact (known criterion, proof included) |
| Thm 7 | Non-flat dipoles (relative error η) give a reconstruction error ≤ 8η(1 + √(F(∞)/F(t))). A common Wigner delay gives only a time shift. | exact bound, crude constant |
| §9 | Certified numbers. With a 200 as Gaussian pulse, Ar 3s/3p reaches C(∞) = 0.9515. Its beat period is 306.8 as. Kr spin–orbit reaches only C(∞) < 0.008. | interval-certified; level energies from NIST ASD ver. 5.12, checked 2026-12-31 |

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
* `verify_all.py` — standalone verifier. It needs only the Python standard library. It uses no network and one thread. It uses exact `Fraction` / Gaussian-rational arithmetic and interval arithmetic with outward rounding. π (Machin), ln 2, exp, sin and cos come with rigorous remainder bounds. It runs 29 positive checks and 11 negative-control mutations. Each mutation must be detected.
* `verification_output.txt` — exact stdout of the command below.

## Reproduce

```
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py
```
It exits with status 0. Its output matches `verification_output.txt` byte for byte. It runs in about 1 s.

## What the verifier does and does not check

* It checks Theorems 1–2 exactly in a finite model. The model has a 6-bin emission-time grid, 3 ion levels with Gaussian-rational phases, 2 angular channels, and an exact rational unitary (Cayley transform) in place of the Fourier transform. The proofs in `proof.md` cover the continuous case. The finite check is a consistency check of the algebra, not a proof of the continuum statement.
* It checks the Theorem 3 bounds on the discrete model, on 60 grid points of the flat-top pulse, and on the Gaussian design table. The general proof is analytic.
* It certifies Prop. 4 and the §9 numbers with interval arithmetic.
* It checks the Theorem 6 criterion on exact separable mixtures and Werner states.
* It does **not** check the physical assumptions A1–A5. It does not check the smooth-pulse overshoot remark, which was found with floats only and is not claimed as a result.

## Open gaps (summary)

1. No experimental trace. The card's core request stays open.
2. Channel-dependent Wigner delays and dipole non-flatness are covered only by the crude bound of Thm 7.
3. Interchannel coupling (beyond A2) and exchange are not treated.
4. The joint-purity budget ε(t) for a real apparatus is not derived.
