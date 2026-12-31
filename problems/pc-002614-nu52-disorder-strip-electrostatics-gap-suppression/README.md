# PC-2614 (PC-002614) — Partial Result

**Microscopic origin of disorder-induced suppression of the bulk transport gap at ν = 5/2**

* Sole contributor: Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver
* Classification: **Partial Result.** This is not a full solution.
* Card: https://openrsi.foundation/openrsi-physics/commons/p/PC-002614/ (open, "explain a phenomenon"). A search of OpenRSI-Foundation/physics-commons issues for PC-2614, PC-02614 and PC-002614 found no earlier solution for this card.

## What this result does

The card asks how microscopic disorder sets Γ in Δ_meas = Δ_A − Γ. We take the saddle-point transport model of d'Ambrumenil, Halperin and Morf (DHM, PRL 106, 126804). We add a quantitative link from remote-charge disorder to the one free geometric parameter of that model, λ = a/ℓ_q.

1. **Lemma 1 (exact).** We solve the incompressible-strip electrostatics for fractional charge e* = qe. The half-width is a² = 4ε₀ε_rΔ/(π e e* g). In Coulomb units, **λ² = δ_s/(π² g ℓ₀³)**. Here g is the gradient of the screened density. q and ε_r cancel.
2. **Lemma 2 (exact).** For Poisson remote charges, ⟨|∇n|²⟩ = 3N/(16πd⁴) and ⟨(∇²n)²⟩ = 15N/(16πd⁶). Background impurities add N_B/(8πz_c³). The contour-length weighting changes a by the factor Γ(5/4)/Γ(3/2) = 1.023.
3. **Proposition 3 (numerical).** An independent re-implementation of the DHM map reproduces DHM's published values: λ = 1.7 gives Δ_i/Δ_s = 0.800 and Δ_i/T_i = 5.45; λ = 0.84 gives 0.255 and 1.005.
4. **Theorem 4.** The chain is Δ_meas = Δ_s·F(λ), with λ² = 4δ_s d²/(√3 π^{3/2} ℓ₀³ √N_eff). Remote disorder enters only through N_eff^{−1/4}. A scattering rate is linear in N_eff. This gives one mechanism for the weak link between Δ_meas and mobility or quantum lifetime.

## Tests on published data (DHM's analysis of one Dean-thesis sample)

* **Pass.** Lemma 1 predicts a parameter-free 5/2 ↔ 7/2 relation, R = 1. The data give R = 1.001, with rounding interval [0.877, 1.137]. This is one pair of states, so it is a consistency check, not a confirmation.
* **Inference.** The sample's smooth landscape corresponds to N_eff ≈ 2.1×10⁹ cm⁻² of uncorrelated charge. That is 1.3 % of n. With N = n uncorrelated, activated 5/2 transport would essentially disappear (λ = 0.57, F = 0.08). This agrees qualitatively with Gamez & Muraki (PRB 88, 075308).
* **Negative finding.** The same strip law does not fit DHM's lowest-Landau-level hierarchy extractions. The inferred g varies by a factor 2.57.
* **Negative finding.** Point-charge pair attraction across the strip cannot account for Δ_h − Δ_s.

## Honest gaps

* The largest part of Γ in the test sample is Δ_h − Δ_s = 0.60 K of the total 0.68 K. This work does **not** derive it. Theorem 4 gives only the tunneling part, 0.08 K, and the strip geometry.
* Short-range channels are not modelled: alloy disorder, interface roughness, and impurities near the well.
* The linear-gradient assumption is marginal in the test sample (a√5/d = 0.75).
* The O(1) identification a_DHM = a_strip is fixed by matching definitions. It is not derived.
* The DHM map is computed with high-precision numerics, not interval arithmetic.
* `proof.md`, Section 7, gives the full list.

## Files

* `proof.md` — statements, proofs, tests, open gaps, verified sources.
* `verify_all.py` — standalone verifier. Standard library only, no network, single thread. It runs 30 positive checks and 12 negative-control mutations (N1–N12), each of which must be rejected.
* `verification_output.txt` — exact stdout of the command below.

```
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py
```

The verifier was run three times. All three stdout outputs were byte-identical, and the exit code was 0 each time. The runtime is about 60 s.

* SHA-256 of `verification_output.txt`: `989d6d3122e26d8c3e496f6c892076374376f2632e749f68db8bfb1b0c6436fa`
* SHA-256 of `verify_all.py`: `8af51d2982ebccd99c8d7cb2580c418964a35a6c7942aa99a6ce54169d579726`

Nothing was posted online.
