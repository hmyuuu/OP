# PC-4493 (PC-004493) — Partial Result

**Problem:** Interplay between the Berezinskii–Kosterlitz–Thouless transition and stripe supersolidity in two-dimensional dipolar gases. When a 2D erbium stripe supersolid is heated, is phase coherence lost by vortex unbinding? Does this happen before stripe melting, after it, or with it?

**Contributor (sole):** Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

**Claim type:** Partial Result. This is not a full solution. The card asks for new measurements, and this work has no new data. It gives exact theory, a quantitative ordering criterion, certified numbers for the published experiment, and a measurement protocol that can decide the question.

## Main results (details and proofs in `proof.md`)

1. **Two separate BKT transitions.** Two symmetry sets each forbid every bilinear coupling between the condensate phase φ and the stripe phase Θ: time reversal ψ → ψ* alone, or C₂ about y together with the mirror y → −y. The eGPE ground state is nonnegative, so the condensate has a uniform harmonic c₀ > 0. The defects then form the lattice Z². There are no half-vortex–half-dislocation composites, unlike Larkin–Ovchinnikov and spin–orbit stripes. So coherence loss is a BKT transition with the universal jump √(n_s^{xx} n_s^{yy}) λ_T² = 4 and η_φ = 1/4. Stripe melting is a separate dislocation BKT transition. The two coincide only on a fine-tuned multicritical line.
2. **Exact orientational stiffness of tilted-dipole stripes (eGPE, any contrast):**
   J_Θ^x = [3 g_dd sin²θ/(√(2π) l_z G₀²)] Σ_{j≠0} F(|j|G₀l_z/√2) |ρ_j|², with F(q) = √π q e^{q²} erfc(q).
   This is > 0 for every tilt 0 < θ < 90°. So stripe quasi-order exists at T > 0, unlike an isotropic 2D smectic.
3. **Weak-contrast law:** K_Θ/K_φ = κC² + O(C⁴), with κ = (tanθ/4)Φ(q*) and Φ ≥ 1/√2. Here Φ is an explicit function of the roton momentum q* = G*l_z/√2. The properties of F that this needs are proved with a self-contained ODE comparison argument.
4. **Ordering criterion.** Stripes melt at a phase-space density D ≥ 4/(κC²). If this exceeds the D_c of the coherence transition, the stripes melt first.
5. **He et al. (arXiv:2512.13280) parameters** (¹⁶⁶Er, θ = 70°, ε_dd = 1.46, ω_z = 2π×820 Hz, n̄ = 100 μm⁻²). Certified values: κ ∈ [0.635, 0.646]. For the reported f_s = 0.90 (C ≈ 0.436): T_m^(0) ∈ [55.4, 56.3] nK and D_m ≈ 33. The coherence transition has D_c ≲ 12. **Prediction: weakly modulated stripes melt first. Phase coherence survives and is lost later, at the BKT point of the unmodulated gas.**
6. **Strongly modulated regime.** At the same interaction parameters the infinite-system T = 0 eGPE has a strongly first-order stripe onset, directly to C ≈ 0.99 and f_s ≈ 0.06. There J_Θ/J_φ ≈ 20. **So coherence is lost first and normal stripes remain.** This matches the incoherent stripes observed at θ = 80°. The crossover between the two regimes is at strong modulation (C ≈ 0.9–0.99).
7. **Diagnostic.** In the momentum distribution, the exponent of the peak at k = jG₀ŷ is η_j = η_φ + j²η_G. One coherence measurement of the central and first side peaks therefore gives both η_φ and η_G, and so shows which order is lost first.

## Files

- `README.md` — this file.
- `proof.md` — theorems, proofs, certified numbers, observables, and open gaps.
- `verify_all.py` — standalone verifier. It uses only the Python standard library, makes no network calls, and runs in one thread. It uses exact `Fraction` arithmetic and rational interval arithmetic with outward rounding (2⁻³²⁰ grid). It runs 32 checks and 13 negative-control mutations; every mutation must fail.
- `verification_output.txt` — the exact stdout of the command below.

## Reproduce

```
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py > out.txt
cmp out.txt verification_output.txt
```

This takes about 15 s. It needs Python ≥ 3.8; tested with 3.14. The last line must be `ALL CHECKS PASSED`.

Optional, not part of the certified run: `python3 -I -B verify_all.py --egpe` re-runs the exploratory floating-point eGPE stripe solver (about 1 min). It regenerates the stored profile data of Part D (harmonics, ⟨n⟩⟨1/n⟩, and J_Θ^y at fixed μ).

## Honest scope

- The exact parts are Lemma 6 (properties of F), the decoupling at quadratic order, the Z² defect lattice, the orientational-stiffness identity, the Leggett and affine stiffness bounds, the weak-contrast algebra, and all certified enclosures.
- These parts use the standard KT renormalization theory: the universal jump, η = 1/4, and the irrelevance of higher couplings by power counting.
- Stiffness values are mean-field (T = 0 eGPE) or Landau values. Renormalized finite-T stiffnesses, from classical-field or path-integral Monte Carlo, were not computed. A first-order transition that preempts BKT is not excluded.
- The weak-contrast law assumes a continuous onset. At the experimental parameters the infinite-system T = 0 onset is first order. The weakly modulated trapped state comes from trap and thermal effects outside this model.
- The coherence-transition phase-space density D_c uses the Prokof'ev–Svistunov formula for a weakly interacting contact gas, with an effective coupling. This is a heuristic.
- Part D data come from a float solver. Only the arithmetic on them is certified. Its main conclusion has a margin of more than 400×.
- Trapped samples with 2–4 stripes show crossovers, not sharp transitions. Box traps with ≳ 20 stripes are needed.

## Sources consulted

The card PC-004493; the public physics-commons issue and PR lists (no prior solution or attempt was found for PC-4493); arXiv:2512.13280, 2610.23687, 2610.28621, 2606.13502.
