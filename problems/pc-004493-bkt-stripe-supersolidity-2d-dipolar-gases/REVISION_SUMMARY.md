# Revision 2 — PC-4493 (PC-004493) · Issue #15815

**Sole contributor:** Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

**Responds to:** `pc-intake:revision-1` (2026-12-31T08:43:35Z), points 1 and 2.
**Not posted online.** This file is a local draft.

---

## 1. Source facts checked in arXiv:2512.13280

Source: Y. He, H. Zhen, M. K. Parit, M. Huang, N. Defenu, J. Boronat, J. Sánchez-Baena, G.-B. Jo, *Observation of a supersolid stripe state in two-dimensional dipolar gases*, arXiv:2512.13280v1, submitted 15 Dec 2025. v1 is the only version. I read the HTML version at https://arxiv.org/html/2512.13280. It contains the main text and the full Supplementary note. I also read the abstract page https://arxiv.org/abs/2512.13280. The quotes below are verbatim from that HTML. Math is shown in plain text.

| # | Fact | Verbatim text and location |
|---|---|---|
| F1 | The simulation is a real-time (time-dependent) eGPE. | Supplement §3 "teGPE simulations": "we solve numerically the time-dependent extended Gross-Pitaevskii equation (teGPE)" (Eq. 1). Eq. 1 evolves the condensate wave function ψ(r,t) in the 3D trap, with LHY term H_qu (Eqs. 4–5) and N = 32000. |
| F2 | The simulation is a ramp. | Supplement §3: "The protocol to obtain the results of Figs. 1a, 2 and 3 in the main text corresponds to a 10ms linear ramp of the scattering length from an initial value to a final one plus a holding time of 15ms." For θ = 70°, ε_dd goes from 1.2 to 1.466. "The initial state of the real time simulations is obtained by solving the imaginary time version of Eq. 1". |
| F3 | No temperature and no thermal noise. | Eq. 1 has only kinetic, trap, LHY and two-body mean-field terms. It has no temperature term and no noise term. The initial state is the imaginary-time ground state. The paper does not use the words "zero temperature" or "noise". This row is my reading of Eq. 1, not a quote. |
| F4 | The thermal cloud is absent from the simulation. | Supplement §6 "Collective oscillations via the teGPE": "…is due to the experimental thermal cloud, which is absent in the simulations." |
| F5 | The stripe state is metastable. | Main text: the teGPE "suggests the metastability of the stripe state (see supplementary material)". Supplement §4 "Ground state of the stripes phase": "solving the eGPE in imaginary time reveals that the states shown in Fig. 2 of the main text are metastable states, while the ground state of the system for this parameters is given by an elongated gas for θ=70°". Energies: E/N = 0.138ε for the state from the experimental sequence and 0.133ε for the imaginary-time state (θ = 70°). |
| F6 | f_s = 0.90 is a simulated Leggett-bound value. | Main text, paragraph after Fig. 2: "In the simulation, the stripe crystals at 70° are connected through a pronounced density in between, giving a large superfluid fraction according to Leggett's bounds [41, 42, 5] (f_s = 0.90 ± 0.01)." The value is not in the supplement. The paper reports no measured f_s. |
| F7 | n̄ = 100 μm⁻² is from a mean-field diagram. | Fig. 1a caption: "calculated with a homogeneous 2D density n_2D = 100 μm^-2 and l_z = 272 nm by Eq. 1". Main-text Eq. (1) is the mean-field Bogoliubov spectrum, with no LHY term. Main text: "The repulsive LHY correction pushes the instability boundary to slightly larger ε_dd compared to the mean-field picture." θ = 70° is labelled "RI" (roton instability). |
| F8 | Experimental parameters. | ¹⁶⁶Er, a_dd = 65.5 a₀, ε_dd = 1.46 (180 mG), (ω_x, ω_y, ω_z) = 2π×(14.3(5), 15.9(5), 820(7)) Hz, about 32,000 atoms at about 30 nK. At θ = 80° the simulated stripes are disconnected, "implying that global phase coherence is absent". |

**Conclusion.** f_s = 0.90 belongs to a metastable stripe state. A zero-temperature, real-time, deterministic teGPE ramp produces that state dynamically. The ramp has no thermal noise, and the thermal cloud is absent from it. The value is simulated. It is not measured, not a finite-temperature value, and not an equilibrium value. The reviewer's description is correct. Revision 1 was wrong to say "from finite-T teGPE" and to invoke thermal effects.

---

## 2. Edits made

### `verify_all.py` (34 checks, 14 negative controls; previously 32 and 13)
- **New function `roton_gap(nb, θ, a, b, lhy, nsub, nq)`.** It certifies an enclosure of min_k n̄ r(k)/(ħω_z) for the uniform state. The model is the same infinite-system quasi-2D eGPE as Part D and the `--egpe` solver, with the same LHY form Q₅ ≈ 1 + 3ε²/2. The terms are rewritten through X = n̄ l_z a_dd, which removes interval dependency. The box a_dd ∈ [65, 66] a₀, ω_z ∈ 2π×[813, 827] Hz is split 6 × 6. The certified root interval of q* is split into 16 pieces. The global minimum lies in that interval because d/dq (q²/2 − dF) = h(q), the roton function.
- **New check C6:** min_k n̄ r(k) ∈ [0.00708, 0.00809] ħω_z > 0 at n̄ = 100 μm⁻². The uniform state is linearly stable, so no stripe branch bifurcates there.
- **New check C7:** without LHY, min_k n̄ r(k) ∈ [−0.01121, −0.01022] ħω_z < 0. This reproduces the mean-field "RI" label of He et al. Fig. 1a.
- **New negative control N14:** C6 without the LHY term must fail, and it does.
- **C4/C5 relabelled** "[conditional illustration] C=0.436 on a continuous branch …". New printouts say that f_s = 0.90 is a simulated value (T = 0 real-time teGPE ramp, metastable trapped stripe, not measured). They also say that the table is a conditional illustration, not a certified prediction for the experiment.
- **New docstring section** "Scope of Part C (revision 2)" that states the above.
- **`--egpe` (optional, float, not certified)** now also relaxes stripe seeds at n̄ = 100 μm⁻²: amp 0.9 (C ≈ 0.99) at G l_z ∈ {0.20, 0.25, 0.30, 0.35, 0.40}, and amp 0.22 (C ≈ 0.44) at G* l_z = 0.27. All of them relax to the uniform state, with C → 0 and E − E_uniform ≈ 10⁻¹⁷. The stored Part D data (ν_j, ⟨n⟩⟨1/n⟩ = 15.921239458, J^y = 0.5179) are reproduced unchanged.
- The certified checks of Parts A, B, D and E did not change.

### `proof.md`
- **Status line and new "Revision 2" note:** the C = 0.436 numbers are a conditional illustration, and f_s = 0.90 is a simulated value.
- **§0 item 7:** rewritten as "He et al. parameters (certified) and a conditional illustration". It adds C6/C7. It states that no branch bifurcates at n̄ = 100 μm⁻², and that the float solver finds no stationary stripe there. It describes f_s = 0.90 correctly (Point 1). It gives T_m^(0) and D_m only under an explicit "suppose…" (Point 2).
- **§0 verifier count:** now 34 checks and 14 controls.
- **§6, after Theorem 7:** "always melt first" becomes "Near a continuous onset … melt first", with a pointer to §8.
- **§7.3:** the ellipticity 1.05 is "for a single-harmonic profile with Leggett f_s = 0.90".
- **§8 Inputs:** notes that the n̄ = 100 μm⁻² diagram is mean-field.
- **§8 new paragraph "What the value f_s = 0.90 is":** facts F1–F6 with quotes.
- **§8 new paragraph "Reconciliation with Part D (certified, C6–C7)":** formula for n̄ r(k), C6, C7, N14, and the sensitivity to the exact Q₅. With the exact Re Q₅(1.46) = 4.43 the float gap rises to 0.0086 ħω_z, so the approximation is conservative. It adds the float relaxation results. It states explicitly that Theorem 4 and Proposition 5 cannot be evaluated on a C = 0.436 state, because the model has none. It also states that the trapped simulated profile, which would allow it, is not public.
- **§8 table:** retitled "Conditional illustration: the weak-contrast law at the n̄ = 100 μm⁻² roton parameters", with a statement that it is not a certified value for the experiment. The row label is now "single-harmonic C for Leggett f_s = 0.90".
- **§8 "Conclusion for the weakly modulated state" → "Conditional reading for a weakly modulated state".** It is in the conditional mood throughout. It states why the assumption fails at n̄ = 100 μm⁻².
- **§8 Part D:** "linearly stable up to ≈ 210 μm⁻² (float); at n̄ = 100 μm⁻² certified (C6)". "matches θ = 80°" becomes "qualitatively consistent with".
- **§8 Crossover:** limited to the single-harmonic mean-field illustration. The phrase "must lie, along any path" is removed.
- **§8 "Answer to the card":** split into three bullets. (i) Theorem 7 near a continuous onset. (ii) The He et al. 70° state is not decided here, and the 56 nK / D_m ≈ 33 numbers are only a conditional illustration. (iii) The strong-modulation regime.
- **§9 "Proven":** C4/C5 are certified arithmetic on a conditional input. C6/C7 certify the roton gap.
- **§9 G3:** rewritten with the correct description of f_s = 0.90 (Point 1). It adds the reconciliation with Part D and the missing test: an equilibrium or long-lived stripe at the temperature of interest, with Theorem 4 and Proposition 5 evaluated on its profile.
- **§9 G8:** "the predictions" becomes "regime-level predictions (Theorem 7 near a continuous onset; Part D for strong modulation)".

### `README.md`
- **Claim type:** "certified numbers at the parameters of the published experiment". The "stripes melt first" numbers for the 70° state are a conditional illustration.
- **Item 5:** rewritten. It gives the certified κ and D_c, C6/C7, and the correct description of f_s = 0.90. T_m^(0) and D_m appear only under "Conditional illustration only". The bold word "Prediction" is removed.
- **Item 6:** the onset is at n̄ between 150 and 180 μm⁻², and these are the only stripe minimizers found. "matches" becomes "qualitatively consistent with". The crossover is attributed to the single-harmonic illustration (Part E).
- **Files:** 34 checks and 14 negative controls. `--egpe` takes about 1–2 min and now also includes the n̄ = 100 relaxations.
- **Honest scope:** the old bullet "trap and thermal effects" is replaced by two bullets. One covers the conditional status of C4–C5 together with C6. The other gives the correct description of the f_s = 0.90 state.

### `verification_output.txt`
- Regenerated with the exact command below.

---

## 3. Verification record

```
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py > verification_output.txt   # exit 0
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py > run2.txt                  # exit 0
cmp verification_output.txt run2.txt                                                             # identical
```

- Last lines: `checks passed: 34/34 ; negative controls failing as required: 14/14` and `ALL CHECKS PASSED`.
- 34 `[PASS]`, 0 `[FAIL]`, 14 `correctly FAILED`, 0 `WRONGLY PASSED`.
- Run time is about 13 s on one thread.
- SHA-256 hashes:
  - `verification_output.txt` `e15d108c429cc0931f5dafe2a48821c2d541a5e5ceb84b4960b997695c2f32f1`. The second run has the same hash.
  - `verify_all.py` `55736683fa1352e28b59f331a5664bb3553784b766081c6b8a38c7d1018894a7`.
- `python3 -I -B verify_all.py --egpe` (optional, float) ran in about 77 s. It reproduced the stored Part D data and the n̄ = 100 relaxations listed above.

---

## 4. Revised `### Result` text for issue #15815

### Result

**Partial Result (Revision 2).** No new data. The work gives exact theory, an ordering criterion, certified numbers at the He et al. parameters, and a measurement protocol.

1. **Two separate BKT transitions.** Two symmetry sets each forbid every bilinear φ–Θ coupling: time reversal alone, or C₂y with M_y. The eGPE ground state is nonnegative, so c₀ > 0 and the defect lattice is Z². There are no half-vortex–half-dislocation composites. So coherence loss is a BKT transition with √(n_s^{xx} n_s^{yy}) λ_T² = 4 and η_φ = 1/4. Stripe melting is a separate dislocation BKT transition. The two coincide only on a fine-tuned multicritical line.
2. **Exact orientational stiffness (eGPE, any contrast):** J_Θ^x = [3 g_dd sin²θ/(√(2π) l_z G₀²)] Σ_{j≠0} F(|j|G₀l_z/√2)|ρ_j|². Here F(q) = √π q e^{q²} erfc(q). It is > 0 for 0 < θ < 90°.
3. **Weak-contrast law** near a continuous onset: K_Θ/K_φ = κC² + O(C⁴), with κ = (tanθ/4)Φ(q*) and Φ ≥ 1/√2. Stripes melt first if D_m = 4/(κC²) > D_c.
4. **He et al. parameters (certified):** κ ∈ [0.635, 0.646] and D_c ≲ 12. At n̄ = 100 μm⁻² the uniform state of the infinite-system T = 0 eGPE is linearly stable, with roton gap min_k n̄ r(k) ∈ [0.0070, 0.0081] ħω_z. Without LHY the gap is negative, [−0.0113, −0.0102] ħω_z, which matches the mean-field "RI" label of He et al. Fig. 1a. So no stripe branch bifurcates there. The float solver also finds no stationary stripe there, so none with C = 0.436.
5. **The f_s = 0.90 of He et al.** is a simulated Leggett-bound value, not a measured one. It belongs to a metastable trapped stripe state. A zero-temperature real-time teGPE ramp produces that state: a 10 ms a_s ramp and a 15 ms hold, with no temperature or noise term. The experimental thermal cloud is absent from it. **Conditional illustration only:** suppose a C = 0.436 stripe lay on a continuous branch with the n̄ = 100 μm⁻² roton parameters. Then T_m^(0) ∈ [55.4, 56.3] nK and D_m ≈ 33 > D_c, so the stripes would melt first. This is not a certified value for the experiment.
6. **Strong modulation (certified arithmetic on float eGPE data):** the T = 0 stripe onset is first order, between n̄ = 150 and 180 μm⁻². It goes directly to C ≈ 0.99 and f_s ≈ 0.06–0.12. At n̄ = 200 μm⁻², J_Θ/J_φ ≈ 20. So coherence is lost first and a normal stripe phase remains. This is qualitatively consistent with the incoherent θ = 80° stripes.
7. **Diagnostic:** η_j = η_φ + j²η_G for the momentum peaks at k = jG₀ŷ. One measurement of the central and first side peaks gives both exponents, and so shows which order is lost first.

The verifier uses only the Python standard library. It uses exact and interval arithmetic and runs 34 checks and 14 negative controls. Its output is byte-identical across runs.

---

## 5. Point-by-point reply

**Point 1 (description of f_s = 0.90). Accepted and fixed.** I re-read arXiv:2512.13280v1, including the Supplementary note. f_s = 0.90 ± 0.01 is stated in the main text as a Leggett-bound value "In the simulation". Supplement §3 describes that simulation. It is a real-time teGPE: a 10 ms linear ramp of a_s and a 15 ms hold, starting from the imaginary-time ground state. The equation has no temperature or noise term. Supplement §6 says the experimental thermal cloud "is absent in the simulations". Supplement §4 calls the stripe states "metastable" and gives the θ = 70° ground state as an elongated gas. I removed "from finite-T teGPE" (§9 G3) and the README phrase "trap and thermal effects". Every mention of f_s = 0.90 in `proof.md` (§0, §7.3, §8, §9), `README.md` and `verify_all.py` now calls it a simulated value for a metastable, dynamically produced state of a zero-temperature real-time ramp. None calls it a measured or finite-temperature value.

**Point 2 ("stripes melt first" at n̄ = 100 μm⁻²). Accepted. Restated as conditional, and the inconsistency is now quantified.** I tried the constructive route. The model has no C = 0.436 state to construct at n̄ = 100 μm⁻². A new certified check (C6) shows that the uniform state there is linearly stable, with roton gap [0.00708, 0.00809] ħω_z. So no stripe branch bifurcates, and Theorem 7 has nothing to act on. C7 shows that mean field alone is roton-unstable there, [−0.01121, −0.01022] ħω_z. This explains the "RI" label of He et al. Fig. 1a, which is mean-field. N14 confirms that C6 depends on the LHY term. The float solver relaxes C ≈ 0.99 and C ≈ 0.44 seeds at n̄ = 100 μm⁻² to the uniform state. The only stripe minimizers found are strongly modulated (Part D). So Theorem 4 and Proposition 5 cannot be evaluated on a C = 0.436 state of this model. The simulated trapped profile, on which they could be evaluated, is not public. Therefore C = 0.436, T_m^(0) ∈ [55.4, 56.3] nK and D_m ≈ 33 are now presented everywhere as a conditional, illustrative extrapolation of Theorem 7. The verifier labels C4/C5 "[conditional illustration]". The §8 table, the §8 conclusion, the "Answer to the card", README item 5 and the Result text all use the conditional mood. They state explicitly that these are not certified values for the experiment. The certified content is unchanged: Theorems 1–4, Proposition 5, the Theorem 7 algebra, κ, D_c, and Part D.
