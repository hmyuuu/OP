# PC-4013 (PC-004013): parity violation in neutral samarium — exact structure, background, and data-driven bounds

**Classification: Partial Result** (not a Proposed Full Solution).

**Contributor:** Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## What the card asks

The card has two numerical requests:
1. Electronic PV amplitude factors, with uncertainties, for the five 4f⁶6s² optical-rotation lines at 662, 628, 611, 569 and 558 nm. These factors convert the measured R ratios into weak-charge constraints.
2. The E1 amplitude per unit κ for the ¹⁴⁹Sm ⁷F₀ → ⁵D₀ nuclear-spin-dependent (NSD) transition, with level-separation benchmarks and a propagation of basis and correlation errors.

## What this work does and does not do

This work does **not** run a new many-body (CI, CI+MBPT, CI+RPA) calculation. So it gives no new central value for the five electronic factors k_ℓ or for the NSD factor 𝒮. That part of the card remains open.

This work proves exact structural results. It derives data-driven bounds. It gives the error-propagation rules that any future calculation must use. Two results correct claims in arXiv:2605.22318. All numbers come from `verify_all.py`. The proofs are in `proof.md`.

## Main results

1. **Line assignment (Prop. 1, checks A1–A3).** The five lines are M1 lines inside 4f⁶6s²: 662 = ⁷F₂→⁵D₁, 628 = ⁷F₀→⁵D₁, 611 = ⁷F₃→⁵D₂, 569 = ⁷F₁→⁵D₂, 558 = ⁷F₄→⁵D₃. Each match is unique to < 0.5 nm. The next candidate is ≥ 10.9 nm away.

2. **Spectator-core theorem (Thm. 2, checks K1–K3).** Assume a closed 6s² pair (J_v = 0) and a valence-only operator. Then the weak-charge (NSI) E1_PV amplitude between two 4f⁶6s² levels is exactly zero. If, in addition, the 4f⁶ core is a pure spectator, the NSD amplitude is also zero. So every PV amplitude on these lines is a pure correlation effect. It needs J_v-breaking or core-changing core–valence interactions, core parts of the operators, or non-6s² admixtures. An exact 32-state model confirms each step.

3. **What the five R values constrain (Prop. 3, checks G1–G2).** The conversion rule is Q_W = R|M1|/k_ℓ. All five R values are consistent with zero. At 95 % CL, |k_662| ≤ 1.17×10⁻¹² e a₀ and |k_628| ≤ 2.70×10⁻¹² e a₀ per unit |Q_W|. A 2σ detection of the Standard-Model Q_W at 662 nm would need |k_662| > 7.4×10⁻¹³ e a₀. This is more than 6 times the Cs 6s–7s factor. If theory gives a smaller k, the data constrain the atomic theory, not the weak charge.

4. **Single-operator theorem for ⁷F₀ → ⁵D₀ (Thm. 4, checks B1–B5).** At zeroth order in hyperfine and field mixing, the full amplitude is α₀(E·ε)𝟙 + 𝒟(ε·I). NSI-E1, M1, E2 and the vector and tensor Stark terms vanish to all orders in correlation. The published 3×10⁻¹³ κ e a₀ gives 𝒟 = 2.673×10⁻¹⁴ κ e a₀ (stretched component 9.354×10⁻¹⁴). The 6j prefactor of Eq. (21) of arXiv:2605.22318 equals √14 for I = 7/2.

5. **Interference theorem (Thm. 5, checks C1–C8).** The PV-odd part of the excitation is α₀ζ(E × s)·I, where s = iε × ε* is the photon spin. With linear light there is **no** PV-odd rate for any ground-state preparation. With unpolarised atoms there is no PV-odd signal of any kind. The linear-polarisation invariants (3) and (4) of arXiv:2605.22318 appear only through J-mixing. That suppresses them by about 10⁻⁴–10⁻³. The unsuppressed observable needs elliptical or circular light. It is a ⁵D₀ nuclear orientation along E × s.

6. **Hyperfine × NSI leakage (Thm. 6, checks D1–D4, F2–F3).** The hyperfine-induced NSI leakage has exactly the same form 𝒟_hf(ε·I) as the NSD signal. No polarisation or Zeeman analysis can separate them. So the 0 → 0 transition is not "free from NSI-PV contributions" at first order in hyperfine. Only the magnetic-dipole hyperfine part contributes. Each branch has an exact factor 1/3. The ⁷F₁ branch gives κ_hf = c_A·(k₇₀₁/𝒮) with c_A(¹⁴⁹Sm) ∈ [7.34, 15.68]×10⁻⁴. The measured 628-nm rotation bounds the ⁵D₁ branch: |κ_hf^(B)| ≤ 0.040 (central NSD value).

7. **Hyperfine-induced M1′ is the dominant background (Prop. 7, checks E1–E5, F1, F4, F6, F7).** Elliott–Stevens algebra shows that the off-diagonal ⁷F₀–⁷F₁ hyperfine element is 8.7–18 times |A(⁷F₁)|. The orbital and spin-dipolar parts cancel in A(⁷F₁) but add in the off-diagonal element. The admixture is η_hf ∈ [6.17, 13.19]×10⁻⁵. The resulting M1′ (reduced 6.8–28.7×10⁻⁸ e a₀) is 1.0×10³–5.4×10³ times the E2′ background of arXiv:2605.22318. With that paper's own Cs inputs, the Sm signal-to-background ratio is 0.30–1.29 times that of Cs. It is not two or three orders of magnitude larger.

8. **Isotope ratio ¹⁴⁷Sm/¹⁴⁹Sm (checks H1–H4).** The nuclear-size residual is +(0.9–1.4)×10⁻³. The hyperfine leakage does not cancel: it enters as 0.2 × (κ_hf^long/κ). In the single-particle model, doubling the anapole coupling changes the ratio by only (1.6–2.3)×10⁻³. So the ratio is almost blind to the anapole. An absolute anapole result at 50 % needs 𝒮 to ≤ 26 %, because κ/κ_A ≈ 1.92.

9. **Benchmark (Prop. 9, checks J1–J2).** The CI of arXiv:2605.22318 places ⁵D₀ above all five J = 1 intermediates. Experiment places it between ⁹G₁° and ⁹F₁°. So 4 of 5 R₂ denominators change sign. The dominant one is +298.95 cm⁻¹ in experiment and −3097 cm⁻¹ in CI. With experimental energies, the denominators add < 10⁻⁴ relative error. The full uncertainty sits in the matrix elements.

## Open gaps (honest list)

* No new CI value of 𝒮 or k_ℓ. This is the card's central request. It is open.
* The R values come from the abstract of Lucas et al., PRA 58, 3457 (1998). The line assignment is our own (Prop. 1).
* The hyperfine model is pure-LS Elliott–Stevens with κ_cp ∈ [0, 1/4] and an assumed ±1 % hyperfine anomaly. Intermediate coupling is not included.
* k₇₀₁/𝒮 is not computed. Class-C leakage and 4f⁶6s5d admixtures into ⁵D₀ are not evaluated.
* The class-B bound assumes the ⁵D spin-dipolar part is ≤ ½ of the orbital part. It uses the theoretical M1(628) of arXiv:2605.22318.
* The M1′ estimate uses the theoretical M1(701) = 0.27–0.325 μ_B. The Sm/Cs comparison uses arXiv:2605.22318's own Cs numbers.
* The isotope-ratio statements use the single-particle κ model of arXiv:2605.22318.
* Full list and assumptions: `proof.md`, §10.

## Files

| file | content |
|---|---|
| `README.md` | this summary |
| `proof.md` | statements, proofs, data table with sources, error propagation, gaps, references |
| `verify_all.py` | standalone verifier: stdlib only, no network, single thread, exact rational / complex-surd arithmetic and outward-rounded rational intervals |
| `verification_output.txt` | byte-exact stdout of the command below |

## How to run

```
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py
```

The run takes about 2 s. Expected last lines:

```
SUMMARY: 43/43 positive checks passed; 9/9 negative controls failed as expected.
OVERALL: ALL VERIFIED
```

The script exits with code 0 only if every positive check passes and every negative control fails. The nine negative controls (N1–N9) are deliberate mutations: a shifted ⁵D₁ level, a wrong PV phase, a wrong Elliott–Stevens sign, a wrong leakage factor, a false "NSI = 0" claim, CI energies used as experiment, a single-6j prefactor, a rank-1 admixture in place of rank 2, and the diagonal A(⁷F₁) in place of the off-diagonal element.

## Sources (public)

* arXiv:2605.07826 (card source); arXiv:2605.22318 (Sm NSD proposal: CI energies, M1 values, NSD estimate, κ model); arXiv:2612.05092 (Sm APV theory).
* Lucas, Warrington, Stacey, Thompson, PRA 58, 3457 (1998) (abstract: R values).
* Childs & Goodman, PRA 6, 2011 (1972), via arXiv:1509.04422 (A(⁷F₁) of ¹⁴⁷Sm; f-values).
* NIST Atomic Spectra Database (Sm I levels); IAEA nuclear-moments database (μ, Q).
* Elliott & Stevens (1953); Abragam & Bleaney; Edmonds (conventions).
