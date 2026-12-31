# PC-4013 (PC-004013): parity violation in neutral samarium — exact structure, background, and data-driven bounds

**Classification: Partial Result** (not a Proposed Full Solution).

**Contributor:** Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## What the card asks

The card has two numerical requests:
1. Electronic PV amplitude factors, with uncertainties, for the five 4f⁶6s² optical-rotation lines at 662, 628, 611, 569 and 558 nm. These factors convert the measured R ratios into weak-charge constraints.
2. The E1 amplitude per unit κ for the ¹⁴⁹Sm ⁷F₀ → ⁵D₀ nuclear-spin-dependent (NSD) transition, with level-separation benchmarks and a propagation of basis and correlation errors.

## What this work does and does not do

This work does **not** run a new many-body (CI, CI+MBPT, CI+RPA) calculation. So it gives no new central value for the five electronic factors k_ℓ or for the NSD factor 𝒮. That part of the card remains open.

This work proves exact structural results. It derives data-driven bounds. It gives the error-propagation rules that any future calculation must use. Two results correct claims in arXiv:2605.22318: the polarisation observables (item 5) and the size of the hyperfine-induced background (item 7). Item 6 adds exact structure and independent numbers to that paper's hyperfine × weak-charge term κ_hfs. It does not refute it. All numbers come from `verify_all.py`. The proofs are in `proof.md`.

**Revision 2** answers the three points of `pc-intake:revision-1`: the Cs comparison is now like for like (item 3), the "refutation" wording is withdrawn (item 6), and the linear-light null result is restricted to the proved cases (item 5). Details: `proof.md`, top of file.

## Main results

1. **Line assignment (Prop. 1, checks A1–A3).** The five lines are M1 lines inside 4f⁶6s²: 662 = ⁷F₂→⁵D₁, 628 = ⁷F₀→⁵D₁, 611 = ⁷F₃→⁵D₂, 569 = ⁷F₁→⁵D₂, 558 = ⁷F₄→⁵D₃. Each match is unique to < 0.5 nm. The next candidate is ≥ 10.9 nm away.

2. **Spectator-core theorem (Thm. 2, checks K1–K3).** Assume a closed 6s² pair (J_v = 0) and a valence-only operator. Then the weak-charge (NSI) E1_PV amplitude between two 4f⁶6s² levels is exactly zero. If, in addition, the 4f⁶ core is a pure spectator, the NSD amplitude is also zero. So every PV amplitude on these lines is a pure correlation effect. It needs J_v-breaking or core-changing core–valence interactions, core parts of the operators, or non-6s² admixtures. An exact 32-state model confirms each step.

3. **What the five R values constrain (Prop. 3, checks G1–G3).** The conversion rule is Q_W = R|M1|/k_ℓ. All five R values are consistent with zero. At 95 % CL, |k_662| ≤ 1.17×10⁻¹² e a₀ and |k_628| ≤ 2.70×10⁻¹² e a₀ per unit |Q_W| (reduced amplitudes). A 2σ detection of the Standard-Model Q_W at 662 nm would need |k_662| > 7.4×10⁻¹³ e a₀. Like for like, this is 2.6 times the reduced Cs 6s–7s factor, √6 × 0.8977×10⁻¹¹/78 = 2.82×10⁻¹³ e a₀. (The value 0.8977×10⁻¹¹(−Q_W/N) is the m = ½ component; Revision 1 compared it with a reduced amplitude and wrongly got "more than 6".) The abstract of Lucas et al. (1998) already reports upper limits on the H_PNC matrix elements to the close-lying opposite-parity levels. It already concludes that these lines "do not offer the prospect of a critical test of electroweak theory". Our bounds add: ceilings on the full electronic factor k_ℓ (all intermediate states, directly comparable with a CI output), normalised per unit Q_W with a 2σ threshold; a structural reason for the null result (Thm. 2); and the reuse of the 628-nm ceiling as a leakage bound (item 6).

4. **Single-operator theorem for ⁷F₀ → ⁵D₀ (Thm. 4, checks B1–B5).** At zeroth order in hyperfine and field mixing, the full amplitude is α₀(E·ε)𝟙 + 𝒟(ε·I). NSI-E1, M1, E2 and the vector and tensor Stark terms vanish to all orders in correlation. The published 3×10⁻¹³ κ e a₀ gives 𝒟 = 2.673×10⁻¹⁴ κ e a₀ (stretched component 9.354×10⁻¹⁴). The 6j prefactor of Eq. (21) of arXiv:2605.22318 equals √14 for I = 7/2.

5. **Interference theorem (Thm. 5, checks C1–C9).** The PV-odd part of the excitation is α₀ζ(E × s)·I, where s = iε × ε* is the photon spin. The null result for linear light holds in exactly two proved cases. (a) With linear light there is **no** PV-odd excitation rate, for any ground-state preparation (C2). (b) With linear light and unpolarised atoms there is no PV-odd signal of any kind (C3). It does **not** hold for a polarised ground state: by Thm. 5(iv), linear light then gives a first-order PV rotation of the nuclear polarisation transferred to ⁵D₀ (C4, C9; negative control N11). In the proved cases, the linear-polarisation invariants (3) and (4) of arXiv:2605.22318 appear only through J-mixing. That suppresses them by about 10⁻⁴–10⁻³. For unpolarised atoms, the unsuppressed observable needs elliptical or circular light. It is a ⁵D₀ nuclear orientation along E × s.

6. **Hyperfine × NSI leakage (Thm. 6, checks D1–D4, F2–F3, F8–F9, H5).** arXiv:2605.22318 says the 0 → 0 line is free of NSI-PV contributions "to first order" (v3). Its κ = κ_A + κ_ax + κ_hfs already contains the combined hyperfine × weak-charge term κ_hfs (Methods Sec. ".3", Eq. (35)). So this item is not a refutation. Eq. (35) is the short-range term. The long-range branches through the low-lying J = 1 levels ⁷F₁ and ⁵D₁ are new relative to v2; v3 estimates them (δκ_hfs ≈ 0.004). What is new relative to both versions: (i) an exact proof that every hyperfine × NSI ordering has the form 𝒟_hf(ε·I), the operator of the NSD signal, so no polarisation or Zeeman analysis can separate it; only the magnetic-dipole part contributes, with an exact branch factor 1/3. (ii) An independent Elliott–Stevens value for the ⁷F₁ branch: κ_hf = c_A·(k₇₀₁/𝒮), c_A(¹⁴⁹Sm) ∈ [7.34, 15.68]×10⁻⁴; the v3 mixing coefficient lies inside our bracket (F8). (iii) An empirical bound on the ⁵D₁ branch from the measured 628-nm rotation, |κ_hf^(B)| ≤ 0.040 (central NSD value); it is model-independent but about 150 times weaker than the v3 calculation (F9). (iv) The leakage does not cancel in the isotope ratio; with the v3 estimate it shifts the ratio by ≈ 1 %, more than 4 times the anapole sensitivity (H5).

7. **Hyperfine-induced M1′ is the dominant background (Prop. 7, checks E1–E5, F1, F4, F6, F7).** Elliott–Stevens algebra shows that the off-diagonal ⁷F₀–⁷F₁ hyperfine element is 8.7–18 times |A(⁷F₁)|. The orbital and spin-dipolar parts cancel in A(⁷F₁) but add in the off-diagonal element. The admixture is η_hf ∈ [6.17, 13.19]×10⁻⁵. The resulting M1′ (reduced 6.8–28.7×10⁻⁸ e a₀) is 1.0×10³–5.4×10³ times the E2′ background of arXiv:2605.22318. With that paper's own Cs inputs, the Sm signal-to-background ratio is 0.30–1.29 times that of Cs. It is not two or three orders of magnitude larger.

8. **Isotope ratio ¹⁴⁷Sm/¹⁴⁹Sm (checks H1–H5).** The nuclear-size residual is +(0.9–1.4)×10⁻³. The hyperfine leakage does not cancel: it enters as 0.2 × (κ_hf^long/κ), ≈ 1.0×10⁻² with the v3 estimate. In the single-particle model, doubling the anapole coupling changes the ratio by only (1.6–2.3)×10⁻³. So the ratio is almost blind to the anapole. An absolute anapole result at 50 % needs 𝒮 to ≤ 26 %, because κ/κ_A ≈ 1.92.

9. **Benchmark (Prop. 9, checks J1–J2).** The CI of arXiv:2605.22318 places ⁵D₀ above all five J = 1 intermediates. Experiment places it between ⁹G₁° and ⁹F₁°. So 4 of 5 R₂ denominators change sign. The dominant one is +298.95 cm⁻¹ in experiment and −3097 cm⁻¹ in CI. With experimental energies, the denominators add < 10⁻⁴ relative error. The full uncertainty sits in the matrix elements.

## Open gaps (honest list)

* No new CI value of 𝒮 or k_ℓ. This is the card's central request. It is open.
* The R values and the credited conclusions come from the abstract of Lucas et al., PRA 58, 3457 (1998). We did not read the full paper. The line assignment is our own (Prop. 1).
* Checks F8, F9 and H5 use the v3 numbers of arXiv:2605.22318 as printed. All other numbers from that paper are from v2; the cited equation numbers are the same in v2 and v3.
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
SUMMARY: 48/48 positive checks passed; 11/11 negative controls failed as expected.
OVERALL: ALL VERIFIED
```

The script exits with code 0 only if every positive check passes and every negative control fails. The eleven negative controls (N1–N11) are deliberate mutations: a shifted ⁵D₁ level, a wrong PV phase, a wrong Elliott–Stevens sign, a wrong leakage factor, a false "NSI = 0" claim, CI energies used as experiment, a single-6j prefactor, a rank-1 admixture in place of rank 2, the diagonal A(⁷F₁) in place of the off-diagonal element, a reduced Sm amplitude compared with the m = ½ Cs component (N10), and the linear-light null result applied to an oriented ground state (N11).

## Sources (public)

* arXiv:2605.07826 (card source); arXiv:2605.22318 v2 (Sm NSD proposal: CI energies, M1 values, NSD estimate, κ model) and v3 (8 Sep 2026: "to first order" wording; close-level κ_hfs estimate, Eqs. (36)–(56)); arXiv:2612.05092 (Sm APV theory).
* Lucas, Warrington, Stacey, Thompson, PRA 58, 3457 (1998) (abstract: R values, H_PNC upper limits, conclusion on electroweak tests).
* Childs & Goodman, PRA 6, 2011 (1972), via arXiv:1509.04422 (A(⁷F₁) of ¹⁴⁷Sm; f-values).
* NIST Atomic Spectra Database (Sm I levels); IAEA nuclear-moments database (μ, Q).
* Elliott & Stevens (1953); Abragam & Bleaney; Edmonds (conventions).
