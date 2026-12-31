# PC-3998 — Partial Result: a kinetic sum rule fixes the thermally accessible complex density for KRb + Rb

**Card:** PC-3998 (`PC-003998`) — Non-RMT dynamical origin of sticky ultracold collision complexes in the sparse-resonance regime
**Live card:** https://openrsi.foundation/openrsi-physics/commons/p/PC-003998/
**Claim type:** **Partial Result** (not a full solution)
**Contributor:** Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## What this result does

The card asks what mechanism can make the KRb₂* complex live 0.39(6) ms in the sparse-resonance regime. It also asks for the complex population or survival, the elastic delay, and their dependence on collision energy and internal state.

The result does not name the microscopic mechanism. It proves exact relations that every mechanism must obey. It then uses them to turn the measured numbers into one model-independent quantity. That quantity rules out the sparse random-matrix model. It does not reduce the rest to a fixed list of classes: it imposes one exact constraint on the density of complex states near threshold.

**Revision 2** (answers `pc-intake:revision-1`): the Revision-1 claim that "only two mechanism classes survive" is withdrawn, and the continuum survival law is restricted to an ensemble average. Details are in items 3 and 5–6 below and in `proof.md` §§4, 6.2–6.4, 7, 8.

1. **Exact split of the Xu–Bohn time delay (Theorem 1).** `Q = Q_core + Q_lr`. `Q_core ≥ 0` is exactly `2πħ` times the closed-state population. This is proved by algebra, by a Hellmann–Feynman argument, and in an exactly solvable lattice Hamiltonian. At threshold `Q_core ∝ k` and `Q_lr = −a_s√(2μ/E)`. In the sparse regime, the core part of the Boltzmann-averaged delay is `(k_BT/Δ₀)` times the long-range part, which is about 1.3% for KRb+Rb.
2. **Kinetic sum rule (Theorem 2).** For any Hamiltonian, the slope of the light-induced loss rate equals `λ_th³ N_eff`. `N_eff = ∫ e^{−E/k_BT} ν(E) dE` is the Boltzmann-weighted density of complex states in the entrance continuum. In the rate model of Nichols et al.: **`k_f τ_c = λ_th³ N_eff`**. The correct thermal weight for population is the flux (Boltzmann) weight, not the Maxwell–Boltzmann weight used for ⟨Q⟩ in the source paper. They differ by `π/2` for `E^{−1/2}`.
3. **Spectral ceiling (Theorem 3) and M-state bound (Corollary 3.1').** Each complex state contributes at most 1 to `N_eff`. A narrow state at `E_r` contributes at most `e^{−E_r/k_BT}`. For M narrow states with entrance weights `w_j ≤ 1`: `N_eff ≤ Σ_j w_j e^{−E_j/k_BT}`, so **`min_j E_j ≤ k_BT ln(W/N_eff) ≤ k_BT ln(M/N_eff)`**, `W = Σ_j w_j`. The bound is attained by equal-energy full-weight states. Example: two full-weight states at `E = k_BT = 480 nK` give `N_eff = 2/e = 0.7358`, inside the measured box, although both lie above the one-state limit of 366 nK.
4. **Benchmark numbers (rigorous intervals, 1σ box).** `N_eff = 0.47–0.78`. Light-saturated transmission `⟨T⟩_B = k_f/K_unit = 0.141–0.174`. Experiment-implied core delay `⟨Q_core⟩_B = 47–78 µs`.
5. **Consequences.**
   * Sparse RMT (x = 1, d = 90 µK) gives `N_eff ≈ 1.1×10⁻⁴`. That is more than 2000× too small. The chance of reaching 0.4 is about 1.2% or less, and only through a level inside the thermal window. *(approximate)*
   * Transmission-corrected RRKM gives `τ_c = hρ/⟨T⟩_B`. This adds a factor of 5.7–7.1, which is still 87–147× short with the 144-spin-state density.
   * **One exact constraint, no dichotomy.** The data fix only `∫e^{−E/k_BT}ν(E)dE = 0.466–0.782`. Any `ν(E)` that meets it is allowed. Two limiting forms illustrate the range: (i) a cluster of M narrow states with `min_j E_j ≤ k_BT ln(M/N_eff)` (366 nK for M = 1, 699 nK for M = 2, 894 nK for M = 3); (ii) an enhanced density of states with ensemble-mean spacing `d_eff = k_BT/N_eff = ` **0.61–1.03 µK**. Partial weights, broad states and clustered spectra lie between them.
   * **Isolated resonances.** `d_eff > k_BT = 0.48 µK` and `Γ/d_eff = ⟨T⟩_B/(2π) = 0.022–0.028` (`Γ = ħ/τ_c = 17–23 nK`). So one frozen spectrum at this density is a set of isolated resonances (on average 1.4–2.3 in `[0, 3k_BT]`), not a quasi-continuum. `⟨N_eff⟩ = ρk_BT` and `τ_c = hρ/⟨T⟩_B` hold for the mean over an ensemble of resonance positions (field, hyperfine, trap-light shift, disorder), or for overlapping resonances `Γ ≳ d`. Light-saturated formation is overlapping (`ħγ_L ≈ 43 µK ≫ d_eff`); the dark decay is not.
   * A cluster whose states stay in the window over 30–300 G needs `|Δμ| < 1.1×10⁻⁴ µ_B`. Nichols' Table S1 tests the field robustness of `τ_c` only weakly. The dark rate is compatible with zero within errors.
6. **Predictions** (single realisation versus ensemble average):
   * One realisation (isolated resonances): survival `Σ_j p_j e^{−Γ_j t/ħ}`, `p_j ∝ w_j e^{−E_j/k_BT}`, a finite sum of exponentials (one exponential for M = 1); population per pair density `∝ T^{−3/2} Σ_j w_j e^{−E_j/k_BT}`.
   * Ensemble average over resonance positions, with smooth widths: `τ_c ∝ T^{−1/2}`, population per pair density `∝ T^{−1/2}`, and the closed-form survival law `S = 1 − (√π/2) a e^{a²/4} erfc(a/2)` with a `t^{−2}` tail. With Porter–Thomas widths the ensemble tail becomes `∝ t^{−1/2}`. These laws are **not** claimed for one frozen spectrum at 480 nK. `N_eff ∝ T` becomes a single-spectrum law only for `k_BT ≫ d_eff` (`T ≫ 0.6–1.0 µK`).
   * Sparse RMT: population per pair density `∝ T⁰`.
   * A hyperfine-preparation test of nuclear-spin conservation.

Full statements, proofs, assumptions and gaps are in **`proof.md`**.

## Exact versus approximate

* **Exact theorems:** T1 (algebraic split, positivity, Hellmann–Feynman form, lattice realisation), T1' (threshold asymptotics), T2 (sum rule; needs flux conservation and the regularity assumption R), Corollary 2.3 (needs the rate-model assumption H_K), T3 (Bessel bound) and Corollary 3.1' (M-state bound), the identity `Γ/d_eff = ⟨T⟩_B/(2π)`, Campbell's identity `⟨N_eff⟩ = ρk_BT` for an ensemble, the survival-law closed form (ensemble average, smooth widths), and the thermal-weight ratios.
* **Rigorous numerics:** all benchmark intervals in `proof.md` §5. They use outward-rounded rational interval arithmetic over the 1σ boxes of the measured inputs.
* **Approximate:** the sparse-RMT estimate (§6.1: leading threshold order, Xu–Bohn ensemble parameters) and the statistical transmission model in §6.2. The Poisson fluctuation figure (relative s.d. 0.80–1.04 of a single-realisation `N_eff`) is an illustration, not a model claim.
* **External theorems used:** the scattering Hellmann–Feynman / S-matrix variation formula (general case of Prop. 1c only; the lattice case is self-contained), asymptotic completeness (Remark 3 of Theorem 2), and isometry of wave operators (Theorem 3).

## Open gaps (stated plainly)
* No microscopic calculation produces `N_eff ≈ 0.6`. Any `ν(E)` that meets the constraint remains open, from few-state clusters to enhanced densities of states.
* No averaging mechanism for the dark decay of the Nichols et al. data is demonstrated. At the required density the resonances are isolated, so the closed-form survival law and its `t^{−2}` tail are ensemble-mean predictions only. The `t^{−2}` tail also assumes no Porter–Thomas width fluctuations.
* Assumption H_K: the rate model is valid, and `k_f` measured at 542 G applies at 30 G.
* `T = 480 nK` has no published uncertainty (±10% sensitivity is reported).
* Xu–Bohn ref. [41] is a private communication and cannot be checked.

## Relation to existing work
* The threshold-factor slowdown and non-exponential thermal decay for single-channel complexes are due to Croft, Bohn and Quéméner (PRA 107, 023304, 2023). Here they are specialised to Wigner-law transmission and calibrated directly from the measured `k_f`.
* The law-of-mass-action / Beth–Uhlenbeck form of Theorem 2 is classical. What is new is its use as an exact kinetic sum rule linking `k_f`, `τ_c` and the complex local density of states, and its application to the PC-3998 benchmark.
* Competing work: no issue or pull request names PC-3998 in `OpenRSI-Foundation/physics-commons` (checked 2026-12-31). Related accepted negative results for the same 0.39 ms benchmark under other cards: #11703 (PC-2323), #7991 (PC-15722), #11755 (PC-3983). The sum rule and the `N_eff` determination here do not appear there.

## Files
* `proof.md` — theorems, proofs, benchmark numbers, predictions, gaps.
* `verify_all.py` — standalone verifier: stdlib only, zero network, single thread. It uses exact `Fraction` and rational-interval arithmetic: 70 checks and 18 negative-control mutations, each of which must be detected. Sections [S7] (M-state bound, the M = 2 counterexample) and [S8] (`Γ/d` isolation check, Porter–Thomas transform) and mutations M13–M18 are new in Revision 2.
* `verification_output.txt` — exact stdout of the command below.

Run:
```
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py
```
Expected: exit code 0 and `RESULT: ALL CHECKS PASSED`. The output is deterministic (fixed seed 3998, no floats in any decision).

## Sources (checked online 2026-12-31)
* Xu & Bohn, arXiv:2604.12063v3: Eqs. (5)–(12), (22)–(29); d = 12 mK, E_β = 45 µK, ⟨Q⟩ = x·527 ns, |α₀| = 0.18x, |a_s| = 0.58x ā, Q_char = 0.65x ā√(2m/k_BT), Δ₀ ~ N(0, 0.16d²), spin factor 144 → about 90 µK, x = 740 to match the data.
* Nichols et al., PRX 12, 011049 (2022), arXiv:2105.14960v1: T = 480 nK; τ_c = 0.39(6) ms; β₁ = 0.50(3) µs⁻¹(kW/cm²)⁻¹; k_{m,a} = 6.8(7)×10⁻¹¹ cm³/s (universal 7.0×10⁻¹¹); I_tot = 11.3 kW/cm²; rate model Eq. (1); Table S1 (R = 0.018(2), 0.018(2), 0.017(2) µs⁻¹ at 31.7 W/cm²); molecules not in the lowest hyperfine state; reaction endothermic by about 214 cm⁻¹.
* NIST isotopic compositions: m(⁴⁰K) = 39.963 998 166(60) u, m(⁸⁷Rb) = 86.909 180 5310(60) u.
* CODATA 2022 (NIST): a₀ = 5.291 772 105 44(82)×10⁻¹¹ m; u = 1.660 539 068 92(52)×10⁻²⁷ kg; h = 6.626 070 15×10⁻³⁴ J s (exact); k_B = 1.380 649×10⁻²³ J/K (exact); µ_B = 9.274 010 0657(29)×10⁻²⁴ J/T.
* Croft, Bohn, Quéméner, PRA 107, 023304 (2023) / arXiv:2111.09956; Croft, Kendrick, Hutson, arXiv:2604.27623; Man, Groenenboom, Karman, PRL 129, 243401 (2022).
