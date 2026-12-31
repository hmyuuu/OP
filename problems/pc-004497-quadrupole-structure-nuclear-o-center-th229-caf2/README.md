# PC-4497 (PC-004497) — Partial Result

**Card:** Can quadrupole structure be resolved in the nuclear O-center line of low-disorder ²²⁹Th:CaF₂?
**Live card:** https://openrsi.foundation/openrsi-physics/commons/p/PC-004497/
**Type of contribution:** **Partial Result** (theory and re-analysis of published data). No new measurement. The card's final question needs an experiment and is still open.

**Contributor (sole):** Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## What is new

1. **Hole theorem (robust central zero).** For Q_m/Q_g = 0.57005, no quadrupole branch of the M1 line comes closer to ν₀ than c_min·κ|U|, with **c_min = 1/5 − r/4 = 0.0575** (exact).
   Take any EFG law with a bounded density on ℝ⁵ (no isotropy needed) and any polarization. Then the line mass within ±δ of ν₀ is at most P_max·(8π²/15)·(δ/κc_min)⁵.
   *Any independent extra tensor EFG* leaves this bound in place: uniform strain, Gaussian random strain, or extended-defect fields. So these cannot fill the dip of the dilute-defect "doublet".
   Only scalar (frequency-space) broadening, a singular EFG law, a correlated scalar shift, or overlapping centers can fill it. This answers the point left open in arXiv:2610.11010 about extra tensor EFGs.
2. **Hole window.** A central zero exists exactly when |Q_m/Q_g| ∉ [0,1/5] ∪ [4/5,1].
3. **τ-uniformity lemma.** For any SO(5)-isotropic EFG law, τ = (1−η²)/(1+η²/3)^{3/2} is uniform on [0,1]. This turns the orientation-averaged line into a 1-D integral. It reproduces the published doublet numbers 0.26131 ν₃ and 0.64666 ν₃ by an independent route.
4. **Exact sum rules.** The orientation-averaged weights are W = 1/6 + sμ̃/60 (proved by Wigner–Eckart). The centroid shift is zero. The second moment is exactly (r²/16 − 7r/100 + 7/200)·κ²|U|² **for every η**. This gives an exact map from rms strain to rms width.
5. **Certified dip contrast** (interval arithmetic), isotropic 5D-Cauchy model with a Lorentzian scalar kernel:
   contrast ≥ 0.92 when kernel FWHM ≤ 0.01 ν₃; ≥ 0.62 at 0.05 ν₃; ≤ 0.27 at 0.30 ν₃.
6. **Reading of the X2 data.**
   - The 1062(37) kHz Table-1 value was taken with a ≈300 kHz comb-locked laser. It *cannot* show the dip: that kernel alone fills it.
   - The narrow-laser (≲10 kHz) spectrum is the decisive one. Tensor disorder alone predicts a dip of depth ≈0.97–0.99 there.
   - If the dip is truly absent, a scalar broadening of **≥ 0.29–0.45 MHz FWHM** is required. Adding Gaussian tensor disorder raises this requirement; it does not lower it.
7. **Resolution targets.**
   - Coupling: ν_Q ≈ 18–25 kHz per microstrain.
   - Gaussian strain: 2.2–3.1 kHz rms width per µε rms.
   - Uniform strain from |V_zz| < 0.1 V/Å²: ≲ 3–4×10⁻⁵.
   - Stress needed to resolve new structure over X2-level disorder: ≈ 6–9 MPa along [111] or 14–20 MPa along [100].
   - Exact EFG patterns for [100], [111], [110] stress. The [110] η measures S₄₄/S₁₁.

## Files

- `proof.md` — statements, proofs, tables, and an explicit list of open gaps (§6).
- `verify_all.py` — standalone, stdlib-only, single-threaded verifier. It has exact rational checks, an outward-rounded interval certification of the contrast bounds, float cross-checks with tolerances, and 8 negative-control mutations that must be rejected.
- `verification_output.txt` — exact stdout of
  `OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py` (49 checks, 0 failures, about 15 s).
- `scratch/` — exploration scripts. `scratch/needk.py` produced the kernel-requirement table in proof.md §4. That table is not certified.

## Dependencies on published inputs

- Q_m/Q_g = 0.57005(2), the D-center fit, and the X2 widths and laser conditions: Morawetz et al., arXiv:2604.16640.
- S1/TS1 QU widths: Huang et al., arXiv:2606.08870.
- 5D-Cauchy dilute-defect model, Q_g = 3.11 eb, γ_∞ = −177.5, shell-model G values: Derevianko, arXiv:2610.11010.
- CaF₂ elastic constants c₁₁ = 165, c₁₂ = 46, c₄₄ = 33.9 GPa (standard room-temperature values; ±3%).

## Honest scope

- This is **not** a Full Solution. The card asks whether reproducible substructure is *observed*. That needs new narrow-laser spectra with a reported SNR.
- What we provide: rigorous statements about what such spectra must show under stated models, certified contrast bounds, and quantitative targets.
- The isotropic-response approximation, the dilute limit, the libm accuracy assumption, and the uncertain gradient-elastic normalization are listed in proof.md §6.
