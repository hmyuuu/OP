# PC-4497 (PC-004497) — Partial Result (Revision 2)

**Card:** Can quadrupole structure be resolved in the nuclear O-center line of low-disorder ²²⁹Th:CaF₂?
**Live card:** https://openrsi.foundation/openrsi-physics/commons/p/PC-004497/
**Type of contribution:** **Partial Result** (theory and re-analysis of published data). No new measurement. The card's final question needs an experiment and is still open.

**Contributor (sole):** Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## Already in arXiv:2610.11010 (Derevianko) — credited, not claimed

We checked each item against the source text of arXiv:2610.11010 v1.

- **D1.** The weight formula W_{sn} = 1/6 + s μ_n/(60 M(η)), with Σ W = 1.
- **D2.** The central zero for rotation-invariant EFG laws with a bounded density that is nonzero at U = 0: no a_{sn} vanishes for the ²²⁹Th ratio, f(R) ∝ R⁴, and D(ν) ∝ |ν−ν₀|⁴ near ν₀.
- **D3.** A finite central value needs effectively 1D total EFG statistics or a distribution of isomer (chemical) shifts. Independent scalar, instrumental or homogeneous broadening also fills the zero.
- **D4.** For X2, a contrast below 10 % at the measured 1.1 MHz width needs a Gaussian or Lorentzian kernel of ≈ 0.28–0.36 MHz FWHM. An additional tensor EFG must be included before diagonalization.
- **D5.** The missing dip in the X2 and S1 spectra likely comes from spatially extended defects (isomer-shift broadening, or an EFG fixed to one tensor direction).

The branch parametrization a_{sn}, the 5D Cauchy law, the η density, the η-form of the line shape, and the metrics 0.26131 ν₃ and 0.64666 ν₃ are also from that paper.

## What is new (beyond arXiv:2610.11010)

1. **Hole theorem without rotation invariance.** For Q_m/Q_g = 0.57005, no quadrupole branch of the M1 line comes closer to ν₀ than c_min·κ|U|, with **c_min = 1/5 − r/4 = 0.0575** (exact; branch (−,bot) at η = 0).
   Take any EFG law with a bounded density on ℝ⁵ (no isotropy needed) and any fixed polarization. Then the line mass within ±δ of ν₀ is at most P_max·(8π²/15)·(δ/κc_min)⁵. D2 is the rotation-invariant, asymptotic case of this.
2. **Independent tensor EFGs cannot fill the zero.** The bound survives convolution with *any independent* tensor EFG (uniform strain, Gaussian random strain, extended-defect fields), with the point-defect ν₃ alone.
   So the "1D total EFG statistics" route of D3 works only if the 5D point-defect component is absent or not independent. An extended-defect EFG *added* to point-defect disorder cannot fill the zero. This narrows the tensor-EFG branch of D5. It carries out, for the hole's existence, the "include before diagonalization" step that D4 asks for.
3. **Exact hole window.** A central zero exists exactly when |Q_m/Q_g| ∉ [0,1/5] ∪ [4/5,1].
4. **τ-uniformity lemma.** For any SO(5)-isotropic EFG law, τ = (1−η²)/(1+η²/3)^{3/2} is uniform on [0,1]. This turns the orientation-averaged line into a 1-D integral. It reproduces the published 0.26131 ν₃ and 0.64666 ν₃ by an independent route.
5. **Exact sum rules.** The centroid shift is zero. The second moment is exactly (r²/16 − 7r/100 + 7/200)·κ²|U|² **for every η**. This gives an exact map from rms strain to rms width. We also give a Wigner–Eckart derivation of the D1 weight formula (the formula itself is D1).
6. **Certified dip contrast** (interval arithmetic), isotropic 5D-Cauchy model with a Lorentzian scalar kernel:
   contrast ≥ 0.92 when kernel FWHM ≤ 0.01 ν₃; ≥ 0.62 at 0.05 ν₃; ≤ 0.27 at 0.30 ν₃.
7. **Threshold scan with Gaussian tensor disorder (X2).** Our point-defect-only thresholds (0.293 MHz Lorentz, 0.344 MHz Gauss) reproduce D4. New: with Gaussian tensor disorder (Cauchy + Gaussian, or pure Gaussian) the kernel needed for contrast 0.10 rises to **0.36–0.45 MHz**. Adding Gaussian tensor disorder raises the requirement; it does not lower it.
   - The narrow-laser (≲10 kHz) spectrum is the decisive one. Tensor disorder alone predicts a dip of depth ≈0.97–0.99 there.
   - The comb-locked Table-1 value 1062(37) kHz (kernel ≈ 0.30 MHz; D-center lines 0.34–0.47 MHz) is a weak test. For point defects only, that kernel is near the threshold: at most a shallow dip (contrast 0.05–0.22). For the Gaussian-containing models, 0.30–0.34 MHz is *below* the 0.36–0.45 MHz thresholds, so a partial dip is still predicted (contrast 0.21–0.62 at 0.30 MHz, 0.13–0.47 at 0.34 MHz). Only a kernel near 0.47 MHz brings the contrast below 0.10 in every model.
8. **Resolution targets.**
   - Coupling: ν_Q ≈ 18–25 kHz per microstrain.
   - Gaussian strain: 2.2–3.1 kHz rms width per µε rms. The pure-Gaussian tensor line has outer FWHM 2.03 σ_ν, so a 1.1 MHz width from Gaussian strain alone needs ≈ 170–240 µε rms.
   - Uniform strain from |V_zz| < 0.1 V/Å²: ≲ 3–4×10⁻⁵.
   - Stress needed to resolve new structure over X2-level disorder: ≈ 6–9 MPa along [111] or 14–20 MPa along [100].
   - Exact EFG patterns for [100], [111], [110] stress. The [110] η measures S₄₄/S₁₁.

## Files

- `proof.md` — credits (D1–D5), new items (N1–N8), statements, proofs, tables, and an explicit list of open gaps (§6).
- `verify_all.py` — standalone, stdlib-only, single-threaded verifier. It has exact rational checks, an outward-rounded interval certification of the contrast bounds, float cross-checks with tolerances, and 9 negative-control mutations that must be rejected.
- `verification_output.txt` — exact stdout of
  `OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py` (51 checks, 0 failures, about 15 s).
- `scratch/needk.py` — reproduces the kernel-threshold table of proof.md §4. It loads its only helper, `scratch/mix.py`, by explicit file path. Standard library only, no network. Run `python3 -I -B scratch/needk.py` from any directory (about 10–30 min, one thread). Output: `scratch/needk.out`. Not certified.
- `scratch/mix.py` — line-shape, convolution and width-fit helper; run alone (`python3 -I -B scratch/mix.py`, about 1 min) it gives the 10 kHz contrasts of the first §4 table. Output: `scratch/mix.out`.
- `scratch/combk.py` — dip contrast at the comb-mode kernel widths 0.30, 0.34, 0.47 MHz (proof.md §4, conclusion 1). Output: `scratch/combk.out`.
- Other `scratch/` files are earlier exploration scripts (they use `exec` of sibling files and must be run from `scratch/`).

## Dependencies on published inputs

- Q_m/Q_g = 0.57005(2), the D-center fit, and the X2 widths and laser conditions: Morawetz et al., arXiv:2604.16640.
- S1/TS1 QU widths: Huang et al., arXiv:2606.08870.
- Items D1–D5 above, the 5D-Cauchy dilute-defect model, Q_g = 3.11 eb, γ_∞ = −177.5, shell-model G values: Derevianko, arXiv:2610.11010.
- CaF₂ elastic constants c₁₁ = 165, c₁₂ = 46, c₄₄ = 33.9 GPa (standard room-temperature values; ±3%).

## Honest scope

- This is **not** a Full Solution. The card asks whether reproducible substructure is *observed*. That needs new narrow-laser spectra with a reported SNR.
- What we provide: rigorous statements about what such spectra must show under stated models, certified contrast bounds, and quantitative targets.
- The isotropic-response approximation, the dilute limit, the libm accuracy assumption, and the uncertain gradient-elastic normalization are listed in proof.md §6.
