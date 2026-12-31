# Revision 2 summary — PC-4497 (PC-004497) · issue #15840

Sole contributor: Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

Reviewer comment: `pc-intake:revision-1` (2026-12-31T09:07:07Z), three points.
Nothing was posted online.

---

## 1. Verified source facts

### arXiv:2610.11010 v1 (A. Derevianko, "Disorder-induced nuclear-transition doublet at nominally cubic ²²⁹Th sites")

Read directly from the arXiv source (`O-center-doublet-PRL.tex`, the only TeX file; the Supplemental Material is not in the arXiv source). Quotes are verbatim or near-verbatim from the main text.

| # | Review Point 1 item | What the paper says (verified) | Where |
|---|---|---|---|
| D1 | weight formula | "The orientation-averaged M1 transition strengths are W_sn(η) = 1/6 + s μ_n(η)/[60 M(η)], normalized so that Σ_{s,n} W_sn = 1." Stated; no derivation in the main text. | section "The doublet", after the branch equation a_sn = s r/4 − μ_n/(40M) |
| D2 | central zero for bounded rotation-invariant EFG laws | "for the ²²⁹Th Q-moment ratio none of the six coefficients a_sn(η) vanishes. Then every branch reaches ν₀ only when the entire EFG tensor vanishes", giving D(ν) ∝ \|ν−ν₀\|⁴. "This quartic law does not rely on the SO(5) isotropy approximation. For any EFG distribution that is invariant under spatial rotations … f(R) ∝ R⁴ as R→0 … whenever P(U) is bounded and nonzero at U = 0." | sections "EFG statistics" and "The doublet" |
| D3 | 1D EFG statistics or isomer-shift spread fill it | "A finite central value requires effectively 1D total EFG statistics or an additional distribution of isomer (chemical) shifts." Also: "Convolution with an independent scalar, instrumental, or homogeneous broadening fills the central zero." | S1 paragraph; width-comparison paragraph |
| D4 | 0.28–0.36 MHz kernel bound for X2 | "Within the independent-convolution model, reducing the contrast below 10% while retaining the measured 1.1 MHz width requires a Gaussian or Lorentzian kernel of ≈ 0.28–0.36 MHz FWHM." Then: "An additional tensor EFG cannot be represented by this kernel and must instead be included before diagonalization." | X2 paragraph |
| D5 | extended defects explain the missing dip | Abstract: "Neither spectrum shows the predicted dip, which points to the presence of extended defects in both crystals." Conclusion: "the non-observation of the central spectral dip … is likely due to the presence of spatially extended defects"; these "can introduce isomer shift broadening removing the predicted dip. For the EFG-induced broadening, the dip would be removed if such a structure constrained the EFG to one fixed tensor direction". | abstract; final paragraph |

Other facts checked in the same source: ν_S = 2Q_gγ_U/h = 15.0 MHz per V/Å² (our κ); Q_g = 3.11 eb; r = 0.57003 (Zhang 2024); γ_∞ = −177.5; G_Eg = −13.3, G_T2g = +18.9 V/Å²; Δν_peak = 0.26131 ν_S, outer FWHM 0.64666 ν_S; X2 line recorded with a cavity-stabilized laser of linewidth ≲ 10 kHz; 83× density ratio and 24 % width ratio between S1 and X2.

### arXiv:2604.16640 (Morawetz et al.), for Review Point 2

- Comb-locked mode: "The VUV radiation linewidth in this operation mode is in the order of 300 kHz" (main text and Methods).
- Cavity-locked mode: "spectral analysis suggests that it lies on the order of 10 kHz or below"; D-center 5/2→3/2 line 91(2) kHz.
- Table 1: O-center FWHM 1062(37) kHz; D-center FWHMs 472(24), 343(16), 390(20), 382(33), 339(73) kHz, i.e. 339–472 kHz.

---

## 2. Exact edits made

### Point 1 — credit arXiv:2610.11010

- `proof.md`, new block after the intro: **"Prior results in arXiv:2610.11010 … that this text uses"** (items D1–D5, plus the parametrization, 5D Cauchy law, p_η, η-form line shape and 0.26131/0.64666 metrics). Then **"What is new here (beyond arXiv:2610.11010)"** (items N1–N8).
- `proof.md` §1: Prop. 1.1 retitled "(weights; formula from arXiv:2610.11010, item D1)", with "We do not claim it. We give a short derivation below." Lemma 1.2 notes that "no a_{s,n} vanishes" is D2; new is the exact c_min and its location. Cor. 1.3, Lemma 1.4 and Thm 1.5 marked "new". The η-form line shape is credited as the paper's eq. (lineshape).
- `proof.md` §2: new *Credit* / *New here* paragraph. Cor. 2.2 notes the ν⁴ law is D2 (Λ is new). Cor. 2.3: the sentence "This settles the open point stated in arXiv:2610.11010" is replaced by a credit to D4. Mechanisms (a) and (b) now credit D3/D4 and state precisely what is new (the 1D route needs the point-defect component to be absent or not independent).
- `proof.md` §4: the threshold-table text says the point-defect-only row reproduces the D4 bound and is not new; only the Gaussian-disorder rows are new. Conclusion 2 credits D4. Conclusion 3 starts with a credit to D5 and is labelled as supporting evidence only. Conclusion 4 credits the 83×/24 % comparison.
- `proof.md` intro item 2 says the hole theorem extends the rotation-invariant result of arXiv:2610.11010.
- `README.md`: new section **"Already in arXiv:2610.11010 (Derevianko) — credited, not claimed"** (D1–D5). "What is new" rewritten to claim only N-items. Removed "This answers the point left open in arXiv:2610.11010 about extra tensor EFGs."

### Point 2 — §4 conclusion 1 and §5 microstrain figure

- `proof.md` §4 conclusion 1 rewritten. The false claim "at or above the kernel that fills the dip in every model above" is removed. New text gives, per model, the contrast at kernel FWHM 0.30, 0.34, 0.47 MHz (new script `scratch/combk.py`):

  | tensor disorder | Lor 0.30 | Lor 0.34 | Lor 0.47 | Gau 0.30 | Gau 0.34 | Gau 0.47 |
  |---|---|---|---|---|---|---|
  | 5D Cauchy (point defects only) | 0.091 | 0.046 | 0.000 | 0.222 | 0.108 | 0.000 |
  | Cauchy + Gaussian, σ = γ | 0.206 | 0.132 | 0.009 | 0.441 | 0.283 | 0.004 |
  | Cauchy + Gaussian, σ = 4γ | 0.252 | 0.182 | 0.040 | 0.461 | 0.314 | 0.035 |
  | pure Gaussian | 0.344 | 0.259 | 0.064 | 0.617 | 0.470 | 0.063 |

  Point defects only: the 0.30 MHz kernel is at the Lorentz threshold (0.293) and below the Gauss threshold (0.344). Gaussian-containing models: 0.30 and 0.34 MHz are below all thresholds (0.36–0.45 MHz), so a partial dip (contrast 0.13–0.62) is still predicted. Only ≈ 0.47 MHz brings every model below 0.10. The certified ≤ 0.27 bound is now stated as valid for the point-defect model only.
  Cross-check: the Lorentz 0.30 MHz point-defect entry (ν-scale 0.983 MHz, contrast 0.091) equals verifier check S11.2.
- `README.md` item 7 rewritten in the same way (the old "It *cannot* show the dip: that kernel alone fills it" is removed).
- `proof.md` §5: "ε_rms ≈ 150–210 µε" replaced. The pure-Gaussian tensor line is a doublet; its outer FWHM is **2.026 σ_ν** (not 2.355 σ_ν). A 1.1 MHz FWHM needs **ε_rms ≈ 170–240 µε** (computed 172–245 µε at 1.1 MHz; 166–237 µε at 1.062 MHz). A note says the Revision-1 value was wrong.
- `verify_all.py`: new checks
  - **S9.5** strain maps: ν_Q = 17.9–25.4 kHz/µε; σ_ν = 2.22–3.15 kHz per µε rms;
  - **S11.6** pure-Gaussian outer FWHM = 2.026 σ_ν (from the S11 Czjzek table and the exact σ_ν = √(5m₂)); 1.1 MHz → 172–245 µε; 1.062 MHz → 166–237 µε;
  - negative control **N9**: "outer FWHM = 2.355 σ_ν (gives 148–210 µε)" must be rejected — it is.
  Checks: 49 → 51; negative controls: 8 → 9.

### Point 3 — table-reproduction script

- `scratch/mix.py` rewritten as a normal module: stdlib only, no `exec`, no other local files. Run alone it prints the 10 kHz mixture contrasts (first §4 table).
- `scratch/needk.py` rewritten: loads `mix.py` by explicit path (`importlib.util.spec_from_file_location` relative to `__file__`), so it runs under `python3 -I -B` from any directory. Same numerics as Revision 1. It prints the old lines and then the markdown table.
- `scratch/combk.py` (new): comb-kernel contrasts for conclusion 1. Same loading method.
- Old exploration scripts (`explore.py`, `lib.py`, `x2fit.py`, …) are kept unchanged and documented as cwd-dependent.

---

## 3. Verification runs

- `OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py > verification_output.txt`, run twice: exit 0 both times, `checks run: 51 ; failed: 0`, outputs byte-identical (SHA-256 `bb6838b39500ad61497c6a7d2c883aa98fec001135045f318b8aeba1d389e326`).
- Original Revision-1 pipeline (`cd scratch && python3 -I -B needk.py`, old exec chain): reran in 657 s; output identical to the old `needk.out`.
- `python3 -I -B scratch/needk.py`, run from the workspace root with the default `python3` (3.14.7): exit 0, 624 s. Run again from `/tmp` with `env -i` and the system `/usr/bin/python3` (3.9): exit 0, 959 s. The two outputs are byte-identical. Their first 8 lines are identical to the Revision-1 `needk.out`. Every §4 threshold is reproduced: 0.293 / 0.344 (5D Cauchy), 0.361 / 0.398 (σ = γ), 0.401 / 0.424 (σ = 4γ), 0.437 / 0.452 MHz (pure Gaussian), Lorentz / Gauss. Saved as `scratch/needk.out`.
- `python3 -I -B scratch/combk.py` from `/tmp`: exit 0 under Python 3.14 (205 s) and Python 3.9 (300 s); outputs byte-identical. Saved as `scratch/combk.out`.
- `python3 -I -B scratch/mix.py` from `/tmp`: exit 0, 68 s. The Hankel route matches the closed-form Cauchy law. 10 kHz Lorentz contrasts: 0.968 (5D Cauchy), 0.981 (σ = γ), 0.986 (pure Gaussian), as in the first §4 table. Saved as `scratch/mix.out`.

---

## 4. Paste-ready revised `### Result` for #15840

```markdown
### Result

**Partial Result (Revision 2)** — theory and re-analysis of published data; no new measurement. Whether the narrow-laser O-center line shows quadrupole substructure is still an experimental question.

**Already in arXiv:2610.11010 (Derevianko) — credited, not claimed:** (D1) the weight formula W_sn = 1/6 + s μ_n/(60M); (D2) the central zero for rotation-invariant EFG laws with a bounded density, D(ν) ∝ |ν−ν₀|⁴; (D3) a finite center needs effectively 1D total EFG statistics or an isomer-shift spread; (D4) for X2, contrast < 10 % at 1.1 MHz needs a ≈ 0.28–0.36 MHz Gaussian or Lorentzian kernel; (D5) extended defects likely explain the missing dip.

**New beyond arXiv:2610.11010:**
1. **Hole theorem without rotation invariance.** For any EFG law with a bounded density on ℝ⁵ and any fixed polarization, the line mass within ±δ of ν₀ is ≤ P_max·(8π²/15)·(δ/κc_min)⁵, with exact c_min = 1/5 − Q_m/(4Q_g) = 0.0575.
2. **Independent tensor EFGs cannot fill the zero.** The bound survives convolution with any independent tensor EFG (uniform, Gaussian, extended-defect), with the point-defect ν₃ alone. So the 1D-EFG route of D3 needs the 5D point-defect component to be absent or not independent.
3. **Exact hole window:** a central zero exists iff |Q_m/Q_g| ∉ [0,1/5] ∪ [4/5,1].
4. **τ-uniformity lemma:** for SO(5)-isotropic laws τ = (1−η²)/(1+η²/3)^{3/2} is uniform on [0,1]; this reproduces 0.26131 ν₃ / 0.64666 ν₃ by a 1D integral.
5. **Exact sum rules:** zero centroid shift; second moment (r²/16 − 7r/100 + 7/200)κ²|U|² for every η.
6. **Certified dip contrast** (interval arithmetic, isotropic 5D Cauchy + Lorentz kernel): ≥ 0.92 at kernel 0.01 ν₃, ≥ 0.62 at 0.05 ν₃, ≤ 0.27 at 0.30 ν₃.
7. **Threshold scan with Gaussian tensor disorder (X2, outer FWHM 1.062 MHz):** point defects only need 0.293 MHz (Lorentz) / 0.344 MHz (Gauss), reproducing D4; Cauchy + Gaussian and pure Gaussian disorder need **0.36–0.45 MHz**. The ≈ 0.30 MHz comb-mode kernel (D-center lines 0.34–0.47 MHz) is near threshold for point defects only, but below every Gaussian-containing threshold: those models still predict a partial dip (contrast 0.13–0.62 at 0.30–0.34 MHz). The narrow-laser (≲ 10 kHz) spectrum is the decisive test: tensor disorder alone predicts contrast ≈ 0.97–0.99 there.
8. **Strain/stress targets:** ν_Q ≈ 18–25 kHz/µε; Gaussian strain 2.2–3.1 kHz rms per µε rms; the pure-Gaussian tensor line has outer FWHM 2.03 σ_ν, so a 1.1 MHz width from Gaussian strain alone needs ≈ 170–240 µε rms; new structure over X2-level disorder appears at ≈ 6–9 MPa along [111] or 14–20 MPa along [100]; exact EFG patterns for [100], [111], [110] stress.

**Verification:** `verify_all.py` (stdlib only, single thread): 51 checks, 0 failures, 9 negative controls rejected; output reproduced byte-for-byte. `scratch/needk.py` (with helper `scratch/mix.py`) reproduces the §4 kernel-threshold table standalone under `python3 -I -B`; `scratch/combk.py` gives the comb-kernel contrasts. Open gaps are listed in proof.md §6.

Contributor (sole): Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver
```

---

## 5. Point-by-point reply

Thank you for the careful review. All three points are addressed in Revision 2.

1. **Credit to arXiv:2610.11010.** We checked the paper's source text. All five results are now credited as items D1–D5 in proof.md (new credit block, and in §§1, 2, 4) and in README.md: the weight formula (D1), the central zero for bounded rotation-invariant EFG laws (D2), the need for 1D total EFG statistics or an isomer-shift spread to fill it (D3), the ≈ 0.28–0.36 MHz kernel bound for X2 (D4), and the extended-defect inference (D5). The sentence claiming we settled an "open point" of that paper is removed. We now claim as new only: the hole bound for any bounded-density law on ℝ⁵ without rotation invariance, with exact c_min = 0.0575 and δ⁵ scaling; its survival under any independent tensor EFG; the exact hole window; the τ-uniformity lemma; the exact η-independent second moment; the certified contrast bounds; the Gaussian-disorder threshold scan; and the uniaxial-stress targets. Our point-defect-only thresholds (0.293 / 0.344 MHz) are stated as a reproduction of D4.

2. **Corrections.** (a) §4 conclusion 1: "in every model" is removed. A new script (`scratch/combk.py`) gives the contrast at 0.30, 0.34 and 0.47 MHz kernels for each model. For point defects only, 0.30 MHz is near the threshold (contrast 0.05–0.22 at 0.30–0.34 MHz). For the Gaussian-containing models, 0.30 and 0.34 MHz are below the 0.36–0.45 MHz thresholds, so a partial dip (contrast 0.13–0.62) is still predicted; only ≈ 0.47 MHz brings all models below 0.10. The certified ≤ 0.27 bound is now restricted to the point-defect model. (b) §5: you are right. The pure-Gaussian tensor line has outer FWHM 2.026 σ_ν, not 2.355 σ_ν. The figure is now ≈ 170–240 µε (172–245 µε at 1.1 MHz; 166–237 µε at 1.062 MHz). `verify_all.py` now checks this (S11.6) and rejects the 2.355 σ_ν version as negative control N9.

3. **Reproduction script.** `scratch/mix.py` is now included and self-contained (stdlib only, no `exec`, no network). `scratch/needk.py` loads it by explicit file path, so `python3 -I -B scratch/needk.py` runs from any directory and reproduces every entry of the §4 kernel-threshold table (0.293, 0.344, 0.361, 0.398, 0.401, 0.424, 0.437, 0.452 MHz). `verify_all.py` now runs 51 checks with 0 failures; two runs give byte-identical output.
