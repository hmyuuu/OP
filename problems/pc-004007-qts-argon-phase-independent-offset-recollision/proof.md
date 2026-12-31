# PC-4007 (PC-004007) — Sequential channels cannot carry the QTS Ar²⁺ offset; most of it is recollision-type

**Status: Partial Result.** This is not a proposed full solution. Section 12 lists the open gaps.

**Sole contributor:** Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

**Card question.** In argon quantum-trajectory-selector (QTS) experiments, an Ar²⁺ yield oscillates at 2ω, and a recollision-excitation model fits it only with an added phase-independent offset. After the infrared-only (NIR-only) Ar²⁺ is removed, which channels make the residual offset? Can their predicted yields explain its size and its wavelength dependence?

---

## 0. Result in short

We test every sequential channel against the published conditions and data. "Sequential" means the XUV makes Ar⁺ (ground or excited) and the NIR then ionizes that ion with no recollision. The tests use exact atomic thresholds, interval-bounded strong-field rates, and digitized data with stated error bars. `verify_all.py` checks every claim marked **[Cn]**, with exact rational or outward-rounded interval arithmetic.

1. **The XUV-made ground-state Ar⁺ is excluded** at every measured point. Its NIR ionization probability is ≤ 6.0×10⁻¹⁴ up to 41 TW/cm² **[C5]**.
2. **At 2.4 µm, no detected harmonic reaches any excited Ar⁺ state.** The lowest such state is the 3s hole at 29.239 eV, which needs harmonic q ≥ 58. The highest detected harmonic is H56 at 28.93 eV **[C1, C2]**.
3. **At 2.4 µm, at least 73 % of the offset depends on polarization** (PRL Fig. 5; CP/LP-offset ≤ 0.269) **[C8]**. A sequential channel that is CP-sensitive needs a doorway that NIR in LP ionizes but NIR in CP does not. Every such doorway needs photons ≥ 29.24 eV, and none are detected. So at least 73 % of the "20 %" offset at 2.4 µm is not sequential under the measured spectrum. It is recollision-type.
4. **At 1.77 µm, the only reachable excited ion, Ar⁺(3s3p⁶ ²S), is a dark doorway.** H43 and H45 reach it. Its one-electron NIR ionization needs at least 15.887 eV, because the 3p⁴(¹D) core is the lowest reachable final state. With a very generous 3s cross section (10 Mb), this channel gives ≤ 14 % of the offset at 24 TW/cm² **[C1, C5, C6]**.
5. **At 1.77 µm, bright doorways (Ar⁺ 3p⁴nl, E ≥ 16.41 eV) and XUV-only double photoionization need photons ≥ 32.17 eV and ≥ 43.39 eV.** These photons are not in the measured spectrum. To explain the offset they need hidden flux. The hidden flux must be ≥ 3.2× the worst-case geometric extrapolation of the measured cutoff (≈15× at central values) **[C7]**.
6. **At 1.77 µm, the offset tracks recollision.** From 13.5 to 34 TW/cm² the offset grows ≥ 6.4×. Its ratio to the 2ω modulation stays in a narrow band (central values 0.36–0.49) **[C13]**. Any channel with a fixed, saturated, or XUV-only yield per ion carries ≤ 47 % of the offset at 34 TW/cm² **[C9]**. Doorways that live ≥ 1 ps carry ≤ 66 % (conservative) or ≤ 34 % (nominal) of the 31 TW/cm² offset **[C12]**.
7. **The wavelength dependence does not follow the high-energy XUV content.** The APT content near 29 eV is ≥ 36× larger at 1.77 µm than at 2.4 µm. The offset fraction changes by ≤ 5.2× **[C11]**.
8. **New candidate for the recollision-type offset: a launch-profile mismatch.** The published convolution model uses the APT measured by RABBITT in **xenon**. Xe is ionized by every harmonic. In argon, only harmonics above 15.76 eV ionize without field help. The launch-rate profile r(θ) gives a hard lower bound on the offset fraction of any convolution model, min Y/max Y ≥ min r/max r **[C10]**. For the full Xe-measured comb this ratio is ≤ 0.0025 (1.77 µm) and ≤ 3.7×10⁻⁵ (2.4 µm). For the argon-ionizing part (H ≥ 23 at 1.77 µm; H ≥ 32 at 2.4 µm) it is ≥ 0.156 and ≥ 0.361. These values are the same order as the measured offset fractions. So the choice of launch profile alone moves the model's dc level by an amount comparable to the "offset". Neither limit reproduces both wavelengths. A full Ar-specific launch calculation is still open.

**Answer to the card, as far as this partial result goes.** Sequential ionization through excited Ar⁺ states cannot account for the offset under the measured conditions. At 2.4 µm it is excluded outright; the only escape is undetected XUV flux at ≥ H58. At 1.77 µm it is limited to a minority share: the dark 3s-hole channel gives ≤ 14 %, and bright doorways need ≥ 3–15× hidden flux. The offset tracks the recollision amplitude, and at 2.4 µm it is mostly CP-sensitive. So the main channel is recollision-type, not sequential. The roadmap's "sequential" attribution is not supported by the data it rests on. The most concrete recollision-type candidate is the difference between the Xe-measured APT and the argon launch profile [C10]. Its size is right, but its wavelength ordering is not settled.

---

## 1. Sources and what each provides

| Ref | Source | Used for |
|---|---|---|
| R1 | P. Agostini & L. F. DiMauro, §37 of *Roadmap on Attosecond Science*, arXiv:2604.15085 (2026) | statement of the problem ("20 % dc-component ... independent of the initial phase but wavelength dependent ... attributed to a sequential process") |
| R2 | Piper *et al.*, Phys. Rev. Lett. **134**, 073201 (2025), accepted manuscript (CHORUS) | 2.4 µm conditions (13–14 TW/cm², U_p = 7 eV), Fig. 3 (offset), Fig. 5 (LP vs near-CP, ε ≈ 0.93) |
| R3 | Q. Liu, PhD dissertation, The Ohio State University (2023), OhioLINK osu1700143203269989 | 1.77 µm spectra (Fig. 3.5), RABBITT in Xe (Fig. 3.7), ion yields (Fig. 4.4), intensity scan (Fig. 4.6), large-delay scan (Fig. 4.10), polarization (Fig. 4.11), 2.4 µm spectrum and RABBITT (Figs. 5.17, 5.18), Table 5.1 |
| R4 | L. F. DiMauro, BNL 2024 slides (indico.bnl.gov event 22919) | "MIR alone < 5 % dc", "MIR alone goes to zero for CP", "2ω modulation decreases by factor of 8 for CP" |
| R5 | NIST Atomic Spectra Database, Ar I, Ar II, Ar III levels | all thresholds |
| R6 | CODATA 2018 / exact SI constants | h, c, e, E_h, a.u. of field and time, ε₀ |

The PRL supplement (section S7, "the dc-offset in Fig. 5 requires further investigation") returned HTTP 401. We did not read it.

### 1.1 Digitized inputs and their error bars

All figure values were read from rendered pages at 200–400 dpi. Each value enters the verifier as a rational interval.

* **Harmonic photon numbers S_q**, 1.77 µm (R3 Fig. 3.5) and 2.4 µm (R3 Fig. 5.17). Each value carries a ×/÷1.3 factor. Non-detected 2.4 µm orders H58–H62 are taken as ≤ 1×10⁻⁶ each; the smallest detected value is 3.6×10⁻⁶.
* **Fig. 4.6** (1.77 µm), at each intensity: NIR-only level, QTS minimum, QTS maximum. The absolute error is 0.05 + 4 % of the value.
* **Fig. 4.4** (1.77 µm, 24 TW/cm²):
  * Ar²⁺(XUV+NIR) ∈ [0.13, 0.21]
  * Ar²⁺(NIR) ∈ [0.002, 0.003]
  * Ar⁺ ∈ [350, 800]. The lower end is ³⁶Ar×300; the upper end is ⁴⁰Ar, which is saturated.
* **PRL Fig. 5** (2.4 µm, 14 TW/cm²):
  * LP minimum ∈ [0.15, 0.25]
  * LP NIR-only ∈ [0, 0.02]
  * CP level ∈ [0.01, 0.035]
* **PRL Fig. 3 / R3 Fig. 5.26** (2.4 µm, 13 TW/cm²): offset/peak ∈ [0.14, 0.20].
* **Fig. 4.10** (1.77 µm, 31 TW/cm², units 10⁴):
  * mean of the two points at +26…+28 cycles ∈ [0.95, 1.06]
  * mean of the seven points at −18…−9 cycles ∈ [0.64, 0.74]
  * NIR-only line ∈ [0.84, 0.90]
  * largest point ≥ 3.20
* **Fig. 4.11** (1.77 µm, ≈25 TW/cm²): LP minimum ∈ [0.94, 1.06]; CP level ∈ [1.01, 1.13].
* **Harmonic amplitudes and phases** (R3 Fig. 3.7c at 1.77 µm; √S_q and RABBITT phases from Fig. 5.18b at 2.4 µm). C10 uses the central values. The verifier also runs a labelled, non-certified Monte-Carlo sensitivity test (Sec. 10.3).

---

## 2. Thresholds [C1] and harmonic gating [C2]

All energies are exact NIST rationals in eV. IP(Ar) = 15.7596119 and IP(Ar⁺) = 27.62967.

| Process | Threshold (eV) | Formula |
|---|---|---|
| Ar → Ar⁺(3s3p⁶ ²S) + e (3s hole) | **29.2393645** | 15.7596119 + 13.4797526 |
| Ar → Ar⁺(3p⁴(³P)3d ⁴D₇/₂) + e (lowest "bright" Ar⁺*) | **32.16611376** | 15.7596119 + 16.40650186 |
| Ar → Ar²⁺(3p⁴ ³P₂) + 2e (double photoionization) | **43.3892819** | 15.7596119 + 27.62967 |

**No Ar II level lies between 13.4798 and 16.4065 eV.** The NIST list below 16.5 eV is: 0, 0.1775, 13.4798, then 16.4065 and above. So the 3s hole is the only excited ion reachable below 32.17 eV.

**Dark-doorway final-state shift.** Ar⁺(3s3p⁶ ²S) has even parity. One-electron ionization from it reaches the following Ar²⁺ states:

* **3s3p⁵ ³P** (removal of a 3p electron), Ip = 27.62967 + 14.109466 − 13.4797526 = 28.2593834 eV.
* **3p⁴ ¹D**, through the configuration-interaction admixture 3s²3p⁴(¹D)3d ²S, Ip = 27.62967 + 1.737019 − 13.4797526 = **15.8869364 eV**.
* **3p⁴ ¹S**, through 3p⁴(¹S)ns ²S, Ip = 18.2743374 eV.
* **3p⁴ ³P**: not reachable. A ³P core cannot couple with one d or s electron to give ²S. A ³P core with a p electron gives odd parity.

So the smallest one-electron Ip of the 2S doorway is 15.8869364 eV. The verifier checks this minimum.

**Harmonic gating [C2].** Photon energy is ħω = hc/λ, with hc exact. The checks cover λ ∈ {1760, 1780} nm (odd orders) and λ ∈ {2380, 2420} nm (even orders, 2ω–4ω generation).

| | 3s hole | bright Ar⁺* | Ar²⁺ (DPI) | highest detected |
|---|---|---|---|---|
| 1.77 µm (odd q) | q ≥ 43 | q ≥ 47 | q ≥ 63 | H45 = 31.52 eV |
| 2.4 µm (even q) | q ≥ 58 | q ≥ 62 (2.38 µm) / 64 (2.42 µm) | q ≥ 84 / 86 | H56 = 28.93 eV |

At 1.77 µm, H41 = 28.72 eV lies below the 3s threshold and H43 lies above it. At 2.4 µm the detected spectrum does not reach any excited Ar⁺ state.

---

## 3. Laser parameters and energy budget [C3]

Peak field: F = √(I/I_au), with I_au = ε₀cE_au²/2 = 3.50944552×10¹⁶ W/cm². Ponderomotive energy: U_p = F²/(4ω²) E_h.

* **2.4 µm, 13 TW/cm²:** U_p ∈ [6.99, 6.99] eV. The PRL states U_p = 7 eV. 3.17U_p ∈ [22.16, 22.23] eV. This is below IP(Ar⁺) = 27.63 eV, as the PRL also says. It is above every bright excitation energy (≥ 16.41 eV), so recollision excitation (RESI) is open.
* **1.77 µm:** U_p = 9.07 eV at 31 TW/cm² and 9.95 eV at 34 TW/cm². At 13.5 TW/cm², 3.17U_p ≤ 12.56 eV. This is below the 13.48 eV 3s-hole excitation.
* **Classical return energy.** The verifier checks it directly. It uses the launch phase φ₀ = 0.3155 rad after the field crest. It encloses the return phase in [4.392, 4.393] rad by a certified sign change of x(φ) = cos φ − cos φ₀ + (φ − φ₀) sin φ₀. It then shows KE_ret/U_p = 2(sin φ − sin φ₀)² ≥ 3.1722. The upper value 3.1731 is the textbook value. It is used with a wide margin: the check uses 3.18.

---

## 4. Second-step ionization of Ar⁺ by the NIR [C4, C5]

### 4.1 Over-the-barrier map [C4]

An Ar⁺ level with excitation energy E is ionized over the barrier (OBI) when F ≥ F_BSI = (IP(Ar⁺) − E)²/(4Z), with Z = 2 (atomic units). For circular polarization (CP) at the same intensity, |E| = F_LP/√2.

* **LP:** every Ar⁺ level with E ≥ 16.952 eV is OBI at every measured LP point. The lowest is 2.4 µm, 13 TW/cm². So every bright doorway except the 16.41–16.95 eV group is ionized at once in LP. That group has Ip* ≤ 11.2 eV and also tunnels fast.
* **CP, 2.4 µm, 14 TW/cm²:** the OBI cut is E ≥ 18.483 eV. Seven bright terms (16.41–18.43 eV) lie below it.
* **CP, 1.77 µm, 25 TW/cm²:** the cut is 17.056 eV.
* **No measured field makes the 2S doorway (Ip ≥ 15.887 eV) or ground Ar⁺ (27.63 eV) OBI.** The largest field is 0.0342 a.u. at 41 TW/cm².

### 4.2 Tunnelling upper bounds [C5]

Rate model: ADK static rate with the PPT (Keldysh) exponent:

W(F) = B · |C_{n*}|² G_lm Ip (2κ³/F)^{2n*−1} exp[−(2κ³/3F) g(γ)] · √(3F/πκ³) (the last factor applies to LP only)

The terms are:

* κ = √(2Ip), n* = Z/κ, γ = ωκ/F
* |C_{n*}|² = 2^{2n*}/(n*Γ(2n*))
* g(γ) = (3/2γ)[(1 + 1/2γ²) asinh γ − √(1+γ²)/2γ]
* G_lm ≤ 5, which covers l ≤ 2
* B = 10, a safety factor for PPT prefactors

The bound on the total probability is P ≤ W(F_peak) · T, with T = 200 fs. This is more than 3× the NIR FWHM, and it applies the peak field for the whole time.

**Monotonicity check.** P ≤ W(F_peak)·T is valid only if W rises with F on (0, F_peak]. From the exponent, d ln W/dF = [(κ²/ω) u(γ) − (2n* − 1)]/F (plus 1/(2F) for LP). Here u(γ) = γ⁻²∫₀^γ 2t²/√(1+t²) dt = ∫₀¹ 2γx²/√(1+γ²x²) dx. This rises with γ, and γ ≥ γ_peak for F ≤ F_peak. So (κ²/ω) u(γ_peak) > 2n* − 1 is a sufficient condition. The verifier checks it for every case.

Γ(2n*) is bounded below by Γ(x) ≥ 0.8856 on [1, ∞) after downward recursion. Every exp, log, asinh and √ is evaluated as a certified interval.

**Bounds:**

* **Ground Ar⁺:** P ≤ 6.04×10⁻¹⁴ at every LP point (1.77 µm up to 41 TW/cm²; 2.4 µm up to 36 TW/cm²).
* **2S doorway** (Ip = 15.887 eV, Z = 2):
  * P ≤ 2.26×10⁻³ (1.77 µm, 24 TW/cm², LP)
  * P ≤ 1.61×10⁻⁶ (13.5 TW/cm²)
  * P ≤ 3.77×10⁻⁷ (2.4 µm, 14 TW/cm², LP)
  * P ≤ 4.64×10⁻⁶ (1.77 µm, 25 TW/cm², CP)
  * P ≤ 2.1×10⁻¹¹ (2.4 µm, 14 TW/cm², CP)
  * P ≤ 9.7×10⁻² at 34 TW/cm². This is reported only; it is not used to exclude anything.

The exclusion of ground-state Ar⁺ is robust. Its exponent is ≈ 87–100 at the 2.4 µm conditions, so no plausible prefactor error matters.

---

## 5. The 3s-hole (dark) doorway at 1.77 µm [C6]

Assume that all Ar⁺ is made by H23 and higher, and that σ_Ar(15.8–17.6 eV) ≥ 25 Mb. Then the 3s-hole population per Ar⁺ is:

n_3s ≤ [(S₃₉ + S₄₁ + S₄₃ + S₄₅)/S₂₃] · σ_3s/σ_Ar

H39 and H41 are included on purpose. They can reach the 3s3p⁶np autoionizing resonances (5p ≈ 27.98 eV, 6p ≈ 28.50 eV, 7p ≈ 28.75 eV). If the NIR strips the np electron before autoionization, these resonances also leave a 3s hole. We take **σ_3s ≤ 10 Mb**, averaged over a harmonic. This is ≥ 5× any plausible value, even with a resonant 7p line. The result is n_3s ≤ 4.0×10⁻³ per Ar⁺.

The offset per Ar⁺ at 24 TW/cm² is R_off ≥ φ·[Ar²⁺(XUV+NIR) − Ar²⁺(NIR)]/Ar⁺ ≥ 6.47×10⁻⁵. Here φ = (min − NIR)/(max − NIR) ∈ [0.408, 0.591] comes from Fig. 4.6. This lower bound also holds if the Fig. 4.4 value is a delay average and not the QTS maximum.

So R_3s ≤ n_3s · P_2S(24 TW) ≤ 9.1×10⁻⁶. **The share is ≤ 14 %.** With σ_3s ≤ 1.5 Mb it is ≤ 2 %.

At 2.4 µm the 3s hole is not populated by any detected harmonic [C2].

**Limit of this test.** At 31–34 TW/cm² the generous tunnelling bound reaches 0.1, so this test alone does not exclude the 2S doorway there. The persistence test [C12] and the scaling test [C9, C13] cover that range in a weaker way.

---

## 6. Bright doorways and XUV-only double ionization at 1.77 µm [C7]

**Bright doorways.** At every LP point, a bright Ar⁺* made by the XUV is ionized by the NIR with probability close to 1 [C4]. Its Ar²⁺ yield per Ar⁺ is about Φ_high σ_sat/(Φ_ion σ_Ar), with Φ_ion ≥ S₂₃. For this to equal R_off, the flux above 32.17 eV must satisfy:

Φ_high/S₂₃ ≥ R_off σ_Ar/σ_sat ≥ 4.04×10⁻⁴

This uses σ_sat ≤ 4 Mb, which is generous for 3p⁴nl satellites at 32–43 eV.

**XUV-only double photoionization** (σ_DPI ≤ 2 Mb) needs Φ(≥ 43.39 eV)/S₂₃ ≥ 8.09×10⁻⁴.

**Measured spectrum.** H45 (31.52 eV) is the last detected harmonic, and H47 (32.93 eV) is not detected. The worst per-order decay ratio of the cutoff is S₄₃/S₄₁ ≤ 0.426, with both values at the edges of their ×/÷1.3 error bars. A geometric tail from H45 gives Φ(≥ H47)/S₂₃ ≤ 1.25×10⁻⁴. **So the required flux is ≥ 3.2× the extrapolated tail.** At central values it is ≈ 15×.

**Status: conditional exclusion.** The measured spectrum is the flux after the In filter and the SiC/Mg mirror, and it ends at about 33 eV. A hidden window above 33 eV, from the In transmission or the multilayer second order, cannot be excluded from the published data. We could not reach the Henke and NIST FFAST servers for In transmission above 33 eV (HTTP 522 and 500).

Two independent tests limit bright doorways in any case:

* **CP test.** Saturated doorways give equal yields for LP and CP. At 2.4 µm they carry ≤ 27 % [C8].
* **Intensity scaling.** A saturated doorway has a yield per ion that does not depend on the NIR. At 1.77 µm and 34 TW/cm² it carries ≤ 47 % [C9].

---

## 7. Polarization at 2.4 µm [C8]

PRL Fig. 5 (14 TW/cm², ε ≈ 0.93) gives CP level/(LP minimum − LP NIR-only) ≤ 0.269. Every NIR-independent or saturated channel gives the same yield in LP and CP. This covers XUV-only double photoionization and doorways that are OBI in both polarizations. Such channels therefore carry **≤ 26.9 %** of the 2.4 µm offset.

A sequential channel can be CP-sensitive only if the doorway is ionized in LP but not in CP. Two kinds of doorway qualify:

* bright terms below the CP OBI cut (16.41–18.48 eV), which need q ≥ 62
* the dark 2S doorway, which needs q ≥ 58, and whose CP probability is ≤ 2×10⁻¹¹ anyway

No harmonic above q = 56 is detected. So under the measured spectrum, **≥ 73 % of the 2.4 µm offset is not sequential.** It disappears with CP, which is the signature of recollision. The PRL text says the same: "suggesting both are the result of recollision".

---

## 8. Intensity scaling at 1.77 µm [C9, C13] and the Fig. 4.11 tension

**[C13]** Fig. 4.6 has seven intensities from 13.5 to 34 TW/cm². Over that range the offset O = min − NIR grows by **≥ 6.42×**. The fraction φ = O/(max − NIR) stays in [0.271, 0.731] (spread ≤ 2.7×). The central values are 0.48, 0.47, 0.44, 0.49, 0.36, 0.36, 0.39. The offset tracks the recollision modulation in a ratio that is almost constant.

**[C9]** A channel with a yield per Ar⁺ that is fixed (saturated doorway or XUV-only process) scales at most like N⁺. From Fig. 4.4, N⁺(34 TW)/N⁺(13.5 TW) ≤ N⁺(34 TW)/N⁺(XUV only) ≈ 2; we use 3. So such channels carry **≤ 46.7 %** of the 34 TW/cm² offset.

**Tension with Fig. 4.11.** The thesis reports that at ≈ 25 TW/cm² the delay-independent offset is "similar for linear and near-circular polarization". Read directly, the CP/LP-offset ratio is in [0.95, 1.20]. But a CP-insensitive sequential channel is a saturated one. By the same scaling argument it can be at most 1.6·O(13.5)/O(24) ≤ 0.497 of the 24 TW/cm² offset. CP-insensitive and intensity-dependent tunnelling of a doorway is not possible: the CP rate at F/√2 is many orders of magnitude below the LP rate [C5]. Two other facts disagree with Fig. 4.11: the BNL slide says "MIR alone goes to zero for CP", and the 2.4 µm data show the offset extinguished. We think the most likely cause is a normalization of each trace in Fig. 4.11: both traces have their minimum at ≈ 1.0, and the units differ from Fig. 4.6. We flag this as an **unresolved tension**, not as a result.

---

## 9. Persistence of long-lived doorways [C12]

Take a doorway made by the XUV alone with lifetime ≥ 1 ps. Examples are the 3s hole (radiative lifetime ≈ ns) and every 3p⁴nl level. When the XUV comes first, the doorway sees the whole NIR pulse, not half of it. So its contribution at large XUV-first delay is **at least** its contribution at overlap.

Fig. 4.10 (1.77 µm, 31 TW/cm², coarse scan) bounds it. The offset at overlap is ≥ 0.279 × (3.20 − 0.90) = 0.641 (figure units). The long-lived share is then:

* **XUV first = positive delay** (thesis text; the energetic photoelectron tail at positive delay also points this way). The share is ≤ (1.06 − 0.64)/0.641 = **0.655** when the baseline is the scan's own negative-delay points, and ≤ **0.343** when the baseline is the NIR-only line.
* **XUV first = negative delay** (the axis label t_XUV − t_NIR). The share is ≤ **0.156**.

The excess that slowly decays at +13…+25 cycles, which the thesis assigns to XUV-excited states, cannot come from a doorway that lives longer than the NIR pulse. Such a doorway would not decay with delay. Either the excess comes from the NIR pedestal, or the doorway has a ≈ 50 fs lifetime. Neutral Ar* Rydberg doorways also do not persist: when the XUV comes first, the NIR leading edge releases them by OBI at ≈ 10⁹–10¹⁰ W/cm², where recollision energies are negligible.

---

## 10. Recollision-type origin: the launch-profile floor [C10]

### 10.1 A model-independent inequality

In the published model [R2, R3], the oscillating Ar²⁺ yield is Y(τ) = Y_NIR + ∫ r(θ − τ) σ(θ) dθ. Here r is the XUV launch-rate profile, which is the APT intensity envelope, and σ(θ) ≥ 0 is the excitation cross section for an electron launched at phase θ. For every τ:

r_min ∫σ ≤ Y(τ) − Y_NIR ≤ r_max ∫σ, so min_τ(Y − Y_NIR)/max_τ(Y − Y_NIR) ≥ r_min/r_max.

So the **launch profile alone sets a lower bound on the phase-independent fraction**, whatever σ is.

### 10.2 Certified values

r(θ) = |Σ_q a_q exp(i(m_q θ + φ_q))|², with m_q = (q − q₀)/2 and θ over one comb period (half an NIR cycle). The verifier evaluates r on 361 grid points with interval arithmetic. The error between grid points is bounded by |r''| ≤ M = Σ_ij a_i a_j (m_i − m_j)², which gives error ≤ M h²/8.

| APT | min r / max r |
|---|---|
| 1.77 µm, full Xe-measured comb (H19–H41) | **≤ 0.00254** |
| 1.77 µm, argon-ionizing part (H23–H41) | **≥ 0.156** |
| 2.4 µm, full comb (H26–H38) | **≤ 3.72×10⁻⁵** |
| 2.4 µm, H ≥ 32 | **≥ 0.361** |
| 2.4 µm, H ≥ 30 (H30 is 0.26 eV below the Ar IP) | **≤ 1.98×10⁻⁵** |

The thesis states that RABBITT used **xenon** as the detection gas (Fig. 3.7 caption) and that this envelope was used in the convolution (§4.4.2). In Xe (IP 12.13 eV) every harmonic ionizes. So the published model has no floor of its own (≤ 0.25 %) and must add the dc term by hand. The argon launch profile is different. H19 (13.31 eV) and H21 (14.71 eV) at 1.77 µm are 2.4 and 1.0 eV below the Ar IP. Their launch needs field help, which gates it by the NIR phase (cf. Johnsson *et al.*, PRL 95, 013001 (2005)), or delays it through Rydberg population. If argon ionization comes mainly from above-threshold harmonics, the convolution model has a built-in phase-independent fraction ≥ 0.156 at 1.77 µm. That is **the same order as the measured 0.27–0.73.** The fraction is also independent of intensity, which matches [C13]. And it disappears with CP, because it is still recollision.

### 10.3 Sensitivity and limits (not certified)

The verifier also runs a Monte Carlo with 200 samples. Each amplitude is multiplied by e^{U(−0.3,0.3)} and each phase is shifted by U(−0.6, 0.6) rad. The ratio min r/max r (5th percentile / median / 95th percentile) is:

* 1.77 µm, H ≥ 23: 0.053 / 0.13 / 0.25
* 1.77 µm, full comb: 4×10⁻⁵ / 0.005 / 0.05
* 2.4 µm, H ≥ 32: 0.23 / 0.38 / 0.53
* 2.4 µm, H ≥ 30: 1×10⁻⁴ / 0.007 / 0.06

So the gap between the Xe comb and the Ar-ionizing comb (≈ 25–50×) survives the digitization errors.

**This mechanism is not yet a solution:**

1. The two limits (full comb vs above-threshold only) bracket the truth. The real launch profile needs an SFA or TDSE calculation for argon with sub-threshold harmonics.
2. The above-threshold limit **over-predicts** at 2.4 µm (≥ 0.36 vs 0.14–0.20 measured) and **under-predicts** at 1.77 µm (≥ 0.156, median ≈ 0.13, vs ≈ 0.36–0.49). H30 at 2.4 µm is only 0.26 eV below threshold and is likely field-ionized at most phases. Counting it removes the floor. So the right value at 2.4 µm lies between ≈ 0 and 0.36, which is consistent with 0.14–0.20 but not a prediction of it.
3. The negative controls N7 and N9 show that the floor depends on how the sub-threshold harmonics H21 and H30 are treated. This is the key physics question left open.

Other recollision-type dc mechanisms exist, and we do not quantify them: initial-momentum spread, multiple returns, and recollision with an energy deficit (sub-threshold launch). They give the same signatures (CP-sensitive, tracks the RESI amplitude).

---

## 11. Wavelength dependence [C11]

The relative content of the APT near the 3s threshold is S₄₁/S₂₃ at 1.77 µm and S₅₆/S₃₂ at 2.4 µm (28.7 and 28.9 eV). Above the threshold it is (S₄₃ + S₄₅)/S₂₃ against ≤ 3×10⁻⁶/S₃₂ for the non-detected H58–H62. Both comparisons give a ratio **≥ 36.3** between 1.77 µm and 2.4 µm. The offset fractions are [0.271, 0.731] at 1.77 µm and [0.14, 0.20] at 2.4 µm, a ratio ≤ 5.22.

Suppose both offsets came from high-energy leakage. Then the recollision peak per Ar⁺ at 1.77 µm would need to be ≥ 6.9× the peak at 2.4 µm, for no reason given by the data. The wavelength dependence ("larger offset at 1.77 µm") is therefore far weaker than the leakage hypothesis predicts. It is consistent with the launch-profile and recollision picture of Sec. 10.

---

## 12. Open gaps and external dependencies (honest list)

1. **Digitized data.** All experimental numbers come from published figures and carry our own error bars. Raw data were not available.
2. **Tunnelling rates** use the ADK/PPT model with a safety factor of 10 and T = 200 fs at peak field. These are model bounds, not theorems. The exclusion of ground-state Ar⁺ does not depend on this (exponent ≈ 90). The 2S-doorway bound at 24 TW/cm² does depend on it.
3. **Cross-section envelopes** come from the literature and are generous: σ_Ar ≥ 25 Mb, σ_3s ≤ 10 Mb, σ_sat ≤ 4 Mb, σ_DPI ≤ 2 Mb. We did not compute them.
4. **Hidden XUV flux above 33 eV** (In window, mirror second order) is not excluded. C7 is conditional on the geometric extrapolation of the cutoff. Measuring the spectrum above 33 eV would close this gap.
5. **Fig. 4.11 tension** (CP ≈ LP offset at 1.77 µm) is unresolved. Our reading of it as a per-trace normalization artifact is a hypothesis.
6. **Fig. 4.10 delay sign** is ambiguous between the text and the axis label. C12 gives both bounds.
7. **The PRL supplement section S7** (on the dc offset) was not accessible (HTTP 401).
8. **The launch-profile floor (C10)** is certified only inside the convolution model and for the two limiting launch profiles. The real argon launch profile, with sub-threshold harmonics in a strong field, has not been computed. Neither limit reproduces both wavelengths.
9. **No TDSE or SFA calculation** of the full two-electron process was made.
10. **At 31–34 TW/cm²** (1.77 µm) the 2S doorway is limited only by C9, C12 and C13, not by C6.

## 13. Experimental tests that would decide the remaining questions

* Measure the XUV spectrum at the target above 33 eV (Al or Sn filter, or a grating). This closes gap 4.
* Repeat the 1.77 µm LP/CP comparison with absolute normalization. This resolves gap 5.
* Measure RABBITT in **argon** and use the argon-ionizing comb in the convolution. Alternatively, remove H19–H21 (1.77 µm) or attenuate H30 (2.4 µm) with filters or a change of generating gas, then measure the change in the offset fraction. The launch-profile picture predicts that the offset fraction moves. A sequential origin predicts that it does not.
* Run a finely sampled large-delay scan at 2.4 µm to test for long-lived doorways directly.

## 14. Reproduction

```
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py
```

The verifier uses only the Python standard library (`fractions`; the Monte-Carlo info block also uses `random`, `math` and `cmath`). It needs no network and runs on one thread in about 20 s. It prints 13 claims, a non-certified sensitivity block, and 11 negative controls. Each control changes one input or one physics assumption and must make its target claim fail:

* N1: wrong 3s-hole energy
* N2: wrong driver wavelength
* N3: no CP factor 1/√2
* N4: Z = 1 barrier
* N5: no final-state shift
* N6: CP equal to LP at 2.4 µm
* N7: H21 counted as ionizing
* N8: N⁺ grows 10×
* N9: H30 counted as ionizing
* N10: long-delay yield equal to the overlap minimum
* N11: an offset that does not depend on the NIR

The exact stdout is in `verification_output.txt`.
