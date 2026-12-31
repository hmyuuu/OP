# PC-4007 (PC-004007) — The QTS Ar²⁺ offset: recollision-type at 2.4 µm, polarization-independent at 1.77 µm

**Status: Partial Result.** This is not a proposed full solution. Section 12 lists the open gaps.

**Revision.** This version answers the review of Issue #15889. It withdraws the recollision claim for 1.77 µm. It adds infrared-assisted XUV ionization and XUV–XUV ionization. It corrects the comparison of the launch-profile floor with the data.

**Sole contributor:** Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

**Card question.** In argon quantum-trajectory-selector (QTS) experiments, an Ar²⁺ yield oscillates at 2ω, and a recollision-excitation model fits it only with an added phase-independent offset. After the infrared-only (NIR-only) Ar²⁺ is removed, which channels make the residual offset? Can their predicted yields explain its size and its wavelength dependence?

---

## 0. Result in short

We test the possible channels against the published conditions and data. "Sequential" means the XUV makes Ar⁺ (ground or excited) and a later step without recollision ionizes that ion. "IR-assisted" means the XUV photon and NIR photons act together in the first step. The tests use exact atomic thresholds, interval-bounded rates, and digitized data with stated error bars. `verify_all.py` checks every claim marked **[Cn]**.

**The two wavelengths behave differently, so they get different conclusions.**

*2.4 µm*

1. **At least 73 % of the offset depends on polarization** (PRL Fig. 5; CP/LP-offset ≤ 0.269) **[C8]**. The PRL reads this as recollision. We agree. Every channel that gives equal yields in LP and CP carries ≤ 26.9 %.
2. **Without NIR photons, no detected harmonic reaches an excited Ar⁺ state.** The 3s hole (29.239 eV) needs H58. The highest detected harmonic is H56 (28.93 eV) **[C1, C2]**. With NIR photons, H56 needs 1 photon to reach the 3s hole and 7 to reach a bright state **[C15]**. In the over-the-barrier model this assisted channel is not weaker in CP (CP/LP ≥ 1.10), so it falls under the 26.9 % limit **[C16]**. A multiphoton channel below the barrier can be CP-sensitive. We do not exclude it.

*1.77 µm*

3. **The two-color background does not depend on polarization.** Thesis Fig. 4.11 and the BNL slide agree on this. The CP background is 0.89–1.13 of the LP minimum, while the 2ω modulation falls by 7–8× **[C14]**. So this background is **not** mainly recollision. The recollision share is ≤ 15 % if the other channels are not stronger in CP, and ≤ 27 % if they are up to 1.13× stronger. **We withdraw the earlier claim that the 1.77 µm offset is recollision-type.**
4. **IR-assisted XUV production of bright Ar⁺\* is not excluded.** H45 plus one NIR photon has 32.222 eV, which is above the 32.166 eV threshold. H45 alone gives ≤ 42 % of the 24 TW/cm² offset with a 4 Mb cross section. But H43 + H45 already carry more flux than that cross section requires. With all harmonics that can escape over the field-lowered barrier (H ≥ 35), an effective cross section of ≥ 0.094 Mb is enough (0.46 Mb at central values) **[C15]**. The channel is also nearly polarization-independent in the over-the-barrier model (CP/LP 0.96–1.12) **[C16]**.
5. **XUV–XUV ionization of ground-state Ar⁺ is open.** H41, H43 and H45 exceed 27.63 eV. It is polarization-independent. Its yield does not depend on the NIR, so it carries ≤ 31 % of the offset at 24 TW/cm² and ≤ 16 % at 34 TW/cm² **[C17]**. It can contribute. It cannot be the whole offset.
6. **NIR tunnelling from XUV-made ground-state Ar⁺ is excluded** at both wavelengths: P ≤ 6.0×10⁻¹⁴ up to 41 TW/cm² **[C5]**.
7. **The dark 3s-hole doorway is a minority channel at 24 TW/cm².** It gives ≤ 14 % from H39–H45. With IR-assisted creation from H ≥ 31 it gives ≤ 35 % at 10 Mb, or ≤ 7 % at 2 Mb, which is twice the largest measured 3s cross section **[C6]**.
8. **The offset grows ≥ 6.4× from 13.5 to 34 TW/cm²** and keeps a similar ratio to the 2ω modulation **[C13]**. Channels with a fixed yield per ion carry ≤ 47 % at 34 TW/cm² **[C9]**. This scaling does not show recollision. It shows that part of the background is both polarization-independent and NIR-dependent. No channel that we evaluate gives all of it.

*Launch-profile floor*

9. **No tested launch-profile limit matches the data [C10, C18].** At 2.4 µm the H ≥ 32 floor is ≥ 0.361. This is above the measured 0.14–0.20, so the data rule that limit out. At 1.77 µm the H ≥ 23 floor is 0.156. This is less than half of the central offsets (0.36–0.49). The full Xe-measured comb gives ≤ 3.7×10⁻⁵ and ≤ 0.0025, which is far too low. The result that remains is narrow: the floor depends strongly on which harmonics launch electrons.

**Answer to the card, as far as this partial result goes.** One common origin does not fit both wavelengths. At 2.4 µm the offset is mostly recollision-type. At 1.77 µm it is mostly not recollision. There the roadmap's "sequential" label is compatible with the data. The open candidates are IR-assisted XUV production of excited Ar⁺, with smaller parts from XUV–XUV ionization and the 3s hole. We do not identify the channel.

---

## 1. Sources and what each provides

| Ref | Source | Used for |
|---|---|---|
| R1 | P. Agostini & L. F. DiMauro, §37 of *Roadmap on Attosecond Science*, arXiv:2604.15085 (2026) | statement of the problem ("20 % dc-component ... independent of the initial phase but wavelength dependent ... attributed to a sequential process") |
| R2 | Piper *et al.*, Phys. Rev. Lett. **134**, 073201 (2025), accepted manuscript (CHORUS) | 2.4 µm conditions (13–14 TW/cm², U_p = 7 eV), Fig. 3 (offset), Fig. 5 (LP vs near-CP, ε ≈ 0.93) |
| R3 | Q. Liu, PhD dissertation, The Ohio State University (2023), OhioLINK osu1700143203269989 | 1.77 µm spectra (Fig. 3.5), RABBITT in Xe (Fig. 3.7), ion yields (Fig. 4.4), intensity scan (Fig. 4.6), large-delay scan (Fig. 4.10), polarization (Fig. 4.11), 2.4 µm spectrum and RABBITT (Figs. 5.17, 5.18), Table 5.1 |
| R4 | L. F. DiMauro, BNL 2024 slides (indico.bnl.gov event 22919), slides 14–15 | "MIR (1.7 µm) alone is < 5 % dc"; "2ω modulation of the Ar²⁺ yield decreases by factor of 8 for CP"; "MIR alone: goes to zero for CP"; **"the residual 2-color background is independent of polarization"**. The plot on slide 15 shows the same data as R3 Fig. 4.11 |
| R5 | NIST Atomic Spectra Database, Ar I, Ar II, Ar III levels | all thresholds |
| R6 | CODATA 2018 / exact SI constants | h, c, e, E_h, a.u. of field and time, ε₀ |
| R7 | V. L. Sukhorukov *et al.*, Phys. Rep. **786**, 1 (2019), arXiv:2105.11245, Figs. 15, 30, 33 | measured Ar cross sections: total ≈ 31–37 Mb at 16–18 eV; 3s ≤ 1.04 Mb; single 3p⁴nl satellites ≤ 0.26 Mb at 32–37 eV; satellite sum ≈ 0.36 Mb at 40 eV |
| R8 | A. M. Covington *et al.*, Phys. Rev. A **84**, 013413 (2011), arXiv:1203.4292, Table III, Figs. 2–4 | absolute Ar⁺ photoionization: 21.4 ± 4.6 Mb at 29.5 eV, 11.6 ± 2.5 Mb at 32.5 eV; resonance peaks ≲ 165 Mb at 10 meV resolution |
| R9 | S. Hell *et al.*, arXiv:2503.18913 | sequential two-photon double ionization of Ar through the Ar⁺ ground state when the photon energy exceeds 27.6 eV |
| R10 | R. Della Picca *et al.*, Phys. Rev. A **102**, 043106 (2020), arXiv:2006.00651, Eq. (17) | energy conservation for laser-assisted photoionization, E_n = nω_L + ω_X − I_p − U_p |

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
* **Fig. 4.11** (1.77 µm, ≈25 TW/cm²): LP minimum ∈ [0.94, 1.06]; mean CP level ∈ [1.01, 1.13]; minimum of the CP fit ∈ [0.94, 1.06]. The LP-to-CP suppression of the 2ω modulation is taken in [5, 10]. The thesis says 7 and the slide says 8.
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

At 1.77 µm, H41 = 28.72 eV lies below the 3s threshold and H43 lies above it. At 2.4 µm no detected harmonic reaches an excited Ar⁺ state **by itself**.

### 2.1 Infrared-assisted gating [C15]

The table above is for one XUV photon and no NIR photon. It is not enough in a strong NIR field. An atom can also absorb n NIR photons in the same step. The table below gives the smallest n with (q + n)ħω ≥ E.

| | to the 3s hole (29.239 eV) | to a bright Ar⁺* (32.166 eV) |
|---|---|---|
| 1.77 µm, H45 | 0 | **1** (46ħω = 32.2219 eV; n = 1 at 1760 nm, n = 2 at 1780 nm) |
| 1.77 µm, H43 | 0 | 3 |
| 1.77 µm, H41 | 1 | 5 |
| 2.4 µm, H56 | 1 | 7 |

So the measured 1.77 µm spectrum **does** reach the bright states with NIR help. The absence of H ≥ 47 does not exclude them.

This is the weak-field count. For an electron that leaves the pulse, the energy balance also contains U_p [R10]. At 24 TW/cm² U_p = 7.02 eV, and H45 then needs 11 photons. That does not close the channel, because the field is strong. In the instantaneous field F the escape barrier of the first electron drops by 2√F (atomic units, residual charge 1). This is 8.80 eV at 24 TW/cm² and 7.69 eV at 2.4 µm, 14 TW/cm². A harmonic can escape over the barrier when its energy deficit is smaller than this drop. For bright states this holds for **H ≥ 35** at 1.77 µm and **H ≥ 48** at 2.4 µm.

### 2.2 XUV–XUV gating [C17]

Ground-state Ar⁺ needs 27.62967 eV. H41 (28.72 eV), H43 and H45 exceed this at 1.77 µm. H54 (27.90 eV) and H56 exceed it at 2.4 µm. This holds over both wavelength ranges. H39 (27.32 eV) is 0.31 eV too low from the ²P₃/₂ level. So Ar → Ar⁺ → Ar²⁺ by two XUV photons is open at both wavelengths.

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

So R_3s ≤ n_3s · P_2S(24 TW) ≤ 9.1×10⁻⁶. **The share is ≤ 14 %.**

**IR-assisted creation.** NIR photons can also help lower harmonics to make the 3s hole. With the over-the-barrier rule of Sec. 2.1, every harmonic with q ≥ 31 can contribute. Using their full flux gives a share **≤ 35 %** at 10 Mb. The largest measured 3s cross section is about 1.04 Mb [R7]. At 2 Mb the share is **≤ 7 %**. The channel stays a minority channel, but the 14 % value alone is not a complete bound.

At 2.4 µm no detected harmonic makes the 3s hole without NIR photons [C2]. H56 plus one NIR photon can make it. The next step is then negligible: P_2S ≤ 3.8×10⁻⁷ [C5].

**Limit of this test.** At 31–34 TW/cm² the generous tunnelling bound reaches 0.1, so this test alone does not exclude the 2S doorway there. The persistence test [C12] covers that range in a weaker way.

---

## 6. Bright doorways, XUV-only double ionization, and XUV–XUV ionization

### 6.1 Without NIR photons [C7]

At every LP point the NIR ionizes a bright Ar⁺\* with probability close to 1 [C4]. Its Ar²⁺ yield per Ar⁺ is about Φ_high σ_sat/(Φ_ion σ_Ar), with Φ_ion ≥ S₂₃. For this to equal R_off, the flux that can make bright states must satisfy:

Φ_high/S₂₃ ≥ R_off σ_Ar/σ_sat ≥ 4.04×10⁻⁴

This uses σ_sat ≤ 4 Mb. The measured values are much smaller: single satellites peak at ≤ 0.26 Mb, and their sum is ≈ 0.36 Mb at 40 eV [R7]. XUV-only double photoionization in one step (σ_DPI ≤ 2 Mb) needs Φ(≥ 43.39 eV)/S₂₃ ≥ 8.09×10⁻⁴.

H45 (31.52 eV) is the last detected harmonic. The worst decay ratio per order is 0.426. A geometric tail then gives Φ(≥ H47)/S₂₃ ≤ 1.25×10⁻⁴. The required flux is ≥ 3.2× this tail (≈ 15× at central values). So H ≥ 47 **alone** does not explain the offset, unless there is hidden flux above 33 eV. Such flux is not excluded by the published data.

**This test says nothing about IR-assisted production.** The earlier version used it to exclude bright doorways. That step was wrong.

### 6.2 IR-assisted production of bright states at 1.77 µm [C15]

We use the same yield formula, but with the detected harmonics below threshold. We assume that the assisted cross section, summed over all n, is at most σ_sat. This is a continuity assumption through the threshold. It is not a calculation.

| Harmonics used | Flux/S₂₃ | Result at 24 TW/cm² |
|---|---|---|
| H45 only (one NIR photon at 1770 nm) | ≤ 1.69×10⁻⁴ | ≤ 42 % of the offset at 4 Mb |
| H43 + H45 (three photons or fewer) | 4.42×10⁻⁴ to 1.26×10⁻³ | flux exceeds the required 4.04×10⁻⁴: **not excluded** |
| H35–H45 (over the barrier) | central 1.02×10⁻² | full offset needs σ_eff ≥ **0.094 Mb**; central 0.46 Mb |

The central value 0.46 Mb is close to the measured satellite cross sections above threshold. Their sum is ≈ 0.36 Mb at 40 eV, and the three groups in Fig. 33 of R7 add up to ≈ 0.5 Mb near 33.8 eV. So this channel can have the size of the offset. The estimate treats all these harmonics as fully effective, so it is a ceiling and not a prediction.

**At 2.4 µm the same content is ≥ 62× smaller:** ≤ 9.7×10⁻⁵ of H32 (H ≥ 48). At 4 Mb this gives ≤ 1.6×10⁻⁵ Ar²⁺ per Ar⁺. We found no published Ar²⁺/Ar⁺ yield at 2.4 µm, so we cannot turn this number into a share.

### 6.3 Polarization and intensity dependence of the IR-assisted channel [C16]

*Over-the-barrier model.* A harmonic with deficit Δ is open while 2√|F(t)| ≥ Δ. In LP this holds for a fraction (2/π) arccos(F_c/F) of the cycle, with F_c = (Δ/2)². In CP |F| = F/√2 at all times, so a harmonic is fully open or fully closed. The verifier lets each S_q vary by ×/÷1.3.

* 1.77 µm, 25 TW/cm²: CP/LP ∈ **[0.96, 1.12]**. The measured background ratio is [0.89, 1.13].
* 2.4 µm, 14 TW/cm²: CP/LP ∈ [1.10, 1.21]. The measured value is ≤ 0.269. So this form of the channel is limited by [C8].
* Intensity: with the N⁺ growth of Sec. 8 this channel carries ≤ 69 % of the offset at 24 TW/cm² and ≤ 78 % at 34 TW/cm². It grows too slowly to be all of it.

*Weak-field model.* A scalar n-photon rate ∝ F²ⁿ gives CP/LP = 2⁻ⁿ/[C(2n,n)/4ⁿ] = 1, 2/3, 2/5 for n = 1, 2, 3, and 0.037 for n = 7. Only n = 1 agrees with the measured ratio at 1.77 µm. But n = 1 grows only 2.5× from 13.5 to 34 TW/cm². The seven-photon case matters at 2.4 µm: a multiphoton channel below the barrier would disappear in CP, as recollision does.

Both models leave out angular factors, resonances, and tunnelling below the barrier. They show that the channel is allowed. They do not show that it is the answer.

*Delay dependence.* One isolated harmonic has no sub-cycle timing, so its assisted yield does not depend on the NIR phase. Several coherent harmonics that reach the same final energy interfere and can add a 2ω term. We do not calculate this term.

### 6.4 Sequential XUV–XUV ionization of ground-state Ar⁺ [C17]

The chain is Ar + γ → Ar⁺, then Ar⁺ + γ′ → Ar²⁺ with ħω′ ≥ 27.63 eV. The same mechanism is known for argon when the photon energy exceeds the second ionization potential [R9]. It needs no NIR. It is therefore independent of the NIR polarization and delay. This fits the *form* of the 1.77 µm background. Its *size* has three limits.

1. **Intensity.** A yield that does not depend on the NIR cannot exceed the 13.5 TW/cm² offset. So it carries **≤ 31 %** of the offset at 24 TW/cm² and **≤ 16 %** at 34 TW/cm². The NIR can also raise the number of Ar⁺ parents. With the N⁺ growth of Sec. 8 the limits are 50 % and 47 % [C9].
2. **Delay.** The yield must also be present at large negative delay. Fig. 4.10 (31 TW/cm²) gives ≤ 0.74 there, including the NIR-only part. With the NIR-only fraction from Fig. 4.6, the share is **≤ 14 %**. This assumes no signal drift during the scan. With no NIR subtraction the limit is only 83 %.
3. **XUV fluence.** The yield per Ar⁺ is at most P₁ (Σ S_q σ₊)/(S₂₃ σ_Ar), where P₁ is the fraction of argon atoms ionized by one XUV pulse. We include H39. To give the full 24 TW/cm² offset, P₁ must be **≥ 8.0×10⁻⁴** with σ₊ = 200 Mb (above every measured resonance peak) and **≥ 4.0×10⁻³** with σ₊ = 40 Mb (a generous average over a harmonic) [R8]. The sources do not give the XUV fluence on target, so we cannot compare. A measurement of P₁ would decide this.

A related path is Ar⁺ + γ → Ar⁺\* below 27.63 eV, followed by NIR ionization. This path can use the much stronger H25. Limit 3 does not cover it. It is a saturated channel in LP, so [C9] limits it to ≤ 50 % at 24 TW/cm² and ≤ 47 % at 34 TW/cm².

At 2.4 µm the XUV–XUV channel is limited to ≤ 26.9 % of the offset by the polarization test [C8].

---

## 7. Polarization at 2.4 µm [C8]

PRL Fig. 5 (14 TW/cm², ε ≈ 0.93) gives CP level/(LP minimum − LP NIR-only) ≤ 0.269. Every NIR-independent or saturated channel gives the same yield in LP and CP. This covers XUV-only double photoionization and doorways that are OBI in both polarizations. Such channels therefore carry **≤ 26.9 %** of the 2.4 µm offset.

Without NIR photons, a sequential channel can be CP-sensitive only if the doorway is ionized in LP but not in CP. Two kinds of doorway qualify:

* bright terms below the CP OBI cut (16.41–18.48 eV), which need q ≥ 62
* the dark 2S doorway, which needs q ≥ 58, and whose CP probability is ≤ 2×10⁻¹¹ anyway

No harmonic above q = 56 is detected.

With NIR photons, H48–H56 can also make bright states (Sec. 6.2). The over-the-barrier form of this channel gives CP/LP ≥ 1.10, so it is inside the 26.9 % limit [C16]. A multiphoton form below the barrier can be CP-sensitive, and it is not excluded. Its flux is ≥ 62× smaller than at 1.77 µm.

So **≥ 73 % of the 2.4 µm offset disappears with CP**. This is a fact of the data. Recollision is the natural reading, and the PRL gives the same reading: both components are "extinguished for the near-CP NIR light ... suggesting both are the result of recollision". The PRL also says that the dc offset "requires further investigation". This conclusion is for 2.4 µm only.

---

## 8. The 1.77 µm background: polarization [C14] and intensity [C9, C13]

### 8.1 Polarization: the background is not recollision-type [C14]

Two sources describe the same measurement at ≈ 25 TW/cm²:

* Thesis, Fig. 4.11: the delay-independent offset is "similar for the linear and near-circular polarization". The thesis concludes that the offset "is not due to recollision, but likely involves a long-lived XUV-induced excited state (e.g. shake-up processes)".
* BNL slide 15 [R4]: "the residual 2-color background is independent of polarization".

The same slide says "MIR alone: goes to zero for CP". That is a **different signal**. It is the Ar²⁺ made by the NIR with no XUV. It says nothing about the two-color background. The earlier version used it as evidence against Fig. 4.11. That was an error.

**Bound on the recollision share.** Let O be the LP offset and x its recollision share. CP reduces recollision by a factor s. The other channels change by a factor of at most k. Then O_CP ≤ (1 − x)kO + xO/s, so:

x ≤ (k − O_CP/O)/(k − 1/s)

The CP minimum over the LP minimum is in [0.887, 1.13]. We do not subtract the NIR-only yield from the LP minimum. This is conservative, because the subtraction would raise the ratio. The 2ω modulation gives s ≥ 5 (the authors state 7 and 8). The result is:

* x ≤ **0.142** if the other channels are not stronger in CP (k = 1)
* x ≤ **0.262** if they are up to 1.13× stronger, which covers the range found in [C16]

At central values x ≈ 0. The bound assumes that the recollision part of the offset is suppressed like the 2ω modulation. It also assumes that both traces share one vertical scale. The authors plot them on one axis and compare their amplitudes and offsets directly. **We withdraw the earlier suggestion that each trace was normalized separately. No source supports it.**

**Conclusion for 1.77 µm.** We have no data that show this background to be recollision-type. The polarization data show the opposite. The earlier claim is withdrawn.

### 8.2 Intensity scaling: what it shows and what it does not show [C9, C13]

**[C13]** Fig. 4.6 has seven intensities from 13.5 to 34 TW/cm². The offset O = min − NIR grows by **≥ 6.42×**. The fraction φ = O/(max − NIR) stays in [0.271, 0.731]. The central values are 0.48, 0.47, 0.44, 0.49, 0.36, 0.36, 0.39. The earlier version read this as "the offset tracks recollision". That inference is not valid. Two different channels can grow at similar rates.

**[C9]** A channel with a fixed yield per Ar⁺ scales at most like N⁺. From Fig. 4.4, N⁺(34 TW)/N⁺(XUV only) is about 1.3; we use 3. For 24 TW/cm² we use 1.6. Such channels carry **≤ 46.7 %** of the 34 TW/cm² offset and **≤ 49.7 %** of the 24 TW/cm² offset.

**Together.** At ≈ 25 TW/cm² recollision is ≤ 15–27 % and fixed-yield channels are ≤ 50 %. So part of the background must be **independent of polarization and dependent on NIR intensity**. The earlier version said this combination is impossible. That is true for tunnelling from the 3s-hole doorway [C5]. It is not true for IR-assisted XUV production, where the NIR acts in the first step (Sec. 6.3).

**What stays open.** The over-the-barrier model of that channel also grows too slowly (≤ 69 % at 24 TW/cm², ≤ 78 % at 34 TW/cm²). We therefore have a class of candidates and not a closed budget. Fig. 4.6 and Fig. 4.11 are separate runs, and the thesis notes laser instability near 24 TW/cm² in Fig. 4.6.

---

## 9. Persistence of long-lived doorways [C12]

This test applies only to doorways that the XUV makes **without** the NIR. IR-assisted production (Sec. 6.2) needs overlap of the two pulses, so this test does not limit it.

Take a doorway made by the XUV alone with lifetime ≥ 1 ps. Examples are the 3s hole (radiative lifetime ≈ ns) and every 3p⁴nl level. When the XUV comes first, the doorway sees the whole NIR pulse, not half of it. So its contribution at large XUV-first delay is **at least** its contribution at overlap.

Fig. 4.10 (1.77 µm, 31 TW/cm², coarse scan) bounds it. The offset at overlap is ≥ 0.279 × (3.20 − 0.90) = 0.641 (figure units). The long-lived share is then:

* **XUV first = positive delay** (thesis text; the energetic photoelectron tail at positive delay also points this way). The share is ≤ (1.06 − 0.64)/0.641 = **0.655** when the baseline is the scan's own negative-delay points, and ≤ **0.343** when the baseline is the NIR-only line.
* **XUV first = negative delay** (the axis label t_XUV − t_NIR). The share is ≤ **0.156**.

The excess that slowly decays at +13…+25 cycles, which the thesis assigns to XUV-excited states, cannot come from a doorway that lives longer than the NIR pulse. Such a doorway would not decay with delay. Either the excess comes from the NIR pedestal, or the doorway has a ≈ 50 fs lifetime. Neutral Ar* Rydberg doorways also do not persist: when the XUV comes first, the NIR leading edge releases them by OBI at ≈ 10⁹–10¹⁰ W/cm², where recollision energies are negligible.

---

## 10. The launch-profile floor of the convolution model [C10, C18]

This section is about the recollision part of the yield. After Sec. 8.1 it can matter mainly at 2.4 µm.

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

The thesis states that RABBITT used **xenon** as the detection gas (Fig. 3.7 caption) and that this envelope was used in the convolution (§4.4.2). In Xe (IP 12.13 eV) every harmonic ionizes. So the published model has no floor of its own (≤ 0.25 %) and must add the dc term by hand. The argon launch profile is different. H19 (13.31 eV) and H21 (14.71 eV) at 1.77 µm are 2.4 and 1.0 eV below the Ar IP. Their launch needs field help, which gates it by the NIR phase (shown in helium by Johnsson *et al.*, PRL **99**, 233001 (2007), arXiv:0708.1099), or delays it through Rydberg population. If only above-threshold harmonics launched electrons, the convolution model would have a built-in phase-independent fraction.

**Comparison with the data [C18].**

| | floor of the argon-ionizing limit | measured offset fraction | verdict |
|---|---|---|---|
| 2.4 µm, H ≥ 32 | ≥ 0.361 | 0.14–0.20 | the floor is ≥ 1.8× **too high**; a lower bound above the data rules this limit out |
| 1.77 µm, H ≥ 23 | 0.156 | 0.36–0.49 (central), 0.27–0.73 (with errors) | the floor is **less than half** of the central values; it does not explain the offset |

The full comb gives ≤ 3.7×10⁻⁵ and ≤ 0.0025. This is far below the data at both wavelengths. **So no tested limit matches the measured offset.** The earlier statement that the floor "matches the measured magnitude" was wrong. At 1.77 µm there is a second problem: a recollision floor would disappear in CP, but the measured background does not [C14].

### 10.3 Sensitivity and limits (not certified)

The verifier also runs a Monte Carlo with 200 samples. Each amplitude is multiplied by e^{U(−0.3,0.3)} and each phase is shifted by U(−0.6, 0.6) rad. The ratio min r/max r (5th percentile / median / 95th percentile) is:

* 1.77 µm, H ≥ 23: 0.053 / 0.13 / 0.25
* 1.77 µm, full comb: 4×10⁻⁵ / 0.005 / 0.05
* 2.4 µm, H ≥ 32: 0.23 / 0.38 / 0.53
* 2.4 µm, H ≥ 30: 1×10⁻⁴ / 0.007 / 0.06

So the gap between the Xe comb and the Ar-ionizing comb survives the digitization errors. The mismatch with the data also survives. At 2.4 µm the 5th percentile (0.23) is still above 0.20. At 1.77 µm the 95th percentile (0.25) is still below 0.36.

**This mechanism does not explain the offset:**

1. The two limits (full comb and above-threshold only) are not measured argon profiles. The real launch profile needs an SFA or TDSE calculation for argon with sub-threshold harmonics.
2. The above-threshold limit **over-predicts** at 2.4 µm (≥ 0.36 vs 0.14–0.20 measured) and **under-predicts** at 1.77 µm (≥ 0.156, median ≈ 0.13, vs ≈ 0.36–0.49). H30 at 2.4 µm is only 0.26 eV below threshold and is likely field-ionized at most phases. Counting it removes the floor. An intermediate launch profile at 2.4 µm could give any value between ≈ 0 and 0.36. That range includes 0.14–0.20, but it is not a prediction.
3. The negative controls N7 and N9 show that the floor depends on how the sub-threshold harmonics H21 and H30 are treated. This is the key physics question left open.

Other recollision-type dc mechanisms exist, and we do not quantify them: initial-momentum spread, multiple returns, and recollision with an energy deficit (sub-threshold launch). They would also be CP-sensitive, so they are candidates for 2.4 µm and not for the main part of the 1.77 µm background.

---

## 11. Wavelength dependence [C11]

The relative content of the APT near the 3s threshold is S₄₁/S₂₃ at 1.77 µm and S₅₆/S₃₂ at 2.4 µm (28.7 and 28.9 eV). Above the threshold it is (S₄₃ + S₄₅)/S₂₃ against ≤ 3×10⁻⁶/S₃₂ for the non-detected H58–H62. Both comparisons give a ratio **≥ 36.3** between 1.77 µm and 2.4 µm. The offset fractions are [0.271, 0.731] at 1.77 µm and [0.14, 0.20] at 2.4 µm, a ratio ≤ 5.22.

Suppose both offsets came from one high-energy XUV channel. Then the recollision peak per Ar⁺ at 1.77 µm would need to be ≥ 6.9× the peak at 2.4 µm. The data give no reason for this. The earlier version used this to argue against XUV leakage at both wavelengths. The polarization data now give a simpler picture with **two different origins**.

The polarization-independent part of the offset fraction is ≤ 0.054 at 2.4 µm. At 1.77 µm it is ≥ 0.20, if the 25 TW/cm² limit of [C14] holds at all seven intensities. This part is larger where the high-energy XUV content is larger. The direction is right for an XUV-driven channel at 1.77 µm (IR-assisted or XUV–XUV). The 2.4 µm offset is then mostly the CP-sensitive recollision part. This is consistent with the data, but it is not a proof.

---

## 12. Open gaps and external dependencies (honest list)

1. **Digitized data.** All experimental numbers come from published figures and carry our own error bars. Raw data were not available.
2. **Tunnelling rates** use the ADK/PPT model with a safety factor of 10 and T = 200 fs at peak field. These are model bounds, not theorems. The exclusion of ground-state Ar⁺ does not depend on this (exponent ≈ 90). The 2S-doorway bound at 24 TW/cm² does depend on it.
3. **Cross-section envelopes** are generous compared with the measured values in R7 and R8: σ_Ar ≥ 25 Mb, σ_3s ≤ 10 Mb, σ_sat ≤ 4 Mb, σ₊ ≤ 200 Mb. We found no measured value for σ_DPI near threshold. The value ≤ 2 Mb is an assumption.
4. **Hidden XUV flux above 33 eV** (In window, mirror second order) is not excluded. C7 is conditional on the geometric extrapolation of the cutoff. Measuring the spectrum above 33 eV would close this gap.
5. **The 1.77 µm background is not identified.** It is polarization-independent and grows with NIR intensity. IR-assisted XUV production is allowed, but its cross section below threshold is unknown. Our two models of it are simple, and neither gives the full intensity growth.
6. **Fig. 4.10 delay sign** is ambiguous between the text and the axis label. C12 gives both bounds.
7. **The PRL supplement section S7** (on the dc offset) was not accessible (HTTP 401).
8. **The launch-profile floor (C10)** is certified only inside the convolution model and for the two limiting launch profiles. The real argon launch profile, with sub-threshold harmonics in a strong field, has not been computed. Neither limit reproduces the measured value at either wavelength.
9. **No TDSE or SFA calculation** of the full two-electron process was made.
10. **At 31–34 TW/cm²** (1.77 µm) the 2S doorway is limited only by C12, not by C6.
11. **XUV fluence on target** is not published, so the XUV–XUV yield has no absolute value (Sec. 6.4).
12. **CP-sensitive multiphoton-assisted production at 2.4 µm** (H48–H56) is limited only by its small flux. No Ar²⁺/Ar⁺ yield is available to set a share.

## 13. Experimental tests that would decide the remaining questions

* Measure the XUV spectrum at the target above 33 eV (Al or Sn filter, or a grating). This closes gap 4.
* Measure the 1.77 µm CP background as a function of NIR intensity. IR-assisted production predicts growth. XUV–XUV ionization predicts a constant yield.
* Remove H35–H45 at 1.77 µm with a filter or a mirror and keep H23. The IR-assisted and XUV–XUV channels predict that the background falls.
* Vary the XUV pulse energy. The XUV–XUV yield grows with its square. The IR-assisted yield grows linearly. This closes gap 11.
* Measure RABBITT in **argon** and use the argon-ionizing comb in the convolution. Alternatively, remove H19–H21 (1.77 µm) or attenuate H30 (2.4 µm) with filters or a change of generating gas, then measure the change in the offset fraction. This tests the launch-profile picture at 2.4 µm.
* Run a finely sampled large-delay scan at 2.4 µm to test for long-lived doorways directly.

## 14. Reproduction

```
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py
```

The verifier uses only the Python standard library (`fractions`; the Monte-Carlo info block also uses `random`, `math` and `cmath`). It needs no network and runs on one thread in about 30 s. It prints 18 claims, a non-certified sensitivity block, and 19 negative controls. Each control changes one input or one physics assumption and must make its target claim fail:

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
* N12 (point 1): the MIR-alone CP signal used as the two-color background
* N13 (point 1): 80 % recollision share assumed at 1.77 µm
* N14 (point 2): no NIR photons allowed in the first step
* N15 (point 2): bright threshold at 33.0 eV
* N16 (point 2): wrong CP intensity in the IR-assisted channel
* N17 (point 2): no detected harmonic can ionize Ar⁺
* N18 (point 2): NIR-only yield omitted from the negative-delay test
* N19 (point 3): measured 2.4 µm offset fraction extended to 0.40

The exact stdout is in `verification_output.txt`.
