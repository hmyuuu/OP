# PC-4497 (PC-004497): quadrupole structure of the ²²⁹Th O-center line in CaF₂

**Status: Partial Result (theory and data analysis; no new measurement).**
The card asks for an experiment. This text does not report a measurement. It gives:

1. exact facts about the quadrupole line of a ²²⁹Th nucleus at a site whose average EFG is zero;
2. a "hole theorem": the central zero of the O-center line survives any additional independent *tensor* EFG disorder (this extends the rotation-invariant result of arXiv:2610.11010; see the credit list below);
3. certified (interval-arithmetic) bounds on the depth of the dip for a given instrument kernel;
4. a reading of the published X2 data that follows from 1–3;
5. resolution targets in strain and stress units.

Sole contributor: Huai-Ming Yu (Independent researcher, https://github.com/hmyuuu).

All numbered claims are checked by `verify_all.py`; the check IDs (S1.1, …) appear in brackets.

### Prior results in arXiv:2610.11010 (Derevianko, v1) that this text uses

We checked each item below against the source text of arXiv:2610.11010 v1. These results are **not** claimed as new here.

- **(D1) Weight formula.** The orientation-averaged M1 strengths are W_{sn}(η) = 1/6 + s μ_n(η)/[60 M(η)], with Σ W = 1. The paper states this formula in its section "The doublet", without derivation in the main text.
- **(D2) Central zero for bounded rotation-invariant laws.** For the ²²⁹Th ratio r, none of the six a_{sn}(η) vanishes, so every branch reaches ν₀ only when the whole EFG tensor vanishes. For any rotation-invariant EFG law whose density P(U) is bounded and nonzero at U = 0, f(R) ∝ R⁴, and D(ν) ∝ |ν−ν₀|⁴ near ν₀.
- **(D3) What can fill the zero.** "A finite central value requires effectively 1D total EFG statistics or an additional distribution of isomer (chemical) shifts." The paper also states that independent scalar, instrumental or homogeneous broadening fills the zero.
- **(D4) X2 kernel bound.** To bring the contrast below 10 % at the measured 1.1 MHz width, the independent-convolution model needs a Gaussian or Lorentzian kernel of ≈ 0.28–0.36 MHz FWHM. The paper adds that an additional tensor EFG cannot be represented by this kernel and must be included before diagonalization.
- **(D5) Extended defects.** The paper concludes that the missing dip in the X2 and S1 spectra is likely due to spatially extended defects. These can remove the dip through isomer-shift broadening, or through an EFG constrained to one fixed tensor direction.

The paper also gives the branch parametrization a_{sn}, the 5D Cauchy law, the η density p_η, eq. (1) in its η form, and the metrics 0.26131 ν₃ and 0.64666 ν₃.

### What is new here (beyond arXiv:2610.11010)

- **(N1) Hole theorem without rotation invariance (Thm 2.1).** It holds for *any* EFG law with a bounded density on ℝ⁵ and for any fixed polarization. It gives an explicit, non-asymptotic bound μ(±δ) ≤ P_max·(8π²/15)·(δ/κc_min)⁵ with the exact constant c_min = 1/5 − r/4 = 0.0575, and it locates the branch where c_min is reached.
- **(N2) Independent tensor EFGs cannot fill the zero (Cor. 2.3).** The bound survives convolution with *any* independent tensor EFG, with the point-defect ν₃ alone. So the "1D total EFG statistics" route of (D3) works only if the 5D point-defect component is absent or not independent. An extended-defect field *added* to point-defect disorder cannot fill the zero. This makes the tensor-EFG branch of (D5) more restrictive.
- **(N3) Exact hole window (Cor. 1.3):** a central zero exists exactly when |r| ∉ [0,1/5] ∪ [4/5,1].
- **(N4) τ-uniformity (Lemma 1.4):** for any SO(5)-isotropic law, τ is uniform on [0,1]. This reduces eq. (1) to a 1D integral over τ.
- **(N5) Exact sum rules (Thm 1.5):** zero centroid shift and the η-independent second moment m₂ = r²/16 − 7r/100 + 7/200. We also give a derivation of (D1) (Prop. 1.1); the formula itself is from (D1).
- **(N6) Certified dip-contrast bounds (§3)** in interval arithmetic.
- **(N7) Threshold scan with Gaussian tensor disorder (§4).** Our point-defect-only thresholds (0.293 / 0.344 MHz) reproduce (D4). The scan adds Cauchy + Gaussian mixtures and pure Gaussian disorder: these need 0.36–0.45 MHz.
- **(N8) Uniaxial-stress targets (§5):** exact EFG patterns for [100], [111], [110] stress, and stress and strain resolution targets.

---

## 0. Setup, conventions, inputs

- Ground state I_g = 5/2, isomer I_m = 3/2. The transition is M1 (E2 admixture ignored, as in all cited work).
- Quadrupole Hamiltonian in the principal-axis frame (PAS):
  H = eQ V_zz /(4I(2I−1)) · [3I_z² − I(I+1) + η(I_x² − I_y²)], with |V_zz| ≥ |V_yy| ≥ |V_xx|, η ∈ [0,1].
- r ≡ Q_m/Q_g = 0.57005(2) (Morawetz et al., arXiv:2604.16640). Q_g = 3.11 eb (the value used in arXiv:2610.11010).
- Irreducible EFG vector U ∈ ℝ⁵ with |U|² = tr(V²)/6, so |U| = |V_zz| M(η)/2 and M(η) = √(1+η²/3).
- κ ≡ 2eQ_g/h. With Q_g = 3.11 eb, eQ_g·(1 V/Å²)/h = 7.5199 MHz [S9.4].
- Ground populations are equal. The quadrupole splittings are below 10 MHz, so hν/kT < 10⁻⁶ at 295 K.

Define τ(η) = (1−η²)/M(η)³. This is a decreasing map from [0,1] onto [0,1].
The normalized ground eigenvalues μ̃ = μ/M solve

  **μ̃³ − 84 μ̃ − 160 τ = 0**,  (ground energies E_g = eQ_gV_zz μ/40)

and the isomer energies are E_m = ± (3M)·eQ_mV_zz/12.
So every transition frequency (relative to the quadrupole-free line ν₀) is

  **ν_{s,n} = κ |U| · a_{s,n}(τ),  a_{s,n} = s r/4 − μ̃_n(τ)/40,  s = ±1, n ∈ {top, mid, bot}.**

This is the parametrization of arXiv:2610.11010. We checked it against the five published D-center lines
(QV_zz = 335.32 eb V/Å², η = 0.57183, r = 0.57005): all five positions agree within 1.2σ [S5.1].
The predicted strengths also agree for the summed strength of the blended 13-MHz pair: 0.516 predicted, 0.516 observed [S5.2].

---

## 1. Exact structure of the line

**Proposition 1.1 (weights; formula from arXiv:2610.11010, item D1).** For an EFG with random orientation relative to the light polarization, the relative strength of branch (s,n) is
W_{s,n} = 1/6 + s μ̃_n/60. The six weights sum to 1 for every η.
This formula is stated in arXiv:2610.11010. We do not claim it. We give a short derivation below.

*Proof.* Use P_s^e = (1 + s Ĥ_e)/2 with Ĥ_e = H_e/|E_e| (I = 3/2 has only two Kramers doublets).
Then W_{s,n} ∝ Tr(P_s^e Σ_q T_q P_n^g T_q†).
The rank-0 part gives 1/6, because Σ_q T_q†T_q is a multiple of the identity [S1.2].
The term Σ_q T_q† H_e T_q is the scalar contraction of rank-1 operators around a rank-2 operator. So it is a rank-2 operator on the I_g space.
It is linear in the EFG tensor. By Wigner–Eckart it is therefore a fixed multiple of H_g.
Hence the s-dependent part is ∝ s·Tr(P_n^g H_g)/|E_e| ∝ s μ̃_n.
The constant 1/60 follows from the exact Clebsch–Gordan values at η = 0 [S1.3].
We confirmed the formula by brute-force diagonalization at six values of η (deviation < 10⁻⁸) [S4.4]. ∎

**Lemma 1.2 (branch coefficients).** The discriminant 4·84³ − 27(160τ)² is positive on [0,1] [S2.1].
So the three roots are simple and smooth. None reaches x² = 28 [S2.4], so each root is monotone in τ.
Endpoints: μ̃ = (10, −2, −8) at η = 0 and (√84, 0, −√84) at η = 1 [S2.2–S2.3].
So each a_{s,n} is monotone in η, and its range is the interval between its endpoint values [S2.6]. For r ∈ [0.57003, 0.57007]:
(arXiv:2610.11010 states that no a_{s,n} vanishes for the ²²⁹Th ratio, item D2. New here: the exact value and location of c_min, and the monotonicity proof.)

- no a_{s,n} changes sign on η ∈ [0,1] [S2.6];
- **c_min ≡ min |a| = 1/5 − r/4 = 0.0574875**, on branch (−,bot) at η = 0. This is the strongest branch there (W = 3/10) [S2.5, S2.7];
- c_max ≡ max |a| = (1+r)/4 = 0.3925125, on branch (−,top) at η = 0, where W = 0 [S2.8].

**Corollary 1.3 (hole window; new).** Some branch passes through ν₀ for some η exactly when |r| ∈ [0,1/5] ∪ [4/5,1].
The swept sets are (−,mid): r ∈ [0,1/5]; (−,bot): r ∈ [4/5, √84/10]; (+,top): r ∈ [√84/10, 1].
The measured r = 0.570 lies inside the gap (1/5, 4/5) with a wide margin [S2.9].

**Lemma 1.4 (τ is uniform; new).** Let the EFG law be SO(5)-isotropic. Then τ = (1−η²)/(1+η²/3)^{3/2} is uniformly distributed on [0,1], and it is independent of |U|.

*Proof.* The marginal density of η for an isotropic law is p(η) = 3η(1−η²/9)(1+η²/3)^{−5/2} (Czjzek). Put u = 1 + η²/3, so η dη = (3/2) du.
Then ∫₀^η p = 1 − 4u^{−3/2} + 3u^{−1/2} = 1 − (4−3u)u^{−3/2} = 1 − τ(η).
Independence from |U| holds because the direction on S⁴ is independent of the radius [S3.1–S3.2]. ∎

(The statement is equivalent to "cos 3φ is uniform" for a uniform direction on S⁴. We did not find it used for the ²²⁹Th line shape.)
The η-form of the line shape, with p_η and the weights of D1, is eq. (lineshape) of arXiv:2610.11010. The lemma reduces it, for *any* isotropic EFG law with radial density f(R), to a one-dimensional formula in τ:

  **D(ν) = Σ_{s,n} ∫₀¹ dτ  W_{s,n}(τ) · f(|ν|/(κA)) / (2κA),  A = |a_{s,n}(τ)|.**  (1)

With the 5D Cauchy law, (1) gives a peak separation of 0.26130 ν₃ and an outer FWHM of 0.64663 ν₃ (ν₃ ≡ κγ₃). This reproduces arXiv:2610.11010 (0.26131, 0.64666) by an independent route [S8.2–S8.3].

**Theorem 1.5 (exact sum rules; new).** For every EFG and every η, with orientation-averaged weights:
- Σ W = 1 [S4.1];
- the first moment is zero: no centroid shift [S4.2];
- the second moment is **⟨(ν−ν₀)²⟩ = m₂ κ² |U|²** with **m₂ = r²/16 − 7r/100 + 7/200 = 0.0154063**. It is *independent of η* [S4.3, S4.5].

*Proof.* Use Vieta: Σμ̃ = 0 and Σμ̃² = 168 for every τ. Expand Σ_{s,n}(1/6 + sμ̃/60)(sr/4 − μ̃/40)^k. The terms odd in s cancel. ∎

*Consequence (finite-variance disorder).* Let the tensor disorder have finite variance (for example Gaussian random strain). Then the quadrupole contribution to the line variance is exactly
σ_ν = √m₂ · κ · ⟨|U|²⟩^{1/2} = 0.12412 · κ · ⟨|U|²⟩^{1/2}.
This holds for any shape of the distribution. It is the exact map from rms strain to rms width that §5 uses.

---

## 2. The hole theorem

*Credit.* arXiv:2610.11010 (item D2) already shows the central zero for any **rotation-invariant** EFG law whose density is bounded and nonzero at U = 0: f(R) ∝ R⁴ and D(ν) ∝ |ν−ν₀|⁴ near ν₀ (an asymptotic statement). It also states (item D3) that a finite central value needs effectively 1D total EFG statistics or a distribution of isomer shifts.
*New here.* Theorem 2.1 drops rotation invariance, fixes the polarization, and gives an explicit non-asymptotic bound with the exact constant c_min. Corollary 2.3 shows that an *independent* tensor EFG, of any law, cannot fill the zero.

**Theorem 2.1 (central zero survives any independent tensor disorder).** Let U have a probability density on ℝ⁵ that is bounded by P_max. No isotropy is needed. Fix any light polarization. Then the fraction of the quadrupole line within ±δ of ν₀ obeys

  **μ([ν₀−δ, ν₀+δ]) ≤ P_max · (8π²/15) · (δ / (κ c_min))⁵.**

*Proof.* For any fixed U, every branch satisfies |ν_{s,n}| ≥ κ c_min |U| (Lemma 1.2).
The weights for a fixed polarization still sum to 1, because Σ|⟨e|T|g⟩|² is a trace and does not depend on the basis [S1.1].
So the mass within ±δ is at most Pr(|U| ≤ δ/(κc_min)) ≤ P_max · Vol(B⁵) · (δ/(κc_min))⁵, and Vol(B⁵) = 8π²/15 [S6.1]. ∎

**Corollary 2.2 (5D Cauchy).** For the dilute-point-defect law of arXiv:2610.11010 (its eq. for P(U)), P_max = P(0) = 2/(π³γ₃⁵). So the mass within ±δ is at most (16/15π)(δ/(c_min ν₃))⁵ [S6.2–S6.3].
The exact small-ν law is D(ν) = (8/3π) Λ ν⁴/ν₃⁵ with Λ = E_τ Σ W A⁻⁵ = 2.3155×10⁵ [S8.4]. (The ν⁴ law is item D2 of arXiv:2610.11010; the constant Λ is new.)

**Corollary 2.3 (robustness).** Let U = U_pd + U_x, where U_pd is the point-defect (Cauchy) part and U_x is *any* independent tensor EFG. U_x may be a uniform strain, Gaussian random strain, the field of extended defects, or a law concentrated on a line. The density of U is P_pd ∗ law(U_x), and its sup is at most sup P_pd.
So Theorem 2.1 still holds, with the *point-defect* ν₃ alone.
**An extra tensor EFG cannot fill the hole.** It can only (i) spread the outer line, which lowers the peaks, and (ii) move weight away from ν₀.

arXiv:2610.11010 notes that an additional tensor EFG "cannot be represented by this kernel and must instead be included before diagonalization" (item D4). Corollary 2.3 does this, at the level of the hole's existence.
Only these mechanisms can fill the center:
- (a) a scalar, frequency-space broadening. Examples: a distribution of isomer shifts, temperature or hydrostatic-pressure gradients, laser or transit kernels. (The isomer-shift route and the instrumental/homogeneous kernel are stated in arXiv:2610.11010, items D3–D4.)
- (b) an EFG law with *unbounded* density at U = 0, which means no 5D point-defect component at all. (This is the "effectively 1D total EFG statistics" route of arXiv:2610.11010, item D3. New here: it works only if the point-defect component is absent or not independent; an independent extended-defect field added to point-defect disorder does not fill the zero.)
- (c) a scalar shift that is correlated with U;
- (d) other centers that overlap the O-center line.

Theorem 2.1 holds for the exact anisotropic cubic response as well, because it uses only P_max.

---

## 3. Certified dip contrast (isotropic 5D Cauchy + Lorentzian scalar kernel)

Observed line: D_obs = D ∗ K_w, where K_w is a Lorentzian of FWHM 2w. Contrast C = 1 − D_obs(ν₀)/max D_obs.
Lemma 1.4 gives the cumulative function M(t) = μ{|ν| ≤ t} = ∫₀¹dτ Σ W F_R(t/A), with the closed form
F_R(x) = (16/3π)[3θ/8 − sin2θ/4 + sin4θ/32], θ = arctan x.
We bracket M(t) on 48 τ-cells. The root brackets are exact rational bisections at rational τ nodes [S7.1]. Branch monotonicity puts the extremes of W and A at the cell ends.
Then:
- D_obs(ν₀) = ∫ M(t)(−K'(t)) dt gives an upper (or lower) bound for the center;
- the average of D_obs over a window gives a lower bound for the peak;
- a grid with a Lipschitz bound gives an upper bound for the peak.

All sums use outward-rounded intervals [S7.2–S7.4].

| kernel FWHM / ν₃ | certified contrast | numerical value (eq. 1) |
|---|---|---|
| 0.002 | ≥ 0.985 | — |
| 0.005 | ≥ 0.963 | — |
| 0.010 | ≥ 0.924 | 0.968 (at ν₃ = 1.63 MHz) |
| 0.020 | ≥ 0.846 | 0.891 |
| 0.050 | ≥ 0.624 | 0.732 |
| 0.300 | **≤ 0.268** | 0.091–0.096 |

The bounds are certified only at the listed widths. We did not prove that C is monotone in w.

---

## 4. What the published X2 / S1 data imply

From arXiv:2604.16640 (X2, n_Th = 6.6×10¹⁸ cm⁻³):
- Table 1 gives O-center FWHM 1062(37) kHz. It was taken with the comb-locked VUV laser, whose linewidth is "in the order of 300 kHz". The D-center lines in the same table are 339–472 kHz wide and Voigt-shaped.
- Fig. 4 shows the O-center with the cavity-stabilized laser (≲10 kHz). The width is 1.1(1) MHz, and "no quadrupole structure is observed". The data were fit with a *one-dimensional* Cauchy law for V_zz at fixed η. That law has unbounded density on a line through U = 0, so by §2 it is exactly the kind of law that has no hole.

The numbers below come from eq. (1) [S11] and from the scratch scripts `scratch/mix.py`, `scratch/needk.py` and `scratch/combk.py`. For each case we fit the outer FWHM to 1.062 MHz.

| model of the tensor disorder | kernel | ν₃ (MHz) | dip contrast |
|---|---|---|---|
| 5D Cauchy | Lorentz 10 kHz | 1.633 | 0.968 |
| 5D Cauchy | Lorentz 300 kHz | 0.983 | 0.091 |
| 5D Cauchy + equal Gaussian (σ=γ) | Lorentz 10 kHz | — | 0.981 |
| pure isotropic Gaussian (Czjzek) | Lorentz 10 kHz | — | 0.986 |

Scalar-kernel FWHM needed to push the contrast down to 0.10 at the observed width.
The point-defect-only row reproduces the ≈ 0.28–0.36 MHz kernel bound of arXiv:2610.11010 (item D4); it is not new. The three rows with Gaussian tensor disorder are new.
Reproduce with `python3 -I -B scratch/needk.py` (any working directory; stdlib only; it loads `scratch/mix.py` by file path). Its output is `scratch/needk.out`. The kernel FWHM is bisected on [0.1, 0.6] MHz in 9 steps (resolution 0.001 MHz); at each probe the ν-scale is refitted to the 1.062 MHz outer FWHM.

| tensor disorder | Lorentz kernel | Gauss kernel |
|---|---|---|
| 5D Cauchy (point defects only) | 0.293 MHz | 0.344 MHz |
| Cauchy + Gaussian, σ = γ | 0.361 MHz | 0.398 MHz |
| Cauchy + Gaussian, σ = 4γ | 0.401 MHz | 0.424 MHz |
| pure Gaussian | 0.437 MHz | 0.452 MHz |

Conclusions:

1. **The comb-set value (Table 1) is a weak test of the dip. Whether its kernel fills the dip depends on the model.**
   The comb-locked VUV linewidth is "in the order of 300 kHz" (arXiv:2604.16640, Methods). The D-center lines in the same table are 339–472 kHz wide; this is an upper bound on the kernel.
   Dip contrast at the fitted 1.062 MHz outer FWHM, for kernel FWHM 0.30, 0.34 and 0.47 MHz (`scratch/combk.py`, output `scratch/combk.out`; not certified):

   | tensor disorder | Lor 0.30 | Lor 0.34 | Lor 0.47 | Gau 0.30 | Gau 0.34 | Gau 0.47 |
   |---|---|---|---|---|---|---|
   | 5D Cauchy (point defects only) | 0.091 | 0.046 | 0.000 | 0.222 | 0.108 | 0.000 |
   | Cauchy + Gaussian, σ = γ | 0.206 | 0.132 | 0.009 | 0.441 | 0.283 | 0.004 |
   | Cauchy + Gaussian, σ = 4γ | 0.252 | 0.182 | 0.040 | 0.461 | 0.314 | 0.035 |
   | pure Gaussian | 0.344 | 0.259 | 0.064 | 0.617 | 0.470 | 0.063 |

   - *Point defects only.* A 0.30 MHz kernel is at the Lorentz threshold (0.293 MHz) and below the Gauss threshold (0.344 MHz). At most a shallow dip remains (contrast 0.05–0.22 for 0.30–0.34 MHz). We certify contrast ≤ 0.27 for a 0.30 ν₃ Lorentz kernel in this model (§3).
   - *Gaussian-containing models.* The thresholds are 0.36–0.45 MHz. Both 0.30 MHz and 0.34 MHz are **below all of them**. These models still predict a partial dip: contrast 0.21–0.62 at 0.30 MHz and 0.13–0.47 at 0.34 MHz.
   - Only a kernel near the upper D-center width (0.47 MHz) brings the contrast below 0.10 in all four models (≤ 0.064).

   So the comb-set spectrum cannot test the point-defect-only model. For the Gaussian-containing models it could show a partial dip, if the true kernel is ≲ 0.34 MHz. Table 1 gives a single-feature fit without residuals or SNR, so we draw no conclusion from it.
   (Revision 1 said the comb kernel fills the dip "in every model". That was wrong for the Gaussian-containing models.)
2. **The narrow-laser spectrum (Fig. 4) is the test.** Suppose tensor disorder alone sets the width and the scalar kernel is ≲10 kHz. Then the contrast is certified ≥ 0.92 in the isotropic Cauchy model, and it is ≈0.97–0.99 numerically in all mixtures.
   If the dip is really absent at that resolution, then either a scalar broadening of **≥ 0.29 MHz FWHM** exists, or mechanism (b)–(d) of §2 acts.
   The ≥ 0.29–0.34 MHz figure for point defects only is the ≈ 0.28–0.36 MHz bound of arXiv:2610.11010 (item D4), reproduced.
   New: adding Gaussian tensor disorder makes the requirement *stricter* (0.36–0.45 MHz). It does not relax it.
   The paper gives no SNR or residuals for Fig. 4, so we cannot say how strongly the data exclude a dip.
3. *Credit.* arXiv:2610.11010 already infers that spatially extended defects explain the missing dip, through isomer-shift broadening or a 1D EFG (item D5). The points below only support that inference; they are not a new conclusion.
   Scalar broadening from dilute point defects is weak at first order. The O_h site has inversion symmetry, so there is no linear response to the electric field E. The EFG of an external charge is traceless (Laplace). The strain of a center of dilatation is pure shear in an isotropic continuum.
   So the leading scalar terms are quadratic, for example ∝ |E|². For random charges, E is Holtsmark-distributed with scale ∝ n^{2/3}, so this term is *one-sided* and scales ∝ n^{4/3}.
   *This item is a heuristic, not a theorem.* It suggests that the ≳0.3 MHz scalar kernel, if real, comes from extended defects with hydrostatic strain (edge dislocations, inclusions, growth bubbles), from macroscopic gradients, or from overlapping centers. It probably does not come from dilute point defects.
4. The contrast depends only on (kernel width)/ν₃. A crystal with lower n_Th does not show the hole more easily unless the scalar kernel falls as well. The S1 crystal (Th 83× lower, width only 24% smaller) shows that the width is background-dominated. (This comparison and its conclusion are made in arXiv:2610.11010.)

---

## 5. Resolution targets in strain and stress units

Gradient-elastic convention for an O_h site: V_zz = S₁₁(ε_zz − (ε_xx+ε_yy)/2), V_xy = 2S₄₄ε_xy. Uniaxial stress σ along n [S9.1–S9.3]:
- [100]: axial, V_zz = S₁₁(s₁₁−s₁₂)σ, η = 0;
- [111]: axial along [111], V_zz = (2/3)S₄₄s₄₄σ, η = 0;
- [110]: eigenvalues −2A, A+B, A−B with A = S₁₁(s₁₁−s₁₂)σ/4 and B = S₄₄s₄₄σ/2. So η measures S₄₄/S₁₁.

Illustrative magnitudes use |S| = (1−γ_∞)G with 1−γ_∞ = 178.5 and G = 13.3–18.9 V/Å² (shell-model values quoted in arXiv:2610.11010). The stress patterns and targets in this section are new (item N8). That paper's normalization may differ from ours by a factor of order 1.
CaF₂ elastic constants: c₁₁ = 165, c₁₂ = 46, c₄₄ = 33.9 GPa.
- ν_Q ≡ eQ_gV_zz/h ≈ **18–25 kHz per microstrain** (E_g-type deviatoric strain).
- [100] stress: ν_Q ≈ 0.15–0.21 MHz/MPa. [111] stress: ν_Q ≈ 0.35–0.50 MHz/MPa.
- The published bound |V_zz| < 0.1 V/Å² gives uniform deviatoric strain ≲ (3–4)×10⁻⁵.
- Gaussian random strain (Theorem 1.5): σ_ν ≈ 2.2–3.1 kHz per microstrain rms (axial-equivalent) [S9.5].
  The pure-Gaussian (Czjzek) tensor line is a doublet with a central zero, not a Gaussian profile. Its outer FWHM is **2.03 σ_ν**, not 2.355 σ_ν [S11.6].
  So a 1.1 MHz FWHM from Gaussian strain alone needs **ε_rms ≈ 170–240 µε** (computed: 172–245 µε at 1.1 MHz; 166–237 µε at the Table-1 value 1.062 MHz) [S11.6].
  (Revision 1 used 2.355 σ_ν and gave 150–210 µε. That value was wrong.)
- Uniform EFG U₀ with |U₀| ≫ γ₃ (for example from applied stress), on top of Cauchy disorder: a 1D projection of the 5D Cauchy law is a 1D Cauchy law with the same γ₃. At axial U₀ the gradient of each line is purely radial (η enters at second order). So each line is a Lorentzian at κ|U₀|a_k with **HWHM = ν₃|a_k(η=0)|** (first order in γ₃/|U₀|).
  Lines at η = 0, with (a, W): (−0.1075, 1/3), (−0.0925, 1/5), (0.0575, 3/10), (0.1925, 2/15), (0.3425, 1/30).
  With separation > sum of HWHMs as the criterion, the first new feature (0.0575 | 0.1925) appears at |U₀| ≳ 1.85γ₃.
  For X2 (γ₃ ≈ 0.109 V/Å²) this means V_zz ≳ 0.40 V/Å², or **≈ 14–20 MPa along [100] or ≈ 6–9 MPa along [111]**.
  The pair (−0.1075, −0.0925) is split only by (3/10 − r/2)ν_Q = 0.015ν_Q [S5.3]. It needs |U₀| ≳ 13γ₃.
- Without disorder and with a 10 kHz kernel, a uniform strain is resolved (smallest strong gap 0.135ν_Q) for ν_Q ≳ 75 kHz, i.e. ≈ 3–4 µε.

**Suggested experiment.** Use the cavity laser (≲10 kHz) and SNR ≥ 30. Then:
(i) look for the dip at ν₀ ± 0.1 MHz, where the certified contrast is ≥ 0.9 for a tensor-only model;
(ii) apply 5–20 MPa along [111] and [100]. The O_h assignment predicts axial patterns with the fixed ratios a_k above. The [111]/[100] ratio of ν_Q is S₄₄s₄₄/(1.5 S₁₁(s₁₁−s₁₂)). This also calibrates S₁₁ and S₄₄.

---

## 6. Open gaps (honest list)

- No new data. Whether the narrow-laser O-center line shows the dip is still an experimental question.
- §3 and §4 use the *isotropic* 5D response. The exact cubic response changes the peak spacing by ≲8% (arXiv:2610.11010 Monte Carlo). Theorem 2.1 does not need isotropy.
- The dilute limit (5D Cauchy) is an idealization. A finite lattice gives a law without a density. Theorem 2.1 needs a bounded density.
- The interval arithmetic assumes that libm `atan/sin` are accurate to a few ulps (we widen by 4–64 ulps). The roots are bracketed exactly.
- §4 tables are non-certified quadrature (S11, `scratch/mix.py`, `scratch/needk.py`, `scratch/combk.py`). The kernel-requirement scan and the comb-kernel contrasts are not in `verify_all.py` because of run time; the scripts reproduce them standalone.
- The absolute strain maps of §5 depend on S₁₁ and S₄₄ for Th⁴⁺ in CaF₂. These are not measured. The normalization of G in the source is uncertain to a factor of order 1.
- The heuristic in §4 item 3 is not proved.
