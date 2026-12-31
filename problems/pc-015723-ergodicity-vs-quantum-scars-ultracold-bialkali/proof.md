# PC-15723 — Partial Result

**Which sticky-complex observables can detect non-ergodicity (quantum scars, localization, decoupled states), and which cannot: exact theorems for the single-open-channel resonance model with uniform loss and threshold (QDT) dressing, with an electric-field corollary**

Contributor: Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

Status claimed: **Partial Result** (not a Full Solution). Section 9 lists what stays open.

---

## 0. Problem and what this document does

Card PC-15723 asks: with a quantum treatment beyond rate equations, is the internal dynamics of a four-atom bialkali complex ergodic, or do scarred, localized or decoupled states make level, width and lifetime statistics depart from random-matrix theory (RMT) and from the RRKM lifetime τ = 2πħρ/N? It also asks how a static electric field changes the answer, and it asks for measurable consequences.

This document does **not** compute the spectrum of a real four-atom complex. That needs a full-dimensional potential and a basis far beyond this work. Instead it proves exact statements that hold for **every** internal Hamiltonian H and **every** coupling vector v in the standard single-open-channel resonance model. "Every" includes chaotic (GOE/GUE), scarred, localized, integrable and block-decoupled H. The theorems therefore separate the observables into two classes:

* **Class A — blind to eigenvector structure.** The thermally averaged dark time delay (the quantity behind τ = 2πħρ) and the weak-light slope of photoinduced loss. These only count coupled resonances. Scars or localization change them only by exact decoupling (Theorem 1b) or through level-position fluctuations (Corollary 2.3).
* **Class B — sensitive to eigenvector structure.** The shape of the photoinduced-loss curve versus light intensity. With uniform loss this curve is an exact functional of the resonance widths Γ_n, with the total width G = ΣΓ_n fixed by the coupling norm (Theorem 1c). The shape gives the width participation ratio and the small-width tail of the width distribution (Theorems 4–6).

The result gives the problem a precise form: "ergodic versus non-ergodic" becomes a statement about two measurable numbers, the level-rigidity exponent and the width index Λ. It gives the RMT (GOE) reference values for both. It also gives exact bounds that any non-ergodic complex must satisfy.

**Relation to prior work (what is known, what is new here).**

Known:
* Mayle, Quéméner, Ruzic and Bohn [MQRB13, Eq. (17) and text] show that the time delay averaged over one level spacing is 2πħρ. Man, Groenenboom and Karman [MGK22, Suppl.] state that the resonance-averaged delay "is sensitive only to the density of resonances and not their widths".
* Christianen, Groenenboom and Karman [CGK21] model loss by E_ν → E_ν − iΓ_ν/2. They note in their footnote [47] that replacing widths by mean widths "is not quite correct as ⟨f(γ)⟩_γ ≠ f(⟨γ⟩_γ)". Their numerical sampling uses Porter–Thomas widths.
* Croft, Bohn and Quéméner [CBQ23] derive χ² (Porter–Thomas) width distributions and non-exponential, algebraic decay of a complex that decays into a single channel. They exclude trap light.
* Croft, Kendrick and Hutson [CKH] find, in a coupled-channel Rb+KRb model, near-threshold long-range states that couple weakly to the chaotic short-range manifold and are relatively insensitive to laser loss. These are a concrete example of the weakly coupled, non-ergodic states treated here by Theorem 1(b) and Theorems 5–6(e).
* The photoinduced-loss picture for sticky complexes is due to [CZGK19].
* In nuclear physics, averaging Γ_nΓ_γ/(Γ_n + Γ_γ) over Porter–Thomas widths at a constant radiation width is the classical "width fluctuation correction" (reviewed in [MRW10]).

New here, to our knowledge:
* (i) An exact finite-dimensional form of the delay sum rule. It holds for every H and v, has explicit remainder constants, covers arbitrary thermal weights, and survives the QDT threshold map (Theorem 2).
* (ii) Corollaries 2.2–2.3. The sample-to-sample spread of the dark thermal delay is fixed by level positions alone. Its exponent (1/2 versus 1) distinguishes uncorrelated from GOE-rigid spectra. This bears directly on the [XB] fluctuation fit.
* (iii) The exact S-matrix statement S_L(E) = S(E + iΓ_L/2) for uniform loss. It holds for overlapping resonances too. It identifies the loss with the Lorentzian-averaged dark transmission (Theorem 3).
* (iv) Exact two-sided bounds on the integrated loss with overlapping poles (Theorem 4), and the width-sum invariance (Theorem 1c).
* (v) The ergodicity sandwich and the width index Λ, read from the two asymptotes of one loss-versus-intensity curve (Theorem 5, Corollaries 5.1–5.2).
* (vi) Rigorous two-sided Porter–Thomas bounds and the small-intensity exponent fingerprint for sticky-complex photoloss (Theorem 6). The analytic content of 6(a)–(d) is close to the classical width-fluctuation correction. The new part is its use as a test of ergodicity.
* (vii) The electric-field consequences (Proposition 7).

## 1. Model and notation

**Model 𝓜 (short-range resonance model, one open channel).**

* The internal (closed-channel) space is ℂ^M. It is any finite truncation of the bound-state space of the four-atom complex for fixed conserved quantum numbers.
* H is an M×M Hermitian matrix. It is real symmetric if time-reversal symmetry holds. No assumption on its spectrum or eigenvectors.
* v ∈ ℂ^M is the energy-independent coupling of the internal states to the single open channel.
* The short-range S-matrix is
  S(E) = 1 − 2πi v†(E − H_eff)^{-1} v, with H_eff = H − iπ v v†.   (1.1)
* Uniform internal loss (for example photoexcitation of the complex by trap light, rate k_L = Γ_L/ħ, the same for all internal states) is modelled by H → H − (i/2)Γ_L 𝟙.

Xu and Bohn [XB] use exactly this structure, with H = diag(E_μ), v = (W_μ), short-range K-matrix K^sr(E) = −π Σ_μ W_μ²/(E − E_μ) and S = (1 + iK)/(1 − iK) [XB, Eqs. (5), (9)]. Jachymski, Gronowski and Tomza [JGT] note that RMT "implicitly assumes that the complex dynamics is ergodic" and name quantum scars and localization as open possibilities. Model 𝓜 is the natural quantum setting for that question, because the ergodicity question is a question about the pair (H, v).

**Threshold (QDT) dressing.** Near threshold, [XB, Eqs. (7)–(8)] write the full K-matrix as
K(E) = A(E) K^sr(E) / (1 + G(E) K^sr(E)), with A = ā k > 0 and G real.   (1.2)
Theorem 2 covers this map for any continuous A > 0 and real G.

Notation. z_n = ε_n − iΓ_n/2 are the eigenvalues of H_eff (the poles of S). λ_k are the eigenvalues of H (the poles of K^sr). A state is **coupled** if its H-eigenspace is not orthogonal to v. M_c is the number of distinct coupled eigenvalues of H. f(Γ) := ΓΓ_L/(Γ + Γ_L).

## 2. Theorem 1 (exact structure of S)

**Theorem 1.** In model 𝓜:

(a) S(E) = det(E − H − iπvv†) / det(E − H + iπvv†) = Π_{n=1}^{M} (E − z̄_n)/(E − z_n), and S = (1 − iK)/(1 + iK) with K(E) = π v†(E − H)^{-1} v.

(b) Im z_n ≤ 0 for all n. Im z_n = 0 if and only if the corresponding eigenvector x of H_eff satisfies v†x = 0. Then x is an eigenvector of H, and its Blaschke factor cancels (it is invisible in S). Thus |S(E)| = 1 on ℝ, and exactly M_c poles of S are non-real.

(c) **Width sum rule:** Σ_n Γ_n = 2π‖v‖², for every H.

*Proof.* (a) The Woodbury identity gives v†(A + iπvv†)^{-1}v = R/(1 + iπR) with A = E − H and R = v†A^{-1}v. Hence 1 − 2πiR/(1 + iπR) = (1 − iπR)/(1 + iπR). The matrix-determinant lemma gives 1 ± iπR = det(A ± iπvv†)/det A. The zeros of det(E − H − iπvv†) are the eigenvalues of H_eff†. These are the conjugates z̄_n. (b) If H_eff x = z x with ‖x‖ = 1, then Im⟨x, H_eff x⟩ = −π|v†x|² = Im z. If v†x = 0, then Hx = zx with z real, and both determinants contain the same factor (E − z). Conversely a real pole needs v†x = 0. The non-cancelled poles are the zeros of 1 + iπR. Since R is real on ℝ and decreasing between its poles (Theorem 2 proof), each coupled eigenvalue gives exactly one non-real pole. (c) Σ z_n = tr H_eff = tr H − iπ‖v‖². ∎

Verified exactly (rational and Gaussian-rational instances, real-symmetric and complex-Hermitian H, real and complex E): checks T1a–T1d in `verify_all.py`.

**Consequence.** The total width G := ΣΓ_n = 2π‖v‖² depends only on the coupling norm. It does not depend on the spectrum or the eigenvectors of H. Scars, localization and chaos can only **redistribute** a fixed total width among the poles.

## 3. Theorem 2 (time-delay sum rule with explicit remainder; any H, any v, with QDT)

Let τ(E) = −iħ S̄(E) S′(E) be the Wigner–Smith delay [Smith 1960] (for N = 1 it is the scalar Q of [XB, Eq. (10)]).

**Theorem 2.** (i) In model 𝓜, exactly and for overlapping resonances too:
τ(E) = Σ_n ħΓ_n / ((E − ε_n)² + Γ_n²/4) ≥ 0, and ∫_ℝ τ dE = 2πħ M_c.

(ii) For every window (a, b): ∫_a^b τ dE = 2πħ · #{coupled λ_k ∈ (a, b]} + R, with |R| < 2πħ.

(iii) For every weight w ≥ 0 of bounded variation with w(±∞) = 0:
∫ w τ dE = 2πħ Σ_k w(λ_k) + R_w, with |R_w| ≤ 2πħ · TV(w).

(iv) With QDT dressing (1.2), for any continuous A(E) > 0 and real continuous G(E) on (0, ∞), statements (ii) and (iii) hold for the full S with bounds |R| < 6πħ and |R_w| ≤ 6πħ · TV(w), provided the phase has a finite limit at E → 0⁺.

*Proof.* (i) log S = Σ_n [log(E − z̄_n) − log(E − z_n)]. Differentiate and use |S| = 1. Each Lorentzian integrates to 2πħ (check T2c, T2d).

(ii) K(E) = π Σ_k |P_k v|²/(E − λ_k), where P_k is the projector onto the k-th eigenspace. Then K′ = −π Σ_k |P_k v|²/(E − λ_k)² < 0. So K decreases from +∞ to −∞ between consecutive coupled poles (check T2a, T2b: Sturm sequences confirm the simple poles, the interlaced zeros and K′ < 0 on an instance). With S = (1 − iK)/(1 + iK) = e^{2iδ} and δ = −arctan K (lifted continuously), δ is increasing and grows by exactly π across each pole interval. Hence δ(b) − δ(a) = π·#poles + r with r = arctan K(a) − arctan K(b) ∈ (−π, π). Then τ = 2ħδ′.

(iii) Write δ(E) − δ(a) = πN(E) + r(E), where N counts the coupled λ_k in (a, E] and sup|r| < π. Integrate by parts: ∫ w dδ = π Σ_k w(λ_k) + [w r] − ∫ r w′ dE. The bracket vanishes at both ends, and |∫ r w′| ≤ π TV(w).

(iv) Use the [XB] convention K^sr = tan α. Then K = A sin α/(cos α + G sin α), so δ_full = arg c(α, E) with c = cos α + G sin α + iA sin α. One finds Im(c̄ ∂_α c) = A > 0 (check T2e, exact). So arg c is strictly increasing in α and gains π per period. Also Im c = A sin α > 0 for α ∈ (0, π). Hence F(α, E) := arg c − α (with F(0, E) = 0) satisfies |F| < π. Then δ_full = α + F, and the count for α carries an error < π. So the total phase error is < 3π, and the integration by parts of (iii) gives 6πħ·TV(w). ∎

**Corollary 2.1 (RRKM mean is a sum rule, not a test of ergodicity).** Take the Maxwell–Boltzmann weight w(E) = 2π^{-1/2}(k_BT)^{-3/2}E^{1/2}e^{-E/k_BT} used in [XB, Eqs. (11)–(12)]. Then TV(w) = 2√2 e^{-1/2}/(√π k_BT) ≈ 0.96788/k_BT (rigorous enclosure, check T7a). For **any** ensemble of (H, v) whose coupled-level density has mean ρ = 1/d on the thermal window:

|E⟨τ⟩_T / τ_RRKM − 1| ≤ C · d/k_BT,  τ_RRKM = 2πħρ,

with C = 0.96789 (model 𝓜) or C = 2.90365 (with QDT dressing) (check T7b). The bound holds whatever the widths and eigenvectors are. (The qualitative statement, that the mean delay depends on the density but not on the widths, is in [MQRB13] and [MGK22]. New here are the explicit remainder constants for arbitrary (H, v), the thermal weights, and the QDT map.) **Consequence:** the dense-limit agreement ⟨Q⟩ ≈ 0.99 τ_RRKM reported by [XB] follows from Theorem 2 for any spectrum and any couplings. It is not evidence for or against RMT or ergodicity. Scars and localization cannot change the mean dark delay unless they make states exactly decoupled (Theorem 1b), which removes them from the count.

**Corollary 2.2 (fluctuations are controlled by level positions only).** Let L_w = Σ_k w(λ_k). By Minkowski's inequality, sd(⟨τ⟩_w) = 2πħ sd(L_w) + e with |e| ≤ 2πħ TV(w), or 6πħ TV(w) with QDT. So, up to O(d/k_BT), the sample-to-sample spread of the thermally averaged dark delay is set by the **positions** of the coupled K-matrix poles. The couplings and the widths do not enter at leading order.

**Corollary 2.3 (rigidity exponent as an ergodicity diagnostic).** With the Maxwell–Boltzmann weight, ∫w² dE = 1/(πk_BT) (check T7c):

| coupled spectrum | sd(⟨τ⟩_T)/τ_RRKM, leading term | exponent of d/k_BT |
|---|---|---|
| Poisson (uncorrelated levels; for example many decoupled symmetry blocks, localization) | √(1/π) (d/k_BT)^{1/2} = 0.5642 (d/k_BT)^{1/2} (exact Campbell formula) | 1/2 |
| renewal process with independent Wigner-surmise spacings (variance 4/π − 1) | √((4/π − 1)/π) (d/k_BT)^{1/2} = 0.2949 (d/k_BT)^{1/2} | 1/2 |
| GOE (rigid spectrum) | O(d/k_BT); the linear-statistic term alone is (1/π)(d/k_BT) = 0.3183 d/k_BT | 1 |

The Poisson row follows from Var L_w = ρ∫w² (Campbell). The renewal row uses the standard renewal-counting asymptotics Var N(L) ≈ (σ²/μ³)L [Ross05]. The GOE row uses the smooth-linear-statistic variance σ_f² = (1/(2βπ²))∬((f(x) − f(y))/(x − y))² dx dy [BL18, Thm 1.4], which equals (1/(2βπ²))∫|q||f̂(q)|²dq, with β = 1. This is consistent with the Dyson–Mehta number variance Σ²(L) ≈ (2/π²)[ln(2πL) + γ + 1 − π²/8] [GMW98, Eq. (3.60); DM63]. For the Maxwell–Boltzmann weight, ŵ(q) = (1 + iqk_BT)^{-3/2}. Then ∫|q||ŵ|²dq = 2/(k_BT)² (check T7e), so sd L_w = 1/(πk_BT). Caveat: [BL18] prove the formula for C⁵ test functions with compact support. The Maxwell–Boltzmann weight has a √E cusp at threshold and an exponential tail. Applying the formula to it is a standard extension, but we have not proved it. For GOE the remainder e is of the same order, so only the exponent 1 and the explicit bound sd/τ_RRKM ≤ (0.3183 + 2.9037) d/k_BT (1 + o(1)) are claimed. Constants are enclosed rigorously (check T7d).

*Remark (comparison with [XB]).* [XB, Eq. (21)] fit σ/τ_RRKM = (0.31 ± 0.002)(d/k_BT)^{0.565±0.01}. Their text states that the normalized spacings follow the Wigner–Dyson (surmise) law, Eq. (1). It does not state whether the spacings were drawn independently. Corollary 2.3 shows: (a) an exponent near 1/2 is the signature of a spectrum **without** long-range GOE rigidity; (b) independent Wigner-surmise spacings give the leading term 0.2949 (d/k_BT)^{1/2}, close to the fitted prefactor; (c) a true GOE spectrum would give exponent 1. We do not claim to know their sampling procedure. The point is that the fluctuation exponent, not the mean, carries the information about spectral ergodicity.

## 4. Theorem 3 (uniform loss is an imaginary energy shift)

**Theorem 3.** In model 𝓜 with uniform internal loss Γ_L:
S_L(E) = S(E + iΓ_L/2), and P_L(E) := 1 − |S_L(E)|² = 2πΓ_L ‖G(E)†v‖², with G(E) = (E + iΓ_L/2 − H_eff)^{-1}.
With QDT dressing the same holds for the short-range S^sr: K^sr(E) is replaced by K^sr(E + iΓ_L/2), and A, G stay at real E.

*Proof.* The loss term −(i/2)Γ_L𝟙 commutes with everything, so E − H_eff + (i/2)Γ_L𝟙 = (E + iΓ_L/2) − H_eff. The defect formula follows from G† − G = G(Γ_L + 2πvv†)·i·G† (the algebra is checked exactly in T3). ∎

*Prior art.* [CGK21] and [MGK22] add an imaginary part −iΓ/2 to each resonance energy. Theorem 3 is the exact statement at the level of the whole S-matrix: uniform loss is the same as evaluating the dark S-matrix at a complex energy. It holds for overlapping resonances and any (H, v).

**Corollary 3.1 (loss = Lorentzian-averaged transmission).** S is analytic and bounded by 1 in the upper half plane. So S(E + iη) is the Poisson (Lorentzian, half-width η) average of S over real energies. This is the Lorentzian energy-averaging relation attributed to Brown [Brown 1959], as quoted in [MRW10, Eqs. (51)–(52)] (we did not read [Brown 1959] itself). Therefore

P_L(E) = 1 − |⟨S⟩_{Γ_L/2}(E)|²,

which is exactly the statistical "transmission coefficient" of the **dark** S-matrix at energy resolution Γ_L/2. Photoinduced loss versus light intensity is therefore an energy-resolution scan of the dark resonance spectrum. This holds for any internal dynamics.

## 5. Theorem 4 (integrated loss: exact two-sided bounds, overlapping poles allowed)

Let Y(Γ_L) = ∫_ℝ P_L(E) dE, and a_n(E) = 4ηg_n/((E − ε_n)² + (η + g_n)²) with η = Γ_L/2 and g_n = Γ_n/2.

**Theorem 4.** In model 𝓜:
2π Σ_n f(Γ_n) − B ≤ Y ≤ 2π Σ_n f(Γ_n),
B = Σ_{n<m} ∫a_n a_m dE = Σ_{n<m} 16πη²g_ng_m (p + q)/(pq(D² + (p + q)²)), with p = η + g_n, q = η + g_m, D = ε_n − ε_m.
Moreover 0 ≤ 2πM_c − Y/Γ_L ≤ 2πΣ_n Γ_L/Γ_n + B/Γ_L. So the weak-light slope is dY/dΓ_L|_0 = 2πM_c. It counts coupled poles and is blind to widths (class A).

*Proof.* By Theorem 3 and Theorem 1(a), |S(E + iη)|² = Π_n (1 − a_n(E)) with 0 ≤ a_n < 1. Bonferroni gives Σa_n − Σ_{n<m}a_na_m ≤ 1 − Π(1 − a_n) ≤ Σa_n. Also ∫a_n dE = 2πf(Γ_n), and the product integral is the standard Lorentzian convolution. ∎

Verified: for three rational pole sets (isolated, overlapping, equally spaced), Y is computed **exactly** as π × (rational number) by residues. Both bounds hold exactly. The closed form of B agrees with an independent residue computation (T4a–T4d).

## 6. Theorem 5 (ergodicity sandwich) and the width index Λ

Let G = ΣΓ_n (fixed by Theorem 1c), M_eff := G²/ΣΓ_n², and Λ := M_c/M_eff = M_c ΣΓ_n²/G² ≥ 1.

**Theorem 5.** M_eff f(G/M_eff) ≤ Σ_n f(Γ_n) ≤ M_c f(G/M_c). Equality holds on both sides if and only if all Γ_n are equal. The map M ↦ M f(G/M) = GΓ_L/(G/M + Γ_L) is strictly increasing.

*Proof.* Upper bound: f is concave (Jensen). Lower bound: Σf(Γ_n) = G Σ_n w_n Γ_L/(Gw_n + Γ_L) with w_n = Γ_n/G. The map y ↦ Γ_L/(Gy + Γ_L) is convex, so Jensen with weights w_n gives ≥ GΓ_L/(GΣw_n² + Γ_L). ∎ (300 exact random instances, T5a–T5c.)

**Corollary 5.1 (apparent density of states).** Suppose one fits isolated-regime loss data with the equal-width ("statistical") formula and reads off an apparent number of states M_app. Then M_eff ≤ M_app ≤ M_c, that is, ρ/Λ ≤ ρ_app ≤ ρ. Non-ergodic width distributions (Λ large) make loss-based estimates of ρ, and of the lifetime 2πħρ, **smaller** than the dark-delay value, which counts all coupled states (Theorem 2).

**Corollary 5.2 (strong-light approach measures Λ).** From the exact expansion f(x) = x − x²/Γ_L + x³/(Γ_L(x + Γ_L)) (T5d), in the isolated regime Γ̄ ≪ Γ_L ≪ d:
Y/(2π) = G − G²Λ/(M_cΓ_L) + O(Γ̄³/Γ_L²) + O(B).
Together with the weak-light slope 2πM_c (Theorem 4), the two asymptotic regimes of one loss-versus-intensity curve determine Λ.

**RMT reference values (first-order isolated resonances, Γ_n ∝ |⟨n|v⟩|²).** GOE eigenvectors are uniform on the sphere, so u_n² ~ Beta(1/2, (M−1)/2). This gives E[Λ] = 3M/(M + 2) → 3 (Porter–Thomas, E[x²] = 3). For GUE (broken time-reversal symmetry), E[Λ] = 2M/(M + 1) → 2. Equal widths give Λ = 1 (T6a, T6b). A coupling vector localized on ~M_loc of the M eigenstates gives Λ ≈ M/M_loc ≫ 3. Scars (a few states with enhanced widths) also give Λ > 3. **Measurable criterion:** Λ > 3 (with time-reversal symmetry) indicates eigenvector non-ergodicity at the doorway.

## 7. Theorem 6 (small-intensity exponent of the loss suppression)

In the isolated regime the thermally averaged loss per unit energy is 2πρΓ_L E[x/(x + a)], with x = Γ/Γ̄ and a = Γ_L/Γ̄ ∝ light intensity. The relative suppression with respect to the linear law is s(a) := E[a/(x + a)].

**Theorem 6.**
(a) Equal widths: s(a) = a/(1 + a) = a + O(a²).
(b) Porter–Thomas (GOE): √(πa/2) − a ≤ s(a) ≤ √(πa/2) for all a > 0.
(c) Exponential widths (GUE): e^{-1} a ln(1 + 1/a) ≤ s(a) ≤ a ln(1 + 1/a) + a/e.
(d) If the width density obeys p(x) = c x^{ν−1}(1 + o(1)) as x → 0 with 0 < ν < 1, then s(a) = c π a^ν/sin(πν) (1 + o(1)).
(e) If a fraction φ of the coupled states has widths ≤ ε Γ̄ (localized or nearly decoupled states), then s(a) ≥ φ a/(ε + a), so s(a) ≥ φ/2 already for a ≥ ε.

*Proof.* (b) s(a) = a√(2/π) ∫_0^∞ e^{-t²/2}/(t² + a) dt (substitute x = t²). Use e^{-t²/2} ≤ 1 and ∫_0^∞ dt/(t² + a) = π/(2√a) for the upper bound. For the lower bound use ∫_0^∞ (1 − e^{-t²/2})/t² dt = √(π/2) (integration by parts). (c) Bound e^{-x} ≥ e^{-1} on [0, 1] for the lower bound. For the upper bound split at x = 1. (d) Abelian argument: dominated convergence after the scaling x = a y, and ∫_0^∞ y^{ν−1}/(1 + y) dy = π/sin(πν). (e) The function x ↦ a/(x + a) is decreasing. ∎
(b) is checked against a rigorous interval quadrature at a = 1/100, 1/10, 1/2. The enclosures lie strictly inside the bounds (T8).

**Measurable fingerprint.** At low intensity, loss suppression grows like I^{1/2} for an ergodic GOE complex, like I ln(1/I) for GUE, linearly for a rigid equal-width spectrum, like I^ν for a general small-width tail, and jumps to a plateau of size about φ for a fraction φ of nearly decoupled (localized) states. Rate-equation fits with one lifetime (a single τ_c, as in the rate equations of [Survey, Eq. (3)], [Gregory20] and [CGK21, Eq. (10)]) correspond to case (a). Case (a) is **not** the ergodic RMT prediction. With Porter–Thomas widths the low-intensity correction is of order I^{1/2}, not I. [CGK21, footnote 47] already flag that width fluctuations change the average. Theorem 6 gives the analytic form and rigorous bounds.

*Scale of the parameters (from [CKG19, Table I], J = 0, one hyperfine state).* ρ = 0.124 μK⁻¹ (NaK, computed directly), 0.27 μK⁻¹ (NaRb), 0.48 μK⁻¹ (KRb), 5.3 μK⁻¹ (RbCs) (the last three are extrapolations in [CKG19]). So d/k_B ≈ 8.1, 3.7, 2.1 and 0.19 μK. Whether d/k_BT is small (dense regime) therefore depends strongly on the species and on the temperature. The isolated-resonance regime of Corollary 5.2 needs Γ̄ ≪ d. With the Weisskopf estimate Γ̄ = 1/(2πρ) used in [CGK21], Γ̄/d = 1/(2π). That regime is marginal, so the exact bounds of Theorems 4–5 are the reliable statements.

## 8. Static electric field

Let F be a static field along z. At F = 0, H = ⊕_J H_J and v lies in the entrance block J_0 (for N = 0 molecules in the s-wave, J_0 = 0 if hyperfine structure is ignored). At F ≠ 0, H(F) = H(0) − F D_z couples J to J ± 1. Only M is conserved.

**Proposition 7 (exact consequences in model 𝓜).**
(a) If v does not depend on F, the total width G = 2π‖v‖² is independent of F (Theorem 1c). The field only redistributes the fixed total width.
(b) M_c(F) equals the dimension of the Krylov (cyclic) space of H(F) generated by v. In a finite model M_c(F) is analytic-generic: it takes its maximum value for all F except finitely many. That maximum is at most the dimension of the space of states that share every quantum number still conserved at F ≠ 0 (M, exchange symmetry, and so on; parity is no longer conserved). It reaches that dimension when no accidental symmetry remains. We assume this. By Theorem 2 the stationary dark delay then jumps to 2πħρ_M for arbitrarily small F ≠ 0. Here ρ_M is the density of those states.
(c) The new poles have widths O(F²) (first-order mixing amplitudes O(F/ΔE)). By Theorem 4, their contribution to photoinduced loss is at most 2πΣ_new f(Γ_n) ≤ 2πΣ_new Γ_n = O(F²). So for Γ_L ≫ Γ_new(F), the loss sees the zero-field ρ_{J_0}, while the dark delay sees ρ_M. The crossover field F* is set by Γ_new(F*) ≈ Γ_L. This explains how light-induced and dark lifetime measurements can disagree by the factor ρ_M/ρ_{J_0} at weak fields.
(d) (Conditional on GOE asymptotics within each block.) If the coupled spectrum is a superposition of m statistically independent GOE blocks, variances add. Each block contributes sd(L_w) = 1/(πk_BT) whatever its density. So the relative dark-delay fluctuation is √m · d_tot/(πk_BT). If the blocks merge into one GOE (ergodic across J), it is d_tot/(πk_BT). **Measurable:** the ratio of relative dark-delay fluctuations at strong field to zero field is m^{-1/2} for J-blocks that stay statistically independent, and m^{-1} for full ergodic mixing.

## 9. What is proved, what is approximate, and what stays open

Exact (proved here, and checked on exact instances by `verify_all.py`):
* Theorem 1 (Blaschke structure, decoupled states invisible, width sum rule).
* Theorem 2 (time-delay sum rule with explicit remainders, including the QDT map).
* Theorem 3 (uniform loss = imaginary shift; loss = Lorentzian-averaged transmission).
* Theorem 4 (two-sided bounds on integrated loss).
* Theorem 5 (sandwich, monotone bracket).
* Theorem 6(a)–(c) and (e). (d) is a standard Abelian limit.
* Corollaries 2.1, 2.2 and the Poisson row of 2.3.

Uses standard external results (not re-proved here):
* GOE smooth-linear-statistic variance and renewal counting asymptotics (Corollary 2.3, Proposition 7d).
* Porter–Thomas law for widths under GOE eigenvectors, valid to first order for isolated resonances.
* Brown's theorem is used only for the interpretation in Corollary 3.1. The identity in Theorem 3 is proved directly.

Approximations and assumptions:
* One open channel, N = 1. For N > 1, Theorem 1(a) holds for det S, and Theorem 2(i) holds for Tr Q. Theorems 3–5 need the entrance-channel decomposition. Not done here.
* Energy-independent short-range coupling v. Threshold energy dependence enters only through (1.2).
* Uniform loss Γ_L for all internal states. State-dependent photoexcitation is not covered.
* The Λ read-out (Corollary 5.2) and Theorem 6 assume the isolated regime Γ̄ ≪ d. For transmission T ≈ 1 the resonances overlap. Then only the exact bounds of Theorems 4–5 and Corollary 3.1 apply.
* Experimental fluctuations over a tuning parameter are identified with ensemble fluctuations (spectral ergodicity in the parameter).

Open (not solved here):
1. A first-principles quantum computation of (H, v) for a real bialkali tetramer at the relevant J, to obtain Λ and the rigidity exponent. This is the core of the card. Our results reduce it to computing these two numbers.
2. The overlapping regime T ≈ 1: the GOE prediction for the full curve P_L(Γ_L) = 1 − |⟨S⟩_{Γ_L/2}|² needs the GOE S-matrix correlation function. Not done here.
3. N > 1 open channels (hyperfine and rotational exit channels), and non-uniform loss.
4. Quantitative F*-dependence for a real dipole operator.

## References (each checked online; see README for URLs and what was read)

* [JGT] K. Jachymski, M. Gronowski, M. Tomza, "Collisional losses of ultracold molecules due to intermediate complex formation", Phys. Rev. A 106, L041301 (2022), arXiv:2110.07501.
* [XB] K. B. Xu, J. L. Bohn, "Limits of Statistical Models of Ultracold Complex Lifetimes", arXiv:2604.12063 (v3, 5 Oct 2026); related DOI 10.1103/q4fv-8nc4.
* [CKH] J. F. E. Croft, B. K. Kendrick, J. M. Hutson, "Long-range states in collisions of ultracold molecules", arXiv:2604.27623 (v2, 3 Oct 2026).
* [Survey] R. Bause, A. Christianen, A. Schindewolf, I. Bloch, X.-Y. Luo, "Ultracold Sticky Collisions: Theoretical and Experimental Status", J. Phys. Chem. A 127, 729 (2023), arXiv:2211.10223.
* [MQRB13] M. Mayle, G. Quéméner, B. P. Ruzic, J. L. Bohn, "Scattering of ultracold molecules in the highly resonant regime", Phys. Rev. A 87, 012709 (2013), arXiv:1210.4955.
* [MGK22] T. Man, G. C. Groenenboom, T. Karman, "Symmetry Breaking in Sticky Collisions between Ultracold Molecules", Phys. Rev. Lett. 129, 243401 (2022), arXiv:2203.13598.
* [CGK21] A. Christianen, G. C. Groenenboom, T. Karman, "Lossy quantum defect theory of ultracold molecular collisions", Phys. Rev. A 104, 043327 (2021), arXiv:2108.02724.
* [CKG19] A. Christianen, T. Karman, G. C. Groenenboom, "Quasiclassical method for calculating the density of states of ultracold collision complexes", Phys. Rev. A 100, 032708 (2019), arXiv:1905.06691.
* [CZGK19] A. Christianen, M. W. Zwierlein, G. C. Groenenboom, T. Karman, "Photoinduced Two-Body Loss of Ultracold Molecules", Phys. Rev. Lett. 123, 123402 (2019), arXiv:1905.06846.
* [CBQ23] J. F. E. Croft, J. L. Bohn, G. Quéméner, "Anomalous lifetimes of ultracold complexes decaying into a single channel", Phys. Rev. A 107, 023304 (2023), arXiv:2111.09956.
* [Gregory20] P. D. Gregory, J. A. Blackmore, S. L. Bromley, S. L. Cornish, "Loss of Ultracold 87Rb133Cs Molecules via Optical Excitation of Long-Lived Two-Body Collision Complexes", Phys. Rev. Lett. 124, 163402 (2020), arXiv:2002.04431.
* [MRW10] G. E. Mitchell, A. Richter, H. A. Weidenmüller, "Random matrices and chaos in nuclear physics: Nuclear reactions", Rev. Mod. Phys. 82, 2845 (2010), arXiv:1001.2422.
* [GMW98] T. Guhr, A. Müller-Groeling, H. A. Weidenmüller, "Random-matrix theories in quantum physics: common concepts", Phys. Rep. 299, 189 (1998), arXiv:cond-mat/9707301.
* [DM63] F. J. Dyson, M. L. Mehta, "Statistical Theory of the Energy Levels of Complex Systems. IV", J. Math. Phys. 4, 701 (1963) (metadata only; cited through [GMW98]).
* [BL18] F. Bekerman, A. Lodhia, "Mesoscopic central limit theorem for general β-ensembles", Ann. Inst. H. Poincaré Probab. Stat. 54, 1917 (2018), arXiv:1605.05206.
* [Ross05] A. M. Ross, "Renewal Theory bits and pieces" (lecture notes, 2005), https://emunix.emich.edu/~aross15/coursepack3419/419/renewal_theory.pdf (the notes cite Cox, *Renewal Theory*, and Tijms, *Stochastic Models*).
* [Smith 1960] F. T. Smith, "Lifetime Matrix in Collision Theory", Phys. Rev. 118, 349 (1960).
* [Brown 1959] G. E. Brown, "Foundations of the Optical Model for Nuclei and Direct Interaction", Rev. Mod. Phys. 31, 893 (1959) (title via Crossref; content via [MRW10]).
* [PT 1956] C. E. Porter, R. G. Thomas, "Fluctuations of Nuclear Reaction Widths", Phys. Rev. 104, 483 (1956).
