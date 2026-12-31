# PC-15723 — Partial Result

**Which sticky-complex observables can detect non-ergodicity (quantum scars, localization, decoupled states), and which cannot: exact theorems for the single-open-channel resonance model with uniform loss and threshold (QDT) dressing, with an electric-field corollary**

Contributor: Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

Status claimed: **Partial Result** (not a Full Solution). Section 9 lists what stays open.

**Revision 1 (2026-12-31), in reply to the review on Issue #15907.**
1. §6: the criterion "Λ > 3 indicates eigenvector non-ergodicity" is withdrawn. It is replaced by Proposition 5.3: the exact finite-M mean and variance of Λ (GOE: 3M/(M + 2) and 24M²(M − 1)/((M + 2)²(M + 4)(M + 6)) < 24/M), the limit √M(Λ − 3) → N(0, 24), and finite-M thresholds c_α(M) with a certified false-alarm probability. The sharp value 3 is now stated only as the M → ∞ limit.
2. §8: Proposition 7(d) now gives the general ratios √m ρ_{J_0}/ρ_tot and ρ_{J_0}/ρ_tot, and a density-free form. The values m^{-1/2} and m^{-1} are stated only under the explicit equal-density assumption. That assumption fails for the s-wave case J_0 = 0 with ρ_J = (2J + 1)ρ_0, which gives m^{-3/2} and m^{-2}.
3. §0, Corollary 2.3, Theorem 3, Proposition 7: prior art is credited. The (d/k_BT)^{1/2} spread from independent resonances is [XB, Eq. (20)]. S(E + iΓ/2) for uniform absorption is standard [FSS05]. "Any finite J coupling raises the averaged delay" is [MGK22, Suppl. Sec. V.B.2]. Width-blindness of the averaged delay is also in [FH19]. These are no longer claimed as new.

---

## 0. Problem and what this document does

Card PC-15723 asks: with a quantum treatment beyond rate equations, is the internal dynamics of a four-atom bialkali complex ergodic, or do scarred, localized or decoupled states make level, width and lifetime statistics depart from random-matrix theory (RMT) and from the RRKM lifetime τ = 2πħρ/N? It also asks how a static electric field changes the answer, and it asks for measurable consequences.

This document does **not** compute the spectrum of a real four-atom complex. That needs a full-dimensional potential and a basis far beyond this work. Instead it proves exact statements that hold for **every** internal Hamiltonian H and **every** coupling vector v in the standard single-open-channel resonance model. "Every" includes chaotic (GOE/GUE), scarred, localized, integrable and block-decoupled H. The theorems therefore separate the observables into two classes:

* **Class A — blind to eigenvector structure.** The thermally averaged dark time delay (the quantity behind τ = 2πħρ) and the weak-light slope of photoinduced loss. These only count coupled resonances. Scars or localization change them only by exact decoupling (Theorem 1b) or through level-position fluctuations (Corollary 2.3).
* **Class B — sensitive to eigenvector structure.** The shape of the photoinduced-loss curve versus light intensity. With uniform loss this curve is an exact functional of the resonance widths Γ_n, with the total width G = ΣΓ_n fixed by the coupling norm (Theorem 1c). The shape gives the width participation ratio and the small-width tail of the width distribution (Theorems 4–6).

The result gives the problem a precise form: "ergodic versus non-ergodic" becomes a statement about two measurable numbers, the level-rigidity exponent and the width index Λ. It gives the RMT (GOE) reference values for both, and for Λ also the exact finite-M spread and certified finite-M thresholds (Proposition 5.3). It also gives exact bounds that any non-ergodic complex must satisfy.

**Relation to prior work (what is known, what is new here).** This section was corrected in Revision 1 (reviewer point 3). The sources added in Revision 1 ([FH19], [XB] Eqs. (15)–(21), [FSS05] Sec. 2, [MGK22] Suppl. Sec. V, and the abstract of [Kap99]) were read in the primary source on 2026-12-31. The other items were checked for the original submission.

Known (not claimed here):
* **Width-blind mean delay.** Frye and Hutson [FH19, text after Eq. (4)] show that an isolated resonance contributes 2πħ to the energy-integrated delay, whatever its width. So, for Γ ≪ k_BT, its contribution to a thermally averaged delay is width independent. Mayle, Quéméner, Ruzic and Bohn [MQRB13, Eq. (17) and text] show that the delay averaged over one level spacing is 2πħρ. Man, Groenenboom and Karman [MGK22, Suppl. Sec. V.B.2] state that the resonance-averaged delay "is sensitive only to the density of resonances and not their widths". Xu and Bohn [XB, Eqs. (15)–(19)] derive τ_RRKM as the thermal mean from the same per-resonance argument.
* **Spread of order (d/k_BT)^{1/2} from independent resonances.** Xu and Bohn [XB, Eq. (20)] treat the N ≈ k_BT/d resonances in the thermal window as independent random variables. The central limit theorem then gives σ_⟨Q⟩ ∼ τ_RRKM (d/k_BT)^{1/2}. They attribute the deviation of their fitted exponent 0.565 [XB, Eq. (21)] from 1/2 to a possible "breakdown of our assumption of resonances as independent random variables". So the exponent 1/2 for uncorrelated resonances is theirs.
* **Uniform absorption is an imaginary energy shift of the whole S-matrix.** This is standard in chaotic scattering. Fyodorov, Savin and Sommers [FSS05, Sec. 2] state that uniform absorption "can equivalently be taken into account by a purely imaginary shift of the scattering energy", E → E + iΓ/2. Their Eq. (6), 1 − S_γ†S_γ = Γ V†(E_γ − H_eff)^{-1†}(E_γ − H_eff)^{-1}V, holds "at arbitrary value of Γ". This is our Theorem 3, including the defect formula. Their Eqs. (1)–(2) contain the K-matrix/H_eff equivalence of our Theorem 1(a). In the sticky-complex setting, [CGK21] model loss by E_ν → E_ν − iΓ_ν/2. [MGK22, Suppl. Eq. (21)] put a uniform loss rate Γ_inel/2, times the identity, inside the resolvent of the short-range K-matrix. [CGK21] also note in their footnote [47] that replacing widths by mean widths "is not quite correct as ⟨f(γ)⟩_γ ≠ f(⟨γ⟩_γ)". Their numerical sampling uses Porter–Thomas widths.
* **Field-induced J mixing raises the averaged delay at any field.** [MGK22, Suppl. Sec. V.B.2] state: "any finite coupling between different J states will immediately increase an energy-averaged time delay, provided the energy resolution is sufficient to sample the very narrow resonances caused by minute couplings between J states." They model the field by GOE J-blocks with ρ_J = (2J + 1)ρ_0, so ρ_tot = (1 + J_max)²ρ_0 [MGK22, Suppl. Sec. V and Eq. (33)]. They show the Poisson-to-Wigner–Dyson transition of the level statistics and the growth of the effective density of states from ρ_0 to ρ_tot. This is our Proposition 7(b).
* Croft, Bohn and Quéméner [CBQ23] derive χ² (Porter–Thomas) width distributions and non-exponential, algebraic decay of a complex that decays into a single channel. They exclude trap light.
* Kaplan [Kap99, abstract] predicts that scars and antiscars in open chaotic systems produce resonance-width distributions far from the random-matrix prediction, with many exponentially narrow resonances. This is the mechanism behind large Λ in §6.
* Croft, Kendrick and Hutson [CKH] find, in a coupled-channel Rb+KRb model, near-threshold long-range states that couple weakly to the chaotic short-range manifold and are relatively insensitive to laser loss. These are a concrete example of the weakly coupled, non-ergodic states treated here by Theorem 1(b) and Theorems 5–6(e).
* The photoinduced-loss picture for sticky complexes is due to [CZGK19].
* In nuclear physics, averaging Γ_nΓ_γ/(Γ_n + Γ_γ) over Porter–Thomas widths at a constant radiation width is the classical "width fluctuation correction" (reviewed in [MRW10]).
* The width sum rule Σ_nΓ_n = 2π‖v‖² (Theorem 1c) is the trace of the anti-Hermitian part of H_eff. It is elementary and not claimed as new.

New here, to our knowledge (each item is stated with the prior art it builds on):
* (i) Explicit remainder constants in the delay sum rule (Theorem 2). They hold for every finite (H, v), including overlapping resonances, for every weight of bounded variation, and through the QDT threshold map. The qualitative statement is in [FH19, MQRB13, MGK22, XB].
* (ii) The GOE row of Corollary 2.3: for a rigid (GOE) coupled spectrum the level-position part of the spread is (1/π)(d/k_BT), exponent 1. This contrasts with the exponent 1/2 of independent resonances, which is [XB, Eq. (20)]. We add the explicit leading coefficients for Poisson levels, √(1/π), and for independent Wigner-surmise spacings, √((4/π − 1)/π). [XB, Eq. (20)] give the scaling only.
* (iii) Exact two-sided bounds on the integrated loss with overlapping poles (Theorem 4). Theorem 3 is only a tool here; it is standard [FSS05].
* (iv) The ergodicity sandwich and the width index Λ, read from the two asymptotes of one loss-versus-intensity curve (Theorem 5, Corollaries 5.1–5.2). Revision 1 adds the exact finite-M mean and variance of Λ under GOE and GUE, and finite-M thresholds with a certified false-alarm probability (Proposition 5.3).
* (v) Rigorous two-sided Porter–Thomas bounds and the small-intensity exponent fingerprint for sticky-complex photoloss (Theorem 6). The analytic content of 6(a)–(d) is close to the classical width-fluctuation correction. The new part is its use as a test of ergodicity.
* (vi) In Proposition 7: the explicit bound on the loss contribution of field-induced narrow poles (7c), which quantifies the energy-resolution proviso of [MGK22], and the dark-delay fluctuation-ratio test with general J-block densities (7d). Proposition 7(a)–(b) is not new: 7(a) is Theorem 1(c), and 7(b) is [MGK22, Suppl. Sec. V.B.2] in Krylov-space form.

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

*Prior art.* Theorem 1(a) is the standard equivalence of the K-matrix and effective-Hamiltonian forms [FSS05, Eqs. (1)–(2)], written with V = √(2π) v. Theorem 1(c) is the trace identity. We include the proofs only to keep the document self-contained.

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

with C = 0.96789 (model 𝓜) or C = 2.90365 (with QDT dressing) (check T7b). The bound holds whatever the widths and eigenvectors are. (The qualitative statement, that the mean delay depends on the density but not on the widths, is in [FH19], [MQRB13], [MGK22] and [XB, Eqs. (15)–(19)]. New here are only the explicit remainder constants for arbitrary (H, v), the thermal weights, and the QDT map.) **Consequence:** the dense-limit agreement ⟨Q⟩ ≈ 0.99 τ_RRKM reported by [XB] follows from Theorem 2 for any spectrum and any couplings. It is not evidence for or against RMT or ergodicity. Scars and localization cannot change the mean dark delay unless they make states exactly decoupled (Theorem 1b), which removes them from the count.

**Corollary 2.2 (fluctuations are controlled by level positions only).** Let L_w = Σ_k w(λ_k). By Minkowski's inequality, sd(⟨τ⟩_w) = 2πħ sd(L_w) + e with |e| ≤ 2πħ TV(w), or 6πħ TV(w) with QDT. So, up to O(d/k_BT), the sample-to-sample spread of the thermally averaged dark delay is set by the **positions** of the coupled K-matrix poles. The couplings and the widths do not enter at leading order.

**Corollary 2.3 (rigidity exponent as an ergodicity diagnostic).** *Prior art (Revision 1).* The scaling (d/k_BT)^{1/2} for independent resonances is [XB, Eq. (20)]. They obtain it from the central limit theorem with N ≈ k_BT/d independent contributions. The Poisson and renewal rows below only add the explicit leading coefficients. The new content is the GOE row (exponent 1) and its use as a test of spectral rigidity.

With the Maxwell–Boltzmann weight, ∫w² dE = 1/(πk_BT) (check T7c):

| coupled spectrum | sd(⟨τ⟩_T)/τ_RRKM, leading term | exponent of d/k_BT |
|---|---|---|
| Poisson (uncorrelated levels; for example many decoupled symmetry blocks, localization) | √(1/π) (d/k_BT)^{1/2} = 0.5642 (d/k_BT)^{1/2} (exact Campbell formula) | 1/2 |
| renewal process with independent Wigner-surmise spacings (variance 4/π − 1) | √((4/π − 1)/π) (d/k_BT)^{1/2} = 0.2949 (d/k_BT)^{1/2} | 1/2 |
| GOE (rigid spectrum) | O(d/k_BT); the linear-statistic term alone is (1/π)(d/k_BT) = 0.3183 d/k_BT | 1 |

The Poisson row follows from Var L_w = ρ∫w² (Campbell). The renewal row uses the standard renewal-counting asymptotics Var N(L) ≈ (σ²/μ³)L [Ross05]. The GOE row uses the smooth-linear-statistic variance σ_f² = (1/(2βπ²))∬((f(x) − f(y))/(x − y))² dx dy [BL18, Thm 1.4], which equals (1/(2βπ²))∫|q||f̂(q)|²dq, with β = 1. This is consistent with the Dyson–Mehta number variance Σ²(L) ≈ (2/π²)[ln(2πL) + γ + 1 − π²/8] [GMW98, Eq. (3.60); DM63]. For the Maxwell–Boltzmann weight, ŵ(q) = (1 + iqk_BT)^{-3/2}. Then ∫|q||ŵ|²dq = 2/(k_BT)² (check T7e), so sd L_w = 1/(πk_BT). Caveat: [BL18] prove the formula for C⁵ test functions with compact support. The Maxwell–Boltzmann weight has a √E cusp at threshold and an exponential tail. Applying the formula to it is a standard extension, but we have not proved it. For GOE the remainder e is of the same order, so only the exponent 1 and the explicit bound sd/τ_RRKM ≤ (0.3183 + 2.9037) d/k_BT (1 + o(1)) are claimed. Constants are enclosed rigorously (check T7d).

*Remark (comparison with [XB]).* [XB, Eq. (20)] predict σ_⟨Q⟩ ∼ τ_RRKM (d/k_BT)^{1/2} for independent resonances. [XB, Eq. (21)] fit σ/τ_RRKM = (0.31 ± 0.002)(d/k_BT)^{0.565±0.01}. They note that the small deviation from 1/2 "may be due to breakdown of our assumption of resonances as independent random variables". Their text states that the normalized spacings follow the Wigner–Dyson (surmise) law, Eq. (1). It does not state whether the spacings were drawn independently. Corollary 2.3 adds three points to their analysis: (a) independent Wigner-surmise spacings give the explicit leading term 0.2949 (d/k_BT)^{1/2}, close to the fitted prefactor 0.31; (b) a spectrum with full GOE rigidity would instead give exponent 1, not 1/2; (c) so the exponent, not the mean, carries the information about spectral ergodicity. We do not claim to know their sampling procedure.

## 4. Theorem 3 (uniform loss is an imaginary energy shift; standard)

**Theorem 3 (standard; [FSS05, Sec. 2 and Eq. (6)]).** In model 𝓜 with uniform internal loss Γ_L:
S_L(E) = S(E + iΓ_L/2), and P_L(E) := 1 − |S_L(E)|² = 2πΓ_L ‖G(E)†v‖² = 2πΓ_L ‖G(E)v‖², with G(E) = (E + iΓ_L/2 − H_eff)^{-1}. (The two norms agree because E + iΓ_L/2 − H is a normal matrix and H_eff − H has rank one.)
With QDT dressing the same holds for the short-range S^sr: K^sr(E) is replaced by K^sr(E + iΓ_L/2), and A, G stay at real E.

*Proof.* The loss term −(i/2)Γ_L𝟙 commutes with everything, so E − H_eff + (i/2)Γ_L𝟙 = (E + iΓ_L/2) − H_eff. The defect formula follows from G† − G = G(Γ_L + 2πvv†)·i·G† (the algebra is checked exactly in T3). ∎

*Prior art (corrected in Revision 1).* Theorem 3 is not new. It is the standard treatment of uniform absorption in chaotic scattering: [FSS05, Sec. 2] state that uniform absorption "can equivalently be taken into account by a purely imaginary shift of the scattering energy", and their Eq. (6) is our defect formula with V = √(2π) v, valid "at arbitrary value of Γ" (check T11a reproduces their conventions exactly). In the sticky-complex literature, [CGK21] add −iΓ/2 to each resonance energy, and [MGK22, Suppl. Eq. (21)] put a uniform loss rate inside the resolvent of the short-range K-matrix. We state Theorem 3 only because Theorems 4–6 are built on it.

**Corollary 3.1 (loss = Lorentzian-averaged transmission).** S is analytic and bounded by 1 in the upper half plane. So S(E + iη) is the Poisson (Lorentzian, half-width η) average of S over real energies. This is the Lorentzian energy-averaging relation attributed to Brown [Brown 1959], as quoted in [MRW10, Eqs. (51)–(52)] (we did not read [Brown 1959] itself). Corollary 3.1 is therefore also standard; we use it only for the interpretation below. Therefore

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

**RMT reference values and the finite-M law of Λ (revised in Revision 1, reviewer point 1).** Work with first-order isolated resonances, Γ_n = 2π|⟨n|v⟩|². Then G = 2π‖v‖², and

Λ = M Σ_n y_n², with y_n := |⟨n|v⟩|²/‖v‖², Σ_n y_n = 1.

If the eigenvectors of H are Haar distributed (GOE: real orthogonal; GUE: unitary), then for any fixed v the vector (y_1, …, y_M) is Dirichlet(β/2, …, β/2). Reason: a Haar column is g/‖g‖ with g standard Gaussian (real for β = 1, complex for β = 2), so y_n = |g_n|²/Σ_m|g_m|². The same law results from M independent Porter–Thomas (χ²_β) widths divided by their sum. All M states are coupled with probability 1, so M_c = M. For reference, equal widths give Λ = 1, and Λ ≥ 1 always (checks T6a, T6b give the limiting moments).

**Proposition 5.3 (finite-M law of Λ).**
(a) *Exact mean and variance.* For GOE (β = 1):
E Λ = 3M/(M + 2),  Var Λ = 24M²(M − 1)/((M + 2)²(M + 4)(M + 6)).
For GUE (β = 2):
E Λ = 2M/(M + 1),  Var Λ = 4M²(M − 1)/((M + 1)²(M + 2)(M + 3)).
In both cases E Λ is strictly below its limit (3 or 2) and Var Λ < 24/M (GOE) or < 4/M (GUE) for every M ≥ 2. Also 0 < 24 − M Var Λ < 360/M (GOE).
(b) *Large-M limit.* √M (Λ − 3) → N(0, 24) in distribution (GOE), and √M (Λ − 2) → N(0, 4) (GUE). Hence Λ → 3 (GOE) in probability, but P(Λ > 3) → 1/2. A single observation Λ > 3 is therefore no evidence against GOE ergodicity, for any M.
(c) *Certified finite-M thresholds.* For every b < c and k ≥ 1, Markov's inequality gives P(Λ ≥ c) ≤ E[(Λ − b)^{2k}]/(c − b)^{2k}. The right side is an exact rational number. With the (k, b) listed in `verify_all.py` (check T9d), the thresholds c_α(M) below satisfy P(Λ ≥ c_α(M)) ≤ α exactly:

| M | E Λ (GOE) | sd Λ (GOE, exact) | √(24/M) | P(Λ > 3), Monte Carlo | 95% quantile, MC | 99% quantile, MC | certified c_0.05 | certified c_0.01 |
|---|---|---|---|---|---|---|---|---|
| 10 | 2.500 | 0.818 | 1.549 | 0.206 | 4.10 | 5.37 | 5.30 | 6.48 |
| 20 | 2.727 | 0.777 | 1.095 | 0.273 | 4.20 | 5.44 | 5.54 | 6.99 |
| 50 | 2.885 | 0.600 | 0.693 | 0.339 | 3.98 | 4.89 | 5.01 | 6.13 |
| 100 | 2.941 | 0.455 | 0.490 | 0.380 | 3.77 | 4.38 | 4.47 | 5.27 |
| 1000 | 2.994 | 0.154 | 0.155 | 0.456 | 3.26 | 3.40 | 3.42 | 3.57 |

For GUE (no time-reversal symmetry) the certified thresholds are c_0.05 = 3.21, 2.58, 2.17 and c_0.01 = 3.89, 2.86, 2.22 at M = 20, 100, 1000 (check T9d).

*Proof.* (a) Dirichlet moments: E Π_n y_n^{k_n} = Π_n (α)_{k_n} / (Mα)_{Σk_n}, with α = β/2 and (x)_k the rising factorial. Expand (Σ_n y_n²)^k over integer partitions of k. For k = 1, 2 this gives E Σy_n² = (α + 1)/(Mα + 1) and E(Σy_n²)² = [(α)_4 + (M − 1)((α)_2)²]/(α(Mα + 1)(Mα + 2)(Mα + 3)). Insert α = 1/2 or 1 and multiply by M or M² (exact, check T9a–T9b; T9a cross-checks the partition sum against a direct sum over all compositions). (b) Λ = M Σx_n²/(Σx_n)² with x_n i.i.d. χ²_β of mean 1. The delta method with gradient (1, −2E x²) of (a, b) ↦ a/b² at (E x², 1) gives the variance Var x² − 4E x² Cov(x², x) + 4(E x²)² Var x. For χ²_1 (E x² = 3, E x³ = 15, E x⁴ = 105) this is 96 − 144 + 72 = 24. For χ²_2 it is 20 − 32 + 16 = 4 (check T9c). (c) Exact rational arithmetic (check T9d). ∎

The Monte Carlo columns are estimates only (400 000 samples for M ≤ 100, 60 000 for M = 1000; standard error of P(Λ > 3) ≤ 0.002, quantile error about ±0.01). They reproduce the reviewer's figures: about 27% at M = 20 and 46% at M = 1000. `verify_all.py` re-derives both from a seeded sample with a 99.9% Hoeffding interval (check T9e). It also checks that the empirical exceedance of the certified c_0.05 is consistent with ≤ 0.05 (check T9f). The certified thresholds are conservative: they lie above the Monte Carlo quantiles, as they must.

**Revised measurable criterion (replaces "Λ > 3 indicates non-ergodicity").**
* *Finite M (test statement).* With time-reversal symmetry, take as null hypothesis an ergodic doorway: GOE eigenvectors and first-order Porter–Thomas widths. Reject the null at false-alarm probability ≤ α if Λ_obs ≥ c_α(M_c). Use the certified values above, or the same Markov bound for other M. Without time-reversal symmetry use the GUE thresholds. For example, at M_c = 20 the null hypothesis is rejected at the 5% level only for Λ_obs ≥ 5.54. The certified thresholds are conservative (the Monte Carlo exceedance of c_0.05 has point estimates 0.87% at M = 20 and 0.73% at M = 1000, check T9f). The Monte Carlo 95% quantiles in the table (4.20 at M = 20) give a sharper test, but one that is estimated, not certified. The bare value 3 is not a threshold at any finite M.
* *M → ∞ (limit statement).* Under the null, Λ → 3 in probability, with fluctuations √(24/M) (Proposition 5.3b). The sharp statement "Λ > 3 indicates non-ergodicity" holds only in this limit, in the following form. For every fixed ε > 0, P_null(Λ ≥ 3 + ε) ≤ Var Λ/(Var Λ + (3 + ε − E Λ)²) < 24/(24 + Mε²) → 0 (Cantelli; check T9h). So Λ ≥ 3 + ε rejects the null with a false-alarm probability that vanishes as M → ∞. Λ > 3 without a margin ε does not. For large M, a test of asymptotic level α uses 3 + z_α √(24/M), where z_α is the normal quantile (at M = 1000 and α = 0.05: 3.255, against the Monte Carlo 95% quantile 3.26). This normal form is not certified; the skewness of Λ is still 0.46 at M = 1000.
* *Repeated measurements.* If K independent spectra are measured (for example several field values or partial waves), the mean Λ̄ has variance Var Λ/K. Its certified threshold follows from the same moment method applied to the mean.
* *Detectability of localization.* Suppose v couples with Porter–Thomas widths to only M_loc of the M_c coupled states. Suppose the other M_c − M_loc states keep small but resolved widths, so that they still count in M_c (the weak-light slope of Theorem 4 counts them only if Γ_L is below their widths). Then, in the limit of negligible extra widths, Λ = (M_c/M_loc)Λ_loc and E Λ = 3M_c/(M_loc + 2) (check T9g). The mean exceeds c_α(M_c) when M_loc + 2 < 3M_c/c_α(M_c). At M_c = 100 and α = 0.05 this requires M_loc ≤ 65. Exactly decoupled states never count (Theorem 1b), so they never raise Λ. Scars that enhance a few widths or create many very narrow widths [Kap99] raise Λ in the same way.
* *What a small Λ means.* Λ_obs below the threshold does not prove ergodicity. A GUE-like doorway, or equal widths, gives smaller Λ.
* *Measurement error.* The thresholds treat Λ as exactly known. If Λ is extracted from a measured loss curve (Corollary 5.2), its measurement error must be added to the null spread.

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

**Proposition 7 (consequences in model 𝓜).** Part (a) is exact in model 𝓜. Part (b) is exact under the stated genericity assumption, and (c) uses first-order (O(F²)) widths. Part (d) is conditional on GOE asymptotics. *Prior art:* (a) is Theorem 1(c). The physics of (b), that any finite J coupling immediately raises the energy-averaged delay, is stated in [MGK22, Suppl. Sec. V.B.2], with the proviso that the energy resolution must sample the very narrow field-induced resonances. (c) quantifies that proviso for photoloss.
(a) If v does not depend on F, the total width G = 2π‖v‖² is independent of F (Theorem 1c). The field only redistributes the fixed total width.
(b) M_c(F) equals the dimension of the Krylov (cyclic) space of H(F) generated by v. In a finite model M_c(F) is analytic-generic: it takes its maximum value for all F except finitely many. That maximum is at most the dimension of the space of states that share every quantum number still conserved at F ≠ 0 (M, exchange symmetry, and so on; parity is no longer conserved). It reaches that dimension when no accidental symmetry remains. We assume this. By Theorem 2 the stationary dark delay then jumps to 2πħρ_M for arbitrarily small F ≠ 0. Here ρ_M is the density of those states. This is the statement of [MGK22, Suppl. Sec. V.B.2] in Krylov-space form; only the genericity argument is ours.
(c) The new poles have widths O(F²) (first-order mixing amplitudes O(F/ΔE)). By Theorem 4, their contribution to photoinduced loss is at most 2πΣ_new f(Γ_n) ≤ 2πΣ_new Γ_n = O(F²). So for Γ_L ≫ Γ_new(F), the loss sees the zero-field ρ_{J_0}, while the dark delay sees ρ_M. The crossover field F* is set by Γ_new(F*) ≈ Γ_L. This explains how light-induced and dark lifetime measurements can disagree by the factor ρ_M/ρ_{J_0} at weak fields.
(d) *Fluctuation-ratio test (corrected in Revision 1, reviewer point 2; conditional on GOE linear-statistic asymptotics within each block).* Let 𝒥 be the m blocks that are coupled at F ≠ 0. Block J has level density ρ_J, and ρ_tot := Σ_{J∈𝒥} ρ_J. Let L_w = Σ_k w(λ_k) be the level-position statistic of Corollary 2.2, with ∫w dE = 1. Its relative fluctuation is r := sd(L_w)/E L_w, and E L_w = ρ to leading order. A GOE block with many levels in the thermal window contributes Var L_w = 1/(πk_BT)², whatever its density, because the variance formula of [BL18] is invariant under a change of energy scale (Corollary 2.3). Hence, to leading order:
* zero field (only J_0 coupled): r_0 = 1/(πk_BT ρ_{J_0});
* weak mixing (J nearly conserved, all m blocks coupled, blocks statistically independent): the variances add, so r_ind = √m/(πk_BT ρ_tot);
* full mixing (one GOE of density ρ_tot): r_mix = 1/(πk_BT ρ_tot).

**General ratios** (check T10a):
r_ind/r_0 = √m ρ_{J_0}/ρ_tot,  r_mix/r_0 = ρ_{J_0}/ρ_tot.

*Density-free form.* The dark mean delay measures the density ratio itself: n := E⟨τ⟩_F / E⟨τ⟩_0 = ρ_tot/ρ_{J_0} (Theorem 2 and part (b); this is the effective-density ratio ρ_eff/ρ_0 of [MGK22, Suppl. Eq. (35)]). Then

n · r_F/r_0 = √m (independent blocks) or 1 (full mixing),

with no assumption on the block densities. Both n and r_F/r_0 come from the same dark-delay data.

*Special case of equal densities.* The ratios reduce to m^{-1/2} and m^{-1} only if ρ_J = ρ_{J_0} for all m blocks, so that ρ_tot = m ρ_{J_0} (check T10b). The original version of (d) stated m^{-1/2} and m^{-1} without this assumption; that was an error. Equal densities hold when the mixed blocks have the same number of states per unit energy. With the quasiclassical (2J + 1) scaling used in the model of [MGK22, Suppl. Sec. V], ρ_J = (2J + 1)ρ_0, this needs blocks of nearly equal J: ρ_{J+j}/ρ_J = 1 + O(m/J) for |j| < m ≪ J. It does **not** hold for the case of main interest, the s-wave entrance J_0 = 0 of N = 0 molecules. There the blocks J = 0, …, m − 1 of that model give ρ_tot = m² ρ_0 [MGK22, Suppl. Eq. (33), with m = J_max + 1]. The ratios are then m^{-3/2} (independent blocks) and m^{-2} (full mixing) (check T10c). A negative control confirms that m^{-1/2} fails for these densities (M18).

*Scope.* The ratios above are for the level statistic L_w. The dark delay is 2πħL_w + R_w with |R_w| ≤ 2πħ TV(w) (6πħ TV(w) with QDT) (Theorem 2iii). For GOE blocks this bound is of the same order, d/k_BT, as sd(L_w). So the ratios transfer to the measured delay fluctuations only if the sample-to-sample spread of R_w is small compared with sd(L_w). We do not prove this; it is listed in §9.

## 9. What is proved, what is approximate, and what stays open

Exact (proved here, and checked on exact instances by `verify_all.py`):
* Theorem 1 (Blaschke structure, decoupled states invisible, width sum rule).
* Theorem 2 (time-delay sum rule with explicit remainders, including the QDT map).
* Theorem 3 (uniform loss = imaginary shift). This is standard [FSS05]; it is proved here only for self-containment.
* Theorem 4 (two-sided bounds on integrated loss).
* Theorem 5 (sandwich, monotone bracket).
* Theorem 6(a)–(c) and (e). (d) is a standard Abelian limit.
* Corollaries 2.1, 2.2 and the Poisson row of 2.3.
* Proposition 5.3(a) (exact finite-M mean and variance of Λ under GOE and GUE), 5.3(b) (CLT variances 24 and 4), and the certified thresholds of 5.3(c) for the tabulated M and α. The Monte Carlo columns of the table are estimates, not proofs.
* Proposition 7(d): the general ratio algebra. Its inputs (GOE asymptotics per block) are external.

Uses standard external results (not re-proved here):
* GOE smooth-linear-statistic variance and renewal counting asymptotics (Corollary 2.3, Proposition 7d).
* Porter–Thomas law for widths under GOE eigenvectors, valid to first order for isolated resonances.
* Brown's theorem is used only for the interpretation in Corollary 3.1. The identity in Theorem 3 is proved directly.
* The Dirichlet law of the squared eigenvector overlaps for Haar (GOE/GUE) eigenvectors (Proposition 5.3), which follows from the Gaussian representation of a Haar column.

Approximations and assumptions:
* One open channel, N = 1. For N > 1, Theorem 1(a) holds for det S, and Theorem 2(i) holds for Tr Q. Theorems 3–5 need the entrance-channel decomposition. Not done here.
* Energy-independent short-range coupling v. Threshold energy dependence enters only through (1.2).
* Uniform loss Γ_L for all internal states. State-dependent photoexcitation is not covered.
* The Λ read-out (Corollary 5.2) and Theorem 6 assume the isolated regime Γ̄ ≪ d. For transmission T ≈ 1 the resonances overlap. Then only the exact bounds of Theorems 4–5 and Corollary 3.1 apply.
* Experimental fluctuations over a tuning parameter are identified with ensemble fluctuations (spectral ergodicity in the parameter).
* The Λ thresholds of Proposition 5.3 treat Λ as exactly known and use the GOE/GUE Porter–Thomas null. Measurement error in Λ must be added.

Open (not solved here):
1. A first-principles quantum computation of (H, v) for a real bialkali tetramer at the relevant J, to obtain Λ and the rigidity exponent. This is the core of the card. Our results reduce it to computing these two numbers.
2. The overlapping regime T ≈ 1: the GOE prediction for the full curve P_L(Γ_L) = 1 − |⟨S⟩_{Γ_L/2}|² needs the GOE S-matrix correlation function. Not done here.
3. N > 1 open channels (hyperfine and rotational exit channels), and non-uniform loss.
4. Quantitative F*-dependence for a real dipole operator.
5. Proposition 7(d) for the measured delay: a bound on the sample-to-sample spread of the remainder R_w that is smaller than sd(L_w). Also the actual block densities ρ_J of a real complex (the (2J + 1) law is a model assumption of [MGK22]).
6. Exact (not Monte Carlo) quantiles of Λ at finite M. The certified thresholds are conservative upper bounds.

## References (each checked online; see README for URLs and what was read)

* [JGT] K. Jachymski, M. Gronowski, M. Tomza, "Collisional losses of ultracold molecules due to intermediate complex formation", Phys. Rev. A 106, L041301 (2022), arXiv:2110.07501.
* [XB] K. B. Xu, J. L. Bohn, "Limits of Statistical Models of Ultracold Complex Lifetimes", arXiv:2604.12063 (v3, 5 Oct 2026); related DOI 10.1103/q4fv-8nc4.
* [CKH] J. F. E. Croft, B. K. Kendrick, J. M. Hutson, "Long-range states in collisions of ultracold molecules", arXiv:2604.27623 (v2, 3 Oct 2026).
* [Survey] R. Bause, A. Christianen, A. Schindewolf, I. Bloch, X.-Y. Luo, "Ultracold Sticky Collisions: Theoretical and Experimental Status", J. Phys. Chem. A 127, 729 (2023), arXiv:2211.10223.
* [MQRB13] M. Mayle, G. Quéméner, B. P. Ruzic, J. L. Bohn, "Scattering of ultracold molecules in the highly resonant regime", Phys. Rev. A 87, 012709 (2013), arXiv:1210.4955.
* [MGK22] M. P. Man, G. C. Groenenboom, T. Karman, "Symmetry Breaking in Sticky Collisions between Ultracold Molecules", Phys. Rev. Lett. 129, 243401 (2022), doi:10.1103/PhysRevLett.129.243401, arXiv:2203.13598 (v3). The Supplemental Material is included in the arXiv PDF; we cite its Sec. V (Eqs. (21)–(35); Sec. V.B.2 "Time delay distribution"). (Revision 1: the first author's initials were corrected.)
* [FH19] M. D. Frye, J. M. Hutson, "Time delays in ultracold atomic and molecular collisions", Phys. Rev. Research 1, 033023 (2019), doi:10.1103/PhysRevResearch.1.033023, arXiv:1907.10653 (text after Eq. (4)).
* [FSS05] Y. V. Fyodorov, D. V. Savin, H.-J. Sommers, "Scattering, reflection and impedance of waves in chaotic and disordered systems with absorption", J. Phys. A: Math. Gen. 38, 10731 (2005), doi:10.1088/0305-4470/38/49/017, arXiv:cond-mat/0507016 (v2; Sec. 2, Eqs. (1)–(6)).
* [Kap99] L. Kaplan, "Scar and antiscar quantum effects in open chaotic systems", Phys. Rev. E 59, 5325 (1999), doi:10.1103/PhysRevE.59.5325, arXiv:chao-dyn/9809013 (abstract read only).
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
