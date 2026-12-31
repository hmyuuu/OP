# PC-3355 — Partial Result

**Card:** Physics Commons PC-3355 (`PC-003355`): *Origin of the excess momentum tail of spin impurities co-expanding with a helium condensate.*
Live page: https://openrsi.foundation/openrsi-physics/commons/p/PC-003355/ (status "open"; fetched 2026-12-31).

**Contributor (sole):** Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

**Classification: PARTIAL RESULT. This is not a full solution.** I do not identify the mechanism. I prove a set of exact constraints. With them and the published data, I rule out three candidate mechanisms in a quantitative way. I also reduce the open question to a sharply stated target.

> Note on the title. The task that was passed to me called the bath a "Fermi gas". The card and the source paper both describe a **Bose–Einstein condensate** of metastable ⁴He (m_J = +1). The impurities are ⁴He* in m_J = 0. All work below uses the card's (correct) setting.

---

## 0. The problem and the data

Source paper (the card's "posed" reference): H. Cayla, P. Massignan, T. Giamarchi, A. Aspect, C. I. Westbrook, D. Clément, *Observation of 1/k⁴-tails after expansion of Bose-Einstein condensates with impurities*, Phys. Rev. Lett. **130**, 153401 (2023), arXiv:2204.10697v2. I read the arXiv LaTeX source. I checked the bibliographic data on Crossref.

Facts used from the paper (quoted or paraphrased from the source text):
- Bath: ⁴He* BEC in m_J=+1. Impurities: ⁴He* in m_J=0. Impurity fraction f_I from 0.05 % to 1 %.
- a_IB ≃ a_BB ≃ 142 a₀ (from Leo et al. 2001, as cited in the paper). So the mean field of the BEC cancels the trap for the impurities, and the impurities sit in a flat-bottom potential inside the BEC.
- Trap: ω_x/2π = 110 Hz, ω_y/2π = 400 Hz, ω_z/2π = 420 Hz. Time of flight 298 ms.
- Tail amplitude 𝒜 = k⁴ρ(k), fitted on **2–6 µm⁻¹**. Normalisation ∫d³k ρ_I = N_I.
- Impurity tail: grows linearly with N_I and grows with n_BEC. It is absent without the BEC and absent in a thermal bath. Power laws k^{-α} with 3.5 ≤ α ≤ 4.5 are also consistent with the data.
- Bath tail: 𝒜_BEC grows linearly with N_I and scales roughly as n_BEC^{7/2} at fixed N_I. It is consistent with zero at f_I = 0.05 %.
- In-trap Bogoliubov contacts (paper Eqs. 1–2): 𝒞^{BB} = (64/7)π²a²n N_BEC and 𝒞^{BI} = (32/5)π²a²n N_I. Here n is the peak BEC density, and 𝒞 = (2π)³𝒜.
- The authors ran GP simulations of a BEC with a single impurity and found no 1/k⁴ tails.

**Digitised data.** Figs. 4, 5 and 6 of arXiv:2204.10697v2 are vector PDFs. I read each marker centre exactly from the PDF drawing operations (`mutool draw -F trace`). I calibrated the axes with the PDF tick marks. The calibration is self-checked: every one of the 392 Fig. 6 markers lands on a bin centre 0.05 + 0.1 j µm⁻¹ to within 0.002 µm⁻¹, and the intermediate y ticks agree to 0.002 pt. The coordinates are embedded in `verify_all.py`. Error bars are **not** used.

**Constants** (all checked on NIST pages on 2026-12-31): h = 6.626 070 15×10⁻³⁴ J s (exact), k_B = 1.380 649×10⁻²³ J/K (exact), a₀ = 5.291 772 105 44(82)×10⁻¹¹ m, u = 1.660 539 068 92(52)×10⁻²⁷ kg (CODATA 2022), A_r(⁴He) = 4.002 603 254 13(6) (NIST Atomic Weights and Isotopic Compositions). For m(⁴He*) I use A_r·u and widen it by a relative 10⁻⁶. This covers any internal-excitation mass shift below 3.7 keV. Derived: ħ/m = 15.8666 µm²/ms. a = 142 a₀ = 7.5143 nm.

Notation. λ_i(t) are the Castin–Dum scaling factors. Λ = λ_xλ_yλ_z. μ is the chemical potential. ξ₀ = ħ/√(2mμ) is the healing length; it equals the paper's ξ. R_i = √(2μ/mω_i²) are the Thomas–Fermi (TF) radii.

---

## 1. Theorem 1 — window sum rules (exact)

**Statement.** Let ρ(k) be a spherically averaged far-field density with ∫d³k ρ = N. Suppose ρ = 𝒜/k⁴ on a window [k₁,k₂]. Then the window holds
 N_win = 4π𝒜 (1/k₁ − 1/k₂) atoms, with kinetic energy E_win = (ħ²/2m)·4π𝒜 (k₂ − k₁).
If only k⁴ρ ≥ 𝒜 holds on the window, the same expressions are lower bounds.

**Proof.** ∫_{k₁}^{k₂} 4πk² 𝒜k⁻⁴ dk = 4π𝒜(1/k₁ − 1/k₂). Multiply the integrand by ħ²k²/2m for the energy. ∎

**Consequence (no true k⁻⁴ law).** The far-field state is free, so its kinetic energy equals the conserved (finite) release energy. Then E_win ≤ E_total for every k₂. So k⁴ρ cannot stay ≥ 𝒜 > 0 up to k₂ → ∞. Any measured "k⁻⁴ tail" in the far field must end at a finite momentum.

**Application** (window [2,6] µm⁻¹, so 4π(1/2 − 1/6) µm = 4.189 µm; values from `verify_all.py` [S5]):

| data | 𝒜/N_I (µm⁻¹) | atoms in window per impurity | energy in window per impurity |
|---|---|---|---|
| Fig. 4a impurity tail (N_BEC=5.5×10⁵) | 0.073 – 0.105 | **0.31 – 0.44** impurities | 220 – 320 nK·k_B |
| Fig. 4b impurity tail (N_I=770) | 0.066 – 0.096 | 0.28 – 0.40 | — |
| Fig. 5a bath tail (N_BEC=4×10⁵) | 0.33 – 0.85 | **1.37 – 3.54 bath atoms** | 1.0 – 2.6 µK·k_B |

For comparison, μ/k_B ≈ 294 nK (N_BEC = 4×10⁵) and 308 nK (4.5×10⁵) in TF.

**Reading.** The "tail" is not a small perturbative feature. It holds about one third of all impurities. Each impurity also comes with more than one bath atom in the window. The energies are of order μ per atom. This is an O(1) redistribution of momentum, not a short-distance (contact) signal.

---

## 2. The window is not the Tan regime, and the contact is far too small (exact arithmetic)

**(a) Scale.** With TF for N_BEC = 4.5×10⁵: n₀ = 26.9 µm⁻³ and ξ₀ = 0.4436 µm. So the fit window is kξ₀ ∈ [0.887, 2.662]. Tan's asymptotics need kξ₀ ≫ 1. As a check, the homogeneous Bogoliubov depletion v_k² at k = 2 µm⁻¹ is only **25.6 %** of its C/k⁴ asymptote. This is an exact interval computation of v_k² = (ε+1)/(2√(ε(ε+2))) − 1/2 with ε = (kξ₀)². At k = 6 µm⁻¹ it is about 78 % (float evaluation; the verifier only checks that it exceeds 45 %, control N12). So "𝒜 = k⁴ρ on 2–6 µm⁻¹" is a phenomenological plateau. It is not a contact.

**(b) Contact deficit.** The in-trap impurity contact per impurity, in the paper's amplitude units, is 𝒜_c/N_I = 𝒞^{BI}/((2π)³N_I) = (4/(5π)) a² n₀. The measured 𝒜_I/N_I is larger by a factor of **173 – 380** at all seven Fig. 4 points. For Fig. 4a, n₀ is the TF value for N_BEC = 5.5×10⁵ (29.2 µm⁻³), because the paper does not quote it. In particular, take the whole in-trap I–B contact tail on [2,6] µm⁻¹ and let all of it survive the expansion non-adiabatically. It still accounts for less than 0.6 % of the observed window population. **Any "released contact" mechanism, adiabatic or sudden, is excluded by more than two orders of magnitude** at weak coupling (a n^{1/3} ≈ 0.02).

---

## 3. Theorem 2 — Castin–Dum energy invariant (exact)

After release, the TF scaling factors obey λ̈_i = ω_i²/(λ_i Λ), with λ_i(0) = 1 and λ̇_i(0) = 0. This is Eq. (lambda) of Castin & Dum, PRL **77**, 5315 (1996), with ω_i(t) = 0. I checked it in their arXiv source.

**Statement.** I(t) = Σ_i λ̇_i²/ω_i² + 2/Λ is constant and equals 2. Hence Σ_i (λ̇_i(∞)/ω_i)² = 2.
Define the far-field TF edge momenta k_edge,i = mλ̇_i(∞)R_i/ħ = c_i/ξ₀, with c_i = λ̇_i(∞)/ω_i. Then
 **Σ_i k_edge,i² = 2/ξ₀² = 4mμ/ħ²** exactly, for any trap anisotropy.

**Proof.** dI/dt = Σ 2λ̇_iλ̈_i/ω_i² − 2Λ̇/Λ² = Σ 2λ̇_i/(λ_iΛ) − 2(Λ Σ λ̇_i/λ_i)/Λ² = 0. At t = 0, I = 2. Since Λ → ∞, I(∞) = Σ c_i². ∎

`verify_all.py` [S1] checks dI/dt = 0 exactly at 200 random rational states. Negative control N1 (Λ removed from the ODE) breaks it.

---

## 4. Theorem 3 — mean-field kick bound (exact)

**Setting.** A particle (impurity or bath atom) of mass m moves in the mean-field potential U(r,t) = g n_TF(r,t) of the expanding TF bath. Here n_TF(r,t) = [μ − Σ_j mω_j² r_j²/(2λ_j²)]₊/(gΛ). For the impurity, g = g_IB = g_BB. There are no collisions.

**Statement.**
(i) Classical: for every trajectory and every axis, |p_i(∞) − p_i(0)| ≤ mR_iλ̇_i(∞) = ħk_edge,i. So |Δk| ≤ √2/ξ₀ = √(4mμ)/ħ.
(ii) Quantum: the Heisenberg operator D_i = p_i(∞) − p_i(0) has ‖D_i‖ ≤ ħk_edge,i. So ⟨p²⟩_∞^{1/2} ≤ ⟨p²⟩_0^{1/2} + √(4mμ) for every state with a finite second moment.

**Proof.** Inside the cloud, −∂_iU = mω_i² r_i/(λ_i²Λ). Inside the TF ellipsoid |r_i| ≤ λ_iR_i, so |∂_iU| ≤ mω_i²R_i/(λ_iΛ) = mR_iλ̈_i. Outside the cloud ∂_iU = 0. So the impulse is |∫∂_iU dt| ≤ mR_i∫_0^∞ λ̈_i dt = mR_iλ̇_i(∞). Sum the squares and use Theorem 2: Σ(mR_iλ̇_i(∞))² = 2mμΣc_i² = 4mμ. The quantum version follows from dp_i/dt = −∂_iU(x,t) and the same sup-norm bound. U is Lipschitz, so the Heisenberg equation holds on the usual domain. Then apply the Minkowski inequality for ‖(p(0)+D)ψ‖. ∎

The algebraic identities are checked exactly in [S1]. Every simulated trajectory in [S6] satisfies the bound; the largest ratio is 0.955. A force mutated ×1.5 violates it (N10).

**Corollary 3a (mean field cannot make an algebraic tail from a thermal cloud).** Classically, {|k(∞)| ≥ K} ⊂ {|k(0)| ≥ K − √2/ξ₀}. If the initial impurity momenta are Maxwellian, the final tail is bounded by a Maxwellian tail shifted by √2/ξ₀ = 3.19 µm⁻¹. It falls faster than any power. This extends the authors' single-impurity GP finding to any thermal impurity ensemble. Caveat: for the finite window 2–6 µm⁻¹ this worst-case bound alone is too loose to exclude the data. Section 6 does the window comparison.

**Corollary 3b (bath atoms beyond the hydrodynamic support).** In TF hydrodynamics each bath fluid element ends with k_i = k_edge,i·(x_{0,i}/R_i), so |k| ≤ max_i k_edge,i. For N_BEC = 4×10⁵ this is 2.165 µm⁻¹. Apply Theorem 1 on [2.165, 6] to the Fig. 5a amplitudes. **Every impurity comes with 1.22 – 3.14 bath atoms that lie outside the TF hydrodynamic support.** Their total kinetic energy is 3.3 – 8.4 μ per impurity ([S5]). These atoms cannot come from the bath's own mean-field flow. They need a process beyond TF hydrodynamics that each impurity triggers at least once.

---

## 5. Theorem 4 — exact linear map and momentum amplification η

**Statement.** Take a classical trajectory that stays inside the TF ellipsoid for all t. Its final momentum is
 **k_i(∞) = k_edge,i · s_i + η_i · k_i(0)**, with s_i = x_i(0)/R_i and η_i = λ̇_i(∞) ∫_0^∞ dt/λ_i(t)².
The map is affine and symplectic. A Gaussian momentum distribution at fixed s stays Gaussian. The same map acts exactly on the Wigner function for the globally quadratic extension of the potential. For the real TF potential, it holds only for the part of phase space that never reaches the cloud edge.

For **isotropic** TF expansion in d dimensions (λ̈ = ω²/λ^{d+1}):
 **η_d = ∫_0^1 (1 − u^d)^{−1/2} du = (1/d) B(1/d, 1/2)**,
so η₁ = 2, η₂ = π/2, and η₃ = Γ(1/3)Γ(1/2)/(3Γ(5/6)) ∈ [1.4021805, 1.4021837].

**Proof.** Inside the cloud, ẍ_i = Ω_i² x_i with Ω_i² = λ̈_i/λ_i. Two solutions are f = λ_i and g = λ_i∫_0^t ds/λ_i². Their Wronskian is 1, with f(0)=1, f'(0)=0, g(0)=0, g'(0)=1. So x_i(t) = x_i(0)f + v_i(0)g. As t → ∞, f' → λ̇_i(∞) and g' → λ̇_i(∞)∫_0^∞ds/λ_i². The integral converges because λ_i grows linearly. This gives the map. For the isotropic case, energy conservation gives λ̇² = (2/d)ω²(1 − λ^{−d}), so λ̇(∞) = ω√(2/d). Then η = ∫_1^∞ dλ/(λ²√(1−λ^{−d})). Substitute u = 1/λ, then x = u^d, to get the Beta function. For a rigorous quadrature, put u = 1 − w². Then 1 − u^d = w²P_d(w²) with P₁ = 1, P₂ = 2 − v, P₃ = 3 − 3v + v². So η_d = ∫_0^1 2/√(P_d(w²)) dw. The integrand is nondecreasing on [0,1], so left and right Riemann sums bound it rigorously. ∎

**Certified enclosures for the experiment's trap** (110/400/420 Hz; monotone interval ODE scheme with outward rounding and rigorous tail bounds; [S3]):

| axis | c_i = λ̇_i(∞)/ω_i | η_i |
|---|---|---|
| x (110 Hz) | [0.35211, 0.35215] | [1.11043, 1.11075] |
| y (400 Hz) | [0.95355, 0.95366] | [1.52408, 1.52445] |
| z (420 Hz) | [0.98313, 0.98324] | [1.54869, 1.54907] |

Cross-checks: Σc_i² ∈ [1.99977, 2.00023], which contains the exact value 2 (Theorem 2). In the isotropic case the same code gives c ∋ √(2/3) and an η enclosure that overlaps the independent η₃ quadrature. For N_BEC = 4.5×10⁵ the edges are k_edge = (0.794, 2.150, 2.216) µm⁻¹.

**Physical meaning.** The BEC density is a repulsive hill that decays in time. A co-expanding impurity sits on an inverted parabola. A deviation from the local flow therefore **grows**: the thermal impurity momentum is amplified by 1.11 – 1.55 (energy by up to 2.4). It is not damped. A full mean-field model of thermal impurities must include this effect. The paper's single-impurity GP check does not state whether thermal impurity momenta were included.

---

## 6. Numerical result (NOT certified): mean field + thermal impurities cannot reproduce the measured shape

**Model.** Classical impurities. The initial density is uniform inside the TF ellipsoid (the flat-bottom potential), with a Boltzmann halo e^{−(V−μ)/k_BT} outside. Momenta are Maxwellian at temperature T. Propagation is in U = g n_TF(r,t) with the Castin–Dum λ(t) (RK4 table, velocity-Verlet trajectories). N_BEC = 4.5×10⁵ is the Fig. 6 value. There are no collisions.

**Normalisation-free statistics.** The plotted ρ_I/N_I in Fig. 6 integrates to only 0.68–0.72, not 1 ([S5]). So I avoid absolute fractions and use two ratios of background-subtracted shell populations P[a,b] = ∫_a^b 4πk²ρ dk:
 Q = P[2,3]/P[0.2,1] (core-to-shoulder) and R = P[4,6]/P[2,3] (tail-to-shoulder).

| | Q | R |
|---|---|---|
| data, N_I = 650 / 1400 / 1500 / 2050 | 0.99 / 1.41 / 0.69 / 1.69 | 0.092 / 0.126 / 0.359 / 0.197 |
| model T = 1 nK | 0.18 | 0 |
| model T = 25 nK | 0.93 | 0 (99 % upper 0.056) |
| model T = 50 nK | 1.63 | 0 (99 % upper 0.040) |
| model T = 100 nK | 3.34 | 0 (99 % upper 0.025) |
| model T = 150 nK | 5.05 | 0.009 (99 % upper 0.040) |
| model T = 200 nK | 7.23 | 0.11 |
| model T = 300 nK | 10.9 | 0.32 |

Q and R both rise monotonically with T. By interpolation, Q falls in the data range only for T ≈ 15–60 nK. There R ≤ 0.06, which is below every data set (R ≥ 0.092). R reaches the data only for T ≳ 190 nK (interpolated). There Q ≈ 7, about 4× above every data set. **No temperature reproduces the measured core and the measured tail together.** The verifier marks every grid temperature (1, 25, 50, 75, 100, 150, 200, 300 nK) as excluded, with a 20 % margin on Q and a 99 % Clopper–Pearson bound on R.

**Reading.** Relative to the mean-field + thermal prediction, the measured impurity distribution has a **narrower core and a wider tail** at the same time. (In exploratory runs not in the verifier, the model also predicts an anisotropic core, rms k_x/k_⊥ ≈ 0.65 at 50 nK. The paper reports isotropic ρ_I. This is a further tension, but the paper gives no quantitative isotropy bound.)

**Exploratory (not in verifier).** Fits of ρ = A k^{−α} + B on the Fig. 6 data give α between 3.5 and 6.2, depending on the weighting and fit range. This agrees with the paper's statement that the exponent is not determined. It also shows that "k⁻⁴" depends on the background model.

---

## 7. What is established, and what remains open

**Established (exact or certified):**
1. The far-field signal in 2–6 µm⁻¹ is an O(1) redistribution. It holds ≈ 30–44 % of the impurities and 1.4–3.5 bath atoms per impurity, at energies ~μ per atom (Thm 1 + data).
2. A strict k⁻⁴ law to infinite k is impossible after expansion (Thm 1, energy). The window lies at kξ₀ ≈ 0.9–2.7, outside the Tan regime (Sec. 2a).
3. Released in-trap contact, adiabatic or sudden, is short by a factor of 170–380 (Sec. 2b).
4. TF hydrodynamics confines every bath atom to |k| ≤ 2.17 µm⁻¹ (N_BEC = 4×10⁵). The data have ≥ 1.2 bath atoms per impurity beyond this, carrying ≥ 3.3 μ per impurity (Cor. 3b). Each impurity must trigger a non-hydrodynamic process that ejects bath atoms.
5. Mean-field dynamics shifts each momentum by at most √2/ξ₀ (Thm 3). It maps thermal clouds to Gaussian-type clouds, with amplification η_i ∈ [1.11, 1.55] (Thm 4). It cannot produce an algebraic tail (Cor. 3a).

**Established numerically (not certified):** 6. Classical mean-field + thermal impurities fail the joint shape test (Q, R) at every temperature from 1 to 300 nK.

**Remaining open (the actual mechanism).** The constraints above point to a process that is beyond mean field and catalysed by impurities. It must act during the early expansion, give each impurity ≥ 1 ejected bath atom with energy ≳ 3μ, and populate 4–6 µm⁻¹ without broadening the impurity core. Candidates I could **not** settle:
- (a) Impurity–bath collisions in the expanding flow, followed by the η-amplification of Thm 4. My order-of-magnitude estimate: n σ v_rel/ω_⊥ with σ = 4πa² gives only ~0.1 binary collisions per impurity during the expansion at T ~ 100 nK. Also, elastic collisions redistribute relative momentum; they do not create it. So simple classical binary scattering looks insufficient by about 10× in number. This is a heuristic estimate, not a theorem.
- (b) Quantum many-body processes that the classical model omits: Bose-enhanced scattering into bath modes, or Cherenkov/Beliaev-type emission by impurities faster than the local sound speed (the paper notes the tail starts near k = 1/(√2ξ)). The impurity de Broglie wavelength (~2–4 µm) is not small. A truncated-Wigner or full-quantum simulation of the two-component expansion is needed.
- (c) Non-equilibrium or inelastic channels (m_J = 0 / m_J = +1 Penning losses), and detection/normalisation effects. Fig. 6 integrates to 0.68–0.72 of N_I, and there is a flat background of ≈ 3×10⁻⁵ N_I µm³.

**Targets that any proposed mechanism must meet** (model-independent, from this work): Q ∈ [0.69, 1.69] and R ∈ [0.09, 0.36] for the Fig. 6 sets; 0.07–0.11 impurities·µm⁻¹ of 𝒜_I per impurity; ≥ 1.2 bath atoms per impurity beyond 2.17 µm⁻¹ carrying ≥ 3.3 μ.

## 8. Limitations (full transparency)
- TF scaling replaces the full GP bath dynamics. The GP edge is smooth on the scale (ξ²R)^{1/3} ≈ 1.4 µm. Theorem 3 needs only a bound on |∇U|. For a GP bath the constant changes slightly; this is not computed here.
- a_BB = a_IB = 142 a₀ is taken from the paper ("≃") without an uncertainty. The contact ratios scale as a⁻² at fixed n₀. The TF values of n₀ and ξ₀ also depend on a.
- The digitised values are exact PDF marker coordinates, but the figures carry the experimental errors (not used here). The Fig. 4a density comes from my TF calculation, not from the paper.
- Section 6 is a classical Monte Carlo (500 particles per temperature, fixed seeds). It is evidence, not proof. The impurity temperature in the presence of the BEC is not reported by the paper; I scan it.
- No mechanism is proven. This is a Partial Result.
