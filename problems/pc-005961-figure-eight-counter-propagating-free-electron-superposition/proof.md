# PC-5961 — Partial Result

**A symmetry-balanced, figure-eight electron interferometer that prepares a 100 keV electron in a coherent superposition of counter-propagating wave packets. Exact symmetry theorems, a coherence certificate, and a verified coherence budget.**

Card: Physics Commons `PC-5961` (`PC-005961`), "Experimental preparation of high-energy free electrons in a coherent superposition of counter-propagating wave packets". Posed in Even-Haim *et al.*, arXiv:2507.09243.

Contributor: Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

---

## 0. Status and scope

The card asks for an **experimental demonstration**. No experiment was done here. This is therefore a **Partial Result**, not a Full Solution.

This document gives:

1. A concrete electron-optical layout (Section 1). Its arm U and arm D cross in one vacuum segment with momenta −p₀ẑ and +p₀ẑ at 100 keV.
2. **Theorem 1** (exact, full quantum, all orders). The C₂ₓ symmetry of the layout forces equal arm populations, simultaneous arrival, and exactly opposite longitudinal momenta. It also pins the central fringe at the recombiner.
3. **Theorem 2** (exact). The measured fringe amplitude is a lower bound on the off-diagonal element ρ₊₋ *at the crossing time*. Noise after the crossing can only lower the fringe amplitude.
4. **Theorem 3** (first order, eikonal). With the second symmetry ΠₓT, the arm phase difference has zero first-order response to any uniform static E, B, gravity, or rotation.
5. Propositions on gradient sensitivity, spin-rotation pairing, and why a one-sided mirror layout fails (Sections 5–7).
6. **Theorem 4** (eikonal Coulomb model). The cross-arm Coulomb pair phase of counter-propagating electrons depends only logarithmically on where the pair meets. The bound does not depend on L, d, or γ. Remark 4.3 is a **negative finding**: in free space, same-arm pairs still give a phase ∝ 1/s. Counter-propagation alone therefore does not remove separation noise from the Kitagawa–Ueda twisting term.
7. A coherence budget with every number enclosed by interval arithmetic in `verify_all.py` (Section 9).

Labels used below:
- **[EXACT]**: a mathematical theorem under the stated hypotheses.
- **[MODEL]**: exact inside a stated physical model (eikonal, straight lines, first order).
- **[ILLUSTRATIVE]**: a design input chosen as an example, not a measured constant.

---

## 1. The layout

### 1.1 Why a mirror alone is not enough

An electrostatic mirror reverses the whole beam. To reverse only one arm, you first split the beam and then send one arm to a mirror at distance *a* from the crossing region. That arm then arrives 2*a*/v late. Proposition 7 shows that the visibility factor is exp(−x) with x = ½(2aσ_E/ħv)². For a = 1 mm and 0.3 eV FWHM, x = 2.77×10⁶. Any layout that reverses one arm must also delay the other arm by the same time, to within about 0.4 µm of path length. The layout below gets this delay match from symmetry, not from adjustment.

### 1.2 Geometry (polygon model; units mm; plane y = 0)

| point | coordinates (x, y, z) | element |
|---|---|---|
| S | (+X, 0, 0) | splitter: symmetric ±g Bragg beams from a thin crystal (or ±1 orders of a grating), then quadrupole/dipole bends |
| T | (0, 0, +H) | dipole magnet, field B = −B₀ŷ |
| B | (0, 0, −H) | dipole magnet, field B = +B₀ŷ (the C₂ₓ image of T) |
| R | (−X, 0, 0) | recombiner: mirror image of S (biprism or crystal), then projector lens and detector |

- Arm **U**: S → T → (down the segment x = y = 0) → B → R.
- Arm **D**: S → B → (up the segment) → T → R.

The design point is X = 6 mm and H = 8 mm. Then |ST| = 10 mm, the segment is 16 mm long, and each arm is 36 mm long.

The segment from T to B on the z-axis is the **common vacuum interaction region**. U moves along −ẑ on it and D moves along +ẑ. Each dipole is a **non-reciprocal separator**: the Lorentz force −e v×B changes sign with v. One top dipole turns U in from the S side *and* turns D out toward the R side. The bottom dipole does the reverse. (`verify_all.py` C10 checks the force directions exactly. Negative control: with the same polarity on both dipoles, routing fails.) No electrostatic mirror is needed.

All large bends are magnetic. At 100 keV, Bρ = 1.1173×10⁻³ T·m, so a 2 mm bend radius needs 0.559 T. An electrostatic bend at the same radius would need E = Eρ/ρ = 1.84×10⁵ V / 2 mm ≈ 92 MV/m, which is not practical. The Si(220) ±g splitter gives sin θ = λ/d₂₂₀ = 0.019277. After a 50 mm drift the arms are 1.93 mm apart, which is enough for separate dipoles.

### 1.3 Symmetries of the ideal layout

- **C₂ₓ**: rotation by π about the x-axis, (x, y, z) ↦ (x, −y, −z). It fixes S and R. It swaps T and B. Fields satisfy φ(C₂ₓr) = φ(r) and **A**(C₂ₓr) = C₂ₓ**A**(r). As a result, B(C₂ₓr) = C₂ₓB(r), so −B₀ŷ at T maps to +B₀ŷ at B.
- **ΠₓT**: the mirror x ↦ −x combined with time reversal. It swaps S and R. The fields satisfy φ(Πₓr) = φ(r) and B(Πₓr) = ΠₓB(r); a uniform B_y in a magnet centred on x = 0 satisfies this (check C11).
- **Π_y**: the mirror y ↦ −y (the plane of the device). It maps each arm onto itself.

To keep these symmetries under current noise, wire every coil in series with its symmetry partner. Then supply noise in one common current keeps the symmetry exactly.

The central orbits obey (checks C2, C3, C12, all exact):

  r_D(t) = C₂ₓ r_U(t),  r_D(t) = Πₓ r_U(𝒯 − t),  hence r_U(𝒯 − t) = −r_U(t),  v_U(𝒯 − t) = v_U(t).

Here 𝒯 is the S→R transit time.

---

## 2. Theorem 1 — symmetric preparation [EXACT]

**Setting.** 𝓗 is the one-electron Hilbert space (scalar, Pauli, or Dirac). G is the unitary that represents C₂ₓ (including the spin rotation S = exp(−iπσₓ/2) when spin is present). H(t) is the Hamiltonian, possibly time dependent. Π_U is an orthogonal projector that selects "the electron is in arm U". This can be a spatial region around arm U or, on the segment, the momentum half-space p_z < 0. Set Π_D := GΠ_UG†, and assume Π_UΠ_D = 0.

**Hypotheses.** (H1) GH(t)G† = H(t) for all t. (H2) The input state satisfies Gψ₀ = e^{iχ}ψ₀. An example is a beam on the x-axis with a C₂ₓ-symmetric profile and a σₓ-eigen spin state.

**Theorem 1.** Let ψ(t) be the solution, with ψ_U = Π_Uψ and ψ_D = Π_Dψ. For every t:

(a) ψ_D(t) = e^{−iχ} G ψ_U(t).
(b) ‖ψ_D(t)‖ = ‖ψ_U(t)‖. The split is exactly 50:50 for any splitter that respects (H1).
(c) The spin-summed density satisfies n_D(r, t) = n_U(C₂ₓ⁻¹r, t). The momentum distributions satisfy ñ_D(p) = ñ_U(C₂ₓ⁻¹p). So ⟨p⟩_D = C₂ₓ⟨p⟩_U: the longitudinal components are exactly opposite, ⟨p_z⟩_D = −⟨p_z⟩_U, and the kinetic-energy distributions are identical.
(d) On the segment (the z-axis, which C₂ₓ maps to itself with z ↦ −z), the two packets are mirror images at every instant. If one packet's centroid is at z = 0, so is the other's: they arrive together.
(e) At the recombiner, the intensity is C₂ₓ-symmetric. For a scalar electron with χ = 0, the interference term on the symmetry axis is 2|ψ_U|² ≥ 0, so the bright central fringe is pinned to the axis.
(f) Statements (a)–(e) hold to **all orders** in any perturbation that keeps (H1). Examples: common-mode current noise in series-wired partner coils; high-voltage drift of the gun; uniform E_x, uniform B_x.
(g) **Open systems.** Let the electron couple to an environment E, with total Hamiltonian invariant under G ⊗ G_E and a G_E-invariant initial environment state. Then the reduced state ρ(t) satisfies GρG† = ρ. So ρ_DD = Gρ_UUG†: populations stay equal and mirror-symmetric even when coherence decays.

*Proof.* (H1) gives G U(t,0) = U(t,0) G for the propagator. So Gψ(t) = U(t,0)Gψ₀ = e^{iχ}ψ(t). Then G†ψ(t) = e^{−iχ}ψ(t), and
Π_Dψ = GΠ_UG†ψ = e^{−iχ}GΠ_Uψ. This is (a). G is unitary, which gives (b). G acts on wavefunctions as (Gψ)(r) = Sψ(C₂ₓ⁻¹r), with S unitary on spin, so |(Gψ)(r)|² = |ψ(C₂ₓ⁻¹r)|². The same holds in momentum space because C₂ₓ is linear and orthogonal. This gives (c) and (d). For (e), on the axis C₂ₓr = r, so ψ_D(r) = e^{−iχ}Sψ_U(r). With S = 1 and χ = 0, the cross term is 2Re⟨ψ_U(r), ψ_U(r)⟩ = 2|ψ_U(r)|². (f) is the same argument with the perturbed Hamiltonian. For (g), the joint state stays (G⊗G_E)-invariant, and the partial trace over E commutes with conjugation by G ⊗ G_E. ∎

*Spin remark.* With S = −iσₓ and an input |±x⟩ spin state (e^{iχ} = ∓i), the pin holds when the net spin rotation along each arm is zero. Proposition 6 shows this for the planar layout. If U's net spin rotation is θ about ŷ, the spin-averaged visibility factor is |cos θ|, because σₓR_y(θ)σₓ = R_y(−θ).

---

## 3. Theorem 2 — certifying ρ₊₋ at the crossing [EXACT]

Let ρ be the electron state at the crossing time t_c. On the segment, arm D carries momentum +p₀ẑ ("+") and arm U carries −p₀ẑ ("−"). Write the arm blocks as ρ_UU, ρ_DD, and X := Π_UρΠ_D (the off-diagonal block). In the two-mode reduction, ‖X‖₁ = |ρ₊₋|.

**Arm-preserving channel.** Between t_c and detection the electron sees a channel Λ(ρ) = Σᵢ KᵢρKᵢ†, with Σᵢ Kᵢ†Kᵢ = 1. Assume Π_U′KᵢΠ_D = 0 and Π_D′KᵢΠ_U = 0: noise, loss, and dephasing never move amplitude from one arm into the other arm. Loss into a third subspace is allowed.

**Lemma 2.1.** ‖Π_U′Λ(ρ)Π_D′‖₁ ≤ ‖X‖₁.

*Proof.* The arm-preserving condition gives Π_U′Λ(ρ)Π_D′ = Σᵢ AᵢXBᵢ†, with Aᵢ = Π_U′KᵢΠ_U and Bᵢ = Π_D′KᵢΠ_D, and Σ Aᵢ†Aᵢ ≤ Π_U, Σ Bᵢ†Bᵢ ≤ Π_D. Use the SVD X = Σ_k s_k|a_k⟩⟨b_k| and the variational form ‖Y‖₁ = max_{‖W‖≤1}|tr WY|. Then
|tr W Σᵢ AᵢXBᵢ†| ≤ Σ_k s_k Σᵢ ‖Bᵢb_k‖‖Aᵢa_k‖ ≤ Σ_k s_k (Σᵢ‖Bᵢb_k‖²)^{1/2}(Σᵢ‖Aᵢa_k‖²)^{1/2} ≤ Σ_k s_k = ‖X‖₁. ∎

**Lemma 2.2.** If 0 ≤ M ≤ 1, then ‖Π_DMΠ_U‖ ≤ ½.

*Proof.* 0 ≤ M ≤ 1 implies ‖2M − 1‖ ≤ 1. An off-diagonal block of a contraction is a contraction, and the off-diagonal block of 2M − 1 is 2Π_DMΠ_U. ∎

**Theorem 2.** A phase knob W_φ = Π_U′ + e^{iφ}Π_D′ (for example a weak electrode on one arm, Section 9) is followed by any detection effect 0 ≤ M ≤ 1 at the recombiner. Let P(φ) be the detection probability. Then

  max_φ P(φ) − min_φ P(φ) ≤ 2‖X‖₁ = 2|ρ₊₋|  (two-mode case).

The bound is tight: the pure state (|U⟩+|D⟩)/√2 with a projective readout gives 1 = 2·½ (check E4).

*Proof.* Let ρ′ = Λ(ρ) and X′ = Π_U′ρ′Π_D′. Then P(φ) = tr[Mρ′_UU] + tr[Mρ′_DD] + 2Re(e^{−iφ} tr[Π_DMΠ_U X′]). The peak-to-peak value is 4|tr[Π_DMΠ_UX′]| ≤ 4‖Π_DMΠ_U‖‖X′‖₁ ≤ 2‖X′‖₁ ≤ 2‖X‖₁, by Lemmas 2.2 and 2.1. ∎

**How to use it.** (i) Resolve the momentum components. Turn the recombiner off. Count the electrons that leave the segment through T toward R (these are D, the +p₀ẑ component) and through B toward R (these are U, the −p₀ẑ component). Theorem 1(b) predicts equal counts. (ii) Turn the recombiner on and scan φ. Any statistically nonzero peak-to-peak amplitude certifies |ρ₊₋| > 0 *at the crossing*. Noise after the crossing only makes the certificate conservative. The normalized coherence satisfies |ρ₊₋|/√(p₊p₋) ≥ (P_max − P_min)/(2√(p₊p₋)).

`verify_all.py` (E1–E6) checks the fringe formula on 200 random exact instances and Lemma 2.2 on all sampled effects. It checks Lemma 2.1 on 120 exact Kraus instances, including non-unitary amplitude damping. Negative controls: an arm-mixing unitary creates coherence from an incoherent state, so arm preservation is necessary; the stronger claim "peak-to-peak ≤ |ρ₊₋|" fails at the tight instance.

---

## 4. Theorem 3 — first-order immunity to uniform perturbations [MODEL: first-order eikonal]

To first order, a perturbation δL of the Lagrangian shifts each arm phase by (1/ħ)∫δL dt along the unperturbed central orbit. Uniform static fields and a uniform rotation give

  δL = w₁(t) **a**·r + w₂(t) **b**·(r × v),

The table lists each perturbation in this form.

| perturbation | **a** term | **b** term |
|---|---|---|
| uniform E | q**E** (w₁ = 1) | — |
| uniform B (symmetric gauge about the origin O) | — | (q/2)**B** |
| weak uniform gravity | ∝ **g**, with a weight that depends only on the speed | — |
| uniform rotation Ω (Coriolis/Sagnac) | — | γ(t)m**Ω** |

The weights depend on t only through the speed |v(t)|. O is the centre, which is fixed by both symmetries. A change of origin or gauge changes both arm phases by the same endpoint terms, because the arms share S and R.

**Lemma 3.1 (geometric balance).** Suppose r_D(t) = C₂ₓr_U(t), r_D(t) = Πₓr_U(𝒯−t), and w(𝒯−t) = w(t). Then
 ∫w r_U dt = ∫w r_D dt and ∫w (r×v)_U dt = ∫w (r×v)_D dt.

*Proof.* Let c = ∫w r_U dt. C₂ₓ gives ∫w r_D = C₂ₓc. ΠₓT gives ∫w r_D = Πₓc (substitute s = 𝒯 − t and use w(𝒯−s) = w(s)). So the difference Δ = (1 − C₂ₓ)c = (0, 2c_y, 2c_z) and also Δ = (1 − Πₓ)c = (2c_x, 0, 0). Hence Δ = 0. For J = ∫w(r×v)_U: C₂ₓ is a proper rotation, so (r×v)_D = C₂ₓ(r×v)_U. Under ΠₓT, v_D(t) = −Πₓv_U(𝒯−t), and (Πₓr)×(Πₓv) = −Πₓ(r×v). Two sign flips give (r×v)_D(t) = Πₓ(r×v)_U(𝒯−t). The same two-line argument gives a zero difference. ∎

**Theorem 3.** In the ideal layout, the first-order phase difference φ_U − φ_D vanishes for every uniform static E, B, gravity field, and uniform rotation, in every direction. The speed profile is time-symmetric by C12, so Lemma 3.1 applies with the speed-dependent weights.

Checks C6 and C7 verify the two geometric facts exactly on the polygon: the oriented area of the loop U − D is 0, with lobes −48 and +48 mm² (a figure eight), and ∫_U r ds = ∫_D r ds. Negative controls: a "Sagnac-type" layout that recombines on the split side encloses 96 mm²; moving the recombiner by 1 mm breaks both balances.

*Remark.* The C₂ₓ part alone also cancels time-dependent uniform E_x and B_x exactly (Theorem 1(f)). The components that need ΠₓT are cancelled only for quasi-static fields. The residual scales with the time derivative of the field multiplied by the transit time 𝒯 ≈ 0.22 ns.

---

## 5. Proposition 5 — what is left: gradient sensitivity [EXACT for the polygon; MODEL for the field]

The leading residual magnetic term comes from a gradient of B_y. The Aharonov–Bohm phase of the loop U − D is (e/ħ)∬δB_y dA. For δB_y = G_x x + G_z z this is (e/ħ)(G_x M_x + G_z M_z). The first moments are M_x = (2/3)X²H = 192 mm³ and M_z = 0 (check C8, exact). The resulting sensitivity is 2.917×10⁸ rad per T/m. For a 0.1 rad phase budget, gradient noise must stay below **3.43×10⁻¹⁰ T/m** (0.34 nT/m).

For comparison, a Sagnac-type layout with the same lobes needs *uniform*-field stability below 6.9×10⁻¹³ T (G5). It would also respond to rotation with 1.98 rad per rad/s.

An electric quadrupole term δΦ = K_xz·xz gives Δφ = (e/ħv)·K_xz·(2ℓXH/3) = 2.958 rad per V/m² (check C9).

---

## 6. Proposition 6 — spin-rotation pairing [MODEL: Thomas–BMT, planar layout]

In the planar layout all fields that bend the beam act about ŷ, so all spin rotations commute. In a bending element at constant γ, the spin rotation is k_type(γ)·(bend angle). Here k_mag = 1 + aγ for a dipole, and an electrostatic bend has another coefficient that depends only on γ.

C12 gives v_U(𝒯−t) = v_U(t), so U's direction sequence is a palindrome. Each bend (S, T) pairs with the reverse bend (R, B) of the same element type and the same γ. The net spin rotation along U is therefore 0. By C₂ₓ, the same holds for D. Checks D1 and D2 verify this exactly. Negative control: making the recombiner-side bend electrostatic breaks the pairing.

---

## 7. Proposition 7 — a one-sided mirror layout cannot reach overlap [MODEL: linear dispersion]

Take a Gaussian energy spectrum with standard deviation σ_E and an uncompensated path difference δL. Linear dispersion gives dk/dE = 1/(ħv). The visibility factor is then |⟨e^{iδL(k−k₀)}⟩| = exp[−½(δLσ_E/ħv)²].

- For V ≥ 0.9, δL ≤ √(2 ln(10/9))·ħv/σ_E. This is **0.390 µm** for 0.3 eV FWHM and **0.167 µm** for 0.7 eV FWHM ([ILLUSTRATIVE] source spreads).
- A mirror 1 mm from the crossing gives δL = 2 mm and an exponent of **2.77×10⁶**.

In the symmetric layout δL = 0 by Theorem 1, for every energy. A fabrication asymmetry enters only through the tolerance above.

---

## 8. Theorem 4 — Coulomb pair phase for counter-propagating electrons [MODEL]

**Model.** Two different electrons move on straight parallel lines at distance d, with velocities ±vẑ. The interaction is counted only while both are inside a segment of length L (the parts outside are screened). Work to first order in α. The field of a uniformly moving charge is used exactly:
 φ₂ = (q/4πε₀)·γ/√(γ²Δz² + d²), A₂ = u₂φ₂/c², L_int = −q₁φ₂(1 − v₁·u₂/c²).

**Theorem 4.** A pair that meets at z_m, with |z_m| ≤ L/2, shares the segment while −X ≤ Δz ≤ X, where X = L − 2|z_m|. The magnitude of its phase is

  Φ_ctr(z_m) = K·asinh(γX/d), K = α(1+β²)/β.

For any two meeting points with |z_m| ≤ ηL/2,

  |Φ_ctr(z_m) − Φ_ctr(z_m′)| ≤ K·ln(1/(1−η)).

This bound does not depend on L, d, or γ.

*Proof.* Δz = 2vt, so ∫γ dt/√(γ²Δz²+d²) = (1/v)asinh(γX/d). The prefactor e²(1+β²)/(4πε₀ħ) equals αc(1+β²), which gives K. For the bound, take a ≥ b > 0. Then (a+√(a²+1))/a = 1+√(1+1/a²) ≤ 1+√(1+1/b²) = (b+√(b²+1))/b, so asinh a − asinh b ≤ ln(a/b). Finally X ranges over [(1−η)L, L]. ∎

*Lorentz check.* In the rest frame of one electron, the other moves at w = 2v/(1+β²) with γ_w = γ²(1+β²). The rest-frame prefactor 1/w equals the lab prefactor (1+β²)/(2v) (F1, exact).

**Numbers** (L = 1 m, d = 1 mm, 100 keV): K = 0.017312. Φ_ctr is 0.13468 rad at the centre and 0.12268 rad at |z_m| = L/4. The η = ½ bound is K ln 2 = 0.011999 rad.

For co-propagating pairs, Φ_co(s) = α(L−s)/(βγ√(γ²s²+d²)). It goes from 0.919 rad at s = 1 cm to 0.223 rad at s = 4 cm. The same formula with d → 0 reproduces the **0.51 rad** example of arXiv:2507.09243 in its non-relativistic form, αL/(βs) = 0.51196 rad (F5). The relativistic co-moving value is lower by 1/γ², giving 0.358 rad.

**Remark 4.3 — negative finding.** The Kitagawa–Ueda one-axis-twisting strength of a pair is the *difference* between the same-arm and the cross-arm pair phases. The reason: N_AN_B and N_A² + N_B² both contain S_z², with opposite signs. In free space, same-arm electrons co-move on one line at separation s for the time (L−s)/v. Their phase is Φ_same(s) = α(L−s)/(βγ²s), and it is **not** log-robust. Between s = 0.1 m and 0.5 m (L = 1 m, d = 1 mm):
- Φ_same goes from 0.0838 to 0.0093 rad.
- Φ_cross goes from 0.1329 to 0.1227 rad.
- The twisting χ goes from −0.049 to −0.113 rad (checks F7, F8).

So counter-propagation makes the cross term separation-robust. The same-arm term must still be suppressed by another method, for example the screening channels proposed in arXiv:2507.09243. We do not claim that the counter-propagating geometry alone solves the Coulomb phase-noise problem.

---

## 9. Coherence budget at the design point (all numbers from `verification_output.txt`)

| item | value | status |
|---|---|---|
| γ, β at 100 keV | 1.1956951, 0.54822086 | EXACT (CODATA band) |
| λ | 3.7014366 pm | EXACT |
| v | 1.6435248×10⁸ m/s | EXACT |
| Bρ, Eρ | 1.1173142×10⁻³ T·m, 1.836334×10⁵ V | EXACT |
| arm length, crossing time, transit time | 36 mm, 0.1095 ns, 0.2190 ns | EXACT (polygon) |
| population split, simultaneity, opposite p_z | exactly 50:50, Δt = 0, ⟨p_z⟩_D = −⟨p_z⟩_U | Theorem 1 |
| uniform E, B, g, Ω (static) | 0 at first order | Theorem 3 |
| B_y gradient noise for 0.1 rad | < 3.43×10⁻¹⁰ T/m | Prop. 5 |
| electric quadrupole sensitivity | 2.958 rad per V/m² | Prop. 5 |
| path-length tolerance, V ≥ 0.9 | 0.390 µm (0.3 eV FWHM); 0.167 µm (0.7 eV FWHM) | Prop. 7, ILLUSTRATIVE spread |
| asymmetric potential (phase knob) | 9.244×10³ rad/V for a 1 mm electrode. A 2π scan needs 0.68 mV. Differential noise between partner electrodes must stay ≲ 10 µV for 0.1 rad | EXACT scale |
| single-electron regime at 1 pA | P(second electron in the device) ≤ 2.73×10⁻³ | MODEL (Poisson) |
| net spin rotation per arm | 0 | Prop. 6 |
| offset variant (lines at y = ±d/2, d = 1 mm) | uniform E_y gives 147.9 rad per V/m. This is the Coulomb-coupler signal, so it is not cancelled | EXACT scale |

---

## 10. Experimental protocol (proposed, not performed)

1. Use a 100 keV TEM column with a cold FEG at ≤ 1 pA. Put the beam on the C₂ₓ axis (the x-axis of the device).
2. Split it with a thin Si membrane at a zone axis and keep the ±220 beams (sin θ = 0.01928). Separate them with a C₂ₓ-symmetric quadrupole, then turn them with dipoles toward T and B. Wire every coil in series with its symmetry partner.
3. Bend the arms with the T and B dipoles into the shared z-axis segment in opposite directions, then out toward R.
4. **Momentum resolution.** Turn the recombiner off. Count the T-exit (+p₀ẑ) and B-exit (−p₀ẑ) electrons. Optionally, add a weak B_y kick at the segment centre. It gives the two components *opposite* transverse kicks ±eB_kℓ_k/p, which directly shows the opposite longitudinal motion.
5. **Phase-sensitive measurement.** Recombine at R. Scan φ with a sub-mV electrode on one routing leg. Apply Theorem 2 to the measured P(φ) to obtain a certified lower bound on |ρ₊₋| at the crossing.
6. **Controls.** Unbalancing a symmetric pair of coils must move the fringe (Theorem 1(f) is violated on purpose). Adding a uniform field with Helmholtz coils must *not* move it at first order (Theorem 3).

---

## 11. Open gaps (stated plainly)

1. **No experiment.** The card's main requirement, an experimental demonstration, is not met.
2. **No full electron-optical simulation.** The polygon model has point-like bends. Fringe fields, aberrations, the quadrupole splitting stage, and the finite beam width are not ray-traced. The symmetry theorems need only the symmetries, not the polygon. The numbers in Sections 5 and 9 use the polygon.
3. **Fabrication asymmetry.** Tolerances are given for path length (Prop. 7) and for differential potentials. Tolerances for asymmetric magnet drift and misalignment are not derived.
4. **Johnson-noise decoherence** from pole pieces and electrodes near separated arms is not quantified. This is the effect measured by Sonnentag & Hasselbach and treated for magnetic noise by Uhlemann, both cited in arXiv:2507.09243 (refs. [65], [63]). It needs the real electrode geometry.
5. **Inelastic scattering in the crystal splitter.** It lowers flux and may add an incoherent background. An energy filter is assumed but not designed.
6. **Theorems 3 and 4 are first-order eikonal results.** Theorem 4 also ignores image charges and assumes the interaction is confined to the segment.
7. **Coulomb noise.** Remark 4.3 shows that counter-propagation alone does not remove the same-arm separation noise in free space.

---

## 12. References (checked online, 2026-12-31)

- S. Even-Haim, E. Nussinson, R. Ben-Maimon, A. Gorlach, R. Ruimy, E. Shahmoon, O. Schwartz, I. Kaminer, "Quantum Metrology in Transmission Electron Microscopy", arXiv:2507.09243 (v2, 18 Nov 2026). The full text was read. It states that the counter-propagating state "remains unsolved". It gives the 0.51 rad example (2.6 cm, 100 keV, 1 m).
- M. Kitagawa, M. Ueda, Phys. Rev. Lett. **67**, 1852 (1991). Full text read (Osaka University repository, hdl 11094/77658). It contains the Coulomb coupler H = ħgN_AN_B, the co-/counter-propagating forms of the interaction, and the statement that "the counterpropagating scheme is useful to suppress the residual terms".
- F. Hasselbach, M. Nicklaus, "Sagnac experiment with electrons", Phys. Rev. A **48**, 143 (1993). Bibliographic record checked.
- CODATA 2022 values, NIST (physics.nist.gov/cuu), read on 2026-12-31: c, h, e (exact); m_e = 9.1093837139(28)×10⁻³¹ kg; m_ec² = 0.51099895069(16) MeV; α = 7.2973525643(11)×10⁻³; ε₀ = 8.8541878188(14)×10⁻¹² F/m; a(Si) = 5.431020511(89)×10⁻¹⁰ m; ħ = 1.054571817…×10⁻³⁴ J·s.
