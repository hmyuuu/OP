# PC-5961 — Partial Result

**A symmetry-balanced, figure-eight electron interferometer that prepares a 100 keV electron in a coherent superposition of counter-propagating wave packets. Exact symmetry theorems, a coherence certificate, and a verified coherence budget.**

Card: Physics Commons `PC-5961` (`PC-005961`), "Experimental preparation of high-energy free electrons in a coherent superposition of counter-propagating wave packets". Posed in Even-Haim *et al.*, arXiv:2507.09243.

Contributor: Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

---

## 0. Status and scope

The card asks for an **experimental demonstration**. No experiment was done here. This is therefore a **Partial Result**, not a Full Solution.

This document gives:

1. A concrete layout that closes dimensionally (Section 1). It has a splitter, six dipoles with finite bend radii, four quadrupoles, and a recombiner. Its arm U and arm D cross in one 16 mm straight vacuum segment with momenta −p₀ẑ and +p₀ẑ at 100 keV.
2. **Theorem 1** (exact, full quantum, all orders). The C₂ₓ symmetry of the layout forces equal arm populations, simultaneous arrival, and exactly opposite longitudinal momenta. It also pins the central fringe at the recombiner.
3. **Theorem 2** (exact). The measured fringe amplitude is a lower bound on the off-diagonal element ρ₊₋ *at the crossing time*. Noise after the crossing can only lower the fringe amplitude.
4. **Theorem 3** (first order, eikonal). With the second symmetry ΠₓT, the arm phase difference has zero first-order response to any uniform static E, B, gravity, or rotation.
5. Propositions on gradient and vibration sensitivity, spin-rotation pairing, and why a one-sided mirror layout fails (Sections 5–7).
6. **Coulomb analysis of this device** (Section 8). Theorem 4 bounds the cross-arm pair phase on the 16 mm segment. Theorem 5 gives the structure of the pair phases on the whole closed layout. The phases are then computed on the actual lines and arcs, with the same geometry for same-arm and cross-arm pairs. Remark 4.3 is a **negative finding**: in this device neither the same-arm phase nor the cross-arm phase is insensitive to the electron separation.
7. A coherence budget (Section 9). All numbers come from `verify_all.py`.

Labels used below:
- **[EXACT]**: a mathematical theorem under the stated hypotheses.
- **[MODEL]**: exact inside a stated physical model (eikonal, hard-edge magnets, first order).
- **[NUMERICAL]**: binary64 quadrature, tested against closed forms, not interval-enclosed.
- **[ILLUSTRATIVE]**: a design input chosen as an example, not a measured constant.

---

## 1. The layout

### 1.1 Why a mirror alone is not enough

An electrostatic mirror reverses the whole beam. To reverse only one arm, you first split the beam and then send one arm to a mirror at distance *a* from the crossing region. That arm then arrives 2*a*/v late. Proposition 7 shows that the visibility factor is exp(−x) with x = ½(2aσ_E/ħv)². For a = 1 mm and 0.3 eV FWHM, x = 2.77×10⁶. Any layout that reverses one arm must also delay the other arm by the same time, to within about 0.4 µm of path length. The layout below gets this delay match from symmetry, not from adjustment.

### 1.2 Geometry: a central orbit that closes (units mm; plane y = 0)

**Elements.** The beam enters along −x. Every bend is a circular arc. All magnet edges are normal to the central orbit (sector magnets, hard-edge model).

| element | position | dimensions | field |
|---|---|---|---|
| S, splitter: thin Si crystal, ±(220) pair, beam at normal incidence | (+X, 0, 0) | deflects the arms by ±θ | — |
| A_UR, A_LR: first dipoles | upper / lower right | radius ρ_A = 10, turn ψ − θ | B_y = +0.1117 T (A_UR), −0.1117 T (A_LR) |
| Q: quadrupoles, one at the midpoint of each A–T or A–B leg (4 in total) | see 1.4 | effective length 2, f = 3.132 | 178.4 T/m, zero on the orbit |
| T, B: main dipoles | above z = +8 / below z = −8 | radius ρ_T = 2, turn π/2 + ψ | B_y = −0.5587 T (T), +0.5587 T (B) |
| A_UL, A_LL: last dipoles | upper / lower left | as A_UR, A_LR | +0.1117 T (A_UL), −0.1117 T (A_LL) |
| R, recombiner: a second Si crystal, equal to S | (−X, 0, 0) | deflects the arms by ∓θ onto the axis | — |

**The splitting angle.** The (220) reflection adds transverse momentum ±ħg with g = 2π/d₂₂₀. So p sin θ = ħg and sin θ = λ/d₂₂₀ = 0.0192768, θ = **19.278 mrad**. This is the deflection of each beam. It is twice the Bragg angle θ_B = 9.64 mrad. (The original text did not make this distinction.)

**Chosen dimensions.** Drift S→A: ℓ₁ = 50. Radii: ρ_A = 10, ρ_T = 2. Leg slope: sin ψ = 3/5, cos ψ = 4/5 (ψ = 36.87°). Half length of the straight segment, measured *between the magnet edges*: h = 8.

**Closure equations.** Two unknowns are left: the leg length ℓ₂ from A to T, and X. Adding the height gains and the horizontal advances along arm U gives

  h + ρ_T cos ψ = ℓ₁ sin θ + ρ_A(cos θ − cos ψ) + ℓ₂ sin ψ,
  X = ℓ₁ cos θ + ρ_A(sin ψ − sin θ) + ℓ₂ cos ψ + ρ_T(1 + sin ψ).

The solution is **ℓ₂ = 11.0634 mm** and **X = 67.8486 mm**.

**Node table for arm U.** Arm D is its image under z ↦ −z.

| part | from (x, z) | to (x, z) | direction at start (x, z) | length |
|---|---|---|---|---|
| drift S→A_UR | (67.8486, 0) | (17.8579, 0.9638) | (−0.99981, +0.01928) | 50 |
| arc A_UR, turn 0.62422 rad | (17.8579, 0.9638) | (12.0507, 2.9620) | (−0.99981, +0.01928) | 6.2422 |
| leg A_UR→T | (12.0507, 2.9620) | (3.2, 9.6) | (−0.8, +0.6) | 11.0634 |
| arc T, turn 2.21430 rad (126.87°) | (3.2, 9.6) | (0, 8) | (−0.8, +0.6) | 4.4286 |
| **common straight segment** | (0, 8) | (0, −8) | (0, −1) | **16** |
| arc B | (0, −8) | (−3.2, −9.6) | (0, −1) | 4.4286 |
| leg B→A_LL | (−3.2, −9.6) | (−12.0507, −2.9620) | (−0.8, +0.6) | 11.0634 |
| arc A_LL | (−12.0507, −2.9620) | (−17.8579, −0.9638) | (−0.8, +0.6) | 6.2422 |
| drift A_LL→R | (−17.8579, −0.9638) | (−67.8486, 0) | (−0.99981, +0.01928) | 50 |

The **arm length** is 2ℓ₁ + 2ℓ₂ + 2h + 2ρ_A(ψ − θ) + 2ρ_T(π/2 + ψ) = **159.468 mm**.

- Arm **U**: S → A_UR → T → (down the segment) → B → A_LL → R.
- Arm **D**: S → A_LR → B → (up the segment) → T → A_UL → R.

**What the table shows.**
- *Splitting.* The arms leave S at ±19.278 mrad. After the 50 mm drift they are 2ℓ₁ sin θ = 1.9277 mm apart. The A magnets then turn them from 19 mrad to 36.87°. The A poles can start at |z| = 0.5 mm, which leaves a 1 mm gap around the axis.
- *Fillets.* The T arc has tangent length ρ_T tan((π/2 + ψ)/2) = 4 mm. This length is outside the 16 mm. The segment runs from edge to edge, so no fillet cuts into it.
- *Recombining.* The arms reach R at ±19.278 mrad. The R crystal gives −ħg to arm U and +ħg to arm D. Both arms then travel along −x in one central output beam.
- *Unwanted beams.* An aperture plate in front of the A magnets has two slits at z = ±0.96 mm. It blocks the ±2g beams, which are at ±1.93 mm. A stop on the axis between the A magnets and the segment blocks the direct beam. Both parts are C₂ₓ-symmetric.

`verify_all.py` integrates each arm forward from S. The turn direction in each magnet comes from the Lorentz force, not from the drawing. Both orbits end exactly on R (C1). The angles at S and R match ħg (C2). The segment, the joints, and the pole outlines are checked in C3, C4, C15, and C16. The exact checks use one rational angle inside the enclosure of sin⁻¹(λ/d₂₂₀).

Each of T and B is a **non-reciprocal separator**: the force −e v×B changes sign with v. One magnet turns U in from the S side *and* turns D out toward the R side. No electrostatic mirror is needed. At 100 keV, Bρ = 1.1173×10⁻³ T·m. An electrostatic bend at 2 mm radius would need E = Eρ/ρ = 1.84×10⁵ V / 2 mm ≈ 92 MV/m, which is not practical.

**Correction to the first version.** The first version used a polygon with X = 6 and H = 8. It did not close. Its legs left S at 53.13°, not at 19 mrad. With ρ = 2 mm its fillets take 6 mm at each end of the segment, so the straight part is 4 mm and the arm is 21.99 mm long. Check C17 reproduces these reviewer numbers. All polygon numbers are withdrawn.

### 1.3 Symmetries of the ideal layout

- **C₂ₓ**: rotation by π about the x-axis, (x, y, z) ↦ (x, −y, −z). It fixes S and R. It swaps T and B, A_UR and A_LR, A_UL and A_LL. Fields satisfy φ(C₂ₓr) = φ(r) and **A**(C₂ₓr) = C₂ₓ**A**(r). As a result, B(C₂ₓr) = C₂ₓB(r), so −B₀ŷ at T maps to +B₀ŷ at B.
- **ΠₓT**: the mirror x ↦ −x combined with time reversal. It swaps S and R, and the right and left A magnets. The fields satisfy φ(Πₓr) = φ(r) and B(Πₓr) = ΠₓB(r); a uniform B_y in a magnet centred on x = 0 satisfies this (check C14).
- **Π_y**: the mirror y ↦ −y (the plane of the device). It maps each arm onto itself.

To keep these symmetries under current noise, wire every coil in series with its symmetry partner. Then supply noise in one common current keeps the symmetry exactly.

The central orbits obey (checks C6, C7, C8, all exact, on lines and arcs):

  r_D(t) = C₂ₓ r_U(t),  r_D(t) = Πₓ r_U(𝒯 − t),  hence r_U(𝒯 − t) = −r_U(t),  v_U(𝒯 − t) = v_U(t).

Here 𝒯 is the S→R transit time.

### 1.4 Closure for all energies: why the quadrupoles are needed [MODEL: hard-edge magnets, thin quadrupoles]

The nodes above are for p = p₀. A real beam has an energy spread, so the closure must also hold for p₀(1 + δ).

Use the coordinates (q, q′, δ) along arm U. Here q is the offset normal to the orbit. Let M be the linear map from S to R, including both crystal kicks. The layout is symmetric under inversion with time reversal (C8). With K = diag(−1, 1, 1) this gives

  (MK)² = 1. (check C19, exact)

Write η and η′ for the dispersion entries of M, and a, b, c for (q|q), (q|q′), (q′|q). The third column of (MK)² = 1 gives (1 − a)η + bη′ = 0 and (1 + a)η′ = cη. So if η = 0 and b ≠ 0, then η′ = 0 too. **One condition makes both dispersions vanish.** It is met when the position dispersion is zero at the centre of the segment: an off-energy orbit through the centre is its own inversion image, so it starts at S and ends at R.

- **Without quadrupoles** the layout fails this test: η = 712.5 mm and η′ = 2.76. For 0.3 eV FWHM, a 1σ energy offset is δ = 6.9×10⁻⁷. It moves the arms apart at R by 0.99 µm and tilts them by 3.8 µrad. The resulting fringe period is 0.97 µm, so the fringe washes out for beams of that size.
- **With one quadrupole at each leg midpoint**, the condition is linear in 1/f. Its solution is 1/f = 0.31930 mm⁻¹, f = 3.132 mm. That is 178.4 T/m over 2 mm. Then η = η′ = 0 exactly (C18).

The quadrupoles sit on the central orbit, where their field is zero. They do not change any node, length, area, or moment. Placed as C₂ₓ and Πₓ images of each other, they keep both symmetries. An independent nonlinear off-energy trace confirms the result (C20). The remaining second-order term is 2.1×10³ mm·δ², about 1 pm.

The linear map with quadrupoles has (q|q) = 154. The beam is therefore strongly magnified in this plane. The two arms have the same linear map, so magnification does not separate them. The optics is not otherwise optimized (Section 11, gap 2).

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

**Theorem 3.** In the ideal layout, the first-order phase difference φ_U − φ_D vanishes for every uniform static E, B, gravity field, and uniform rotation, in every direction. The speed profile is time-symmetric by C8, so Lemma 3.1 applies with the speed-dependent weights.

Checks C10 and C11 verify the two geometric facts exactly on the closed orbit with its arcs. The oriented area of the loop U − D is 0, with lobes of ∓240.165 mm² (a figure eight), and ∫_U r ds = ∫_D r ds. Negative controls: a "Sagnac-type" layout that recombines on the split side encloses 480.33 mm²; if the recombiner plane is 1 mm early, the arms do not meet.

*Remark.* The C₂ₓ part alone also cancels time-dependent uniform E_x and B_x exactly (Theorem 1(f)). The components that need ΠₓT are cancelled only for quasi-static fields. The residual scales with the time derivative of the field multiplied by the transit time 𝒯 ≈ 0.97 ns.

---

## 5. Proposition 5 — what is left: gradients and vibration

### 5.1 Field gradients [EXACT for the closed orbit; MODEL for the field]

The leading residual magnetic term comes from a gradient of B_y. The Aharonov–Bohm phase of the loop U − D is (e/ħ)∬δB_y dA. For δB_y = G_x x + G_z z this is (e/ħ)(G_x M_x + G_z M_z). The arcs are integrated exactly. The results are

- lobe areas ∓240.165 mm², total exactly 0 (C10);
- |M_x| = 5591.45 mm³ and M_z = 0 exactly (C12).

The sensitivity is 8.495×10⁹ rad per T/m. For a 0.1 rad phase budget, gradient noise must stay below **1.18×10⁻¹¹ T/m** (0.012 nT/m).

This is 29 times stricter than the value in the first version (3.43×10⁻¹⁰ T/m), which used the polygon that did not close. The 50 mm drifts at the 19 mrad angle put loop area far from the centre, and M_x weights area by x.

For comparison, a Sagnac-type layout with the same lobes (480.33 mm²) needs *uniform*-field stability below 1.37×10⁻¹³ T (G5). It would also respond to rotation with 9.92 rad per rad/s.

An electric quadrupole term δΦ = K_xz·xz gives Δφ = (e/ħv)·K_xz·(∫_U xz ds − ∫_D xz ds). The bracket has magnitude 6042.9 mm³. The sensitivity is 55.86 rad per V/m² (C13).

### 5.2 Rigid shifts of single elements [MODEL: first-order eikonal]

If one element moves by **u**, the phase of an arm that passes it changes by −Δ**p**·**u**/ħ. Here Δ**p** is the momentum the element gives to that arm. The closed layout fixes every Δ**p**, so the arm phase difference follows directly:

| moved element | phase | shift for 0.1 rad |
|---|---|---|
| T alone, along x | 2k cos ψ = 2.716 rad/pm | 0.037 pm |
| T alone, along z | 0 | — |
| one A magnet, worst direction | 2k sin((ψ−θ)/2) = 1.042 rad/pm | 0.096 pm |
| crystal S against crystal R, along z | 4π/d₂₂₀ = 0.0654 rad/pm | 1.53 pm |
| all magnets together, any direction | 0 | — |
| T and B together, along x | 0 | — |

A constant offset only shifts the fringe, within the path tolerance of Section 7. *Relative vibration* during the measurement washes it out. So the magnets must share one rigid body, and the relative motion must stay well below 0.1 pm. This is a severe requirement. We do not show that it can be met.

---

## 6. Proposition 6 — spin-rotation pairing [MODEL: Thomas–BMT, planar layout]

In the planar layout all fields that bend the beam act about ŷ, so all spin rotations commute. In a bending element at constant γ, the spin rotation is k_type(γ)·(bend angle). Here k_mag = 1 + aγ for a dipole, and an electrostatic bend or a crystal has another coefficient.

C8 gives v_U(𝒯−t) = v_U(t), so U's direction sequence is a palindrome. The bends pair as (S, R), (A_UR, A_LL), and (T, B). Each pair has the same element type, the same γ, and opposite angles. The net spin rotation along U is therefore 0. By C₂ₓ, the same holds for D. Checks D1 and D2 verify this exactly. Negative control: making the bend A_LL electrostatic breaks the pairing.

---

## 7. Proposition 7 — a one-sided mirror layout cannot reach overlap [MODEL: linear dispersion]

Take a Gaussian energy spectrum with standard deviation σ_E and an uncompensated path difference δL. Linear dispersion gives dk/dE = 1/(ħv). The visibility factor is then |⟨e^{iδL(k−k₀)}⟩| = exp[−½(δLσ_E/ħv)²].

- For V ≥ 0.9, δL ≤ √(2 ln(10/9))·ħv/σ_E. This is **0.390 µm** for 0.3 eV FWHM and **0.167 µm** for 0.7 eV FWHM ([ILLUSTRATIVE] source spreads).
- A mirror 1 mm from the crossing gives δL = 2 mm and an exponent of **2.77×10⁶**.

In the symmetric layout δL = 0 by Theorem 1, for every energy. A fabrication asymmetry enters only through the tolerance above.

---

## 8. Coulomb pair phases in the closed device

Two electrons are inside the device at the same time. The second one follows the first with arrival delay s/v. "Same-arm" means UU or DD. "Cross-arm" means UD or DU. We give phase *magnitudes*; every true phase has the opposite sign (repulsion).

**One geometry for both pair types.** Both arms use the same line x = y = 0 on the segment. Two electrons never have exactly the same transverse position, because the beam has a finite radius. Let b be the size of the offset between them. In the device calculation it points along y. We use the same b for same-arm and cross-arm pairs. For Gaussian beams with rms radius w per axis, b²/(4w²) is exponentially distributed, so ⟨ln b⟩ = ln(2w) − γ_E/2, where γ_E is Euler's constant. We take b = 1.5 µm. This is the log-mean offset for **w = 1.0 µm** ([ILLUSTRATIVE], check F3).

### 8.1 Theorem 4 — the cross-arm phase on a straight segment [MODEL]

**Model.** Two electrons move on straight parallel lines at distance b, with velocities ±vẑ. The interaction is counted only while both are inside a segment of length L. Work to first order in α. The field of a uniformly moving charge is used exactly:
 φ₂ = (q/4πε₀)·γ/√(γ²Δz² + b²), A₂ = u₂φ₂/c², L_int = −q₁φ₂(1 − v₁·u₂/c²).

**Theorem 4.** A pair that meets at z_m, with |z_m| ≤ L/2, shares the segment while −X ≤ Δz ≤ X, where X = L − 2|z_m|. The magnitude of its phase is

  Φ_ctr(z_m) = K·asinh(γX/b), K = α(1+β²)/β.

For any two meeting points with |z_m| ≤ ηL/2, η < 1,

  |Φ_ctr(z_m) − Φ_ctr(z_m′)| ≤ K·ln(1/(1−η)).

This bound does not depend on L, b, or γ.

*Proof.* Δz = 2vt, so ∫γ dt/√(γ²Δz²+b²) = (1/v)asinh(γX/b). The prefactor e²(1+β²)/(4πε₀ħ) equals αc(1+β²), which gives K. For the bound, take a ≥ a′ > 0. Then (a+√(a²+1))/a = 1+√(1+1/a²) ≤ 1+√(1+1/a′²) = (a′+√(a′²+1))/a′, so asinh a − asinh a′ ≤ ln(a/a′). Finally X ranges over [(1−η)L, L]. ∎

*Lorentz check.* In the rest frame of one electron, the other moves at w = 2v/(1+β²) with γ_w = γ²(1+β²). The rest-frame prefactor 1/w equals the lab prefactor (1+β²)/(2v) (F1, exact).

**Numbers for the real segment** (L = 16 mm, b = 1.5 µm): K = 0.0173115. Φ_ctr is 0.17566 rad at the centre and 0.16366 rad at |z_m| = 4 mm. The η = ½ bound is K ln 2 = 0.0119994 rad (F4). The random offset b adds an rms spread K·π/(2√6) = 0.0111 rad.

On the segment alone, a pair with delay s meets at |z_m| = s/2, so X = L − s. A same-arm pair co-moves for the time (L − s)/v and collects Φ_same = α(L−s)/(βγ√(γ²s²+b²)). Interval enclosures give:

| s (mm) | Φ_same, segment | Φ_cross, segment | χ = Φ_same − Φ_cross |
|---|---|---|---|
| 1 | 0.13966 | 0.17454 | −0.03488 |
| 2 | 0.06517 | 0.17335 | −0.10818 |
| 4 | 0.02793 | 0.17068 | −0.14275 |
| 8 | 0.00931 | 0.16365 | −0.15434 |
| 12 | 0.00310 | 0.15166 | −0.14856 |
| 15 | 0.00062 | 0.12765 | −0.12703 |

These numbers are for the segment only. The drifts, legs, and bends hold 143 mm of the 159 mm arm. They must be included.

### 8.2 Theorem 5 — pair phases on the whole layout [MODEL: prescribed orbits, free space, first order in α]

**Model.** Each electron follows its central orbit, with the offset b in y. To first order in α, the phase is the current–current interaction with the time-symmetric photon propagator:

  Φ_jk(s) = αc² ∬ dt₁dt₂ (1 − **β**₁·**β**₂) δ(c²(t₁−t₂)² − |**r**₁−**r**₂|²)
   = αc · ½ Σ_{ret, adv} ∫ dt₁ (1 − **β**₁·**β**₂)/(R ∓ **R**·**β**₂).

This is half the retarded plus half the advanced Liénard–Wiechert interaction (the direct-interaction action of Wheeler and Feynman). It includes retardation and the curvature of the arcs. For uniform motion it reduces to the field used in Theorem 4. Here j, k ∈ {U, D} are the arms of the two electrons and both events lie between S and R.

**Theorem 5.** Let the layout have the C₂ₓ symmetry.

(a) Φ_UU(s) = Φ_DD(s) =: Φ_same(s) and Φ_UD(s) = Φ_DU(s) =: Φ_cross(s), for every s.

(b) Contributions with at least one event on the x-axis, before S or in the central beam after R, are the same for all four arm choices. So χ(s) := Φ_same(s) − Φ_cross(s), computed between S and R, is the complete arm-dependent phase. For N electrons the pair phase is a common phase plus ½Σ_{i<j} χ(s_ij)σ_iσ_j, with σ = ±1 for U and D.

(c) Take an electron and independent partners, all with 50:50 arm populations. The partners are not measured. Then the coherence of the electron is multiplied by the real factor ∏_i cos χ(s_i). For a random (Poisson) beam of current I the average factor is

  V_C = exp[−(2I/ev)·J], J = ∫₀^∞ (1 − cos χ(s)) ds.

*Proof.* (a) The integrand depends only on t₁ − t₂, |**r**₁−**r**₂|, and **β**₁·**β**₂. A common rotation C₂ₓ of both orbits leaves all three unchanged. It maps the pair UU to DD and UD to DU. (Averages over symmetric distributions of the offset are unchanged too.) (b) Let event 2 be on the x-axis. C₂ₓ fixes that event and its velocity, and maps electron 1 from U to D. The contribution is therefore independent of arm j. The same holds with the electrons exchanged. If both events are on the axis there is no arm choice. The four values Φ_jk then equal ½(Φ_same+Φ_cross) + ½χσ_jσ_k plus a common term. (c) The pair phase is diagonal in the arm basis. Tracing one partner gives ½(e^{iχ} + e^{−iχ}) = cos χ. Phases among partners cancel in the trace. For a Poisson process with density I/(ev) per unit s on each side of the electron, the average of a product of factors f(s_i) is exp[−(2I/ev)∫(1−f)ds]. ∎

*Limit of (b).* After R only the central beam is modelled. A partner that leaves R in a side beam is off the axis and is not covered.

### 8.3 Numbers for the closed device [NUMERICAL]

`verify_all.py` evaluates Φ_jk on the lines and arcs of Section 1.2, from S to R. Both pair types use b = 1.5 µm.

| s (mm) | Φ_same (rad) | Φ_cross (rad) | χ (rad) |
|---|---|---|---|
| 0.5 | 2.96038 | 1.32724 | +1.63314 |
| 1 | 1.47862 | 0.95870 | +0.51991 |
| 2 | 0.73965 | 0.65065 | +0.08900 |
| 4 | 0.37297 | 0.43827 | −0.06530 |
| 8 | 0.19330 | 0.31318 | −0.11988 |
| 12 | 0.13345 | 0.26918 | −0.13573 |
| 15 | 0.10903 | 0.25289 | −0.14385 |
| 20 | 0.08384 | 0.11427 | −0.03043 |
| 30 | 0.05683 | 0.06023 | −0.00340 |
| 50 | 0.02935 | 0.02994 | −0.00059 |

Three regimes are visible.
- **s < 16 mm.** Cross-arm pairs meet head-on inside the segment. This adds the logarithm of Theorem 4. The device value obeys dΦ_cross/d ln b = −K (F10). A beam ten times wider lowers Φ_cross by K ln 10 = 0.040 rad.
- **s > 16 mm.** Cross-arm pairs do not meet on the segment. The head-on term is absent.
- **All s.** Near S and R the arms are at most 1.93 mm apart and run almost parallel. There a cross-arm pair with s of a few mm or more behaves almost like a same-arm pair. Both phases then get nearly the same 1/s term. It cancels in χ but not in Φ_cross.

Tests of the quadrature: closed forms for co-moving pairs (F6) and head-on pairs (F7) on a line; Theorem 5(a) and exchange of the integration particle (F8); a finer rule (F9); the slope −K (F10).

### 8.4 Effect on the proposed experiment

The proposed current is 1 pA. The probability that another electron is inside is at most 1.21×10⁻² (Section 9). With the table above, J = 0.94 mm, plus at most 0.1 mm from s < 0.05 mm. So Theorem 5(c) gives a Coulomb visibility loss 1 − V_C ≈ **8×10⁻⁵**. The factor is real, so it does not shift the fringe. In the same model V_C falls to 0.9 at about 1.3 nA. Coulomb noise is therefore not a limit for the single-electron experiment at 1 pA.

### 8.5 Remark 4.3 — negative finding, now for one consistent geometry

The Kitagawa–Ueda one-axis-twisting strength of a pair is χ(s), the *difference* between the same-arm and cross-arm phases. The reason: N_AN_B and N_A² + N_B² both contain S_z², with opposite signs. The first version compared same-arm pairs at d = 0 with cross-arm pairs at d = 1 mm on 1 m lines. That comparison is withdrawn. In the closed device, with the same line, the same b, and the same end points for both pair types, the change from s = 4 mm to s = 15 mm is:

- Φ_same: from 0.373 to 0.109 rad (change 0.264).
- Φ_cross: from 0.438 to 0.253 rad (change 0.185).
- χ: from −0.065 to −0.144 rad. It also changes sign at s = 2.73 mm.

So the finding is stronger than before. The logarithmic bound of Theorem 4 holds on the common segment only. It does **not** hold for the cross-arm phase of the whole device: from s = 4 to 8 mm that phase changes by 0.125 rad, while the segment bound is K ln(3/2) = 0.0070 rad. Counter-propagation in this layout does not make the twisting strength independent of the electron separation. We do not claim that this device is a useful Coulomb squeezer. Another method, for example the screening channels proposed in arXiv:2507.09243, would be needed.

### 8.6 Benchmark only — parallel lines, not this device

The co-moving formula with L = 1 m and s = 2.6 cm gives αL/(βs) = 0.51196 rad. This reproduces the **0.51 rad** example of arXiv:2507.09243 in its non-relativistic form (F13). The relativistic co-moving value is lower by 1/γ², giving 0.358 rad. This tests the formula against the literature. No number of this benchmark is used for the device.

---

## 9. Coherence budget at the design point (all numbers from `verification_output.txt`)

| item | value | status |
|---|---|---|
| γ, β at 100 keV | 1.1956951, 0.54822086 | EXACT (CODATA band) |
| λ | 3.7014366 pm | EXACT |
| v | 1.6435248×10⁸ m/s | EXACT |
| Bρ, Eρ | 1.1173142×10⁻³ T·m, 1.836334×10⁵ V | EXACT |
| splitting angle θ, separation after 50 mm | 19.278 mrad, 1.9277 mm | EXACT |
| common straight segment | 16 mm | EXACT (closed orbit) |
| arm length, crossing time, transit time | 159.468 mm, 0.4851 ns, 0.9703 ns | EXACT (closed orbit) |
| dipole fields | 0.5587 T (T, B; 2 mm), 0.1117 T (A; 10 mm) | EXACT |
| quadrupoles for zero dispersion at R | f = 3.132 mm; 178.4 T/m × 2 mm | MODEL (Section 1.4) |
| population split, simultaneity, opposite p_z | exactly 50:50, Δt = 0, ⟨p_z⟩_D = −⟨p_z⟩_U | Theorem 1 |
| uniform E, B, g, Ω (static) | 0 at first order | Theorem 3 |
| B_y gradient noise for 0.1 rad | < 1.18×10⁻¹¹ T/m | Prop. 5 |
| electric quadrupole sensitivity | 55.86 rad per V/m² | Prop. 5 |
| relative vibration for 0.1 rad | T along x: 0.037 pm; one A magnet: 0.096 pm; S against R: 1.53 pm | Prop. 5, MODEL |
| path-length tolerance, V ≥ 0.9 | 0.390 µm (0.3 eV FWHM); 0.167 µm (0.7 eV FWHM) | Prop. 7, ILLUSTRATIVE spread |
| asymmetric potential (phase knob) | 9.244×10³ rad/V for a 1 mm electrode. A 2π scan needs 0.68 mV. Differential noise between partner electrodes must stay ≲ 10 µV for 0.1 rad | EXACT scale |
| single-electron regime at 1 pA | P(second electron in the device) ≤ 1.21×10⁻² | MODEL (Poisson) |
| Coulomb visibility loss at 1 pA | ≈ 8×10⁻⁵ | Theorem 5, NUMERICAL |
| net spin rotation per arm | 0 | Prop. 6 |

The "offset variant" row of the first version (lines at y = ±0.5 mm) is removed. It is not part of the closed layout.

---

## 10. Experimental protocol (proposed, not performed)

1. Use a 100 keV TEM column with a cold FEG at ≤ 1 pA. Put the beam on the C₂ₓ axis (the x-axis of the device).
2. Split it with a thin Si membrane at a zone axis. Keep the ±(220) beams with the two-slit aperture 50 mm downstream, where they are 1.93 mm apart. Turn them with the A dipoles toward T and B. Wire every coil in series with its symmetry partner.
3. Bend the arms with the T and B dipoles into the shared z-axis segment in opposite directions, then out toward the left A dipoles and R. Set the four quadrupoles so that a small change of the gun voltage does not separate the arms at R.
4. **Momentum resolution.** Take the R crystal out. Count the T-exit (+p₀ẑ) and B-exit (−p₀ẑ) electrons. Optionally, add a weak B_y kick at the segment centre. It gives the two components *opposite* transverse kicks ±eB_kℓ_k/p, which directly shows the opposite longitudinal motion.
5. **Phase-sensitive measurement.** Put the R crystal in. Detect the central output beam. Scan φ with a sub-mV electrode on one leg. Apply Theorem 2 to the measured P(φ) to obtain a certified lower bound on |ρ₊₋| at the crossing.
6. **Controls.** Unbalancing a symmetric pair of coils must move the fringe (Theorem 1(f) is violated on purpose). Adding a uniform field with Helmholtz coils must *not* move it at first order (Theorem 3).

---

## 11. Open gaps (stated plainly)

1. **No experiment.** The card's main requirement, an experimental demonstration, is not met.
2. **No full electron-optical simulation.** The central orbit now closes with finite bend radii, and the first-order dispersion at R is zero. The magnets are still hard-edge sectors and the quadrupoles are thin lenses. Fringe fields, aberrations, vertical (y) focusing, and the large magnification of the present optics are not optimized. The symmetry theorems need only the symmetries, not these details.
3. **Mechanical stability.** Section 5.2 asks for relative vibration well below 0.1 pm between magnets. We do not show how to reach it. Tolerances for unequal magnet *currents* in symmetry partners are not derived.
4. **Johnson-noise decoherence** from pole pieces and electrodes near separated arms is not quantified. This is the effect measured by Sonnentag & Hasselbach and treated for magnetic noise by Uhlemann, both cited in arXiv:2507.09243 (refs. [65], [63]). It needs the real electrode geometry.
5. **Inelastic scattering in the two crystals.** It lowers flux and may add an incoherent background. An energy filter is assumed but not designed. Which-path information from radiation in the bends is not computed.
6. **Theorems 3, 4, and 5 are first-order results on prescribed orbits.** Theorems 4 and 5 are for free space: image charges and screening by the pole pieces are ignored. The whole-device phases are numerical, not interval-enclosed.
7. **Coulomb noise for many-electron use.** Section 8.5 shows that the twisting strength of this layout depends on the electron separation. This does not affect the single-electron experiment at 1 pA (Section 8.4).

---

## 12. References (checked online, 2026-12-31)

- S. Even-Haim, E. Nussinson, R. Ben-Maimon, A. Gorlach, R. Ruimy, E. Shahmoon, O. Schwartz, I. Kaminer, "Quantum Metrology in Transmission Electron Microscopy", arXiv:2507.09243 (v2, 18 Nov 2026). The full text was read. It states that the counter-propagating state "remains unsolved". It gives the 0.51 rad example (2.6 cm, 100 keV, 1 m).
- M. Kitagawa, M. Ueda, Phys. Rev. Lett. **67**, 1852 (1991). Full text read (Osaka University repository, hdl 11094/77658). It contains the Coulomb coupler H = ħgN_AN_B, the co-/counter-propagating forms of the interaction, and the statement that "the counterpropagating scheme is useful to suppress the residual terms".
- F. Hasselbach, M. Nicklaus, "Sagnac experiment with electrons", Phys. Rev. A **48**, 143 (1993). Bibliographic record checked.
- J. A. Wheeler, R. P. Feynman, "Classical Electrodynamics in Terms of Direct Interparticle Action", Rev. Mod. Phys. **21**, 425 (1949). Bibliographic record checked (authors.library.caltech.edu/48015); full text not read. It is cited for the name of the interaction in Theorem 5. The formulas used are written out in Section 8.2.
- NIST Digital Library of Mathematical Functions, §5.2(ii), Eq. 5.2.3: Euler's constant γ_E = 0.57721 56649… (dlmf.nist.gov/5.2). The verifier also computes it.
- CODATA 2022 values, NIST (physics.nist.gov/cuu), read on 2026-12-31: c, h, e (exact); m_e = 9.1093837139(28)×10⁻³¹ kg; m_ec² = 0.51099895069(16) MeV; α = 7.2973525643(11)×10⁻³; ε₀ = 8.8541878188(14)×10⁻¹² F/m; a(Si) = 5.431020511(89)×10⁻¹⁰ m; ħ = 1.054571817…×10⁻³⁴ J·s.
