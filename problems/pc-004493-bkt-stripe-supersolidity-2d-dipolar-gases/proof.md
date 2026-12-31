# PC-4493 (PC-004493): BKT coherence loss versus stripe melting in two-dimensional tilted-dipole stripe supersolids

**Contributor (sole):** Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

**Status: Partial Result.** This is not a full solution. The card asks for experimental data, and this work has no new data. It gives exact structural theorems, exact mean-field stiffness formulas, a quantitative ordering criterion, and certified numbers for the parameters of He et al. (arXiv:2512.13280). Section 9 lists the open gaps.

---

## 0. Summary of results

Notation. Dipoles point along d = (sin θ, 0, cos θ). The gas is confined along z with oscillator length l_z. The in-plane dipole projection is along x. The stripes are modulated along y and elongated along x. φ is the condensate phase. Θ is the stripe phase, defined by n(r) = n̄ + Σ_j ρ_j e^{ij(G₀y + Θ(r))}. The thermal wavelength is λ_T = h/(2π m k_B T)^{1/2}. The phase-space density is D = n̄ λ_T².

The reduced stiffnesses are

- K_φ = (n_s^{xx} n_s^{yy})^{1/2} (superfluid density, geometric mean), and
- K_Θ = (m/ħ²) (J_Θ^x J_Θ^y)^{1/2} (stripe stiffness, converted to a density).

Main results:

1. **Decoupling (Theorem 1).** The symmetries forbid every bilinear coupling between ∇φ and ∇Θ. Two independent symmetry sets each forbid it: time reversal (ψ → ψ*) alone, or the two spatial symmetries C₂ about y and the mirror y → −y. The Gaussian theory is two independent anisotropic XY models.
2. **No fractional defects (Theorem 2).** The eGPE ground state can be chosen nonnegative. So the condensate has a nonzero uniform harmonic c₀ = ⟨√n⟩ > 0. The defects then form the lattice Z² of (vortex, dislocation) windings. Half-vortex–half-dislocation composites, which occur in Larkin–Ovchinnikov and spin–orbit stripes (where c₀ = 0), do not exist here.
3. **Two separate BKT transitions (Theorem 3).** Coherence is lost by a BKT transition with the universal jump K_φ λ_T² = 4 → 0 and η_φ = 1/4. This holds whether or not the stripes are still ordered. Stripe melting is a separate dislocation-unbinding BKT transition with K_Θ λ_T² = 4 and η_G = 1/4. A composite defect never unbinds first. T_φ = T_m only on a codimension-one set, which is a multicritical line. The sector with the smaller reduced stiffness disorders first.
4. **Exact orientational stiffness (Theorem 4).** In the quasi-2D eGPE, for any contrast:
   J_Θ^x = [3 g_dd sin²θ / (√(2π) l_z G₀²)] Σ_{j≠0} F(|j| G₀ l_z/√2) |ρ_j|², with F(q) = √π q e^{q²} erfc(q).
   This is strictly positive for 0 < θ < 90°. So the tilt pins the stripe direction, and stripe quasi-order survives at T > 0. (An isotropic 2D smectic has no such order at T > 0; see Toner and Nelson.)
5. **Weak-contrast law (Theorem 7).** Near a continuous stripe onset, K_Θ/K_φ = κ C² + O(C⁴). Here κ = (tan θ/4) Φ(q*) and Φ(q)² = [F/(qF')]·[1 − qF''/F']/2. Φ ≥ 1/√2 for all q (Lemma 6). C is the density contrast. q* = G* l_z/√2 is the dimensionless roton momentum.
6. **Ordering criterion (Corollary 8).** Stripe melting happens at a phase-space density D ≥ D_m = 4/(κC²). The coherence transition happens at D_c. If D_m > D_c, the stripes melt first.
7. **He et al. parameters (certified).** ¹⁶⁶Er, θ = 70°, ε_dd = 1.46, ω_z = 2π×820(7) Hz, n̄ = 100 μm⁻². These give l_z = 272.6 nm, q* ∈ [0.1888, 0.1966], Φ(q*) ∈ [0.925, 0.940], κ ∈ [0.635, 0.646]. For the reported Leggett superfluid fraction f_s = 0.90 (single-harmonic contrast C = 0.436): T_m^(0) ∈ [55.4, 56.3] nK and D_m ∈ [32.6, 33.2]. For the uniform gas, D_c ≤ 12.1. **Prediction: in this weakly modulated regime the stripes melt first. Phase coherence is lost later, at the BKT point of the unmodulated gas.**
8. **Strong-contrast regime (eGPE numerics + certified arithmetic).** At the same interaction parameters, the infinite-system T = 0 eGPE has a strongly first-order stripe onset. The onset lies between n̄ = 150 and 180 μm⁻². The stripe state has C ≈ 0.99 and f_s ≈ 0.06–0.12. At n̄ = 200 μm⁻²: J_Θ^x = 51.4, J_φ = 0.2506, and J_Θ^y ≈ 0.518, all in units of ħ²n̄/m. The ratio is J_Θ/J_φ ≈ 20.6. **In this regime coherence is lost first, and a normal (incoherent) stripe phase is left over a wide temperature range.** This is consistent with the incoherent stripes that He et al. observe at θ = 80°.
9. **Diagnostic (Section 7).** The one-body momentum distribution has peaks at k = jG₀ŷ. Their algebraic exponents obey the sum rule η_j = η_φ + j² η_G. A single coherence measurement of the central and first side peaks therefore gives both η_φ and η_G. So it tells which order is lost first.

All exact identities, all interval enclosures, and 13 negative controls are in `verify_all.py`. Its output is in `verification_output.txt`.

---

## 1. Model and conventions

**Energy functional (quasi-2D eGPE).** The transverse profile is a fixed Gaussian of width l_z = (ħ/mω_z)^{1/2}. The 2D field ψ(r), with n = |ψ|², has energy

E[ψ] = ∫ d²r [ (ħ²/2m)|∇ψ|² + e_LHY(n) ] + ½ ∫∫ d²r d²r' n(r) U(r − r') n(r').

e_LHY is the local Lee–Huang–Yang term. Its 3D coefficient (32/3) g (a_s³/π)^{1/2} Q₅(ε_dd) does not depend on the dipole direction. So e_LHY(n) is an isotropic local function of n.

**Kernel.** Average the 3D kernel g[1 + ε_dd(3(k̂·d)² − 1)] over the Gaussian k_z distribution. The cross term k_x k_z is odd in k_z and drops out. With q = k l_z/√2 and k_x = k cos φ_k this gives

Ũ(k) = [g/(√(2π) l_z)] { 1 + ε_dd(3cos²θ − 1) − 3 ε_dd F(q) [cos²θ − sin²θ cos²φ_k] },

F(q) = ⟨k²/(k² + k_z²)⟩ = √π q e^{q²} erfc(q).

The integral representation of F is checked against the series by rigorous Riemann sums (verifier B1). At fixed |k|, Ũ is smallest for k ∥ ŷ (cos φ_k = 0). So the roton and the stripe modulation are along y. The kinetic, contact and LHY terms are isotropic. **The only dependence on stripe orientation is the term +3 ε_dd g sin²θ F(q) cos²φ_k/(√(2π) l_z).**

**Dimensionless dipolar strength.** With g_dd = 4πħ²a_dd/m:

d := 6 √(2π) n̄ a_dd l_z cos²θ.

Along y, the k-dependent part of Ũ is −(ħ²/(m n̄ l_z²)) d F(q). The kinetic part of the inverse static response is ħ²k²/(4mn̄) = (ħ²/(m n̄ l_z²)) q²/2. So the roton minimum at T = 0 is at the unique root q* of

h(q) := q − d F'(q) = 0.

The root is unique because h(0) = −d√π < 0, h(∞) = ∞, and h' = 1 − dF'' > 0 by Lemma 6.

**Symmetries.** The functional E has these symmetries: global U(1) (ψ → e^{iα}ψ); in-plane translations; C₂y: (x, z) → (−x, −z), which maps d → −d (the kernel is even in d); the mirror M_y: y → −y; and complex conjugation T: ψ → ψ*. Mirror x → −x alone is not a symmetry when 0 < θ < 90°.

---

## 2. Lemma 6: properties of F (self-contained proof)

Let v(q) = √π e^{q²} erfc(q). Then F = q v, and v satisfies v' = 2qv − 2.

**Lemma 6.** For every q > 0:

C₂(q) := 2q/(1 + 2q²) < v(q) < C₃(q) := 2(1 + q²)/(q(3 + 2q²)) < C₁(q) := 1/q.

Consequently, for q > 0: 0 < F < 1, F' > 0, F'' < 0, F ≥ qF', and Φ(q) ≥ 1/√2. Also v is strictly decreasing.

*Proof.* Take a rational function C. Let D = C − v. Then D' = 2qD + R[C] with R[C] := C' − 2qC + 2. So (D e^{−q²})' = R[C] e^{−q²}. As q → ∞, C e^{−q²} → 0 and v e^{−q²} = √π erfc(q) → 0. Hence

D(q) e^{−q²} = −∫_q^∞ R[C](s) e^{−s²} ds.

Exact algebra (verifier A1) gives:
R[C₁] = −1/q²,  R[C₂] = 4/(1 + 2q²)²,  R[C₃] = −6/(q²(3 + 2q²)²).
So C₁ − v > 0, C₂ − v < 0 and C₃ − v > 0. Also C₃ < C₁ because 2(1 + q²) < 3 + 2q².

Treat v as a symbol with v' = 2qv − 2. Then exact differentiation (verifier A1) gives:
F' = (1 + 2q²) v − 2q = (1 + 2q²)(v − C₂) > 0,
F'' = 2q(3 + 2q²) v − 4(1 + q²) = −2q(3 + 2q²)(C₃ − v) < 0,
F − qF' = 2q³ (C₁ − v) > 0,  1 − F = q(C₁ − v) > 0.
v' = 2q(v − C₁) < 0.

For Φ: Φ² = [F/(qF')]·[1 − qF''/F']/2. Here F/(qF') ≥ 1 and 1 − qF''/F' ≥ 1. So Φ² ≥ 1/2. ∎

(The bounds C₂ and C₃ are convergents of Laplace's continued fraction for the Mills ratio. The ODE proof above does not depend on that fact.) The verifier checks the signs and the ordering C₂ < v < C₃ < C₁ with interval arithmetic at q ∈ {0.01, 0.1, 0.25, 0.5, 1, 2, 4} (B2). It also checks Φ(10⁻⁴) → 2^{−1/2} and Φ([0.15, 0.40]) ⊂ [0.87, 1.21] (B3, B4).

---

## 3. Theorem 1 (Gaussian decoupling of phase and stripe)

Coarse-grain the equilibrium state. Keep the Goldstone fields φ and Θ and integrate out all massive fields, including the coarse density δn̄. The result is an effective classical Hamiltonian H_eff[φ, Θ] with the symmetries of Section 1. These symmetries act on g = (∂_xφ, ∂_yφ, ∂_xΘ, ∂_yΘ) as the sign patterns

C₂y: (−, +, −, +),  M_y: (+, −, −, +),  T: (−, −, +, +).

Under M_y, n̄ + ρ e^{i(G₀y + Θ)} maps to n̄ + ρ e^{i(−G₀y + Θ(x,−y))}. So Θ → −Θ. Then ∂_yΘ (compression) is even and ∂_xΘ (rotation) is odd. Under T, φ → −φ and the density, and so Θ, is unchanged.

**Theorem 1.** The most general quadratic gradient energy allowed by these symmetries is

H_eff^(2) = ½ ∫ d²r [ J_φ^x (∂_xφ)² + J_φ^y (∂_yφ)² + J_Θ^x (∂_xΘ)² + J_Θ^y (∂_yΘ)² ],

with J_φ^i = (ħ²/m) n_s^{ii}. No φ–Θ bilinear survives under T alone, and none survives under {C₂y, M_y} alone.

*Proof.* Average a generic symmetric 4×4 matrix over the group (verifier A2). T alone sets every (φ, Θ) cross entry to zero. {C₂y, M_y} generates a Klein group that contains the sign pattern of T. Averaging over it leaves only the diagonal. The negative control N3 (keep only C₂y) leaves a (∂_yφ)(∂_yΘ) entry, so the check fails, as it must. ∎

*Higher orders.* The leading allowed couplings are (∇φ)² ∂_yΘ and (∇φ)²(∇Θ)². At the Gaussian fixed line all fields are dimensionless. So these operators have scaling dimensions 3 and 4 and are irrelevant in 2D. Power counting shows that the KT flows of the two sectors decouple at long distances. This step uses standard RG and is not a rigorous theorem.

---

## 4. Theorem 2 (defect lattice) and Theorem 3 (two separate BKT transitions)

**Theorem 2.** Every minimizer ψ of E can be replaced by |ψ| without raising E. So the stripe ground state can be taken nonnegative. Then its zero harmonic c₀ = ⟨ψ⟩ = ⟨√n⟩ is > 0. In the coarse-grained condensate ψ = e^{iφ} Σ_j c_j e^{ij(G₀y + Θ)}, single-valuedness requires a + jb ∈ Z for every j with c_j ≠ 0. Here (a, b) are the windings of (φ, Θ) in units of 2π. Since c₀ ≠ 0, a ∈ Z, and then b ∈ Z. The defect lattice is Z².

*Proof.* The diamagnetic inequality |∇|ψ|| ≤ |∇ψ| holds a.e. (Lieb–Loss, Thm 6.17). All other terms depend only on |ψ|². The winding rule is checked by enumeration in verifier A3. The same enumeration with c₀ = 0 (the Larkin–Ovchinnikov or spin–orbit stripe) admits (½, ½) (A3 contrast, negative control N4). At finite T, nothing forbids c₀ ≠ 0: the zero harmonic is invariant under every symmetry. ∎

**Theorem 3 (assumes the standard KT theory of 2D Coulomb gases).** Use Theorems 1–2.

(a) A defect (m, n) has logarithmic energy π(m² J_φ + n² J_Θ) ln R, with J_φ = (ħ²/m) K_φ and J_Θ = (ħ²/m) K_Θ. Its fugacity has RG eigenvalue 2 − π(m² J_φ + n² J_Θ)/k_BT. A composite (m ≠ 0, n ≠ 0) is relevant only if both (1,0) and (0,1) are relevant. So elementary defects always unbind first (verifier A4). Negative control N5: with a bilinear cross stiffness the composite (1,1) can unbind first, so the check fails.

(b) **Coherence loss is BKT.** At T_φ, J_φ^R jumps from 2k_BT/π to 0. Equivalently, K_φ λ_T² jumps from 4 to 0 and η_φ = k_BT/(2πJ_φ^R) = 1/4 (verifier A5). This holds whether the stripes are ordered or not, because the sectors decouple.

(c) **Stripe melting is BKT.** At T_m, K_Θ λ_T² = 4. The density correlator of harmonic j then decays with exponent j² η_G, with η_G = 1/4 at T_m.

(d) **Ordering rule.** If T_φ < T_m, then K_φ^R(T_φ⁻) = 4/λ²_{T_φ} ≤ K_Θ^R(T_φ) ≤ K_Θ^{bare}(T_φ). If T_m < T_φ, the same holds with φ and Θ exchanged. (In KT flow, K^R ≤ K^{bare}.) So the sector with the smaller reduced stiffness disorders first.

(e) T_φ = T_m needs two independent conditions to coincide. So it happens only on a codimension-one set. At such a point, the composite fugacity has eigenvalue 2 − 2 − 2 = −2 and is irrelevant. The coincidence is then two simultaneous but still decoupled KT transitions.

*Consequences for the phase diagram.* There are four phases. SS: QLRO in both φ and Θ (supersolid). SF: unmodulated anisotropic superfluid. NS: normal stripe, meaning QLRO stripes without phase coherence. N: normal fluid. The SS–SF line is dislocation BKT. The SS–NS line is vortex BKT.

---

## 5. Exact stiffness formulas in the eGPE (Theorem 4, Proposition 5)

Take a stripe state with wavevector G n̂_α, where n̂_α = (−sin α, cos α), and a 1D profile f along n̂_α. Its energy per area is

E[f; G, α] = E_kin[f; G] + ⟨e_LHY(n)⟩ + ½ Σ_j Ũ(jG n̂_α) |ρ_j[f]|².

Only the dipolar term depends on α. On it, cos²φ_k = sin²α exactly. So E[f; G, α] = E₀[f; G] + 𝒞 s S[f] with

s = sin²α,  𝒞 = 3 g_dd sin²θ/(√(2π) l_z),  S[f] = ½ Σ_{j≠0} F(|j| q₁)|ρ_j|²,  q₁ = G l_z/√2.

**Theorem 4 (exact orientational stiffness).** Assume the stripe minimizer f₀ at α = 0 is unique up to translation and continuous in s. Then

J_Θ^x = (1/G₀²) d²E/dα²|₀ = (2𝒞/G₀²) S[f₀] = [3 g_dd sin²θ/(√(2π) l_z G₀²)] Σ_{j≠0} F(|j| G₀ l_z/√2) |ρ_j|².

In units of ħ²n̄/m:

Â := (d tan²θ/(2q₁²)) Σ_{j≠0} F(|j|q₁)|ν_j|²,  with ν_j = ρ_j/n̄.

*Proof.* E(s) = min_f (E₀ + 𝒞 s S) is a minimum of affine functions of s. So E(0) + 𝒞 s S[f_s] ≤ E(s) ≤ E(0) + 𝒞 s S[f₀]. Continuity gives E'(0) = 𝒞 S[f₀]. Then s = α² − α⁴/3 + … gives E''(α = 0) = 2𝒞 S[f₀]. Profile relaxation enters only at O(α⁴). This is the envelope (Danskin) argument. It is checked exactly on a Landau model in verifier A9. Negative control N10 uses the factor 1 in place of 2 and fails.

The coefficient of (∂_xΘ)² is g_αα/G₀². The reason: ∂_xΘ = G₀ α, and the change in |G| is O(α²), which enters with ∂_G E = 0. The derivatives at fixed μ and at fixed n̄ agree, because ∂_α∂_n E = 0 at α = 0. ∎

*Remarks.*
1. J_Θ^x > 0 for 0 < θ < 90° and any nonzero modulation (verifier C0; N13 shows θ = 0 gives 0). So stripes of tilted dipoles have a nondegenerate stiffness tensor. Their dislocations unbind at a finite T_m. At θ → 0, J_Θ^x ∝ sin²θ.
2. The same identity holds at finite T in any RPA-type theory, r(k) = χ₀⁻¹(k, T) + Ũ(k), as long as χ₀ is isotropic. The α-dependence still enters only through Ũ.

**Proposition 5 (mean-field bounds).** Let f₀ be the true stripe minimizer at its equilibrium G₀.
(a) *Leggett is exact for stripes:* n_s^{xx} = n̄ and n_s^{yy} = 1/⟨1/n⟩. So J_φ^{(0)} = (ħ²n̄/m)(⟨ν⟩⟨1/ν⟩)^{−1/2}.
(b) *Affine upper bound:* use the stretched profile f₀(G y/G₀) as a trial state at wavevector G. It touches E(G) at G₀. Hence

J_Θ^y ≤ (ħ²/(4m G₀²)) ⟨(∂_y n)²/n⟩ + ½ Σ_{j≠0} j² Ũ_y''(|j|G₀) |ρ_j|²,

with Ũ_y''(k) = −(ħ²/m) 3√(2π) a_dd l_z cos²θ F''(k l_z/√2) > 0. In units of ħ²n̄/m:

B̂ := ¼⟨ν_u²/ν⟩ − (d/4) Σ_{j≠0} j² F''(|j|q₁)|ν_j|².

The fixed-μ stiffness is smaller still, because ω_GG = f_GG − f_Gn²/f_nn.
(c) Hence J_Θ/J_φ ≤ Ξ[n] := (Â B̂)^{1/2} (⟨ν⟩⟨1/ν⟩)^{1/2}. Ξ is computable from a measured or computed profile.

*Proof of (a).* With ψ = √n e^{iφ}: |∇ψ|² = (∇√n)² + n(∇φ)². The density response to a twist is even in the twist. So to second order the twist cost is (ħ²/2m) min_φ ∫ n₀(∂φ)². For a twist along y this gives the harmonic mean 1/⟨1/n⟩. For a twist along x, the cross term ∫ n₀(y) ∂_xχ vanishes, so the result is n̄. *(b)* Kinetic energy scales as G². The LHY, contact and ρ_j are invariant under the stretch. The dipolar term gives ½Σ_j j² Ũ''(jG)|ρ_j|². Two functions that touch at a common minimum point are ordered in their second derivatives. ∎

---

## 6. Weak-contrast law (Theorem 7) and ordering criterion (Corollary 8)

Near a continuous onset the stripe state is ψ = √n̄ (1 + a cos(G* y)) + O(a²). So ν₁ = a + O(a³) and ν_{|j|≥2} = O(a²). The contrast is C = (n_max − n_min)/(n_max + n_min) = 2a + O(a³), because the O(a²) terms are even under u → u + π. With r(k) = ħ²k²/(4mn̄) + Ũ(k) + e_LHY''(n̄), Landau theory gives J_Θ^y = |ρ₁|² ∂²_{k_y} r and J_Θ^x = |ρ₁|² ∂²_{k_x} r at the roton (verifiers A8 and A9). At the roton ∂_{|k|} r = 0, so ∂²_{k_x} r is purely the orientational term of Theorem 4.

**Theorem 7.** Along a continuous stripe branch of the T = 0 eGPE:

K_Θ / K_φ = κ C² + O(C⁴),  κ = (tan θ/4) Φ(q*),  Φ(q)² = [F(q)/(qF'(q))]·[1 − qF''(q)/F'(q)]/2 ≥ ½.

Separately: J_Θ^x/(ħ²n̄/m) = (C²/4) d tan²θ F(q*)/q*² and J_Θ^y/(ħ²n̄/m) = (C²/8)(1 − dF''(q*)). The roton condition d = q*/F'(q*) removes d.

*Proof.* |ρ₁|² = n̄²C²/4. The curvatures are ∂²_{k_x} r = (ħ²/(mn̄)) d tan²θ F/q² and ∂²_{k_y} r = (ħ²/(2mn̄))(1 − dF''). The superfluid side is J_φ = (ħ²n̄/m)(1 − C²)^{1/4} + O(C⁴) (verifier A7: ⟨1/ν⟩ = (1 − C²)^{−1/2}; f_s = (1 − C²)^{1/2} to all orders for a single harmonic; N8 fails). ∎

So K_Θ is O(C²) and vanishes at the onset, while K_φ stays near n̄. Weakly modulated stripes always melt first. The prefactor κ ≥ tan θ/(4√2) depends only on the tilt and the roton momentum.

**Corollary 8 (phase-space-density criterion).** Suppose J_Θ does not grow under renormalization. Then T_m ≤ T_m^(0) := π ħ² K_Θ^{bare}/(2 m k_B). Equivalently, the stripes melt at a phase-space density D ≥ D_m := 4 n̄/K_Θ^{bare} = 4/(κC²) (weak contrast). Let D_c be the phase-space density of the coherence transition. If D_m > D_c, then T_m < T_φ.

The converse statement is also useful. "Coherence first" (T_φ < T_m) needs a superfluid fraction K_φ/n̄ = 4/D(T_φ) < κC² at the coherence transition.

---

## 7. Observables that decide the question

1. **Universal jumps.** K_φ λ_T² = 4 at T_φ, and K_Θ λ_T² = 4 at T_m. K_φ can be obtained from the anisotropic moment of inertia, or from the g₁ ellipticity below.
2. **Momentum-peak sum rule.** Theorems 1 and 3 imply that the one-body density matrix, averaged over position, contains Σ_j c_j² e^{ijG₀Δy} |Δ|^{−η_φ}|Δ|^{−j²η_G}. So the momentum distribution near k = jG₀ŷ diverges as |k − jG₀ŷ|^{η_j − 2}, with η_j = η_φ + j² η_G (verifier A6; N7 shows that a φ–Θ cross covariance would break the rule). In a box of size L the peak height scales as L^{2 − η_j}. The difference η₁ − η₀ = η_G. So one interference measurement gives both exponents.
   - *Stripes first (weak contrast):* η₁ − η₀ reaches 1/4 while η₀ < 1/4. Above T_m the side peaks lose their power law and the central peak keeps it. The central exponent reaches 1/4 later, at T_φ.
   - *Coherence first (strong contrast):* η₀ reaches 1/4 while the stripe structure factor S(k ≈ G₀) still has j²η_G < 1/4. Above T_φ, every interference peak goes away. The density stripes stay ("normal stripe" phase, as at θ = 80° in He et al.).
3. **g₁ ellipticity.** The contours of g₁ are ellipses x²/J_φ^x + y²/J_φ^y = const. Their axis ratio is (n_s^{xx}/n_s^{yy})^{1/2}. In mean field it is (⟨ν⟩⟨1/ν⟩)^{1/2}: 1.05 for f_s = 0.90 and 3.99 for the strongly modulated eGPE state (Part D).
4. **Finite size.** Over N_s stripes the stripe-phase correlation is about N_s^{−η_G}. At η_G = 1/4 and N_s = 3 this is 0.76. So 2–4 stripes cannot show the melting transition. A box with N_s ≳ 20, plus finite-size scaling of S(G₀) ∝ L^{2 − η_G}, is needed.

---

## 8. Application to the experiment of He et al. (arXiv:2512.13280)

**Inputs.** ¹⁶⁶Er (m = 165.93029(1) u), a_dd = 65.5 a₀ (widened to [65, 66] a₀), ε_dd = 1.46, θ = 70°, ω_z = 2π×820(7) Hz. h and k_B are exact SI values. u and a₀ are CODATA values with ±1σ intervals. Reference density n̄ = 100 μm⁻²; this is the value used in the paper's stability diagram, which also gives l_z = 272 nm.

**Certified outputs (`verify_all.py` Part C).**

| quantity | enclosure |
|---|---|
| l_z | [271.40, 273.73] nm |
| d (n̄ = 100 μm⁻²) | [0.1642, 0.1682] |
| roton root q* | [0.18878, 0.19657], unique |
| G* | [0.975, 1.024] μm⁻¹ (period ≈ 6.1–6.4 μm) |
| Φ(q*) | [0.9247, 0.9393] |
| κ = tanθ Φ/4 | [0.6351, 0.6452] |
| κ (n̄ = 200 μm⁻², q* ∈ [0.290, 0.321]) | [0.705, 0.754] |
| D at 30 nK, n̄ = 100 μm⁻² | [61.22, 61.23] |

Stripe-melting scales from the weak-contrast law (n̄ = 100 μm⁻²):

| contrast C | κC² | T_m^(0) (nK) | D_m = 4/(κC²) |
|---|---|---|---|
| 0.20 | [0.0254, 0.0259] | [11.7, 11.9] | [155.0, 157.5] |
| 0.30 | [0.0571, 0.0581] | [26.2, 26.7] | [68.9, 70.0] |
| 0.436 (f_s = 0.90) | [0.1206, 0.1226] | [55.4, 56.3] | [32.6, 33.2] |
| 0.60 | [0.2286, 0.2323] | [105.0, 106.7] | [17.2, 17.5] |

**Coherence transition of the unmodulated gas.** The effective 2D coupling is g̃ = √(8π)(a_s/l_z)[1 + ε_dd(3cos²θ − 1)] ∈ [0.00225, 0.00232]. The Prokof'ev–Ruebenacker–Svistunov result for weakly interacting 2D gases, D_c = ln(380/g̃), then gives D_c < 12.1 (certified, C3). With only the contact coupling g̃ is ≈ 0.044 and D_c ≈ 9.1. Using this formula for tilted dipoles near a roton is a heuristic (gap G4).

**Conclusion for the weakly modulated state** (the reported f_s = 0.90 and C ≈ 0.44). D_m ≈ 33 > 25 > D_c (C4). So the stripes reach their BKT point at a phase-space density where the gas is still deep in the superfluid regime. For the opposite order, the superfluid fraction would have to fall below κC² ≈ 0.12 at D > 33. In a weakly interacting 2D gas the jump happens at f_s = 4/D_c ≳ 0.33. **Prediction: on heating, the stripes melt first, near or below T_m^(0) ≈ 56 nK if C stays at 0.44. Algebraic phase coherence survives, and is lost later by the BKT transition of the unmodulated anisotropic gas.** This matches the cylindrical PIMC of arXiv:2610.23687 (modulation lost first, superfluid signal remains above melting) in its weak-modulation regime.

**Strongly modulated regime (Part D).** I scanned the infinite-system T = 0 eGPE with an exploratory float solver (embedded in `verify_all.py --egpe`) at the same interaction parameters. The uniform state is linearly stable up to n̄ ≈ 210 μm⁻². But a strongly modulated stripe state already has lower energy between n̄ = 150 and 180 μm⁻². The onset is therefore strongly first order, directly into C ≈ 0.99 and f_s ≈ 0.06–0.12. At n̄ = 200 μm⁻² (G₀ l_z = 0.305) the verifier certifies, for the stored profile:
- J_Θ^x ∈ [50.76, 51.98] ħ²n̄/m (Theorem 4),
- J_φ ∈ [0.2506, 0.2507] ħ²n̄/m (Leggett).

So J_Θ > J_φ whenever J_Θ^y > 0.00124 ħ²n̄/m. The float finite-difference value at fixed μ is J_Θ^y = 0.518 ħ²n̄/m. That is more than 400 times the threshold. The stiffness ratio is J_Θ/J_φ ≈ 20.6. **In this regime coherence is lost first.** A wide normal-stripe window follows. This matches the incoherent stripes of He et al. at θ = 80°, and the 2D stripe PIMC result (Bombín et al. 2019, as summarized in arXiv:2610.23687 Sec. V) that superfluidity disappears before the modulation.

**Crossover.** The single-harmonic version of the bound Ξ (Part E, an illustration only) crosses 1 between C = 0.90 (Ξ = 0.889) and C = 0.95 (Ξ = 1.212). So, in mean field at θ = 70°, the change from "stripes first" to "coherence first" happens only for strong modulation: C ≈ 0.9–0.99, f_s ≈ 0.06–0.4. There the multicritical point T_φ = T_m must lie, along any path of contrasts.

**Answer to the card, as far as this theory goes.**
- The loss of algebraic phase coherence is a BKT transition with the universal jump K_φλ_T² = 4 and η_φ = 1/4, in all regimes.
- It does not happen at the same temperature as stripe melting, except on a fine-tuned multicritical line.
- Weakly modulated stripes (like the reported 70° state, f_s ≈ 0.9) melt first. Coherence is then lost at the BKT point of the unmodulated gas at the same density and confinement.
- Strongly modulated stripes (f_s ≲ 0.1) lose coherence first, while stripe quasi-order persists. In that case T_φ is set by K_φ ≈ n̄ f_s^{1/2}, which is far below the unmodulated value.

---

## 9. What is proven, what is assumed, and open gaps

**Proven (exact, given the stated model):** Lemma 6; Theorem 1 (quadratic order); Theorem 2; Theorem 4 (given a unique, continuous minimizer); Proposition 5; the algebra of Theorem 7; all certified numbers in Parts B–E.

**Assumed from established external theory:** KT renormalization of 2D vector Coulomb gases: the universal jump, η = 1/4, the monotone decrease of K, and the irrelevance of higher couplings by power counting. These are standard but not proven for this continuum model. Fröhlich–Spencer prove a KT phase only for lattice models.

**Open gaps.**
- **G1.** A first-order transition could preempt either BKT transition. This is not excluded.
- **G2.** All stiffness values are mean-field (T = 0 eGPE) or Landau/RPA values. The actual T_m and T_φ need renormalized finite-T stiffnesses. They would come from classical-field or PIMC simulations, which I did not run.
- **G3.** The weak-contrast law assumes a continuous onset. In the infinite system at the He et al. parameters, the T = 0 onset is first order (Part D). The weakly modulated trapped state (f_s = 0.90, from finite-T teGPE) involves trap and thermal effects outside this model. The contrast must therefore be taken at the temperature of interest. Thermal promotion of modulation (arXiv:2606.13502) can make C(T) larger than C(0).
- **G4.** D_c uses the contact-gas Prokof'ev–Svistunov formula with an effective coupling. This is a heuristic for tilted dipoles near a roton.
- **G5.** The Part D profile, and especially J_Θ^y, come from a float solver. Only the arithmetic on them is certified. The 400× margin makes the conclusion insensitive to J_Θ^y.
- **G6.** Trapped samples with 2–4 stripes show crossovers, not transitions (Section 7.4).
- **G7.** Competition with 2D droplet crystals (triangular or honeycomb) was not studied. Only unidirectional stripes are considered.
- **G8.** No new data. The card's question is ultimately experimental. This work gives the criterion, the predictions, and a measurement protocol that can decide it.

**Novelty statement.** I checked the card, the linked repository, and the four cited papers. To my knowledge these are new: the exact orientational-stiffness identity, the weak-contrast law with κ = tanθ Φ(q*)/4, the Z² defect argument that separates dipolar stripes from LO/SOC stripes, the momentum-peak sum rule as a diagnostic of the order, and the quantitative split into a "stripes-first" and a "coherence-first" regime. I did not do a full literature search.

---

## References (as used)

- Y. He et al., *Observation of a supersolid stripe state in two-dimensional dipolar gases*, arXiv:2512.13280 (2025).
- J. Sánchez-Baena, R. Bombín, J. Boronat, *Finite-temperature phase diagram of dipolar bosons in a cylindrical setup*, arXiv:2610.23687 (2026).
- J. Kusch, L. Chomaz, W. Kirkby, arXiv:2610.28621 (2026), finite-T teGPE for tilted dipoles.
- J. Sánchez-Baena, arXiv:2606.13502 (2026), Phys. Rev. A 114, 033323.
- J. M. Kosterlitz, D. J. Thouless (1973); D. R. Nelson, J. M. Kosterlitz (1977): KT transition and the universal jump.
- N. Prokof'ev, O. Ruebenacker, B. Svistunov (2001): BKT point of the weakly interacting 2D Bose gas, ξ ≈ 380.
- A. J. Leggett (1970, 1998): superfluid-fraction bounds.
- J. Toner, D. R. Nelson (1981): 2D smectics.
- L. Radzihovsky, A. Vishwanath (2009); E. Berg, E. Fradkin, S. Kivelson (2009): fractional defects in LO / pair-density-wave stripes.
- U. R. Fischer (2006): quasi-2D dipolar interaction kernel.
- E. H. Lieb, M. Loss, *Analysis*, Thm 6.17 (diamagnetic inequality).
