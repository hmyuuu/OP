# PC-3991 (PC-003991): Self-bound supersolid stripe droplets in attractive Raman spin-orbit-coupled condensates

**Classification: Partial Result.** This is not a Full Solution. The card asks for an experiment. We did not do an experiment. We give theory. It is model-exact where we say so. It turns the card's entry point into exact statements, and it gives a ³⁹K design point with certified numbers.

**Contributor:** Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

**Verifier:** `verify_all.py` (stdlib only, exact arithmetic). Its output is `verification_output.txt`. Check labels such as S1 and S5b below refer to sections of that output.

---

## 0. What the card asks, and what this document gives

The card asks for three things in one interaction regime:

1. a single droplet stays bound after release;
2. the droplet shows spontaneous internal stripe modulation;
3. the droplet shows superfluid coherence.

The entry point is: *"Identify an atomic mixture and Raman parameters where predicted droplet lifetimes exceed Raman heating timescales."*

This document gives:

* **Theorem 1.** This is a closed-form 3D bulk theory of the stripe droplet. It uses the Li–Pitaevskii–Stringari (LPS) stripe ansatz, the mean-field energy, and the Petrov LHY functional averaged over the stripe. Under explicit inequalities, the minimiser of the variational family is a balanced stripe state. This state is self-bound. Its density contrast is fixed to a certified window around ħΩ/(4E_r).
* **Lemma 2.** This is an exact series for the stripe average of n^{5/2}. All coefficients after the second are negative. A(1) = 64√2/(15π). It gives two-sided polynomial bounds.
* **Proposition 2.** On the balanced-stripe branch, the single-harmonic ansatz fails only through δg = g + g₁₂ and the LHY term. The large spin coupling g − g₁₂ does not enter. At δg = 0 the ansatz is an exact Gross–Pitaevskii (GP) eigenstate.
* **Proposition 3.** This covers unequal intraspecies couplings (g₁₁ ≠ g₂₂), as in real ³⁹K. The balanced stripe branch maps exactly onto the symmetric model. We give a closed formula for the two-photon detuning δ_c that compensates the asymmetry. We give a sufficient curvature condition. We give the exact extra attraction that the balanced stripe needs: (√a₁₁ − √a₂₂)²/2.
* **Theorem 4.** This covers photon scattering per Raman Rabi frequency, for any alkali atom and any two-beam geometry. It has two separate bounds.
  * *Spin-averaged:* Γ̄_sc/Ω_R ≥ Γ g(x)/(√2 κ Δ_FS) ≥ 2Γ/(κ Δ_FS). Here g(x) ≥ 2√2, with equality exactly at x = −2 ± √2. At the scalar tune-out point, g = 3 exactly.
  * *State-resolved:* the exact rate of any dressed pseudo-spin state, with the vector term and the coherence cross term. Its exact minimum over all two-beam geometries at fixed Ω_R follows. It is lower than the spin-averaged bound when ⟨σ_z⟩ ≠ 0.
* **Section 7.** This is a ³⁹K design point, |1,−1⟩ + |1,0⟩ near 56.5 G, with Raman light at the tune-out wavelength 768.97 nm. The numbers are certified within the model. At 30 % stripe contrast, the stripe scatters 0.632 s⁻¹ per atom with a σ⁺ beam and 0.609 s⁻¹ with a σ⁻ beam. The spin average is 0.646 s⁻¹. Every pseudo-spin state lies between 0.54 and 0.76 s⁻¹. The estimated three-body rate at the droplet density is 4–2400 s⁻¹. So in ³⁹K, Raman photon scattering is **not** the limiting timescale. This answers the entry point within the model.
* **Section 8.** This is a proposed experimental protocol. It is not proven or executed.
* **Section 9.** This is a complete list of open gaps.

---

## 1. Model and assumptions

Pseudo-spin-½ bosons of mass m. Two internal states ↑, ↓ are coupled by two Raman beams. In the gauge where the spin-orbit coupling (SOC) is along x, the single-particle Hamiltonian is

  h = (ħ²/2m)(−i∂ₓ − k_r σ_z)² + (ħΩ/2) σ_x + (ħδ/2) σ_z  (+ free motion along y, z).

The recoil energy is E_r = ħ²k_r²/2m. We write W = ħΩ and s₀ = W/(4E_r). The single-particle band has two minima if and only if s₀ < 1.

**(M1) Contact mean field.** e_MF = (g₁₁/2)n↑² + (g₂₂/2)n↓² + g₁₂ n↑n↓. We use ḡ = (g₁₁+g₂₂)/2, δg = ḡ + g₁₂, and g_{ij} = 4πħ²a_{ij}/m.

**(M2) LHY term.** We use the Petrov local functional [P1, Eq. (5)] on the line g₁₂² = g₁₁g₂₂: e_LHY = C₅ (g₁₁n↑ + g₂₂n↓)^{5/2}, with C₅ = 8m^{3/2}/(15π²ħ³). Petrov writes E_LHY/V = (8/(15π²)) m₁^{3/2}(g₁₁n₁)^{5/2} f(m₂/m₁, g₁₂²/(g₁₁g₂₂), g₂₂n₂/(g₁₁n₁)) with ħ = 1. For equal masses he gives f(1,x,y) = Σ± (1 + y ± √((1−y)² + 4xy))^{5/2}/(4√2). At x = 1 the root equals 1 + y, the minus branch vanishes, and f = (1+y)^{5/2}. This gives the form above (checked in S4). It is applied in local-density approximation (LDA) to the modulated density. SOC corrections to the Bogoliubov spectrum are neglected. Sachdeva et al. made the same approximation in 2D [S1]. See gap G3.

**(M3) LPS variational family 𝓕.** This is the ansatz of Li, Pitaevskii and Stringari [P2, Eq. (3)], with C₁, C₂ renamed C₊, C₋. With n̄ > 0, θ, k₁ ≠ 0, and C± ≥ 0 with C₊² + C₋² = 1:

  ψ↑ = √n̄ [C₊ cosθ e^{ik₁x} + C₋ sinθ e^{−ik₁x}],  ψ↓ = −√n̄ [C₊ sinθ e^{ik₁x} + C₋ cosθ e^{−ik₁x}].

We write s = sin2θ, c = cos2θ, u = 4C₊²C₋² ∈ [0,1], and β = C₊² − C₋². Then u = 1 − β². The value u = 1 is the balanced stripe. The value u = 0 is a plane wave.

**(M4) Bulk limit.** We compute energies per particle of a homogeneous (flat-top) liquid. "Self-bound" means three things. The energy per particle is minimised at a finite density n₀. The pressure is zero there. The energy is below the dilute-gas ground energy −E_r s₀².

**(M5) Raman light model.** This is used only in Section 6. Alkali ground state J = ½. Detunings Δ₁ (from D1) and Δ₂ (from D2) are large compared with all hyperfine splittings and the Raman frequency difference. They are small compared with the optical frequency (rotating-wave approximation). The D2:D1 line strength is 2:1, and both lines have one common linewidth Γ. The nuclear spin is a spectator during scattering. The rate Γ_sc counts every spontaneously scattered photon, elastic or not. It is summed over all final states.

---

## 2. Lemma 1: closed-form LPS energy (exact under M1, M3)

For every state in 𝓕 and every detuning δ, the energy per particle **without LHY** is

 ε = E_r[(k₁/k_r − c)² + s²] − (W/2)s + G₁(1 + u s²/2) + G₂(1−u)c² + (G_d + ħδ/2) β c,

with G₁ = n̄(ḡ+g₁₂)/4, G₂ = n̄(ḡ−g₁₂)/4, and G_d = n̄(g₁₁−g₂₂)/4.

The total density is n(x) = n̄[1 + √u s cos(2k₁x + φ₀)]. The spin density n↑ − n↓ = n̄βc is uniform.

*Proof.* Insert the ansatz. Each component is a sum of two plane waves at ±k₁. The cross terms e^{±2ik₁x} average to zero because k₁ ≠ 0.

* Kinetic energy of the e^{ik₁x} spinor: (ħ²/2m)[(k₁−k_r)²cos²θ + (k₁+k_r)²sin²θ] = E_r[(k₁/k_r)² + 1 − 2(k₁/k_r)c]. The e^{−ik₁x} spinor gives the same.
* Raman term: −(W/2)s.
* The cross terms of n↑ and n↓ are identical, n̄·2C₊C₋ sinθcosθ cos(2k₁x). So n is modulated and n↑ − n↓ is uniform.
* Write e_MF = (ḡ+g₁₂)n²/4 + (g₁₁−g₂₂)nm/4 + (ḡ−g₁₂)m²/4 with m = n↑ − n↓. Use ⟨n²⟩ = n̄²(1 + u s²/2), ⟨nm⟩ = n̄²βc, ⟨m²⟩ = n̄²β²c², and β² = 1 − u.

**Verified exactly:** S1 builds the GP energy directly from Laurent polynomials in e^{ik₁x}. The coefficients are rational. It compares the result with the closed form at 5 asymmetric, detuned sample points. Both kinetic forms are covered. Mutations NC1 and NC2 fail. ∎

**Cross-check with the source.** For g₁₁ = g₂₂, δ = 0 and k₁ = k_r c, Lemma 1 equals LPS Eq. (6) with their β = |C₁|²|C₂|² = u/4 and E_r = k₀²/2 (ħ = m = 1). Minimising over s gives the two branch energies of LPS Eq. (9). The branches are equal exactly at LPS Eq. (11), Ω^{(I–II)} = 2[(k₀²+G₁)(k₀²−2G₂)·2G₂/(G₁+2G₂)]^{1/2}. All three are checked exactly in S4.

Minimising over k₁ gives k₁ = k_r c and the band-bottom form ε_sp(s) = E_r s² − (W/2)s. Its minimum over s is −E_r s₀², reached at s = s₀. This equals the exact lower-band minimum of h for s₀ < 1.

---

## 3. Lemma 2: stripe average of the LHY term (exact)

Let A_p(s) = ⟨(1 + s cos φ)^p⟩_φ and A ≡ A_{5/2}. For 0 ≤ s ≤ 1:

(a) A(s) = Σ_{k≥0} c_k s^{2k}, with c_k = C(5/2, 2k) C(2k,k)/4^k. The recurrence is c_{k+1} = c_k (4k−5)(4k−3)/(16(k+1)²). The first terms are c₀ = 1, c₁ = 15/16, c₂ = −15/1024, c₃ = −25/16384.

(b) c_k < 0 for every k ≥ 2, and |c_{k+1}| ≤ |c_k| (k/(k+1))⁴.

(c) A(1) = 64√2/(15π) = 1.920674807… and A′(1) = 4√2/π.

(d) 1 + (15/16)s² − s⁴/32 ≤ A(s) ≤ 1 + (15/16)s² − (15/1024)s⁴.

(e) A′(s) ≤ (15/8)s on [0,1).

*Proof.*

(a) The binomial series of (1+y)^{5/2} converges absolutely and uniformly on |y| ≤ 1, because Σ|C(5/2,n)| < ∞. So we can average term by term. Odd powers of cos φ average to zero. ⟨cos^{2k}φ⟩ = C(2k,k)/4^k. The recurrence is the ratio of consecutive terms.

(b) For k ≥ 2, the factor (4k−5)(4k−3) is positive and c₂ < 0. So every later coefficient is negative. The inequality |c_{k+1}| ≤ |c_k|(k/(k+1))⁴ is equivalent to (4k−5)(4k−3)(k+1)² ≤ 16k⁴. Expand: (4k−5)(4k−3)(k+1)² = 16k⁴ − 33k² − 2k + 15, and 33k² + 2k − 15 > 0 for k ≥ 1.

(c) Use 1 + cos φ = 2cos²(φ/2). Then A(1) = 2^{5/2}⟨|cos ψ|⁵⟩ = 2^{5/2}·16/(15π). Differentiate under the average: A′(1) = (5/2)⟨cos φ(1 + cos φ)^{3/2}⟩ = 4√2/π.

(d) The terms with k ≥ 2 are negative and s^{2k} ≤ s⁴. So their sum lies between c₂s⁴ and s⁴ Σ_{k≥2} c_k = s⁴(A(1) − 31/16). By (b), the tail after K terms is at most |c_K|K/3. With K = 400, the verifier encloses A(1) in [1.92067480780, 1.92067480808]. This overlaps the closed form 64√2/(15π) evaluated with a Machin enclosure of π. So A(1) > 61/32, which gives the lower bound.

(e) Termwise differentiation for s < 1, with negative higher terms.

**Verified exactly:** S2. NC3 and NC4 fail. ∎

---

## 4. Lemma 3: bounds on R(s) = (1 + s²/2)³ / A(s)²

For 0 ≤ s ≤ 1: 1 − 3s²/8 ≤ R(s) ≤ 1.

*Proof.* Put y = s². Take L(y) = 1 + 15y/16 − y²/32 and U(y) = 1 + 15y/16 − 15y²/1024. Both are positive on [0,1], and L ≤ A ≤ U by Lemma 2(d).

* P₁ = L² − (1 + y/2)³ = y(3/8 + 17y/256 − 47y²/256 + y³/1024) ≥ 0. So R ≤ 1.
* P₂ = (1 + y/2)³ − (1 − 3y/8)U² = y²(309/512 + 3859y/8192 − 11025y²/1048576 + 675y³/8388608) ≥ 0. So R ≥ 1 − 3y/8.

Each quotient polynomial is shown to be positive on [0,1] by an exact Sturm-sequence root count (S3). The stronger mutated claim R ≥ 1 − y/4 fails (NC5). ∎

---

## 5. Lemma 4: density minimisation and the Petrov limit

For α < 0 < β: min_{n>0}(αn + βn^{3/2}) = 4α³/(27β²), reached at √n = −2α/(3β).

In the symmetric model (g₁₁ = g₂₂ = g, so the LHY energy per particle is B n^{3/2} with B = C₅g^{5/2}), a uniform balanced mixture has α = δg/4. This gives the bulk binding energy and density

 E_D = |δg|³/(432 B²) = (25π²/49152) ħ²|δa|³/(m a⁵),  n₀ = (25π/16384) δa²/a⁵.

Here n₀ is the total density. It equals n₁ + n₂ from Petrov's Eq. (7) [P1] at a₁₁ = a₂₂, with n_i = (25π/1024) δa²/(a₁₁a₂₂√a_ii(√a₁₁+√a₂₂)⁵) (checked exactly in S4). Petrov evaluates the energy numerically and gives no closed-form E/N. So the formula for E_D is our derivation, from Lemma 4 and his Eq. (5).

**Verified exactly:** S4 checks this as a rational identity in a formal symbol π. NC8 fails. ∎

**Lemma 5 (concavity in u).** In the symmetric model, at fixed (n̄, s) with s ≠ 0, the energy per particle including LHY is strictly concave in u ∈ [0,1].

*Proof.* The mean-field part is linear in u (Lemma 1). The LHY part is B n̄^{3/2} A(√u s) = B n̄^{3/2} Σ c_k s^{2k} u^k. Its second u-derivative is Σ_{k≥2} k(k−1)c_k s^{2k} u^{k−2}. This is negative by Lemma 2(b). ∎

So in the symmetric model, every minimiser over u is a balanced stripe (u = 1) or a plane wave (u = 0).

---

## 6. Main results

### Theorem 1 (bulk self-bound supersolid stripe droplet; symmetric model, M1–M4)

Assume g₁₁ = g₂₂ = g, δg = g + g₁₂ < 0, g − g₁₂ > 0, and 0 < s₀ = ħΩ/(4E_r) < 1. Define

 r = √(3E_D/(8E_r)),  s_PW = √(1 − |δg|/(g − g₁₂)).

Assume E_D < (8/3)E_r (so r < 1) and s₀(1 + r) < s_PW. Then the following hold.

1. The infimum of the energy per particle over 𝓕 (LHY included, k₁ ≠ 0) is attained.
2. Every minimiser is a **balanced stripe** (u = 1, k₁ = k_r√(1−s*²)), with s* ∈ [s₀(1−r), s₀(1+r)].
3. The minimiser has density n₀(s*) = (|δg|(1 + s*²/2)/(6B A(s*)))².
4. ε_min ≤ −E_r s₀² − E_D R(s₀) ≤ −E_r s₀² − E_D(1 − 3s₀²/8). This is strictly below the dilute-gas ground energy −E_r s₀². At n₀ the pressure n²∂ε/∂n is zero. So the state is a self-bound liquid.
5. Its total density is n₀[1 + s* cos(2k₁x + φ₀)]. The energy does not depend on φ₀, so the stripe position is chosen spontaneously (continuous translation symmetry is broken). The local spin densities are equal: n↑ = n↓ everywhere.
6. Every plane-wave state (u = 0) with s² ≤ s_PW² is **not** self-bound. Its energy per particle decreases monotonically as n̄ → 0.

*Proof.*

(i) **Lower bound for every state.** By Lemma 5, ε(u) ≥ min(ε(0), ε(1)).

* Stripe branch: α_S = (δg/4)(1 + s²/2) and β_S = B A(s). By Lemma 4, inf over n̄ is ε_sp(s) − E_D R(s).
* Plane-wave branch: α_P = δg/4 + (g−g₁₂)(1−s²)/4 and A(0) = 1. Since α_P ≥ δg/4, inf over n̄ is at least ε_sp(s) − E_D.

By Lemma 3, R ≤ 1. So every state has ε ≥ ε_sp(s) − E_D.

(ii) **Localisation.** Take the trial state u = 1, s = s₀, n̄ = n₀(s₀). It gives ε_* = ε_sp(s₀) − E_D R(s₀). Any state with ε ≤ ε_* satisfies E_r(s − s₀)² = ε_sp(s) − ε_sp(s₀) ≤ E_D(1 − R(s₀)) ≤ (3/8)E_D s₀². So |s − s₀| ≤ r s₀.

(iii) **Plane waves excluded.** On this window, s ≤ s₀(1+r) < s_PW, so α_P ≥ 0. Then every u = 0 state has ε ≥ ε_sp(s) ≥ ε_sp(s₀) > ε_*. Intermediate u is excluded by strict concavity (s ≠ 0, because r < 1).

(iv) **Existence.** On the compact window J = [s₀(1−r), s₀(1+r)] ⊂ (0,1), the minimum over (n̄, u) is the continuous function ε_sp(s) − E_D R(s). It is attained at u = 1 and n̄ = n₀(s). Outside J the energy is larger than ε_*.

(v) **Item 6.** If α_P ≥ 0, then α_P n̄ + B n̄^{3/2} is increasing in n̄.

The contrast statement follows from Lemma 1 with u = 1. ∎

*Remarks.*

* In the attractive regime, (g − g₁₂) ≈ 2g ≫ |δg|. So s_PW is close to 1: it is 0.984 at δa = −3a₀ for ³⁹K-like ā. The balanced stripe is then the ground branch for almost the whole two-minimum range s₀ < 1. This agrees with the 2D result of Sachdeva et al. [S1]. They find a first-order transition to a zero-minimum droplet only at Ω_c ≈ 1.89 in units where 4E_r = 2, that is, at ≈ 0.95 × 4E_r. We do not locate that transition. Theorem 1 is only a sufficient condition.
* The stripe contrast equals ħΩ/(4E_r) up to a relative error r = √(3E_D/(8E_r)). It does not need repulsive interspin interactions. This differs from the repulsive SOC stripe phase. There, contrast needs g₁₂ ≪ g, and ⁸⁷Rb gives under 5 % [E3].

### Proposition 2 (where the single-harmonic ansatz fails; exact)

Take the symmetric model, the mean field only, and a balanced stripe with k₁ = k_r c and s = s₀ (so θ is the exact lower-band eigen-spinor at ±k₁).

* If δg = 0, the state is an exact stationary solution of the two-component GP equations for every n̄. The chemical potential is the band energy.
* If δg ≠ 0, the GP residual outside span{e^{±ik₁x}} is exactly (δg/2)(n̄s/2)√n̄ a_{±1} e^{±3ik₁x} in each component.

The spin coupling G₂ never appears.

*Proof.* n↑ = n↓ pointwise, so g n↑ + g₁₂ n↓ = (δg/2) n(x). Then n(x)ψ produces only the harmonics ±k₁ and ±3k₁. Checked with exact Laurent polynomials in S1. NC11 fails. ∎

*Consequence.* The small parameter of the stripe ansatz is |δg| n̄ / E_r = 4|G₁|/E_r. It is not g n̄ / E_r. At the ³⁹K design point this is ≈ 0.16, while G₂ ≈ 1.3 E_r. This explains why the stripe droplet is well described by one harmonic even when the spin mean-field energy is comparable to E_r. It is still a variational statement (gap G2).

### Proposition 3 (unequal intraspecies couplings; balanced branch)

Let g₁₁ ≠ g₂₂, with ḡ = (g₁₁+g₂₂)/2 and δg_b = ḡ + g₁₂ < 0.

**(a) Mapping (exact).** For every detuning δ, every balanced state (β = 0, u = 1) in 𝓕 has exactly the energy per particle of the symmetric model with g → ḡ and δg → δg_b.

*Proof.* In Lemma 1, the G_d and δ terms are proportional to β. Under (M2), the LHY argument is g₁₁n↑ + g₂₂n↓ = ḡ n(x) when n↑ = n↓. ∎

Theorem 1 therefore holds on the balanced branch, with s_PW computed from ḡ − g₁₂.

**(b) Compensating detuning (exact).** The balanced branch is stationary under composition changes (∂ε/∂β = 0 at β = 0) if and only if

 ħδ_c = −n̄(g₁₁−g₂₂)/2 − (5/2) C₅ (g₁₁−g₂₂) ḡ^{3/2} n̄^{3/2} A_{3/2}(s).

At the bulk density, the LHY part divided by the mean-field part is (5/6)(|δa_b|/ā)(1 + s²/2) A_{3/2}(s)/A(s). At the design point this is 0.0527 (S7).

**(c) Composition curvature (sufficient condition).** At fixed (n̄, s), the second β-derivative is

 E″(0) = 2G₂c² + |G₁|s² − B̄ n̄^{3/2} s A′(s) + (15/4) C₅ n̄^{3/2} ḡ^{1/2} ((g₁₁−g₂₂)/2)² c² A_{1/2}(s),

with B̄ = C₅ḡ^{5/2}. Lemma 2(e) gives A′(s) ≤ (15/8)s. At the bulk density, B̄ n₀^{1/2} ≤ |δg_b|/4. So E″(0) > 0 whenever

 (ḡ − g₁₂)(1 − s²) > (15/16) s² |δg_b|.

**(d) Cost of balance (exact).** δg_b − δg_P = (√g₁₁ − √g₂₂)²/2 ≥ 0, where δg_P = g₁₂ + √(g₁₁g₂₂) is Petrov's criterion. Also, (ḡ+g₁₂)(ḡ−g₁₂) − (g₁₁−g₂₂)²/4 = g₁₁g₂₂ − g₁₂². Hence, on the balanced branch, g₁₂² − g₁₁g₂₂ ≥ (g₁₁−g₂₂)²/4. This is a fixed minimum distance from the Petrov line. For ³⁹K at 56.000 G (a₁₁ = 35.1, a₂₂ = 57.9, a₁₂ = −53.5 a₀ [E4]):

* the cost is 1.419 a₀;
* δa_P = −8.419 a₀ and δa_b = −7.000 a₀;
* the minimum relative departure from the Petrov line, (r−1)²/(4r), is 0.064.

These are checked in S4 and S7. NC12 fails.

*Open part.* We have not proved that the full Hessian in (β, n̄, s) is positive definite. δ_c depends on n̄ and s, so the cross derivatives do not vanish (gap G5).

### Theorem 4 (Raman photon scattering per Rabi frequency; any alkali, any two-beam geometry; M5)

Write the total field as ℰ = √I_a ε_a e^{−iω_a t} + √I_b ε_b e^{−iω_b t}, with unit vectors ε_a, ε_b. For any field e, define ζ(e) = −i e*×e. This vector is real. For σ⁺ light it is +ẑ; for σ⁻ light it is −ẑ; for linear light it is zero. σ is the Pauli vector of the **electron** spin. The quantisation axis z is along B.

**(a) Operators.** For a J = ½ ground state, the light shift and the photon-scattering rate are the operators

 V = K′[(2/Δ₂ + 1/Δ₁)|ℰ|² + (1/Δ₂ − 1/Δ₁) ζ(ℰ)·σ],

 Γ̂_sc = (K′Γ/ħ)[(2/Δ₂² + 1/Δ₁²)|ℰ|² + (1/Δ₂² − 1/Δ₁²) ζ(ℰ)·σ].

**(b) Spin-averaged bound.** The spin average of Γ̂_sc is Γ̄_sc = (K′Γ/ħ)(2/Δ₂² + 1/Δ₁²)(I_a + I_b). Let |a⟩, |b⟩ be ground states with m_b = m_a + 1, and κ = |⟨b|S₊|a⟩| ≤ 1. Let x = Δ₂/Δ_FS, so Δ₁ = Δ₂ + Δ_FS. Then the resonant Raman Rabi frequency satisfies

 Γ̄_sc / Ω_R ≥ Γ g(x) / (√2 κ Δ_FS),  g(x) = (3x² + 4x + 2)/|x(x+1)| ≥ 2√2.

So Γ̄_sc/Ω_R ≥ 2Γ/(κΔ_FS). **This is a statement about the spin average only.** It is not a lower bound for one given spin state.

**(c) State-resolved rate.** Take a dressed state ψ_a|a⟩ + ψ_b|b⟩ in the frame that rotates with the Raman beat note. Let p_a, p_b be the populations. Let σ_a = ⟨a|σ_z|a⟩, σ_b = ⟨b|σ_z|b⟩ and σ̄ = p_aσ_a + p_bσ_b. Let the Raman energy per particle be −(ħΩ_R/2)s. In the LPS family, s is the contrast parameter sin2θ of (M3). Average over the beat period and over the stripe. Then

 Γ_sc = Γ̄_sc + (K′Γ/ħ)(1/Δ₂² − 1/Δ₁²)(I_aζ_{a,z} + I_bζ_{b,z}) σ̄ − (Γ/2)(1/Δ₂ + 1/Δ₁) Ω_R s.

The second term is the **vector term**. The third term is the **coherence cross term**. It is Γ(1/Δ₂ + 1/Δ₁)/ħ times the Raman energy, so it does not depend on phase conventions.

**(d) State-resolved optimum.** Let v(x) = (2x+1)/(3x²+4x+2). It satisfies −1 ≤ v ≤ ½. Let q = v(x)σ̄, with |q| < 1. At fixed Ω_R, σ̄ and s, for every pair of polarisations and intensities,

 Γ_sc/Ω_R ≥ (Γ/Δ_FS) [ g(x)√(1−|q|)/(√2 κ) − (2x+1)s/(2x(x+1)) ].

This bound is attained. So it is the exact minimum over all two-beam geometries. For every detuning x it also gives

 Γ_sc/Ω_R ≥ (2Γ/(κΔ_FS)) [ √(1−|σ̄|) − κ|s|/√2 ],

whenever the bracket is positive.

**Equality cases.**

* g(x) = 2√2 if and only if x = −2 − √2 (red of D1 by (1+√2)Δ_FS) or x = −2 + √2 (between the lines).
* At the scalar tune-out point x = −2/3, g = 3 exactly. Working at tune-out costs a factor 3/(2√2) ≈ 1.061 in the spin-averaged bound. Also v = −½ and Δ_FS(1/Δ₂ + 1/Δ₁) = 3/2.
* In (b), the geometric inequality is an equality for I_a = I_b with a π beam (polarised along B) and a σ beam (circular, propagating along B). This is a 90° crossing, so k_r = k_L/√2.
* In (d), the geometric inequality is an equality for a π beam and a σ^h beam with helicity h = −sign(q) and I_σ/I_π = 1/(1−|q|).

*Proof.*

(1) **Operators.** Light with polarisation e excites the ground state to |L=1, e⟩⊗|χ⟩. Here χ is the electron spin. The upper fine-structure levels are selected by the projectors P_{3/2} = (2 + L·σ)/3 and P_{1/2} = (1 − L·σ)/3. With (L_k)_{ij} = −iε_{kij}, the expectation value ⟨e|L|e⟩ is −i e*×e = ζ(e). So

 3⟨e|P_{3/2}|e⟩ = 2|e|² + ζ·σ,  3⟨e|P_{1/2}|e⟩ = |e|² − ζ·σ.

V is the sum of these two terms with weights 1/Δ₂ and 1/Δ₁. The scattering amplitude into polarisation e′ and spin χ′ is ⟨e′χ′|(P_{3/2}/Δ₂ + P_{1/2}/Δ₁)|eχ⟩. Sum its square over all e′ and χ′. The projectors are orthogonal, so the D1–D2 interference cancels in this sum. What remains is P_{3/2}/Δ₂² + P_{1/2}/Δ₁². This gives Γ̂_sc. The vector part is traceless, so it drops out of the spin average.

*Checks against the source.* For σ^h light the line strengths are (2 + hσ_z)/3 for D2 and (1 − hσ_z)/3 for D1. These are the strengths in [P3, Sec. II B]. With 𝒫 g_Fm_F → 2𝒫m_J, V is [P3, Eq. (19)]. [P3] states that the same strengths apply to the scattering rate. For linear light, Γ̂_sc is [P3, Eq. (21)].

(2) **Cross term and Rabi frequency.** The beat part of ζ(ℰ) is w e^{−i(ω_b−ω_a)t} + c.c., with w = −i√(I_aI_b)(ε_a*×ε_b). In the rotating-wave approximation, ħΩ_R/2 = K′|1/Δ₂ − 1/Δ₁| |⟨b|w·σ|a⟩|. Since σ = 2S, w·σ = (w_x − iw_y)S₊ + (w_x + iw_y)S₋ + 2w_zS_z. Only S₊ connects m_a to m_a + 1. So |⟨b|w·σ|a⟩| = κ|w_x − iw_y|.

(3) **Proof of (c).** |a⟩ and |b⟩ have different m. So σ_z has no matrix element between them, and σ_x, σ_y have no diagonal element. The single-beam terms are static. They keep only the diagonal part, ζ_zσ̄. The transverse parts of ζ_a and ζ_b meet the a–b coherence, which rotates at the beat frequency. They average to zero. The two-beam terms rotate too. Only the S₊ part, multiplied by the a–b coherence, is static. The same matrix element appears in V with factor K′(1/Δ₂ − 1/Δ₁), and in Γ̂_sc with factor (K′Γ/ħ)(1/Δ₂² − 1/Δ₁²). The ratio of the two factors is Γ(1/Δ₂ + 1/Δ₁)/ħ. The V term is the Raman energy −(ħΩ_R/2)s. In the LPS stripe, the e^{±2ik₁x} parts of the coherence average to zero over the stripe, and ⟨σ_x⟩ = −s in pseudo-spin space for every C±.

(4) **Geometric bound for (b).** |w_x − iw_y|² ≤ 2(|w_x|² + |w_y|²) ≤ 2|w|². The Lagrange identity for complex vectors gives |w|² ≤ I_aI_b. And 2√(I_aI_b) ≤ I_a + I_b. As a check on the operator norm, (w·σ)†(w·σ) = |w|² + i(w*×w)·σ, with |i w*×w| ≤ |w|².

(5) **Geometric bound for (d).** Let e₀, e₊, e₋ be the π, σ⁺, σ⁻ components of a polarisation e. By (c), beam j has the static weight (2/Δ₂²+1/Δ₁²) I_j Q(ε_j), with Q(e) = |e|² + qζ_z(e) = |e₀|² + (1+q)|e₊|² + (1−q)|e₋|². A direct expansion gives |(ε_a*×ε_b)_x − i(ε_a*×ε_b)_y|² = 2|b₀a₋* − a₀*b₊|². By Cauchy–Schwarz,

 |b₀a₋* − a₀*b₊|² ≤ (|b₀|² + (1+q)|b₊|²)(|a₋|² + |a₀|²/(1+q)) ≤ Q(ε_b) Q(ε_a)/(1−|q|).

The last step uses 1/(1+q) ≤ 1/(1−|q|) and 1 ≤ (1−q)/(1−|q|). Then I_aQ(ε_a) + I_bQ(ε_b) ≥ 2√(I_aI_bQ(ε_a)Q(ε_b)) ≥ √2 √(1−|q|) |w_x − iw_y|. For q = 0 this is the bound used in (b). The coherence term depends only on Ω_R, s and x. So it does not change the optimisation.

(6) **Detuning bound.** With Δ_FS = Δ₁ − Δ₂: (2/Δ₂² + 1/Δ₁²)/|1/Δ₂ − 1/Δ₁| = g(x)/Δ_FS. Also Δ_FS(1/Δ₂ + 1/Δ₁) = (2x+1)/(x(x+1)), whose modulus is g(x)|v(x)|. The range of v follows from 1 + v = 3(x+1)²/(3x²+4x+2) and 1 − 2v = 3x²/(3x²+4x+2). The all-detuning form of (d) uses |v| ≤ 1 and g ≥ 2√2.

(7) **Sum-of-squares identities** in Q(√2):

* 3x² + 4x + 2 − 2√2 x(x+1) = ((√2−1)x + √2)², used when x(x+1) > 0;
* 3x² + 4x + 2 + 2√2 x(x+1) = ((√2+1)x + √2)², used when x(x+1) < 0.

These prove g ≥ 2√2, with zeros exactly at x = −2 ∓ √2.

**Verified exactly:** S5 checks part (b). S5b checks parts (a), (c) and (d). It builds the 6×6 projectors, and sums the squared amplitudes over all final states. It also averages the full two-beam field over the beat period and the stripe, in six dressed-atom cases, and compares the result with (c). The geometry lemma is proved above; S5b tests it on 64 beam pairs and 6 values of q. NC6, NC9, NC13–NC17 and NC21 fail. ∎

*Correction.* The first version of this document wrote the vector part of V as +i(ℰ*×ℰ)·σ. For the e^{−iωt} convention the correct sign is −i. The sign does not affect Ω_R, κ or part (b). It decides which helicity is favourable in (c) and (d). NC14 tests it.

*Prior work.* The detuning dependence in (b) is known in a related setting. Ozeri et al. [P4, Eqs. (4), (5)] give the scattering probability per π pulse for an ion clock qubit with linearly polarised beams. It has the same function g(x) and the same minimum 2√2, at the same detuning between the lines. Wei and Mueller [P5, Eq. (3)] study the ratio of the Raman Rabi rate to the scattering rate for alkali atoms in a magnetic field. They add the scattering of the two beams without a cross term between them. Our parts (c) and (d) are our own derivation.

**Corollary 4.1 (³⁹K, |1,−1⟩ ↔ |1,0⟩).** We use exact Breit–Rabi eigenvectors of the F = 1 manifold, enclosed with intervals (S6).

* κ(B = 0)² = 1/8 (NC7 fails).
* κ(56.0 G) = 0.37245…, κ(56.5 G) = 0.37250…, κ(57.3 G) = 0.37258…
* **Electron-spin polarisation.** At B = 0, ⟨σ_z⟩ = 2⟨S_z⟩ is +½ for |1,−1⟩ and 0 for |1,0⟩. At finite field it does not cancel:

| B (G) | ⟨σ_z⟩ of \|1,−1⟩ | ⟨σ_z⟩ of \|1,0⟩ | balanced mean σ̄ |
|---|---|---|---|
| 56.0 | +0.1818 | −0.3218 | −0.0700 |
| 56.5 | +0.1784 | −0.3244 | −0.0730 |
| 57.3 | +0.1731 | −0.3285 | −0.0777 |

  In terms of ⟨S_z⟩, the 56.5 G values are +0.0892 and −0.1622. The Hellmann–Feynman slope dE/dB gives the same values (S6). NC18 and NC19 fail.
* At 56.5 G: Raman resonance E₀ − E₋₁ = −40.8795 MHz, without light shifts. Differential slope −0.70484 MHz/G. The third level |1,+1⟩ is 5.92 MHz off resonance (quadratic Zeeman), which is ≫ Ω_R/2π ≈ 5 kHz.
* Γ/Δ_FS = (A_ki/2π)/Δ_FS = 6.0145 MHz / 1.730111 THz = 3.4764 × 10⁻⁶. The D2 Einstein coefficient A_ki = 3.779 × 10⁷ s⁻¹ and the 4p levels are from NIST ASD [N2].
* At tune-out, spin-averaged: Γ̄_sc/Ω_R ≥ 1.9797 × 10⁻⁵ (interval [1.9794, 1.9800] × 10⁻⁵).
* At tune-out, π + σ^h beams at 90° with equal intensity:

   Γ_sc/Γ̄_sc = 1 − (h/4)σ̄ − (√2κ/4)s,  √2κ/4 = 0.1317.

* For the balanced stripe with s = 0.30, at any detuning and in any geometry: Γ_sc/Ω_R ≥ 0.883 × 2Γ/(κΔ_FS).

The model's tune-out x = −2/3 gives λ = 768.969 nm. This matches the measured value of 768.97 nm used by ICFO with ⁴¹K [E3] to better than 0.01 nm. This is an independent check of (M5).

---

## 7. ³⁹K design point

Certified means a rigorous interval within the model and the stated inputs. Estimate means an order of magnitude with stated assumptions.

**Inputs.**

Each input is taken from the primary source named, and is used as an interval when the source gives finite precision.

* m(³⁹K) = 38.963 706 4864(49) u [N1].
* 4p ²P₃/₂ = 13 042.896 027(4) cm⁻¹ and 4p ²P₁/₂ = 12 985.185 724(2) cm⁻¹ [N2]. Hence ν_D2 = 391.016 186 THz, ν_D1 = 389.286 075 THz, and Δ_FS = 1.730 111 THz.
* A_ki(D2) = 3.779 × 10⁷ s⁻¹, grade AAA [N2]. So Γ/2π = 6.0145 MHz.
* Ground hyperfine splitting 2A = 461.719 700(5) MHz [N3], so A = 230.859 850 MHz.
* g_J = 2.002295 [N2]; the 4s ²S₁/₂ Landé value is given to 7 digits.
* ³⁹K nuclear g-factor 0.261 (in μ_N) [N4]. With m_e/m_p from [N5], this gives g_I = −0.261 m_e/m_p ≈ −1.42 × 10⁻⁴ in the convention H = A I·J + μ_B B(g_J J_z + g_I I_z). Its 3-digit precision is carried as an interval; its uncertainty contributes far less than the printed interval widths.
* CODATA 2022 [N5]: h and c exact; u = 1.660 539 068 92 × 10⁻²⁷ kg; a₀ = 5.291 772 105 44 × 10⁻¹¹ m; μ_B/h = 1.399 624 491 71 × 10¹⁰ Hz/T; m_e/m_p = 5.446 170 214 889 × 10⁻⁴.
* ā = 46.5 a₀ and a₁₁ − a₂₂ = −22.8 a₀, from Sanz et al. at 56.000 G [E4]. These are illustrative, because the scattering lengths change with B.
* K₃ = 7 × 10⁻²⁸ cm⁶ s⁻¹ for |1,0⟩ [E1, E5].

**Raman geometry.** Tune-out wavelength 768.969 nm. 90° π + σ beams. This gives:

* E_r/h = 4329.8 Hz (certified);
* stripe period at Ω → 0: d₀ = λ/√2 = 543.74 nm;
* ħΩ = 1.2 E_r, so s₀ = 0.30 and Ω_R = 3.2645 × 10⁴ s⁻¹;
* spin-averaged photon-scattering rate Γ̄_sc = 0.646 s⁻¹ per atom (certified interval [0.6461, 0.6464] s⁻¹, equal beam intensities).

**State-resolved photon scattering (56.5 G, equal intensities).** The two helicities use different sidebands. |1,0⟩ lies 40.88 MHz below |1,−1⟩. So a σ⁺ beam must be 40.88 MHz below the π beam, and a σ⁻ beam must be 40.88 MHz above it. All values are certified within the model, in s⁻¹ per atom.

| state | σ⁺ + π | σ⁻ + π |
|---|---|---|
| \|1,−1⟩ alone | 0.617 | 0.675 |
| \|1,0⟩ alone | 0.699 | 0.594 |
| 50:50 mixture, no coherence | 0.658 | 0.635 |
| **balanced stripe, s = 0.30** | **0.632–0.633** | **0.608–0.610** |
| every pseudo-spin state (range) | 0.563–0.753 | 0.540–0.730 |

* **Vector term.** For the balanced stripe it is +1.8 % (σ⁺) or −1.8 % (σ⁻) of Γ̄_sc. For |1,0⟩ alone it is ±8.1 %. For |1,−1⟩ alone it is ∓4.5 %. NC20 tests that the average is not the rate of any of these states.
* **Coherence cross term.** It is −3.95 % of Γ̄_sc at s = 0.30, for both helicities. It is negative because the droplet occupies the lower Raman band, and 1/Δ₂ + 1/Δ₁ > 0 at tune-out. So for the stripe it is larger than the vector term.
* **Total.** The stripe rate is 0.979 Γ̄_sc (σ⁺) or 0.942 Γ̄_sc (σ⁻). The photon number per atom in 25 ms is 0.0158 (σ⁺) or 0.0152 (σ⁻). It is below 0.019 for every pseudo-spin state.
* **Every pseudo-spin state.** The range in the last row comes from the two eigenvalues of the 2×2 rate matrix. It covers any composition, any coherence and any contrast.
* **Best geometry.** At fixed Ω_R, the exact minimum over all two-beam geometries (Theorem 4(d)) is 0.609 s⁻¹ for this stripe. It is reached with the σ⁻ beam and I_σ/I_π = 1.038. Equal intensities are worse by less than 0.03 %. For any pseudo-spin state and any geometry at this wavelength and this Ω_R, the rate is at least 0.506 s⁻¹.
* **Vector light shift.** The scalar light shift vanishes at tune-out. The vector shift of the σ beam does not. It moves the Raman resonance E₀ − E₋₁ by +2.48 kHz × h. This is a constant offset for a uniform beam, and it is absorbed in δ. It is comparable to the detuning tolerance below. So the resonance must be calibrated with the Raman light on. A 1 % change of the beam intensities changes the offset by about 25 Hz.

We count every scattering event as the loss of the atom. The reason is that the recoil energy per event is of order E_r ≫ E_D. So during a 25 ms hold the droplet loses 1.6 % (σ⁺) or 1.5 % (σ⁻) of its atoms to Raman photon scattering, within the model.

The table below uses the whole certified contrast window s* of each row. The last column divides the three-body estimate by the stripe rate (range over both helicities) and by the largest rate of any pseudo-spin state.

| δa_b / a₀ | n₀ (m⁻³) | E_D/h (Hz) | E_D/E_r | r | s_PW | 3-body rate (est., s⁻¹) | stripe Γ_sc, σ⁺ (s⁻¹) | stripe Γ_sc, σ⁻ (s⁻¹) | 3-body/Γ_sc: stripe; any state |
|---|---|---|---|---|---|---|---|---|---|
| −1 | 1.49 × 10²⁰ | 2.14 | 4.9 × 10⁻⁴ | 0.0137 | 0.9947 | 3.9 | 0.632–0.633 | 0.608–0.610 | 6.1–6.4; > 5.1 |
| −2 | 5.95 × 10²⁰ | 17.1 | 4.0 × 10⁻³ | 0.0385 | 0.9894 | 62 | 0.631–0.634 | 0.607–0.611 | 97–102; > 82 |
| −3 | 1.33 × 10²¹ | 57.8 | 1.3 × 10⁻² | 0.0708 | 0.9842 | 3.1 × 10² | 0.630–0.635 | 0.607–0.611 | 494–517; > 417 |
| −5 | 3.71 × 10²¹ | 267 | 6.2 × 10⁻² | 0.152 | 0.9741 | 2.4 × 10³ | 0.628–0.637 | 0.604–0.613 | 3.8–4.1 × 10³; > 3.2 × 10³ |

**Certified in every row:**

* the hypotheses of Theorem 1: E_D < 8E_r/3 and s₀(1+r) < s_PW;
* the β-curvature condition of Proposition 3(c);
* state-resolved Raman Γ_sc below the three-body estimate. This holds for both helicities, over the whole window s*, and for every pseudo-spin state. The three-body rate is estimated as K₃(n₀/2)². Other K₃ conventions differ by factors up to 3! = 6, and they make three-body loss even faster.

**At δa_b = −3 a₀:**

* Contrast s* ∈ [0.2787, 0.3213] (certified).
* Binding energy ≥ 55.8 Hz × h (certified).
* G₂/h = 5545 Hz and |G₁|/h = 173 Hz.
* Mean-field part of δ_c/2π = 2634 Hz. The LHY correction to δ_c is 5.3 %.
* Estimate (linear response): the detuning error for |β| < 0.1 (stripe contrast reduced by less than 0.5 %) is ≈ 2.1 kHz. This corresponds to a field stability of ≈ 3 mG.
* Estimate (flat-top, N = 5 × 10⁴): radius ≈ 2.1 µm, so about 7.6 stripe periods across the droplet.

**Answer to the entry point (within the models).** Take ³⁹K at 56.5 G with tune-out Raman light, 90° π + σ beams and 30 % contrast.

* The photon-scattering time of the stripe is 1.580–1.582 s with σ⁺ and 1.641–1.643 s with σ⁻. The spin average is 1.547–1.548 s. For any pseudo-spin state it is at least 1.32 s.
* **What geometry can change.** At fixed Ω_R, no two-beam geometry gives this stripe more than 1.643 s, and none gives any pseudo-spin state more than 1.975 s. The first version said that no geometry exceeds the spin-averaged time of 1.548 s. That was wrong (NC22).
* **"Fixed Ω_R" matters.** At fixed contrast s₀, Ω_R = 4s₀E_r/ħ is proportional to E_r. A smaller beam angle lowers E_r, and so lowers the scattering rate for the same contrast. It also makes the stripe period longer. So the times above are limits for the 90° value of E_r, not for all beam angles.
* The estimated three-body lifetime of the droplet is 0.4–260 ms, for δa_b from −5 to −1 a₀. So the Raman time of the stripe is 6 to 4000 times longer. For δa_b ≤ −2 a₀ the margin is at least 97. For the worst pseudo-spin state the margins are at least 5.1 (δa_b = −1 a₀) and 82 (δa_b ≤ −2 a₀).

So the conclusion does not change: a stripe droplet would be limited by three-body loss, as ordinary ³⁹K droplets are, and not by Raman photon scattering. The practical bottlenecks are elsewhere:

* the detuning stability of a few mG;
* the small number of stripes per droplet, about 7–8 at d₀ = 0.54 µm;
* resolving a 0.54–0.57 µm period. Matter-wave magnification, as demonstrated at ICFO [E3], or Bragg scattering, would be needed.

---

## 8. Proposed experimental protocol (not executed; not proven)

1. Prepare a ³⁹K BEC in |1,−1⟩ at B ≈ 57.3 G, where δa > 0 [E1, E5]. Switch on two 768.97 nm Raman beams crossing at 90°. Align B along the σ beam, and polarise the π beam along B. The Raman resonance is near 41 MHz (S6). Use σ⁻ light, 41 MHz above the π beam: it gives the lower scattering rate of the stripe (Section 7).
2. Ramp ħΩ to about 1.2 E_r over tens of ms, as in the ICFO protocol [E3]. Set δ to the resonance, measured with the Raman light on, plus δ_c(n₀). This includes the vector light shift of about 2.5 kHz. This prepares the balanced stripe.
3. Ramp B into the region δa_b ≈ −2 to −3 a₀ (B near 56.5 G; the exact value comes from the ³⁹K coupled-channel model). Then switch off the confinement along one or more axes.
4. **Bound after release:** the size stays constant for 10–25 ms. Controls: (i) the same protocol at δa > 0, which must expand; (ii) Ω = 0, an ordinary droplet.
5. **Spontaneous stripes:** image in situ with matter-wave magnification [E3]. Expected:
   - contrast ≈ ħΩ/(4E_r);
   - period π/k₁ = d₀/√(1 − s²), which depends on Ω and so is not locked to the Raman interference pattern;
   - a random stripe phase φ₀ from shot to shot.
6. **Superfluid coherence:** time-of-flight interference. The momentum peaks at ±k₁ in each spin component must be sharp and fixed in phase. As an alternative, use a collective-mode measurement such as the compression-mode test [E3].

---

## 9. Open gaps (complete list)

* **G1 — No experiment.** The card's demand is experimental. Nothing here shows that the state is realised. This is why the classification is Partial Result.
* **G2 — Variational family.** Theorem 1 concerns minimisers within the single-harmonic LPS family. Its energies are upper bounds on the true extended-GP energies. We have not proved that the true eGPE ground state is a stripe. Proposition 2 only identifies the size of the leading correction, O(|δg| n̄/E_r).
* **G3 — LHY model.** We use the Petrov LHY on the δg = 0 line, in LDA across the stripe. At the design point, healing length / period ≈ 0.3, so LDA is only marginally valid. We do not compute the SOC-modified Bogoliubov LHY. Sánchez-Baena et al. find Ω-dependent LHY corrections [S2]. Exact facts that constrain any correction: at Ω = 0 the SOC is removed by the gauge transformation e^{ik_r x σ_z}, so the corrections vanish there; and σ_z conjugation maps Ω → −Ω, so they are even in Ω.
* **G4 — Bulk limit only.** We do not compute surface energy, critical atom number, finite-size shape, or trap release dynamics.
* **G5 — Asymmetric mixtures.** We do not prove joint stability in (β, n̄, s). δ_c depends on density, so a finite droplet sees a position-dependent effective detuning near its surface.
* **G6 — Light model.** Equal Γ for D1 and D2. NIST gives A_ki = 3.734 × 10⁷ s⁻¹ for D1 and 3.779 × 10⁷ s⁻¹ for D2, that is 5.943 vs 6.0145 MHz; we use the D2 value. The NIST level energies are for the element, which is 93 % ³⁹K; isotope shifts of order 10² MHz change Δ_FS by under 10⁻⁴ in relative terms. Rotating-wave approximation. Two beams only. Resolved in this version: the scattering is now state-resolved. The vector term (⟨σ_z⟩ = +0.178 and −0.324 at 56.5 G) and the transverse coherence term are computed in Theorem 4(c) and Section 7. What remains open is the size of the model errors, compared with these 2–8 % terms:
  - *Linewidths.* The dipole strengths per unit weight, A_ki/ν³, agree to 0.13 % between D1 and D2. So the equal-strength assumption is good. The scattered photon has the laser frequency, so the common Γ should carry the factor (ω/ω₀)³ of [P3, Eq. (11)]. This lowers all rates by about 0.9 % (estimate). It cancels in the ratios Γ_sc/Γ̄_sc.
  - *Ground hyperfine splitting* is neglected against Δ₁ ≈ 577 GHz. The relative size is 8 × 10⁻⁴.
  - *Geometry.* The numbers assume pure π and pure σ polarisation, uniform beams, and B exactly along the σ beam.
  - *Loss model.* We count each scattered photon as one lost atom. We do not follow atoms that are pumped to other hyperfine states.
  - *Composition.* The stripe numbers are for β = 0. The range for every pseudo-spin state covers β ≠ 0.

  No technical noise (intensity or B noise) beyond the 3 mG estimate.
* **G7 — Scattering lengths.** The design uses the 56.000 G values [E4] as illustration. The true a_{ij}(56.5 G) must come from the coupled-channel model.
* **G8 — Three-body loss.** This is an estimate only. Its convention is uncertain by up to a factor of 6, and the effect of Raman dressing on it is unknown.
* **G9 — Superfluid coherence.** We do not compute it. For example, we do not compute the superfluid fraction of the SOC stripe droplet, where spin–orbit currents also reduce it.

---

## 10. Sources

Every source below was opened in this work. Bibliographic data (authors, title, journal reference, DOI) were checked against the arXiv API record or the publisher/NIST page. The equation numbers cited were read in the arXiv full text (HTML or PDF).

**Primary sources for the model and the constants**

* [P1] D. S. Petrov, *Quantum Mechanical Stabilization of a Collapsing Bose-Bose Mixture*, Phys. Rev. Lett. 115, 155302 (2015), arXiv:1506.08419, doi:10.1103/PhysRevLett.115.155302. Used: Eq. (5) (LHY functional, ħ = 1) and Eq. (7) (equilibrium densities, equal masses). The paper gives no closed-form E/N.
* [P2] Y. Li, L. P. Pitaevskii, S. Stringari, *Quantum Tricriticality and Phase Transitions in Spin-Orbit Coupled Bose-Einstein Condensates*, Phys. Rev. Lett. 108, 225301 (2012), arXiv:1202.3036, doi:10.1103/PhysRevLett.108.225301. Used: Eqs. (2), (3), (6), (7), (9), (11), and G₁ = n(g+g_ab)/4, G₂ = n(g−g_ab)/4.
* [P3] R. Grimm, M. Weidemüller, Yu. B. Ovchinnikov, *Optical dipole traps for neutral atoms*, Adv. At. Mol. Opt. Phys. 42, 95–170 (2000), arXiv:physics/9902072. Used: Eqs. (11), (12), (13), (19), (21), and the line strengths for circular light in Sec. II B.
* [P4] R. Ozeri, W. M. Itano, R. B. Blakestad, J. Britton, J. Chiaverini, J. D. Jost, C. Langer, D. Leibfried, R. Reichle, S. Seidelin, J. H. Wesenberg, D. J. Wineland, *Errors in trapped-ion quantum gates due to spontaneous photon scattering*, Phys. Rev. A 75, 042329 (2007), arXiv:quant-ph/0611048, doi:10.1103/PhysRevA.75.042329. Used: Eqs. (4), (5), as a comparison for g(x) and its minimum.
* [P5] R. Wei, E. J. Mueller, *Magnetic-field dependence of Raman coupling in alkali-metal atoms*, Phys. Rev. A 87, 042514 (2013), arXiv:1303.0061, doi:10.1103/PhysRevA.87.042514. Used: Eq. (3), as context.
* [N1] NIST, *Atomic Weights and Isotopic Compositions for Potassium*, https://physics.nist.gov/cgi-bin/Compositions/stand_alone.pl?ele=K — ³⁹K relative atomic mass 38.963 706 4864(49).
* [N2] NIST Atomic Spectra Database, K I lines and levels (https://physics.nist.gov/cgi-bin/ASD/lines1.pl, https://physics.nist.gov/cgi-bin/ASD/energy1.pl). Data used: 4p ²P₃/₂ 13 042.896 027 cm⁻¹; 4p ²P₁/₂ 12 985.185 724 cm⁻¹; vacuum wavelengths 766.700 8906 nm and 770.108 3536 nm; A_ki = 3.779 × 10⁷ s⁻¹ (D2) and 3.734 × 10⁷ s⁻¹ (D1), grade AAA; 4s ²S₁/₂ Landé g = 2.002295. NIST names Sansonetti (2008) as the source of the levels and wavelengths.
* [N3] M. Peper, F. Helmrich, J. Butscher, J. A. Agner, H. Schmutz, F. Merkt, J. Deiglmayr, *Precision measurement of the ionization energy and quantum defects of ³⁹K I*, Phys. Rev. A 100, 012501 (2019), arXiv:1907.02776, doi:10.1103/PhysRevA.100.012501 — ³⁹K 4s₁/₂ hyperfine splitting 461.719700(5) MHz.
* [N4] D. F. Jackson Kimball, *Nuclear spin content and constraints on exotic spin-dependent couplings*, New J. Phys. 17, 073008 (2015), arXiv:1407.2671, doi:10.1088/1367-2630/17/7/073008. It quotes the experimental ³⁹K value g_I = 0.261, in nuclear magnetons.
* [N5] CODATA 2022 recommended values, NIST, https://physics.nist.gov/cuu/Constants/Table/allascii.txt: h, c, u, a₀, μ_B/h (Hz/T), m_e/m_p.

**Sources for the problem and its context**

* [S1] R. Sachdeva, M. Nilsson Tengstrand, S. M. Reimann, *Self-bound supersolid stripe phase in binary Bose-Einstein condensates*, Phys. Rev. A 102, 043304 (2020), arXiv:2001.04751.
* [S2] J. Sánchez-Baena, J. Boronat, F. Mazzanti, *Supersolid Striped Droplets in a Raman Spin-Orbit-Coupled System*, Phys. Rev. A 102, 053308 (2020), arXiv:2007.04196.
* [S3] S. Hirthe, L. Tarruell, *Bosonic quantum mixtures with competing interactions: quantum liquid droplets and supersolids*, lecture notes, arXiv:2603.17745 (Sec. 4).
* [S4] S. Gangwar, R. Ravisankar, S. I. Mistakidis, P. Muruganandam, P. K. Mishra, *Spectrum and quench-induced dynamics of spin-orbit coupled quantum droplets*, Phys. Rev. A 109, 013321 (2024), arXiv:2307.16742 (1D, numerical).
* [S5] T. Luo, X. Cui, *Chiral Quantum Droplet in a Spin-Orbit Coupled Bose Gas*, Phys. Rev. A 112, 043312 (2025), arXiv:2506.22198. It treats 3D plane-wave phases with realistic ³⁹K scattering lengths and λ = 769 nm. We found in it no stripe-averaged LHY, no compensating detuning and no heating analysis.
* [S6] Further SOC-droplet theory, read as arXiv abstract records. None claims an experimental observation.
  - H. Kaur, Ritu, Rajat, K. Suthar, S. Gautam, *Metastability, collective excitations, and traveling states of one-dimensional spin-orbit-coupled quantum droplets*, arXiv:2610.39361 (1D, variational).
  - S. Gangwar et al., *Interaction imbalanced spin-orbit coupled quantum droplets*, Phys. Lett. A 542, 130426 (2025), arXiv:2409.01945.
  - Y.-C. Xiong, L. Yin, *Self-Bound Quantum Droplet with Internal Stripe Structure in 1D Spin-Orbit-Coupled Bose Gas*, Chin. Phys. Lett. 38, 070301 (2021), arXiv:2105.04172.
* [E1] C. R. Cabrera, L. Tanzi, J. Sanz, B. Naylor, P. Thomas, P. Cheiney, L. Tarruell, *Quantum liquid droplets in a mixture of Bose-Einstein condensates*, Science 359, 301 (2018), arXiv:1708.07806.
* [E3] C. S. Chisholm, S. Hirthe, V. B. Makhalov, R. Ramos, R. Vatré, J. Cabedo, A. Celi, L. Tarruell, *Probing supersolidity through excitations in a spin-orbit-coupled Bose-Einstein condensate*, Science 391, 480–484 (2026), arXiv:2412.13861. Used: ⁴¹K, λ_R = 768.97 nm, 94° beams, and the quoted ⁸⁷Rb contrast below 5 %.
* [E4] J. Sanz, A. Frölian, C. S. Chisholm, C. R. Cabrera, L. Tarruell, *Interaction control and bright solitons in coherently-coupled Bose-Einstein condensates*, Phys. Rev. Lett. 128, 013201 (2022), arXiv:1912.06041. Used: ³⁹K scattering lengths at 56.000 G and 57.280 G.
* [E5] G. Semeghini, G. Ferioli, L. Masi, C. Mazzinghi, L. Wolswijk, F. Minardi, M. Modugno, G. Modugno, M. Inguscio, M. Fattori, *Self-bound quantum droplets in atomic mixtures* (arXiv title), Phys. Rev. Lett. 120, 235301 (2018), arXiv:1710.10890. Used: K₁₁₁/3! = 7 × 10⁻²⁸ cm⁶ s⁻¹.
* [E6] A. Frölian, C. S. Chisholm, E. Neri, C. R. Cabrera, R. Ramos, A. Celi, L. Tarruell, *Realizing a 1D topological gauge theory in an optically dressed BEC*, Nature 608, 293–297 (2022), arXiv:2204.05380. Read as abstract record; it is context only (a Raman-dressed ³⁹K BEC).
