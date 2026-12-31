# PC-3296 — Partial Result

## Energy precision alone cannot fix mesoscopic one-body observables at the Belyakov scale: a sharp-exponent no-go theorem, a Hellmann–Feynman reduction, and a bound on the linear-response window

**Contributor:** Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

**Card:** Physics Commons PC-3296 (`PC-003296`), "Belyakov's formula for mesoscopic one-body observables in the true ground state of a dilute spin-1/2 Fermi gas". Live page: https://openrsi.foundation/openrsi-physics/commons/p/PC-003296/ (fetched 2026-12-31; card says "Last checked 2026-12-01").

**Claim type:** **Partial Result.** This is not a Full Solution. The conjecture for the exact ground state stays open. Section 6 lists what is proved and what is not.

---

## 0. Summary

The card asks for a proof or a refutation of the following. Let Ψ_GS be an exact ground state. Then

  limsup_{L→∞} |⟨Ψ_GS, N_q Ψ_GS⟩ − B_q| = o(ρ^{5/3+3α}) as ρ → 0.

The card proposes this first step: *"Show that approximate ground states with energy error o(rho^(7/3)) satisfy the bound and estimate the needed accuracy."*

We prove the following results.

* **Theorem A (no-go, sharp in the exponent).** Start from any ground state that is a momentum eigenstate. Apply an explicit one-body unitary: a permutation of plane-wave modes. This gives two states Φ⁽¹⁾ and Φ⁽²⁾ in the same spin sector. Each has excess energy density at most O(λ ρ^{7/3+3α}). Their values of ⟨N_q⟩ differ by at least c λ ρ^{5/3+3α}. Here λ > 0 is arbitrary. Hence at least one of the two states violates the Belyakov asymptotics at the full leading order.
  * **Consequence 1.** The card's suggested first step is **false as stated**. Energy precision o(ρ^{7/3}), which is Huang–Yang precision, does not imply the Belyakov asymptotics for N_q.
  * **Consequence 2.** A criterion that uses only the energy needs precision **o(ρ^{7/3+3α})**. An error of size c·ρ^{7/3+3α}, for any c > 0, is not enough.
  * **Consequence 3.** Take α ∈ (1/360, 1/27). Then some states violate the Belyakov asymptotics although their energy is even closer to E_L than the precision C ρ^{7/3+1/120} that is proved for the trial state of Benedikter–Giacomelli–Lauritsen–Lill. So that theorem depends on the structure of their trial state, not only on its energy.
* **Proposition B (exact Hellmann–Feynman bracketing).** Let E_L(μ) be the ground-state energy of H + μL³N_q. Then for every state, ⟨N_q⟩ is bracketed by the difference quotients of E_L(μ), up to (excess energy)/μ. So the conjecture follows from a linear-response expansion of the perturbed ground-state energy, with error o(μ ρ^{5/3+3α}).
* **Corollary C (window bound).** Theorem A and Proposition B together show that no such linear-response expansion can hold for μ ≥ c_* ρ^{2/3}, with an explicit c_*. So the Hellmann–Feynman route needs energy precision o(ρ^{7/3+3α}) for the perturbed Hamiltonians. Theorem A shows that this exponent cannot be improved by energy-only arguments.

The proofs use only these facts: V ≥ 0, V even, V ∈ L¹(ℝ³), translation invariance, the Pauli principle, and the variational principle. They do **not** use the Huang–Yang formula or any result of arXiv:2602.12067. We cite those works only to compare with them.

---

## 1. Setting

These definitions follow the live card and the source paper [BGLL] (arXiv:2602.12067v2, eqs. (eq:nqexc), (eq:chi_q_alpha), (eq:nexcg), (eq:ngBelyakov)).

* Λ = [−L/2, L/2]³ with periodic boundary conditions. Λ* = (2π/L)ℤ³.
* V_∞ : ℝ³ → [0, ∞) is even, with V_∞ ∈ L¹ ∩ L²(ℝ³). The card assumes V is "nonnegative, radial, compactly supported" and in L². That implies these conditions. V is the periodization V(x) = Σ_{n∈ℤ³} V_∞(x + nL). Then V ≥ 0 and ∫_Λ V = ‖V_∞‖₁ =: ‖V‖₁.
* H = −Σ_j Δ_j + Σ_{i<j} V(x_i − x_j) acts on 𝔥(N↑, N↓). This is the space of antisymmetric N-particle functions with N_σ particles of spin σ. N = N↑ + N↓ and N↑ = N↓ = ρL³/2.
* Closed shells: B_F^σ = {k ∈ Λ*: |k| < k_F^σ(L)} and N_σ = |B_F^σ|. We take k_F^σ(L) between two consecutive lattice shells. Then k_F^σ(L) → k_F := (3π²ρ)^{1/3} as L → ∞. This is the card's k_F. With ρ_σ = ρ/2, it equals (6π²ρ_σ)^{1/3}.
* â_{k,σ} = L^{−3/2} ∫ a_{x,σ} e^{−ik·x} dx and n_{k,σ} = â*_{k,σ} â_{k,σ}. Also n_exc(k,σ) = 1 − n_{k,σ} for k ∈ B_F^σ, and n_exc(k,σ) = n_{k,σ} otherwise.
* R := (ρ/2)^{1/3+α} and f_q(p) := 𝟙[|p − q| ≤ R]. The ball center satisfies |q| ≤ C₀ ρ^{1/3}.
* N_q := (2π/L)³ Σ_σ Σ_{p∈Λ*} f_q(p) n_exc(p,σ).
* B_q is Belyakov's comparison value as defined on the card (= n^{(Bel)}_{q,α} of [BGLL]). Our results hold for **any** real number in the place of B_q. We never evaluate B_q.
* E_L := inf spec H on 𝔥(N↑,N↓). For a normalized Φ in that space, the *excess energy* is ⟨Φ,HΦ⟩ − E_L ≥ 0.

Notation for second quantization: a_{x,σ} is the usual operator-valued distribution. For a one-particle function f = (f↑, f↓), a(f) = Σ_σ ∫ conj(f_σ(x)) a_{x,σ} dx, with ‖a(f)‖ = ‖a*(f)‖ = ‖f‖₂ (Pauli). For an N-particle Ψ we have these identities:

* ⟨Ψ, 𝒩Ψ⟩ = Σ_σ ∫ ‖a_{x,σ}Ψ‖² dx = N.
* ⟨Ψ, VΨ⟩ = ½ Σ_{σ,τ} ∫∫ V(x−y) ‖a_{y,τ} a_{x,σ} Ψ‖² dx dy.

Here ‖a_{y,τ}a_{x,σ}Ψ‖² is the two-body density, an L¹ function.

---

## 2. Statements

### Theorem A (no-go)

Assume the setting of §1. Fix α ∈ (0, 2/9), which includes the card's range (0, 1/27). Fix C₀ > 0 and λ > 0. Put

  C₁ := max{ (C₀+1)², 4(3π²)^{2/3} }.

Then there are functions ε₁(ρ), ε₂(ρ) → 0 as ρ → 0 with the following property. They depend only on α, C₀, λ and ‖V‖₁. For every small ρ > 0 and every family of centers q = q_L with |q| ≤ C₀ρ^{1/3}, there is L₀ such that the following holds for every admissible L ≥ L₀. There are an integer M = M(L) with

  m := M/L³ → λ (ρ/2)^{5/3+3α} (L → ∞)

and two normalized states Φ⁽¹⁾, Φ⁽²⁾ ∈ 𝔥(N↑,N↓) with

 **(A1)** [⟨Φ⁽¹⁾,HΦ⁽¹⁾⟩ − E_L] + [⟨Φ⁽²⁾,HΦ⁽²⁾⟩ − E_L] ≤ 6 C₁ m ρ^{2/3} (1 + ε₁(ρ)) L³,

 **(A2)** ⟨Φ⁽²⁾, N_q Φ⁽²⁾⟩ − ⟨Φ⁽¹⁾, N_q Φ⁽¹⁾⟩ ≥ (2π)³ m (1 − ε₂(ρ)).

Each Φ⁽ʲ⁾ has the form Γ(U_j)Ψ_GS. Here Ψ_GS is a ground state that is also a momentum eigenstate. U_j is a permutation of 2M spin-↑ plane waves, made of M transpositions.

**Corollary A′.** Under the same hypotheses, for each L choose j(L) ∈ {1,2} with |⟨N_q⟩_{Φ⁽ʲ⁽ᴸ⁾⁾} − B_q| ≥ ½|⟨N_q⟩_{Φ⁽²⁾} − ⟨N_q⟩_{Φ⁽¹⁾}|. By the triangle inequality, such a j exists. Put Φ_L := Φ⁽ʲ⁽ᴸ⁾⁾. Then, for every small ρ:

  limsup_{L→∞} L^{−3}(⟨Φ_L,HΦ_L⟩ − E_L) ≤ 7 C₁ λ (ρ/2)^{5/3+3α} ρ^{2/3},
  liminf_{L→∞} |⟨Φ_L, N_q Φ_L⟩ − B_q| ≥ ¼ (2π)³ λ (ρ/2)^{5/3+3α}.

So:

1. *(The suggested first step is false.)* There is a family with excess energy density O(ρ^{7/3+3α}) = o(ρ^{7/3}) for which |⟨N_q⟩ − B_q| is not o(ρ^{5/3+3α}).
2. *(Required precision.)* Let ε(ρ) ≥ c ρ^{7/3+3α} for some c > 0. Take λ := c·2^{5/3+3α}/(7C₁). This gives states with excess ≤ ε(ρ) and deviation ≥ (2π)³ c ρ^{5/3+3α}/(28 C₁). So energy-only criteria need precision o(ρ^{7/3+3α}).
3. *(Comparison with [BGLL].)* Let α ∈ (1/360, 1/27). Then ρ^{7/3+3α} = o(ρ^{7/3+1/120}). So some states with energy error below the bound C ρ^{7/3+1/120} that [BGLL, Thm. 2.1, eq. (eq:main_energy)] proves for their trial state still violate the Belyakov asymptotics at order ρ^{5/3+3α}.

### Proposition B (Hellmann–Feynman bracketing; exact, every L)

For μ ∈ ℝ, let E_L(μ) := inf spec (H + μ L³ N_q) on 𝔥(N↑,N↓). Let Φ be normalized with ⟨Φ,HΦ⟩ = E_L + δ L³. Then for every μ > 0:

  (E_L(μ) − E_L(0)) / (μL³) − δ/μ ≤ ⟨Φ, N_q Φ⟩ ≤ (E_L(0) − E_L(−μ)) / (μL³) + δ/μ.

For an exact ground state, δ = 0. The function μ ↦ E_L(μ) is concave.

### Corollary C (conditional criterion and window bound)

Suppose that for some μ = μ(ρ) > 0 and some η(ρ) = o(ρ^{5/3+3α}), both of the following hold:

 **(H_μ)** liminf_L (E_L(μ) − E_L(0))/(μL³) ≥ B_q − η and limsup_L (E_L(0) − E_L(−μ))/(μL³) ≤ B_q + η.

Then:

* (i) The card's conjecture holds for every exact ground state and this q.
* (ii) Every family with limsup excess density δ(ρ) satisfies limsup_L |⟨N_q⟩ − B_q| ≤ η + δ/μ.
* (iii) *(Window bound.)* If (H_μ) holds for all small ρ, then

  limsup_{ρ→0} μ(ρ)/ρ^{2/3} ≤ c_* := 6 C₁/(2π)³.

  So a linear-response expansion of the perturbed ground-state energy to this precision can hold only for |μ| ≲ ρ^{2/3}. The precision needed in (H_μ) is then o(μ ρ^{5/3+3α}) ⊂ o(ρ^{7/3+3α}). This is the same exponent as in Theorem A.

---

## 3. Lemmas

### Lemma 1 (ground states)

For each admissible L, H on 𝔥(N↑,N↓) is self-adjoint and bounded below, with compact resolvent. It commutes with the torus translations (τ_y Ψ)(x₁,…,x_N) = Ψ(x₁−y,…,x_N−y). So there is a ground state Ψ_GS that is a momentum eigenstate: τ_y Ψ_GS = e^{−iP·y} Ψ_GS for all y, with some P ∈ Λ*.

*Proof.* V ∈ L²(Λ) and V ≥ 0. So V is infinitesimally form-bounded with respect to −Δ in three dimensions. The form sum −Δ + V is closed and bounded below, and it has compact resolvent because −Δ on the torus has compact resolvent. So the ground-state eigenspace is finite-dimensional and nonzero. The translations form a compact abelian group, they commute with H, and they keep 𝔥(N↑,N↓) invariant. So they act on this eigenspace by a unitary representation. That representation splits into characters y ↦ e^{−iP·y}. ∎

### Lemma 2 (interaction energy and kinetic excess)

Let T := Σ_{k,σ} |k|² n_{k,σ} and T_FFG := Σ_σ Σ_{k∈B_F^σ} |k|². Let ψ_FFG be the free Fermi gas (the closed-shell Slater determinant). Then:

* (a) ⟨ψ_FFG, Vψ_FFG⟩ ≤ ½ ‖V‖₁ ρ² L³.
* (b) For every ground state: ⟨Ψ_GS, VΨ_GS⟩ ≤ ½ ‖V‖₁ ρ² L³ and ⟨T⟩_GS − T_FFG ≤ ½ ‖V‖₁ ρ² L³.
* (c) Let μ_σ := max_{k∈B_F^σ}|k|. For every Ψ ∈ 𝔥(N↑,N↓):
  ⟨Ψ,TΨ⟩ − T_FFG = Σ_σ Σ_k ||k|² − μ_σ²| ⟨n_exc(k,σ)⟩_Ψ.
  Every term on the right is ≥ 0.
* (d) Let Ω_in := {k: |k| ≤ k_F/2} and Ω_out := {k: 3k_F/2 ≤ |k| ≤ 2k_F}. Then for L large enough (so that μ_σ² ∈ [¾k_F², 7/4·k_F²]):
  Σ_σ Σ_{k∈Ω_in∪Ω_out} ⟨n_exc(k,σ)⟩_GS ≤ ‖V‖₁ ρ² L³ / k_F².

*Proof.* (a) For a Slater determinant, the two-body density is ρ_σρ_τ − δ_{στ}|γ_σ(x−y)|². Here ρ_σ = N_σ/L³ and γ_σ is the one-body kernel. Since V ≥ 0, the exchange term is ≤ 0. So ⟨V⟩_FFG ≤ ½ Σ_{σ,τ} ρ_σρ_τ ∫∫ V(x−y) dx dy = ½ ρ² L³ ‖V‖₁.

(b) The minimum of T on 𝔥(N↑,N↓) is T_FFG, because the shells are closed. So T_GS + ⟨V⟩_GS = E_L ≤ T_FFG + ⟨V⟩_FFG. This gives ⟨V⟩_GS ≤ ⟨V⟩_FFG, and T_GS − T_FFG ≤ ⟨V⟩_FFG − ⟨V⟩_GS ≤ ⟨V⟩_FFG.

(c) Particle number in each spin is conserved: Σ_{k∉B} ⟨n_k⟩ = Σ_{k∈B} ⟨1 − n_k⟩. So

  T − T_FFG = Σ_{k∉B}|k|²n_k − Σ_{k∈B}|k|²(1−n_k) = Σ_{k∉B}(|k|²−μ²)n_k + Σ_{k∈B}(μ²−|k|²)(1−n_k).

Both brackets are ≥ 0, because B_F is the set of lattice points with |k| ≤ μ_σ.

(d) On Ω_in, μ² − |k|² ≥ ¾k_F² − ¼k_F² = ½k_F². On Ω_out, |k|² − μ² ≥ 9/4·k_F² − 7/4·k_F² = ½k_F². Insert this into (c) and use (b). ∎

### Lemma 3 (mode permutations)

Let π be an involution of the spin-↑ plane-wave labels with no fixed points on its support S, |S| = 2M. So π consists of M transpositions (p_i ↔ p′_i). Let U be the unitary U e_{k,↑} = e_{π(k),↑}, with U = 1 on spin ↓. Let Γ(U) = U^{⊗N} be its second quantization. Then:

* (a) Γ(U)* a(f) Γ(U) = a(U*f) and Γ(U)* n_{k,σ} Γ(U) = n_{π(k),σ}.
* (b) Γ(U) maps 𝔥(N↑,N↓) to itself.
* (c) Let K := U* − 1 = Σ_{s∈S} (|e_{π(s)}⟩ − |e_s⟩)⟨e_s| (on ↑) and K_x := K δ_{x,↑}. Then a(U*δ_{x,↑}) = a_{x,↑} + a(K_x), and ‖K_x‖² ≤ 8M/L³ = 8m for all x.
* (d) Swap rules. Let p be in the ball and let π(p) = p′. If p, p′ are of the same type (both in B_F or both outside), then ⟨n_exc(p)⟩_{Γ(U)Ψ} = ⟨n_exc(p′)⟩_Ψ. If they are of opposite type, then ⟨n_exc(p)⟩_{Γ(U)Ψ} = 1 − ⟨n_exc(p′)⟩_Ψ.
* (e) ⟨Γ(U)Ψ, TΓ(U)Ψ⟩ − ⟨Ψ,TΨ⟩ = Σ_i (|p_i|² − |p′_i|²)(⟨n_{p′_i}⟩ − ⟨n_{p_i}⟩) ≤ Σ_i max(|p_i|², |p′_i|²).

*Proof.* (a) and (b) are standard. For (c), on span{e_p, e_{p′}} we get K δ_x = (conj e_p(x) − conj e_{p′}(x))(e_{p′} − e_p). Its squared norm is 2|e_p(x) − e_{p′}(x)|² ≤ 2(2L^{−3/2})². The M pairs are orthogonal, so the sum is ≤ 8M/L³. (d) follows from (a) and the definition of n_exc. (e) follows from (a) and 0 ≤ n ≤ 1. ∎

(Checked exactly in `verify_all.py`, T1, T2, T8.)

### Lemma 4 (leg expansion and momentum selection)

Let U, K be as in Lemma 3. Let Ψ be any N-particle state in the form domain. We expand the expression below by putting a_{x↑} → a_{x↑} + a(K_x) in each spin-↑ leg:

  ⟨Γ(U)Ψ, VΓ(U)Ψ⟩ = ½ Σ_{σ,τ} ∫∫ V(x−y) ⟨Ψ, a(U*δ_{xσ})* a(U*δ_{yτ})* a(U*δ_{yτ}) a(U*δ_{xσ}) Ψ⟩ dx dy

This gives

  ⟨Γ(U)Ψ, VΓ(U)Ψ⟩ − ⟨Ψ,VΨ⟩ = R₁ + R₂ + R₃ + R₄.

Here R_j is the sum of all terms with exactly j legs replaced by a(K_·). Legs 1 and 2 are a*_x and a*_y. Legs 3 and 4 are a_y and a_x. (T4 checks this exactly.)

**Momentum selection.** Let Ψ be a momentum eigenstate. Write P_S := Σ_{s∈S} |e_s⟩⟨e_s| (on ↑). Let O_ℓ(B) be the operator obtained from the ℓ-th one-leg placement by putting Bδ in leg ℓ instead of Kδ. Then

  R₁ = − Σ_{ℓ=1}^{4} ⟨Ψ, O_ℓ(P_S) Ψ⟩.

*Proof.* K = U*P_S − P_S, and O_ℓ is linear in B for creation legs and antilinear for annihilation legs. So R₁ = Σ_ℓ ⟨O_ℓ(U*P_S)⟩ − Σ_ℓ ⟨O_ℓ(P_S)⟩. Write U*P_S = Σ_{s∈S} B_s with B_s := |e_{π(s)}⟩⟨e_s|. Then τ_y B_s τ_y* = e^{−i(π(s)−s)·y} B_s. All other legs are unmodified a_x, a_y, and V(x−y) is translation invariant. So τ_y O_ℓ(B_s) τ_y* = e^{∓i(π(s)−s)·y} O_ℓ(B_s). For a momentum eigenstate this gives ⟨O_ℓ(B_s)⟩ = e^{∓i(π(s)−s)·y}⟨O_ℓ(B_s)⟩ for all y. Since π(s) ≠ s, ⟨O_ℓ(B_s)⟩ = 0. ∎

(T5 checks the vanishing exactly. Negative controls M5 and M6 show that it fails for a non-eigenstate and for π = id.)

### Lemma 5 (bounds)

Let Ψ be normalized with N particles. Put 𝒱 := ⟨Ψ,VΨ⟩. Then:

* (a) *Trace bound.* For any set Ω of spin-↑ plane waves, with ω := |Ω|/L³ and P_Ω its projection:
  Σ_τ ∫∫ V(x−y) ‖a_{yτ} a(P_Ω δ_{x↑}) Ψ‖² dx dy ≤ ω ‖V‖₁ N.
* (b) *One-leg terms.* |Σ_{ℓ=1}^4 ⟨O_ℓ(P_Ω)⟩| ≤ 2 (ω ‖V‖₁ N)^{1/2} (2𝒱)^{1/2}.
* (c) |R₂| ≤ 8m (L³‖V‖₁)^{1/2}(2𝒱)^{1/2} + 16 m ‖V‖₁ N.
* (d) |R₃| ≤ 2(8m)^{3/2} ‖V‖₁ L^{3/2} N^{1/2}.
* (e) |R₄| ≤ ½ (8m)² ‖V‖₁ L³.

*Proof.* (a) We have a*(f)a*_y a_y a(f) = a*_y a*(f) a(f) a_y. Also ∫ V(x−y) a*(P_Ωδ_x)a(P_Ωδ_x) dx = dΓ(P_Ω V_y P_Ω), where V_y is multiplication by V(·−y). For fermions, 0 ≤ dΓ(B) ≤ tr B when B ≥ 0. Here tr(P_Ω V_y P_Ω) = Σ_{s∈Ω} ⟨e_s, V_y e_s⟩ = |Ω| ‖V‖₁/L³. Finally Σ_τ∫⟨a_{yτ}Ψ, a_{yτ}Ψ⟩ dy = N.

(b) Leg 4 gives the complex conjugate of leg 1. Legs 2 and 3 equal legs 1 and 4 after we exchange x ↔ y, because V is even. For leg 1, the Cauchy–Schwarz inequality in (x,y,τ) with weight V gives

  |⟨O_1(P_Ω)⟩| ≤ ½ (Σ_τ∫∫V‖a_{yτ}a(P_Ωδ_x)Ψ‖²)^{1/2} (Σ_τ∫∫V‖a_{yτ}a_{x↑}Ψ‖²)^{1/2}.

Then use (a), and note that the second factor is ≤ (2𝒱)^{1/2}.

(c)–(e) Use ‖a(K_x)‖ ≤ (8m)^{1/2} (Lemma 3c) for each K-leg. Then apply the Cauchy–Schwarz inequality as follows.

* Creation–creation (and annihilation–annihilation) placements: ½∫∫V ‖K_x‖‖K_y‖ ‖a_{y↑}a_{x↑}Ψ‖ ≤ 4m (L³‖V‖₁)^{1/2}(2𝒱)^{1/2}.
* The four mixed placements: each is ≤ 4m‖V‖₁N. For example, the bound ½∫∫V·8m‖a_yΨ‖‖a_xΨ‖ ≤ 4m‖V‖₁N uses 2ab ≤ a²+b².
* Three-K placements (four of them, spin ↑↑ only): each is ≤ ½(8m)^{3/2}∫∫V‖a_{x↑}Ψ‖ ≤ ½(8m)^{3/2}‖V‖₁ L^{3/2} N^{1/2}.
* Four-K placement: ½(8m)²∫∫V.

(T6 and T7 check every one of these inequalities exactly, placement by placement, on the toy model. The checked forms do not depend on normalization.) ∎

---

## 4. Proof of Theorem A

Fix small ρ and large L. Write ρ_σ = ρ/2. Let Ψ := Ψ_GS be a ground state that is a momentum eigenstate (Lemma 1). Let 𝒱 := ⟨Ψ,VΨ⟩. By Lemma 2(b), 2𝒱 ≤ ‖V‖₁ρ²L³ and N = ρL³. All modifications act on spin ↑.

**Step 1: regions.** Let Ω_b := {k ∈ Λ*: |k − q| ≤ R} be the ball. Choose a type τ ∈ {in, out} such that Ω_b^τ := Ω_b ∩ (B_F↑ if τ = in, else B_F↑ᶜ) has at least half the points of Ω_b. Let Ω_in′ := Ω_in \ Ω_b and Ω_out′ := Ω_out \ Ω_b, with Ω_in and Ω_out as in Lemma 2(d). For large L, Ω_in′ ⊂ B_F↑ and Ω_out′ ⊂ B_F↑ᶜ. Let Ω_same be the one of these two with type τ, and Ω_opp the other one.

Lattice-point counting gives the mode densities, uniformly in the center. As L → ∞, using T12 for the constants:

  |Ω_b^τ|/L³ ≥ ½ (4π/3) R³/(2π)³ (1 − o(1)) = R³/(12π²) (1 − o(1)),
  |Ω_in′|/L³ ≥ (ρ_σ/8)(1 − o(1)) = (ρ/16)(1 − o(1)),
  |Ω_out′|/L³ ≥ (37ρ_σ/8)(1 − o(1)).

(The ball removal costs O(R³) = o(ρ).) We set M := ⌊λ(ρ/2)^{5/3+3α} L³⌋. For small ρ, M ≤ |Ω_b^τ|, because (ρ/2)^{5/3+3α} ≪ R³ ~ (ρ/2)^{1+3α}. Also M ≤ |Ω_same|, |Ω_opp|.

**Step 2: random construction.** Choose a uniformly random M-subset A ⊂ Ω_b^τ. Independently, choose uniformly random M-subsets A′ ⊂ Ω_same and A″ ⊂ Ω_opp, and uniformly random bijections A → A′ and A → A″. Let U₁ be the product of the transpositions (p ↔ p′) and U₂ the product of the transpositions (p ↔ p″). Put Φ⁽ʲ⁾ := Γ(U_j)Ψ. By Lemma 3(b), Φ⁽ʲ⁾ ∈ 𝔥(N↑,N↓) and is normalized. Let S_j := A ∪ A′ (or A ∪ A″) be the support.

**Step 3: the change of N_q.** Modes in the ball but outside A do not change. Spin ↓ does not change. Partners lie outside the ball. So, by Lemma 3(d):

  ⟨N_q⟩_{Φ⁽²⁾} − ⟨N_q⟩_{Φ⁽¹⁾} = (2π/L)³ Σ_{p∈A} [ (1 − ⟨n_exc(p″)⟩_Ψ) − ⟨n_exc(p′)⟩_Ψ ] = (2π)³ m − (2π/L)³ D,

with D := Σ_{p∈A} (⟨n_exc(p′)⟩ + ⟨n_exc(p″)⟩) ≥ 0. By Lemma 2(d), each region has average occupation

  avg_{Ω_same}, avg_{Ω_opp} ≤ ‖V‖₁ρ²L³ / (k_F² · (ρ/16)L³) (1 + o(1)) = 16‖V‖₁ρ/k_F² (1 + o(1)).

So E[D] ≤ 32 M ‖V‖₁ ρ/k_F² (1 + o(1)). Note that ρ/k_F² = ρ^{1/3}/(3π²)^{2/3} → 0.

**Step 4: the excess energies.** Let ΔE_j := ⟨Φ⁽ʲ⁾,HΦ⁽ʲ⁾⟩ − E_L ≥ 0. We split ΔE_j into the kinetic change and the interaction change.

*Kinetic part (Lemma 3e).* Every p ∈ A has |p| ≤ |q| + R ≤ (C₀+1)ρ^{1/3}. Every partner has |p′| ≤ 2k_F. So the kinetic change is ≤ M · C₁ ρ^{2/3}, deterministically.

*Interaction part (Lemma 4).* The change is R₁ + R₂ + R₃ + R₄, with R₁ = −Σ_ℓ⟨O_ℓ(P_{S_j})⟩. The map P ↦ Σ_ℓ⟨O_ℓ(P)⟩ is real-linear, and P_{S_j} = P_A + P_{A′}. Also E[P_A] = (M/|Ω_b^τ|) P_{Ω_b^τ} and E[P_{A′}] = (M/|Ω_same|) P_{Ω_same}. Therefore Lemma 5(b) gives

  |E[R₁]| ≤ 2 ‖V‖₁ ρ^{3/2} L³ · m (ω_b^{−1/2} + ω_f^{−1/2}).

(T9 checks the averaging identity exactly.) Here ω_b = |Ω_b^τ|/L³ ≥ (ρ/2)^{1+3α}(12π²)^{−1}(1−o(1)) and ω_f ≥ (ρ/16)(1−o(1)). Lemma 5(c)–(e) bound R₂, R₃, R₄ deterministically. After division by L³:

  E[ΔE_j]/L³ ≤ m [ C₁ρ^{2/3} + 2‖V‖₁ρ^{3/2}(ω_b^{−1/2} + ω_f^{−1/2}) + 24‖V‖₁ρ + 2·8^{3/2}‖V‖₁(mρ)^{1/2} + 32‖V‖₁ m ].

Compare each term in the bracket with ρ^{2/3}, using m ≍ ρ^{5/3+3α}. The exponents are checked in T13.

* The one-leg term is ≍ ρ^{3/2 − 1/2 − 3α/2} = ρ^{1−3α/2}. This is o(ρ^{2/3}) exactly when α < 2/9.
* The R₂ term is ≍ ρ = o(ρ^{2/3}).
* The R₃ term is ≍ ρ^{4/3+3α/2} = o(ρ^{2/3}).
* The R₄ term is ≍ ρ^{5/3+3α} = o(ρ^{2/3}).

Hence E[ΔE₁ + ΔE₂] ≤ 2 C₁ m ρ^{2/3}(1 + ε(ρ)) L³ with ε(ρ) → 0.

**Step 5: selection (two-variable Markov).** X := ΔE₁ + ΔE₂ ≥ 0 and D ≥ 0. By Markov's inequality, P(X > 3E[X]) ≤ 1/3 and P(D > 3E[D]) ≤ 1/3. So some realization satisfies both X ≤ 3E[X] and D ≤ 3E[D]. (T14 checks the selection step, and M14 shows that the factor 3/2 is not enough.) For this realization:

* (A1): X ≤ 6C₁ m ρ^{2/3}(1+ε(ρ))L³.
* (A2): (2π/L)³D ≤ (2π)³ m · 96 ‖V‖₁ρ/k_F² (1+o(1)). So the N_q difference is ≥ (2π)³m(1 − ε₂(ρ)) with ε₂(ρ) = 96‖V‖₁ρ^{1/3}(3π²)^{−2/3}(1+o(1)) → 0. ∎

**Proof of Corollary A′.** For small ρ and large L, we have ε₁ ≤ 1/6 and 1 − ε₂ ≥ 3/4. Also m ≥ (2/3)λ(ρ/2)^{5/3+3α}. Each single excess is ≤ X ≤ 7C₁mρ^{2/3}L³ ≤ 7C₁λ(ρ/2)^{5/3+3α}ρ^{2/3}L³. The difference in (A2) is ≥ ½(2π)³λ(ρ/2)^{5/3+3α}. By the triangle inequality, |⟨N_q⟩_{Φ⁽ʲ⁾} − B_q| ≥ ¼(2π)³λ(ρ/2)^{5/3+3α} for j = 1 or j = 2. Items 1–3 follow directly. ∎

---

## 5. Proofs of Proposition B and Corollary C

**Proposition B.** For any normalized Φ in the sector, E_L(μ) ≤ ⟨Φ,(H+μL³N_q)Φ⟩ = E_L + δL³ + μL³⟨N_q⟩_Φ. Put μ > 0 and then −μ, and divide by μL³. E_L(μ) is an infimum of affine functions of μ, so it is concave. ∎

**Corollary C.** (i) and (ii) follow from Proposition B. Take limits in L, and use δ = 0 for ground states.

(iii) Apply (ii) to Φ⁽¹⁾ and Φ⁽²⁾ of Theorem A, with any fixed λ. Write δ_j for the excess density of Φ⁽ʲ⁾. Then

  (2π)³m(1 − ε₂) ≤ ⟨N_q⟩_{Φ⁽²⁾} − ⟨N_q⟩_{Φ⁽¹⁾} ≤ 2η + (δ₁ + δ₂)/μ + o_L(1) ≤ 2η + 6C₁mρ^{2/3}(1+ε₁)/μ + o_L(1).

Divide by m, which is ≍ λρ^{5/3+3α}. Since η = o(ρ^{5/3+3α}), we get (2π)³ ≤ 6C₁ρ^{2/3}/μ · (1 + o(1)) as ρ → 0. (T15 checks the constant 6/(2π)³ ∈ (1/42, 1/41) with a rigorous enclosure of π.) ∎

---

## 6. What is proved and what is open

**Proved rigorously (modulo standard facts of N-body quantum mechanics):**

* Theorem A and Corollary A′: an explicit, fully rigorous no-go result for energy-only criteria, with the threshold exponent 7/3 + 3α.
* Proposition B: an exact bracketing.
* Corollary C: a conditional criterion and an unconditional bound on its window.

**Not proved / open:**

1. **The conjecture itself.** We do not decide whether the exact ground state satisfies the Belyakov asymptotics. Our results show that a proof must use more than the ground-state energy to accuracy ρ^{7/3+3α}. For example, it could use the eigenvalue equation itself (virial or commutator identities such as ⟨Ψ_GS,[H,B]Ψ_GS⟩ = 0), or perturbed-energy asymptotics (H_μ) with |μ| ≲ ρ^{2/3}.
2. **Hypothesis (H_μ) is not proved.** It is a statement about the Huang–Yang-type expansion of H + μL³N_q with a perturbed dispersion. Formally, Belyakov's formula comes from second-order perturbation theory in the state ([BGLL], Remark after Cor. 2.2). So (H_μ) is a natural target. But we have not verified the formal identity "dB/dμ" with full rigor, and we make no claim about it.
3. **Translation invariance of the counterexamples.** Φ⁽ʲ⁾ are pure states but not translation invariant. N_q and H commute with translations. So the translation averages ∫τ_y|Φ⁽ʲ⁾⟩⟨Φ⁽ʲ⁾|τ_y* dy/L³ are translation-invariant **mixed** states with the same energy and the same ⟨N_q⟩. We have not built translation-invariant **pure** counterexamples, for example momentum eigenstates. A one-body unitary that commutes with translations is diagonal in momentum and cannot move occupations, so such counterexamples would need two-body moves.
4. **Sharpness of the threshold.** For a generic center q, the kinetic cost ≍ mρ^{2/3} is natural: creating M holes deep inside the Fermi sea costs ≍ k_F² each. So we believe that the exponent 7/3 + 3α is the true threshold for a generic q, but we have no matching positive theorem. When the ball meets the Fermi sphere, partners near the Fermi surface should give smaller excess. A heuristic estimate gives ≍ ρ^{5/2+3α+} for α < 1/9. This is **not proved** here.
5. **Lean.** The card's checker is a Lean checker. We give no Lean formalization. The verification here is an exact-arithmetic Python verifier for the finite-dimensional identities and the bookkeeping. It is not a machine-checked proof of the analytic statements.

---

## 7. Map from claims to `verify_all.py` checks

| Claim | Check(s) | Negative control(s) |
|---|---|---|
| Lemma 3(a) Γ(U)*nΓ(U) = n∘π | T1 | M1 |
| Lemma 3(d) swap rules | T2 | M2 |
| Lemma 2(c) kinetic identity, μ in gap | T3 | M3 |
| Lemma 4 leg expansion | T4 | M4 |
| Lemma 4 momentum selection, R₁ = −ΣO_ℓ(P) | T5 | M5, M6 |
| Lemma 5(a) fermionic trace bound | T6 | M7 |
| Lemma 5(b)–(e) Cauchy–Schwarz bounds | T7 | M8 |
| Lemma 3(c) ‖K_x‖² ≤ 8m | T8 | M9 |
| Step 4 averaging identity | T9 | M10 |
| Lemma 2(a),(b) (FFG bound, T ≥ T_FFG) | T10 | M11 |
| π enclosure (Machin) | T11 | — |
| Step 1 mode-density constants | T12 | M12 |
| Step 4 exponent comparison, α-range | T13 | M13 |
| Step 5 Markov selection | T14 | M14 |
| Corollary C constant | T15 | M15 |
| lattice-count sanity (not a proof step) | T16 | M16 |

The toy model is a 4-site ring with spin ½, closed shells N↑ = 3 and N↓ = 1, and V = (3,1,2,1) ≥ 0, even. It is a finite instance of the same operator identities. Translation invariance and the plane-wave basis are exact there, with Gaussian-integer arithmetic. The asymptotic statements are not checked numerically. They are proved above, and only their exponent and constant bookkeeping is machine-checked (T12–T15).

---

## 8. References (each checked against its primary online source on 2026-12-31)

* **[Card]** Physics Commons PC-3296, https://openrsi.foundation/openrsi-physics/commons/p/PC-003296/. Quoted text: "Show that approximate ground states with energy error o(rho^(7/3)) satisfy the bound and estimate the needed accuracy. (AI suggestion)". A search of public GitHub issues and PRs for `PC-3296`, `PC-03296`, `PC-003296` in OpenRSI-Foundation/physics-commons on 2026-12-31 found no submissions for this card.
* **[BGLL]** N. Benedikter, E. L. Giacomelli, A. B. Lauritsen, S. Lill, *Mesoscopic Observables of the Dilute Fermi Gas at Low Energy*, arXiv:2602.12067 (v1 12 Feb 2026; v2 31 Jul 2026). Statements used for comparison, from the v2 LaTeX source:
  * Thm. (Main Result), eq. (eq:main_energy): "\limsup_{L \to \infty} \frac{1}{L^3}\left|\langle \Psi, H_N \Psi\rangle - E_{L}(N_\uparrow, N_\downarrow) \right| \leq C (\rho^{\frac 73 + \frac{1}{120}})".
  * Cor. (cor:main), eq. (eq:main_cor_1): error "C \rho^{\frac 53 + \frac 19}", and eq. (eq:main_cor_leadingorder): "c {\rho^{\frac 53 + 3 \alpha}_\sigma} \leq n^{(\Bel)}_{q,\alpha, {\sigma}} \leq C {\rho^{\frac 53 + 3 \alpha}_\sigma}".
  * Remark: "Thus, we expect Belyakov's formula to hold for trial states resolving the ground state energy to third order perturbation theory." Our Theorem A shows that this expectation cannot be turned into a criterion based on the energy alone.
  * Introduction: "A complete understanding of observables in the true ground state would require a significantly deeper analysis of the system due to the vanishing spectral gap".
* **[GHNS24]** E. L. Giacomelli, C. Hainzl, P. T. Nam, R. Seiringer, *The Huang–Yang formula for the low-density Fermi gas: upper bound*, arXiv:2409.17914; Commun. Pure Appl. Math. 79, 1919–1972 (2026) (journal reference as listed by arXiv).
* **[GHNS25]** E. L. Giacomelli, C. Hainzl, P. T. Nam, R. Seiringer, *The Huang–Yang conjecture for the low-density Fermi gas*, arXiv:2505.22340.
* **[Bel61]** V. A. Belyakov, *The momentum distribution of particles in a dilute Fermi gas*, Sov. Phys. JETP 13, 850–851 (1961). Bibliographic data as given in [BGLL]'s bibliography. We did not access the original.
* **[HY57]** K. Huang, C. N. Yang, Phys. Rev. 105, 767–775 (1957). Bibliographic data as given in [BGLL]. Cited only for context.
