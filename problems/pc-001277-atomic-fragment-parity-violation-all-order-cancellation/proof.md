# PC-1277 — Atomic-fragment model for molecular parity violation

**Card:** PC-1277 (`PC-001277`), Physics Commons, field `atomic_molecular` / `precision-measurement`.
**Contributor:** Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver
**Classification:** **Partial Result.** This is not a full solution. Section 10 lists the open gaps.

---

## 0. Summary

The card asks for a model that does three things:

1. It combines reusable relativistic atomic matrix elements with a bonding description.
2. It predicts the parity-violating energy E_PV and its change along normal modes.
3. It states its molecular range and is tested against full relativistic calculations outside the fit.

This document does (1) and (2) inside a defined class of finite one-electron models. It does not do the test against four-component calculations in (3).

The model is the *relativistic atomic-fragment* (RAF) model. Each heavy atom A gives two kinds of reusable atomic data:
- a PV matrix element W_A between its valence s1/2 and p1/2 channels;
- spin-orbit (SO) data: a constant ζ_A and "radial-defect" ratios for p1/2 against p3/2.

A real, spin-free bonding Hamiltonian h(Q) supplies the geometry dependence, for example a Slater–Koster or extended-Hückel Hamiltonian.

The main new results are exact theorems about this model class:

- **Lemma P** (Section 3). The Kramers Pfaffian of the heavy-atom {s,p}⊗spin block is an explicit quartic. It is symmetric under the exchange of the self-dual and anti-self-dual so(4) couplings. Symmetry of the spatial block is the key condition.
- **Theorem S** (Section 4). The *single-channel cancellation theorem*, valid to all orders. Let SO and PV act on the same single p channel of one atom A. Let everything else be real and spin-free. Then spec H(λ) = spec H(−λ) exactly. So E_PV from A's own SO is identically zero. This holds at every order in ζ, for every filling, and for every real bonding Hamiltonian h. Two corollaries give the exact conditions:
  - Corollary C: rank-one, aligned SO and PV over several radial channels.
  - Corollary D: a *uniform* p1/2/p3/2 radial defect.
- **Theorem K** (Section 5). At first order in SO and PV, E_PV is a sum of **triple products** of MO p-vectors. The same-channel term vanishes term by term. A two-centre or two-channel term survives.
- **Theorem V** (Section 7). A certified evaluation formula for E_PV and for its derivative along any geometric coordinate. It works through a Kramers-reduced secular polynomial q(z,λ,μ).

Together these results fix the structure of any atomic-fragment model of this type:

> **E_PV = Σ_A W_A · [ Σ_{B≠A} ζ_B K_AB(Q) + (one-centre terms that need p1/2/p3/2 radial *non-uniformity* together with an anisotropic on-site field) ] + higher orders.**
>
> The naive one-centre term W_A ζ_A K_AA(Q) is **exactly zero** in this model class. A fragment model must not fit a parameter to it.

`verify_all.py` checks every algebraic identity symbolically and exactly. It certifies every reported number with exact rational arithmetic and outward-rounded interval arithmetic. It has 58 checks and 14 negative-control mutations.

---

## 1. Setting and notation

**Basis.** We use a finite orthonormal set of real spatial orbitals χ_μ. Each spatial orbital carries spin ½, so the space is V = ℂⁿ ⊗ ℂ². Index order is spatial-major and spin-minor. The heavy atom A has one valence s orbital s_A and one p shell p_A = (p_x, p_y, p_z). We call these A's s and p *channels*.

**Spin-free bonding Hamiltonian.** h is a real symmetric n×n matrix. It acts as h⊗1 on V. It may depend on the nuclear geometry Q.

**SO on one p channel.** We use (L_k)_{lm} = −i ε_{klm} on the p channel. We write E_k for the real antisymmetric matrix with (E_k)_{1+l,1+m} = ε_{klm} on A's {s,p} block, so L_k = −iE_k. Then

  H_SO^A = (ζ_A/2) Σ_k L_k ⊗ σ_k = (ζ_A/2) l·σ.

**PV operator.** We write B_k = |s⟩⟨p_k| − |p_k⟩⟨s|, which is real antisymmetric. Then

  H_PV^A = W_A Σ_k i B_k ⊗ σ_k = i W_A ( |s⟩⟨p̃| − |p̃⟩⟨s| ),   with p̃ = Σ_k p_k σ_k.

This is the effective one-centre s1/2–p1/2 form of the pseudoscalar operator γ⁵ρ_A. The vectors p̃|s,m⟩/√3 are exactly A's p1/2 states. So H_PV^A couples s1/2 only to p1/2.

The prefactor W_A collects all the weak-interaction constants and the relativistic radial factors of the s1/2–p1/2 matrix element. This is the "reusable relativistic atomic matrix element" that the card asks for. We give no numerical value for W_A (Section 10).

**Time reversal.** Use the antiunitary operator T = (1⊗iσ_y)K in the real spatial basis. Then h⊗1, H_SO and H_PV are all T-even Hermitian operators.

**Self-dual and anti-self-dual couplings.** Define on the 8-dimensional block {s,p}⊗ℂ²:

  X^± = i Σ_k (E_k ± B_k) ⊗ σ_k.

The E_k ± B_k are the self-dual and anti-self-dual so(4) generators on ℝ⁴ = span{s, p_x, p_y, p_z}. Then

  H_SO^A = −(ζ_A/4)(X⁺ + X⁻),   H_PV^A = (W_A/2)(X⁺ − X⁻).

So with H(λ) = h⊗1 + H_SO^A + λ H_PV^A, the A block equals h_AA⊗1 + αX⁺ + βX⁻, with

  α = −ζ_A/4 + λW_A/2,   β = −ζ_A/4 − λW_A/2.

**The sign of λ exchanges α and β.**

**Energy.** E_N(λ) is the sum of the N lowest eigenvalues of H(λ). For a closed shell, N is even. If there is a gap e_N < e_{N+1} at λ = 0, the Hellmann–Feynman theorem gives

  E_PV := Tr[P_N H_PV] = dE_N/dλ |_{λ=0}.

---

## 2. Kramers Pfaffian

Write C = 1 ⊗ σ_y.

**Fact 2.1.** Let H be Hermitian and T-even. Then C(z − H) is antisymmetric for every complex z. Also det(z − H) = q(z)², where q(z) = Pf(C(z − H)) / Pf(C) and Pf(C) = (−i)ⁿ.

*Proof.* Because H is T-even, σ_y H̄ σ_y = H, where σ_y here means C. Because H is Hermitian, H̄ = Hᵀ. So Hᵀ = CHC. Since Cᵀ = −C and C² = 1,

  (CH)ᵀ = HᵀCᵀ = −CHC·C = −CH.

Also (Cz)ᵀ = −Cz. So C(z−H) is antisymmetric. Then Pf(C(z−H))² = det(C) det(z−H). We have det C = (det σ_y)ⁿ = (−1)ⁿ and Pf(C)² = (−i)²ⁿ = (−1)ⁿ. So q² = det(z−H). ∎

The roots of q are the Kramers-pair energies. Each pair is counted once. Check M9 in the verifier shows that a T-odd "PV" operator breaks the antisymmetry, and the verifier detects this.

---

## 3. Lemma P (Pfaffian identity)

**Lemma P.** Let M be a complex *symmetric* 4×4 matrix on span{s,p_x,p_y,p_z}. Write M = [[m, vᵀ],[v, T]], with m scalar, v ∈ ℂ³ and T symmetric 3×3. Let a, b be complex numbers and Y^± = X^±. Let A = M⊗1 + aY⁺ + bY⁻. Then:

(i) CA is antisymmetric, and det A = Pf(CA)².

(ii) With the Pfaffian sign fixed by the index order (spatial-major, spin-minor):

  Pf(CA) = det M − (a²+b²) e₂(M) + 2ab [ e₂(T) + |v|² − m tr T ] + 2(a³+b³) tr M + (a²b + ab²)(6m − 2 tr T) − 3(a⁴+b⁴) + 6a²b².        (P)

  Here e₂ is the second elementary symmetric function of eigenvalues, so e₂(M) = Σ_{i<j}(M_ii M_jj − M_ij²). Also |v|² = v·v, which is bilinear and not Hermitian.

(iii) Pf(CA), and therefore det A, is symmetric under a ↔ b.

(iv) Statement (iii) is false for general non-symmetric M (check M1).

*Proof of (i).* M⊗1 and Y^± are T-even, so Fact 2.1 applies. (Verifier checks P3 and P4 confirm this symbolically.)

*Proof of (iii).* This proof is conceptual. It does not need formula (P).

(a) *Rotation covariance.* Let U ∈ SU(2) and let O ∈ SO(3) be its image, so Uσ_kU† = Σ_j O_jk σ_j. Put Ô = 1⊕O and S = Ô⊗U. Then ÔE_kÔᵀ = Σ_j O_jk E_j and ÔB_kÔᵀ = Σ_j O_jk B_j, so S Y^± S⁻¹ = Y^±. Let B := S⁻¹ = Ôᵀ⊗U†. For U ∈ SU(2) we have Ū σ_y = σ_y U. So BᵀCAB = C·SAS⁻¹, and det B = 1. Hence

  Pf(ÔMÔᵀ, a, b) = Pf(M, a, b)   for all O ∈ SO(3).

(b) *Reflection exchanges the two couplings.* Let R₀ = diag(−1,1,1,1). Then R₀E_kR₀ = E_k and R₀B_kR₀ = −B_k, so (R₀⊗1)Y^±(R₀⊗1) = Y^∓. The matrix B = R₀⊗1 commutes with C and has det B = 1. So

  Pf(M, a, b) = Pf(R₀MR₀, b, a).

(c) *No pseudoscalar of low degree.* Fix a and b. F(m,v,T) := Pf(M,a,b) is a polynomial of total degree ≤ 4 in the entries of M. By (a), F is SO(3)-invariant. Let F_odd(m,v,T) = [F(m,v,T) − F(m,−v,T)]/2. It is also SO(3)-invariant, and it is odd in v.

Take T = diag(t₁,t₂,t₃). We use two kinds of rotation.
- The π-rotations diag(1,−1,−1) and its permutations, together with oddness in v, show that F_odd is odd in each v_i separately. So F_odd = v₁v₂v₃·g(t; v₁², v₂², v₃²).
- The rotation [[0,1,0],[1,0,0],[0,0,−1]] and its analogues show that g is *alternating* under permutations of the pairs (t_i, w_i = v_i²).

Give t weight 1 and w weight 2. Every monomial of weighted degree ≤ 2 uses at most two indices. So some transposition fixes it, and its alternating projection is zero. Hence a non-zero alternating g has weighted degree ≥ 3, and then F_odd has degree ≥ 3 + 3 = 6 > 4. So F_odd = 0 on diagonal T. Every real symmetric T is SO(3)-conjugate to a diagonal matrix, so F_odd = 0 for all real (m,v,T). A polynomial that vanishes on all real arguments is the zero polynomial. So F(m,−v,T) = F(m,v,T), which means Pf(R₀MR₀,·,·) = Pf(M,·,·).

(d) Combine (b) and (c): Pf(M,a,b) = Pf(R₀MR₀,b,a) = Pf(M,b,a). ∎

*Proof of (ii).* The verifier expands the Pfaffian of the 8×8 symbolic matrix exactly in 12 variables, which gives 72 monomials. It shows that the result equals (P) (check P5). Formula (P) shows (iii) again, because every term is symmetric in (a,b). Check P6 shows directly that Pf is even in v.

*Proof of (iv).* The verifier expands det A for a generic non-symmetric M (18 variables) and finds that det(a,b) − det(b,a) ≠ 0 (check M1).

*Remark (where the symmetry comes from).* A pseudoscalar built from (m, v, T) needs the Levi-Civita tensor. The lowest such invariant has degree 6, for example v·(Tv × T²v). The Pfaffian has degree 4. So it is blind to chirality. This is the algebraic origin of the cancellation in Theorem S.

---

## 4. Theorem S (single-channel cancellation, all orders)

**Theorem S.** Let H(λ) = h⊗1 + H_SO^A + λH_PV^A on V, with h real symmetric of any size, ζ_A real, and W_A real. Then for all complex z and real λ,

  det(z − H(λ)) = det(z − H(−λ)).

So H(λ) and H(−λ) have the same spectrum with multiplicities. E_N(λ) = E_N(−λ) for every N. If there is a gap at λ = 0, then E_PV = Tr[P_N H_PV^A] = 0. This holds at all orders in ζ_A and for every real bonding Hamiltonian h.

*Proof.* Split V into the A block (s_A, p_A) and the rest R. Take z ∉ spec(h_RR). The Schur complement gives

  det(z − H(λ)) = det(z − h_RR)² · det( M(z)⊗1 − αY⁺ − βY⁻ ),

with M(z) = z − h_AA − h_AR(z − h_RR)⁻¹h_RA. M(z) is complex symmetric because h is real symmetric. By Lemma P(iii), the second factor is symmetric under α ↔ β, and that is λ ↔ −λ. Both sides are polynomials in z, and they agree outside a finite set, so they are equal. Equal characteristic polynomials give equal spectra. E_N is a symmetric function of the spectrum, so E_N(λ) = E_N(−λ). With a gap, E_N is differentiable at 0 (Hellmann–Feynman), and an even differentiable function has zero derivative at 0. ∎

**Corollary C (several radial channels).** Let A have p channels p^(1)…p^(m). Let the SO matrix in radial space be rank one and aligned, Z = ζ u uᵀ. Let PV couple s_A to the channel combination w with w ∥ u. Then E_PV from A's SO is zero to all orders. If Z is not rank one, or if w is not parallel to u, the spectrum is in general *not* λ-symmetric (checks M5 and M6).

*Proof.* Use a real orthogonal change of radial basis that makes p̄ ∝ Σ u_c p^(c) the first channel. The other channels are now spin-free real orbitals, and they join R. Apply Theorem S. ∎

**Corollary D (uniform p1/2/p3/2 radial defect).** Let Π_{1/2} = (1 − l·σ)/3 be the projector onto A's p1/2 states. Let S = 1 + δΠ_{1/2} with δ > −1. Let H⁰(λ) satisfy the hypotheses of Theorem S. Then H_δ(λ) = S H⁰(λ) S also has a λ-even spectrum. In H_δ, *every* matrix element of the p1/2 channel is rescaled by the same factor. That includes hopping, on-site field, SO and PV.

*Proof.* det(z − SH⁰S) = det(S)² det(zS⁻² − H⁰(λ)). On the p block, S⁻² = 1 + c(1 − l·σ)/3 with c = (1+δ)⁻² − 1. Also l·σ = −(X⁺ + X⁻)/2 on the {s,p} block. So zS⁻² only adds a spin-free scalar and a (z-dependent) term ∝ (X⁺ + X⁻). The A block of the Schur complement is therefore still M(z)⊗1 + α(z)Y⁺ + β(z)Y⁻, with α(z) − β(z) ∝ λ. Lemma P applies at each z. ∎

*Physical reading.* A relativistic contraction of p1/2 relative to p3/2 creates **no** one-centre E_PV if it rescales all p1/2 matrix elements uniformly. One-centre PV needs **non-uniform** radial ratios: the p1/2/p3/2 ratio must differ between the hopping, the on-site field and the SO integrals. The verifier shows the following (Section 8):
- A hopping-only defect plus an **anisotropic (quadrupolar)** on-site field gives a certified non-zero one-centre E_PV (check M13).
- A hopping-only defect plus only a vector s–p on-site field gave exactly zero in the tested instance (check R16). This is an observation, not a theorem (Section 10).

---

## 5. Theorem K (first-order triple-product kernel)

Take a spin-free closed-shell reference: H₀ = h⊗1 with real MOs φ_i and energies ε_i. Add two perturbations:
- V = (ζ_c/2) Σ_k L_k^{(c)} ⊗ σ_k, the SO on a p channel c. This channel may sit on another centre or be another radial channel of A.
- H_PV^A on (s_A, p_A).

Write the real MO components as:
- s_i = ⟨s_A|φ_i⟩;
- P_i = (⟨p_{A,k}|φ_i⟩)_k ∈ ℝ³;
- Q_i = (⟨q_{c,k}|φ_i⟩)_k ∈ ℝ³.

Write [x,y,z] = x·(y×z).

**Theorem K.** The mixed second-order energy of the non-interacting closed shell is

  E^{(1,1)} = 2 W_A ζ_c Σ_{i∈occ} Σ_{a∈virt} ( s_i [P_a, Q_a, Q_i] − s_a [P_i, Q_a, Q_i] ) / (ε_i − ε_a).

*Proof.* For one-electron perturbations of a single determinant, standard Rayleigh–Schrödinger theory gives E^{(1,1)} = Σ_{I,A} 2Re[⟨I|H_PV|A⟩⟨A|V|I⟩]/(ε_I − ε_A). Here I and A run over occupied and virtual spin-orbitals. Each spatial pair (i,a) carries a spin sum. That sum is

  Σ_{k,l} ⟨i|O_k|a⟩⟨a|L_l|i⟩ (ζ_c/2) W_A tr(σ_kσ_l),

with ⟨i|O_k|a⟩ = i(s_iP_a^k − P_i^k s_a) and ⟨a|L_l|i⟩ = −i ε_{lmn} Q_a^m Q_i^n. The verifier expands this exactly (checks K1 and K2) and gets W_A ζ_c (s_i[P_a,Q_a,Q_i] − s_a[P_i,Q_a,Q_i]). This is real, so 2Re doubles it. ∎

**Corollary K′.**
(a) Same channel (Q ≡ P). Then [P_a,P_a,P_i] = [P_i,P_a,P_i] = 0, so **every (i,a) term vanishes**, not only the sum (check K3). This is the first-order case of Theorem S.
(b) For Q ≠ P the (i,a) term is not zero in general (check M4).
(c) Under an improper rotation of the whole molecule, each triple product changes sign. So E^{(1,1)} is a pseudoscalar of the geometry. It vanishes for every geometry that has a mirror plane or an inversion centre.

The *chirality kernel* K_{A,c}(Q) = E^{(1,1)}/(W_Aζ_c) depends only on the spin-free bonding description. It is the "bonding" half of the fragment model.

---

## 6. Proposition M (mirror images)

Let Q* be the mirror image of geometry Q. Write the mirror matrix as O = −O′, with O′ ∈ SO(3). With orbitals transformed accordingly, h(Q*) = Π h(Q) Πᵀ for a real orthogonal Π. Π permutes the centres and maps each p triplet by O. Pick U′ ∈ SU(2) with image O′, and conjugate by Π⊗U′.
- Σ_k E_k⊗σ_k on every centre is invariant, because E_k is even under −1. So every H_SO is invariant.
- Σ_k B_k⊗σ_k changes sign, because B_k is odd under −1. So every H_PV changes sign.

So H(λ; Q*) is unitarily equivalent to H(−λ; Q). Then q(z, λ; Q*) = q(z, −λ; Q), and E_PV(Q*) = −E_PV(Q). This is exact in the RAF model. The verifier confirms it on the toy model in two ways: an explicit y-reflection (check R4) and φ → −φ (check R5).

---

## 7. The RAF model and Theorem V (certified evaluation and vibrational derivatives)

### 7.1 Definition

**Atomic data.** These are reusable and come from relativistic atomic calculations. For each heavy atom A:
- the s1/2–p1/2 PV matrix element W_A;
- the SO constant ζ_A, or the full SO matrix Z_A over radial channels;
- radial ratios of p1/2 to p3/2 for hopping (δ_A^hop), for the on-site field (δ_A^cf) and for SO.

For light atoms, only ζ is needed, and it is small.

**Bonding data.** These come from a spin-free model, such as Slater–Koster two-centre integrals and on-site crystal-field terms. Their vector (s–p) and quadrupolar (p–p) parts are kept separately. Together they give h(Q).

**Hamiltonian.** H(λ; Q) = S·[h(Q)⊗1 + Σ_B H_SO^B]·S + (non-uniform defect terms) + λ Σ_A H_PV^A.

**Output.** E_PV(Q) = Tr[P_N ∂_λ H] = ∂_λ E_N at λ = 0. This is exact for the model, with no expansion in ζ.

### 7.2 Leading-order structure

By Theorem K, Theorem S and Corollaries C and D, the first-order expansion is

  E_PV(Q) = Σ_A W_A [ Σ_{B≠A} ζ_B K_AB(Q) + Σ_{channels c ⊥ PV-channel of A} ζ_{A,c} K_{A,c}(Q) + D_A(Q) ] + O(ζ², ζδ, δ²).

- The **diagonal term K_AA is exactly zero**. It is not fitted.
- D_A(Q) is the one-centre relativistic term. It needs non-uniform p1/2/p3/2 radial ratios **and** an anisotropic on-site field (Corollary D, checks R14–R16 and M13).
- The **defect on another centre B** acts like an SO source on B (check M14).

### 7.3 Theorem V

Let the gap condition hold. Let μ be any parameter: a normal-mode coordinate Q_r, an SO constant, or a bonding parameter. Let

  q(z, λ, μ) = q₀₀(z) + λ q₁₀(z) + μ q₀₁(z) + λμ q₁₁(z) + …

be the Kramers secular polynomial of Fact 2.1, expanded in the truncated ring ℚ(i)[λ,μ]/(λ²,μ²). Assume q₀₀ is square-free, and let e_1 < … < e_n be its roots (the Kramers pairs). Then for N = 2N_p:

  E_PV = 2 Σ_{j≤N_p} g(e_j),   g = −q₁₀/q₀₀′;

  dE_PV/dμ = 2 Σ_{j≤N_p} [ ∂_μ g + ∂_z g · e_j′ ],   e_j′ = −q₀₁(e_j)/q₀₀′(e_j),

  ∂_μ g = −(q₁₁q₀₀′ − q₁₀q₀₁′)/q₀₀′²,   ∂_z g = −(q₁₀′q₀₀′ − q₁₀q₀₀″)/q₀₀′².

*Proof.* By Fact 2.1, each Kramers pair is a simple root e_j(λ,μ) of q. By the implicit function theorem, ∂_λ e_j = −q_λ/q_z. The pair holds two electrons, which gives the factor 2. E_N = 2Σ_{j≤N_p} e_j, so E_PV = ∂_λE_N|₀ = 2Σ g(e_j). Differentiate with respect to μ by the chain rule. Then use ∂_λq = q₁₀ + μq₁₁ and ∂_zq = q₀₀′ + μq₀₁′. ∎

### 7.4 Certification

The verifier performs four steps:
1. It builds H with exact Gaussian-rational entries. Rational coordinates and the parametrisation cos φ = (1−t²)/(1+t²), sin φ = 2t/(1+t²) keep every Slater–Koster element rational.
2. It computes q by exact Pfaffian elimination at n+1 points and Lagrange interpolation. It checks that the imaginary parts are exactly zero.
3. It isolates the roots of q₀₀ with Sturm sequences. It proves square-freeness and the gap.
4. It evaluates the formulas of Theorem V in outward-rounded dyadic interval arithmetic.

Every reported number is therefore a rigorous enclosure. The widths are about 10⁻²⁵ to 10⁻³⁰.

---

## 8. Certified demonstration (toy H₂X₂-type fragment model; dimensionless units)

**Parameters.** These are illustrative, not physical:
- ε_s = −2, ε_p = 0, ε_H = −1;
- X–X: ssσ = −1/d², spσ = 1/d, ppσ = (3/2)/d², ppπ = (−1/2)/d²;
- X–H: ssσ = −1/d², spσ = 1/d;
- ζ = 1/5 on both X atoms.

**Geometry.** X at (0,0,∓3/4). Each H is offset by (1, 0, ∓1/3) from its X, and the offset of the second H is rotated by the dihedral angle φ. There are 14 valence electrons, which gives 7 Kramers pairs.

| t = tan(φ/2) | φ (deg) | E_PV/W (all orders, PV and SO on both X) |
|---|---|---|
| 1/4 | 28.07 | +2.813673526295e-02 |
| 1/2 | 53.13 | +2.658705425655e-02 |
| 3/4 | 73.74 | +1.978840012203e-02 |
| 1 | 90.00 | +1.379845266379e-02 |
| 3/2 | 112.62 | +6.031791472765e-03 |
| 2 | 126.87 | +1.985962437438e-03 |
| 4 | 151.93 | −2.424810135625e-03 |

Additional exact or certified results:
- **Achiral geometries.** At cis (φ = 0) and trans (φ = 180°), q₁₀ ≡ 0 exactly.
- **Mirror images.** q₁₀ changes sign exactly.
- **One-centre cancellation inside the molecule.** With PV on X1 and SO on X1 only, q₁₀ ≡ 0 exactly at φ = 53.13° (check R3, Theorem S). With SO on X2 only, it is non-zero (check M10).
- **Two-centre kernel** K₁₂ = ∂E_PV(X1)/∂ζ(X2) at ζ = 0: +1.117992794938e-01 (t=1/2), +5.751821299270e-02 (t=1), +6.076771037721e-03 (t=2).
- **Vibrational derivatives at φ = 90°.** dE_PV/dφ = −2.093803054405e-02 and dE_PV/d(half X–X distance) = −1.040896926492e-03. The analytic torsional derivative agrees with a certified central difference (h = 10⁻³) to a relative 7.0 × 10⁻⁸.
- **One-centre relativistic channel at ζ = 0.**
  - Uniform defect plus full crystal field: exactly zero (checks R14 and R15).
  - Hopping-only defect plus vector field only: exactly zero (check R16, observation).
  - Hopping-only defect (δ = 1/10) plus quadrupolar field (2/5): +3.847176350251e-04.
  - Defect on the other centre: −3.195899256910e-03.

These numbers show that the method works and that the structural theorems hold. They are **not** predictions for real H₂X₂ molecules.

---

## 9. Relation to the literature (what is new)

**Known: single-centre terms vanish non-relativistically.** Sunaga and Saue write (arXiv:2107.00682, §2.2, verbatim): *"Single-center contributions (A=B) vanish in a non-relativistic framework[128], but not necessarily in a relativistic setting[59]."* Their [128] is Hegstrom, Rein & Sandars, J. Chem. Phys. 73(5), 2329–2341 (1980). Their [59] is Bast et al., PCCP 13(3), 864–876 (2011). The same paper says (verbatim): *"The parity-violating energy E^PV is strictly zero in the absence of spin-orbit coupling and its meaningful calculation in a non-relativistic framework hence requires double perturbation theory."* It also says that the reduced PV matrix element *"can be remarkably well approximated by the mixing of valence ns_1/2 and np_1/2 orbitals on the same center X"*.

Our Corollary K′(a) is the finite-basis, first-order form of the non-relativistic single-centre vanishing. We do **not** claim that.

**New in this work, as far as our search found:**
1. **Theorem S.** An *all-order*, non-perturbative version in the finite-model class. It holds for every filling and every real bonding Hamiltonian. Its proof uses an explicit Kramers Pfaffian identity (Lemma P) and an invariant-theory degree argument.
2. **Sharp conditions** for the cancellation (Corollaries C and D) and certified counterexamples when each condition fails (checks M5–M8, M13 and M14). The most useful one for modelling: a *uniform* p1/2/p3/2 radial contraction gives no one-centre E_PV. A relativistic one-centre term needs non-uniform radial ratios and an anisotropic on-site field.
3. **The triple-product chirality kernel** (Theorem K), written in terms of MO p-vectors.
4. **A fragment-model architecture** (Section 7.2) that follows from 1–3. It has no fitted diagonal W_Aζ_A term.
5. **A certified evaluation method** (Theorem V). Through the Kramers secular polynomial, it gives E_PV and its exact derivatives along any coordinate.

**Context.** The card's source is the Chirality paper. Darquié et al., "Progress toward a first observation of parity violation in chiral molecules by high-resolution laser spectroscopy", Chirality 22:870–884 (2010), arXiv:1007.3352, DOI 10.1002/chir.20911. It motivates fast screening of candidate chiral molecules.

---

## 10. Open gaps (honest list)

1. **No test against four-component calculations.** The card asks for this test. We did not run Dirac–Hartree–Fock or DFT calculations, and we did not fit to published data. We could not read the tables of Bast et al. (2011): the HAL and RSC pages refused automated access. This is the main missing step toward a full solution.
2. **No physical atomic parameters.** We do not give values of W_A, ζ_A or the radial ratios for any element. The demonstration uses dimensionless toy values. A next step is to compute these values from atomic Dirac–Fock spinors (s1/2, p1/2, p3/2 radial functions) and tabulate them.
3. **Model scope.** The theorems hold for *effective one-electron* Hamiltonians in a finite orthonormal basis. That basis has a single s channel and one p channel per PV centre, and SO is a one-centre l·s operator. The theorems do not cover self-consistent (coupled-perturbed) responses with spin-dependent exchange terms, two-electron SO, multi-centre SO integrals, or non-orthogonal bases unless these are first reduced to that form. Open-shell and strongly correlated molecules are outside the range.
4. **Observation R16 is not proved.** It says that a hopping-only defect plus a vector-only s–p on-site field gives zero. It is verified exactly in one model instance. A general proof, or a counterexample, is open.
5. **No Z-scaling or magnitude claims.** We make no quantitative statement about Z⁵ scaling or about the size of the one-centre against two-centre terms in real molecules.
6. **The verified checks are model statements.** The exact identities are mathematical facts. The certified numbers are exact properties of the stated toy model. They are not physical predictions.

---

## 11. References (verified online on 2026-12-31 unless marked)

- A. Sunaga, T. Saue, "Towards highly accurate calculations of parity violation in chiral molecules: relativistic coupled-cluster theory including QED-effects", arXiv:2107.00682 (2021); related DOI 10.1080/00268976.2021.1974592. The quotes above come from its HTML text (§2.2). Its reference list supplies the entries [128] and [59].
- R. A. Hegstrom, D. W. Rein, P. G. H. Sandars, "Calculation of the parity nonconserving energy difference between mirror-image molecules", J. Chem. Phys. 73(5), 2329–2341 (1980). The citation is checked through the reference list above and a bibliographic index. We did not read the full text.
- R. Bast, A. Koers, A. S. P. Gomes, M. Iliaš, L. Visscher, P. Schwerdtfeger, T. Saue, Phys. Chem. Chem. Phys. 13(3), 864–876 (2011), DOI 10.1039/C0CP01483D, "Analysis of parity violation in chiral molecules". The citation is checked through the reference list above. We could not read the full text (access refused).
- B. Darquié et al., "Progress toward a first observation of parity violation in chiral molecules by high-resolution laser spectroscopy", Chirality 22:870–884 (2010), arXiv:1007.3352, DOI 10.1002/chir.20911. Checked on the arXiv abstract page.
