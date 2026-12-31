# PC-4908 (PC-004908) — proof.md

**Problem.** Heavy-element chiral molecules with opposite-sign state shifts for electronic parity-violation spectroscopy.
**Status of this work: Partial Result** (not a Proposed Full Solution).
**Contributor:** Huai-Ming Yu (Independent researcher, https://github.com/hmyuuu), sole contributor.

All numbered statements below marked *Theorem*, *Proposition*, *Lemma* or *Corollary* are proved here in full.
No external theorem is used except standard finite-dimensional linear algebra and the residue theorem.
Every numerical claim is recomputed in exact arithmetic by `verify_all.py`. The check tags (B2, C3, ...) are given in brackets.

---

## 0. The task and what is proved

The problem (live page, read 2026-12-31) asks for a heavy-element chiral molecule and an addressable electronic transition g → e.
In one enantiomer, the parity-violating (PV) shifts E_g and E_e must have opposite signs.
Then the enantiomer difference of the line, Δν_PV = 2(E_e − E_g)/h, adds the two magnitudes.
The problem also asks for: survival of the signs under vibrational averaging, the transition frequency and strength, a linewidth, the interconversion barrier, and a sensitivity estimate.
The source that poses it is Ginges & Borschevsky, arXiv:2611.07997, §6.2. It says the effect "can be enhanced further by selecting transitions where the PV contributions to the ground and the excited states have opposite sign", and it cites Kuroda et al. (PRA 105, 012820) as the required prior computation.

This work gives five results:

1. **Theorem 1 (zero trace).** H_PV has zero trace on every spin-complete model space. Thus the first-order PV shifts of all eigenstates of such a space sum to zero, whatever the spin–orbit (SO) strength. Opposite signs are therefore *forced*, not accidental.
2. **Proposition 2 (exact S0/T1 model).** In the minimal S0 + T1 model, the SO-active T1 component has a PV shift *exactly* equal and opposite to that of the ground state. This holds to all orders in SO. The other two T1 components have zero shift.
3. **Theorem 3 (antisymmetric PV flux).** To leading order in SO, the summed PV shift of each spin-free multiplet is a sum of pair terms F_MN with F_MN = −F_NM. This gives a sharp sufficient criterion for opposite signs of a chosen pair g, e.
4. **Lemma 4 (vibrational averaging).** An explicit inequality decides if a vertical (equilibrium) sign survives vibrational averaging. Exact harmonic-oscillator formulas are included.
5. **Audit and obstruction (Propositions 5, 6).** Published relativistic EOM-CCSD calculations *already contain* vertical opposite-sign pairs (CHFClBr, CHFClI, CHFBrI, H2S2, H2Se2, H2Te2). I compute Δν_PV for all of them. I then prove a Cramér–Rao lower bound on the number of detection events. For the strongest stable candidate (CHFClI, Δν_PV = 12.62 Hz), the bound is about 2.5 × 10^25 events if the upper state has the width of the measured CH2ICl A-band continuum. So the published pairs are not spectroscopically addressable. The open part of PC-4908 is to find a pair with **bound, narrow** upper levels. A vertical opposite-sign pair alone is not enough.

What is **not** done: no new relativistic electronic-structure calculation, no candidate with a bound upper state and computed numbers, and no verified interconversion barriers. See §7.

---

## 1. Setting and hypotheses

The electronic Hamiltonian is H = H_sf + H_SO. The weak interaction H_PV is treated to first order (G_F is tiny).
Global spin rotations are U(R) = exp(−iθ n·S) with S = Σ_i s(i). U_a := exp(−iπ S_a) is the rotation by π about axis a ∈ {x, y, z}.

**(H1)** H_sf commutes with every U(R) (spin-free).

**(H2) Spin-vector form.** V = Σ_{k∈{x,y,z}} V^(k), and each V^(k) is a finite sum of products (spin-free operator) × s_k(i).
Under a π rotation, s_k(i) → s_k(i) if k = a, and s_k(i) → −s_k(i) if k ≠ a. Spin-free factors are unchanged. Therefore

  U_a V^(k) U_a† = ε_ak V^(k),  ε_aa = +1, ε_ak = −1 (k ≠ a).          (1)

**Where (H2) holds (verified from a primary source).** Brück, Sahu, Gaul, Berger, J. Chem. Phys. 158, 194109 (2023), arXiv:2102.09897v2, Eqs. (15)–(16). The quasi-relativistic ZORA PV operator is
ĥ_PV = (G_F/(2√2)) Σ_A { ω(r) Q_W,A ρ_A(r), c p·σ }_+.
The authors state that this operator "has only electron spin-dependent contributions". Each term is (spin-free) × σ_k, so (H2) holds. The ZORA one-electron Hamiltonian in Eq. (15) splits into a spin-free part c² p·ω p and a spin part c² i(p × ω p)·σ. The spin part is also of form (H2).
(H2) is **not** claimed for four-component Dirac–Coulomb or X2C-mmf Hamiltonians. Those Hamiltonians do not have an exact spin separation. This is gap G1 in §7.

**Spin-complete space.** A finite-rank orthogonal projector P is *spin-complete* if U_a P U_a† = P for a = x, y, z. Examples:
(i) any full-CI or CAS space built on a spin-orbital basis of the form (spatial space) ⊗ C²;
(ii) any span of complete spin-free multiplets, with all M_S components (this is the basis of state-interaction SO methods);
(iii) any eigenspace of H_sf.
The span of one SO-coupled eigenstate is in general **not** spin-complete.

---

## 2. Theorem 1 (zero trace) and the zero-sum corollary

**Theorem 1.** If P is spin-complete and V satisfies (H2), then Tr(P V) = 0.

*Proof.* Let t_k = Tr(P V^(k)). U_a commutes with P, and the trace is cyclic. So
Tr(PV) = Tr(U_a P V U_a†) = Tr(P U_a V U_a†) = Σ_k ε_ak t_k by (1).
For a = x: t_x + t_y + t_z = t_x − t_y − t_z, so t_y + t_z = 0.
In the same way, t_x + t_z = 0 and t_x + t_y = 0. Hence t_x = t_y = t_z = 0. ∎

Exact checks:
- full CI with 2 electrons in 3 orbitals (15 determinants) [B2];
- a spin-complete 4-dimensional space built from *complex* unitary-rotated orbitals, where the single-determinant diagonal elements are nonzero but cancel [B3];
- control: a spin-incomplete 1-dimensional subspace gives a nonzero trace [B4];
- mutation m01: adding a spin-scalar part S⊗1 to H_PV breaks Theorem 1 [m01 detected].

**Corollary 1 (zero-sum).** Let H_SO be any Hermitian operator. Let H_P = P(H_sf + H_SO)P = Σ_λ λ Π_λ on range P. To first order in G_F, the PV shifts of the levels in the eigenspace Π_λ are the eigenvalues of Π_λ H_PV Π_λ (degenerate perturbation theory). Their total over all levels, counted with multiplicity, is

  Σ_λ Tr(Π_λ H_PV) = Tr(P H_PV) = 0.

Consequences:
(a) If one eigenstate of a spin-complete model has E_PV ≠ 0, another eigenstate of the same model has the opposite sign.
(b) E_PV(ground) = −Σ_{other model states} E_PV. Any state-interaction SO calculation of PV shifts must satisfy this. It is an internal check that costs nothing.

---

## 3. Proposition 2 (exact two-multiplet model)

**Assumptions.** The molecule has an even number of electrons. S0 is a nondegenerate spin-free singlet. T1 is an orbitally nondegenerate spin-free triplet, at gap Δ > 0. H_sf is real. H_SO and H_PV satisfy (H2), are Hermitian, and are even under time reversal Θ. (H_PV is P-odd and T-even.) The model space is P = span{S0, T1(M_S = −1, 0, 1)}. P is spin-complete.

**Lemma 2a.** There is a Θ-fixed orthonormal basis {S0, T_x, T_y, T_z} of P. In this basis, every T-even Hermitian operator has real matrix elements. Also, for V ∈ {H_SO, H_PV}, ⟨S0|V|S0⟩ = 0 and ⟨T_j|V|T_k⟩ = 0 for all j, k.

*Proof.* Θ is antiunitary and Θ² = +1 for even N. Θ maps span{S0} and the T1 space into themselves. So each subspace has a basis of Θ-fixed vectors. For Θ-fixed u, v and a T-even O: ⟨u|O|v⟩ = ⟨Θu|ΘOv⟩* = ⟨u|O v⟩*. So the element is real.
span{S0} is spin-complete, so ⟨S0|V|S0⟩ = 0 by Theorem 1.
For the T1 block, write V^(k) = Y(k)_k, where Y(k) = Σ_i W_k(i) s(i) is a vector operator under spin rotations (W_k is spin-free and Hermitian). T1 is one SU(2) irrep. By the Wigner–Eckart theorem for SU(2), Y(k)_k restricted to T1 equals γ_k S_k restricted to T1, with a number γ_k. Hermiticity of V^(k) gives γ_k real. So the T1 block of V is Σ_k γ_k S_k|_T1. S_k is Hermitian and T-odd, so in the Θ-fixed basis it is purely imaginary. A real multiple of it is purely imaginary. But the block of the T-even operator V must be real. Hence the block is zero. ∎
(Exact check in full CI, with S² used to identify S0 and T1: [B5]. Mutation m02 makes the SO spatial part real-symmetric, which is T-odd. Then the block is no longer zero, and B5 and D2 fail [m02 detected].)

So, in the basis (S0, T_x, T_y, T_z):

  H_P = [[0, aᵀ],[a, Δ·1₃]],  H_PV|_P = [[0, bᵀ],[b, 0]],  a, b ∈ ℝ³.

**Proposition 2.** Let â = a/|a| and r = √(Δ² + 4|a|²). The exact eigenstates of H_P are:
- g (energy (Δ − r)/2) and e (energy (Δ + r)/2), both in span{S0, â·T};
- two states at energy Δ, the T1 components orthogonal to a.

Their first-order PV shifts are

  E_PV(g) = −2 a·b / r,  E_PV(e) = +2 a·b / r,  E_PV(⊥₁) = E_PV(⊥₂) = 0.

So for a·b ≠ 0, the ground state and the SO-active T1 component have **exactly opposite** shifts, to all orders in SO. The line g → e has hΔν_PV = 2(E_e − E_g) = −4E_PV(g). This is twice the ground-state enantiomer difference 2|E_PV(g)|.

*Proof.* The 2×2 block on (S0, â·T) is [[0, |a|],[|a|, Δ]]. Its eigenvectors are g = (cos θ, −sin θ) and e = (sin θ, cos θ), with sin 2θ = 2|a|/r. Then ⟨g|H_PV|g⟩ = −2 sin θ cos θ (â·b) = −2a·b/r, and ⟨e|H_PV|e⟩ = +2a·b/r. On the degenerate pair ⊥ a, the PV block is zero: its T–T part vanishes by Lemma 2a, and it has no S0 component. So first-order degenerate perturbation theory gives 0, 0. The four shifts sum to 0, as Corollary 1 requires. When |a| ≪ Δ, the result reduces to the second-order expression −2a·b/Δ, with relative error at most 2|a|²/Δ². ∎
(Exact check with Δ = 3, a = (4/3, 4/3, 2/3), r = 5 [C1–C6]. Mutation m03 drops e from the sum and the zero-sum fails. Mutation m04 changes Δ and the eigen-claims fail.)

---

## 4. Theorem 3 (antisymmetric second-order PV flux)

Let H_sf = Σ_M E_M P_M on a finite-dimensional spin-complete space. Each P_M is spin-complete by (H1). Perturb by V = λH_SO + μH_PV, with H_SO and H_PV Hermitian. Let Σ_M(λ, μ) be the sum of the perturbed eigenvalues that come from cluster M.

**Lemma 3a (trace expansion).** Σ_M = m_M E_M + Tr(P_M V) + Σ_{N≠M} Tr(P_M V P_N V)/(E_M − E_N) + O(|V|³).

*Proof.* Let Γ be a small circle around E_M only. Then Σ_M = (2πi)⁻¹ ∮_Γ z Tr(z − H)⁻¹ dz. Expand with R₀(z) = Σ_N P_N/(z − E_N).
First-order term: Σ_N Tr(P_N V) · Res z/(z − E_N)². Only N = M contributes, with residue 1.
Second-order term: Σ_{N,L} Tr(P_N V P_L V) · Res_{E_M} z/((z − E_N)²(z − E_L)).
- N = L = M: residue of z/(z − E_M)³ is 0.
- N = M, L ≠ M: the residue is −E_L/(E_M − E_L)².
- N ≠ M, L = M: the residue is E_M/(E_M − E_N)².
Use Tr(P_M V P_N V) = Tr(P_N V P_M V). The two mixed sums combine to Σ_{N≠M} Tr(P_M V P_N V)(E_M − E_N)/(E_M − E_N)². ∎

**Theorem 3.** The part of Σ_M that is linear in μ, up to order λμ, is

  S_M = Tr(P_M H_PV) + λ Σ_{N≠M} F_MN = λ Σ_{N≠M} F_MN,
  F_MN = 2 Re Tr(P_M H_PV P_N H_SO) / (E_M − E_N),  and  F_NM = −F_MN.

Hence Σ_M S_M = 0.

*Proof.* Tr(P_M H_PV) = 0 by Theorem 1. Let A = H_PV and B = H_SO, both Hermitian. Use Tr(X)* = Tr(X†) and cyclicity.
- The λμ cross terms of Lemma 3a are Tr(P_M A P_N B) + Tr(P_M B P_N A). Since conj Tr(P_M A P_N B) = Tr(B P_N A P_M) = Tr(P_M B P_N A), the sum is 2 Re Tr(P_M A P_N B).
- conj Tr(P_N A P_M B) = Tr(B P_M A P_N) = Tr(P_M A P_N B). So Re Tr(P_N A P_M B) = Re Tr(P_M A P_N B). The numerator of F is symmetric under M ↔ N.
- The denominator E_M − E_N is antisymmetric. So F_NM = −F_MN, and the double sum Σ_M Σ_{N≠M} F_MN is zero. ∎
(Exact check: 6 configuration clusters, 2 electrons in 3 orbitals [D1–D5]. Mutation m05 uses |E_M − E_N| and is detected.)

**Corollary 3 (sign criterion for a chosen pair).** Write S_G = F_GE + R_G and S_E = −F_GE + R_E, with R_G = Σ_{N≠G,E} F_GN and R_E = Σ_{N≠G,E} F_EN. If |F_GE| > max(|R_G|, |R_E|), then sign S_G = sign F_GE = −sign S_E. Also

  |S_E − S_G| ≥ 2|F_GE| − |R_G| − |R_E| > 0.

If G is a nondegenerate singlet, then S_G = E_PV(g), and **some state of multiplet E has a shift of opposite sign to E_PV(g)**.

*Reading.* PV shifts behave like a conserved flux on the graph of SO- and PV-coupled multiplets. Every coupled pair exchanges equal and opposite amounts. A molecule whose ground-state PV is dominated by one triplet partner T (|F_{S0,T}| large compared with the residuals) is a guaranteed opposite-sign case for the line S0 → T.

---

## 5. Lemma 4 (vibrational averaging)

In the Born–Oppenheimer picture, take a nondegenerate vibronic level χ(Q)ψ_el(Q) and neglect non-adiabatic coupling. Its first-order PV shift is ⟨E⟩_χ = ∫|χ(Q)|² E_PV(Q) dQ. For a line v → v′:

  hΔν_PV(v′ ← v) = 2(⟨E_e⟩_{χ′_{v′}} − ⟨E_g⟩_{χ_v}).

**Lemma 4.**
(a) Suppose E(Q) ≥ m > 0 on a set B with ∫_B|χ|² ≥ 1 − ε, and |E| ≤ M on the support. Then ⟨E⟩ ≥ m(1 − ε) − Mε. This is > 0 if ε < m/(m + M). The same holds with signs reversed.
(b) For a harmonic level v with dimensionless coordinate q: ⟨q⟩ = ⟨q³⟩ = 0, ⟨q²⟩ = v + ½, ⟨q⁴⟩ = (6v² + 6v + 3)/4. So for E(q) = Σ_{n≤4} c_n qⁿ about the equilibrium of the relevant state:
  ⟨E⟩_v = c₀ + c₂(v + ½) + c₄(6v² + 6v + 3)/4.

*Proof.* (a) Split the integral over B and its complement. (b) Use q² = (a + a†)²/2. Its diagonal element is (2v + 1)/2. The squared off-diagonal elements are (v+1)(v+2)/4 and v(v−1)/4. Sum the squares to get ⟨q⁴⟩. Odd moments vanish by parity. ∎ [E1, E2; mutation m06 detected.]

*Consequence.* A vertical sign is robust only if |c₀| > |c₂|(v + ½) + … for the state and level used. The H2X2 values at φ = 90° are taken near a node of the ground-state PV curve. (Kuroda et al. say "the PVED is almost zero around 90°".) So the published 90° ground-state signs are *not* robust without the curvature data. The φ = 45° values are away from that node.

---

## 6. Audit of published opposite-sign pairs, and the linewidth obstruction

### 6.1 Proposition 5 (audit; data from primary sources, reproduced exactly)

Sources, read in full from arXiv:
- [K22] Kuroda, Oho, Senami, Sunaga, arXiv:2108.01228v1 (PRA 105, 012820, 2022), Table X. Method: FFPT within relativistic EOM-CCSD (X2Cmmf / Dirac–Coulomb–Gaunt; DIRAC19; dyall.acv3z). Excitation energies are not reported.
- [K23] Kuroda, Sunaga, Senami, arXiv:2211.12010v2 (published as J. Phys. Soc. Jpn. 92, 124301, 2023; DOI from Crossref), Tables I–III (FFPT totals) and the excitation energies in §IV.B. The JPSJ version of record was not read; the numbers are those of arXiv v2.

All energies are vertical, at the ground-state geometry, in hartree. Δν_PV = 2(E_e − E_g)·(E_h/h), with E_h/h = 6.5796839204999 × 10^15 Hz (CODATA 2022, NIST). [F rows; mutations m07–m09 detected.]

| pair | E_g | E_e | Δν_PV (Hz) | (E_e−E_g)/(−E_g) | ν (Hz) | Δν/ν |
|---|---|---|---|---|---|---|
| CHFClBr GS→1a [K23 I] | −5.10e−18 | +2.15e−16 | 2.896 | 43.2 | 1.1993e15 (4.960 eV) | 2.42e−15 |
| CHFClI GS→1a [K23 II] | −4.32e−17 | +9.16e−16 | 12.62 | 22.2 | 8.8668e14 (3.667 eV) | 1.42e−14 |
| CHFBrI GS→1a [K23 III] | −8.91e−17 | +8.60e−16 | 12.49 | 10.7 | 8.6491e14 (3.577 eV) | 1.44e−14 |
| CHFBrI GS→2a [K23 III] | −8.91e−17 | +1.26e−15 | 17.75 | 15.1 | 8.6516e14 (3.578 eV) | 2.05e−14 |
| H2S2 φ=90° GS→ES1b [K22 X] | −1.38e−18 | +3.72e−16 | 4.913 | 271 | — | — |
| H2Se2 φ=90° GS→ES1a [K22 X] | −8.10e−17 | +2.20e−14 | 290.6 | 273 | — | — |
| H2Te2 φ=90° GS→ES1b [K22 X] | −2.23e−15 | +2.36e−13 | 3135 | 107 | — | — |
| H2Te2 φ=45° GS→ES1b [K22 X] | −2.72e−14 | +3.14e−14 | 771.1 | 2.15 | — | — |
| H2O2 φ=115° GS→ES1a [K22 X] | +4.08e−19 | −2.11e−19 | −8.146e−3 | 1.52 | — | — |

So vertical opposite-sign pairs *already exist in the literature*. The authors did not analyse the sign. ([K22]: "the sign of the enhancement is not paid attention to".) The H2O2 ES1(a) entry is numerically unstable in [K22] Table III, so it is listed only for completeness.
[K23] states that 1a and 2a of the three CHFXY molecules "are in the same spin triplet". In CHFClI the two components have large shifts of opposite sign (+9.16e−16, −8.02e−16). This matches the flux picture of Theorem 3: T1 exchanges large PV flux with its near neighbours. It goes beyond the minimal model of Proposition 2. This is an observation, not a proof.

### 6.2 Why these pairs are not addressable

The excited states are vertical states of dissociative character:
- The 1a/2a states of CHFXY come mainly from the HOMO ([K23]; [K22] reports >85 % HOMO excitation for H2X2). For CHFClI and CHFBrI the excitation energies, 3.58–3.67 eV (≈ 338–347 nm), lie in the region of the C–I n→σ* A-band of iodomethanes.
- Kapnas et al. (PCCP 19, 31039, 2017; accepted version, White Rose eprint 124025) state two facts. The CH3I A band "results from σ*←n excitation" to a "repulsive" state. For CH2XY (X = I) "the long-wavelength absorption bands still arise from σ*←n excitations localized on the C–I chromophore and lead predominantly to cleavage of the C–I bond".
- Measured CH2ICl cross-sections at 298 K (Rattigan, Shallcross, Cox, J. Chem. Soc. Faraday Trans. 93, 2839 (1997), data file from the MPI-Mainz UV/VIS Spectral Atlas; SHA-256 pinned in the verifier): the peak is 1.206e−18 cm² at 270 nm. All samples from 250 nm to 285 nm are ≥ half maximum. So FWHM ≥ c/250 nm − c/285 nm = 1.473 × 10^14 Hz (4912 cm⁻¹) [G1–G3; mutation m10 detected].

**Proposition 6 (Cramér–Rao bound; self-contained).** Let N independent detection events have a Gaussian profile with unknown centre μ and standard deviation σ = W/√(8 ln 2), where W is the FWHM. Then every unbiased estimator T of μ satisfies Var T ≥ σ²/N = W²/(8 ln 2 · N). So a 1σ resolution of Δν needs N ≥ W²/(8 ln 2 · Δν²).

*Proof.* Let L = Π_j f(x_j − μ) and s = ∂_μ ln L = Σ_j (x_j − μ)/σ². Then E s = 0 and E s² = N/σ². Unbiasedness gives ∫ T L = μ. Differentiate: ∫ T ∂_μL = 1, so Cov(T, s) = 1. By Cauchy–Schwarz, 1 ≤ Var T · N/σ². (The Gaussian has finite moments, so differentiation under the integral is allowed.) ∎

Apply this to CHFClI GS→1a, the largest stable-molecule Δν_PV in the table. Use W ≥ 1.473e14 Hz from the CH2ICl band, and ln 2 < 0.6932 (proved by the series Σ 1/(k 2^k) with a tail bound [G4; mutation m11 detected]). Then
**N ≥ 2.455 × 10^25 events (≈ 40.8 mol), per enantiomer, for 1σ**, and Δν_PV/W ≤ 8.6 × 10^−14 [G5, G6].
Each absorption mostly breaks the C–I bond. So the measurement also uses up about that amount of enantiopure material. Systematic control of a band centroid at the 10^−13 relative level is not available.

**Conditions of Proposition 6.** (i) The upper state of CHFClI belongs to a continuum at least as wide as the measured CH2ICl band. This is strongly suggested by the sources above, but no CHFClI spectrum was found; it is an inference by analogy. (ii) The profile is Gaussian. A profile with sharp structure would give more Fisher information, but the measured band has no structure at the 0.6 nm instrument resolution of the source. (iii) The CHFXY numbers are vertical; the relaxed upper state is dissociative and has no equilibrium.

---

## 7. Open gaps (stated honestly)

- **G1.** Theorems 1–3 and Proposition 2 are proved for Hamiltonians of type (H1)/(H2) (Pauli- or ZORA-type, with exact spin separation). For no-pair four-component or X2C-mmf Hamiltonians (the type used in [K22]/[K23]), (H2) holds only approximately. Extending Theorem 1 there needs a spin-separated representation and a bound on the error from no-pair projection. Not done.
- **G2.** No new candidate with a **bound, narrow** upper level and computed E_g, E_e is supplied. This is the core of a full solution. Corollary 3 gives a screening rule: pick S0 → T (or S0 → S) lines where one partner carries most of the ground-state PV flux, |F_{S0,T}| > max residual, and where T is bound (not n→σ*). Plausible classes (bound phosphorescent T1 states of chiral 5d-metal complexes; intra-configurational f–f lines in chiral lanthanide complexes) are **unverified hypotheses**. No numbers are claimed for them.
- **G3.** Vibrational averaging (Lemma 4) has not been evaluated for any real molecule: the PV curvatures c₂ are not available in the sources read.
- **G4.** Transition strengths of the CHFXY 1a/2a lines, and the interconversion barriers, are not reported with verified numbers. The CHFXY molecules have a stereogenic carbon, so interconversion needs bond breaking. H2X2 interconvert by internal rotation. No barrier value is claimed here.
- **G5.** Proposition 6 relies on the inference in §6.2 (i) about the CHFClI upper state.
- **G6.** Novelty: I searched for a sum rule or zero-trace statement for molecular PV energies and found none ([K22], [K23], the Ginges–Borschevsky chapter, web searches). Theorem 1 is elementary, so an earlier statement may still exist. Lemma 3a is a standard perturbation identity, proved here from scratch.

---

## 8. Source verification log (all read online on 2026-12-31)

| item | source | how verified |
|---|---|---|
| problem statement, Δν_PV = 2(E_e−E_g)/h | openrsi.foundation PC-004908 page | fetched |
| posing passage, refs [259], [260] | Ginges & Borschevsky, arXiv:2611.07997v1 §6.2, pp. 19–20 | PDF text read (sha256 2aba6889…) |
| H2X2 table values | arXiv:2108.01228v1 Tables III–XI | PDF text read (sha256 d803733a…) |
| CHFXY values, excitation energies | arXiv:2211.12010v2 Tables I–V, §IV.B | PDF text read (sha256 9b31890a…); JPSJ 92, 124301 via Crossref |
| ZORA PV and SO operator forms | arXiv:2102.09897v2 Eqs. (14)–(16); JCP 158, 194109 | PDF text read (sha256 e07e31ae…) |
| A-band character | Kapnas et al. PCCP 2017, White Rose accepted version | PDF text read (sha256 add587b7…) |
| CH2ICl cross-sections 298 K | MPI-Mainz atlas file of Rattigan et al. 1997; citation via Crossref 10.1039/A701529A | raw file sha256 cf385ad2… |
| E_h/h, E_h in eV, e, h, c, N_A | NIST CODATA 2022 pages | fetched |
| Berger 2003 PCCP 5, 12 | Crossref metadata only (RSC page returned 403) | cited only as context |
| GitHub issues PC-4908 / PC-04908 / PC-004908 | OpenRSI-Foundation/physics-commons | `gh search issues`: no issue for this problem |
