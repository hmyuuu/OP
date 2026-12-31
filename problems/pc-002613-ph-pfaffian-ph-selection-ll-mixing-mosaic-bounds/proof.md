# PC-2613 (PC-002613) — Partial Result

**Microscopic stabilization of a gapped PH-Pfaffian phase by Landau-level mixing and quenched disorder**

Sole contributor: Huai-Ming Yu (Independent researcher, https://github.com/hmyuuu).

**Status claimed: Partial Result.** This is not a full solution. The card asks a
microscopic, thermodynamic-limit question about the GaAs Coulomb Hamiltonian with
well confinement, spinful Landau-level (LL) mixing and a stated disorder ensemble.
We do not answer that question. We prove four exact statements that restrict how
any answer can look, and we reduce parts of the question to sharper sub-questions.
Section 6 lists every open gap and every external input.

---

## 0. Setting, notation, verified inputs

* Filling ν = 5/2 = 2 + 1/2. The two filled n = 0 levels (spin up and spin down)
  have chiral central charge 2 together. The half-filled n = 1 level has chiral
  central charge `c_half`. The total is `c_tot = 2 + c_half`.
* Thermal Hall conductance: κ_xy = c_tot κ_0, with κ_0 = π² k_B² T /(3h).
  *Source:* Kitaev, Ann. Phys. 321, 2 (2006), arXiv:cond-mat/0506438, Eq. (57):
  edge energy current `I = (π/12) c_- T²` (ħ = k_B = 1). Then dI/dT = (π/6) c_- T k_B²/ħ,
  and 1/ħ = 2π/h, so κ = c_- π² k_B² T/(3h). (Checked as A7.)
* Sphere: a state at filling ν = 1/2 with shift S sits at flux N_φ = 2N − S.
  Number of orbitals N_orb = N_φ + 1.
  *Sources:* Mishmash, Mross, Alicea, Motrunich, PRB 98, 081107 (2018),
  arXiv:1804.01107: "N_φ = ν⁻¹N − S"; MR-Pfaffian S = 3 and PH-Pfaffian S = 1.
  Balram, Barkeshli, Rudner, PRB 98, 035127 (2018), arXiv:1803.10427:
  anti-Pfaffian S = −1; half-LL κ_xy = 3/2 (Pf), −1/2 (aPf); and (App. A) a
  PH-symmetric half-filled state "must occur at flux 2Q = 2N − 1" with κ_xy = 1/2.
* Measured: κ_xy(5/2) = 2.5 κ_0 T. *Source:* Banerjee et al., DOI 10.1038/s41586-018-0184-1,
  arXiv:1710.00492 ("to equal 2.5κ0T"). Paul, Tiwari, Melcer, Umansky, Heiblum,
  PRL 133, 076601 (2024), arXiv:2311.15787 report a single upstream Majorana mode
  at 5/2 and 7/2.
* 16-fold way. *Source:* Kitaev (2006): Eq. (58) `c_- = ν/2`; Eq. (62) and
  Table 1 `θ_σ = e^{iπν/8}` for odd ν, D² = 4; anyon data "depend on ν mod 16";
  Eq. (172) `D⁻¹ Σ_a d_a² θ_a = e^{2πi c_-/8}` (fixes c_- mod 8).
  We write k for Kitaev's ν (to avoid a clash with the filling).

**Candidate model T_k.** For integer k, T_k is the ν = 1/2 state whose neutral sector
is Kitaev's phase with index k, glued to the U(1)_8 charge sector (spins
θ_n = e^{2πi n²/16}, charge n/4) by the electron (ψ, 4). For odd k the neutral sector
is Ising-type (1, σ, ψ); for even k it is Abelian. The edge has
`c_half = 1 + k/2`. Pf = T_1, PH-Pf = T_{−1}, aPf = T_{−3}. These three c values
match the verified values 3/2, 1/2, −1/2 (A5, A8).

---

## 1. Theorem 1 — PH selection and exact bulk fingerprint

**Theorem 1.** Let P denote particle-hole (PH) conjugation inside the half-filled level.

(a) P maps shift S ↦ 2 − S and c_half ↦ 1 − c_half. On the index, both maps act
    as k ↦ −2 − k.

(b) Over the integers, k = −1 is the only fixed point. So PH-Pfaffian is the only
    PH-invariant member of the family {T_k}. Its data are S = 1, c_tot = 5/2.

(c) Modulo 16 there are exactly two fixed odd classes: k ≡ −1 and k ≡ 7. Thus the
    anyon data (spins θ_a and c_- mod 8) of T_7 (c_half = 9/2) are also PH-invariant.
    T_7 and T_{−1} share θ(e/4)² = 1. They differ in the Gauss sum by a factor −1,
    and they differ in the real c_tot (13/2 against 5/2).

(d) Fingerprint of the minimal non-Abelian e/4 quasiparticle (σ, 1):
    θ(e/4) = e^{2πi(k+1)/16}. It is defined up to sign, because fusion with the
    electron gives (σ, 5) with the opposite spin. The sign-free invariant θ(e/4)² is
    i (Pf), 1 (PH-Pf), −i (aPf).

*Proof.* (a) Shift. N electrons at N_φ = 2N − S. The holes number
N_h = N_orb − N = N_φ + 1 − N. Substitution gives N_φ = 2N_h − (2 − S). So the hole
state has shift 2 − S. (Checked for N ≤ 200, |S| ≤ 20: A1.)
Central charge. The PH conjugate of a state in a level is the filled level
(c = 1) with the conjugated state of the holes; the hole edge has the opposite
chirality. So c ↦ 1 − c. This is the standard construction of the anti-Pfaffian
(Levin, Halperin, Rosenow, PRL 99, 236806 (2007), arXiv:0707.0483; Lee, Ryu, Nayak,
Fisher, PRL 99, 236807 (2007), arXiv:0707.0478). With c = 1 + k/2:
1 − (1 + k/2) = 1 + k'/2 gives k' = −2 − k. For the three candidates S = 2 + k
(A8), so S ↦ 2 − S also gives k ↦ −2 − k.
(b) k = −2 − k gives k = −1 (A3).
(c) 2k ≡ −2 (mod 16) gives k ≡ 7 (mod 8), so k ∈ {7, 15} mod 16 (A4).
In Q(ζ_16) with ζ = e^{2πi/16}: Ising_k Gauss sum = (1 + 2ζ^k + ζ^8)/2 = ζ^k, and
Σ_{n=0}^{7} ζ^{n²} = 2√2 ζ², with √2 = ζ² + ζ⁻². So the product Gauss sum is
4√2 ζ^{k+2}. For k = 7 this is −1 times the value for k = 15 (B1, B2, B5).
(d) The electron (ψ, 4) has θ = −1 (fermion). An object (a, n) is local to it iff
a = σ with n odd, or a ∈ {1, ψ} with n even: 12 objects (B3). θ(σ,1) = ζ^k ζ^1.
θ(σ,5) = ζ^k ζ^25 = −θ(σ,1). Squares: ζ^{2k+2} = ζ⁴, 1, ζ⁻⁴ for k = 1, −1, −3 (B4). ∎

**Consequence for the card (bulk diagnostics).** A finite-size bulk study can tell
PH-Pf from Pf and aPf with any one of: the sphere sector S = 1 (N_φ = 2N − 1),
θ(e/4)² from modular matrices, or c_- mod 8 (for example from momentum
polarization). Inside the full family {T_k}, the anyon data alone cannot exclude
k ≡ 7 (mod 16). To certify PH-Pf one needs the real c_tot = 5/2 (thermal Hall,
which is the experimental quantity), or the shift together with the anyon data.

---

## 2. Theorem 2 — first-order LL mixing reduces to a two-body PH-symmetric problem

**Hypotheses.**
(H1) One spin-polarized partially filled level, M = N_orb = 2N orbitals (the PH sector).
(H2) To first order in κ = (e²/εℓ)/(ħω_c), the effective Hamiltonian is
     H_eff(κ) = H_C + κ(δH_2 + H_3), with H_C, δH_2 two-body and H_3 three-body.
     This is the form derived by Bishara & Nayak, PRB 80, 121302 (2009),
     arXiv:0906.2516 ("effective two-body and three-body pseudopotentials"), and by
     Sodemann & MacDonald, PRB 87, 245425 (2013), arXiv:1302.3896.
(H3) Matrix elements are real in the orbital basis. On the sphere this holds:
     pseudopotential Hamiltonians are built from real Clebsch–Gordan coefficients.
(H4) The magnetic translations (torus) or rotations (sphere) are symmetries, so
     every induced one-body term is a multiple of the particle number N.

Let P be the unitary with P c_j P⁻¹ = c_j† (C1). It maps N particles in M = 2N
orbitals to N particles (C2). P² = ±1 on this sector.

**Lemma 2.1.** For a real, Hermitian, normal-ordered k-body operator O_k,
P O_k P⁻¹ = (−1)^k O_k + (terms of body-order < k).

*Proof.* P sends c†_{a1}…c†_{ak} c_{bk}…c_{b1} to c_{a1}…c_{ak} c†_{bk}…c†_{b1}.
Moving the k creators to the left past the k annihilators costs (−1)^{k²} = (−1)^k
plus contractions; contractions have lower body-order. Reversing both strings costs
(−1)^{k(k−1)/2} twice, which is +1. The leading term is
(−1)^k c†_{b1}…c†_{bk} c_{ak}…c_{a1} with coefficient V_{a,b}. Relabel and use
V_{a,b} = V_{b,a} (real and Hermitian, H3). This gives (−1)^k O_k. ∎

**Lemma 2.2.** Under (H1)–(H4), every two-body operator O_2 obeys P O_2 P⁻¹ = O_2.

*Proof.* By Lemma 2.1, P O_2 P⁻¹ = O_2 + O_1 + const. By (H4), O_1 = μN, a constant in
the sector. So P O_2 P⁻¹ = O_2 + λ. Apply P again: P² O_2 P⁻² = O_2 because P² = ±1.
So O_2 = O_2 + 2λ and λ = 0. ∎ (Exact check C3: λ = 0. Control N7: without momentum
conservation the identity fails.)

**Theorem 2.** Define R = H_3 + P H_3 P⁻¹, H_o = (H_3 − P H_3 P⁻¹)/2, and
H_e(κ) = H_C + κ(δH_2 + R/2). Then H_eff(κ) = H_e(κ) + κ H_o, and:

(i)  R has body-order ≤ 2 (Lemma 2.1 with k = 3). So H_e(κ) is a two-body
     PH-symmetric Hamiltonian, and P H_o P⁻¹ = −H_o.
(ii) For every PH eigenstate Φ: ⟨Φ|H_eff(κ)|Φ⟩ = ⟨Φ|H_e(κ)|Φ⟩.
(iii) For every state Ψ: min(⟨H_eff⟩_Ψ, ⟨H_eff⟩_{PΨ}) = ⟨H_e(κ)⟩_Ψ − |κ ⟨H_o⟩_Ψ|.
(iv) f(t) = E_0(H_e + t H_o) is even and concave in t. So f(t) ≤ f(0).

*Proof.* (i) Lemmas 2.1 and 2.2. (ii) ⟨Φ|H_o|Φ⟩ = ⟨PΦ|P H_o P⁻¹|PΦ⟩ = −⟨Φ|H_o|Φ⟩,
since PΦ = ηΦ with |η| = 1. (iii) ⟨PΨ|H_e|PΨ⟩ = ⟨Ψ|H_e|Ψ⟩ and
⟨PΨ|H_o|PΨ⟩ = −⟨Ψ|H_o|Ψ⟩; take the smaller of x ± κy. (iv) P(H_e + tH_o)P⁻¹ =
H_e − tH_o, so the spectra are equal. E_0 is a minimum of affine functions of t,
so it is concave. Even plus concave gives a maximum at t = 0. ∎

Exact checks on a translation- and momentum-invariant toy (M = 8, N = 4, dim 70):
C4–C9 and D0–D1. In C4, H_3 has 96 non-zero three-orbital-transfer matrix
elements and R has none. (C4 checks a necessary condition. Lemma 2.1 is the proof.)
D1 certifies E_0(±1) < E_0(±1/2) < E_0(0) with exact inertia counts.

**Corollary 2.3 (reduction of "mixing alone" at first order).** Let Φ be a
PH-symmetric PH-Pfaffian trial state, and Ψ, PΨ a Pfaffian / anti-Pfaffian
trial pair. At first order in κ, Φ has lower energy than both Ψ and PΨ only if

  ⟨H_e(κ)⟩_Φ < ⟨H_e(κ)⟩_Ψ − |κ⟨H_o⟩_Ψ| ≤ ⟨H_e(κ)⟩_Ψ.

So the PH-odd part of mixing can only help the Pf/aPf pair. First-order mixing
can favour PH-Pf only through the *two-body PH-symmetric* Hamiltonian H_e(κ).
The question "does first-order mixing stabilize PH-Pf?" is therefore a two-body,
PH-symmetric question at the shifted pseudopotentials of H_e(κ), plus a penalty.

*Context (not proved here).* Balram et al. (arXiv:1803.10427, App. A) report that
the PH-Pf candidate "does not appear to arise as the ground state of any simple
Hamiltonian with two-body interactions". Mishmash et al. (arXiv:1804.01107) find
the trial state is very similar to the composite Fermi liquid. Rezayi (PRL 119,
026801 (2017), arXiv:1704.03026) and Graham, Abouelkomsan, Fu (arXiv:2610.18967,
for strong mixing at ν = 3/2) report that mixing favours the anti-Pfaffian. With
Corollary 2.3 these results are evidence (not proof) against first-order
"mixing alone".

**Scope.** Theorem 2 is variational and first order. Second-order terms, and the
true thermodynamic ground state, are not covered. (H1) excludes partial spin
polarization of the n = 1 level.

---

## 3. Theorem 3 — in a Pf/aPf mosaic the neutral spectral gap closes

This answers the card's demand to separate a spectral gap from localization, for
the puddle mechanism (Mross, Oreg, Stern, Margalit, Heiblum, PRL 121, 026801 (2018),
arXiv:1711.06278; Wang, Vishwanath, Halperin, PRB 98, 045112 (2018), arXiv:1711.11557;
Lian & Wang, PRB 97, 165124 (2018), arXiv:1801.10149).

**Hypotheses.**
(M1) Coarse-grained, a.e. disorder realization splits the plane into Pf and aPf
     domains. A domain wall carries the difference of the two edge theories:
     Δc = c_half(Pf) − c_half(aPf) = 3/2 − (−1/2) = 2, and Δσ_xy = 0 (A9).
(M2) An isolated closed wall of length L has a low-energy theory that is a chiral
     CFT with c = 2 and velocity v. Couplings to the rest of the sample shift its
     levels by at most η(L), with η(L) → 0 as L → ∞.
(M3) For every L, almost surely, a large enough sample contains a closed wall of
     length ≥ L.

**Theorem 3.** Under (M1)–(M3), the neutral many-body excitation gap Δ_n(R) of a
sample of size R obeys lim sup_{R→∞} Δ_n(R) = 0 almost surely. A PH-Pf phase made
in this way is never spectrally gapped. Its neutral "gap" can only be a mobility
gap. Its correct bulk diagnostics are localization (κ_xx → 0) together with the
quantized κ_xy = 5/2 κ_0.

*Proof.* Take the lowest state |h⟩ of the wall CFT on a circle of length L. The
state L_{−2}|h⟩ has norm ⟨h|L_2 L_{−2}|h⟩ = 4h + c/2 > 0 (F1), so it exists. Its
energy is 2·(2πv/L) above |h⟩. By (M2) the sample has a neutral excitation at
energy ≤ 4πv/L + η(L). By (M3) L can be as large as we want. ∎

For free Majoranas the bound is direct. n chiral Majoranas in the NS sector have
lowest even excitation 2 (n = 1) or 1 (n ≥ 2) in units 2πv/L (F2).

**Remarks.** (1) The charge sector is not forced gapless. Δσ_xy = 0, so walls need
no chiral charge mode. A charge spectral gap is still possible. (2) (M3) is the
mosaic hypothesis. Support: Aizenman & Wehr, PRL 62, 2503 (1989), prove
"uniqueness of the Gibbs state [in] 2D Ising systems" with random fields. In an
effective Ising model (Pf = +1, aPf = −1), electrostatic disorder changes the local
filling, which is PH-odd, so it acts as a random field. Then there is no
long-range Pf or aPf order at the statistically balanced point. The verified
abstract does not state T = 0, and the map from GaAs to this Ising model is not
proven. So we use (M3) as a hypothesis, not as a theorem.

---

## 4. Theorem 4 — discrete intermediate values between aPf and Pf

**Setting.** A parameter λ ∈ [0, 1] moves the sample from aPf-dominated
(κ_xy = 3/2, k = −3) to Pf-dominated (κ_xy = 7/2, k = 1). An example is the mean of
the effective random field, set by κ or by the well width. On each localized
interval, κ_xy = (3 + k/2) κ_0 with an integer k (16-fold family, A5/A8). Assume
finitely many localized intervals.

**Theorem 4.** At least one of these holds:
(a) a localized interval with k = −1, that is a PH-Pfaffian plateau κ_xy = 5/2;
(b) an interval of positive length that is not localized (a thermal metal);
(c) a single transition from k = −2 to k = 0 (two Abelian plateaus), or a single
    transition with |Δk| ≥ 3.
If every transition has |Δk| = 1 (one Majorana Dirac cone, the generic class-D
case), or if all plateaus are non-Abelian (odd k) and every transition has
|Δk| = 2, then (a) or (b) holds.

*Proof.* If (b) fails, the plateaus form a finite sequence k_0 = −3, …, k_n = 1.
If −1 never appears, some step jumps from below −1 to above −1. A jump of size 2
must be −2 → 0. Otherwise the size is ≥ 3. With steps of size 1, every integer
between −3 and 1 appears. With odd values and steps of size 2, the jump −3 → 1 is
impossible, so −1 appears. ∎ (Exhaustive check of all 12 924 paths of length ≤ 6
in E1–E4. The witnesses (−3, −2, 0, 1) and (−3, 1) show the conditions are sharp.)

*Context.* Wang–Vishwanath–Halperin find in their network study
"Predominantly, we find a thermal metal phase, where K varies continuously"
(arXiv:1711.11557). Class D can show metal, localized and quantized-Hall phases
(Chalker et al., PRB 65, 012506 (2001), arXiv:cond-mat/0009463). So case (b) is a
real competitor to (a). Theorem 4 says the competition is only between (a), (b)
and non-generic (c).

---

## 5. What the four theorems say together

1. Only PH-Pf, among the 16-fold candidates, is PH-invariant with real c_tot = 5/2.
   Anyon data alone leave a k ≡ 7 (mod 16) ambiguity (Theorem 1).
2. At first order, mixing can stabilize PH-Pf only through a two-body PH-symmetric
   Hamiltonian H_e(κ). The PH-odd part always helps Pf or aPf (Theorem 2).
3. If disorder makes a Pf/aPf mosaic, the neutral spectrum is gapless. A
   "gapped PH-Pf" can only mean a mobility gap (Theorem 3).
4. Between aPf and Pf, a 5/2 plateau or a thermal metal is unavoidable, except
   for non-generic transitions (Theorem 4).

## 6. Open gaps and external dependencies (honest list)

* **Not solved:** whether the microscopic GaAs Hamiltonian (finite width, spinful
  mixing, the stated disorder) has PH-Pf order in the thermodynamic limit. No
  large-scale numerics were done.
* Theorem 1 uses the 16-fold-way data of Kitaev (2006) and the standard edge
  construction of PH conjugation. It assumes the candidates lie in {T_k}.
* Theorem 2 depends on the first-order form (H2) from the cited literature. It is
  variational and first order only. Second-order mixing is not treated.
* Theorem 3 depends on (M1)–(M3). These are effective-theory hypotheses. (M3) is
  supported by, not derived from, Aizenman–Wehr. The Aizenman–Wehr CMP 130 (1990)
  paper could not be fetched; we cite only the verified PRL abstract.
* Theorem 4 needs quantized κ_xy on localized intervals and finitely many
  intervals. The genericity of |Δk| = 1 is a physical assumption.
* Novelty: the statements are elementary. We believe their combination and the
  forms of Corollary 2.3, Theorem 1(c) and Theorem 3 are not stated this way in the
  cited papers, but we did not do an exhaustive literature search.
* The toy model in Section C of `verify_all.py` is a check of the algebra, not a
  model of GaAs.
