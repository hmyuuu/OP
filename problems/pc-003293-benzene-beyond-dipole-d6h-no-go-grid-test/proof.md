# PC-3293 (PC-003293) — Selectivity of benzene's beyond-dipole magneto-optical cross-response near 290 eV

**Status claimed: Partial Result** (not a full solution). The exact theorems below fix which
transitions and matrix elements can carry β_xz in a D6h-symmetric calculation. They show that this
physics alone cannot produce the reported 290-eV selectivity. We do not re-run the Octopus
calculation of Bonafé et al., so we cannot say which numerical mechanism produced their curve.
§7 gives candidate mechanisms and decisive tests.

Contributor: Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

---

## 0. Sources and constants (each checked online on 2026-12-31)

| Item | Value used | Primary source |
|---|---|---|
| Problem statement | planar benzene in the xy plane; pulse ≈270 eV; **k ∥ ŷ, ε ∥ x̂**; β_xz(ω) = FT[L_z − L_z^MD] / (2ω E_x(ω)); ED absorption has major features near 278 and 290 eV; β has a pronounced peak near 290 eV and a much weaker feature near 278 eV | live card https://openrsi.foundation/openrsi-physics/commons/p/PC-003293/ |
| Posing paper | F. P. Bonafé, E. I. Albar, S. T. Ohlmann, V. P. Kosheleva, C. M. Bustamante, F. Troisi, A. Rubio, H. Appel, *Phys. Rev. B* **111**, 085114 (2025), DOI 10.1103/physrevb.111.085114. Metadata checked on Crossref. Text read from arXiv:2409.08959v2. | Eq. (11)–(13) multipolar Hamiltonian. Eq. (12): MD term −(\|e\|/2m) B(r0,t)·L̂. Eq. (22): β_xz. Sec. IV and Fig. 6. Quote (Sec. IV): *"The reason for the selectivity of the magneto-optical spectrum on the second excited state needs still to be explored in depth"* |
| Progress paper | D. Schacher, T. A. Pascal, C. P. Schwartz, K. V. Lawler, arXiv:2609.16441v1 (2026) | Sec. 3.1: D6h benzene, C–C = 1.399 Å, C–H = 1.084 Å; "\|kγ\| = 0.144 Å⁻¹" at 283 eV. It says the first-order term "carries the higher order content of the field (electric-quadripole and magnetic-dipole)" |
| ħc | 197.326 980 4… MeV fm (exact, truncated) → 1973.269 804… eV Å | NIST CODATA, physics.nist.gov/cgi-bin/cuu/Value?hbcmevf |
| a₀ | 0.529 177 210 544(82) × 10⁻¹⁰ m (we use ±1σ) | NIST CODATA 2022, …?bohrrada0 |
| h | 4.135 667 696… × 10⁻¹⁵ eV s (exact) | NIST, …?hev |
| Jacobi–Anger | e^{½z(t−1/t)} = Σ_m t^m J_m(z) | DLMF 10.12.1 |
| J_{−n} = (−1)^n J_n; J_ν' = ½(J_{ν−1} − J_{ν+1}); series of J_ν | | DLMF 10.4.1, 10.6.1, 10.2.2 |
| \|J_ν(x)\| ≤ \|x/2\|^ν / Γ(ν+1) for real x, ν ≥ −½ | | DLMF 10.14.4 |

GitHub search of `OpenRSI-Foundation/physics-commons` issues for "PC-3293", "PC-03293",
"PC-003293", "3293" and the title keywords found no issue about this card. Two hits for
"PC-3293" are solutions to other cards (#13891, #13747) that only contain the string.

**Ring radius.** In a regular hexagon the ring radius R_C equals the C–C bond. Bonafé et al. do not
give their geometry. We use the interval R_C ∈ [1.37, 1.42] Å. It contains 1.399 Å. It also
contains the ≈2.6 bohr ≈ 1.38 Å position that we read from the Fig. 6 density maps.

**By-eye readings of Bonafé et al. Fig. 6.** We rendered the figure at 400 dpi. These are visual
estimates with wide intervals, not data:
- Bottom left (time domain): max |L_z^FMC| ≈ L_z^MD ∈ [6.5, 7.0]×10⁻⁵ ħ. The FMC−MD curve has peak
  amplitude ∈ [0.15, 0.30]×10⁻⁵ ħ. That amplitude stays almost constant to 0.2 fs, while L_z decays to ≈1.6×10⁻⁵.
- Bottom right (spectra, arb. units). "angular k_y, FMC": [114,122] at 278 eV, [108,118] at 289 eV.
  "magneto-opt. (FMC−MD)": [3,5] at 278 eV, [14,17] at 289 eV. Negative excursions to ≈ −2 at
  ≈266, ≈283 and ≈326 eV.

---

## 1. Setting S and notation

- Non-relativistic electrons (charge −e). Velocity-gauge FMC coupling H₁ = (e/m) A(r,t)·p.
  A is transverse (∇·A = 0). The A² term is second order and does not enter linear response.
- Each frequency component of the pulse is A(r,ω) = x̂ A(ω) e^{iky} with k = ω/c. Then
  B_z(ω) = −∂_y A_x = −ik A(ω) at the molecular centre r₀ = 0.
- H₀ is the field-free Hamiltonian. It is D6h-invariant. This holds for the exact many-body H₀. It
  also holds for adiabatic TDDFT with any density functional evaluated on a D6h ground-state density.
  The ground state is non-degenerate and A1g (closed-shell benzene).
- L_z = x p_y − y p_x is the canonical angular momentum about the ring centre.
- MD run: H₁^MD = (e/2m) B_z(r₀,t) L_z. This is Bonafé Eq. (12) with their sign convention for e.
- β_xz(ω) = [L_z(ω) − L_z^MD(ω)] / (2ω E_x(ω)) (card definition = Bonafé Eq. (22)).
- Linear response only. In Fig. 6 the induced L_z is ~10⁻⁵ ħ, so the runs are perturbative.
- F(x) := 2J₁(x)/x. h(x) := F(x) − 1.

**Gauge remark.** During the pulse, canonical and kinetic L_z differ by a term that follows the
instantaneous field. In velocity gauge this term is e(r×A)_z. In the PZW gauge of the MD run it is
(e/2)r²B_z. Their ground-state expectations agree at O(k): ⟨y²⟩ = ⟨r²⟩/2 in D6h. Both terms
vanish after the pulse. So the free ringing after the pulse is gauge-independent. That ringing
carries the resonant spectral features.

**Spin remark.** Bonafé use a Maxwell–Pauli–Kohn–Sham scheme. For a closed-shell singlet, the spin
Zeeman term σ·B gives no linear L_z response without spin–orbit coupling.

---

## 2. Theorem 1 — exact A2g content of the plane-wave coupling (new)

The coupling x̂e^{iky}·p transforms like the planar vector field V(r) = x̂e^{iky}. A group element g
maps it to (gV)(r) = M_g V(M_g⁻¹ r). This holds because U_g p U_g⁻¹ = M_g⁻¹ p.

**Theorem 1.** Use polar coordinates (r, φ) in the molecular plane. The A2g projection of x̂e^{iky}
over D6h is

  P_{A2g}[x̂ e^{iky}] = i Σ_{m ∈ 6ℤ} [ J_m'(kr) e^{imφ} φ̂ + (m/(kr)) J_m(kr) e^{imφ} r̂ ].

The m = 0 term is −i J₁(kr) φ̂. Since φ̂·p = L_z / r, the A2g part of the FMC coupling is

  H₁^{A2g}(ω) = (e/2m) B_z(ω) F(kr) L_z + V₆(ω),

where V₆ holds the m = ±6, ±12, … harmonics. The A1g projection is zero.

*Proof.*
1. Use DLMF 10.12.1 with t = e^{iφ}: e^{ikr sinφ} = Σ_n J_n(kr) e^{inφ}.
2. Write x̂ = cosφ r̂ − sinφ φ̂. Then A_φ = −sinφ e^{ikr sinφ} = i Σ_m J_m' e^{imφ} (DLMF 10.6.1).
   Also A_r = cosφ e^{ikr sinφ} = Σ_m (m/kr) J_m e^{imφ}.
3. For z-independent planar fields, D6h acts through the in-plane group C6v. σh acts trivially.
   The A2g character is +1 on in-plane rotations and −1 on in-plane reflections. So P_{A2g} keeps
   the harmonics m ∈ 6ℤ that are odd under φ → −φ.
4. A_φ contains only cos(mφ) terms and A_r only sin(mφ) terms (DLMF 10.4.1, m even).
   Both are reflection-odd for polar vectors. So all of the 6ℤ content is A2g, and none is A1g.
5. For the m = 0 term: J₀' = −J₁. Then (e/m) A(ω) (−iJ₁/r) L_z = (e/2m) B_z F(kr) L_z, using A = iB_z/k. ∎

*Exact check* (`verify_all.py` B1). We compute the A2g projection of x̂ y^n/n! over the full
24-element D6h. We use exact arithmetic in Q(√3). For every n = 0…9 it equals the stated Bessel
form: J₁ series (m = 0) plus the J₆ series (m = ±6). The A1g projection is zero.

*Interpretation (C1).* F(kr) is the disk average of e^{iky} over a disk of radius r. So
(e/2m) B_z F(kr) L_z is the circulation ∮A·dl around a circle of radius r. By Stokes' theorem this
circulation is the true magnetic flux through the circle. The magnetic-dipole term uses B_z πr²
instead. We call F the **flux form factor**.

**Size of V₆.** Use DLMF 10.14.4. For kr ≤ 0.4, the m = ±6 terms are smaller than the m = 0
beyond-MD term (k r)³/16 by a factor ≲ (kr)²/240 < 10⁻³. They first appear at degree 5
(B1 checks the exact coefficient 1/3840).

---

## 3. Corollary 2 — exact no-go for the electric-quadrupole and electric-dipole channels (new)

**Corollary 2.** In setting S:

  L_z^FMC(ω) − L_z^MD(ω) = χ_{L_z, Δ}(ω),  Δ = (e/2m) B_z(ω) [F(kr) − 1] L_z + V₆.

All other parts of the coupling contribute exactly zero. These are the electric dipole (E1u), the
electric quadrupole (E2g), every even order in k (ungerade), and every non-A2g component.

*Proof.*
1. L_z is A2g. The ground state |0⟩ is a non-degenerate A1g state. By Schur's lemma, the response
   function χ_{L_z,O} = Σ_n [⟨0|L_z|n⟩⟨n|O|0⟩ / (ω − Ω_n + iη) − (anti-resonant)] keeps only the A2g
   component of O. In TDDFT the Hxc kernel commutes with D6h, so the same statement holds.
2. Order k¹: ik y p_x = −(ik/2) L_z + (ik/2)(y p_x + x p_y). The first term is A2g and equals the MD
   coupling exactly (checked in B2). The second term is the electric quadrupole. It is E2g
   (A5: ⟨A2g ⊗ E2g⟩_{A1g} = 0).
3. Even orders are ungerade (B3).
4. The MD run applies exactly the k¹ A2g term. Subtraction leaves the A2g remainder [F − 1] L_z + V₆. ∎

**Consequence.** The leading term of β_xz is

  Δ ≈ −(e/2m) B_z (k²/8) r² L_z  (relative size (kr)²/8, sign opposite to the MD drive).

Bonafé et al. suggest that L_z − L_z^MD discriminates "higher-order (e.g. electric quadrupole)"
excitations. arXiv:2609.16441 says the first-order term carries the electric-quadrupole content
that gives the orbital angular-momentum signal. For an exactly D6h-symmetric calculation, both
statements are wrong for L_z: the electric-quadrupole matrix elements ⟨n|xy|0⟩ contribute exactly
nothing. β_xz is the flux-form-factor (retardation) correction to the **magnetic** coupling.

---

## 4. Theorem 3 — final-state selection table for C 1s excitations (exact)

The 6 C 1s orbitals span Γ_core = A1g + B1u + E1u + E2g (A3). Radial in-plane p_r functions span the
same set. Tangential p_t functions span A2g + B2u + E1u + E2g. The p_z (π) set spans A2u + B2g + E1g + E2u.
Convention: C atoms lie on the C2′ axes. In Bonafé's orientation one C2′ axis is ŷ.

**Theorem 3.** A virtual orbital of irrep Γ can carry an A2g (L_z-active) 1s → Γ excitation iff
A2g ∈ Γ ⊗ Γ_core. It can carry an E1u (x-dipole) excitation iff E1u ∈ Γ ⊗ Γ_core. Then:
- σ*-type virtuals that are **L_z-active**: A2g, B2u, E1u, E2g. This is exactly the tangential set.
- σ*-type virtuals that are **x-active**: A1g, A2g, B1u, B2u, E1u, E2g.
- **x-bright but L_z-dark**: A1g and B1u. These are purely radial σ* combinations.
- π* virtuals (E2u, B2g) are dark for both x and L_z. So the C 1s → π* resonance is absent in
  this geometry, as arXiv:2609.16441 also states.

Both β_xz and L_z^MD are carried **only** by 1s → σ*(a2g, b2u, e1u, e2g) A2g states. The ED
absorption also contains 1s → σ*(a1g, b1u) intensity, which never appears in either L_z spectrum.
This is the only exact selection rule that separates the ED spectrum from the L_z spectra.

---

## 5. Localized-core reduction: β_xz is a scaled copy of the MD spectrum (new)

**Proposition 4 (exact identities).** Let φ_a(r) = φ(|r − R_a|) be a spherically symmetric core
orbital at |R_a| = R. Let ρ = r − R_a, and let r̂_a, t̂_a be the local radial and tangential unit
vectors.
1. L_z φ_a = (R_a × p)_z φ_a = −iR ∂_t φ_a exactly, because (ρ × p)φ_a = 0 (D1).
2. r² = R² + 2Rρ_r + ρ². So for any function v:
   ⟨v| r² L_z |φ_a⟩ = R²⟨v|L_z|φ_a⟩ + ⟨v|ρ² L_z|φ_a⟩ + 2R⟨v|ρ_r L_z|φ_a⟩.
3. ∂_tφ = φ'(ρ) ρ_t/ρ is pure l = 1 (tangential) about R_a. ρ_r ∂_tφ = φ'(ρ) ρ_rρ_t/ρ is pure
   l = 2 (the d_rt harmonic). So the first two terms see only v's tangential p_t component. The
   third term sees only v's d_rt component. The s, p_r, p_z and l ≥ 3 components contribute zero (D2).

So at order k², each A2g core-excited state n has

  ⟨n|(F−1)L_z|0⟩ / ⟨n|L_z|0⟩ = −(k²/8)[R² + μ_n + 2R D_n/P_n] + O(k⁴).

Here μ_n is the ρ²-moment of the p_t channel and D_n/P_n is the d_rt-to-p_t amplitude ratio inside
the 1s region.

**State dependence.** μ_n depends only on the shape of the p_t radial function inside the 1s
region (ρ ≲ 0.2 bohr). Near the nucleus, the radial function of every final state has the same shape
to leading order. That shape is set by the nuclear Coulomb singularity, not by the 12-eV energy
difference between the two peaks. So μ_n is common to all states, and only D_n/P_n can make
β/MD state-dependent.

**Proposition 5 (one-centre model, exact integrals).** Use φ = e^{−ζρ}. Model the final state near
R_a as v = c_p ρ_t w(ρ) + c_d ρ_rρ_t w(ρ) with a common positive factor w = e^{−βρ}. Let
s = ζ + β and λ = c_p/c_d (a length). Exact integrals (D2) give:
- ⟨p_t|L_z φ⟩ ∝ 8π/s⁴, and μ = 20/s².
- 2R D/P = 8R/(s²λ). So the state-dependent relative term is δ_n = 8/(R s² λ_n)/(1 + 20/(s²R²)) ≤ 8/(R s² λ_n).

Take ζ ∈ [5, 6] bohr⁻¹. This is the hydrogenic 1s exponent with screening by the other 1s electron
between 0 and 1, so it needs no external citation. Then s ≥ 5, and with R ≥ 1.37 Å:

  |δ_n| ≤ 0.1237 / λ_n  (λ in bohr).

Including the rigorous O(k⁴) remainder of the d channel gives |δ_n| ≤ 0.1417/λ_n (E3).

**O(k⁴) control.** For all real x ≥ 0, 0 ≤ F(x) − 1 + x²/8 ≤ x⁴/192.
- For x ≤ 6.9, the series is alternating with decreasing terms from the x⁴ term on: t₃/t₂ = x²/48.
- For x > 6.9, |F| ≤ 1 gives the bound directly.

The p-channel weight ρ_t²ρ⁻¹e^{−sρ} is positive. So the p-channel ratio lies in
[−k²⟨r²⟩/8, −k²⟨r²⟩/8 + k⁴⟨r⁴⟩/192]. With ⟨r⁴⟩/⟨r²⟩ ≤ 1.3642 R² (exact moments at s = 5), the
relative remainder is τ ≤ 0.00246 at 289 eV (E3).

**Theorem 6 (mediant bound).** Assume the computed spectra are sums of the same non-negative line
shape ℓ_n(ω) with weights w_n = |⟨n|L_z|0⟩|² ≥ 0 and w_n r_n. This holds for Lorentzian broadening
or exponential damping, but not for a hard time window. Then
Im β(ω) / Im χ^MD(ω) lies between min_n r_n and max_n r_n.

So in the localized-core model:

  Im β(ω) / Im χ^MD(ω) ∈ h̄(ω)·[1 − δ, 1 + δ],  h̄(ω) = −(ωR/c)²(1 + μ/R²)/8 (1 + O(τ)),  δ = max_n |δ_n|.

**Assumption-free variant (Cauchy–Schwarz).** Write (F−1)L_zφ_i = h̄ L_zφ_i + δ_i for each core
orbital. Then for any spectral window W:
|β(W) − h̄ χ^MD(W)| ≤ √χ^MD(W) · √Σ_{n∈W}|⟨n|δ⟩|².
The exact norms ‖∂_tφ‖² = π/(3ζ) and ‖ρ_r∂_tφ‖² = π/(5ζ³) give ‖δ_i‖ / (|h̄| ‖L_zφ_i‖) ≈ 0.1
(D3). This variant needs no model of the final states. But it bounds the window ratio only by
0.1/√f_W, where f_W is the share of the total 1s L_z weight in W. Near the edge f_W is not known
to be large. So the model of Proposition 5 is needed for a sharp conclusion. We state this openly.

### 5.1 Predictions of exact D6h physics (E2)

| ω (eV) | kR_C | h(kR_C) | predicted \|ΔL/L^MD\| (core channels) |
|---|---|---|---|
| 270 | [0.1874, 0.1943] | [−0.00472, −0.00438] | [0.0043, 0.0053] |
| 278 | [0.1930, 0.2001] | [−0.00501, −0.00464] | [0.0046, 0.0056] |
| 290 | [0.2013, 0.2087] | [−0.00545, −0.00505] | [0.0050, 0.0061] |

In the time domain this gives ΔL(t) ≈ (1+μ/R²)(R²/8c²) d²L_z^MD/dt². So the FMC−MD trace has
about 0.5 % of the MD amplitude, is in antiphase with it, and has the **same envelope**.

---

## 6. Comparison with Bonafé et al. Fig. 6 (by-eye data; E3, E4)

1. **Magnitude.** The observed |FMC−MD| / |L_z| at the L_z maximum is in [0.021, 0.046]. Exact
   D6h physics gives ≤ 0.0061. The ratio is **≥ 3.5**.
2. **Envelope.** The observed FMC−MD amplitude stays almost constant up to 0.2 fs. L_z^MD decays by
   about ×4 over the same time. Exact theory predicts the same envelope for both.
3. **Contrast.** C = [β/angular](289 eV) / [β/angular](278 eV) ≥ 2.705 by eye. Exact theory gives
   C ≤ 1.1737 × (1+δ)/(1−δ). The factor 1.1737 already allows (289/278)² from h ∝ ω² and another
   (289/278)² for the unknown ω power in the plot normalisation, plus τ. Reaching C ≥ 2.705 needs
   |δ| ≥ 0.394. That needs **λ ≤ 0.359 bohr (0.19 Å)**: the final state's d_rt amplitude would have to
   equal its p_t amplitude within 0.19 Å of the carbon nucleus, inside the C 1s shell.
4. **Sign changes.** β crosses zero (≈ −2 at 283 eV) while the angular spectrum stays ≈ 112. With
   positive line shapes this needs |δ| > 1, so λ < 0.142 bohr. A hard time window can also create
   negative side lobes, so this point is weaker than points 1–3.

**Conclusion of §§2–6.** Inside setting S, the core-channel β_xz is (F(kR_C) − 1)(1 + μ/R²) times
the MD angular spectrum. The only extra state dependence comes from on-site 1s → d_rt
(Δl = 2, quadrupole-type) amplitudes, and these are small. So exact D6h physics predicts **no
selective 290-eV peak** unless the 290-eV final state has an anomalously large on-site d_rt
amplitude (λ ≤ 0.36 bohr). The by-eye magnitude, envelope and contrast of the published
FMC−MD signal are not consistent with the exact D6h physics (setting S plus the Proposition 5 model).

---

## 7. What can produce the reported selectivity (hypotheses, not proven)

**H1. D6h breaking in the numerical setup.** This is our leading candidate. Octopus uses a uniform
Cartesian real-space grid with finite differences (Bonafé Sec. II A). With the molecule centred and
its C atoms on the ŷ axis, the grid keeps only D2h. Under D6h → D2h, A2g → B1g and E2g → Ag + B1g
(A6). So **L_z and the k¹ electric-quadrupole operator Q_xy ∝ (y p_x + x p_y) both become B1g.** The
O(k) quadrupole channel can then feed L_z. In exact D6h it is forbidden (Corollary 2).

Two features make this leak strong for all-electron C 1s states:
- For each σ* virtual, the A2g and E2g core-excited states are nearly degenerate. Their spacing is
  the tiny 1s splitting. So even a small grid anisotropy (egg-box effect on the sharp 1s orbitals)
  mixes them strongly.
- The leak is O(k), not O(k³). So a few-% FMC−MD signal (observed) is natural.

The selectivity then depends on which σ* virtual has the largest E2g–A2g mixing. A symmetric theory
cannot predict that.

**H2. Discretisation mismatch between the two runs.** The FMC run is velocity gauge (A·p by finite
differences). The MD run applies B·L. If the discrete A2g part of A·p does not equal the discrete
L_z/2, a residual O(k) term survives the subtraction. Alone, this gives ΔL ∝ L^MD (no selectivity).
Combined with H1 it can be selective.

**H3. Valence → box-continuum channels.** Valence orbitals are not localized at R_C, so their ratio
can reach |h(k r_val)| ~ 1–2 %. In a finite box the continuum is discrete. A sharp box state near
288 eV could give a narrow line. Its weight is small compared with the C 1s edge.

**Decisive tests (cheap, each is one extra run pair):**
1. *Rotation test.* Turn the incidence by 90° (k ∥ x̂, ε ∥ ŷ), or turn the molecule by 90° on the
   grid. Exact β changes only through V₆ (relative change < 10⁻³). An H1 leak changes **sign**:
   the driving Q_xy is odd under a 90° rotation, and the D4h-symmetric grid perturbation is not.
2. *Frequency scaling.* Exact ΔL/L^MD ∝ ω² (value ≈ −0.5 %). An H1/H2 leak scales as ω⁰.
3. *Envelope and phase.* Exact ΔL(t) is in antiphase with L^MD(t) and has the same decay.
4. *Grid refinement.* The exact result converges to the §5.1 values. H1/H2 leaks change with spacing.
5. *Decomposition.* Project ΔL(ω) onto A2g and E2g core-excited states with a
   symmetry-adapted linear-response (Casida) calculation. Any E2g weight in ΔL is a symmetry-breaking artefact.

---

## 8. Answer to the card question (as far as proven)

- **Transitions.** In a D6h-exact calculation, β_xz (like L_z^MD) is carried only by A2g C 1s → σ*
  excitations into virtuals of irreps a2g, b2u, e1u, e2g. These virtuals have tangential C 2p
  character at the carbons. The x-dipole spectrum also has 1s → σ*(a1g, b1u) states (radial σ*),
  and these are invisible to L_z. π* states do not contribute to either.
- **Matrix elements.** Only ⟨n|[F(kr) − 1] L_z|0⟩ + ⟨n|V₆|0⟩ contribute, with F = 2J₁(kr)/(kr)
  (flux form factor). This is ≈ −(k²/8)⟨n|r²L_z|0⟩, about −(kR_C)²/8 ≈ −0.5 % of the MD
  element. The electric-quadrupole ⟨n|xy|0⟩, the electric-dipole and all even-order matrix elements
  are **exactly zero**.
- **Spectral weight.** Per state, the β/MD ratio is −(k²/8)(R_C² + μ) times (1 + δ_n). Here δ_n
  comes only from the on-site 1s → d_rt amplitude, and |δ_n| ≤ 0.14/λ_n (bohr). So exact physics
  predicts that β_xz copies the MD angular spectrum, with nearly equal weight at 278 and 290 eV.
- **The reported selectivity** therefore needs an on-site d_rt amplitude that we judge implausible
  (λ ≤ 0.36 bohr) or a mechanism outside setting S. Most likely that mechanism is a D6h-breaking
  numerical effect that opens the O(k) quadrupole channel (H1). The tests in §7 decide between them.

## 9. Open gaps (honest list)

1. We did not re-run the Octopus calculation. All comparisons with the published curves use
   **by-eye readings** of Fig. 6, with wide intervals.
2. Proposition 5 is a one-centre model with a common radial factor. Real final states may differ.
   The bound is stated as a condition on λ_n, not as a theorem about benzene. The assumption-free
   Cauchy–Schwarz variant is not sharp enough on its own.
3. The mediant bound needs non-negative common line shapes. Bonafé's post-processing (window,
   damping, propagation length) is not given in the main text.
4. H1–H3 are hypotheses. We give tests, not proofs.
5. Theorem 3 labels B1u and B2u with C2′ through the atoms. The physical statements
   (tangential vs radial sets) do not depend on this convention.
