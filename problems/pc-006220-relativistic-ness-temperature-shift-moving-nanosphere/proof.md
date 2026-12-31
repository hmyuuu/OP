# PC-6220: proofs, model numbers and limits

**Status: Partial Result.** The card asks for a measurement. No measurement is reported here.
This file proves three theorems about the predicted ratio T̃/T, and then gives numbers for a SiC sphere.

Labels used below:
- **[Theorem]** exact, under the stated assumptions.
- **[Certified model]** interval enclosure of a stated material model. The model itself is approximate.
- **[Estimate]** order-of-magnitude physics. Not a theorem.

## 0. Setting

v is in units of c. γ = (1−v²)^(−1/2), y± = γ(1±v), so y₊y₋ = 1 and ln y₊ = artanh v.
n(s) = 1/(eˢ−1). T is the bath temperature. T′ is the particle temperature. T̃ is a steady value of T′.

In the particle frame, a photon that moves along the unit vector n̂′ has y = γ(1 + v n̂′ₓ).
Its occupation number is n(ħω′y/kT). This is the Lorentz invariance of the occupation number.
Let ⟨·⟩ be the average over directions. Because n̂′ₓ is uniform on [−1,1], y is uniform on [y₋,y₊].

For a sphere with absorption cross section σ(ω,T′) ≥ 0, the net power in the particle frame is

  P′(T′) = (ħ/π²c²) ∫₀^∞ ω³ σ(ω,T′) [ ⟨n(ħωy/kT)⟩ − n(ħω/kT′) ] dω.  (1)

For the electric dipole, σ = ω Im α/c. Then (1) is the isotropic power formula of arXiv:2204.10886.

**Assumptions (A).**
1. Emission follows Kirchhoff's law at one uniform internal temperature T′.
2. σ ≥ 0, σ is not zero almost everywhere, and σ is continuous in T′.
3. ∫ ω³ σ n(εω) dω is finite for every ε > 0, uniformly for T′ in compact sets.
4. The sphere does not rotate and does not change its radiation environment.

The sphere may have any size. Spherical symmetry makes σ independent of direction, so only ⟨·⟩ enters.
The dipole limit is not needed for Theorems 1 and 2.

## 1. A sharp window for T̃/T that holds for every material

**Theorem 1 [Theorem].** Under (A), at least one steady temperature exists for 0 < v < 1. Every steady temperature obeys

  **artanh(v)/(γv) < T̃/T < γ(1+v) = √((1+v)/(1−v)).**  (2)

Both constants are the best possible. If σ does not depend on T′, then T̃ is unique.

*Step 1: one frequency.* Put λ = ħω/kT. Define m(λ) by n(λm) = ⟨n(λy)⟩ and θ(λ) = T/m(λ).
θ is the temperature at which one frequency is in balance. I show that θ is strictly increasing.

Take 0 < λ₁ < λ₂ and f_i(y) = n(λ_i y). Let φ = f₂∘f₁⁻¹. Then φ′(f₁(y)) = f₂′(y)/f₁′(y).
The logarithmic derivative of this ratio in y is A₁ − A₂, where

  A_i(y) = −f_i″/f_i′ = h(λ_i y)/y, with h(u) = u coth(u/2).

h is strictly increasing, because h′(u) = (sinh u − u)/(2 sinh²(u/2)) > 0. So A₁ < A₂.
Then φ′ decreases with y. Since f₁ decreases with y, φ′ increases with its argument. So φ is strictly convex.
Jensen's inequality gives ⟨f₂⟩ = ⟨φ(f₁)⟩ > φ(⟨f₁⟩) = f₂(m(λ₁)). f₂ is decreasing, so m(λ₂) < m(λ₁). ∎(Step 1)

*Step 2: limits.*
- λ → 0: λ n(λy) → 1/y uniformly. So 1/m → ⟨1/y⟩ = ln(y₊/y₋)/(2γv) = artanh(v)/(γv).
- λ → ∞: n(λy) ≤ n(λy₋), so m ≥ y₋. For each δ > 0, ⟨n(λy)⟩ ≥ Prob(y < y₋+δ)·n(λ(y₋+δ)), so limsup m ≤ y₋+δ. Hence m → y₋ and θ/T → y₊.

*Step 3: all frequencies.* The bracket in (1) is positive exactly when T′ < θ(ω).
If T′/T ≤ artanh(v)/(γv), the bracket is positive at every ω, so P′ > 0.
If T′/T ≥ y₊, it is negative at every ω, so P′ < 0. P′ is continuous in T′. This gives existence and (2).
If σ does not depend on T′, P′ is strictly decreasing in T′. This gives uniqueness.

*Step 4: sharpness.* A narrow resonance at ω₀ gives T̃ → θ(ω₀). Let ω₀ → 0 or ω₀ → ∞. ∎

**What is new relative to the source.** arXiv:2204.10886 proves T̃ > T/γ for all materials.
It also finds artanh(v)/(γv), but only as the limit of the single-resonance model.
Theorem 1 shows that this value bounds *every* passive sphere. It is stronger, because artanh(v) > v.
It also adds the upper bound. The source plots a monomial Im α ∝ ω⁻⁶ that sits at 1/γ, below (2).
There is no conflict: that case is an analytic continuation, and it breaks assumption (A3).

**Corollary 1 (band form) [Theorem].** If σ is non-zero only for ω in [ω₁,ω₂], then θ(ω₁) ≤ T̃ ≤ θ(ω₂).

**Corollary 2 (sign rule) [Theorem].** ⟨y⁻²⟩ = 1, so ⟨1/y⟩ < 1 < y₊. Hence θ = T at one value λ = 2x*(v).
- If all absorption lies above ħω = 2x*(v)kT, the moving sphere is hotter than the bath.
- If all absorption lies below it, the sphere is colder than the bath.
- As v → 0, x* solves x coth x = 3/2, so x* = 1.28783… (the source gives 1.288 for its resonance model).
- Certified: x*(0.5) ∈ (1.29641, 1.29642), x*(0.8) ∈ (1.33985, 1.33986), x*(0.9) ∈ (1.40364, 1.40365).

**Small speeds.** Put G(ξ) = ∫ω³σ n(ξω)dω and H = −ξG″/G′ at ξ = ħ/kT.
Use ⟨y⟩ = γ and var(y) = γ²v²/3 in (1), for σ independent of T′. The result is T̃/T = 1 + (H−3)v²/6 + O(v⁴).
For σ ∝ ω^(n+1), H = n+6. This returns the (n+3)v²/6 of the source.

**Other shapes.** For a non-rotating body of any shape, each direction has the temperature T/y.
The same argument gives only y₋ < T̃/T < y₊. The stronger lower bound in (2) needs direction-independent absorption.

## 2. A stationary experiment with the same balance

**Theorem 2a (exact emulation) [Theorem].** Put a body at rest inside a large black enclosure.
Let the wall that sends photons along n̂′ have the temperature

  T_w(n̂′) = T / [γ(1 + v n̂′ₓ)].  (3)

Then the far field at the body has the same state as the bath seen by a body moving at v. So P′(T′) is the same for
every T′, and T̃ is the same. The radiation force in the particle frame is also the same.

*Proof.* In the moving frame the bath is a Gaussian state. Its modes are independent and unpolarised.
Mode (ω′,n̂′) has occupation n(ħω′y/kT) = n(ħω′/kT_w(n̂′)). A black wall at T_w(n̂′) emits exactly this. ∎

**Theorem 2b (few zones) [Theorem].** For a sphere, replace (3) by N uniform zones.
Zone i covers the solid-angle fraction w_i and has temperature T/y_i. Take (y_i,w_i) from a quadrature rule on [y₋,y₊]:
- G_N = Gauss–Legendre rule with N nodes.
- L_N = Lobatto rule with N nodes (it includes y₋ and y₊).

Then for each ω, and therefore for the power P′ at each fixed T′,

  G₁ < G₂ < G₃ < … < exact < … < L₄ < L₃ < L₂.  (4)

If σ does not depend on T′, the steady temperatures have the same order.
G₁ is a uniform wall at T/γ. So the known bound T̃ > T/γ is the first member of this family.

*Proof.* f(y) = n(λy) = Σ_{j≥1} e^(−jλy). All its even derivatives are positive.
Let H interpolate f and f′ at the N Gauss nodes. Then f − H = f^(2N)(ξ)/(2N)! · Π(y−y_i)² ≥ 0.
H has degree 2N−1, so G_N and G_{N+1} integrate it exactly. This gives G_N f = ⟨H⟩ < ⟨f⟩ and G_N f = G_{N+1}H < G_{N+1}f.
For L_N, let H match f at y± and match f,f′ at the interior nodes. Now f − H = f^(2N−2)(ξ)/(2N−2)! · (y−y₋)(y−y₊)Π(y−y_i)² ≤ 0.
H has degree 2N−3. This gives ⟨f⟩ < L_N f and L_{N+1}f < L_N f. The inequalities are strict because the derivatives are strictly positive.
The power (1) adds these with weight ω³σ ≥ 0. ∎

**Convergence.** The nearest singularity of f is y = 0, at distance 1/v from the centre in the scaled variable (y−γ)/(γv).
So the error falls as ρ^(−2N) for every ρ < (1+1/γ)/v. For v = 0.5 the limit is a factor of about 0.07 per added zone.

**Corollary 3 (certificate without optical data) [Theorem].** Let a sphere be at rest between G_N zones. Let it settle at T_em.
- If T_em > T, the same sphere moving at v through a bath at T has a steady temperature T̃ > T_em > T.
- If it settles at T_em < T between L_N zones, the moving sphere has a steady temperature T̃ < T_em < T.

This also holds when σ depends on T′. *Proof.* At T′ = T_em the zone power is zero. By (4) the true power is then
positive (G) or negative (L). Theorem 1 gives the opposite sign at y₊T or at T·artanh(v)/(γv). P′ is continuous. ∎

So the sign of the relativistic shift can be fixed by thermometry alone. No Im α(ω) model is needed.
This uses (A) and Lorentz invariance as inputs. **It does not test them for a body in real motion.**

## 3. How far must a real moving particle fly?

**Theorem 3 (photon budget) [Theorem, given the f-sum rule].** Let the particle have N_e electrons and let its internal
energy rise by ΔU because of the bath. Then its path in the bath frame is at least

  **ℓ ≥ v ΔU (ħc)² / [2 h r_e N_e (kT)³],  h = max s³/(eˢ−1) = 1.421435…**  (5)

γ cancels exactly.

*Proof.* Put s = ħωy/kT. Then ω³⟨n⟩ = (kT/ħ)³⟨y⁻³ s³/(eˢ−1)⟩ ≤ h(kT/ħ)³⟨y⁻³⟩, and ⟨y⁻³⟩ = (y₊²−y₋²)/(4γv) = γ.
The f-sum rule gives ∫σ_abs dω ≤ ∫σ_ext dω = πe²N_e/(2ε₀m_ec) = 2π²r_e c N_e.
So P′ ≤ P′_abs ≤ 2h r_e N_e γ(kT)³/(ħ²c). The proper time is at least ΔU/P′, and the path is γvc times the proper time. ∎

*External input:* the f-sum rule, eq. (9) of arXiv:2004.13132. It uses non-relativistic electrons and neglects nuclear terms of relative order m_e/M.
The floor (5) is universal, so it is weak for real materials. Section 4 gives the realistic path.

## 4. Numbers for a SiC sphere [Certified model]

**Model.** ε(ω) = ε∞(ω_L²−ω²−iωΓ)/(ω_T²−ω²−iωΓ), with ε∞ = 6.7, ω_L = 1.825×10¹⁴, ω_T = 1.494×10¹⁴, Γ = 8.966×10¹¹ rad/s
(arXiv:2305.16987, Table SI). Algebra gives an exact single resonance for the sphere:

  Im[(ε−1)/(ε+2)] = K ωΓ/[(ω_F²−ω²)²+ω²Γ²], ω_F² = (ε∞ω_L²+2ω_T²)/(ε∞+2).

So ω_F corresponds to 931.4 cm⁻¹, ħω_F/k = 1340.1 K and Γ/ω_F = 0.00511.

**The shift.** Each interval is proved for the model. The proof uses the sign of (1) at both ends.

| T (K) | v | T̃/T (certified) | meaning |
|---|---|---|---|
| 60 | 0.5 | (1.362, 1.370) | near the maximum |
| 150 | 0.5 | (1.190, 1.195) | +19 % |
| 300 | 0.5 | (1.0620, 1.0650) | +6 %, about +19 K |
| 500 | 0.5 | (1.0010, 1.0050) | almost zero |
| 540 | 0.5 | (0.9950, 0.9990) | sign has changed |
| 1000 | 0.5 | (0.9650, 0.9682) | −3 % |
| 40 | 0.8 | (2.095, 2.125) | near the maximum |
| 300 | 0.8 | (1.1545, 1.1600) | +16 % |
| 1000 | 0.8 | (0.8820, 0.8870) | −11 % |

- The sign changes between 510 K and 530 K at v = 0.5 (certified). For the source's gold model the first sign change needs a much hotter bath: T̃/T is still about 1.36 at 2650 K.
- An ordinary floating-point scan (not certified) puts the maxima at about 1.37 near 57 K (v = 0.5) and about 2.13 near 36 K (v = 0.8).
- Check: the same code gives (1.357, 1.366) at 2650 K and (1.176, 1.183) at 300 K for the source's gold model. The source reports 36 % and 1.18.

**Emulator at v = 0.5 (Theorem 2b).**

| T (K) | rule | zone temperatures (K) | T_em/T (certified) |
|---|---|---|---|
| 150 | G₂, two equal halves | 182.7, 100.9 | (1.110, 1.115) |
| 150 | G₃ | 212.0, 129.9, 93.6 | (1.177, 1.182) |
| 150 | L₄ | 259.8, 167.3, 106.1, 86.6 | (1.207, 1.212) |
| 300 | G₂, two equal halves | 365.2, 201.7 | (1.0370, 1.0400) |
| 300 | G₃ | 424.0, 259.8, 187.2 | (1.0600, 1.0630) |
| 300 | L₄ | 519.6, 334.6, 212.4, 173.2 | (1.0647, 1.0677) |

Solid-angle fractions: G₂ = 1/2, 1/2. G₃ = 5/18, 8/18, 5/18. L₄ = 1/12, 5/12, 5/12, 1/12.
At 300 K, G₃ and L₄ enclose the moving-particle value within less than 1 % of T.

**Time and path.** Relaxation time τ = C/(dP_em/dT) at T̃. The heat capacity comes from the NIST WebBook Shomate fit (α-SiC, 298–1000 K).
The density is 3160 kg/m³ (NIST). The path for one e-folding is γvcτ.

| T (K), v = 0.5 | τ (s) | path (m) |
|---|---|---|
| 300 | 0.377–0.380 | 6.53–6.57 × 10⁷ |
| 1000 | 0.200–0.201 | 3.46–3.48 × 10⁷ |

τ does not depend on the radius in the dipole limit. The universal floor (5) for 300 → 318.6 K is only 37.7 m.
In a 1 km flight at 300 K the particle would warm by only about 19 K × 1 km/65 000 km ≈ 0.3 mK [Estimate].

## 5. What an experiment needs [Estimate]

**Real flight.**
- The path is tens of thousands of kilometres at v = 0.5.
- A SiC sphere of radius 50 nm has a kinetic energy of about 0.02 J at v = 0.5.
- About 2.7×10¹⁰ hydrogen atoms per m³ would heat it as much as 300 K radiation does. For a 1 % error the density must be about 100 times lower. This uses the minimum loss 1.664 MeV cm²/g (PDG, silicon) and assumes that all lost energy stays in the sphere.

So a direct laboratory measurement with this probe is not realistic with a straight flight path.

**Stationary emulator, radius 50 nm, T = 300 K.**
- The radiative conductance is 3.1 fW/K (model).
- Stray absorbed light must stay below about 10 fW for a 1 % temperature error. This is the hardest limit. It argues for a trap without strong light on the particle.
- N₂ gas must stay below about 0.8 mPa for a 1 % conductance error (full accommodation assumed).
- Internal temperatures of levitated particles have been measured: arXiv:1801.01164 reports 1000(60) K for a silica particle. That work is not a demonstration of the accuracy needed here.

**Suggested protocol.** Use one particle and two wall settings. Setting 1 is a uniform wall at T. Setting 2 is the G₂ or G₃ pattern.
Measure the difference of the internal temperature. Repeat near 300 K and near 600 K. The model predicts opposite signs.

## 6. Open gaps

1. **The requested measurement has not been done.** The card stays open.
2. An emulator tests the radiative balance in a boosted photon field. It does not test the Lorentz transformation of a bath seen by a truly moving body.
3. The SiC numbers use one Lorentz oscillator with constant Γ. Real Γ changes with temperature. Multiphonon and impurity absorption add loss far from resonance. This matters most below about 100 K, where the resonance is frozen out. The large low-temperature shifts are therefore the least certain.
4. Real walls are not perfectly black, have gaps and mix the zones. No bound for these errors is given.
5. Strongly temperature-dependent σ may allow several steady states. Theorem 1 bounds all of them but does not count them.
6. Theorem 3 bounds the path from below. It does not rule out other probes, for example ions or molecules in storage rings. These were not studied.

## 7. Sources used

- Posed: arXiv:2204.10886 (formula (1), T/γ bound, resonance and gold models). Restated: arXiv:2501.17793.
- Earlier steady-temperature work: arXiv:1312.1468 (dipole particle), arXiv:1508.04455 (large black sphere). The black-sphere value [γ²(1+v²/3)]^(1/4) equals ⟨y⁻⁴⟩^(1/4), as (1) requires.
- f-sum rule: arXiv:2004.13132, eq. (9). SiC optics: arXiv:2305.16987, Table SI. Internal thermometry: arXiv:1801.01164.
- Constants: CODATA 2022 (NIST). SiC heat capacity: NIST WebBook (Chase 1998). SiC density: NIST Property Data Summaries (Munro 1997). Energy loss: PDG table for silicon.
