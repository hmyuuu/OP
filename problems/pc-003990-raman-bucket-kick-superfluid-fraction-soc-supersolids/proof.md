# PC-3990 — Measuring the superfluid fraction of a spin-orbit-coupled stripe supersolid with a momentum kick ("Raman-bucket" protocol)

**Status: PARTIAL RESULT.** This is a theory result. It is not an experimental result. The card asks for a protocol that experiments can run. This document gives the protocol, the theorems that connect each measured quantity to the superfluid fraction, and the predicted signal sizes. The open gaps are listed in Sec. 8.

**Relation to earlier work.** The two-fraction structure of Theorem 2 is not new. It is contained in the hydrodynamic theory of Poli, Martone, Stringari and Recati, arXiv:2604.01751 [PMSR]. Section 3.3 gives the exact dictionary and states what this document adds.

**Contributor:** Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

---

## 0. Summary of the claims

| # | Statement | Status |
|---|---|---|
| Thm 1 | Exact operator identity: a common phase twist `e^{iqx}` of a Raman-SOC gas is equal to a Galilean boost plus a shift of the two-photon detuning by `−2ħk_R q/m`. | Exact. Machine-checked (A1–A3). |
| Thm 2 | A stripe supersolid has **two** superfluid fractions along x. `f_π` holds when the stripe crystal is free to slide, so the canonical momentum is conserved. `f_L` (Leggett) holds when the crystal is held at rest relative to the Raman beams. They obey `f_L = f_π − R²/(m μ_c)`. Here `R` is the stripe drift velocity per unit kick velocity, and `μ_c` is the crystal mobility. So `f_L ≤ f_π`, with equality only if `R = 0`. | Exact, for any smooth constrained-energy function. Machine-checked (B1–B3). **Not new in content:** equivalent to the parameters `ρ_s`, `ρ_fr`, `γ` of [PMSR, Eqs. 8–11] (H1–H4). |
| Thm 2′ | Three static responses `χ̃`, `λ`, `η` at zero twist fix `f_L`, `f_π`, `R` and `μ_c`. This gives the exact relation `(1−R)²/(m μ_c) = 2E_R χ_M − (1 − f_π)`. | Exact. Machine-checked (B4–B6, E3, H5). |
| Lemma 4 | After a spin-independent kick `ħκ`, the momentum `⟨P_lab(t)⟩ = Nħκ Σ_n w_n cos ω_n t` with `w_n ≥ 0` and `Σ w_n = 1` (f-sum rule). The time-averaged plateau equals the superfluid fraction of the kicked state, within an explicit error bound. | Exact sum rule. The error bound is elementary. The identification "plateau = static constrained response" is rigorous for the linearized (Bogoliubov) dynamics. |
| Thm 3 (corrected) | Closed-form leading-order results for the Gross–Pitaevskii stripe phase, `w = ħΩ_R/4E_R → 0`: `f_π = 1 − a w²`, **`R = Γ w²` with `Γ = γ + a g̃_s`**, `m μ_c = g̃_s − b_π w²`, `f_L = 1 − a w² − Γ² w⁴/(g̃_s − b_π w²)`. | The coefficients are exact algebra, machine-checked as rational-function identities (C1–C11). The second-order parts reproduce four published results of Martone & Stringari (D1–D4). The remainder is `O(w⁴)` (formal perturbation theory). Certified GP enclosures confirm the `w → 0` limit (E4, E6). |
| Protocol | The "Raman-bucket" kick protocol (P1) measures `f_π`, `R` and `μ_c` (or `χ_M`), and from them gives `f_L` through Thm 2. The pinned variant (P2) measures `f_L` directly and gives the direct superfluidity test. | Proposal. In real-time GP the free plateau equals `f_π`, and the pinned plateau equals the static `f_L(V_0)`, both to better than 0.0005 for a small kick and long window. (Sec. 6) |

---

## 1. Model and conventions

We use a quasi-1D (or elongated 3D) Raman-coupled two-component BEC. In the frame that is rotated with the Raman phase, the single-particle Hamiltonian is

    h_rot = (p_x − ħk_R σ_z)²/2m + p_⊥²/2m + (ħΩ_R/2) σ_x + (ħδ/2) σ_z .

The interaction energy is `∫ [ g_dd n²/2 + g_ss s_z²/2 ]`. Here `n = Ψ†Ψ`, `s_z = Ψ†σ_zΨ`, `g_dd = (g + g_↑↓)/2` and `g_ss = (g − g_↑↓)/2`. This is the same functional as Martone & Stringari [MS, Eq. 6]. We write `E_R = ħ²k_R²/2m`, `w = ħΩ_R/4E_R`, `G_dd = n̄ g_dd` and `G_ss = n̄ g_ss`.

**Algebra units.** We set `ħ = m = k_R = 1`, so the energy unit is `2E_R`. Then `Ω ≡ ħΩ_R/2E_R = 2w`, `g̃_d ≡ G_dd/2E_R` and `g̃_s ≡ G_ss/2E_R`.

**Physical momentum.** The velocity operator is `∂h_rot/∂p_x = (p_x − ħk_R σ_z)/m`. So the mass current, which is also the lab-frame momentum, is `P_lab = P_rot − ħk_R S_z` with `S_z = Σσ_z`. The canonical momentum `P_rot` commutes with `H_rot` when no potential breaks translation along x. (Check A2.)

**Superfluid fraction (Leggett / Fisher–Barber–Jasnow).** Let `E(q)` be the ground-state energy with twisted boundary condition `ψ(x+L) = e^{iqL}ψ(x)`. Then `E(q) − E(0) = f_s N ħ²q²/2m + o(q²)`. Equivalently, apply `B_q = e^{iqX}` to a periodic Hamiltonian. All external fields stay at rest in the lab: the trap, the Raman beams, and any pinning lattice.

---

## 2. Theorem 1 (twist = boost + detuning shift; exact)

For every `p`, `q`, `δ`:

    h_rot(p + ħq; δ) = h_rot(p; δ − 2ħk_R q/m) + (ħq/m) p + ħ²q²/2m .

Hence, for any interaction that depends only on `n_↑(x)` and `n_↓(x)`, and for any spin-independent trap,

    B_q† H_rot(δ) B_q = H_rot(δ − 2ħk_R q/m) + (ħq/m) P_rot + N ħ²q²/2m .     (1)

*Proof.* Expand `(p + ħq − ħk_Rσ_z)² = (p − ħk_Rσ_z)² + 2ħq(p − ħk_Rσ_z) + ħ²q²`. The term `−ħ²k_R q σ_z/m` equals the change of `ħδσ_z/2` when `δ → δ − 2ħk_Rq/m`. The twist multiplies both spin components by the same phase. So `σ_x`, `n_↑` and `n_↓` are unchanged. ∎ (Checks A1, A3. Negative controls N1–N3 show that a wrong sign or a missing term is detected.)

**Consequences.**
(i) Define `Φ(δ,u) = min⟨H_rot(δ) + uP_rot⟩`. Then `E(q) = Φ(δ − 2ħk_R q/m, ħq/m) + Nħ²q²/2m`. So `f_s` depends on only two kinds of response. One is the response to the detuning. The other is the response of the conserved canonical momentum `P_rot`.
(ii) A lab-frame Raman pattern that moves at velocity `v` is the same as a detuning shift `2k_R v`. This follows from the spin rotation `e^{−ik_R v t σ_z}`. In a ring, the co-moving frame has Hamiltonian `H − vP_lab`, which equals `B_q†HB_q − Nmv²/2` with `q = −mv/ħ`. So a Raman frequency ramp is a Leggett "rotating bucket" in which the Raman field is the bucket wall. But `P_rot` is conserved during the ramp. For a stripe phase, therefore, the state reached by the ramp is the constrained state of Theorem 2, not the Leggett state.

---

## 3. Theorem 2 (two superfluid fractions of a stripe supersolid; exact)

### 3.1 Statement and proof

Let `e(q, π)` be the minimal energy per particle at twist `q` with the canonical momentum per particle fixed: `⟨P_rot⟩/N − ħq = π`. This is the "crystal momentum". In the stripe phase it is carried by the imbalance between the `+k_1` and `−k_1` components, so it is not fixed by the winding number. Assume `e` is `C²` near `(0,0)`, `∂_π e(0,0) = 0`, and `e_ππ > 0` (local stability). Define:

* `f_π := (m/ħ²) e_qq` — the superfluid fraction **at fixed crystal momentum**.
* `f_L := (m/ħ²) d²/dq² min_π e(q,π)` — the **Leggett** fraction. The crystal relaxes to rest relative to the Raman beams.
* `V(q,π) := ∂e/∂π` — the stripe drift velocity. The constrained minimizer is a stationary state of `H − V P_rot`. Since `P_rot` commutes with `H`, the state is a pattern that travels at velocity `V`: `Ψ(x,t) = e^{−iμt}Ψ_0(x − Vt)`. This is the traveling stripe state of [MSh].
* `R := V/(ħq/m)` at `π = 0`. This is the drift velocity of the stripes per unit kick velocity.
* `μ_c := ∂V/∂π` — the crystal mobility (the inverse crystal mass per particle).

Then

    f_L = f_π − R² / (m μ_c) ,  so  f_L ≤ f_π , with equality iff R = 0 .     (2)

*Proof.* This is the Schur complement of the 2×2 Hessian of `e` at `(0,0)`: `min_π[½(e_qq q² + 2e_qπ qπ + e_ππ π²)] = ½(e_qq − e_qπ²/e_ππ) q²`. Also `e_qπ = ∂V/∂q = (ħ/m) R` and `e_ππ = μ_c`. ∎ (Checks B1–B3, N7, N12.)

**Physical meaning.** In a Galilean-invariant supersolid without pinning, a kick makes the whole system move together. In a Raman-SOC stripe phase, the Raman field takes up momentum through spin flips, each flip transferring `2ħk_R`. So the gas does not move as a whole. Two channels decide how much momentum stays after a kick. In the first, the internal (spin/Raman) degrees of freedom adjust: this is `1 − f_π`. In the second, the stripe crystal drifts relative to the Raman beams: this is `f_π − f_L`. If the crystal is held, the crystal momentum relaxes to zero, and the extra normal fraction `R²/(mμ_c)` appears.

### 3.2 Theorem 2′ (three static responses; exact)

Algebra units, momenta per particle. Let `F(h,V) = min⟨H − hS_z − VP_rot⟩/N` at `q = 0`. Write its quadratic part as `−½(χ̃h² + 2λhV + ηV²)`. So `χ̃ = ∂s/∂h`, `λ = ∂s/∂V = ∂p/∂h` and `η = ∂p/∂V`, with `s = ⟨σ_z⟩` and `p = ⟨P_rot⟩/N`. In physical units `χ̃ = 2E_R χ_M`, where `χ_M` is the magnetic susceptibility per particle of [MS, Eq. 54]. Then

    f_L = 1 − χ̃ + 2λ − η ,   f_π = 1 − χ̃ + λ²/η ,   R = 1 − λ/η ,   m μ_c = 1/η .

*Proof.* By Theorem 1, a twist adds `−qσ_z + qp + q²/2` per particle. So the twisted energy with the same sources is `W(q,h,V) = q²/2 + F(h+q, V−q)`. Set `h = V = 0`: this gives `f_L`. At `h = 0`, `π = −∂W/∂V = ηV − (η−λ)q`. The condition `π = 0` gives `R`, and `q = 0` gives `μ_c`. Eliminating `V` at `π = 0` gives `f_π`. ∎ (Checks B4–B6, E3, N23.)

Two consequences:

* **Exact susceptibility relation.** `(1−R)²/(m μ_c) = χ̃ − (1−f_π)`. Hence

      f_L = f_π − R² [2E_R χ_M − (1 − f_π)] / (1−R)² .     (2')

  So `f_L` follows from three measurable numbers, `f_π`, `R` and `χ_M`, without perturbation theory (check H5). The first version of this document used `1/(mμ_c) ≃ 2E_R k̃_1² χ_M`, with `k̃_1 = k_1/k_R`. That holds only for `w → 0`. At `G_dd = 1.2E_R`, `G_ss = 0.32E_R`, `w² = 0.3` it is wrong by 31% (`k̃_1²χ̃ mμ_c = 0.69`; check N22).
* **Map from fixed `s` to fixed `π`.** Let `e(q,s)` be the minimal energy at twist `q` and spin polarization `s`, with `A = e_qq`, `B = e_qs`, `C = e_ss`. Then `C = 1/χ̃` and `λ = χ̃(1+B)`. Since `f_L = A − B²/C`, we get

      1/(m μ_c) = (1+B)²/C + (1−A) ,   R/(m μ_c) = B(1+B)/C + (1−A) .     (2'')

  Section 5 uses this map. `R` is **not** equal to `e_qs`: it contains the extra term `(1−A)C`.

### 3.3 Comparison with Poli, Martone, Stringari and Recati (arXiv:2604.01751)

[PMSR] treat sound in stripe phases by hydrodynamics. For the SOC case they write, with the lasers at rest,

    δj_x = ρ_s δv_s + ρ_fr δv_fr                                       [PMSR Eq. 8]
    ρ_n = ρ_fr + ρ_laser ,   ρ_s + ρ_fr + ρ_laser = ρ_0                 [PMSR Eq. 9]
    ħk_R δs_z = ρ_laser δv_s + (γ_P−1) ρ_fr δv_fr ,   δg_x = δj_x + ħk_R δs_z
    ν = (ρ_s + ρ_fr/γ_P)/ρ_0                                           [below PMSR Eq. 10]

Here `g_x` is the conserved canonical momentum and `v_fr` is the fringe velocity. We write `γ_P` for their `γ`, because `γ` is used in Sec. 5. The parameter `ν` rescales the compressibility along x in their linearized equations (10) and sound velocities (11).

In our variables `j = f_π q + Rπ`, `g = q + π` and `V = Rq + mμ_c π`. Eliminate `π` in favour of `V`. The result has exactly their form, with

    ρ_s/ρ_0 = f_L ,   ρ_fr/ρ_0 = R/(m μ_c) ,   γ_P = 1/R ,   ν = f_π .     (6)

So `ν = (ρ_s + ρ_fr/γ_P)/ρ_0` **is** Eq. (2). (Exact checks H1, H2.) Their End Matter response formulas for `ρ_fr` and `ρ_laser` are `η − λ` and `χ̃ − λ` in Sec. 3.2.

**Numbers.** Their Fig. 3 uses `ħΩ_R = 2E_R`, `G_dd = 1.2E_R`, `G_ss = 0.32E_R`, i.e. `w² = 0.25`:

| | `ρ_s/ρ_0` = f_L | `ρ_fr/ρ_0` = R/(mμ_c) | `γ_P` = 1/R | `ν` = f_π |
|---|---|---|---|---|
| [PMSR] Fig. 3 | 0.82 | 0.42 | 24.2 | 0.837 (from the rounded values) |
| this work, GP, harmonics up to `±3k_1` | 0.8224 | 0.4183 | 24.19 | 0.8397 |
| this work, GP, harmonics up to `±9k_1` (converged) | 0.8223 | 0.4138 | 24.40 | 0.8392 |

With harmonics up to `±3k_1` every printed digit is reproduced (H3). The converged values differ from the printed ones by less than 2% (H4). [PMSR] do not state their harmonic cutoff, so a cutoff difference is only a possible explanation of the 1% differences.

**What is not new here.** The existence of two density fractions, one at fixed fringe velocity and one at fixed canonical momentum; their relation, Eq. (2); and the role of the fringe velocity as an independent variable. These belong to [PMSR]. We found them by another route and did not cite that paper in the first version. The detuning (Doppler) picture of moving lasers is also in [PMSR, End Matter] and [MSh].

**What this document adds to [PMSR].**
1. A short derivation of the structure from one constrained energy `e(q,π)`. [PMSR] defer the derivation of their equations to a paper in preparation.
2. The exact relation (2') between `f_π`, `R`, `μ_c` and `χ_M`. In their variables it reads `(γ_P−1)ρ_fr/ρ_0 = [2E_Rχ_M − (1−ν)]/(1−1/γ_P)`. [PMSR] give `(γ_P−1)ρ_fr/ρ_0 = 2k_1E_Rχ/k_R` for `Ω_R → 0`, and say that it holds approximately if the system is not too close to the transition. At the Fig. 3 point the left side is 9.68 and the approximate right side is 8.41.
3. Closed-form weak-coupling expressions (Theorem 3). They give `1/γ_P = Γw²` and `ρ_fr/ρ_0 = Γw²/(g̃_s − b_π w²)`. [PMSR] say that the parameters can be calculated "semianalytically", and report values at one point.
4. An operational meaning and a measurement proposal: `ν` is the plateau of the momentum after a uniform spin-independent kick of free stripes, and `ρ_s/ρ_0` is the plateau with pinned stripes (Lemma 4, Secs. 6–7). [PMSR] discuss sound, not a kick.

These four points are "new" only as far as our literature search shows. The search covered [PMSR], [MS], [MSh], [Zh], [LCZZ], the 2026 reviews arXiv:2608.08121 and arXiv:2608.10722, and keyword searches.

---

## 4. Lemma 4 (kick response, f-sum rule and plateau)

Let `X = Σ_i x_i`. Then `[X,[H,X]] = −Nħ²/m`, exactly, for any trap, Raman term and density-dependent interaction, because `X` commutes with all terms except `p²/2m`. Apply a spin-independent impulse `e^{iκX}` to the ground state `|0⟩`. In linear response:

    ⟨P_lab(t)⟩ = Nħκ Σ_n w_n cos ω_n t ,   w_n = 2m ω_n |⟨n|X|0⟩|²/(Nħ) ≥ 0 ,   Σ_n w_n = 1 .     (3)

Exact consequences:

* At `t = 0⁺` the full momentum `Nħκ` is present.
* `d⟨X⟩/dt = ⟨P_lab⟩/m` (Ehrenfest). So the plateau can be read either from spin-resolved time-of-flight (bare momenta after the Raman beams are switched off) or from the centre-of-mass velocity.
* **Window bound.** Average over `[T_1, T_2]` with `T = T_2 − T_1`. Each mode with `ω_n ≥ ω_gap` contributes at most `w_n·2/(ω_gap T)`. Each mode with `ω_n ≤ ω_low` deviates from 1 by at most `w_n (ω_low T_2)²/2`. So

      |P̄/(Nħκ) − F_low| ≤ (1 − F_low)·2/(ω_gap T) + F_low (ω_low T_2)²/2 ,   F_low := Σ_{ω_n<ω_gap} w_n .     (4)

  (Check F1 evaluates this bound for an example design: `ω_gap = 2π×14 kHz`, `ω_x = 2π×20 Hz`, window `[0, 2 ms]`. The bound is 0.028.)
* **Plateau = superfluid fraction.** The static twist response is `1 − f = (1/Nm) Σ_n 2|⟨n|P_lab|0⟩|²/(E_n−E_0)`, where the sum runs over the states that relax under the stated constraint. `⟨n|P_lab|0⟩ = imω_n⟨n|X|0⟩`, so each term is `w_n`. Hence `F_low = 1 − Σ_{gapped} w_n = f`. Here `f` is the fraction that belongs to the constraint that the slow dynamics actually respects. In a stripe phase without pinning, `P_rot` is conserved, so the plateau is **`f_π`**. A pinning lattice at rest in the lab, with its minima on the density maxima, removes the sliding zero mode. That mode becomes an oscillation of the crystal in the pin, with a finite frequency `ω_pin`. For a window `T ≫ 1/ω_pin` it averages out like every other gapped mode. The plateau is then the static **`f_L(V_0)` at every finite `V_0`**, and `f_L(V_0) → f_L` as `V_0 → 0⁺`. The order matters: `T → ∞` first, then `V_0 → 0`. In the intermediate window `1/ω_gap ≪ T ≪ 1/ω_pin` the plateau is still close to `f_π`. Sec. 6c confirms this.

  For the linearized GP (Bogoliubov) dynamics, this is a rigorous statement about a finite-dimensional linear Hamiltonian system. The time average of a linear observable equals its value at the minimizer that is constrained by the conserved quantities, plus the contribution of the zero modes. The zero mode here is stripe drift, and it does not change `P_lab` because of translation covariance.

---

## 5. Theorem 3 (stripe phase: closed-form leading order)

### 5.1 Setup
At `Ω = 0`, the stripe state has spin ↑ at `+k` with weight `(1+s)/2` and spin ↓ at `−k` with weight `(1−s)/2`. We apply the twist `q` and lock `k = k_1` (the number of stripes is fixed). To first order in `Ω`, four new components appear: ↑ at `−k` (`α`) and ↓ at `+k` (`β`), from the Raman coupling; ↑ at `+3k` (`z`) and ↓ at `−3k` (`w`), from scattering by the interaction off the `O(Ω)` density wave. No other component appears at this order. With the normalization and the total polarization `s = ⟨σ_z⟩` imposed as constraints, the second-order energy is the minimum of a quadratic form:

    Q = ½ yᵀ H y + Ω bᵀ y ,   b = (B, 0, A, 0) ,
    H = D + 2g̃_d u uᵀ + 2g̃_s v vᵀ ,  u = (A,A,B,B) ,  v = (A,A,−B,−B) ,
    D = 2·diag( 2k(1−q), 2k(q+2k−1), 2k(q+1), 2k(2k−1−q) ) ,   A,B = √((1±s)/2) .

So `e(q,s,k) = [(q+k−1)²(1+s) + (q−k+1)²(1−s)]/4 + g̃_s s²/2 − (Ω²/2) bᵀH⁻¹b + O(Ω⁴)`.

### 5.2 Results (all exact rational functions)
Write `Q/Ω²` near `(q,s,k) = (0,0,1)`:

    Q_0   = −(g̃_d+2)/(16(g̃_d+1))
    Q_qq  = −(g̃_d²+2g̃_d+g̃_s+2)/(8(g̃_d+1)²(g̃_s+1))
    Q_ss  = −g̃_d(g̃_d+g̃_s+1)/(8(g̃_d+1)²(g̃_s+1))
    Q_qs  = (g̃_d+g̃_s+1)/(8(g̃_d+1)(g̃_s+1))
    ∂_kQ  = (g̃_d²+g̃_d+1)/(8(g̃_d+1)²)            ⇒ k_1 = 1 − 4w² ∂_kQ
    |n_1| = Ω/(4(1+g̃_d))                          ⇒ contrast C = w/(1+g̃_d)

The terms linear in `q` or in `s` vanish (parity combined with spin flip). With `Ω² = 4w²`, define

    a = (g̃_d²+2g̃_d+g̃_s+2)/(2(1+g̃_d)²(1+g̃_s)) ,
    b = g̃_d(1+g̃_d+g̃_s)/(2(1+g̃_d)²(1+g̃_s)) ,
    γ = g̃_d(1−g̃_dg̃_s)/(2(1+g̃_d)²(1+g̃_s)) .

Then, at fixed `s`, `e_qq = 1 − a w²`, `e_ss = g̃_s − b w²` and `e_qs = γ w²`. The last one uses `e_qs = κ + Ω²Q_qs` with `κ = k_1 − 1 = −Ω² ∂_kQ`.

**From fixed `s` to fixed `π` (corrected step).** The canonical momentum is

    π = k s + 2k(−α² + z² + β² − w²) ,

because the small components sit at momenta `∓k`, `±3k`. The second term is `O(Ω²)` and depends on `q`. The first version of this document wrote `π = k_1 s + O(Ω²)`, dropped the `q`-dependent part, and concluded `R = γw²`. That is wrong unless `g̃_s → 0`: a shift `δs = O(w²)q` at fixed `π` costs the energy `g̃_s s δs`, which adds a term `g̃_s·O(w²) qπ` to `e(q,π)`. We correct it in two independent ways.

*Route 1 (exact map).* Insert `A = 1 − aw²`, `B = γw²`, `C = g̃_s − bw²` in Eq. (2''):

    Γ   = γ + a g̃_s = (g̃_d + 2g̃_dg̃_s + 2g̃_s + g̃_s²) / (2(1+g̃_d)²(1+g̃_s)) ,
    b_π = b + 2γg̃_s + a g̃_s²
        = (g̃_d + g̃_d² + 3g̃_dg̃_s + 2g̃_dg̃_s² + 2g̃_s² + g̃_s³ − g̃_d²g̃_s²) / (2(1+g̃_d)²(1+g̃_s)) .

*Route 2 (direct).* Eliminate `s` with the full constraint. To `O(Ω²)` this replaces `D` by `D − 4g̃_sπ·diag(−1,1,1,−1)`, which is the Doppler shift `−Vp` with `V = g̃_sπ`. Expanding `e(q,π)` gives `R = 4w²(Q_qπ − ∂_kQ)` and `mμ_c = g̃_s + 4w²(Q_ππ + 2g̃_s∂_kQ)`. The result is the same `Γ` and `b_π` (checks C8–C10; `scratch/pert.py`).

**Result:**

    f_π   = 1 − a w² + O(w⁴) ,
    R     = Γ w² (1 + O(w²)) ,
    m μ_c = g̃_s − b_π w² + O(w⁴) ,
    f_L   = 1 − a w² − Γ² w⁴ /(g̃_s − b_π w²) + O(w⁴) ,
    f_π − f_L = Γ² w⁴ /(g̃_s − b_π w²) (1 + O(w²)) .     (5)

*Validity.* Eq. (5) holds for `w → 0` at fixed `g̃_s`, and also for `g̃_s = O(w²)` at a fixed relative distance from the spinodal. In the first case the crystal term is itself `O(w⁴)`: it is the leading value of the split `f_π − f_L`, but it does not improve the order of `f_L`. In the second case it is `O(w²)`.

*What changes and what does not.* For `g̃_s = O(w²)`, `Γ − γ = a g̃_s = O(w²)`, so the submitted `R = γw²` is correct at leading order only in that limit. At `(g̃_d, g̃_s) = (0.6, 0.16)`, `Γ/γ = 237/113 = 2.097`. The submitted formula `f_L = 1 − aw² − γ²w⁴/(g̃_s − bw²)` differs from (5) only at `O(w⁴)`. Both agree with GP at small `w` (check E7). The form (5) is closer to GP at larger `w` (Sec. 6a).

The value `f_π` has no `1/g̃_s` term, because the constraint `π = 0` fixes `s = O(w²q)`, which contributes only at `O(w⁴)`.

### 5.3 How the algebra is certified
`verify_all.py` computes `bᵀH⁻¹b` exactly. It uses the Woodbury formula with truncated power series in `(q, s, κ)` and Fraction coefficients, on an 8×8 grid of rational `(g̃_d, g̃_s)`. Only the products `A² = (1+s)/2`, `B² = (1−s)/2` and `AB = ½√(1−s²)` enter, so all arithmetic is rational.

**Why the grid gives an identity.** `H` is `D` plus two rank-one terms. So `det H` and every entry of `adj H` are affine in `g̃_d` and in `g̃_s` separately (matrix-determinant lemma). A Taylor coefficient of order ≤ 2 of `bᵀ adj(H) b / det H` is therefore `poly/det(H_0)³`, where `poly` has degree ≤ 3 in each variable. For each closed form `N_c/D_c` the numerator and denominator have degree ≤ (2,1). So `poly·D_c − N_c·det(H_0)³` is a polynomial of degree ≤ 5 in `g̃_d` and ≤ 4 in `g̃_s`. It vanishes on an 8×8 grid on which `det H_0 · D_c ≠ 0`. Hence it is identically zero. For the contrast we compare squares, which also stays within the bound.

For route 2, treat `t = g̃_sπ` as an extra expansion variable. The multi-affine property and the bound on `poly` are unchanged. Each power of `t` adds one power of `g̃_s`, at most two. So the difference polynomial has degree ≤ 5 in `g̃_d` and ≤ 6 in `g̃_s`, and the 8×8 grid is still sufficient. C10 compares polynomials of degree ≤ 3 over a common denominator.

### 5.4 Cross-checks with published second-order results (exact rational identities)
* **D1.** Martone & Stringari give `ρ_s^x/ρ = c_{d,x}²/c_{d,⊥}²` [MS Eqs. 44a, 45a, 60]. To `O(w²)` this equals `1 − a w²`. So our `f_π` (= `f_L` at this order) reproduces their superfluid density.
* **D2.** `χ = 1/e_ss = 1/(g̃_s − b w²)` reproduces their magnetic susceptibility [MS Eq. 54] to `O(w²)`.
* **D3, D4.** `k_1` and the contrast `C` reproduce [MS Eqs. 21, 18].
* **N6.** The two-harmonic (Li–Pitaevskii–Stringari type) ansatz without the `±3k` components gives contrast `Ω/(2+g̃_d)`. This does **not** reproduce MS Eq. 18. The `±3k` harmonics enter at `O(Ω)` and are required.

### 5.5 What Theorem 3 adds to second-order perturbation theory
The second-order expansion (fixed `G`, `Ω → 0`) of MS gives `f = 1 − a w²` for both fractions. For small `g_ss`, however, the stripe phase exists only for `w² ≲ 2g̃_s/g̃_d` [MS Eq. 7]. In that window, `w⁴/g̃_s = O(w²)`. The **crystal channel** `Γ²w⁴/(g̃_s − b_π w²)` is then of the same order as the term `a w²`, and second-order perturbation theory misses it. (The numerical parameters of [PMSR] contain it, since they use the full GP state. The closed form is what we add.) At the stripe/plane-wave point with `g̃_s → 0`, where `Γ → γ` and `b_π → b`, the ratio of the crystal channel to the plane-wave-type channel is exactly

    1/((1+g̃_d)(g̃_d²+2g̃_d+2))     (check E8)

This is 1/2 as `g̃_d → 0` and 0.22 at `g̃_d = 0.2`. At leading order the channel diverges at `w² = g̃_s/b_π`, which marks the local instability of the stripes against spin polarization.

---

## 6. Numerical evidence

Part (a) and the static column of part (c) are certified in `verify_all.py` (sections E and P). For each parameter set, an interval-Newton test proves that the GP functional truncated at harmonics `|p| ≤ 9` has a unique stationary state in a small box, and encloses `f_L`, `f_π`, `R`, `mμ_c` and `χ̃` rigorously. `Ω = 2w` enters as a rational number accurate to 10⁻³⁰. The real-time results are floating point and are not part of the verifier. All scripts are in `scratch/` (they need numpy and scipy; `pert.py` needs sympy): `gpstatic.py` (Newton solver and all tables), `gpnum.py` and `gpnum2.py` (separate BFGS solver with finite-difference Hessians), `pinstatic.py` and `pinschur.py` (static pin), `modes.py` (linear-response mode sum), `rt.py` (real time), `pert.py` (Theorem 3 coefficients).

**(a) Static GP against Eq. (5).**

| w², g̃_d, g̃_s | f_L GP | f_L Eq. 5 | f_π GP | f_π Eq. 5 | R GP | R Eq. 5 | R_GP/(γw²) |
|---|---|---|---|---|---|---|---|
| 0.0025, 0.6, 0.004 | 0.99824 | 0.99824 | 0.99827 | 0.99827 | 0.000298 | 0.000298 | 1.022 |
| 0.0009, 0.5, 0.0004 | 0.99931 | 0.99931 | 0.99935 | 0.99935 | 0.000100 | 0.000100 | 1.002 |
| 0.04, 0.2, 0.01 | 0.96493 | 0.96487 | 0.96635 | 0.96631 | 0.003042 | 0.003082 | 1.108 |
| 0.08, 0.2, 0.01 | 0.92001 | 0.92085 | 0.93274 | 0.93262 | 0.005999 | 0.006163 | 1.093 |
| 0.0001, 0.6, 0.16 | 0.99994 | 0.99994 | 0.99994 | 0.99994 | 0.0000192 | 0.0000192 | **2.097** |
| 0.01, 0.6, 0.16 | 0.99371 | 0.99371 | 0.99374 | 0.99374 | 0.001906 | 0.001915 | 2.087 |
| 0.10, 0.6, 0.16 | 0.93476 | 0.93470 | 0.93717 | 0.93737 | 0.018173 | 0.019154 | 1.990 |
| 0.30, 0.6, 0.16 | 0.77801 | 0.77662 | 0.80396 | 0.81210 | **0.046944** | 0.057462 | 1.713 |

The last column compares with the submitted `R = γw²`. As `w → 0` it tends to `Γ/γ`, which is 2.097 at `(0.6, 0.16)` and 1.123 at `(0.2, 0.01)`. So the submitted law fails at finite `g̃_s`, and the corrected law `R = Γw²` holds (check E4; negative control N13). In rows 1–2 the crystal term is visible and Eq. (5) matches GP to 5 digits. At `w² = 0.3` the `O(w²)` relative corrections reduce `R` from 0.057 to 0.047.

**(b) Real-time GP of the kick protocol (free stripes).** Parameters: `g̃_d = 0.2`, `g̃_s = 0.01`, `w² = 0.08`. We use split-step evolution. A uniform kick `e^{iκx}` keeps the state periodic up to a twist, so one stripe period is enough and `κ` can be made small. We also run the ring of 32 stripes of the first version, where `κ = 2π/L = 0.0603k_R` (one winding). Times are in units of `ħ/2E_R`.

| run | window | plateau `⟨P_lab⟩/(Nħκ)` | stripe drift `V/(ħκ/m)` |
|---|---|---|---|
| unit cell, `κ = 0.002` | [20, 4000] | 0.9328 | 0.00600 |
| ring, 32 stripes, `κ = 0.0603` | [20, 400] | 0.9321 | 0.00614 |
| static GP | — | `f_π` = 0.93274 | `R` = 0.005999 |

The plateau is `f_π`, not `f_L = 0.9200`. The measured drift equals the static `R` to three digits. The first version compared the drift with `γw² = 0.0055` and called the 10% difference a higher-order effect. Most of it was the missing term in `Γ`: Eq. (5) gives `Γw² = 0.0062`.

**(c) Pinned variant (P2).** Same parameters, plus `−|V_0| cos(2k_1x)` (energies in units of `2E_R`), attractive at a density maximum.

*Correction.* In the first version, `rt.py` placed the pin on a density maximum. The static scripts `pinstatic.py` and `pinschur.py` did not. Their initial state had `n_{2k} < 0`, a density **minimum** at `x = 0`, where `V_0 < 0` puts the potential minimum. That state is stationary by symmetry, but it is not the pinned ground state. Moving the crystal by `x` changes the pin energy by `−|V_0| n_{2k}(cos 2k_1x − 1)`, which is negative for `n_{2k} < 0`. So it is unstable against sliding, and it lies higher in energy (check P3). The reported values 0.9117 and 0.8278 belong to that state. The scripts now start from a density maximum and assert `n_{2k} > 0`.

| pin depth | static `f_L(V_0)` (certified) | plateau, `κ = 0.002`, [20, 4000] | same, [20, 12000] | mode sum for the same two windows | plateau, ring, `κ = 0.0603`, [20, 4000] | `2π/ω_pin` |
|---|---|---|---|---|---|---|
| 0.003 | 0.92095 | 0.92224 | 0.92071 | 0.92221, 0.92068 | — | 3065 |
| 0.01 | **0.92207** | 0.92157 | 0.92214 | 0.92154, 0.92211 | 0.9196 | 1489 |
| 0.02 | **0.92224** | 0.92245 | 0.92227 | 0.92241, 0.92224 | 0.9209 | 921 |

* The static values change by only 0.001–0.002 from `f_L(0) = 0.9200`. The rapid fall with `V_0` was an artifact of the wrong pin position.
* For a small kick and the long window, the plateau equals `f_L(V_0)` to 0.0003.
* The remaining differences are explained. `modes.py` diagonalizes the linearized GP equation. The pinned crystal oscillates at `ω_pin` with f-sum weight 0.011, 0.009 and 0.007. The finite window averages it incompletely, and the mode sum predicts the simulated plateau to 5×10⁻⁵.
* The ring values 0.9196 and 0.9209 are those of the first version. They lie 0.0025 and 0.0013 below `f_L(V_0)`. The finite kick `κ = 0.06k_R` accounts for 0.0019 and 0.0015 of this. The window accounts for the rest (0.0005, and −0.0002). Their closeness to `f_L(0) = 0.9200` was partly accidental.
* With the pin, the mean stripe drift falls below `10⁻⁴ ħκ/m` for `|V_0| ≥ 0.01`.

So there is no discrepancy between the pinned plateau and the static `f_L(V_0)`, and no anomalous soft mode is needed. The statements to that effect in the first version are withdrawn. The smallest Hessian eigenvalue at fixed crystal position rises with the pin, from 0.0105 to 0.0198 at `|V_0| = 0.02`; it does not fall. The separation of the two fractions, 0.933 for free stripes and 0.922 for pinned stripes, stands.

*Numerical note.* For the 32-stripe ring the time step must satisfy `dt·ħk_max²/2m < π`. Otherwise the split-step scheme shows a resonance instability at long times. The runs above use 16 points per stripe and `dt = 0.02`.

---

## 7. The protocol

### P1 — "Raman-bucket" kick (free stripes): measures f_π, R, χ_M; gives f_L through Eq. (2')
1. Prepare the stripe phase in an elongated trap, with `ω_x ≪ ω_⊥` and many stripes along x.
2. Apply a short spin-independent impulse `ħκ` along x, with `κ ≪ k_1`. Examples: a short pulse of a far-detuned potential gradient, or a sudden displacement of the dipole trap. The impulse multiplies both spin states by `e^{iκx}`.
3. Measure `⟨P_lab(t)⟩` in the window `2π/ω_gap ≪ t ≪ 2π/ω_x`. Use spin-resolved TOF after a fast Raman switch-off, or the centre-of-mass velocity. The plateau divided by `Nħκ` is `f_π` (Lemma 4; Eq. (4) gives the error).
4. In the same shots, measure the stripe drift velocity `V`. Possible methods: the phase of a Bragg-diffracted beam at `2k_1` (as proposed for traveling stripes in [MSh]), or the phase of the in-situ density modulation. Then `R = V/(ħκ/m)`.
5. Measure the static magnetic susceptibility `χ_M` from the detuning response of `⟨σ_z⟩`.
6. Compute `f_L` from the exact Eq. (2'). As a cross-check, prepare a traveling stripe with spin imbalance `s` and no kick. Its velocity obeys `s/V = (1−R)/(mμ_c)` in algebra units (Sec. 3.2), which gives `μ_c` directly.

### P2 — pinned kick (direct superfluidity test)
Add a weak spin-independent lattice with wavevector `2k_1`, at rest in the lab. It pins the stripes. Its potential minima must sit on the density maxima. This registration must be prepared or checked, for example by Bragg phase: a crystal placed on a potential maximum is unstable (Sec. 6c). Repeat steps 2–3. The averaging window must cover several periods `2π/ω_pin` of the pinned-crystal oscillation. A shorter window returns a value between `f_π` and `f_L(V_0)`. The Raman field and the pin together form a container at rest. A normal component is stopped by this container. The fraction that keeps flowing after the crystal and the spin modes have relaxed is `f_L(V_0)`, which tends to `f_L` as `V_0 → 0⁺`.

**The superfluidity test.** Below `T_c` the plateau is nonzero and persists. Above `T_c`, and for collision times shorter than the window, the momentum relaxes to the container. A nonzero persistent plateau through a container at rest is Leggett's criterion, so it is a direct test of superfluidity. It does not rely on a collective-mode frequency.

### Expected signals (verifier section E; corrected)
"GP" is the certified static GP value. "LO" is Eq. (5).

| set | `w²` | f_π GP (LO) | f_L GP (LO) | f_π − f_L GP (LO) | R GP (LO) |
|---|---|---|---|---|---|
| `G_dd = 1.2E_R`, `G_ss = 0.32E_R` | 0.10 | 0.937 (0.937) | 0.935 (0.935) | 0.0024 (0.0027) | 0.0182 (0.0192) |
| same | 0.20 | 0.873 (0.875) | 0.862 (0.862) | 0.0103 (0.0127) | 0.0341 (0.0383) |
| same | 0.30 | 0.804 (0.812) | 0.778 (0.777) | 0.0259 (0.0355) | 0.0469 (0.0575) |
| `G_dd = 0.4E_R`, `G_ss = 0.02E_R` | 0.04 | 0.966 (0.966) | 0.965 (0.965) | 0.0014 (0.0014) | 0.0030 (0.0031) |
| same | 0.08 | 0.933 (0.933) | 0.920 (0.921) | 0.0127 (0.0118) | 0.0060 (0.0062) |

* At `G_ss = 0.32E_R`, `w² = 0.3`, the Raman field takes up about 20% of the momentum. The split `f_π − f_L` is 0.026. The first version gave 0.007 and `R = 0.027` at leading order; both were wrong. The Leggett bound computed from the GP density is 0.94, much higher.
* For a kick velocity of 1 mm/s, the stripes drift at 47 µm/s in this case, and at 6.0 µm/s for `G_ss = 0.02E_R`, `w² = 0.08`. For a stripe period of 0.4 µm that is one period in 8.5 ms and 67 ms.
* For design work at `w² ≳ 0.1`, use the GP values. The LO values of `R` and of the split are 5–40% too large there for `G_ss = 0.32E_R`.
* For ⁸⁷Rb-like parameters (`g_ss/g_dd ≈ 2.5×10⁻³`), `w_c² ≈ 2g̃_s/g̃_d ≈ 0.005`, so `1 − f ≲ 0.5%`. Such a signal is probably too small to measure. A large `g_ss` is needed, as in Feshbach-tuned mixtures or superlattice pseudo-spin.

---

## 8. Open gaps (stated plainly)
1. **No experiment.** The card marks the problem as "needs experiment". This is a protocol and its theory. It is not a measurement.
2. **Theorem 3 is formal perturbation theory.** The `O(w⁴)` remainder has no rigorous bound. The second-order coefficients are exact algebra. The leading-order structure is supported by four published cross-checks and by brute-force GP. The large-`w` LO values in the signal table are therefore estimates; the GP values do not rely on this expansion. The GP enclosures are rigorous for the functional truncated at `|p| ≤ 9`. The truncation error is estimated by comparing cutoffs (E9), not bounded.
3. **Mean field.** All stripe-phase numbers are Gross–Pitaevskii, at `T = 0`. Quantum depletion and thermal effects are not included. Theorems 1, 2 and Lemma 4 hold beyond mean field, given their stated smoothness, stability and spectral-gap assumptions.
4. **Trap effects.** Lemma 4 assumes a separation of time scales, `ω_gap ≫ 1/T ≫ ω_x`. The trap-averaged plateau is a density-weighted average of the local `f`. Reading it as a local-density average is a local-density approximation and is not proven here. The free sliding of the stripes in a harmonic trap is also assumed, not proven.
5. **P2 time scales.** The pinned plateau equals the static `f_L(V_0)` in linear response and in our simulations (Sec. 6c). The earlier "unresolved discrepancy" is withdrawn. The practical limit is time. For the simulated set, `2π/ω_pin` is 1489 `ħ/2E_R` at `|V_0| = 0.01` and 921 `ħ/2E_R` at `|V_0| = 0.02`. For `E_R/h = 3.5 kHz` that is 34 ms and 21 ms. The window must be several times longer, and still short compared with the trap period. This needs a very weak axial trap or a deeper pin. We simulated one parameter set, in a ring, without a trap.
6. **Kick technique.** We do not give a detailed experimental design for a spin-independent impulse that is uniform over the cloud.

## References
* [PMSR] E. Poli, G. I. Martone, S. Stringari and A. Recati, *Sound propagation in striped supersolid cold gases at zero temperature*, arXiv:2604.01751 (2026).
* [MS] G. I. Martone and S. Stringari, *Supersolid phase of a spin-orbit-coupled Bose-Einstein condensate: a perturbation approach*, SciPost Phys. 11, 092 (2021), arXiv:2107.06425.
* [MSh] G. I. Martone and G. V. Shlyapnikov, *Traveling supersolid stripe patterns in spin-orbit-coupled Bose-Einstein condensates*, Phys. Rev. A 113, 013331 (2026), arXiv:2506.07322.
* [Zh] Y.-C. Zhang, Z.-Q. Yu, T. K. Ng, S. Zhang, L. Pitaevskii, S. Stringari, *Superfluid density of a spin-orbit-coupled Bose gas*, Phys. Rev. A 94, 033635 (2016), arXiv:1605.02136.
* [LCZZ] H. Lyu, Y. Chen, Q. Zhu and Y. Zhang, *Supercurrent-carrying supersolid in spin-orbit-coupled Bose-Einstein condensates*, arXiv:2311.13786.
* A. J. Leggett, Phys. Rev. Lett. 25, 1543 (1970); J. Stat. Phys. 93, 927 (1998).
* S. Hirthe and L. Tarruell, *Bosonic quantum mixtures with competing interactions*, arXiv:2603.17745 (source that poses the problem).
* G. Biagioni et al., Nature 629, 773 (2024) (Josephson measurement of the superfluid fraction in dipolar supersolids).
