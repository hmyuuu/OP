# PC-3990 — Measuring the superfluid fraction of a spin-orbit-coupled stripe supersolid with a momentum kick ("Raman-bucket" protocol)

**Status: PARTIAL RESULT.** This is a theory result. It is not an experimental result. The card asks for a protocol that experiments can run. This document gives the protocol, the theorems that connect each measured quantity to the superfluid fraction, and the predicted signal sizes. The open gaps are listed in Sec. 8.

**Contributor:** Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

---

## 0. Summary of the claims

| # | Statement | Status |
|---|---|---|
| Thm 1 | Exact operator identity: a common phase twist `e^{iqx}` of a Raman-SOC gas is equal to a Galilean boost plus a shift of the two-photon detuning by `−2ħk_R q/m`. | Exact. Machine-checked (A1–A3). |
| Thm 2 | A stripe supersolid has **two** superfluid fractions along x. `f_π` holds when the stripe crystal is free to slide, so the canonical momentum is conserved. `f_L` (Leggett) holds when the crystal is held at rest relative to the Raman beams. They obey the exact relation `f_L = f_π − R²/(m μ_c)`. Here `R` is the stripe drift velocity per unit kick velocity, and `μ_c` is the crystal mobility. So `f_L ≤ f_π`, with equality only if `R = 0`. | Exact, for any smooth constrained-energy function (this includes Gross–Pitaevskii mean field). Algebra machine-checked (B1–B3). |
| Lemma 4 | After a spin-independent kick `ħκ`, the momentum `⟨P_lab(t)⟩ = Nħκ Σ_n w_n cos ω_n t` with `w_n ≥ 0` and `Σ w_n = 1` (f-sum rule). The time-averaged plateau equals the superfluid fraction of the kicked state, within an explicit error bound. | Exact sum rule. The error bound is elementary. The identification "plateau = static constrained response" is rigorous for the linearized (Bogoliubov) dynamics. |
| Thm 3 | Closed-form leading-order results for the Gross–Pitaevskii stripe phase, in the regime `ħΩ_R/4E_R = w → 0` with `G_ss = O(w²)` and `G_dd` arbitrary: `f_π = 1 − a w²`, `R = γ w²`, `m μ_c = g̃_s − b w²`, and **`f_L = 1 − a w² − γ² w⁴/(g̃_s − b w²)`**. | The second-order coefficients are exact algebra, machine-checked as rational-function identities (C1–C7). They reproduce four published second-order results of Martone & Stringari (D1–D4). The resummed crystal term is **new**. Its remainder is `O(w⁴)` (formal perturbation theory). Independent floating-point Gross–Pitaevskii numerics agree (Sec. 6). |
| Protocol | The "Raman-bucket" kick protocol (P1) measures `f_π`, `R` and `μ_c` (or `χ_M`), and from them gives `f_L` through Thm 2. The pinned variant (P2) measures `f_L` directly and gives the direct superfluidity test. | Proposal. In real-time GP the free-ring plateau is 0.9320 (`f_π` = 0.9327), and the weak-pin plateau is 0.920 (`f_L` = 0.9200). (Sec. 6) |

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

**Relation to the spin susceptibility.** To leading order in `w`, `π = ħk_1 s` with `s = ⟨σ_z⟩`. So `m μ_c = 2E_R/(k̃_1² χ_M)`, where `χ_M` is the static magnetic susceptibility per particle [MS, Eq. 54]. `χ_M` can be measured from the static detuning response. This gives

    f_L ≃ f_π − 2E_R k̃_1² χ_M R² .     (2')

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
* **Plateau = superfluid fraction.** The static twist response is `1 − f = (1/Nm) Σ_n 2|⟨n|P_lab|0⟩|²/(E_n−E_0)`, where the sum runs over the states that relax under the stated constraint. `⟨n|P_lab|0⟩ = imω_n⟨n|X|0⟩`, so each term is `w_n`. Hence `F_low = 1 − Σ_{gapped} w_n = f`. Here `f` is the fraction that belongs to the constraint that the slow dynamics actually respects. In a stripe phase without pinning, `P_rot` is conserved, so the plateau is **`f_π`**. With a weak pinning lattice that is static in the lab, the crystal is held. Its oscillation in the pin averages out once the window is longer than the oscillation period. The plateau then tends to **`f_L`** as `V_0 → 0⁺`. Sec. 6c covers the behaviour at finite `V_0`, which is not resolved.

  For the linearized GP (Bogoliubov) dynamics, this is a rigorous statement about a finite-dimensional linear Hamiltonian system. The time average of a linear observable equals its value at the minimizer that is constrained by the conserved quantities, plus the contribution of the zero modes. The zero mode here is stripe drift, and it does not change `P_lab` because of translation covariance.

---

## 5. Theorem 3 (stripe phase: closed-form leading order)

### 5.1 Setup
At `Ω = 0`, the stripe state has spin ↑ at `+k` with weight `(1+s)/2` and spin ↓ at `−k` with weight `(1−s)/2`. We apply the twist `q` and lock `k = k_1` (the number of stripes is fixed). To first order in `Ω`, four new components appear: ↑ at `−k` (`α`) and ↓ at `+k` (`β`), from the Raman coupling; ↑ at `+3k` (`z`) and ↓ at `−3k` (`w`), from scattering by the interaction off the `O(Ω)` density wave. No other component appears at this order. With the normalization and `s` imposed as constraints, the second-order energy is the minimum of a quadratic form:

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

Then `e_qq = 1 − a w²`, `e_ss = g̃_s − b w²` and `e_qs = γ w²`. The last one uses `e_qs = κ + Ω²Q_qs` with `κ = k_1 − 1 = −Ω² ∂_kQ`. Since `π = k_1 s + O(Ω²)`:

    f_π = 1 − a w² + O(w⁴) ,
    R   = γ w² (1 + O(w²)) ,
    m μ_c = g̃_s − b w² + O(w⁴) ,
    f_L = 1 − a w² − γ² w⁴ /(g̃_s − b w²) + O(w⁴) .     (5)

The constrained value `f_π` has no `1/g̃_s` term. The reason is that the constraint `π = 0` fixes `s = O(w²q)`, so the cross term contributes only at `O(w⁴)`.

### 5.3 How the algebra is certified
`verify_all.py` computes `bᵀH⁻¹b` exactly. It uses the Woodbury formula with truncated power series in `(q, s, κ)` and Fraction coefficients, on an 8×8 grid of rational `(g̃_d, g̃_s)`. Only the products `A² = (1+s)/2`, `B² = (1−s)/2` and `AB = ½√(1−s²)` enter, so all arithmetic is rational.

**Why the grid gives an identity.** `H` is `D` plus two rank-one terms. So `det H` and every entry of `adj H` are affine in `g̃_d` and in `g̃_s` separately (matrix-determinant lemma). A Taylor coefficient of order ≤ 2 of `bᵀ adj(H) b / det H` is therefore `poly/det(H_0)³`, where `poly` has degree ≤ 3 in each variable. For each closed form `N_c/D_c` the numerator and denominator have degree ≤ (2,1). So `poly·D_c − N_c·det(H_0)³` is a polynomial of degree ≤ 5 in `g̃_d` and ≤ 4 in `g̃_s`. It vanishes on an 8×8 grid on which `det H_0 · D_c ≠ 0`. Hence it is identically zero. For the contrast we compare squares, which also stays within the bound.

### 5.4 Cross-checks with published second-order results (exact rational identities)
* **D1.** Martone & Stringari give `ρ_s^x/ρ = c_{d,x}²/c_{d,⊥}²` [MS Eqs. 44a, 45a, 60]. To `O(w²)` this equals `1 − a w²`. So our `f_π` (= `f_L` at this order) reproduces their superfluid density.
* **D2.** `χ = 1/e_ss = 1/(g̃_s − b w²)` reproduces their magnetic susceptibility [MS Eq. 54] to `O(w²)`.
* **D3, D4.** `k_1` and the contrast `C` reproduce [MS Eqs. 21, 18].
* **N6.** The two-harmonic (Li–Pitaevskii–Stringari type) ansatz without the `±3k` components gives contrast `Ω/(2+g̃_d)`. This does **not** reproduce MS Eq. 18. The `±3k` harmonics enter at `O(Ω)` and are required.

### 5.5 What is new in Theorem 3
The second-order expansion (fixed `G`, `Ω → 0`) of MS gives `f = 1 − a w²` for both fractions. For small `g_ss`, however, the stripe phase exists only for `w² ≲ 2g̃_s/g̃_d` [MS Eq. 7]. In that window, `w⁴/g̃_s = O(w²)`. The **crystal channel** `γ²w⁴/(g̃_s − b w²)` is then of the same order as the term `a w²`, and second-order perturbation theory misses it. At the stripe/plane-wave point with `g̃_s → 0`, the ratio of the crystal channel to the plane-wave-type channel is exactly

    1/((1+g̃_d)(g̃_d²+2g̃_d+2))     (check E2)

This is 1/2 as `g̃_d → 0` and 0.22 at `g̃_d = 0.2`. The channel diverges at the spinodal `w² = g̃_s/b`, which marks the local instability of the stripes against spin polarization.

---

## 6. Independent numerical evidence (floating point; not part of the certified verifier)

These checks used scratch scripts (numpy/scipy) in `scratch/` (`gpnum.py`, `gpnum2.py`, `rt.py`, `pinschur.py`). They are supporting evidence only.

**(a) Static brute-force GP.** The amplitudes are real, with Fourier modes `p ∈ {−9,…,9}` (odd) times `k`. We minimize directly, then take Schur complements of the full Hessian.

| Ω, g̃_d, g̃_s | f_L (GP) | f_L (Eq. 5) | f_π (GP) | f_π (Eq. 5) |
|---|---|---|---|---|
| 0.10, 0.6, 0.004 | 0.99824 | 0.99824 | 0.99827 | 0.99827 |
| 0.06, 0.5, 0.0004 | 0.99931 | 0.99931 | 0.99935 | 0.99935 |
| 0.40, 0.2, 0.01 (w²=0.04) | 0.96493 | 0.96518 | 0.96635 | 0.96631 |
| 0.566, 0.2, 0.01 (w²=0.08) | 0.92001 | 0.92361 | 0.93274 | 0.93262 |
| 1.095, 0.6, 0.16 (w²=0.30) | 0.77801 | 0.80506 | 0.80396 | 0.81210 |

The second column of the table checks the resummed crystal term. In rows 1–2, `f_L ≠ f_π`, and Eq. (5) matches GP to 5 digits, although `w⁴/g̃_s` is not small there. At large `w²`, the `O(w⁴)` corrections become visible, as expected.

**(b) Real-time GP of the kick protocol (free ring).** We used 32 stripes, `g̃_d = 0.2`, `g̃_s = 0.01`, `w² = 0.08`, split-step evolution, and the kick `κ = 2π/L` (one winding).

* Time-averaged `⟨P_lab⟩/(Nħκ)` over `t ∈ [20, 400]` (units `m/ħk_R²`): **0.9320**.
* GP static values: `f_π = 0.9327`, `f_L = 0.9200`.

So the plateau equals `f_π`, not `f_L`, as Lemma 4 predicts for a crystal that is free to slide. The stripes drift at `|V|/(ħκ/m) = 0.0061`. Eq. (5) gives `R = γw² = 0.0055`, and the difference is consistent with the `O(w²)` relative correction.

**(c) Pinned variant (P2), real time.** We used the same ring and kick, plus an attractive lattice `−|V_0| cos(2k_1(x − x_s))` centred on a density maximum `x_s` and at rest in the lab. Window: `t ∈ [20, 4000]`.

| `V_0` | plateau `⟨P_lab⟩/(Nħκ)` | stripe drift `V/(ħκ/m)` | static GP `f_L(V_0)` |
|---|---|---|---|
| 0 (free) | 0.9320 | 0.0061 | (f_π = 0.9327) |
| −0.01 | 0.9196 | 0.0001 | 0.9117 |
| −0.02 | 0.9209 | 0.00002 | 0.8278 |

With the pin, the stripes stop drifting. The plateau falls from `f_π` (0.932) to the weak-pin Leggett value `f_L(0) = 0.9200`, to within 0.001. This separates the two fractions in a simulated experiment.

**Unresolved.** At finite `V_0`, the plateau does **not** follow the static `f_L(V_0)`, which falls quickly as `V_0` grows (0.912, then 0.828). The smallest Hessian eigenvalue also falls, from 1.0e-2 at `V_0 = 0` to 1.2e-3 at `V_0 = −0.02`. Our hypothesis is that the pin creates a soft mode with frequency below `2π/T`. By Lemma 4, such a mode counts as "low" and is not averaged out. We have not confirmed this. The safe operating rule is therefore: extrapolate the P2 plateau to `V_0 → 0`. Do not compare it with `f_L(V_0)` at finite `V_0`.

---

## 7. The protocol

### P1 — "Raman-bucket" kick (free stripes): measures f_π, R, μ_c; gives f_L through Eq. (2)
1. Prepare the stripe phase in an elongated trap, with `ω_x ≪ ω_⊥` and many stripes along x.
2. Apply a short spin-independent impulse `ħκ` along x, with `κ ≪ k_1`. Examples: a short pulse of a far-detuned potential gradient, or a sudden displacement of the dipole trap. The impulse multiplies both spin states by `e^{iκx}`.
3. Measure `⟨P_lab(t)⟩` in the window `2π/ω_gap ≪ t ≪ 2π/ω_x`. Use spin-resolved TOF after a fast Raman switch-off, or the centre-of-mass velocity. The plateau divided by `Nħκ` is `f_π` (Lemma 4; Eq. (4) gives the error).
4. In the same shots, measure the stripe drift velocity `V`. Possible methods: the phase of a Bragg-diffracted beam at `2k_1` (as proposed for traveling stripes in [MSh]), or the phase of the in-situ density modulation. Then `R = V/(ħκ/m)`.
5. Measure `μ_c`. Either use the static magnetic susceptibility `χ_M` (detuning response of `⟨σ_z⟩`) and Eq. (2'), or use the traveling-stripe velocity per prepared spin imbalance.
6. Compute `f_L = f_π − R²/(mμ_c)`.

### P2 — pinned kick (direct superfluidity test)
Add a weak spin-independent lattice with wavevector `2k_1`, at rest in the lab. It pins the stripes. Repeat steps 2–3, and average over several periods of the pinned-crystal oscillation. The Raman field and the pin together form a container at rest. A normal component is stopped by this container. The fraction that keeps flowing after the crystal and the spin modes have relaxed is `f_L(V_0) → f_L`.

**The superfluidity test.** Below `T_c` the plateau is nonzero and persists. Above `T_c`, and for collision times shorter than the window, the momentum relaxes to the container. A nonzero persistent plateau through a container at rest is Leggett's criterion, so it is a direct test of superfluidity. It does not rely on a collective-mode frequency.

### Expected signals (verifier section E; leading order)
* MS-like parameters (`G_dd = 1.2E_R`, `G_ss = 0.32E_R`): at `w² = 0.3`, `f_π = 0.812` and `f_L = 0.805` at leading order. The brute-force GP values are 0.804 and 0.778. So the Raman field takes up about 20% of the momentum. The Leggett bound from the density contrast is 0.94, much higher.
* Small `g_ss` (`G_dd = 0.4E_R`, `G_ss = 0.02E_R`): at `w² = 0.08`, `f_π = 0.933`, `f_L = 0.924`, and `R ≈ 0.0055`. For a kick velocity of 1 mm/s the stripes drift at about 5.5 µm/s. For a stripe period of 0.4 µm, that is one period in about 0.07 s.
* For ⁸⁷Rb-like parameters (`g_ss/g_dd ≈ 2.5×10⁻³`), `w_c² ≈ 2g̃_s/g̃_d ≈ 0.005`, so `1 − f ≲ 0.5%`. Such a signal is probably too small to measure. A large `g_ss` is needed, as in Feshbach-tuned mixtures or superlattice pseudo-spin.

---

## 8. Open gaps (stated plainly)
1. **No experiment.** The card marks the problem as "needs experiment". This is a protocol and its theory. It is not a measurement.
2. **Theorem 3 is formal perturbation theory.** The `O(w⁴)` remainder has no rigorous bound. The second-order coefficients are exact algebra. The leading-order structure is supported by four published cross-checks and by brute-force GP. The large-`w` values in the signal table are therefore estimates.
3. **Mean field.** All stripe-phase numbers are Gross–Pitaevskii, at `T = 0`. Quantum depletion and thermal effects are not included. Theorems 1, 2 and Lemma 4 hold beyond mean field, given their stated smoothness, stability and spectral-gap assumptions.
4. **Trap effects.** Lemma 4 assumes a separation of time scales, `ω_gap ≫ 1/T ≫ ω_x`. The trap-averaged plateau is a density-weighted average of the local `f`. Reading it as a local-density average is a local-density approximation and is not proven here. The free sliding of the stripes in a harmonic trap is also assumed, not proven.
5. **P2 dynamics.** In real-time GP, the pinned plateau equals `f_L(V_0→0)` to within 0.001. It does not track the static `f_L(V_0)` at finite `V_0` (Sec. 6c). The soft-mode explanation is a hypothesis and is not proven. One simulated parameter set does not establish the behaviour in general.
6. **Kick technique.** We do not give a detailed experimental design for a spin-independent impulse that is uniform over the cloud.

## References
* [MS] G. I. Martone and S. Stringari, *Supersolid phase of a spin-orbit-coupled Bose-Einstein condensate: a perturbation approach*, SciPost Phys. 11, 092 (2021), arXiv:2107.06425.
* [MSh] G. I. Martone and G. V. Shlyapnikov, *Traveling supersolid stripe patterns in spin-orbit-coupled Bose-Einstein condensates*, arXiv:2506.07322.
* Y.-C. Zhang, Z.-Q. Yu, T. K. Ng, S. Zhang, L. Pitaevskii, S. Stringari, *Superfluid density of a spin-orbit-coupled Bose gas*, Phys. Rev. A 94, 033635 (2016), arXiv:1605.02136.
* A. J. Leggett, Phys. Rev. Lett. 25, 1543 (1970); J. Stat. Phys. 93, 927 (1998).
* S. Hirthe and L. Tarruell, *Bosonic quantum mixtures with competing interactions*, arXiv:2603.17745 (source that poses the problem).
* G. Biagioni et al., Nature 629, 773 (2024) (Josephson measurement of the superfluid fraction in dipolar supersolids).
