# PC-3998 — Partial Result

**Card:** PC-3998 (`PC-003998`): Non-RMT dynamical origin of sticky ultracold collision complexes in the sparse-resonance regime.
**Status claimed:** **Partial Result.** This is not a full solution. The microscopic mechanism is not identified. What is proved and computed is listed in §0.
**Contributor:** Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver
**Revision 2 (answers `pc-intake:revision-1`).** (1) The claim that "only two mechanism classes survive" is withdrawn. Corollary 3.1 is generalised to M narrow states (Corollary 3.1'). §6.3–6.4 now state one exact constraint on `ν(E)`, not a dichotomy. (2) At the required density the resonances are isolated (`Γ/d = ⟨T⟩_B/(2π) ≈ 0.025`, `d_eff > k_BT`). The density relation, the survival law and the `t^{−2}` tail are now restricted to an ensemble average (§6.2, §7). Verifier sections [S7]–[S8] and negative controls M13–M18 are new.

---

## 0. Summary of results and their status

| # | Statement | Status |
|---|-----------|--------|
| T1 | The Xu–Bohn MQDT delay splits exactly as `Q = Q_core + Q_lr`. `Q_core ≥ 0` equals `2πħ` times the closed-state population of the energy-normalised scattering state. `Q_lr` is the long-range (threshold/quantum-reflection) part. | **Exact theorem.** The algebra is proved for all parameters. The population identity is proved exactly in a solvable Hamiltonian (Fano–Anderson lattice) and in general via the scattering Hellmann–Feynman relation (a standard external theorem). The verifier checks it in exact rational arithmetic. |
| T1' | Threshold laws: `Q_core = 2πħ ā k S₂ (1+O(k))` and `Q_lr = −a_s √(2μ/E) (1+O(k²))`. For one dominant level, `Q_core/Q_lr = 2E/Δ₀`. | **Exact asymptotics** (leading order). |
| T2 | **Kinetic sum rule.** For any Hamiltonian, the slope of the thermal light-induced loss rate coefficient is `dK_loss/dγ|₀ = λ_th³ N_eff`. Here `N_eff = ∫₀^∞ e^{−E/k_BT} ν(E) dE`, and `ν(E)` is the entrance-channel local density of complex states. Inside the rate model of Nichols et al., this gives `k_f τ_c = λ_th³ N_eff` exactly. | **Exact theorem.** It needs flux conservation and one regularity assumption (R). The identification with the rate model needs assumption (H_K). |
| T3 | **Spectral ceiling.** Each normalised complex state contributes at most 1 to `N_eff`. A narrow state at `E_r ≥ 0` contributes at most `e^{−E_r/k_BT}`. **M narrow states** (Cor. 3.1'): `N_eff ≤ Σ_j w_j e^{−E_j/k_BT}`, so `min_j E_j ≤ k_BT ln(W/N_eff) ≤ k_BT ln(M/N_eff)`, `W = Σ_j w_j`. | **Exact theorem** (Bessel inequality). The M-state bound is attained by equal-energy full-weight states. |
| N1 | Benchmark KRb+Rb at 480 nK: `N_eff = 0.47–0.78` (1σ box), `⟨T⟩_B = k_f/K_unit = 0.141–0.174`, and the experiment-implied core delay is `⟨Q_core⟩_B = 47–78 µs`. | **Rigorous interval numbers** from the measured `k_{m,a}`, `τ_c` and `T`, under (H_K). |
| N2 | If `N_eff` comes from a density of states, the **ensemble-mean** spacing must be `d_eff = k_BT/N_eff = 0.61–1.03 µK`. This is 87–147× denser than the 144-spin-state estimate (90 µK) and 1.2–2.0×10⁴× denser than the rovibrational estimate (12 mK). | **Rigorous given (H_K)**; `⟨N_eff⟩ = ρ k_BT` is exact as an ensemble mean (Campbell's theorem), not for one spectrum. |
| N2' | **Isolation.** `d_eff > k_BT = 0.48 µK`, and `Γ/d_eff = ⟨T⟩_B/(2π) = 0.022–0.028` with `Γ = ħ/τ_c = 17–23 nK`. One frozen spectrum at this density is a set of isolated resonances (on average 1.4–2.3 in `[0, 3k_BT]`), not a quasi-continuum. | **Exact identity** given the definitions; rigorous intervals. |
| N2'' | **No dichotomy.** The data fix only `∫e^{−E/k_BT}ν(E)dE = 0.466–0.782`. Example: two full-weight states at `E = k_BT = 480 nK` give `N_eff = 2/e = 0.7358`, inside the box, although both lie above the M = 1 limit of 366 nK. | **Exact** (Cor. 3.1'). Withdraws the Revision-1 "two classes" claim. |
| N3 | Sparse RMT (Xu–Bohn, x=1, d = 90 µK, typical level): `N_eff ≈ 1.1×10⁻⁴`. This is >2000× too small. The probability of `N_eff ≥ 0.4` is about 1.2% or less, and those realisations need one resonance inside the thermal window. | **Approximate** (leading threshold order plus the Xu–Bohn Gaussian ensemble). |
| N4 | Transmission-corrected statistical lifetime: `τ_c = hρ/⟨T⟩_B`. This is 5.7–7.1× longer than `τ_RRKM = hρ`, but it does not close the gap. | **Exact inside the statistical model.** Credit for the threshold factor: Croft, Bohn and Quéméner (2023). |
| P1 | Predictions for the temperature dependence and survival shape. For one realisation (isolated resonances): a finite sum of exponentials. For an **ensemble average** over resonance positions (field, hyperfine, disorder) with smooth widths: `S(t) = 1 − (√π/2) a e^{a²/4} erfc(a/2)` with a `t^{−2}` tail. With Porter–Thomas widths the ensemble tail is `∝ t^{−1/2}`. | **Exact inside each stated model.** The closed form and `t^{−2}` tail are ensemble-mean results only. |
| G | Open gaps: the microscopic origin of `N_eff ≈ 0.6` is not derived. No averaging mechanism for the dark decay is demonstrated. See §8. | — |

---

## 1. Setting and notation

* Distinguishable pair: KRb (rovibronic ground state) + ⁸⁷Rb. Reduced mass `μ`. Collision energy `E` is measured from the entrance threshold.
* `|ψ⁺_{E,α}⟩`: energy-normalised incoming-wave scattering states of the full Hamiltonian `H` for the entrance channel. `α` runs over the asymptotic entrance labels (partial wave `l, m_l`). `⟨ψ⁺_{E,α}|ψ⁺_{E',α'}⟩ = δ(E−E') δ_{αα'}`.
* `L`: the "complex" operator, `0 ≤ L ≤ 1`. In the experiment it is the part of configuration space where the 1064 nm light photo-excites the complex. Normalise it so that a complex state has `⟨L⟩ = 1`. The simplest case is a projector `P` onto the short-range region.
* Light adds the non-Hermitian term `−(iħγ/2) L`, where `γ = β₁ I` is the photo-excitation rate of a complex (Nichols et al.: `β₁ = 0.50(3) µs⁻¹ (kW/cm²)⁻¹`).
* Thermal weights:
  * Boltzmann (flux) weight: `w_B(E) = e^{−E/k_BT}/k_BT`.
  * Maxwell–Boltzmann (MB) weight, used by Xu and Bohn in their Eq. (11): `P(E) = 2√(E/π) (k_BT)^{−3/2} e^{−E/k_BT}`.
* `λ_th = h/√(2πμk_BT)`. `K_unit = λ_th³ k_BT/h` is the unitarity-limited s-wave arrival rate coefficient (proved in Lemma 2.2).
* Local density of complex states in the entrance continuum: `ν(E) = Σ_α ⟨ψ⁺_{E,α}|L|ψ⁺_{E,α}⟩`.
* `N_eff(T) = ∫₀^∞ dE e^{−E/k_BT} ν(E)`.

---

## 2. Theorem 1: core residence versus long-range delay

**Model** (Xu–Bohn Eqs. 5–10). `K^sr(E) = −π Σ_μ W_μ²/(E−E_μ)`, `K = A K^sr/(1+G K^sr)`, `A = ā k`, `G = (β²/3 − ā²) k²`, `S = (1+iK)/(1−iK) = e^{2iδ}`, `Q = −iħ S* dS/dE = 2ħ δ' = 2ħ K'/(1+K²)`.

**Theorem 1.** For all parameters, at every `E` away from the poles of `K^sr`:

```
Q = Q_core + Q_lr,
Q_core = 2ħ A K^sr_E / D,                         K^sr_E ≡ dK^sr/dE = π Σ_μ W_μ²/(E−E_μ)² ≥ 0,
Q_lr   = 2ħ [ A' K^sr (1+G K^sr) − A G' (K^sr)² ] / D,
D      = (1+G K^sr)² + (A K^sr)².
```

*Proof.* Differentiate `K = A K^sr/(1+GK^sr)`:
`K' = [A' K^sr (1+GK^sr) + A K^sr_E − A G' (K^sr)²]/(1+GK^sr)²`.
Then use `1+K² = D/(1+GK^sr)²`. ∎ (Verifier [S1]: exact equality at 360 random rational points.)

**Corollary 1a (positivity).** `A = ā k > 0` and `K^sr_E ≥ 0`, so `Q_core ≥ 0` at every energy. `Q_lr` can have either sign.

**Corollary 1b (Hellmann–Feynman form).** `K^sr` depends on `E` only through `E − E_μ`. So `Q_core = −2ħ ∂δ/∂ε`, where `ε` is a rigid shift `E_μ → E_μ + ε` of all closed levels at fixed `A` and `G`. (Verifier [S1]: exact.)

**Proposition 1c (physical meaning).** Let `H(ε) = H + ε P_Q`, where `P_Q` is the projector onto the closed (complex) states. The scattering Hellmann–Feynman relation for energy-normalised standing waves is `∂δ/∂ε = −π ⟨ψ_E|P_Q|ψ_E⟩`. It follows from the S-matrix variation formula `δS = −2πi ⟨ψ⁻|δH|ψ⁺⟩` (standard; e.g. Taylor, *Scattering Theory*, and Newton, *Scattering Theory of Waves and Particles*). Together with 1b:

```
Q_core(E) = 2πħ ⟨ψ_E | P_Q | ψ_E⟩.
```

So `Q_core` is exactly the time spent in the complex per unit incident flux. This is Smith's dwell time restricted to the complex.

*Independent exact check in a solvable Hamiltonian (no external theorem used).* Take a semi-infinite tight-binding chain (sites `n ≥ 0`, hopping −1, `E = −2cos q`). Couple levels `|μ⟩` (energies `E_μ`, couplings `w_μ`) to site 0. Write `ψ_n = N sin(nq+θ)` and `c_μ = w_μ ψ_0/(E−E_μ)`. The site-0 equation gives `tan θ = sin q /(Σ + cos q)`, with `Σ = Σ_μ w_μ²/(E−E_μ)`. Energy normalisation gives `N² = 1/(π sin q)`. This is exactly the Xu–Bohn form with `A = sin q`, `G = −cos q`, `K^sr = −Σ`. Direct algebra gives `sin²θ = sin²q/D`, so

`2π Σ_μ|c_μ|² = 2 sin q Σ_μ w_μ²/(E−E_μ)² / D = Q_core`,

and `Q = 2 d(θ−q)/dE = Q_core + Q_lr`. (Verifier [S2]: exact at 80 rational Pythagorean points, `cos q = (1−t²)/(1+t²)`, `sin q = 2t/(1+t²)`.) In this model `A ∝ sin q ∝ √(E+2)` near the band edge, so the identity also holds with the Wigner threshold law built in.

**Theorem 1' (threshold laws).** Let `k → 0` with no level at threshold. Write `S₂ = Σ W_μ²/E_μ²` and `a_s = −ā K^sr(0)`. Then

```
Q_core = 2πħ ā k S₂ (1 + O(k)),        Q_lr = −a_s √(2μ/E) (1 + O(k²)).
```

For one dominant level (`W₀`, detuning `Δ₀`): `Q_core/Q_lr = (2E/Δ₀)(1+O(k))`.

*Proof.* `D = 1 + O(k²)`, `A' = ā μ/(ħ²k)`, and `G' = O(1)`. Expand. ∎ (Verifier [S1].)

**Consequence.** In the sparse regime, the Xu–Bohn near-threshold delay ⟨Q⟩ (their Eqs. 23–29) is long-range at leading order. The complex part vanishes like `√E`. With Boltzmann weighting the exact leading-order relation is

```
⟨Q_core⟩_B = (k_BT/Δ₀) ⟨Q_lr⟩_B = (π/2)(k_BT/Δ₀) ⟨Q⟩_MB ,
```

using `⟨E^{−1/2}⟩_B/⟨E^{−1/2}⟩_MB = π/2` and `⟨E^{1/2}⟩_B/⟨E^{1/2}⟩_MB = π/4` (Verifier [S3]). For KRb+Rb (`d = 90 µK`, typical `|Δ₀| = 0.4d`), only **1.3%** of the Xu–Bohn delay is residence in the complex. This proves rigorously, inside their model, the caveat in their footnote 1 and the card statement.

---

## 3. Theorem 2: kinetic sum rule

**Lemma 2.1 (absorption = γ × dwell).** For `H_γ = H − iħγL/2`, let `ψ_γ` be the stationary solution with the same energy-normalised incoming wave as `ψ⁺_{E,α}`. Its absorption probability is

`P_abs(E,α;γ) = 2πħ γ ⟨ψ_γ|L|ψ_γ⟩.`

*Proof.* The continuity equation for `H_γ` gives the stationary flux balance `∮ j·dS = −γ⟨ψ_γ|L|ψ_γ⟩`. The incoming flux of an energy-normalised incoming wave is `1/(2πħ)`. For example, `u = √(2μ/(πħ²k)) sin(kr+δ)` has incoming amplitude `½√(2μ/(πħ²k))` and flux `(ħk/μ)·(μ/(2πħ²k)) = 1/(2πħ)`. ∎

**Lemma 2.2 (thermal rate coefficient).** For distinguishable particles at temperature `T`,
`K = (λ_th³/h) ∫₀^∞ dE e^{−E/k_BT} Σ_α P_α(E)`.
In particular `K_unit = λ_th³ k_BT/h` (all `P = 1`, s wave).

*Proof.* `K = ⟨v σ⟩_MB` with `σ = (π/k²) Σ_l (2l+1) P_l`. Then `v π/k² · P_MB(E) = (λ_th³/h) e^{−E/k_BT}` identically. The √E of the MB density cancels the 1/√E of `v/k²`. ∎ (Verifier [S6]: interval check; mutation M7 shows MB weighting fails.)

**Theorem 2.** Assume (R): `γ ↦ ⟨ψ_γ|L|ψ_γ⟩` converges to `⟨ψ⁺|L|ψ⁺⟩` as `γ → 0` and is dominated by an integrable function after the Boltzmann average. Then

```
K_loss(γ) = γ λ_th³ N_eff + o(γ),     N_eff = ∫₀^∞ dE e^{−E/k_BT} ν(E).
```

*Proof.* Combine Lemmas 2.1 and 2.2 with dominated convergence. ∎

Remarks.
1. No statistical assumption is used: no RMT, no RRKM, no ergodicity. Any number of partial waves, internal channels, or long-range and short-range states is allowed.
2. The linear regime is `γ τ ≪ 1` for every long-lived component. Near a narrow resonance of width `Γ_e`, linearity needs `ħγ ≪ Γ_e`.
3. If the entrance channel is the only open channel, asymptotic completeness gives `N_eff = Tr[L Π_cont e^{−H/k_BT}]`. Then the steady-state dark population obeys `N_c/(n_a N_m) = λ_th³ N_eff`. This is the law of mass action (Saha/Beth–Uhlenbeck form) for `A + B ⇌ AB*`, restricted to the continuum. Two-body collisions cannot populate true bound states.

**Corollary 2.3 (rate-model form).** Assume (H_K): the Nichols et al. rate model (their Eq. 1), `ṅ_c = γ_f − n_c/τ_c − Γ_l n_c` with `γ_f = k_f n_a n_m`, describes the data from `Γ_l τ_c ≪ 1` to saturation. Then `K_loss = k_f Γ_lτ_c/(1+Γ_lτ_c)`, whose slope at 0 is `k_f τ_c`. Therefore

```
k_f τ_c = λ_th³ N_eff          (exact, given H_K).
```

For multi-exponential complex decay, `Σ_i k_{f,i} τ_i = λ_th³ N_eff`.

**Corollary 2.4 (core part of the elastic delay is measured).** With `L = P_Q`, Proposition 1c gives `2πħ ν(E) = Q_core(E)`, summed over partial waves. Hence

```
⟨Q_core⟩_B = (h/k_BT) N_eff = (k_f/K_unit) τ_c ≡ ⟨T⟩_B τ_c .
```

---

## 4. Theorem 3: spectral ceiling

**Theorem 3.** Let `L ≤ Σ_{n} |φ_n⟩⟨φ_n|` with `{φ_n}` orthonormal. Let `ν_n(E) = Σ_α |⟨ψ⁺_{E,α}|φ_n⟩|²`. Then `∫₀^∞ ν_n dE ≤ 1` and

`N_eff ≤ Σ_n ∫₀^∞ e^{−E/k_BT} ν_n(E) dE ≤ #{n}.`

*Proof.* `∫ ν_n dE = ‖Π_e φ_n‖²`, where `Π_e` is the projector onto the range of the entrance-channel wave operator. The wave operator is an isometry, so `‖Π_e φ_n‖² ≤ 1` (Bessel inequality). ∎

**Corollary 3.1 (one narrow state, M = 1).** If one state carries all of `L`, and its weight is concentrated within `≪ k_BT` of `E_r ≥ 0`, then `N_eff ≤ e^{−E_r/k_BT}(1+o(1))`. So `E_r ≤ k_BT ln(1/N_eff)`.
*Scope.* This bound holds only when a single state carries `L`. It is not a bound on clusters of states. Revision 1 used it as if it were general. That use is withdrawn; Corollary 3.1' replaces it.

**Corollary 3.1' (M narrow states).** Let `L ≤ Σ_{j=1}^{M} |φ_j⟩⟨φ_j|`. Let state `j` have entrance weight `w_j = ∫ν_j dE ≤ 1`, concentrated within `δ_j ≪ k_BT` of `E_j ≥ 0`. Write `W = Σ_j w_j ≤ M`. Then

```
N_eff ≤ Z_M := Σ_j w_j e^{−E_j/k_BT} (1 + O(δ/k_BT)) ≤ W e^{−min_j E_j/k_BT},
min_j E_j ≤ k_BT ln(W/N_eff) ≤ k_BT ln(M/N_eff).
```

Equivalently: if every state lies at `E_j ≥ E_min`, then `W ≥ N_eff e^{E_min/k_BT}`.

*Proof.* Theorem 3 gives `N_eff ≤ Σ_j ∫ e^{−E/k_BT} ν_j dE`. On the support of `ν_j`, `e^{−E/k_BT} ≤ e^{−(E_j−δ_j)/k_BT}`. Also `∫ν_j dE = w_j`. This gives the first inequality. Then use `E_j ≥ min_j E_j` for every `j`, and take the logarithm. ∎
Only `min_j E_j` is bounded. The other states can lie at any energy. The bound is attained when all states have `w_j = 1` and the same energy. (Verifier [S7]: 60 random rational clusters, the tight case, and negative controls M13–M15.)

*The reviewer's example (M = 2).* Two full-weight narrow states at `E_1 = E_2 = k_BT = 480 nK` give `N_eff = 2/e = 0.7358`. This lies inside the measured box 0.466–0.782 (§5). Both states lie above the M = 1 limit of 366 nK. The M = 2 bound is attained exactly: `k_BT ln(2/(2/e)) = k_BT`. So the M = 1 statement "one state within 366 nK" does not follow from the data.

*Numbers* (`N_eff ≥ 0.466`, verifier [S7]):

| M | 1 | 2 | 3 | 4 | 5 |
|---|---|---|---|---|---|
| `max(min_j E_j) = k_BT ln(M/0.466)` | 366 nK | 699 nK | 894 nK | 1.03 µK | 1.14 µK |

An equal-energy full-weight pair matches the whole 1σ box for `E` in 451–699 nK. If all states lie above `2k_BT`, `5k_BT` or `10k_BT`, then `W ≥ 3.44`, `69.2` or `1.03×10⁴`, respectively.

---

## 5. Benchmark numbers (KRb + Rb, Nichols et al. 2022)

Inputs were checked against primary sources (see README §Sources): `T = 480 nK`, `k_{m,a} = 6.8(7)×10⁻¹¹ cm³ s⁻¹`, `τ_c = 0.39(6) ms`, `β₁ = 0.50(3) µs⁻¹(kW/cm²)⁻¹`, `I = 11.3 kW/cm²`. NIST: masses of ⁴⁰K and ⁸⁷Rb, CODATA 2022 constants. All numbers below are rigorous interval enclosures over the 1σ boxes. The verifier prints them in [S6].

| Quantity | Value |
|---|---|
| `μ` | 51.5779 u |
| `h/k_BT` | 99.98 µs |
| `λ_th` | 350.9 nm |
| `K_unit` | 4.320×10⁻¹⁰ cm³/s |
| `γ_L τ_c` at 11.3 kW/cm² | 1753–2695, so `k_f = k_{m,a}(1+O(6×10⁻⁴))` |
| `⟨T⟩_B = k_f/K_unit` | 0.141–0.174 |
| QDT `⟨4āk⟩_B` (E_β = 45 µK) | 0.175, at the upper edge of the measured interval: consistent with "universal" loss |
| **`N_eff = k_f τ_c/λ_th³`** | **0.466–0.782** (T = 430 nK: 0.40–0.66; T = 530 nK: 0.54–0.91) |
| naive `τ_c k_BT/h` (assumes ⟨T⟩ = 1) | 3.30–4.50 (too large by `1/⟨T⟩_B` = 5.7–7.1) |
| **`⟨Q_core⟩_B = ⟨T⟩_B τ_c`** | **46.6–78.2 µs** |
| `|⟨Q_lr⟩_B|` per `|a_s| = 100 a₀` | 1.51 µs (MB: 0.96 µs) |

**Interpretation.** Under (H_K), the experiment fixes the Boltzmann-averaged entrance-channel spectral weight of photo-active complex states in the thermal window to **N_eff ≈ 0.6** (0.47–0.78). This number is model-independent. Any candidate mechanism must reproduce it.

---

## 6. Consequences for mechanisms

### 6.1 Sparse RMT (Xu–Bohn) is excluded by orders of magnitude (approximate)
Use Theorem 1', the Xu–Bohn characteristic values (`⟨Q⟩_MB = x·527 ns`, `|Δ₀| ~ 0.4d` from their `Δ₀ ~ N(0, 0.16 d²)`), `x = 1` and `d = 90 µK`. Then `⟨Q_core⟩_B = (π/2)(k_BT/Δ₀)⟨Q⟩_MB ≈ 11 ns`. This gives `N_eff ≈ 1.1×10⁻⁴`, more than **2000×** below the measured value. The implied kinetic lifetime `⟨Q_core⟩_B/⟨T⟩_B` is 64–78 ns.
In the same leading-order model, `W₀/Δ₀` is Cauchy-distributed with scale `σ_W/σ_Δ`. The probability that a realisation reaches `N_eff ≥ 0.4` is at most `(2/π)√r ≈ 1.2%` for `x = 1`. In those realisations `|Δ₀| ≲ k_BT`, so they are few-resonance cases (§6.3). The threshold formula itself fails there.
*Status:* approximate. It uses the leading threshold order and the Xu–Bohn Gaussian ensemble.

### 6.2 Transmission-corrected statistical (RRKM) theory
Consider a statistical complex with one open channel and density `ρ`. Detailed balance gives formation probability `T(E)` per arrival and decay rate `T(E)/(hρ)`. So `k_f = K_unit⟨T⟩_B` and, by the initial-rate definition, `τ_c = hρ/⟨T⟩_B`. This is consistent with Theorem 2 when `N_eff = ρk_BT`, which holds exactly for the ensemble mean (see below). The threshold factor (`T ≈ 4āk`) is the physics in the factor `ε(E)` of Croft, Bohn and Quéméner, PRA 107, 023304 (2023). The new step here is that `⟨T⟩_B` is read directly from the measured `k_f`, with no model input.
Result: `τ_c = hρ/⟨T⟩_B` is 23–28 ns for `d = 12 mK` and 3.1–3.8 µs for `d = 90 µK`. These are still 1.2–2.0×10⁴ and 87–147× short of 0.39 ms.
**Required ensemble-mean density:** `d_eff = k_BT/N_eff = 0.61–1.03 µK`.

**Revision 2: this is not a quasi-continuum in one spectrum.** Two facts show it.
1. `d_eff > k_BT = 0.48 µK`. On average, the thermal window `[0, 3k_BT]` holds only `3N_eff = 1.4–2.3` resonances.
2. In this statistical model the single-channel width of a resonance is `Γ = T d/(2π)` (Weisskopf relation `T = 2πΓ/d`). Put `Γ ≡ ħ/τ_c` and `d ≡ d_eff = k_BT/N_eff`. Then Corollary 2.3 gives the exact identity `Γ/d_eff = k_f/(2π K_unit) = ⟨T⟩_B/(2π) = 0.022–0.028`. So `Γ = 17–23 nK ≪ d_eff`. Ericson overlap needs `Γ ≳ d`. It does not hold. (Verifier [S8]; negative controls M16–M17.)

So one frozen spectrum (fixed field, fixed hyperfine state, fixed trap) consists of isolated narrow resonances. In one realisation it is an M-state cluster in the sense of Corollary 3.1', with `N_eff = Σ_j w_j e^{−E_j/k_BT}`. The statements of this subsection are therefore statements about an **ensemble** of resonance positions:
* **Density.** For a stationary point process of narrow full-weight resonances with intensity `ρ` on `[0, ∞)`, Campbell's theorem gives exactly `⟨N_eff⟩ = ∫₀^∞ ρ e^{−E/k_BT} dE = ρ k_BT`. One realisation fluctuates about this mean. For Poisson positions (an illustration only), the relative standard deviation is `1/√(2ρk_BT) = 0.80–1.04`. A rigid (picket-fence) spectrum fluctuates less, but its `N_eff` still depends on the offset of the lowest level.
* **Lifetime.** An isolated resonance at `E_j` with the mean width has lifetime `ħ/Γ_j = hρ/T(E_j)`. The ensemble mean of the initial decay rate, with populations `∝ e^{−E_j/k_BT}`, is `⟨T⟩_B/(hρ)`. Only in this sense does `τ_c = hρ/⟨T⟩_B` hold.
* **Sum rule.** Theorem 2 and the value `N_eff = 0.466–0.782` need no average. They hold for the actual Hamiltonian. For a multi-exponential dark decay, Corollary 2.3 takes its form `Σ_i k_{f,i}τ_i = λ_th³ N_eff`.

*Explicit averaging mechanisms.* The ensemble mean is what is measured only if something averages over resonance positions:
* (i) pooling data over conditions that move the resonances relative to threshold by more than `d_eff` (magnetic field, hyperfine preparation, trap-light shifts);
* (ii) an inhomogeneity inside one measurement (for example a differential light shift that varies across the cloud) larger than `d_eff`;
* (iii) the overlapping regime `Γ_tot ≳ d`. This holds during light-saturated formation: at 11.3 kW/cm², `ħγ_L = 41–46 µK > 39 d_eff`. So the light-saturated `k_f = K_unit⟨T⟩_B` is an energy average even in one realisation (to leading order in `T`). It does **not** hold in the dark (`Γ = 17–23 nK`) or at the Table S1 intensity 31.7 W/cm² (`ħγ = 0.11–0.13 µK < d_eff`).

This proof does not show that (i) or (ii) applies to the dark-lifetime data of Nichols et al. That is stated as a gap (§8, item 9).

### 6.3 A few narrow states near threshold (M-state clusters)
By Corollary 3.1', a cluster of M narrow states needs `min_j E_j ≤ k_BT ln(W/N_eff) ≤ k_BT ln(M/N_eff)`. With `N_eff ≥ 0.466` the limit is 366 nK for M = 1, 699 nK for M = 2, 894 nK for M = 3 and 1.14 µK for M = 5. Revision 1 said that one state must lie within 366 nK. That is true only for M = 1, and it is withdrawn as a general statement. The reviewer's pair at `E = k_BT` (`N_eff = 2/e`) is an explicit counterexample.
If one state carries most of the population, its elastic width is `Γ_e ≈ ħ/τ_c = 17–23 nK` (about `k_BT/25`). For M > 1 the initial decay rate is the population-weighted mean `Σ_j p_j Γ_j/ħ`, with `p_j = w_j e^{−E_j/k_BT}/Z_M`. This class includes the long-range states of Croft, Kendrick and Hutson (arXiv:2604.27623), which are weakly coupled to the chaotic core.
*Field tracking.* Suppose the same states carry `N_eff` at 30 G and at 300 G. Then each state that carries most of the weight must stay inside a window of about `4k_BT`. This needs `|Δμ| < 1.06×10⁻⁴ µ_B`, a fraction of a nuclear magneton, so it needs entrance-channel spin character. Alternatively, states may leave and enter the window as the field changes. Then the field-averaged description is the ensemble density of §6.2.
Caveat (new observation): Nichols' Table S1 does **not** tightly test field robustness. At 31.7 W/cm², `R − β₁I` is `−0.8…+5.1 ms⁻¹` at 30 G and `−1.8…+4.1 ms⁻¹` at 300 G, which is compatible with zero. So the field independence of `τ_c` is only loosely established. In a sparse spectrum (d = 90 µK) the chance per level to lie within a few `k_BT` of threshold is of order `k_BT/d`. The cluster case is therefore not favoured a priori, but it is **not excluded**.

### 6.4 What remains: one exact constraint, not a dichotomy
Revision 1 said that the data allow exactly two classes. **That claim is withdrawn.** It rested on Corollary 3.1, which assumes one dominant state. Under (H_K) the data impose one exact constraint on the entrance-channel local density of photo-active complex states:

```
∫₀^∞ e^{−E/k_BT} ν(E) dE = N_eff = 0.466–0.782,     ν = Σ_n ν_n,   ∫ν_n dE = w_n ≤ 1.
```

Every `ν(E)` that meets this constraint is allowed by the data. Two limiting forms show the range. They are examples, not an exhaustive list.
* **Few-state cluster.** M narrow states with `Σ_j w_j e^{−E_j/k_BT} = N_eff`. Then `min_j E_j ≤ k_BT ln(M/N_eff)` (Corollary 3.1'). Examples: one state at ≤ 366 nK; two full-weight states at 451–699 nK each; three or more states with a higher lowest energy.
* **Enhanced density of states.** Many resonances with ensemble-mean spacing `d_eff ≈ k_BT/N_eff = 0.61–1.03 µK` near threshold. Because `d_eff > k_BT` and `Γ/d ≈ 0.025`, one realisation of this case is itself a few-state cluster (§6.2). The two forms differ in their ensemble and in their temperature dependence for `k_BT ≫ d_eff`, not necessarily in one frozen spectrum at 480 nK.

Between these forms lie partial weights (`w_n < 1`, which need more states, `W ≥ N_eff e^{E_min/k_BT}`), broad states, and hierarchical or clustered spectra. Candidate physics: breaking of total-J/M conservation by external or trap fields (Man, Groenenboom and Karman, PRL 129, 243401 (2022)); long-range states near the many spin thresholds (Croft, Kendrick and Hutson 2026); hierarchical or non-RMT clustering.
What the data exclude: every `ν` with `∫e^{−E/k_BT}ν dE < 0.466`. This includes the typical sparse-RMT spectrum (§6.1) and every cluster whose lowest state lies above `k_BT ln(W/0.466)`.

---

## 7. Predictions (collision energy, internal state, survival, delay)

Let `N_c/(n_a N_m) = λ_th³ N_eff` be the complex population per pair density. `λ_th³ ∝ T^{−3/2}`.

| Observable | (A) enhanced density ρ, flat — **ensemble average** over resonance positions | (B) M-state cluster — **one realisation** (also one realisation of A at `d_eff > k_BT`) | sparse RMT (Xu–Bohn) |
|---|---|---|---|
| `N_eff(T)` | `⟨N_eff⟩ = ρ k_BT ∝ T` | `Σ_j w_j e^{−E_j/k_BT}` (M = 1: `e^{−E_r/k_BT}`) | `∝ T^{3/2}` |
| `N_c/(n_a N_m)` | `∝ T^{−1/2}` | `λ_th³ Σ_j w_j e^{−E_j/k_BT} ∝ T^{−3/2} Σ_j w_j e^{−E_j/k_BT}` | `∝ T⁰` |
| `k_f` (light-saturated) | universal, `∝ T⁰` | `λ_th³ N_eff/τ_c`, T-dependent through `N_eff` and `λ_th` | – |
| `τ_c` (initial rate) | `hρ/⟨T⟩_B ∝ T^{−1/2}` | `1/τ_c = Σ_j p_j Γ_j/ħ`, `p_j ∝ w_j e^{−E_j/k_BT}`; M = 1: `ħ/Γ_e(E_r)`, independent of T | response time ≈ `ħ/|Δ₀|` ≈ ns |
| survival `S(t)` | smooth widths: `S = 1 − (√π/2) a e^{a²/4} erfc(a/2)`, `a = t/τ*`, `τ* = (√π/2)τ_c`, tail `2τ*²/t²`; Porter–Thomas widths: tail `∝ t^{−1/2}` | `Σ_j p_j e^{−Γ_j t/ħ}`: a finite sum of exponentials; M = 1: one exponential; no power-law tail | – |
| `⟨Q_core⟩_B` | `= ⟨T⟩_B τ_c` = 47–78 µs (all classes, exact) | same | ≈ 11 ns (inconsistent) |
| `⟨Q⟩_MB/⟨Q_core⟩_B` | ≈ 1 (flat Q) | M = 1: `(2/√π)√(E_r/k_BT)` | `(2/π)(Δ₀/k_BT)`, long-range dominated |

*Scope of column (A) (Revision 2).* At the required density the resonances are isolated (§6.2: `Γ/d = 0.022–0.028`, `d_eff > k_BT`). So the column-(A) laws are **not** predictions for one frozen spectrum at 480 nK. They are predictions for (i) the mean over an ensemble of resonance positions, as produced by pooling data over field, hyperfine preparation, trap-light shift or disorder, or (ii) one spectrum in the dense overlapping regime `Γ ≳ d`. The density law `N_eff ∝ T` also becomes a single-realisation prediction when `k_BT ≫ d_eff`, i.e. for `T ≫ 0.6–1.0 µK`, where many resonances fill the window. For one realisation at 480 nK, use column (B).

*Single realisation (isolated resonances).* In steady state each narrow resonance `j` has population ∝ formation × lifetime `∝ w_j e^{−E_j/k_BT}`. Its width cancels. After formation stops it decays as `e^{−Γ_j t/ħ}`. So `S(t) = Σ_j p_j e^{−Γ_j t/ħ}`, `p_j = w_j e^{−E_j/k_BT}/Z_M`. This is a finite sum of exponentials. For `t ≫ ħ/min_j Γ_j` it is exponential, with no power-law tail.

*Survival law derivation (class A, ensemble average only).* Average the numerator `Σ_j e^{−E_j/k_BT} e^{−Γ_j t/ħ}` and the denominator `Σ_j e^{−E_j/k_BT}` over a stationary ensemble of resonance positions with intensity `ρ`. This ratio of ensemble means is what a measurement records when it pools the complex populations of many realisations. Campbell's theorem turns both means into integrals over `ρ dE`. Use the mean width `Γ(E) = T(E)/(2πρ)`, i.e. the decay rate `r(E) = T(E)/(hρ)`, with `T = c√E` (Wigner law, `āk ≪ 1`). So `S(t) = ⟨e^{−r t}⟩_B = ∫₀^∞ e^{−x−a√x} dx`. The closed form, its Taylor series to order 29, the tail `2/a² − 12/a⁴ + 120/a⁶`, `∫S dt = √π τ*`, and `−S'(0) = √π/(2τ*)` are checked exactly in [S4]. Numbers: at `t = 5τ_c`, `S = 0.0536` while `e^{−5} = 0.0067`; at `t = 10τ_c`, `S = 0.0150` while `e^{−10} = 4.5×10⁻⁵`. This specialises the non-exponential thermal decay of Croft–Bohn–Quéméner (their Eq. 23) to Wigner-law transmission.
*Porter–Thomas widths.* The derivation above uses the mean width at each energy. If the single-channel widths of a chaotic complex follow a Porter–Thomas (`χ²₁`) law about this mean, then `⟨e^{−s x}⟩ = (1+2s)^{−1/2}` (verifier [S8], exact through order 29; negative control M18). The ensemble survival becomes `S_PT(a) = ∫₀^∞ e^{−x}(1+2a√x)^{−1/2} dx`. Its initial slope is unchanged, so `τ_c` keeps its meaning. Its tail is `S_PT ≈ Γ(3/4)(2a)^{−1/2} ∝ t^{−1/2}`, if formation lasted long enough to fill the narrowest resonances. So the `t^{−2}` tail is the smooth-width result. A measured tail exponent therefore tests both the averaging and the width statistics.

*Internal-state test (class A).* The KRb molecules are prepared in a hyperfine state that is not the lowest (Nichols et al.). If a nuclear-spin-changing exit with energy release `ΔE ≫ k_BT` is open and coupled inside the complex, its transmission is `T_x ≈ 4ā k_x`, with `k_x` set by ΔE. Then the ensemble-mean `τ_c = hρ/(⟨T⟩_B + Σ_x T_x)`, a reduction by the factor `⟨T⟩_B/(⟨T⟩_B + ΣT_x)`, while `k_f` and the population sum rule stay the same. So comparing `τ_c` for lowest and non-lowest hyperfine preparation measures whether nuclear spin is conserved during the complex lifetime. An unchanged `τ_c` would mean the 144-fold spin factor should not count. That would make the required enhancement of the density of states about 144× larger.

*Elastic delay.* The exact prediction, independent of mechanism, is `⟨Q_core⟩_B = 47–78 µs`. The total flux-weighted delay adds `−a_s√(2πμ/k_BT)` = 1.5 µs per −100 a₀ of background scattering length. So at 480 nK the elastic delay is dominated by the complex unless `|a_s| ≳ 3×10³ a₀`.

---

## 8. Honest gaps

1. **No microscopic mechanism is derived.** The data fix one number, `∫e^{−E/k_BT}ν dE = N_eff`. Every `ν(E)` that meets it is allowed (§6.4). No calculation here produces `N_eff ≈ 0.6` from a KRb₂ potential.
2. **(H_K)** is assumed. The rate model holds from low intensity to saturation, and `k_f` measured at 542 G applies to the lifetime data taken at 30 G.
3. **(R)** is a regularity assumption. It is standard for short-range `L` with no embedded bound states of `H` inside the support of `L`.
4. `T = 480 nK` has no published uncertainty. The verifier reports ±10% sensitivity. `N_eff ∝ T^{3/2}` at fixed `k_f, τ_c`.
5. §6.1 is a leading-order threshold estimate with the Xu–Bohn ensemble parameters. It is not a theorem over all RMT ensembles.
6. Proposition 1c uses the scattering Hellmann–Feynman relation in general. Only the lattice realisation is checked fully independently.
7. Ref. [41] of Xu–Bohn (hyperfine/field variation) is a private communication. It cannot be checked. Table S1 constrains the field dependence of `τ_c` only weakly.
8. The 90 µK spin-counted spacing, `E_β = 45 µK`, and `⟨Q⟩_MB = x·527 ns` come from Xu–Bohn. They were checked for internal consistency (β = 193.2 a₀, `|a_s| = 0.58 ā = 53.6 a₀`, `Q_char = 511 ns`, within 3.1% of 527 ns), not recomputed from a potential.
9. **Ensemble versus single realisation.** At the required density the resonances are isolated (`Γ/d ≈ 0.025`, `d_eff > k_BT`). The relations `N_eff = ρk_BT` and `τ_c = hρ/⟨T⟩_B`, the closed-form survival law and its `t^{−2}` tail hold only for an ensemble average (or for `Γ ≳ d`). No averaging mechanism for the dark decay of the Nichols et al. data is demonstrated here. Light-saturated formation is in the overlapping regime (`ħγ_L ≈ 43 µK`), but the dark decay is not. The `t^{−2}` tail also assumes no Porter–Thomas width fluctuations.

---

## References
* K. B. Xu and J. L. Bohn, arXiv:2604.12063v3 (2026). Source of the card.
* M. A. Nichols, Y.-X. Liu, L. Zhu, M.-G. Hu, Y. Liu, K.-K. Ni, Phys. Rev. X 12, 011049 (2022); arXiv:2105.14960.
* J. F. E. Croft, J. L. Bohn, G. Quéméner, Phys. Rev. A 107, 023304 (2023); arXiv:2111.09956.
* J. F. E. Croft, B. K. Kendrick, J. M. Hutson, arXiv:2604.27623 (2026).
* M. P. Man, G. C. Groenenboom, T. Karman, Phys. Rev. Lett. 129, 243401 (2022).
* F. T. Smith, Phys. Rev. 118, 349 (1960) (lifetime matrix); E. Beth and G. E. Uhlenbeck, Physica 4, 915 (1937).
* V. V. Flambaum, G. F. Gribakin, C. Harabati, Phys. Rev. A 59, 1998 (1999) (mean scattering length ā).
* NIST Atomic Weights and Isotopic Compositions (K, Rb); CODATA 2022 (NIST).
