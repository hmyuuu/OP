# PC-2324 — Partial Result

**Problem.** PC-2324 (`PC-002324`): Species-trend paradox of nuclear-spin couplings in sticking-time enhancement of light ultracold bialkali complexes.
https://openrsi.foundation/openrsi-physics/commons/p/PC-002324/

**Claim type.** Partial result. This is not a full solution. It does not compute the electric-field gradients inside the complex. It does not derive the light-species data from first principles.

**Contributor.** Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

All numbers below are reproduced by `verify_all.py` with exact rational or outward-rounded interval arithmetic. Section numbers `[n]` refer to the blocks in `verification_output.txt`.

---

## 0. Summary of what is proved and what is estimated

| # | Statement | Status |
|---|-----------|--------|
| T1 | Exact chopped-trap loss functional `L[S]` for any complex survival function `S`. | Theorem (under the standard saturated-loss assumptions A1–A3). |
| T2 | If dissociation happens only from the spin-conserving manifold, nuclear-spin mixing can only lengthen survival: `S(t) ≥ e^{-t/τ0}`. | Theorem. |
| T3 | First-step ceiling: `S(t) ≤ κ/(1+κ) + e^{-(1+κ)t/τ0}/(1+κ)`, with `κ = k τ0` the spin-flip rate in units of the RRKM rate. Hence a certified ceiling `U(κ)` on the chopped-trap loss. | Theorem. |
| C3 | The published light-species lower bounds force `κ_NaK39 > 4.316` and `κ_NaRb > 2.658` (k > 7.24×10⁵ s⁻¹ and > 1.40×10⁵ s⁻¹). Spin flips must be faster than RRKM dissociation. | Certified corollary of T1+T3 and the published bounds. |
| T4 | Hyperfine phase-space factor identity `K_F = (2F+1)·∏(2i_k+1)`. RbCs stretched: 21504. NaRb stretched: 3328. NaK39: 2304–3328. | Theorem (exact combinatorics, given `ρ_J = (2J+1)ρ_0`). |
| T5 | In the two-manifold detailed-balance model M2, the RbCs chopped-trap lifetime forces `κ_RbCs ≤ 2.980` (0.82 ms envelope, K = 21504) or `≤ 6.485` (1.7 ms envelope). | Theorem inside model M2 + certified numbers. |
| L6 | Exact spin-averaged quadrupole factor `c(I) = (I+1)(2I+3)/(80 I(2I−1))`. | Lemma (exact). |
| P7 | The free-molecule quadrupole strength of 23Na87Rb is 14.0–14.4 times that of 87Rb133Cs. The card's premise "hyperfine couplings are smaller in lighter species" is false for NaRb. It holds for NaK. | Fact from verified constants + L6. |
| P8 | With the Man–Groenenboom–Karman scaling `κ ∝ w²·S_Y(0)·τ0`, NaK39 needs a species-selective amplification of the spin-flip rate of **at least 180** (at least 83 with the most generous RbCs envelope). NaRb needs a factor of only **≥ 0.83** (no inversion). | Conditional estimate (assumptions A4–A6). |
| P9 | With the absolute calibration of Man et al. (Ω ≈ 0.06 for RbCs), the shortfall of hyperfine mixing is ≥ 5.8×10³ for NaK39 and ≥ 26 for NaRb. | Conditional estimate. |
| O10 | Exact species ordering: RbCs has `ρ k_B T ≈ 11.6` (dense resonances) and `T/E_vdW ≈ 0.75`. All three anomalous Na-based species have `ρ k_B T < 0.2` (sparse) and `T/E_vdW < 0.18`. | Exact arithmetic on verified inputs. Interpretation is physical, not a theorem. |

**Answer to the question in the card (partial).** Inside statistical (RRKM + golden-rule) kinetics, nuclear-spin mixing cannot produce the 23Na39K chopped-trap result. It would need flips faster than dissociation (C3). The established quadrupole mechanism gives flips thousands of times too slow (P9). An amplifier that fixes NaK39 but not RbCs must be species-selective by a factor ≥ 180 against the expected trend (P8). For 23Na87Rb the "species-trend paradox" as stated does not exist: its 87Rb quadrupole coupling is 3.7–3.8 times larger than in RbCs (P7), and the relative trend is not inverted (P8). There is still an absolute shortfall of ≥ 26 (P9). The quantities that do separate RbCs from all anomalous species are the resonance density per thermal energy and `T/E_vdW` (O10). These are the control parameters of the non-RRKM threshold mechanisms of Xu & Bohn (2026) and Jóźwiak & Karman (2026). The evidence therefore favours the second branch of the card: non-RRKM threshold/long-range scattering effects, without anomalously long nuclear-spin-mixed sticking times. This last sentence is a reasoned conclusion. It is not proved.

---

## 1. Setting and assumptions

A complex forms when two ground-state molecules reach short range. Let `S(t)` be the probability that a complex formed at `t = 0` has not dissociated back into two free molecules by time `t`, with no light present. RRKM theory with one open channel gives `S(t) = e^{-t/τ0}` with `τ0 = 2πħρ/N_out = hρ` (`N_out = 1`).

Chopped trap. The trap light has period `T = 1/f`. It is on for a fraction `D` of the period ("duty cycle"; called η in Gersema et al.). The dark time is `T_d = (1−D)T`.

Assumptions (all are the standard assumptions of the rate-equation (RE) model used by Gregory et al. 2020, Gersema et al. 2021, Bause et al. 2023 and Jóźwiak & Karman 2026):

* **A1 (saturated photo-loss).** A complex present while the light is on is destroyed with probability 1. A destroyed complex removes two molecules.
* **A2 (quasi-static formation).** The complex formation rate is constant over one period. This holds because the period (≤ 1 ms) is short compared with the density decay time (tens of ms).
* **A3 (no other loss in the dark).** In the dark a complex either dissociates into the incoming channel or survives. (Section 9 discusses relaxing this.)
* **A4 (spin-conserving exit).** Dissociation into the open channel happens only from the manifold `A` of complex states that have the incoming nuclear-spin quantum numbers, at rate `γ = 1/τ0`. States reached by nuclear-spin changes cannot dissociate into the open channel directly. For molecules in the hyperfine ground state no other channel is open.
* **A4' (first-step Markov).** While in `A`, the complex leaves `A` for spin-changed states at a constant total rate `k`. Define `κ = k τ0`.

Assumptions A5–A7 are used only for the estimates P8–P9. They are stated in Section 7.

---

## 2. Theorem 1 (chopped-trap functional)

**Theorem 1.** Under A1–A3 the ratio of the effective two-body loss coefficient in the chopped trap to the cw value is

```
L[S] = D + (1/T) ∫_0^{T_d} S(s) ds .
```

*Proof.* By A2, formation times are uniform over a period. A complex formed while the light is on is lost (A1). This gives the term `D`. A complex formed at time `u` after the start of the dark phase reaches the next bright phase after the time `T_d − u`. It is lost iff it has not dissociated by then, with probability `S(T_d − u)` (A3). Averaging over `u` uniform on `[0, T_d]` and weighting by `T_d/T` gives `(1/T)∫_0^{T_d} S(s) ds`. ∎

For `S = e^{-s/τ}`: `L_exp(τ) = D + (τ/T)(1 − e^{-T_d/τ})`. This is Eq. (2) of Jóźwiak & Karman (arXiv:2610.41075v2) with `Ωτ/2π = τ/T`.

**Lemma 1b (monotonicity).** `L[S]` is increasing in `S` pointwise. `L_exp(τ)` is increasing in `τ`: `dL_exp/dτ = (1/T)[1 − e^{-u} − u e^{-u}]` with `u = T_d/τ`, and `1 − e^{-u} − u e^{-u} ≥ 0` (it is 0 at `u = 0` and its derivative is `u e^{-u} ≥ 0`).

**Data map.** The excess survival is `N_mod/N_cw = (1 + n̄0 k_cw t)/(1 + n̄0 L k_cw t)` (Jóźwiak & Karman, below their Eq. (2)). It is decreasing in `L`. So a published RE-model statement "`τ_c > τ_lb`" at a measured point `(f, D)` is the statement `L_obs ≥ L_exp(τ_lb)` at that point. A statement "`τ_c ≤ τ_max`" is `L_obs ≤ L_exp(τ_max)`.

## 3. Theorem 2 (mixing only lengthens survival)

**Theorem 2.** Under A3–A4, `S(t) ≥ e^{-t/τ0}` for every internal dynamics of the complex.

*Proof.* Let `p_A(t)` be the probability to be in `A`. By A4, `dS/dt = −γ p_A ≥ −γ S` because `p_A ≤ S`. Grönwall gives `S(t) ≥ e^{-γ t}`. ∎

So nuclear-spin mixing always pushes `L` toward 1 ("no suppression"). The direction is right for the light species. The question is only the size of the effect.

## 4. Theorem 3 (first-step ceiling) and Corollary C3

**Theorem 3.** Under A3, A4, A4':

```
S(t) ≤ κ/(1+κ) + e^{-(1+κ)t/τ0}/(1+κ).
```

*Proof.* Start in `A`. By A4' the first event out of the current state class is either dissociation (rate `γ`) or a spin change (rate `k`). The probability that the first event is dissociation and occurs before `t` is `(γ/(γ+k))(1 − e^{-(γ+k)t})`. Such a complex has not survived. So `S(t) ≤ 1 −` that probability. Substitute `κ = k/γ`. ∎

Theorem 3 makes no assumption about what happens after a spin change. It allows any number of further states, any return dynamics and any non-exponential behaviour.

Insert Theorem 3 into Theorem 1:

```
U(κ) = D + (1−D) κ/(1+κ) + (τ0/T)·(1 − e^{-(1+κ)T_d/τ0})/(1+κ)² ,   L ≤ U(κ).
```

**Lemma 3b.** `U(κ)` is increasing in `κ`.
*Proof.* With `s = γ + k`, `x = s T_d`: `dU/ds = (γ/(s³T))·h(x)`, `h(x) = x(1+e^{-x}) − 2(1−e^{-x})`. `h(0) = 0`, `h'(x) = 1 − e^{-x} − x e^{-x}`, `h'(0) = 0`, `h''(x) = x e^{-x} ≥ 0`. So `h ≥ 0`. ∎ (Block [2] also checks `h, h' ≥ 0` on a grid.)

**Corollary C3 (required spin-flip rate).** If a hyperfine mechanism explains a published bound `τ_c > τ_lb` at `(f, D)`, then `U(κ) ≥ L_obs ≥ L_exp(τ_lb)`. By Lemma 3b, `κ > κ_c` where `U(κ_c) < L_exp(τ_lb)` is certified. Block [4]:

| species | τ0 | τ_lb (source) | f, D | certified κ_c |
|---|---|---|---|---|
| 23Na39K | 5.96 µs | 0.35 ms (Gersema) | 5 kHz, 0.5 | 6.622 |
| 23Na39K | 5.96 µs | 0.35 ms | 5 kHz, 0.25 | **4.316** |
| 23Na87Rb | 12.9 µs | 1 ms (Gersema arXiv v2) | 1 kHz, 0.33 | 2.668 |
| 23Na87Rb | 19 µs | 1 ms | 1 kHz, 0.33 | **2.658** |
| 23Na87Rb | 12.9 / 19 µs | 1 ms | 2 kHz, 0.33 | 5.616 / 5.598 |

The headline uses the weakest value for each species: **κ_NaK39 > 4.316, κ_NaRb > 2.658.** The bracket is tight: `U` at `κ_c + 10⁻⁵` already exceeds the target. For NaRb we use 1 ms (arXiv:2103.00510v2), not the 1.2 ms quoted in the review table; 1 ms gives the weaker bound.

Meaning: the hyperfine route needs the spin-changing rate to be at least 2.7–4.3 times the RRKM dissociation rate. The nuclear spins must scramble before a typical complex dissociates. In absolute units (block [4]): **k_NaK39 > 7.24×10⁵ s⁻¹** and **k_NaRb > 1.40×10⁵ s⁻¹**.

Comparison with the literature. Jachymski, Gronowski and Tomza (PRA 106, L041301 (2022)) argue that quadrupole and spin–spin couplings in the complex are "strong enough to couple different rotational manifolds to increase the density of states and lifetimes of the collision complexes, which is consistent with experimental results." They write that their "estimates of the rate of nuclear spin-changing processes for these molecules lie in the range of kHz." C3 makes this testable. A rate of order 10³–10⁴ s⁻¹ is 70–700 times below the NaK39 requirement. Only a rate near the top of a "kHz" range (≥ 7.2×10⁵ s⁻¹) would meet it. Man, Groenenboom and Karman (PRL 129, 243401 (2022)) instead conclude that "nuclear spin is conserved during collisions". C3 sides with Man et al. for NaK39 unless the rate is far above the order of magnitude that both groups discuss.

## 5. Theorem 4 (hyperfine phase-space factor)

Model. Complex states are products of a rovibrational multiplet with mechanical angular momentum `J` and a nuclear-spin multiplet with total spin `I` (four nuclei). In zero field, total `F = J + I`, `M_F` and parity are conserved. The quasiclassical density of rovibrational states at fixed `(J, M)` is `ρ_J = (2J+1)ρ_0` (Christianen, Karman, Groenenboom, PRA 100, 032708 (2019), Eqs. (27), (36); valid for `J` far below the classical maximum; here `J ≤ 20`). The incoming s-wave state of rotational-ground-state molecules has `J = 0`, so `F = I_in`.

**Theorem 4.** If all states with the incoming `F, M_F` and parity are accessible, the density of states grows from `ρ_0` to `K_F ρ_0` with

```
K_F = Σ_I n(I) Σ_{J=|F−I|}^{F+I} (2J+1) = (2F+1) · ∏_k (2 i_k + 1).
```

*Proof.* For each spin multiplet `I` (multiplicity `n(I)`) and each rovibrational multiplet `J` with `(J, I, F)` triangular, there is exactly one state with the given `F, M_F`. Their density is `n(I)(2J+1)ρ_0`. Use `Σ_{J=|F−I|}^{F+I}(2J+1) = (2F+1)(2I+1)` and `Σ_I n(I)(2I+1) = ∏(2i_k+1)`. ∎

Values (block [6], checked by explicit `M`-counting for every `F` of all four species): RbCs stretched `|3/2,7/2⟩`, `F = 10`: **21504**. NaRb stretched `|3/2,3/2⟩`, `F = 6`: **3328**. NaK39 `|−3/2,−1/2⟩` has `M_F = −4` and components `F = 4, 5, 6`: **2304, 2816, 3328**. These agree with the order-of-magnitude statements "∼10³" and "∼10⁴" in footnote [96] of Bause et al., J. Phys. Chem. A 127, 729 (2023).

Consequence. The light species need lifetime ratios `τ_lb/τ0` of only 58.7 (NaK39) and 77.5 (NaRb). This is far below `K_F`. **Phase-space size is not the bottleneck. The spin-flip rate κ is.**

## 6. Theorem 5 (RbCs caps the spin-flip rate)

Model M2. Manifold `A` (fraction `1/K` of the accessible states) and manifold `B` (the rest). `A → exit` at rate `γ`, `A → B` at rate `k`, `B → A` at rate `r = k/(K−1)` (detailed balance in the microcanonical ensemble). This is the simplest model in which mixing raises the mean lifetime to `Kτ0`.

**Theorem 5.** In M2, `S(t) ≥ A(κ) e^{-t/(Kτ0)}` with `A(κ) = (aκ − 1/K)/(1 + aκ)`, `a = K/(K−1)`. `A` is increasing in `κ`.

*Proof.* The Laplace transform of `S` is `Ŝ(s) = (s+r+k)/(s² + s(γ+k+r) + γr)`. Its poles are `−λ_±`, `λ_+ + λ_- = γ+k+r`, `λ_+λ_- = γr`. The quadratic is `−γk ≤ 0` at `λ = γ`, so `λ_- ≤ γ ≤ λ_+`. Then `S = c_+e^{-λ_+t} + c_-e^{-λ_-t}` with `c_+ = (γ − λ_-)/(λ_+−λ_-) ≥ 0` and `c_- = (k + r − λ_-)/(λ_+ − λ_-)`. Next, `λ_+ ≥ k + r` (since `λ_+ − k − r = γ − λ_- ≥ 0`), so `λ_- = γr/λ_+ ≤ γr/(k+r) = γ/K`. Also `λ_+ − λ_- ≤ γ + k + r`. So `c_- ≥ (k + r − γ/K)/(γ + k + r) = A(κ)`. Drop the `c_+` term. `dA/dκ = a(1+1/K)/(1+aκ)² > 0`. ∎

With Theorem 1: `L ≥ D + A(κ)(Kτ0/T)(1 − e^{-T_d/(Kτ0)})`. RbCs data (Gregory et al. PRL 124, 163402 (2020): `τ_c = 0.53 ± 0.06` ms with ±0.11 ms systematic, `f = 1.5` kHz, `D = 0.25`, `τ0 = 0.253` ms) give `L_obs ≤ L_exp(τ_max)`. Solving `A(κ*) = A_max` in closed form (block [5]):

| RbCs envelope τ_max | K = 100 | K = 1000 | K = 21504 |
|---|---|---|---|
| 0.82 ms (0.53 + 3·0.06 + 0.11) | 3.110 | 2.992 | **2.980** |
| 1.7 ms (0.8 + 3·0.3, Gregory et al. NJP 2021 via the review table) | 7.006 | 6.532 | 6.485 |

For `K = 2` there is no bound (negative control NC9). Theorem 5 needs a large accessible manifold. This is exactly the regime that the hyperfine hypothesis needs.

## 7. Species scaling of the spin-flip rate

**Lemma 6.** For the quadrupole Hamiltonian `H_Q = (eQq/(4I(2I−1)))(3I_z'² − I²)` the spin-averaged mean square is `⟨H_Q²⟩ = (1/(2I+1)) Tr H_Q² = c(I)(eQq)²` with `c(I) = (I+1)(2I+3)/(80 I(2I−1))`. It is independent of the axis direction.
*Proof.* `Σ_m (3m² − I(I+1))² = I(I+1)(2I+1)(2I−1)(2I+3)/5`. Divide by `(2I+1)·16I²(2I−1)²`. ∎ (Exact check for `I = 1 … 9/2` in block [7].) `c(3/2) = 1/16`, `c(7/2) = 3/112`, `c(4) = 11/448`.

Define `w² = Σ_nuclei c(I)(eQq)²` per molecule. Verified constants (MHz):

| molecule | eQq (lighter atom) | eQq (heavier atom) | source | w² (MHz²) | w²/w²(RbCs) |
|---|---|---|---|---|---|
| 87Rb133Cs | −0.80929(113) | 0.05998(186) | expt, A&H 2017 Table II | 0.04091–0.04115 | 1 |
| 23Na87Rb | −0.139(40) | −3.048(13) | expt, Guo et al. 2018 | 0.5763–0.5876 | **14.0–14.4** |
| 23Na40K | −0.187(35) | 0.899(20) | expt, A&H 2017 Table II | 0.0204–0.0238 | 0.50–0.58 |
| 23Na39K | −0.133 | −0.613 | theory, A&H 2017 Table I, ±20 % | 0.0157–0.0354 | 0.38–0.87 |

**P7.** The 87Rb nucleus carries the dominant coupling in both NaRb and RbCs, with the same spin `i = 3/2`. Its coupling constant is 3.74–3.79 times larger in NaRb. So the statement "intramolecular hyperfine (e.g., nuclear electric quadrupole) couplings … are smaller in lighter species" in the card is **false for 23Na87Rb**. It is true for both NaK isotopologues.

**Scaling (assumptions).**
* **A5 (Man–Groenenboom–Karman model).** The quadrupole coupling in the complex has the free-molecule form, and the molecular axis reorients chaotically (Man, Groenenboom, Karman, PRL 129, 243401 (2022), Section VII of the supplement, Eqs. (44)–(49)). The mean-square coupling between chaotic eigenstates follows the Feingold–Peres form `⟨W²⟩ ∝ (eQq)²·S_Y(0)/(ħρ0)` (their Eq. (47)).
* **A6 (golden rule).** The spin-changing rate is `k = (2π/ħ)⟨W²⟩ρ_2` with `ρ_2 = 5ρ_0` (`J = 0 → 2`). Then `κ = kτ0 = 4π²⟨W²⟩ρ0ρ2 ∝ w²·S_Y(0)·τ0`.
* **A7 (correlation spectra).** `S_Y(0)` ratios: NaK/RbCs ∈ [1144/2970, 1153/2932] = [0.385, 0.393] from Man et al. Table VI. For NaRb no value is published. We assume `S_Y(NaRb) ≤ S_Y(RbCs)`. A lighter complex moves faster, so this is the generous direction for the hyperfine hypothesis.

Then `κ_s/κ_RbCs = (w_s²/w²_RbCs)(S_Y,s/S_Y,RbCs)(τ0,s/τ0,RbCs)`.

**P8 (required species selectivity).** The data require `κ_s/κ_RbCs ≥ κ_c,s/κ*_RbCs`. The scaling gives an upper value. Their ratio is the factor `G` by which an unknown mechanism must favour species `s` over RbCs (block [8]):

* NaK39: required ≥ 1.448, expected ≤ 8.02×10⁻³, **G ≥ 180**. With the 1.7 ms RbCs envelope, G ≥ 83.
* NaRb (τ0 = 19 µs, the choice that favours the hypothesis): required ≥ 0.892, expected ≤ 1.079, **G ≥ 0.83**. There is no trend inversion for NaRb.

**P9 (absolute calibration).** Man et al. define `Ω = (ρ0 + ρ2)·W_rms` and report `Ω ≈ 0.06` for both RbCs transitions (`Δm = 1, 2` from the stretched Rb state) and `Ω = 0.003, 0.001` for NaK (40K, `i = 4`). With `ρ2 = 5ρ0`, A6 gives `κ = 4π²·(5/36)·Ω² = (5π²/9)Ω²` per transition. Sum the two transitions and the two molecules. We treat the quoted Ω as rounded: `[0.055, 0.065]`, `[0.0025, 0.0035]`, `[0.0005, 0.0015]`. Block [9]:

* `κ_RbCs(Man) ∈ [0.066, 0.093]`. This is below the cap 2.98 of Theorem 5. It is consistent with the RbCs data.
* `κ_NaK(Man, 40K) ∈ [7.1×10⁻⁵, 1.6×10⁻⁴]`.
* Shortfall `κ_c / κ_expected`: NaK39 (scaled from RbCs) **≥ 5.8×10³**; NaK (Man's direct number, 40K) ≥ 2.7×10⁴; NaRb (scaled) **≥ 26.6**.

So the established quadrupole mechanism misses the NaK39 requirement by more than three orders of magnitude. It misses NaRb by more than one order. A uniform enhancement of all hyperfine flip rates is bounded by RbCs to about `2.98/0.093 ≈ 32`. That is not enough for NaK39 and only marginal for NaRb.

Note on interpretation. Man et al. compare Ω with 1. The relevant criterion for "the spins scramble during one sticking time" is `κ ≳ 1`, i.e. `Ω ≳ 3/(π√5) ≈ 0.43`. Both criteria lead to the same conclusion here.

## 8. Species ordering of the threshold parameters (O10)

Two dimensionless numbers per experiment (block [10]):

* Resonances per thermal energy `N_T = ρ k_B T = τ0 k_B T/h` (`N_out = 1`). Xu & Bohn (arXiv:2604.12063v3) separate the dense regime (`N_T ≫ 1`, RRKM meaningful) from the sparse regime (`N_T ≪ 1`, "the RRKM result essentially has no meaning in this regime").
* `T/E_vdW` with Gao's energy `E_vdW = ħ²/(2μβ6²)`, `β6 = (2μC6/ħ²)^{1/4}`. In atomic units `E_vdW = (2μ)^{-3/2} C6^{-1/2}`. C6 values from Jóźwiak & Karman Table I. Our values reproduce their quoted 11.6 µK (NaK) and ≈ 2.8 µK (NaRb). For RbCs we get 2.93 µK; they write "2 µK ≈ E_vdW/k_B".

| system | τ0 | T | N_T = ρk_BT | E_vdW/k_B | T/E_vdW | chopped/dark-trap result |
|---|---|---|---|---|---|---|
| 87Rb133Cs | 253 µs | 2.2 µK | **11.5–11.6** | 2.93 µK | **0.75** | agrees with RRKM within ×2 |
| 23Na87Rb | 19 µs | 0.5 µK | 0.197–0.198 | 2.87 µK | 0.174 | no suppression |
| 23Na40K (p-wave) | 18 µs | 0.5 µK | 0.187–0.188 | 11.3 µK | 0.044 | no suppression |
| 23Na39K | 5.96 µs | 0.3 µK | 0.0372–0.0373 | 11.6 µK | 0.026 | no suppression |

Both numbers cut the four systems exactly along the observed line. RbCs is the only dense, near-`E_vdW` system. All anomalous systems are sparse (`N_T < 0.2`) and deep in the threshold regime (`T/E_vdW < 0.18`). In that regime quantum reflection from the van der Waals tail is strong. Jóźwiak & Karman show that quantum reflection "fundamentally alters loss dynamics, removing the tension between recent experiments and predicted sticking times." The trend of these parameters has the right sign. The trend of the hyperfine coupling (Section 7) does not, at least for NaK.

Caution. `N_T` and `T/E_vdW` both correlate with mass. So does `τ0`. A correlation over four systems does not prove a mechanism.

## 9. What is open

1. **EFG inside the complex.** All estimates use the free-molecule form of the quadrupole coupling (A5). Jachymski, Gronowski, Tomza (PRA 106, L041301 (2022)) compute interaction-induced variations of the hyperfine parameters of the (23Na39K)₂ complex (their Fig. 2); Bause et al. summarise that "the couplings are strongly geometry-dependent". A complex-specific EFG could change `w²`. To rescue the hyperfine route for NaK39 it must raise the flip rate by ≥ 5.8×10³ relative to the free-molecule scaling, and the rise must be ≥ 180 times larger in NaK than in RbCs.
2. **NaRb correlation spectrum.** `S_Y(0)` for NaRb+NaRb is not published. A7 is an assumption.
3. **Electronic-spin or conical-intersection channels.** Not treated. They would add new exit channels or new couplings. Theorems 1–3 still hold if they keep the structure of A3–A4.
4. **Dark-loss channels (A3).** If complexes can be lost in the dark (escape from the trap, residual light), the data map changes. Bause et al. note that box-trap complexes are mostly lost by leaving the trap. The present bounds use only the chopped-trap data of bosonic NaK39 and NaRb.
5. **Non-RRKM scattering.** We do not compute the threshold dynamics. We only show that the parameters that control it order the species correctly. A full answer needs a model with no free short-range phase per state, or a measurement (for example the collision-energy or `E`-field dependence suggested by Jóźwiak & Karman and by Bause et al.).
6. **Identical-nuclei symmetry and parity** in Theorem 4 are handled by the assumption that they reduce `ρ_J` by the same factor for all `J`.
7. **The 23Na40K box-trap data** (p-wave) are not analysed quantitatively. The review attributes them to the p-wave threshold factor (τ_RRKM 4.9 ms with recollision).

## 10. Sources (all read online for this work)

* Problem page: https://openrsi.foundation/openrsi-physics/commons/p/PC-002324/
* R. Bause, A. Christianen, A. Schindewolf, I. Bloch, X.-Y. Luo, J. Phys. Chem. A 127, 729 (2023), arXiv:2211.10223v2 — Table I (τ_exp, τ_RRKM), Eq. (1), footnote [96], Section IV B. Quote: "to explain the increased sticking times for the lighter bialkali molecules, the effect of the hyperfine degrees of freedom would have to be much stronger than it is for heavy species. This is the opposite of what one should expect, since both the hyperfine couplings and τRRKM are smaller for lighter bialkalis."
* H. J. Jóźwiak, T. Karman, arXiv:2610.41075v2 (2026) — Eq. (2), Table I (C6, τ values), E_vdW values, duty cycles.
* K. B. Xu, J. L. Bohn, arXiv:2604.12063v3 (2026), doi:10.1103/q4fv-8nc4 — dense/sparse regimes.
* P. Gersema et al., PRL 127, 163401 (2021), arXiv:2103.00510v2 — `f`, η, temperatures, `τ_c,NaK > 0.35 ms`, `τ_c,NaRb > 1 ms`. Quote: "we do observe near-universal loss even at the lowest chopping frequencies we can probe."
* P. D. Gregory, J. A. Blackmore, S. L. Bromley, S. L. Cornish, PRL 124, 163402 (2020), arXiv:2002.04431v2 — `τ_c = 0.53 ± 0.06` ms, ±0.11 ms systematic, 75 % dark, `f_mod = 1.5` kHz, 2.2 µK.
* A. Christianen, T. Karman, G. C. Groenenboom, PRA 100, 032708 (2019), arXiv:1905.06691v3 — `ρ_J ∝ (2J+1)`, 0.124 µK⁻¹ / 5.96 µs (NaK), Table I (NaRb 12.9 µs, RbCs 253 µs).
* M. P. Man, G. C. Groenenboom, T. Karman, PRL 129, 243401 (2022), arXiv:2203.13598v3 — Ω definition (Eq. 31), Eqs. (44)–(49), Table VI, Ω values. Quote: "we find nuclear spin is conserved during collisions."
* J. Aldegunde, J. M. Hutson, PRA 96, 042506 (2017), arXiv:1708.05734v2 — Tables I, II.
* M. Guo et al., PRA 97, 020501 (2018), arXiv:1801.00108v1 — NaRb (eqQ)_Na = −0.139(40) MHz, (eqQ)_Rb = −3.048(13) MHz.
* K. Jachymski, M. Gronowski, M. Tomza, PRA 106, L041301 (2022), arXiv:2110.07501v2 — abstract, Fig. 2, spin-change rate "in the range of kHz".
* NIST CODATA 2022 (h, k_B, hartree–kelvin, electron mass in u) and NIST Atomic Weights and Isotopic Compositions (masses of 23Na, 39K, 40K, 87Rb, 133Cs).
