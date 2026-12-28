# OP-0038: finite-copy optimality of displacement concentration for mixed Gaussian probes

**Contributor:** Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

**Status: partial result, affirmative where proved.** The full conjecture is not proved, and no counterexample was found.

## 1. Result

Write `RHS_m = (m-1) C + F_1(ν, √m v, H)`. The bound `F_m ≥ RHS_m` is known (concentration). Let `h1, h2` be the eigenvalues of `H`. The objective is unchanged by `H → -H`, so take `h1 ≥ |h2|`, `h1 > 0`. Put

```
S̄ = (ν²-1)/(2ν),   R̄ = (ν²+1)/(2ν).
```

**Theorem A (all large m, every model).** `F_m = RHS_m` for every `m ≥ 2` with

```
2 m |v|² ≥ h1² S̄ - (h1²+h2²)/2 + h1 (h1-h2) R̄ .                     (T)
```

For these `m` ideal homodyne is optimal on the bright output, and

```
F_m = (m-1) C + max_{|e|=1} [ 2m (v·e)²/ν + (eᵀHe)²/(2ν²) ] .
```

So for each model `(ν, v, H)` the conjecture can fail only at finitely many `m`, all below an explicit number.

**Theorem B (uniform gap).** For every model and every `m ≥ 2`,

```
0 ≤ F_m - RHS_m ≤ (h1-h2)²/(8ν²) .
```

The bound does not grow with `m`. The possible gain per copy from coupling the outputs is `O(1/m)`, and it is zero once (T) holds.

**Theorem C (equality for every m ≥ 2)** holds in each of these cases:

1. `v` is an eigenvector of `H` (this includes `H ∝ I`);
2. `v⊥ᵀ H v⊥ = 0`, where `v⊥ ⟂ v`;
3. `Tr H = 0` and `1 < ν ≤ 2`, for every direction of `v`.

The example in the problem (`ν=2`, `v=(1/5,1/5)`, `H=diag(1,-1)`) is in case 2 and in case 3. Hence **`F_4 = 147/200` exactly**.

**Theorem D (one-mode certificate).** With `g_λ` defined in (8), for every `m`,

```
F_m ≤ (m-1) C + min_λ max_{b,ψ} g_λ(b,ψ).
```

Equality with `RHS_m` follows if the min-max equals `F_1(ν,√m v,H)`. This is a two-variable test. It involves no joint seed.

**Open.** Models with `m` below (T) that are outside Theorem C and fail the test in Theorem D. See section 9.

## 2. Seeds

**Pure seeds suffice.** Let `M` be a seed. By Williamson, `M ≥ M0` for a pure seed `M0`. The outcome for `M` is the outcome for `M0` plus independent Gaussian noise that does not depend on θ. Fisher information cannot increase.

**Form of K.** A pure seed is `M = Oᵀ diag(z_i, 1/z_i) O`, with `O` orthogonal symplectic and `0 < z_i ≤ 1`. So

```
K = Oᵀ diag(α_i, β_i) O,   α_i = 1/(ν+z_i),   β_i = z_i/(1+ν z_i).
```

Homodyne is `z_i = 0`. With `0 ≤ z_i ≤ 1` the set is compact, the objective is continuous, and the supremum is a maximum over this set.

**Half-sum and half-difference.** Put `a_i = (α_i+β_i)/2`, `b_i = (α_i-β_i)/2`, `s = ν²-1`. Direct substitution gives

```
(ν - s a)² - (s b)² = 1,   0 ≤ b ≤ 1/(2ν),   a = a(b) = (ν - √(1+s²b²))/s .      (1)
```

`a(b)` is concave and decreasing. The value `b = 1/(2ν)` is homodyne.

**Complex form.** Use the eigenframe of `H` and write a real vector as `ζ = x + ip ∈ C^m`. Let `U` be the unitary of `O`. Then `Kζ = Aζ + B ζ̄` with

```
A = U† diag(a) U   (Hermitian),     B = U† diag(b) Ū   (symmetric).
```

`H_m ζ = tζ + τ ζ̄` with `t = (h1+h2)/2 ≥ 0`, `τ = (h1-h2)/2 ≥ 0`.

**Concentration.** A real orthogonal mixer sends `v_m` to `(√m v, 0, …, 0)` and fixes `H_m`. It maps the seed set onto itself. So the mean derivative sits in mode 1. Write it as `r e^{iφ}` with `r² = m|v|²`. Below, `f` is the objective.

## 3. Master inequality

Let `K H_m ζ = Pζ + Q ζ̄`, with `P = tA+τB`, `Q = τA+tB`. The complex-linear part of `(KH_m)²` is `P² + Q Q̄`. A real trace is `2 Re` of the complex trace of the linear part. Hence

```
f = t² Σ(a_i²+b_i²) + 4tτ Re Tr(AB) + τ² [Re Tr B² + Tr A Ā]
    + 2r² [A_11 + Re(e^{-2iφ} B_11)] .                                (2)
```

Three exact facts (Frobenius norms):

```
Tr A Ā   = Σ a_i² - 2‖Im A‖² ,     Re Tr B² = Σ b_i² - 2‖Im B‖² ,
Re Tr AB = Σ a_i b_i (1 - 2 Σ_j (Im U_ij)²) .
```

The last one uses `Tr AB = Σ_i a_i b_i Σ_j Ū_ij²` and `Σ_j |U_ij|² = 1`.

Write `Ū_i1 = √p_i e^{iψ_i/2}`, so `p_i ≥ 0`, `Σ p_i = 1`, `A_11 = Σ p_i a_i`, `B_11 = Σ p_i b_i e^{iψ_i}`. Keep only `(Im B_11)²` from the two norms and only `j = 1` from the last sum. The dropped terms are nonnegative losses. With

```
d(b)   = (t²+τ²)(a²+b²) + 4tτ ab ,
ℓ(b,ψ) = -4tτ ab (1-cos ψ) + 2r² [a + b cos(ψ-2φ)] ,
```

this gives

```
f ≤ Φ := Σ_i d(b_i) + Σ_i p_i ℓ(b_i,ψ_i) - 2τ² (Σ_i p_i b_i sin ψ_i)² .        (3)
```

**One mode.** For `m = 1`, (3) is an equality. The one-mode objective is

```
g(b,ψ) = d(b) + ℓ(b,ψ) - 2τ² b² sin²ψ ,   max g = F_1(ν, √m v, H),   max d = C.   (4)
```

`C = max d` holds because, for zero mean, the maximum over ψ is at `ψ = 0`.

**Proof of Theorem B.** Put `y_i = b_i sin ψ_i`. From (3) and (4),

```
Φ = Σ p_i g(b_i,ψ_i) + Σ (1-p_i) d(b_i) + 2τ² Var_p(y) .             (5)
```

The first sum is at most `F_1(√m v)`. The second is at most `(m-1) C`. Since `|y_i| ≤ 1/(2ν)`, the variance is at most `1/(4ν²)`. So the gap is at most `τ²/(2ν²) = (h1-h2)²/(8ν²)`. ∎

## 4. Theorem C, cases 1 and 3

**Case 1.** If `v` is an eigenvector of `H`, then `e^{2iφ} = ±1`. Drop the last term of (3). Each `ℓ(b_i,ψ_i)` is affine in `cos ψ_i`, so its maximum is at `cos ψ_i = ±1`. There `sin ψ_i = 0`, so `d + ℓ = g`. Thus `f ≤ Σ d(b_i) + Σ p_i [g_i - d(b_i)]` with `g_i ≤ F_1(√m v)`. The bound is affine in `p`, so its maximum is at a vertex. That gives `F_1(√m v) + (m-1) C`. For `H ∝ I` every `v` is an eigenvector. ∎

**Case 3.** Here `t = 0` and `d(b) = τ²(a²+b²)`. With `R = √(1+s²b²)`,

```
s²(a²+b²) = 2R² - 2νR + ν² - 1 .
```

This increases in `R` for `R ≥ ν/2`. Since `R ≥ 1 ≥ ν/2`, `d` is nondecreasing in `b`.

Put `b* = Σ p_i b_i` and `Y = Σ p_i b_i sin ψ_i`, `X = Σ p_i b_i cos ψ_i`. Then `X² + Y² ≤ b*² ≤ 1/(4ν²)`. Choose `X'` with `X'² = b*² - Y²` and `X' cos 2φ ≥ 0`. Let `(b*, ψ*)` be the one-mode point with `b* e^{iψ*} = X' + iY`. Then:

- `Σ p_i a(b_i) ≤ a(b*)`, since `a` is concave;
- `X cos 2φ ≤ X' cos 2φ`, since `|X| ≤ |X'|`;
- `d(b*) ≥ min_i d(b_i)`, since `b* ≥ min_i b_i` and `d` is nondecreasing;
- the other `m-1` values of `d` are at most `C`;
- the penalty `-2τ²Y²` is the same.

So `Φ ≤ (m-1) C + g(b*,ψ*) ≤ RHS_m`. ∎

## 5. Theorem C, case 2

Use the frame `(v/|v|, v⊥/|v|)` in each mode. This is a rotation in `SO(2)`, so it is symplectic. In this frame `H = [[α, β],[β, 0]]`.

**Change of variable.** Put `W = ν I - s K`. For `K = (ν+M)^{-1}` this is `W = (νM+I)(M+ν)^{-1}`. If `M` has eigenvalue pairs `(z, 1/z)`, then `W` has pairs `(ζ, 1/ζ)` with `ζ = (νz+1)/(ν+z)`. So `W` is a pure covariance with `1/ν ≤ W ≤ ν`. Conversely every such `W` comes from a pure seed or a homodyne limit. Since `W` and `W^{-1}` commute, `(W - 1/ν)(ν - W) ≥ 0` gives

```
W + W^{-1} ≤ ν + 1/ν .                                               (6)
```

**Normal form.** Order the coordinates as (all `v`-quadratures, all `v⊥`-quadratures). Write `W = [[N, R],[Rᵀ, Q]]`. A real orthogonal mixer makes `N` diagonal, `N = diag(w_k)`. It fixes `H_m`, and it turns the mean derivative into `√m |v| (o, 0)` with a real unit vector `o`. Purity `WΩW = Ω` gives

```
R = N G with G real symmetric,     N Q - R² = I .                    (7)
```

**The objective.** We have `s² Tr(KH_m)² = ν² Tr H_m² - 2ν Tr(W H_m²) + Tr(W H_m)²`. The `(v⊥,v⊥)` entry of `H` is zero, so by (7)

```
Tr(W H_m)² = α² Σ w_k² + 2β² [Tr R² + Tr NQ] + 4αβ Tr(N R)
           = α² Σ w_k² + 2β² Σ (2 w_k Q_kk - 1) + 4αβ Σ w_k R_kk ,
Tr(W H_m²) = (α²+β²) Σ w_k + 2αβ Σ R_kk + β² Σ Q_kk .
```

Only `w_k`, `Q_kk` and `R_kk` occur, and `R_kk` occurs linearly. The mean term is `2m|v|² Σ o_k² (ν-w_k)/s`.

**Comparison with products.** Put `c_k = √(w_k Q_kk - 1)`. By (7), `c_k² = (R²)_kk = Σ_j w_k w_j G_kj² ≥ w_k² G_kk² = R_kk²`. So `R_kk` is an average of `+c_k` and `-c_k`. The matrix `W_k^± = [[w_k, ±c_k],[±c_k, Q_kk]]` has determinant 1. The `(k,k)` entry of (6) in the `v`-block reads `w_k + Q_kk ≤ ν + 1/ν`, because `(W^{-1})` has `v`-block `Q`. So `W_k^±` is an admissible one-mode point. For it `2 w_k Q_kk - 1 = c_k² + w_k Q_kk`, so its one-mode objective has exactly the terms above.

Hence `f` equals the average, over independent signs, of `Σ_k [cov(W_k^±) + o_k² mean(w_k)]`. Here `cov(W_k^±) ≤ C` and `cov(W_k^±) + mean(w_k) ≤ F_1(√m v)`. Each bracket is affine in `o_k²`, and `Σ o_k² = 1`. So `f ≤ (m-1) C + F_1(√m v)`. ∎

## 6. Theorems D and A

**Proof of D.** For real `λ`, `-2τ²y² ≤ 2τ²λ² - 4τ²λ y`. Use this in (3) with `y = Σ p_i b_i sin ψ_i`. The result is affine in `p` for fixed `(b_i, ψ_i)`, so its maximum is at a vertex. Define

```
g_λ(b,ψ) = g(b,ψ) + 2τ² (b sin ψ - λ)² .                             (8)
```

At a vertex the bound is one value of `g_λ` plus `m-1` values of `d`. ∎

**Consequence.** If some `λ` and some maximizer `(b*,ψ*)` of `g_λ` satisfy `λ = b* sin ψ*`, then `max g_λ = g(b*,ψ*) ≤ F_1`, and `F_m = RHS_m`.

**Proof of A.** Use the scaled variables `S = s b`, `R = √(1+S²)`, `X = S cos ψ`, `Y = S sin ψ`. By (1), `s a = ν - R` and `0 ≤ S ≤ S̄`. At `S = S̄`, `R = R̄`, and `ν - R̄ = S̄`. Put

```
μ = t²+τ² = (h1²+h2²)/2,   κ = 2tτ = (h1²-h2²)/2,   σ = s m|v|².
```

Then, up to a constant,

```
(s²/2) g = μ(R² - νR) + κ(ν-R) X - σR + σ(X cos 2φ + Y sin 2φ) - τ²Y² .
```

*Step 1: the circle `S = S̄` (homodyne).* Let `e(ψ) = (cos ψ, sin ψ)` and `M0 = (κS̄ + σ cos 2φ, σ sin 2φ)`. On the circle the ψ-dependent part is `S̄ [M0·e(ψ) - τ²S̄ sin²ψ]`. Let `ψ*` maximize it, and choose `sλ = S̄ sin ψ*`. In `g_λ` the ψ-dependent part on the circle becomes `S̄ M·e(ψ)` with `M = M0 - (0, 2τ²S̄ sin ψ*)`.

Claim: `M·e(ψ*) = |M|`. Stationarity of `ψ*` gives `M·e'(ψ*) = 0`, so `M` is parallel to `e(ψ*)`. It remains to fix the sign.

- Comparison of `ψ*` with `π-ψ*` gives `M0_x cos ψ* ≥ 0`. If `M0_x cos ψ* ≠ 0`, then `M·e(ψ*)` has the sign of `M_x cos ψ* = M0_x cos ψ* > 0`.
- If `cos ψ* = 0`, the second-order condition gives `M0·e(ψ*) - 2τ²S̄ ≥ 0`. This is `M·e(ψ*) ≥ 0`.
- If `M0_x = 0` and `cos ψ* ≠ 0`, stationarity gives `M = 0`.

So `ψ*` maximizes `g_λ` on the circle.

*Step 2: a lower bound for `|M|`.* Compare `ψ*` with `2φ`:
`M0·e(ψ*) - τ²S̄ sin²ψ* ≥ σ + κS̄ cos 2φ - τ²S̄ sin²2φ`. Hence

```
|M| = M0·e(ψ*) - 2τ²S̄ sin²ψ* ≥ σ - (κ + 2τ²) S̄ .                   (9)
```

*Step 3: inside the disc.* At radius `S`, the vector `M` is replaced by `M + κ(R̄-R)(1,0)`. Put `ΔR = R̄-R`. Let `D` be `(s²/2)` times [the circle maximum of `g_λ` minus the maximum at radius `S`]. Since `S̄²-S² = ΔR(R̄+R)`,

```
D ≥ μ ΔR (R̄+R-ν) - σΔR + (S̄-S)|M| - κ S ΔR .
```

Also `S̄-S = ΔR (R̄+R)/(S̄+S) ≥ ΔR R̄/S̄`, because `R/S ≥ R̄/S̄`. With `R ≥ 1`, `S ≤ S̄` and `ν - R̄ = S̄`, `D ≥ 0` follows if

```
|M| R̄/S̄ ≥ σ + μ(S̄-1) + κS̄ .
```

By (9) it is enough that `σ(R̄/S̄ - 1) ≥ μ(S̄-1) + κS̄ + (κ+2τ²) R̄`. Now `R̄/S̄ - 1 = 2/(ν²-1)`, `μ+κ = h1²` and `κ+2τ² = h1(h1-h2)`. The condition is exactly (T).

So under (T) the homodyne point `(1/(2ν), ψ*)` maximizes `g_λ`, and `λ = b* sin ψ*`. The consequence of D gives `F_m = RHS_m`. The same point maximizes `g ≤ g_λ`, so the bright optimum is homodyne. For homodyne along a unit vector `e`, `K = eeᵀ/ν`, which gives the closed form. ∎

## 7. The example in the problem

`ν=2`, `v=(1/5,1/5)`, `H=diag(1,-1)`, `m=4`. Then `t=0`, `τ=1`, `φ=π/4`, `s=3`, `σ=24/25`.

- `C`: `9(a²+b²) = 2R²-4R+3` is convex on `1 ≤ R ≤ 5/4`. The end values give `max(1/9, 1/8) = 1/8`.
- Bright mode: `(9/2) g = const + X² + σY - (ν+σ)√(1+X²+Y²)`. For fixed `Y` this is convex in `X²`. So the maximum is at `X=0` or on the circle.
  - On the circle the maximum is `1681/5000`.
  - At `X=0` the maximum of `σY - (ν+σ)√(1+Y²)` is `-√((ν+σ)²-σ²) = -14/5`. This gives `g = 9/25`, attained at `z = 1/3`.
- So `F_1(√4 v) = 9/25`, and `F_4 = 3/8 + 9/25 = 147/200`.

The verifier also reproduces `4F_1 = 841/1250`, `139/200` and `41/50` from the problem statement.

Threshold (T) for this model is `m ≥ 15`. At `m = 4` homodyne is not optimal on the bright output (`1681/5000 < 9/25`). So the closed form of Theorem A does not extend to all `m`.

## 8. Why two natural routes do not finish the proof

1. **Comparison at a fixed bright-quadrature spectrum.** Section 5 compares a joint seed with products that have the same `w_k`. For `det H > 0` this stronger claim is false. Exact example, in an eigenframe with diagonal `H`: `ν=6`, `w=(1/4,4)`, `G` off-diagonal with entry `2/5`.
   - For `H=I` the coupled covariance term exceeds the best product with the same `w_k` by `113/109375`.
   - For `H=diag(1,9/10)` it exceeds it by `314109/306250000`.

   These are not counterexamples to the conjecture. By Theorem C, case 1, the conjecture holds for `H=I`.
2. **The relaxation Φ alone.** `Φ` can exceed `RHS_m`. Second-order perturbation theory predicts this for `Tr H = 0`, `ν = 1+√2`, `cos 2φ = √2-1` and small `|v|`, where heterodyne and homodyne tie on the dark outputs. Floating-point maximization of `Φ` agrees. This observation is not certified. A full proof must keep some of the losses dropped in (3).

## 9. What remains open

The equality is not proved when all of these hold: `m` is below (T); the model is outside Theorem C; the test in Theorem D fails.

Numerical evidence, not a proof and not part of the verifier:

- Local optimization over joint seeds for about 350 random models (`m = 2` and `3`) gave no excess above rounding error.
- About 220 models tuned to a tie on the bright output, at or near a tie on the dark outputs (`m = 2`), gave no excess above about `1e-8`.
- For `det H ≤ 0` and `m = 2`, the claim in item 1 of section 8 survived about 5000 random models and a local adversarial search. A proof for all `m` would settle the conjecture for `det H ≤ 0`.

## 10. Relation to the literature

- **[1]** J. Navarro, S. Morelli, M. Sanz, M. Mehboudi, *On super additivity of Fisher information in fully Gaussian metrology*, Quantum Sci. Technol. **11**, 0450f4 (2026), arXiv:2512.20534. It proves additivity when only one moment changes. It gives the separate-term upper bound (17), the concentration network (18) and the asymptotic statement (19). It leaves optimal strategies for few copies open. The concentration scheme and the lower bound `F_m ≥ RHS_m` used here come from this line of work. Its threshold `m0` concerns the onset of superadditivity. It is not threshold (T).
- **[2]** Anonymous, *One bright mode is enough*, Evidence Press, 31 October 2026, v1.0.0-candidate (unrefereed). It states the exact finite-copy formula for pure single-mode probes and lists mixed probes as open. The closed form in Theorem A has the same structure. Its proof was not checked and is not used here.
- **New here, to the contributor's knowledge:** Theorems A–D for mixed probes (`ν > 1`). The literature check was limited to these two sources and the references in the problem statement. The main text of [1] was read in its arXiv HTML version, but its later sections and appendices only in summary.

The proofs have not been independently reviewed.

## 11. Verification

Run `python3 verify_all.py` (standard library, one thread, under one second). It uses exact rational arithmetic, with rigorous rational bounds for square roots.

| Check | Content |
|---|---|
| 1 | pure seeds, relation (1), the map `K ↔ W`, inequality (6) |
| 2a | the exact identity `f = Φ - (nonnegative losses)`, and (5), for `m = 2,3,4` |
| 2b | control: the variance term in (5) is needed |
| 3 | the equality in section 5, for `m = 2,3,4` |
| 4 | the example in section 7, certified |
| 5 | the comparison point of case 3 |
| 6a, 6b | the radial estimate of Theorem A, and sampled seeds at threshold |
| 6c | control: homodyne is not optimal below threshold in the example |
| 7 | control: the exact examples in section 8, item 1 |

Checks 1, 2, 3, 5 and 6 test the general statements at rational sample points. The general statements rest on the proofs above. Checks 4, 6c and 7 are complete certificates for the stated numbers.
