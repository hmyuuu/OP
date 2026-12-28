# OP-0046: two-qutrit bases with equal local trace distances

**Contributor:** Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## 0. Status

**The conjecture is not settled here.** This is a partial result. Write `L* = 4/(3√3) ≈ 0.769800`.
A basis is *admissible* if all 72 local distances equal one number `L`.

| # | Statement | Status |
|---|---|---|
| Thm 1 | Every SIC of `C³` gives an admissible basis with `L = L*`. There are infinitely many inequivalent ones. | proved (known construction) |
| Thm 2 | `L ≤ L*` holds if the two smaller Schmidt weights agree in each basis state. The vectors, phases and spectra are otherwise free. | proved |
| Thm 3 | Every admissible basis has `L < 0.82`. | proved, computer-assisted |
| Thm 4 | The bound is false if "all distances `= L`" is weakened to "all distances `≥ L`". | proved, exact example |
| Thm 5 | The bound is false if equality is required on one side only. | proved, certified example |
| Open | `L ≤ L*` for all admissible bases. The open window is `L* < L < 0.82`. | **open** |

Before this note the window was `L* < L < √3/2 ≈ 0.8660` (the problem's elementary bound).
Theorem 3 removes 48% of its length.
Theorems 4 and 5 limit the possible proofs: a proof must use exact equality, and it must use it on both sides.

`verify_all.py` checks the computational steps. It uses only the Python standard library, exact rationals and
outward-rounded integer intervals. Its output is `verification_output.txt`. The hand arguments are below.

## 1. Notation and exact identities

Identify `ψ_i` with a 3×3 matrix `X_i`. Then `Tr(X_i†X_j) = δ_ij`, `ρ_i^A = X_iX_i†`, `ρ_i^B = (X_i†X_i)^T`.

- `λ_i ≥ μ_i ≥ ν_i` are the squared Schmidt coefficients of `ψ_i`, and `η_i = 1−λ_i = μ_i+ν_i`.
- `p_i = Tr (ρ_i^A)² = Tr (ρ_i^B)² = λ_i²+μ_i²+ν_i²`, and `P = Σp_i`.
- `t_ij = Tr(ρ_iρ_j)` on a chosen side. If the side matters, write `t^A`, `t^B`.
- `a_i⊗b_i` is a top Schmidt vector of `ψ_i`, with phase chosen so that `⟨ψ_i|a_i⊗b_i⟩ = √λ_i`.
- `x^A_ij = |⟨a_i|a_j⟩|²` and `x^B_ij = |⟨b_i|b_j⟩|²`.

**(1.1) Completeness.** `Σ_iρ_i = 3I` on each side. So `Σ_j t_ij = 3` for each `i`, including `j = i`.

**(1.2) Spectrum of a difference.** Let `H = ρ_i−ρ_j` and `D(ρ_i,ρ_j) = L`. `H` is traceless, so half its trace norm
equals its largest absolute eigenvalue. Up to a global sign the eigenvalues are `L, −m, −(L−m)` with `0 ≤ m ≤ L`. Hence

    ½ Tr H² = L² − g_ij,     g_ij = m(L−m) ∈ [0, L²/4].

Let `n = min(m, L−m) ≤ L/2` be the absolute value of the middle eigenvalue. Then `g_ij = n(L−n)`.
Weyl's inequality gives `λ₂(ρ_i−ρ_j) ≤ μ_i−ν_j`. The same holds with `i, j` exchanged. So `n ≤ max(η_i,η_j)`.
Since `n(L−n)` increases on `[0, L/2]`,

    g_ij ≤ G_ij := ê(L−ê),   ê = max(η_i,η_j),   whenever ê ≤ L/2.                    (1.3)

**(1.4) State identity.** We have `½Tr H² = ½(p_i+p_j) − t_ij`. Sum over `j ≠ i` and use (1.1):

    (9/2) p_i + P/2 − 3 − 8L² + Σ_{j≠i} g_ij = 0     for each i, on each side.

Summing over `i` gives `9P = 27 + 72L² − Σ_{i≠j} g_ij`. In particular `P ≤ 3+8L²`.

**(1.5) Frame bound.** `Σ_{i,j} x_ij = ‖Σ_i a_ia_i†‖₂² ≥ 9²/3 = 27`. So `Σ_{i≠j} x_ij ≥ 18` on each side.

**(1.6) Polar bound.** Let `V` have columns `v_i = a_i⊗b_i`, let `Ψ` be the unitary with columns `ψ_i`, and let
`Γ = V†V`. Then

    Σ_i √λ_i = Re Tr(Ψ†V) ≤ ‖V‖₁ = Tr √Γ,    Γ_ii = 1,   |Γ_ij|² = x^A_ij x^B_ij.

**Lemma 1.** Let `Γ ≥ 0` be 9×9 with unit diagonal and `Σ_{i≠j}|Γ_ij|² ≥ T`, where `0 ≤ T ≤ 9/2`. Put `d = √(T/72)`. Then

    Tr √Γ ≤ E(T) := 8√(1−d) + √(1+8d),    and   E(9/2) = 5√3.

*Proof.* Let `M(T')` be the maximum of `Tr√Γ` over such matrices with `Σ_{i≠j}|Γ_ij|² = T'`, relaxed to spectra
`γ ≥ 0` with `Σγ_k = 9` and `Σγ_k² = 9+T'`.

*`M` does not increase.* Take a spectrum for `T'` and `τ ∈ [0,1]`. The spectrum `(1−τ)+τγ` belongs to `τ²T'`.
By concavity its square-root sum is at least `9(1−τ)+τΣ√γ_k ≥ Σ√γ_k`, because `Σ√γ_k ≤ 9`.
So it is enough to compute `M(T)` for `0 < T ≤ 9/2`.

*Zero entries.* Suppose a maximiser has a zero entry. If its nonzero entries take two different values, raise the zero to `ε`
and restore both constraints with those two values. The gain is `√ε` and the cost is `O(ε)`, a contradiction.
If the nonzero entries are all equal and there are `k` of them, then `k ≤ 8` and the sum is `3√k ≤ 3√8 < 5√3 ≤ E(T)`.

*Positive entries.* The two constraint gradients are independent, because `T > 0`. The Lagrange condition for `u = √γ_k`
is a cubic `4βu³+2αu−1 = 0` with no `u²` term. Its roots sum to zero (or it is linear), so it has at most two positive roots.
The spectrum therefore has two values `x > y`. Let `x` have multiplicity `j`, and treat the weight `w = j/9` as a real number.
At fixed mean and variance, differentiating the constraints gives `w x' = (1−w) y' = −(x−y)/2`. So for `f = √`

    d/dw [w f(x) + (1−w) f(y)] = f(x) − f(y) − (x−y)(f'(x)+f'(y))/2 ≤ 0.

This is the trapezoid rule for the convex function `f'`. The best choice is `j = 1`, which gives `x = 1+8d`, `y = 1−d`. ∎

`E` decreases in `T`, since `dE/dd = −4/√(1−d) + 4/√(1+8d) < 0`.

## 2. Theorem 1: a continuous family attains `L*`

**Theorem 1.** Let `P_1,…,P_9` be the projectors of any SIC in `C³` (`Tr P_iP_j = 1/4` for `i ≠ j`). Then
`X_i = (6P_i−I)/√27` is an admissible basis with `L = L*`.

*Proof.* `Tr X_iX_j = (36 Tr P_iP_j − 12 + 3)/27 = δ_ij`. Also `X_i² = (24P_i+I)/27`. The difference `P_i−P_j` has
eigenvalues `0, ±√(1−1/4)`. So `L = (24/27)(√3/2) = 4/(3√3)` on both sides. ∎

For each `|z| = 1` the vectors `(e_s − zω^k e_{s+1})/√2` (`s,k = 0,1,2`, indices mod 3) form a SIC.
Taking one vector from each shift `s` gives triple products `−z̄³ω^j/8`. Triple products are invariant under unitaries, and
antiunitaries conjugate them. So `z` gives infinitely many inequivalent optimal bases.
The verifier checks `z = 1` and `z = (3+8ω)/7` exactly.

That a SIC generates such a basis is Theorem 2 of Czartowski–Życzkowski [1], as quoted in the problem.
The consequence for this problem is that a maximiser is not isolated, so a proof by strict local maximality cannot work.

## 3. Theorem 2: the conjecture holds when `μ_i = ν_i`

**Theorem 2.** Let an admissible basis satisfy `μ_i = ν_i` for each `i`. Then `L ≤ L*`.
If `L = L*`, then every `λ_i = 25/27`, and both `{a_i}` and `{b_i}` are SICs.

No relation is assumed between the `a_i`, between the `b_i`, or between the `λ_i` of different states.

*Proof.* Assume `L ≥ 3/4`; otherwise there is nothing to prove, since `3/4 < L*`. Put `s_i = λ_i−ν_i ∈ [0,1]`. Then

    ρ_i^A = s_i a_ia_i† + (1−s_i)/3 · I,

and the same holds on side `B` with `b_i`. Let `δ = s_i−s_j`. The eigenvalues of `ρ_i−ρ_j` are
`−δ/3` and `δ/6 ± ½√(δ²+4s_is_j(1−x_ij))`. Therefore

    L = |δ|/6 + ½√(δ²+4s_is_j(1−x_ij)),
    s_is_j(1−x_ij) = L² − L|δ|/3 − 2δ²/9.                                              (3.1)

*Step 1: all `s_i` are equal.* Let `σ = Σs_i`. Completeness gives `Σ_j s_j a_ja_j† = (σ/3)I`, so `Σ_j s_jx_ij = σ/3`.
Sum (3.1) over `j`:

    (2/3)σ s_i + (L/3)Σ_j|s_i−s_j| + (2/9)Σ_j(s_i−s_j)² = 8L².                         (3.2)

Let `M` and `m` be the largest and smallest `s_i`, and suppose `Δ = M−m > 0`. Subtract (3.2) for `m` from (3.2) for `M`.
With `A = Σ_j(M+m−2s_j)` this reads

    (2/3)σΔ + A(L/3 + 2Δ/9) = 0.

In `A` the terms of one maximal and one minimal state cancel, and the other seven lie in `[−Δ,Δ]`. So `|A| ≤ 7Δ` and
`σ ≤ 7L/2 + 7Δ/3`. Now sum (3.2) over `i`. For nine numbers in an interval of length `Δ`, `Σ_{i,j}|s_i−s_j| ≤ 40Δ` and
`Σ_{i,j}(s_i−s_j)² ≤ 40Δ²`. With `Δ ≤ 1`,

    72L² ≤ (2/3)(7L/2+7/3)² + 40L/3 + 80/9.

This is false for `L ≥ 3/4`: the difference of the two sides is `5.22…` at `L = 3/4` and it increases with `L`.
So `Δ = 0`.

*Step 2: all overlaps are 1/4.* With `s_i = s`, (3.2) gives `6s² = 8L²`, so `L = (√3/2)s`. Then (3.1) gives
`x^A_ij = x^B_ij = 1/4` for all `i ≠ j`.

*Step 3: bound `s`.* Here `|Γ_ij|² = 1/16`, so `Σ_{i≠j}|Γ_ij|² = 9/2`. By (1.6) and Lemma 1, `9√λ ≤ 5√3`, so `λ ≤ 25/27`.
Then `s = (3λ−1)/2 ≤ 8/9` and `L ≤ (√3/2)(8/9) = L*`. Equality forces `λ = 25/27`. ∎

## 4. Theorem 3: `L < 0.82` for every admissible basis

**Theorem 3.** Every admissible basis has `L < 0.82`.

*Proof.* Suppose `L ≥ 0.82`. By the elementary bound in the problem, `L ≤ √3/2 < 0.8661`.

**4a. Each state is weakly entangled.** Identity (1.4) and `P ≤ 3+8L²` give
`p_i ≥ (3/2 + 4L² − 8 max_j g_ij)/(9/2)`. Start with `g ≤ L²/4`; then `p_i > 1/2`.
A state with `p_i > 1/2` satisfies `λ_i > 1/2`, and `p_i ≤ λ_i²+(1−λ_i)²`. Hence

    η_i ≤ e_i := (1−√(2p_i−1))/2,    that is   p_i = (1−e_i)² + e_i².

Insert this in (1.3) and repeat. The bounds decrease to a cap `e_i ≤ ē(L)`, for example `ē = 0.134645` for all `L ≥ 0.82`.
Each step only improves as `L` grows, so a cap computed at `L₀` holds for `L ≥ L₀`.
From here on, each state enters only through `e_i ∈ [0, ē]`.

**4b. The two overlaps are close.** Fix `i ≠ j` and one side. Put
`K = λ_iλ_j`, `W = λ_iη_j+λ_jη_i`, `m = ½(p_i+p_j)−L²`. By (1.2), `t_ij = m+g_ij` with `g_ij ∈ [0,G_ij]`.
Split each marginal into its top part and the rest. The rest of `ρ_j` is orthogonal to `a_j`, positive, and has trace `η_j`. So

    t_ij = Kx + w(1−x) + τ,    0 ≤ w ≤ W,  0 ≤ τ ≤ η_iη_j,
    1−x = (K−t_ij+τ)/(K−w).

The verifier checks `K−m−G > 0`, `K−W > 0` and `m ≤ 1/2`. So `1−x` lies in `[y_min, y_max]` with

    y_min = (K−m−G)/K,    y_max = (K−m+η_iη_j)/(K−W).

Both sides have the same `p_i, η_i`, so `|x^A_ij−x^B_ij| ≤ D_ij := y_max−y_min`. Also `|x^A_ij−x^B_ij| ≤ 1−y_min`.

The worst case is `η_i = e_i`. For `y_min` this holds because `K` decreases and `G` increases in the `η`'s.
For `y_max = N/N'`, write `N = 1−m−e+2q` and `N' = 1−2e+3q` with `e = η_i+η_j`, `q = η_iη_j`. Then `∂y_max/∂η_i ≥ 0` is the same as
`y_max ≥ (1−2η_j)/(2−3η_j)`. The right side is at most `1/2`. And `y_max ≥ 1/2` is the same as `1+q ≥ 2m`, which is true.

**4c. Frame and polar bounds.** `x^Ax^B = ((x^A+x^B)/2)² − ((x^A−x^B)/2)²`. By (1.5) and Cauchy–Schwarz,

    Σ_{i≠j} x^A_ijx^B_ij ≥ 9/2 − ¼Σ_{i≠j}D'_ij²,    D'_ij = min(D_ij, 1−y_min) ≤ D_cap.

Let `T_a = 9/2−18D_cap²`. `E` is convex on `[T_a, 9/2]` (interval check). Let `κ ≥ (E(T_a)−E(9/2))/(9/2−T_a)`.
Then (1.6), Lemma 1 and `λ_i ≥ 1−e_i` give

    0 ≤ 5√3 − Σ_i √(1−e_i) + (κ/4)Σ_{i≠j}D_ij².                                        (4.1)

**4d. Combination.** Put `f(p) = b₀+b₁p`. Multiply (1.4) by `f(p_i)` and sum over `i`. As a sum over ordered pairs,

    0 = Σ_{i≠j} f(p_i)·[ (5p_i−3−8L²)/8 + p_j/2 + g_ij ].                              (4.2)

Add (4.1) and (4.2) and symmetrise. This gives `0 ≤ Σ_{i≠j}Φ_ij(g_ij)`, where

    Φ_ij(g) = 5√3/72 − (√(1−e_i)+√(1−e_j))/16 + (κ/4)D_ij²
              + ½ f(p_i)[(5p_i−3−8L²)/8+p_j/2+g] + ½ f(p_j)[(5p_j−3−8L²)/8+p_i/2+g].

`Φ_ij` is affine in `g ∈ [0,G_ij]`. So it is enough that `Φ_ij(0) < 0` and `Φ_ij(G_ij) < 0`.
These are two inequalities in `(e_i, e_j, L)`, and by symmetry `e_i ≤ e_j`. The verifier proves them by interval subdivision with
the constants below. That contradicts `0 ≤ ΣΦ_ij`. ∎

| `L` range | `D_cap` | `κ` | `b₀` | `b₁` |
|---|---|---|---|---|
| 0.820–0.822 | 0.3190 | 0.0670 | 4.592 | −5.094 |
| 0.822–0.825 | 0.3115 | 0.0670 | 4.182 | −4.622 |
| 0.825–0.830 | 0.3015 | 0.0668 | 4.001 | −4.390 |
| 0.830–0.840 | 0.2850 | 0.0665 | 3.821 | −4.135 |
| 0.840–0.850 | 0.2520 | 0.0660 | 3.986 | −4.221 |
| 0.850–0.8661 | 0.1700 | 0.0650 | 3.544 | −3.664 |

The number `0.82` is not claimed to be the limit of this method. The first row's certificate does fail at `L = 0.81` (negative control).

## 5. Theorems 4 and 5: both hypotheses are needed

**Theorem 4.** There is an orthonormal basis of `C³⊗C³` whose 72 local distances all exceed `0.7707 > L*`.

*Proof.* Let `K` be the anti-Hermitian matrix with entries in `(1/250)Z[i]` listed as `KR`, `KI` in the verifier. The Cayley transform
`U = (1+K)^{-1}(1−K)` is unitary over `Q(i)`. Its columns are the basis. For `H = ρ_i−ρ_j`, `D` is the largest
root of `x³ − ½Tr(H²)x − |det H|`. This cubic is negative at `x = 0.7707` in all 72 cases, by exact rational arithmetic.
Also `0.7707² > 16/27`. ∎

The 72 distances of this basis are not equal, so it is **not** a counterexample to the conjecture.

**Theorem 5.** There is an orthonormal basis with `D(ρ_i^A,ρ_j^A) = 0.7704 > L*` for all 36 pairs. Its `B` distances are not equal.

*Proof.* Let `D_{(a,b)} = S^aZ^b` be the nine shift-and-phase matrices. Take unit numbers `u_g` and

    X_h = D_h X_0 D_h†,    X_0 = (1/(3√3)) Σ_g u_g D_g.

Conjugation by `D_h` multiplies `D_g` by the character `ω^{[h,g]}`. So `Tr X_h†X_k = (1/9)Σ_g ω^{[k−h,g]} = δ_hk` for any phases `u_g`.
All `A` distances reduce to the four values `D(ρ_0, D_dρ_0D_d†)` with `d = (0,1),(1,0),(1,1),(1,2)`.
Fix five phases at the rational values in the verifier. Treat the other four as unknowns in the four equations
`det(L·I ∓ (ρ_0−D_dρ_0D_d†)) = 0` with `L = 0.7704`. A Krawczyk interval test proves that an exact solution exists within `10⁻¹²`
(per coordinate) of a centre that the verifier computes and prints. In all four directions `L² > ½Tr H²`. So the other two eigenvalues have the opposite sign and sum to `∓L`.
Hence `L` is the largest absolute eigenvalue, and the distance is exactly `0.7704`. On side `B` one distance is below `0.71` and
another is above `0.80`. ∎

## 6. What remains open

1. The conjecture itself: exclude `L* < L < 0.82` when some state has `μ_i ≠ ν_i`.
2. By Theorems 4 and 5, an argument that uses only lower bounds on distances, or only one side, cannot succeed.
3. By Theorem 1, the maximisers would form at least one continuous family.

**Numerical evidence (not proved, not used above).** A local search maximised `L` under the 72 equalities from 423 random starts.
89 runs ended at an equal-distance basis. None exceeded `L*` beyond rounding, and many reached `L*`. The same kind of search for
"maximise the minimum distance" stopped at `0.772091`. If distances are measured by `½‖ρ_i−ρ_j‖₂²`, the search for the largest minimum
stopped at `16/27`, the value of the SIC bases. So the Hilbert–Schmidt version may be true even with inequalities. This is a
conjecture only. Local searches can miss a better basis.

## 7. Relation to the literature

- [1] J. Czartowski, K. Życzkowski, *Quantum* **5**, 442 (2021), arXiv:2010.14868. It contains the SIC construction, the value `L*`
  and the conjecture. According to the problem's source record, its optimisation is made within a family built on SIC vectors with
  the remaining directions treated equally. Theorem 2 keeps equal remaining weights but does not assume SIC vectors, a common spectrum,
  or any relation between the two sides. It derives them.
- [2] J. Pauwels, C. Branciard, A. Pozas-Kerstjens, N. Gisin, *Phys. Rev. A* **113**, 052432 (2026), arXiv:2509.01851. It recovers the
  qutrit basis from Pauli orbits. According to the same record it gives no upper bound for general bases.
- The tools are standard: Weyl's inequality, the Welch (frame) bound, the polar decomposition, a Lagrange argument for two power
  sums, and the Krawczyk test. No new literature search was made for this note. The comparison relies on the problem's own source record.

## 8. Reproduction

    python3 verify_all.py

The script runs in one thread in a few seconds and exits with status 0 only if every check passes. Section 1 of the output checks
Theorem 1, section 2 Theorem 4, section 3 Theorem 5, section 4 the scalar steps of Theorem 2, and section 5 Theorem 3.
The negative controls are marked. Lemma 1 and the hand derivations in Sections 1–5 are not machine-checked.
