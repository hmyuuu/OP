# PC-350 — Partial Result

## First-order resonance geometry of 2D disorder: bounded clusters for separable quasiperiodic potentials, infinite resonant lines for product potentials, and unbounded rare clusters for i.i.d. disorder

**Contributor:** Huai-Ming Yu (Independent researcher, https://github.com/hmyuuu)

**Claim type:** **Partial Result.** This is not a solution of PC-350. We do not prove or disprove that
`lim_{t→∞} lim_{L→∞} I(t,L) > 0` for any model. We prove deterministic, volume-independent theorems about
the first resonant structures that every perturbative treatment of 2D MBL must deal with. These theorems
show that the three standard 2D disorder classes behave differently at first order:

| Disorder class | First-order resonant clusters, and flat ("rare") regions |
|---|---|
| i.i.d. bounded disorder (Theorem C) | Every cluster is finite at large W. But clusters and flat boxes of **every** size occur somewhere, almost surely, for every W. |
| Separable sum `A_x cos(2π(β_x x+φ_x)) + A_y cos(2π(β_y y+φ_y))` (Theorem A) | For `A κ(β) ≥ ε + 3|U|`, **every** cluster lies in a 2×2 plaquette. This holds for every phase and every Fock configuration. The threshold is sharp. No flat region has more than 4 sites. |
| Product (the "NS" model of Štrkalj et al.) `2W cos(2π(bx+a)) cos(2π(by+ψ))` (Theorem B) | For **every** W, infinite rows on which every bond is resonant occur with bounded gaps. |
| Separable sum with equal frequencies `β_x = β_y` (Proposition D) | At second order there are infinite flat diagonals for every A. This is the "S-model" weak-potential line of Štrkalj et al. |

`verify_all.py` checks every constant and every finite statement below. It uses exact rational arithmetic,
exact arithmetic in Q(√5), and outward-rounded 220-bit interval arithmetic.

---

## 0. Problem and sources (all opened online on 2026-12-31)

**Problem (PC-350, https://openrsi.foundation/openrsi-physics/commons/p/PC-000350/).** The setting is an
isolated 2D square-lattice model of spinless fermions or hard-core bosons. It has nearest-neighbour hopping J,
a short-range density-density interaction U ≠ 0, and a filling 0 < ν < 1. The on-site disorder is either i.i.d.
bounded or incommensurate quasiperiodic. The question is whether there is a finite `W_c` such that, for
`W > W_c`, the averaged imbalance obeys `lim_{t→∞} lim_{L→∞} I(t,L) > 0`. The page lists the problem as
open. The page names no specific quasiperiodic potential.

**Sources opened and checked:**

1. A. Štrkalj, E. V. H. Doggen, C. Castelnovo, "Coexistence of localization and transport in many-body
   two-dimensional Aubry-André models", arXiv:2204.05198 (v1 11 Apr 2022, v2 1 Nov 2022). The arXiv
   page gives the related DOI 10.1103/PhysRevB.106.184209. Model (their Eq. 1): hard-core bosons,
   hopping `J/2`, nearest-neighbour interaction `V = J`. Their Eq. 2 gives two potentials:
   `U^S(x,y) = W{cos(2πbx+φ_x) + cos(2πby+φ_y)}` and
   `U^NS(x,y) = W{cos[2πb(x+y)+φ_+] + cos[2πb(x−y)+φ_−]}`, with `b = 2/(1+√5)`. The abstract says:
   "deterministic lines of weak potential, which appear in investigated quasiperiodic models, support
   large-scale transport, while the system as a whole does not thermalize." In Sec. VIII the authors write:
   "it is difficult to make rigorous claims about the stability of MBL in infinite quasiperiodic systems and at
   infinite times."
2. T.-M. Li et al. (38 authors), "Many-body delocalization with a two-dimensional 70-qubit superconducting
   quantum simulator", arXiv:2507.16882 (22 Jul 2025). This is an experiment with random disorder. The
   authors call their results "consistent with the avalanche theory".
3. J. Hur, J. Li, B. Lee, K. Kwon, M. Kim, S. Hwang, S. Kim, Y. S. Yu, A. Chan, T. Wahl, J. Choi,
   "Stability of many-body localization in two dimensions", arXiv:2508.20699 (28 Aug 2025). The
   quasiperiodic potential is `(W_q/4)[cos(2πβ_x x+φ_x) + cos(2πβ_y y+φ_y)]` with `β_x = 0.721` and
   `β_y = 0.693`. The Hamiltonian is Bose–Hubbard with on-site U. For quasiperiodic disorder the abstract
   reports no clear size dependence, "suggesting possible stability of MBL in two dimensions".
4. W. De Roeck, F. Huveneers, "Stability and instability towards delocalization in MBL systems",
   arXiv:1608.01815, Phys. Rev. B 95, 155129 (2017). The abstract says the theory "predicts that the MBL
   phase is destabilised in the long time limit whenever 1) interactions decay slower than exponentially in
   d=1 and 2) always in d>1."
5. J. Z. Imbrie, "On Many-Body Localization for Quantum Spin Chains", arXiv:1403.7837,
   J. Stat. Phys. 163:998–1048 (2016). This is a 1D proof under an assumption that "limits the amount of
   level attraction". Resonant regions are controlled there through their probability of occurring.
6. P. Bordia, H. Lüschen, S. Scherg, S. Gopalakrishnan, M. Knap, U. Schneider, I. Bloch, "Probing Slow
   Relaxation and Many-Body Localization in Two-Dimensional Quasi-Periodic Systems", arXiv:1704.03063,
   Phys. Rev. X 7, 041047 (2017). The setting uses "different quasi-periodic potentials along the two
   directions".
7. OEIS A001411, "Number of n-step self-avoiding walks on square lattice", https://oeis.org/A001411.
   Terms 0–11: 1, 4, 12, 36, 100, 284, 780, 2172, 5916, 16268, 44100, 120292. The verifier recomputes
   these terms by enumeration.

No other external theorem is used. In particular we do **not** use Weyl equidistribution. All density
statements below are proved from bounded gaps.

---

## 1. Setting and definitions

**Lattice and Hamiltonian.** Λ is ℤ² or any finite subset of ℤ² with open boundary. Restricting a graph to a
subset only removes edges, so every "cluster is small" statement for ℤ² holds for every open L×L box,
uniformly in L. The Hamiltonian is

    H = −J Σ_{⟨ij⟩} (c_i† c_j + h.c.) + U Σ_{⟨ij⟩} n_i n_j + Σ_i V_i n_i ,

for spinless fermions or hard-core bosons. The interaction is nearest-neighbour.

**First-order moves.** Take a Fock configuration n, a nearest-neighbour bond {i,j}, `n_i = 1` and `n_j = 0`.
The hop i→j changes the diagonal energy by

    ΔE = (V_j − V_i) + U (N_j − N_i),

where `N_j` is the number of occupied neighbours of j other than i, and `N_i` is the number of occupied
neighbours of i other than j. Fix a resonance scale ε > 0, for example ε = J. The move is **ε-resonant** if
`|ΔE| < ε`. The **resonance graph** `G_ε(n)` has, as edges, all bonds that carry an ε-resonant move in
configuration n. A **cluster** is a connected component of `G_ε(n)`.

**Lemma 0 (interaction count; verifier C4).** On ℤ², `N_j − N_i ∈ {−3,…,3}`, and every value occurs.
So with `η := ε + 3|U|`:
(a) if a bond is ε-resonant in some configuration, then `|V_j − V_i| < η`;
(b) if `|V_j − V_i| < ε`, the bond is ε-resonant in every configuration with `N_i = N_j` (for example, when all
the other neighbours are empty).

*Proof.* Each of i and j has 3 neighbours other than the partner site, so `N_i, N_j ∈ {0,…,3}`. Then
`|ΔE − (V_j − V_i)| ≤ 3|U|`. The verifier enumerates all 2⁶ = 64 occupations of the 6 outer neighbours. ∎

Define `G^pot_η` as the graph of bonds with `|V_j − V_i| < η`. By Lemma 0(a), `G_ε(n) ⊂ G^pot_η` for every n.

A set S ⊂ ℤ² is **δ-flat** if `max_S V − min_S V ≤ δ`.

---

## 2. Separable (sum) quasiperiodic potentials — Theorem A

Let `g(t) = cos 2πt` and

    V(x,y) = A_x g(β_x x + φ_x) + A_y g(β_y y + φ_y),   A_x, A_y > 0.

This form covers Štrkalj's S-model (A_x = A_y = W, β = b), the potential of Hur et al. (A = W_q/4, β = 0.721,
0.693), and the 2D quasiperiodic setting of Bordia et al.

**Lemma 1 (bond differences; verifier C2a).**
`V(x+1,y) − V(x,y) = A_x D_{β_x}(β_x x + φ_x)`, where `D_β(t) := g(t+β) − g(t) = −2 sin(πβ) sin(π(2t+β))`.
This does not depend on y. The same holds for vertical bonds with x and y exchanged.

*Proof.* This is the identity `cos P − cos Q = −2 sin((P+Q)/2) sin((P−Q)/2)`. ∎

**Lemma 2 (two-step lemma; verifier C3).** For every β and every t,

    max(|D_β(t)|, |D_β(t+β)|) ≥ κ(β) := min(2 sin²(πβ), |sin(2πβ)|),

and some t gives equality. Also κ(β) > 0 if and only if β ∉ ½ℤ.

*Proof.* Put `u = π(2t+β)` and `α = 2πβ`. Then `|D_β(t)| = 2|sin πβ| |sin u|` and
`|D_β(t+β)| = 2|sin πβ| |sin(u+α)|`. Let `f(u) = max(|sin u|, |sin(u+α)|)`. Both terms have period π, so f has
period π. If α ∈ πℤ, then f = |sin u| and f has minimum 0. Otherwise the two curves cross only where
`sin² u = sin²(u+α)`. This is equivalent to `sin(2u+α) sin α = 0`, so `u = −α/2 + kπ/2`. On each arc
between two consecutive crossings, f equals one curve, `|sin(u+c)|`. That arc does not contain the zero of
this curve: at that zero the other curve equals `|sin α| > 0`, so the other curve is larger there. On an
interval without its zero, `|sin(u+c)|` is concave, so its minimum on the arc is at an endpoint. Hence
min f is the smallest value at a crossing, which is `min(|sin(α/2)|, |cos(α/2)|) = min(|sin πβ|, |cos πβ|)`.
Multiply by `2|sin πβ|`. This gives `κ(β) = min(2 sin² πβ, 2|sin πβ cos πβ|) = min(2 sin² πβ, |sin 2πβ|)`.
The crossing points give equality. ∎

The verifier proves the lower bound again on its own, by adaptive Lipschitz bisection with certified
enclosures of sin (C3). It also checks the closed form and that equality holds. Certified values:

| β | κ(β) |
|---|---|
| b = (√5−1)/2 | 0.67549029 … 0.67549030 (= \|sin 2πb\|) |
| 0.721 | 0.98344520 … 0.98344521 |
| 0.693 | 0.93654988 … 0.93654989 |

**Lemma 3 (combinatorial confinement; verifier C5).** Let X*, Y* ⊂ ℤ be sets with no two consecutive
integers. Let Γ be the graph on ℤ² with edges `(x,y)–(x+1,y)` for x ∈ X* (all y) and `(x,y)–(x,y+1)` for
y ∈ Y* (all x). Then every connected component of Γ lies in a box `{x₀, x₀+1} × {y₀, y₀+1}`.

*Proof.* A horizontal step from column x goes to x+1 only if x ∈ X*. It goes to x−1 only if x−1 ∈ X*. Suppose
a component contained columns x₀, x₀+1 and x₀+2. A path inside the component would cross both
x₀→x₀+1 and x₀+1→x₀+2. Then x₀ ∈ X* and x₀+1 ∈ X*, which is a contradiction. So the x-projection has at
most 2 values. The same argument applies to y. ∎ The verifier checks all 55 × 55 admissible pairs on a 9×9 grid.

**Theorem A (deterministic first-order confinement).** Let ε > 0, U ∈ ℝ, and `η = ε + 3|U|`. Suppose

    A_x κ(β_x) ≥ η   and   A_y κ(β_y) ≥ η.

Then, for **all** phases φ_x, φ_y, all Fock configurations n, and every open box Λ ⊂ ℤ², every cluster of
`G_ε(n)` (and of `G^pot_η`) lies in a 2×2 plaquette. Each cluster therefore has at most 4 sites and at most
4 bonds.

*Proof.* By Lemma 1, the horizontal bond at column position x is in `G^pot_η` iff
`|A_x D(β_x x + φ_x)| < η`, for every y. Let X* be the set of such x. If x and x+1 were both in X*, then by
Lemma 2, `η ≤ A_x κ(β_x) ≤ max(|A_x D(θ)|, |A_x D(θ+β_x)|) < η` with θ = β_x x + φ_x. This is impossible.
So X* has no two consecutive elements. The same holds for Y*. Apply Lemma 3. Then use `G_ε(n) ⊂ G^pot_η`
(Lemma 0). ∎

**Corollary A1 (no flat rare regions).** If `A_x κ(β_x) > δ` and `A_y κ(β_y) > δ`, then every connected δ-flat
set lies in a 2×2 plaquette. The proof is the same, with `|ΔV| ≤ δ` in place of `|ΔV| < η`.

**Proposition A2 (sharpness).** Let β_x be irrational and `A_x κ(β_x) < ε`. Then, for every phase φ_x, there
are infinitely many x, with bounded gaps, such that both bonds `(x,y)–(x+1,y)` and `(x+1,y)–(x+2,y)` have
`|ΔV| < ε`. This holds for every y. A particle at (x+1,y) with empty surroundings then has two resonant
hops, so `G_ε(n)` has a 3-site cluster. So the threshold `ε/κ` is sharp when U = 0. When U ≠ 0, the
confinement property is open only for `A κ ∈ [ε, ε + 3|U|)`.

*Proof.* The set `O = {θ ∈ 𝕋 : |A_x D(θ)| < ε and |A_x D(θ+β_x)| < ε}` is open. It is non-empty by the
equality case of Lemma 2. The orbit `β_x x + φ_x` of an irrational rotation enters every open arc with
bounded gaps (Lemma 5 below). ∎ The verifier exhibits such pairs, certified, at `A = 0.9 ε/κ` and at
`A = 0.9 η/κ` (C6d, C6e).

**Explicit thresholds (verifier C6).**
- Štrkalj S-model: hopping J/2, V = J, b golden, ε = J/2, so η = 3.5 J. Then `W ≥ 5.181422 J` gives
  clusters ≤ 2×2. The numerical localization threshold reported there is `W_C ≈ 30 J`. So the whole reported
  "MBL" regime lies deep inside the confinement region of Theorem A.
- Card model (NN U = J, ε = J, η = 4 J) with the frequencies of Hur et al. (0.721, 0.693): the condition is
  `A ≥ 4.270996 J`, that is, `W_q = 4A ≥ 17.083981 J`. This only illustrates the card's model. Hur et al. use
  on-site Bose–Hubbard interaction, so Lemma 0 does not apply to their Hamiltonian as written.

The verifier also checks Theorem A on 400-bond windows for several phases, with certified enclosures
(C6a–C6c).

---

## 3. Product ("NS") quasiperiodic potentials — Theorem B

By `cos P + cos Q = 2 cos((P+Q)/2) cos((P−Q)/2)` (verifier C2b), Štrkalj's NS potential is exactly

    U^NS(x,y) = 2W cos(2π(bx + a)) cos(2π(by + ψ)),   a = (φ_+ + φ_−)/(4π),  ψ = (φ_+ − φ_−)/(4π).

Put `c_y = cos(2π(by+ψ))`.

**Lemma 4.** On row y, `|V(x+1,y) − V(x,y)| = 2W|c_y| |D_b(bx+a)| ≤ 4W |sin πb| |c_y|` for every x. Also, the
oscillation of V over row y is at most `4W|c_y|`.

**Lemma 5 (bounded gaps).** Let b be irrational and let O ⊂ 𝕋 be a non-empty open arc. There is an
N = N(O, b) such that every N consecutive integers y contain one with `by + ψ ∈ O`. This holds for every ψ.

*Proof.* The orbit {kb} is dense, so the open sets `O − kb`, k ≥ 0, cover 𝕋. By compactness, finitely many
of them, k < N, cover 𝕋. For any y₀, the point `by₀ + ψ` lies in some `O − kb` with k < N, so
`b(y₀+k) + ψ ∈ O`. ∎

For the golden b the verifier computes N exactly. It sorts {kb}, k < N, in exact Q(√5) arithmetic. It then
checks that the largest circular gap is smaller than the arc length. The gap is invariant under rotation, so
the result holds for every ψ. The verifier also checks the three-gap structure for N < 90 (C7a). The minimal
N always comes out as a Fibonacci number.

**Theorem B (infinite resonant lines at every disorder strength).** Let b be irrational, W > 0, and ε > 0.
Let `s = ε/(4W|sin πb|)`. Every row y with `|c_y| < s` has `|ΔV| < ε` on **every** one of its infinitely many
horizontal bonds. Such a row is therefore an infinite line of first-order ε-resonant hops. It is resonant in
every configuration for U = 0. For U ≠ 0 it is resonant for every hop with `N_i = N_j`. Such rows occur with
bounded gaps, for every W and every phase. The same holds for columns. The rows are also δ-flat with
δ = 4W|c_y|.

*Proof.* Lemma 4, Lemma 0(b), and Lemma 5 with `O = {t : |cos 2πt| < s}`. O consists of two arcs, each of
length `arcsin(s)/π`. ∎

**Certified bounds for b golden and ε = J/2 (verifier C8a; N is minimal):**

| W | s | arc length ≥ | every N consecutive rows contain a resonant infinite row |
|---|---|---|---|
| 10 J | 0.01341153 | 0.00426915 | N = 377 |
| 30 J | 0.00447051 | 0.00142301 | N = 987 |
| 100 J | 0.00134115 | 0.00042690 | N = 4181 |

So the lower density of resonant rows is at least 1/N. C8b certifies one explicit row at W = 30 J on which all
300 checked bonds have `|ΔV| < J/2`. This makes the "weak potential lines" of Štrkalj et al. quantitative. In
the product model they are infinite, first-order resonant, and present for **every** W, with an explicit
density bound.

---

## 4. Second order: flat diagonals when β_x = β_y — Proposition D

**Proposition D.** In the sum model with `β_x = β_y = b` and `A_x = A_y = A`,

    V(x,y) = 2A cos(π(b(x+y) + φ_x + φ_y)) cos(π(b(x−y) + φ_x − φ_y)).

So the diagonal x − y = d has oscillation at most `4A|cos(π(bd + φ_x − φ_y))|`. For irrational b, diagonals
with this factor below any s > 0 occur with bounded gaps in d. This is Lemma 5 applied to the open set
`{t : |cos πt| < s}`, which has period 1. Diagonal neighbours are not lattice neighbours. So these lines are
second-order objects. They couple through two-hop processes, with amplitude of order J² divided by an
energy denominator (heuristic statement, not proved here). This is the
S-model weak-potential line of Štrkalj et al. (their Eq. 8). Theorem A does **not** exclude them.
Verifier C10 certifies a diagonal with 300 steps of size < J/100 at A = 30 J. N13 shows that the mutation
β_y = b + 1/50 removes the flat diagonal.

For `1, β_x, β_y` rationally independent, `(β_x k, β_y k)` is dense in 𝕋², so no infinite diagonal is flat. The
size of finite near-flat diagonal segments when β_x ≈ β_y (for example 0.721 and 0.693) is **not**
quantified here.

---

## 5. i.i.d. disorder — Theorem C

Let `V_i` be i.i.d. with a density bounded by ρ_max. For uniform disorder on an interval of width W,
ρ_max = 1/W.

**Theorem C.**
(i) (Peierls bound.) The probability that the `G^pot_η` cluster of the origin has at least n+1 sites is at most
`c_n (2ηρ_max)^n ≤ (4/3)(6ηρ_max)^n`. Here c_n is the number of n-step self-avoiding walks, and
`c_n ≤ 4·3^{n−1}`. If `6ηρ_max < 1`, all clusters are finite almost surely, with exponential tails.
(ii) (Unbounded rare regions.) For uniform disorder with ε ≤ W, and for every R, almost surely there are
infinitely many straight R-site segments on which every bond has `|ΔV| < ε`. Each such segment is an
R-site resonant cluster for U = 0, or for hops with `N_i = N_j`. Also, for every δ > 0 and R, there are almost
surely infinitely many δ-flat R×R boxes.

*Proof.* (i) If the cluster has at least n+1 sites, it contains a self-avoiding path of n bonds from the origin.
Along a fixed self-avoiding path, condition on the previous values. Each new value is independent of them,
so `P(|V_{k+1} − V_k| < η | V_0..V_k) ≤ 2ηρ_max`. Take a union bound over the c_n paths. For
`c_n ≤ 4·3^{n−1}`: each step after the first has at most 3 non-reversing choices. (ii) For a fixed segment,
`P ≥ (ε/W)^{R−1} > 0`. This holds because `(V_k−ε, V_k+ε) ∩ [−W/2, W/2]` has length at least ε. For a box,
all R² values in a fixed sub-interval of length δ have probability `(δ/W)^{R²} > 0`. Disjoint translates are
independent, so the second Borel–Cantelli lemma applies. ∎

The verifier recomputes c_1 … c_11 by enumeration and compares them with OEIS A001411 (C9a). It
evaluates the bound at W = 30 J and η = 3.5 J (C9b) and checks the lower bound in (ii) (C9c).

---

## 6. What this does and does not establish for PC-350

**Established (rigorous, deterministic, uniform in L and in phases).**
1. For separable quasiperiodic potentials, the first-order resonant structure is uniformly bounded (≤ 4 sites)
   once `Aκ(β) ≥ ε + 3|U|`. This holds for every phase. So no exponentially rare, arbitrarily large resonant or
   flat region exists. Such regions are the seeds of the avalanche mechanism of De Roeck–Huveneers. For
   i.i.d. disorder they do exist at every W (Theorem C(ii)). This gives a rigorous, model-level separation
   between the random and the separable quasiperiodic cases of the card at the level of rare regions. It is
   consistent with the experimental contrast reported by Hur et al.
2. "Quasiperiodic" is not one class. The product (NS) potential has infinite first-order resonant lines at
   **every** W (Theorem B). The separable potential with equal frequencies has infinite second-order flat
   diagonals at every W (Proposition D). These lines are deterministic. Štrkalj et al. note that, for infinite
   systems, such lines "act as perfect baths". Any proof of a stable 2D MBL phase for these models must
   control them.

**Not established (open gaps, stated honestly).**
- No statement about I(t,L), dynamics, or the limit `lim_t lim_L I(t,L)` is proved. PC-350 remains open in
  both the random and the quasiperiodic case.
- Only first-order (single-hop) resonances are controlled, and second-order diagonals only for β_x = β_y.
  Multi-hop and multi-particle resonances at order k ≥ 2 in the separable model are not controlled.
  Level-statistics assumptions of the type used by Imbrie in 1D are not addressed.
- Theorem A does not show that bounded clusters imply localization. Theorem B does not show that a
  resonant line thermalizes its surroundings.
- For U ≠ 0, sharpness of Theorem A is open in the window `Aκ ∈ [ε, ε+3|U|)`.
- No Lean formalization is supplied, although the card lists a Lean checker.
