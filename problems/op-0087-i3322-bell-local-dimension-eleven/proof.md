# I3322 for aligned states: the bound 1/4 holds up to Schmidt rank eleven

**Contributor.** Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## 0. Result and scope

**This is a partial result. It does not decide whether β₁₁ > 1/4.**

Let A₁, A₂, B₁, B₂ be projectors on finite-dimensional spaces. Put
Z = M₁+M₂−1, X = M₂−M₁ and W = 2M₃−1 for each party (M = A or B).
Each party has a *canonical basis* (Section 1). A pure state is *aligned* if

|ψ⟩ = Σ_k λ_k e_{i_k} ⊗ f_{j_k}, with all λ_k ≠ 0, distinct i_k and distinct j_k,

in some canonical bases (e_i), (f_j) of the two parties.
Its *graph* has the vertices k. Two vertices are joined by an edge of Alice if their
indices i form a pair of Alice, and by an edge of Bob if their indices j form a pair of Bob.

**Theorem.** Let A₁, A₂, B₁, B₂ be projectors, let 0 ≤ A₃, B₃ ≤ 1 be arbitrary, and let |ψ⟩ be aligned.

1. If every component of the graph is an open chain with at most 11 vertices or a closed
   chain with at most 12 vertices, then I3322 ≤ 1/4.
2. If the Schmidt rank of |ψ⟩ is at most 11, then I3322 ≤ 1/4. The bound is attained.
3. If I3322 > 1/4, the graph has an open chain with at least 12 vertices or a closed chain
   with at least 14 vertices. So the Schmidt rank is at least 12, and 12 is attained.
4. Under the hypothesis of 1 or 2, let q be the weight Σ λ_k² of the vertices on open chains.
   Then I3322 ≤ 1/4 − q/10000. So the value 1/4 needs a state with closed chains only.

By linearity, 1 and 2 also hold for mixtures of such states, with the measurements fixed.

**What is new and what is not.** Falconi [1, Theorem 10] proves the bound 1/4 − 10⁻⁴ for open
chains with at most 11 vertices, and gives the example with 12. Lemma 4 below is an independent
certificate of the first fact. Closed chains are left open in [1, Section 7.4], except for at most
six Schmidt coefficients and for some label ranges. A floating-point local search is reported there.
Lemma 5 and the combination in the Theorem are the contribution of this note.
The weights of Lemma 3 come from the functions H± of [1].

**What remains open.** States on C¹¹⊗C¹¹ that are not aligned. A maximiser need not be aligned,
and no reduction to aligned states is claimed. The known bracket
1/4 ≤ β₁₁ ≤ 0.250876 is not changed. The first dimension with β_d > 1/4 is still only known to be
in {7,…,12}, by [1, Theorem 18].

## 1. Reduction to chains

Write w(u,v) = uv + (u−v)/2 and s(c) = √(1−c²).

**Operator form.** Expansion of the Bell functional gives

(2)  1 + I3322 = ⟨Z_A Z_B + (Z_A − Z_B)/2 + (X_A W_B + W_A X_B)/2⟩.

Both sides are bilinear in (1,A₁,A₂,A₃) and (1,B₁,B₂,B₃). The verifier compares all 16 coefficients.

**Canonical basis.** For projectors, Z² + X² = 1 and ZX = −XZ. Hence there is an orthonormal
eigenbasis of Z made of pairs and singletons. A pair has the labels a and −a with 0 < a < 1, and X
exchanges its two vectors with the factor s(a). A singleton has the label ±1 with X = 0, or the label 0
with X = ±1. (On the eigenspace Z² = a², the operator X/s(a) maps the label a isometrically to −a.)

**Cauchy–Schwarz.** Let u_k, v_k be the labels of i_k, j_k. Write |ψ⟩ = Σ_i e_i ⊗ φ_i. For an aligned
state ‖φ_{i_k}‖ = |λ_k|. Since ‖W_B‖ ≤ 1, a pair {i_k, i_l} of Alice contributes to ⟨X_A W_B⟩/2 at most
s(u_k)|λ_k λ_l|. A singleton with label 0 contributes at most λ_k²/2. A singleton with label ±1
contributes 0. A pair with only one member in the state contributes 0. The same holds for Bob. So

(3)  1 + I3322 ≤ Σ_k λ_k² (w(u_k,v_k) + h_k/2) + Σ_{edges {k,l}} s_{kl} |λ_k λ_l|,

where h_k is the number of singletons with label 0 at vertex k, and s_{kl} is s of the label of the pair.

**Components.** Each vertex lies on at most one edge of each party. So a component is a path
(*open chain*, single vertices included) or a cycle whose edges alternate between the parties
(*closed chain*, with an even number m of vertices; for m = 2 the two vertices are joined by two edges).

**Labels along a chain.** Number the vertices 1,…,m along the chain, and let edge r join r and r+1
(edge m joins m and 1 in a closed chain). If edge r belongs to Bob, put c_r = v(r) = −v(r+1).
If it belongs to Alice, put c_r = u(r+1) = −u(r). In a closed chain put c₀ = c_m.
In an open chain c₀ and c_m are given by the free labels at the ends, with the same signs.
At vertex r the pair (c_{r−1}, c_r) is then (u,v) or (−v,−u). Since w(−v,−u) = w(u,v), the contribution
of the chain to (3) is, with d_r = |λ_r|,

(4)  T = Σ_{r=1}^m d_r² w(c_{r−1},c_r) + Σ_{edges r} s(c_r) d_r d_{r+1} + [open](e(c₀)d₁² + e(c_m)d_m²),

with e(0) = 1/2 and e(c) = 0 for c ≠ 0.

The verifier checks (4) against the original functional in 108 explicit projective strategies, open and
closed, with rational entries. This tests the signs and is not a step of the proof.

**Reversal.** Reading a closed chain backwards and changing the sign of all labels preserves (4),
again by w(−v,−u) = w(u,v).

It remains to show T ≤ (5/4) Σ d_r² for closed chains with m ≤ 12, and
T ≤ 1.2499 Σ d_r² for open chains with m ≤ 11.

## 2. Charging an edge to its two vertices

**Lemma 2.** If F, G ≥ 0 and 4FG ≥ s(c)², then s(c) d d' ≤ G d² + F d'².

*Proof.* G d² + F d'² ≥ 2√(FG) d d' ≥ s(c) d d'. ∎

Charge edge r with G to its left vertex r and with F to its right vertex r+1.

**Lemma 3 (no small label).** If a closed chain of any length has |c_r| ≥ 33/50 for all r,
then T ≤ (5/4) Σ d_r².

*Proof.* Put k(c) = sign(c)·√3/4 and

F(c) = 5/8 + k(c) − c²/2 − c/2,  G(c) = 5/8 − k(c) − c²/2 + c/2.

With x = |c| one has the identity

F(c)G(c) = (1−c²)/4 + ¼ (x − √3/2)² (x² + √3 x − 1/4).

The last factor is positive for x ≥ 33/50. F and G are concave on each sign range, and positive at its two
ends, so they are positive. Thus Lemma 2 applies to every edge. At a vertex with labels (c,c')
the total charge is

w(c,c') + F(c) + G(c') = 5/4 + k(c) − k(c') − (c−c')²/2.

For equal signs this is at most 5/4. For c < 0 < c' it is smaller than 5/4. For c > 0 > c' we have
c − c' ≥ 33/25, so (c−c')²/2 ≥ 2(33/50)² = 0.8712 > √3/2 = k(c) − k(c'). Sum over the vertices. ∎

The verifier checks both identities, the positivity and the threshold in Q(√3).
The second identity has degree two in each variable on each sign range.
It is checked on 3×3 points in each range, which is enough.

## 3. The transfer certificate

Fix a level L. Fix finitely many start data (x,α) and end data (z,β): labels x, z with numbers α, β ≥ 0.
Let g₀ < … < g_n be a grid from −1 to 1. For r = 1,…,ℓ−1 let F_r, G_r be continuous functions on [−1,1],
affine between grid points, with these properties.

* (P) F_r ≥ 0 and G_r > 0 at all grid points. For grid points,
  4F_r(g_k)G_r(g_k) ≥ 1−g_k² and
  2(F_r(g_k)G_r(g_{k+1}) + F_r(g_{k+1})G_r(g_k)) ≥ 1 − g_k g_{k+1}.
* (S) w(x,g_k) + α + G₁(g_k) ≤ L for all start data and all k.
* (C) w(g_i,g_k) + F_{r−1}(g_i) + G_r(g_k) ≤ L for 2 ≤ r ≤ ℓ−1 and all i, k.
* (E) w(g_i,z) + F_r(g_i) + β ≤ L for 1 ≤ r ≤ ℓ−1, all end data and all i.

**These finite conditions cover all labels.** On one grid interval 4F_rG_r − (1−c²) is a quadratic
polynomial. The numbers in (P) give its three Bernstein coefficients. They are nonnegative, so
4F_rG_r ≥ 1−c² on [−1,1]. The left sides of (S), (C), (E) are affine in each grid variable on each
interval, so their maximum over a cell is at a corner.

**Consequence.** Take a chain with 2 ≤ m ≤ ℓ vertices, inner labels c₁,…,c_{m−1} ∈ [−1,1], first label x,
last label z, and extra terms αd₁² and βd_m². Charge edge r with G_r(c_r) and F_r(c_r).
By Lemma 2 and (S), (C), (E), its total is at most L Σ d_r².

The verifier uses 341 grid points with denominator 1024. It finds G_r and F_r by a recursion from the left.
All numbers are integers in units of 1/(2·1024²·2²⁰). It then checks (P), (S), (C), (E) separately and exactly.
The soundness of the recursion is not used.

**Lemma 4 (open chains).** For an open chain with m ≤ 11 vertices, T ≤ 1.2499 Σ d_r².

*Proof.* If 0 < |c₀| < 1, the end bonus is zero and T is affine in c₀. The value c₀ = 1 or c₀ = −1 then gives
at least as much. The same holds for c_m. So c₀, c_m ∈ {−1,0,1}, with α = e(c₀) and β = e(c_m).
For m = 1 the verifier checks the nine values w(c₀,c₁)+e(c₀)+e(c₁) ≤ 1.2499.
For 2 ≤ m ≤ 11 it checks the certificate with ℓ = 11 and L = 1.2499. ∎

**Lemma 5 (closed chains).** For a closed chain with m ≤ 12 vertices, T ≤ (5/4) Σ d_r².

*Proof.* If all |c_r| ≥ 33/50, use Lemma 3. Otherwise some label has |c| < 33/50. By reversal we may assume
0 ≤ c < 33/50. Renumber the vertices so that this is c₀ = c_m = c. Cut the chain at this edge,
which joins vertex m to vertex 1. By Lemma 2,

s(c) d_m d₁ ≤ α d₁² + β d_m²  if α, β > 0 and 4αβ ≥ 1−c².

What is left is a chain from vertex 1 to vertex m with first and last label c and the extra terms α, β.

The range [0, 676/1024] contains [0, 33/50]. It is divided into 85 intervals [p,q]. On each interval α and β are
affine functions of c, given by their values at p and q. The condition 4αβ ≥ 1−c² is checked by its three Bernstein
coefficients. For fixed second label the left side of (S) is affine in c, and so is that of (E).
So it is enough to use the start data (p,α(p)), (q,α(q)) and the end data (p,β(p)), (q,β(q)).
For each interval the verifier checks a certificate with ℓ = 12 and L = 5/4. It covers all m from 2 to 12. ∎

*Role of the hypothesis.* The cut must be at a label that is not near √3/2. With all labels √3/2 and equal
amplitudes, a closed chain has T = (5/4) Σ d_r² exactly. This is a negative control.

## 4. Proof of the Theorem

**1 and 4.** Add Lemmas 4 and 5 over the components in (3), with Σ λ_k² = 1:
1 + I3322 ≤ 1.2499 q + 1.25 (1−q).

**2.** With at most 11 vertices, every open chain has at most 11 vertices. Every closed chain has an even number of
vertices, so at most 10. Part 1 gives the bound. The two-qubit strategy with labels ±√3/2 is a closed chain with
two vertices and has the value 1/4. The verifier evaluates it, and the closed chains with 4, 6, 8, 10 vertices,
from the six projectors in Q(√3).

**3.** This is the converse of 1. Closed chains have an even number of vertices, so the next length is 14.
The open chain of [1, Section 7.4] with 12 vertices has the value

168537926881665035081795643221209 / 673986236299034595853419863330360 > 1/4 + 6·10⁻⁵.

The verifier rebuilds its six rational projectors and evaluates the original functional. ∎

## 5. Limits

* The number 11 for open chains is sharp, by the example with 12 vertices.
* The number 12 for closed chains is not claimed to be sharp. In floating point the same single cut gives
  about 1.2502 at 14 vertices. This is a limit of the method, and it is not a strategy above 1/4.
* Estimate (3) uses that each φ_i is a multiple of one basis vector. For a state that is not aligned, the vectors φ_i
  overlap. The analogous estimate can then exceed 5/4 even for labels on C⁴⊗C³, where the true bound is 1/4
  [1, Section 11]. So this method cannot settle β₁₁ without a new idea for such states.

## References

1. M. Falconi, *The maximum of the I3322 Bell inequality up to local dimension six is 1/4*,
   arXiv:2612.40716v2 (28 December 2026). Preprint. Used: Lemma 4, Proposition 5, Section 7, Eqs. (29)–(31),
   Theorems 10, 13, 18 and Section 11.
2. K. F. Pál and T. Vértesi, *Maximal violation of a bipartite three-setting, two-outcome Bell inequality using
   infinite-dimensional quantum systems*, Phys. Rev. A 82, 022116 (2010), arXiv:1006.3032. Origin of the chain family.
   Cited through the problem materials and [1].
3. J. Pauwels, *The quantum supremum of the I3322 Bell inequality is not attained in finite dimension*,
   arXiv:2608.29734 (30 August 2026). Preprint. Background only.
