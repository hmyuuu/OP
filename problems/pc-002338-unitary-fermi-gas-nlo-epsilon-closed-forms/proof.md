# PC-2338 — Partial Result

## The NLO ε = 4 − d expansion of the unitary-Fermi-gas critical point in closed form

**Contributor:** Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

**Status: Partial Result.** This is not a Full Solution. Section 9 lists what stays open.

---

## 0. Summary

The best-developed controlled analytic expansion for the unitary Fermi gas at T_c is the
ε = 4 − d expansion of Nishida and Son. The next-to-leading order (NLO) of T_c and of the
thermodynamics at T_c was computed in [N1, N2]. Two two-loop constants were only known
numerically:

* C_P ≈ 8.4144 (the two-loop pressure, [N1] eq. (64), [N2] eq. (9.5));
* C_N ≈ 1.92181 (the two-loop density, [N1] eq. (72), [N2] eq. (9.13); called D in [NS] eq. (44)).

The review [NS] (2010/2012) still gives D ≈ 1.92181 as a numerical constant.

**New results proved here.**

1. **Theorem 1.** C_P = 7 ζ(3) and C_N = 4 (ln 2)².
2. **Theorem 2 (NLO in closed form).** At unitarity, to O(ε):
   * T_c/ε_F = √(2/(3π²)) [1 − K ε], with
     K = 3 ln A + (ln 3 − 5 ln 2 − 3)/8 − 2 ln²2/(3π²) = 0.0429196006317535128 (A = Glaisher's constant).
     Euler's γ and ln π cancel.
   * T_c/T_BEC = √(8/9) [1 + ε( (1/8) ln(8/9) + 2 ln²2/(3π²) )].
   * The density at T_c equals the density of the **ideal** Fermi–Bose mixture in d dimensions
     (fermions at μ = 0, dimers of mass 2m at μ_B = 0), minus exactly **2 ε ln²2 (mT/2π)^{d/2}**.
     This one term is the complete NLO interaction effect on T_c/ε_F.
   * The pressure at T_c equals the ideal-mixture pressure plus
     **ε [ (3π²/2) ln 2 − 7 ζ(3) ] T (mT/2π)^{d/2}**.
   * Closed forms for P/(nε_F), E/(nε_F), μ/ε_F and S/N at T_c (Section 5).
3. **Certified numbers.** All coefficients are enclosed in rational intervals of width < 10⁻²⁰.
   They reproduce every published 3–4 digit value in [N1, N2] (Section 6).
4. **Error analysis (heuristic, clearly marked).** With the exact inputs we evaluate five
   NLO-equivalent resummations at d = 3. We certify which two-point Padé interpolants are
   pole-free. The admissible two-sided interpolants give T_c/ε_F ∈ [0.1729, 0.1923] and
   P/(nε_F)|_{T_c} ∈ [0.1564, 0.1844] (Section 7). This spread is a scheme-dependence
   estimate. It is not a rigorous error bound.

`verify_all.py` checks every step that can be checked by machine (Section 8).

---

## 1. Framework and conventions (taken from [N1, N2])

We work inside the ε expansion of [NS06, N1, N2]. We do not re-derive the power counting or
the list of NLO diagrams. We use these facts from those sources:

* d = 4 − ε. The fermion–boson coupling is g² = 8π²ε/m² ([N2] eq. (2.6)).
  The boson propagator is D(p₀, p) = (p₀ − ε_p/2)^{−1}. The boson has mass 2m.
* At unitarity the boson chemical potential is μ_B = 2μ. Near T_c, μ/T = O(ε) ([N2] §9.1).
* The thermal mass of the zero Matsubara boson mode is Π_T = 2 ln 2 · εT − μ_B.
  T_c is where Π_T = 0. So **μ/T = ε ln 2 at T_c** ([N2] eqs. (9.2), (9.16); [NS] eq. (43)).
* The two-loop pressure is ([N1] eq. (63), [N2] eq. (9.4))

  P₂ = −g² ∫∫ [f(ε_p) f(ε_q) + (f(ε_p) + f(ε_q)) b(ε_{p−q}/2)] / (ε_p + ε_q − ε_{p−q}/2),  (1.1)

  and P₂ = −C_P ε (mT/2π)^{d/2} T ([N1] eq. (64)).
* The IR-finite part of the two-loop density is ([N1] eq. (71), [N2] eq. (9.12))

  N₂' = −(g²/T) ∫∫ { f₁ f̄₁ (f₂ + b) − 2 (f₁ − f_k) b b̄ } / ε_k,  (1.2)

  with f₁ = f(ε_{k+P/2}), f̄₁ = f(−ε_{k+P/2}), f₂ = f(ε_{k−P/2}), f_k = f(ε_k), b = b(ε_P/2),
  b̄ = b(−ε_P/2). Then N₂' = −C_N ε (mT/2π)^{d/2} ([N1] eq. (72)).

Here f(E) = 1/(e^{E/T} + 1), b(E) = 1/(e^{E/T} − 1), ∫ = ∫ d^dp/(2π)^d.
The constants are defined at d = 4 (the O(ε) prefactor g² already carries the ε).

**Units.** Set m = T = 1, so ε_p = p²/2, g² = 8π²ε and (mT/2π)² = 1/(4π²).

**Cross-check of the integrands.** Eq. (1.1) follows from second-order perturbation theory:
the process "fermion 1 + fermion 2 ↔ boson" gives the factor
n₁n₂(1 + n_B) − n_B(1 − n₁)(1 − n₂) = n₁n₂ + n_B(n₁ + n₂) − n_B. The last term is the vacuum
boson self-energy. It vanishes in dimensional regularization (scaleless ∫ d^dk/(2ε_k)).
The pair momentum is P = p − q. The relative momentum is k = (p + q)/2. The energy denominator is
ε_p + ε_q − ε_P/2 = k² = 2ε_k. Eq. (1.2) is ∂P₂/∂μ at μ = 0, symmetrised in k → −k. In that
derivative the fermions carry μ and the boson carries 2μ; the denominator does not depend on μ.
Nishida splits off the term 2 f_k b b̄/ε_k. Its k-integral gives Π₁₁, and it cancels an IR term
of the one-loop boson density ([N2] §9.4). `verify_all.py` (C4) evaluates (1.1) and (1.2) by direct
floating-point quadrature of the 4D vector integrals. It gets C_N ≈ 1.9218122 and C_P ≈ 8.4168
(the angular quadrature converges slowly for C_P). This agrees with the published numbers, so we
read the integrands correctly.

---

## 2. Three lemmas

**Lemma 1 (4D angular average).** Let u, v > 0 and let ω be uniform on S³ ⊂ ℝ⁴. Then for any fixed unit vector e,

⟨ 1/|u e − v ω|² ⟩_ω = 1/max(u, v)².

*Proof.* In ℝ⁴, y ↦ |y|^{−2} is harmonic on ℝ⁴ \ {0}. First let v < u. The sphere {u e − v ω} has
center u e and radius v < u, so the closed ball does not contain 0. By the mean-value property the
average equals the value at the center, 1/u². Next let v > u. By rotation invariance the average does
not depend on e, so it equals the average over independent uniform e and ω. That double average is
symmetric under (u, v) → (v, u). So the first case gives 1/v². The case u = v > 0 follows from the
explicit formula below, which is valid for all u, v > 0 (for a = b it is (1/a)∫₀^π (1 + cos θ) dθ = π/a). ∎

Equivalently, with a = u² + v², b = 2uv, (2/π)∫₀^π sin²θ dθ/(a − b cos θ) = 2(a − |u² − v²|)/b² = 1/max(u,v)².
The verifier checks this closed form exactly for 16 rational pairs.

**Lemma 2 (layer-cake).** For integrable g, h ≥ 0 on [0, ∞) (or absolutely integrable), and λ > 0,

∫₀^∞∫₀^∞ min(x, y/λ) g(x) h(y) dx dy = ∫₀^∞ G(t) H(λt) dt,  G(t) = ∫_t^∞ g, H(τ) = ∫_τ^∞ h.

*Proof.* min(x, y/λ) = ∫₀^∞ 1[t < x] 1[λt < y] dt. Apply Tonelli (Fubini for signed g with |g|, |h| integrable against min). ∎

**Lemma 3 (three logarithmic integrals).** Let ζ = ζ(3) and

I_A = ∫₀¹ ln²(1+u) du/u,  J = ∫₀¹ ln(1−u) ln(1+u) du/u,  I_B = −∫₀¹ ln(1+u) ln(1−u²) du/u.

Then I_A = ζ/4, J = −5ζ/8, I_B = 3ζ/8.

*Proof.* Use ∫₀¹ uⁿ ln²u du = 2/(n+1)³ (two integrations by parts). Then

(a) ∫₀¹ ln²(1−u) du/u = ∫₀¹ ln²w dw/(1−w) = Σ_{n≥0} 2/(n+1)³ = 2ζ.

(b) With w = u²: ∫₀¹ ln²(1−u²) du/u = ½ ∫₀¹ ln²(1−w) dw/w = ζ.

(c) With w = (1−u)/(1+u), du/u = −2 dw/(1−w²): ∫₀¹ ln²((1−u)/(1+u)) du/u = 2∫₀¹ ln²w dw/(1−w²)
= 2 Σ_{n≥0} 2/(2n+1)³ = 4 · (7/8) ζ = 7ζ/2.

All series have non-negative terms, so term-wise integration is allowed (monotone convergence).
Expand the squares: ln²(1−u²) = ln²(1−u) + 2 ln(1−u)ln(1+u) + ln²(1+u), and
ln²((1−u)/(1+u)) = ln²(1−u) − 2 ln(1−u)ln(1+u) + ln²(1+u). So

I_A + 2J = ζ − 2ζ = −ζ,  I_A − 2J = 7ζ/2 − 2ζ = 3ζ/2.

Hence I_A = ζ/4 and J = −5ζ/8. Finally ln(1−u²) = ln(1−u) + ln(1+u) gives I_B = −J − I_A = 3ζ/8. ∎

**Independent rigorous check (verify_all.py, C2).** I_A = 2 Σ_{n≥2} (−1)ⁿ H_{n−1}/n². This follows
from ln²(1+u) = 2 Σ_{n≥2} (−1)ⁿ H_{n−1} uⁿ/n and Abel's theorem. The terms H_{n−1}/n² decrease
for n ≥ 2, so two consecutive partial sums bracket the value. Also
I_B = Σ_{m≥1} (H_{2m} − H_m)/(2m²). This follows from −ln(1−u²) = Σ u^{2m}/m and
∫₀¹ u^{2m−1} ln(1+u) du = (H_{2m} − H_m)/(2m). The tail m > M uses
ln 2 − 1/(2m+1) ≤ H_{2m} − H_m ≤ ln 2 (integral comparison with 1/x). The verifier encloses both
series in rational intervals (M = N = 3000). The enclosures contain ζ(3)/4 and 3ζ(3)/8 and exclude
the mutated values ζ(3)/2 and ζ(3)/4.

---

## 3. Theorem 1: C_P = 7 ζ(3)

From (1.1) with m = T = 1 and denominator |p+q|²/4:

C_P = (1/(8π⁴)) [ J₁ + J₂ ],
J₁ = ∫∫ d⁴p d⁴q 4 f_p f_q/|p+q|²,  J₂ = 2 ∫∫ d⁴p d⁴q 4 f_p b(|p−q|²/4)/|p+q|²,

using p ↔ q symmetry for J₂ and 4π² · 8π²/(2π)⁸ = 1/(8π⁴) (the factor 4π² divides out (mT/2π)² = 1/(4π²)). (Explicitly: −P₂/(ε/(4π²)) = 32π⁴ (2π)^{−8} ∫∫ 4N/|p+q|².)

**Measure.** With x = p²/2: d⁴p = 2π² p³ dp = 4π² x dx, and p² = 2x.

**J₁.** Lemma 1 averages 1/|p+q|² to 1/max(p,q)² = 1/(2 max(x,y)). So
J₁ = (4π²)² · 4 ∫∫ x y f(x) f(y)/(2 max(x,y)) = 32π⁴ ∫∫ min(x,y) f(x) f(y).
Lemma 2 (λ = 1) with ∫_t^∞ f = ln(1+e^{−t}) gives ∫₀^∞ ln²(1+e^{−t}) dt = I_A (u = e^{−t}).
So J₁/(8π⁴) = 4 I_A.

**J₂.** Change variables k = (p+q)/2, P = p − q (Jacobian 1). Then 4/|p+q|² = 1/k² and
p = k + P/2. The inner integral is ∫ d⁴u f(u²/2)/|u − P/2|². Lemma 1 gives 1/max(u, P/2)².
Put P = 2s, y = s². Then d⁴P = 16 π² y dy, the boson energy is P²/4 = y, and
max(u, s)² = max(2x, y). So
J₂ = 2 · 16π² · 4π² ∫∫ x y f(x) b(y)/max(2x, y) = 128 π⁴ ∫∫ min(x, y/2) f(x) b(y).
Lemma 2 (λ = 2) with ∫_τ^∞ b = −ln(1 − e^{−τ}) gives ∫₀^∞ ln(1+e^{−t}) (−ln(1−e^{−2t})) dt = I_B.
So J₂/(8π⁴) = 16 I_B.

**Result.** C_P = 4 I_A + 16 I_B = ζ(3) + 6 ζ(3) = **7 ζ(3)** = 8.41439832211716… ∎

---

## 4. Theorem 1: C_N = 4 ln²2

From (1.2), with 1/ε_k = 2/k²: C_N = (K₁ − K₂)/(8π⁴), where

K₁ = ∫∫ d⁴k d⁴P f₁ f̄₁ (f₂ + b)/ε_k,  K₂ = 2 ∫∫ d⁴k d⁴P (f₁ − f_k) b b̄/ε_k.

Write φ(x) = f(x) f(−x) = −f'(x). Note ∫_t^∞ φ = f(t). Write b b̄ = b(y) b(−y) = −b(1+b) = b'(y).

**K₁, fermion part.** With p = k + P/2, q = k − P/2 (Jacobian 1), 1/ε_k = 8/|p+q|².
Lemma 1 and the measure give (4π²)² · 8 ∫∫ x y φ(x) f(y)/(2 max(x,y)) = 64π⁴ ∫∫ min(x,y) φ(x) f(y).
Lemma 2: 64π⁴ T₁ with T₁ = ∫₀^∞ f(t) ln(1+e^{−t}) dt. Now d/dt[−½ ln²(1+e^{−t})] = f(t) ln(1+e^{−t}).
So **T₁ = ½ ln²2** exactly.

**K₁, boson part.** As for J₂: 16π² · 4π² · 2 ∫∫ x y φ(x) b(y)/max(2x,y) = 128π⁴ T₂ with
T₂ = ∫∫ min(x, y/2) φ(x) b(y) = ∫₀^∞ f(t) (−ln(1−e^{−2t})) dt (finite).

**K₂.** The f₁ term gives the angular average 2/max(u, s)² = 2/max(2x, y). The f_k term gives 2/k² = 1/x.
Their difference is zero for y < 2x and (2/y − 1/x) for y > 2x. So
K₂ = 2 · 16π² · 4π² ∫∫_{y>2x} x y f(x) b'(y) (2/y − 1/x) = 128π⁴ T₃,
T₃ = ∫₀^∞ dx f(x) ∫_{2x}^∞ b'(y) (2x − y) dy.
Integrate by parts in y: ∫_{2x}^∞ b'(y)(2x − y) dy = [b(y)(2x − y)]_{2x}^∞ + ∫_{2x}^∞ b(y) dy = −ln(1 − e^{−2x}).
So **T₃ = T₂**. (Both are finite. The log singularity at x → 0 is integrable.)

**Result.** C_N = (64π⁴ T₁ + 128π⁴ T₂ − 128π⁴ T₃)/(8π⁴) = 8 T₁ = **4 ln²2** = 1.92181205567280569… ∎

(For the record, T₂ = π²/12 − ln²2. It cancels and is not needed.)

---

## 5. Theorem 2: NLO critical-point thermodynamics in closed form

Let s = d/2 = 2 − ε/2 and η(s) = (1 − 2^{1−s}) ζ(s) (DLMF 25.2.3). The one-loop ideal-gas pieces are
(DLMF 25.12.14–16):

* fermions (2 spins): N_F = 2η(s)(mT/2π)^s,  P_F = 2η(s+1) T (mT/2π)^s,
* dimers (mass 2m, μ_B = 0): N_B = 2^{1+s} ζ(s) (mT/2π)^s,  P_B = 2^s ζ(s+1) T (mT/2π)^s.

**Density at T_c.** Sum the pieces of [N2] eqs. (9.7), (9.9), (9.10), (9.13) at Π_T = 0, μ/T = ε ln 2:

N(T_c)/(mT/2π)^{d/2} = [2η(s) + 2^{1+s}ζ(s)] + 2 ln 2 · (μ/T) − ε C_N = [ideal mixture](d) + 2ε ln²2 − 4ε ln²2
= **[2η(s) + 2^{1+s}ζ(s)] − 2ε ln²2.**  (5.1)

At d = 4 the bracket is π²/6 + 4π²/3 = 3π²/2 (1/9 fermions, 8/9 bound pairs). Its O(ε) term is
−(3π² ln 2 + 18 ζ'(2))/4, as in [N2] eq. (9.14). The factor 2 ln 2 = 2η(1) is the one-μ-insertion
fermion density at d = 4.

**Fermi energy.** n = 2 (mε_F/2π)^{d/2}/Γ(d/2+1) (so ε_F = k_F²/2m). Hence
(ε_F/T)^{s} = X ≡ Γ(s+1) N/(2(mT/2π)^s). With Γ(3 − ε/2) = 2(1 − (ε/2)ψ(3)) and ψ(3) = 3/2 − γ
(DLMF 5.4.14), and 1/s = (1 + ε/4)/2:

**T_c/ε_F = √(2/(3π²)) [1 − K ε] + O(ε²),**
K = (2γ − 3 − 2 ln 2)/8 + (1/8) ln(3π²/2) − 3ζ'(2)/(2π²) − 2 ln²2/(3π²).  (5.2)

This is [N1] eq. (75)/[N2] eq. (9.16) with C_N − 2 ln²2 = 2 ln²2 inserted. With
ζ'(2) = (π²/6)(γ + ln 2π − 12 ln A) (DLMF 2.10.6, 5.17.7), γ and ln π cancel:

**K = 3 ln A + (ln 3 − 5 ln 2 − 3)/8 − 2 ln²2/(3π²) = 0.04291960063175351279…**  (5.3)

So T_c/ε_F = 0.25989893374455870 − 0.01115475844093503 ε + O(ε²).

**Ratio to the ideal dimer BEC.** T_BEC/ε_F = ½ [ζ(s)Γ(s+1)]^{−1/s} ([N2] eq. (9.17)). From (5.1),
T_c/T_BEC = {2^{1+s}ζ(s)/[2η(s) + 2^{1+s}ζ(s) − 2ε ln²2]}^{1/s}. At s = 2 the logarithmic
derivatives of η(s) and of 2^{1+s}ζ(s) in s are equal: (d/ds) ln(1 − 2^{1−s}) at s = 2 is ln 2. So the
fermion fraction 1/9 does not change at O(ε). Only the exponent 1/s and the interaction term remain:

**T_c/T_BEC = √(8/9) [1 + ε ( (1/8) ln(8/9) + 2 ln²2/(3π²) )] + O(ε²)**,
coefficient 0.01773049924609923…  (5.4)

[N1] eq. (77) gives 1 + 0.0177ε. The NLO shift of T_c relative to ideal dimers is therefore
two simple terms. One is kinematic: (1/8)ln(8/9) = −0.0147. One is the interaction:
2 ln²2/(3π²) = +0.0325. The interaction raises T_c.

**Pressure at T_c.** From [N2] eq. (9.6) at μ/T = ε ln 2, μ_B = 2μ:

P(T_c)/(T(mT/2π)^{d/2}) = [2η(s+1) + 2^s ζ(s+1)] + ε [ (π²/6 + 4π²/3) ln 2 − C_P ]
= **[ideal mixture](d) + ε [ (3π²/2) ln 2 − 7ζ(3) ].**  (5.5)

(3π²/2) ln 2 − 7ζ(3) = 1.8472… > 0. Divide by n ε_F:

**P/(nε_F)|_{T_c} = p₀ (1 + κ_P ε)**, p₀ = (11/2) ζ(3) (2/(3π²))^{3/2} = 0.11606498234676977…,

κ_P = [ (3π²/2) ln 2 − 7ζ(3) − (9 ln 2 ζ(3) + 11 ζ'(3))/4 ] / ((11/2)ζ(3))
  + ln 2/2 + 3ζ'(2)/π² + 4 ln²2/(3π²) − K = 0.16183645305537951…  (5.6)

**Other functions at T_c** (E = (d/2)P at unitarity; T S = (d/2+1)P − μN):

* E/(nε_F) = 2p₀ + (2p₀κ_P − p₀/2) ε = 0.232129964693… − 0.020465401040… ε,
* μ/ε_F = ε ln 2 √(2/(3π²)) = 0.180148213155… ε,
* S/N = 3p₀/a₀ + [ (p₀/a₀)(3κ_P + 3K − ½) − ln 2 ] ε = 1.339732110569… − 0.642117605697… ε,
  with a₀ = √(2/(3π²)).

All numbers are certified enclosures from `verify_all.py` (Section E). The derivation of
(5.1)–(5.6) from the published intermediate formulas is checked as an exact algebraic identity
(Section D of the verifier; see §8).

**Remark (below T_c, leading order).** The same framework gives the effective potential near T_c
([N2] eq. (8.45)). Its quartic coefficient (m/2π)²/(16T) comes from
∫₀^∞ [tanh(x/2)/(8x²) − sech²(x/2)/(16x)] dx = [−tanh(x/2)/(8x)]₀^∞ = 1/16, an exact integration by
parts. With the quadratic coefficient (T ln 2 − μ_B/(2ε))(m/2π)² this gives φ² = 8T(T_c − T) ln 2,
as in [N2] eq. (8.47). This is the leading-order statement on the superfluid side. We add no new
NLO result below T_c.

---

## 6. Agreement with the published decimals

The verifier checks that each certified interval lies within half a unit of the last published digit:

| quantity | published ([N1],[N2]) | closed form (this work) |
|---|---|---|
| C_N | 1.92181 | 4 ln²2 = 1.921812055672805698… |
| C_P | 8.4144 | 7ζ(3) = 8.414398322117159997… |
| T_c/ε_F | 0.260 − 0.0112ε | 0.259898933744558702 − 0.011154758440935026ε |
| T_c/T_BEC | 0.943(1 + 0.0177ε) = 0.943 + 0.0167ε | √(8/9)(1 + 0.017730499246099236ε) |
| P/(nε_F) | 0.116 + 0.0188ε | 0.116064982346769770 + 0.018783545066936458ε |
| E/(nε_F) | 0.232 − 0.0205ε | 0.232129964693… − 0.020465401040…ε |
| μ/ε_F | 0.180ε | 0.180148213155…ε |
| S/N | 1.340 − 0.642ε | 1.339732110569… − 0.642117605697…ε |

---

## 7. Truncation error at d = 3 (heuristic)

The problem asks how the truncation error at d = 3 can be estimated. With the exact NLO inputs we
compare schemes that all agree to O(ε). Their spread estimates the size of the unknown O(ε²) terms.
**This is not a rigorous bound.** Each value below is certified as the value of its scheme.

**Schemes for T_c/ε_F at d = 3:**

| scheme | T_c/ε_F |
|---|---|
| S1: truncated series at ε = 1 | 0.24874 |
| S2: (5.1) with exact d = 3 ideal-mixture functions, interaction term −2 ln²2 frozen | 0.21261 |
| S3: T_BEC(d=3) · √(8/9)(1 + κ), κ from (5.4) | 0.20921 |
| two-sided [2/0] (matches d = 2 LO, d = 4 NLO) | 0.17291 |
| two-sided Padé [0/2] | 0.17452 |
| two-sided Borel–Padé [0/2] (float; heuristic) | 0.1922 |
| two-sided Padé [1/1] | inadmissible: pole at ǭ = 1.8795 (certified) |

The two-sided form is T_c/ε_F = (2e^{γ−1}/π) e^{−1/ǭ} F(ǭ), F(0) = 1, ǭ = d − 2 ([NS] eq. (47)).
F(2) and F'(2) are fixed by (5.2). The [2/0], [0/2] and Borel–Padé values reproduce the published
0.173, 0.175, 0.192 ([NS] eq. (48)). The [1/1] Padé is certified to have a pole at
ǭ* ∈ (1, 2), so it is excluded. (Ref. [N2] reports that the Borel–Padé [1/1] has no solution.)

**Pressure.** We match P/(nε_F) = ½ − (5/8)ǭ at d = 2 ([N2] eq. (9.27)) and p₀(1 + κ_P ε) at d = 4 with
two-point Padé approximants [M/N], M + N = 3. The conditions are linear in the coefficients.
The verifier solves them in interval arithmetic and certifies the denominators root-free on [0, 2]
by interval evaluation on 400 sub-boxes:

| [M/N] | P/(nε_F) at d = 3 | admissible |
|---|---|---|
| [3/0] | 0.15648 | yes |
| [2/1] | 0.18432 | yes |
| [1/2] | 0.25578 | no (pole in [0, 2]) |
| [0/3] | 0.17907 | yes |

Scheme S1 gives 0.13485. Scheme S2 gives 0.10218. S2 is poor for P: the ideal-mixture picture
misses most of the Fermi pressure at d = 3.

**Comparison with benchmarks** (values transcribed from the primary sources):

| source | T_c/T_F | P/(nε_F) at T_c |
|---|---|---|
| Ku et al., Science 335, 563 (2012) [arXiv:1110.3309] | 0.167(13) | — |
| Burovski et al., PRL 96, 160402 (2006) | 0.152(7) | 0.207(7) (their eq. (8)) |
| Goulko & Wingate, PRA 82, 053621 (2010) | 0.173(6) | 0.184(9) = (2/3)·0.276(14) |
| Jensen, Gilbreth, Alhassid, arXiv:2408.16676 (2024) | 0.16(1) | — |

Facts certified by the verifier: the hull of admissible two-sided T_c interpolants, [0.1729, 0.1923],
overlaps the 1σ windows of Ku et al. and Goulko–Wingate. It does not overlap the 1σ windows of
Burovski et al. and of Jensen et al.; it lies about 1–3σ above them. The naive truncation 0.249 is
outside every 3σ window. The admissible P hull [0.1564, 0.1844] overlaps Goulko–Wingate. It lies
below the Burovski et al. value.

**Interpretation.** On the d = 4 side the NLO corrections are small (|K| = 0.043, κ = 0.018,
κ_P = 0.16). The large uncertainty at d = 3 comes from the choice of resummation, and mainly from
the non-analytic d → 2 end. The spread across all NLO-equivalent T_c schemes is [0.173, 0.249].
The spread across admissible two-sided schemes is [0.173, 0.192]. Theorem 2 removes the numerical
uncertainty of the inputs. It does not reduce the scheme spread. That needs O(ε²) or O(ǭ) data.

---

## 8. What `verify_all.py` checks

Python standard library only, single thread, no network. Runtime ≈ 3 s.

* **B. Certified constants.** π (Machin), ln 2, ln 3, ln π (atanh series with tail bounds), γ, ζ(2),
  ζ(3), ζ(3/2), ζ(5/2), ζ'(2), ζ'(3) (Euler–Maclaurin, DLMF 2.10.1, remainder bound from DLMF 24.9.2),
  ζ(3) cross-checked by the series DLMF 25.6.9, and Glaisher's ln A cross-checked against
  A = 1.28242 71291 00622 63687… (DLMF 5.17.6). Interval end points are exact rationals on a 2⁻²⁵⁶ grid.
* **C. Theorem 1.** Exact angular lemma; rigorous series enclosures of I_A and I_B; the algebra of
  Lemma 3 and of the C_P, C_N assembly as exact identities; float sanity quadrature of the raw
  integrals (1.1), (1.2); agreement with the published 1.92181 and 8.4144.
* **D. Theorem 2 (exact).** The ε-expansion is carried out with dual numbers a + bε. Transcendental
  constants are replaced by independent random rationals (three seeds). Exact Fraction equality then
  tests each algebraic identity: (5.1) equals [N2] eq. (9.14); K equals [N2] eq. (9.16) with symbolic C_N;
  P equals [N2] eq. (9.6) with symbolic C_P; κ_P, (5.3) (with the DLMF 2.10.6 relation imposed) and
  (5.4) equal their closed forms.
* **E. Certified numbers** and agreement with all published decimals in §6.
* **F. Resummation schemes**, certified per scheme; certified admissibility of Padé denominators.
* **H. Heuristic float section.** Borel–Padé [0/2] (reproduces 0.192). Marked as certifying nothing.
* **I. Benchmarks** (as stated in §7).
* **N. Twelve negative controls.** Wrong C_P (6ζ(3)), wrong C_N (2 ln²2), wrong angular average
  (1/min²), wrong I_A, wrong I_B, wrong ψ(3), dropped μ-insertion density, wrong η factor, E = (3/2)P,
  κ without the interaction term, flipped matching slope, sign error in the Glaisher form. Each one must
  make its check fail. The script exits 0 only if all main checks pass and all mutations are detected.

---

## 9. Open gaps (honest list)

1. **Not a Full Solution.** We do not prove that the ε expansion converges or is Borel summable at
   ε = 1. We give no rigorous error bound at d = 3. The §7 spread is a heuristic.
2. **Dependence on [N1, N2].** Theorem 1 is an exact evaluation of the integrals (1.1) and (1.2)
   as published. We checked the statistical factors of (1.1) and that (1.2) is ∂P₂/∂μ. We did not
   re-derive the power counting, the full list of NLO diagrams, or the handling of the boson
   zero mode (the resummation that makes N_B IR finite). These are taken from [N1, N2].
3. **No NNLO.** The O(ε²) terms of T_c and P are unknown. Near T_c they need three-loop diagrams and
   the zero-mode sector (critical O(2) fluctuations in d = 4 − ε).
4. **The d = 2 side** is used only at leading order, (2e^{γ−1}/π)e^{−1/ǭ}. Its O(ǭ) correction is
   not known. It would add one more matching condition.
5. **Spin multiplicity / other expansions.** We do not treat the 1/N (Sp(2N)) expansion.
6. **Below T_c** we only restate the leading-order mean-field form near T_c (§5 remark).

---

## References (all checked against the primary source in this work)

* [PC] Physics Commons card PC-2338, https://openrsi.foundation/openrsi-physics/commons/p/PC-002338/ (posed via arXiv:2408.16676).
* [NS06] Y. Nishida, D. T. Son, *Epsilon expansion for a Fermi gas at infinite scattering length*, PRL 97, 050403 (2006), arXiv:cond-mat/0604500.
* [N1] Y. Nishida, *Unitary Fermi gas at finite temperature in the ε expansion*, PRA 75, 063618 (2007), arXiv:cond-mat/0608321 (eqs. (63), (64), (71), (72), (75)–(82)).
* [N2] Y. Nishida, *Unitary Fermi gas in the epsilon expansion*, PhD thesis, arXiv:cond-mat/0703465 (eqs. (2.6), (8.45)–(8.47), (9.2)–(9.30), Table 9.1).
* [NS2] Y. Nishida, D. T. Son, *Fermi gas near unitarity around four and two spatial dimensions*, PRA 75, 063617 (2007), arXiv:cond-mat/0607835 (d = 2 + ǭ gap, eqs. (132), (143)).
* [NS] Y. Nishida, D. T. Son, *Unitary Fermi gas, ε expansion, and nonrelativistic conformal field theories*, Lect. Notes Phys. 836, 233 (2012), arXiv:1004.3597 (eqs. (40)–(48); "D ≈ 1.92181").
* [B] E. Burovski, N. Prokof'ev, B. Svistunov, M. Troyer, PRL 96, 160402 (2006), arXiv:cond-mat/0602224 (T_c/ε_F = 0.152(7); eqs. (6)–(8)).
* [GW] O. Goulko, M. Wingate, PRA 82, 053621 (2010), arXiv:1008.3348 (T_c/ε_F = 0.173(6) balanced; E/(Nε_F) = 0.276(14); T_BEC = 0.218ε_F).
* [K] M. J. H. Ku, A. T. Sommer, L. W. Cheuk, M. W. Zwierlein, Science 335, 563 (2012), arXiv:1110.3309 (T_c/T_F = 0.167(13)).
* [J] S. Jensen, C. N. Gilbreth, Y. Alhassid, arXiv:2408.16676 (T_c = 0.16(1) T_F).
* [DLMF] NIST Digital Library of Mathematical Functions: 2.10.1, 2.10.6, 5.4.14, 5.17.6–7, 24.9.2, 25.2.3, 25.6.1, 25.6.9, 25.12.14–16.
