# PC-4499 (PC-004499) — Partial Result

**Card:** Experimental realization of a Bose–Einstein condensate of tetraatomic chiral molecules.
**Contributor:** Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver
**Status of this document:** **Partial Result.** It is *not* a solution. The card asks for an experiment. No experiment was done. This document gives exact, checkable theory results that constrain which experiment is worth doing.

---

## 0. Summary of claims

| # | Claim | Type | Checked in `verify_all.py` |
|---|---|---|---|
| T1 | Quantum-statistics census of all distinct stable isotopologues of HSOH, H₂S₂, H₂Se₂, H₂Te₂ (bosonic/total 24/48, 20/36, 42/78, 72/136). Every homo-isotopic H₂X₂ is a boson. | exact enumeration | A1–A5 |
| L2 | For every homo-isotopic H₂X₂, both components of the J = 0 ground tunnelling doublet are allowed by nuclear-spin statistics, with weight g ≥ 1 (table). | exact counting | A6–A8 |
| P3 | Two-mode (L/R) mean-field theory of a chiral condensate: exact minimiser structure, bifurcation at Λ = 1, and the rigorous response bound \|z\| ≤ \|ε\| / (Δ(1−Λ)). | analytic + exact checks | B1–B3 |
| **T4** | **Dilute-gas bound (main new result):** in any dilute condensate (n a_max³ ≤ η), Λ ≤ 4 η^{1/3} ζ(3/2)^{2/3} k_B T_c(n) / Δ. | analytic + interval arithmetic | B4–B5 |
| C5 | Feasibility map: interaction-driven chiral localisation or amplification needs Δ/h below ≈ 0.73 MHz even at the generous corner η = 0.1, T_c = 10 µK. For HSOH, Λ ≤ 0.0123 and the amplification factor is ≤ 1.0124. At a realistic corner (η = 10⁻², T_c = 100 nK), only H₂Te₂ among the four named species passes. | rigorous corollary of T4 + literature splittings | B6–B7, B9 |
| L6 | Stationary-chirality bound, valid at every temperature in self-consistent mean field: \|z\| ≤ \|ε\| / (\|δ\| − \|Λ\|/2) (posing-paper convention). With the posing paper's own parameters at Λ = 200 Hz, this gives \|z\| ≤ 2.0×10⁻¹⁰ (HSOH), 2.0×10⁻⁴ (H₂Se₂), 0.1125 (H₂Te₂). This contradicts the paper's "complete enantiomeric excess for all three molecules" for any stationary state. | analytic + exact | B8, NC10 |

Fourteen planted mutations (NC1–NC14) make the matching checks fail. This shows that the checks are not vacuous.

---

## 1. Setting and notation

- A *chiral tetraatomic molecule* here is HSOH (skeleton H–S–O–H) or H₂X₂ with X ∈ {S, Se, Te} (skeleton H–X–X–H). Each has a non-planar equilibrium geometry (dihedral angle near 90°). The two mirror forms are called L and R.
- L and R are connected by torsion through a cis or trans planar barrier. The ground-state tunnelling splitting is Δ > 0 (energy). The parity-violating (PV) energy difference is ε = E_R − E_L (sign convention: ε > 0 favours L).
- In the L/R basis the single-molecule internal Hamiltonian of the ground tunnelling doublet is
  H₁ = −(Δ/2) σ_x − (ε/2) σ_z.
  Its eigenvalues are ±½√(Δ² + ε²). Its ground state has chirality z₀ = ⟨σ_z⟩ = ε / √(Δ² + ε²).
- n is the number density. g = 4πħ² a / m is the L–L (= R–R by mirror symmetry) coupling constant. g_LR = 4πħ² a_LR / m is the L–R coupling constant. (Equal masses, so the reduced mass is m/2 and 2πħ² a_LR/(m/2) = 4πħ² a_LR/m.)
- T_c(n) is the ideal-Bose-gas critical temperature at density n: k_B T_c = (2πħ²/m) (n / ζ(3/2))^{2/3}. It is only a way to express n; the gas need not be at T_c.
- a_max = max(|a|, |a_LR|). "Dilute with parameter η" means n a_max³ ≤ η.

---

## 2. Theorem 1 — quantum statistics census (exact)

**Statement.** Let a neutral molecule contain nuclei with neutron numbers N_i. It is a composite boson if and only if Σ N_i is even.

**Proof.** A neutral molecule with total proton number Z has Z electrons. So it contains 2Z + Σ N_i spin-½ fermions. A bound composite of f fermions has half-integer total angular momentum iff f is odd (addition of angular momenta). By the spin-statistics theorem for composites, it then obeys Fermi statistics. 2Z is even. So the parity of f equals the parity of Σ N_i. ∎

**Corollary 1a.** Every homo-isotopic H₂X₂ (same H isotope twice, same X isotope twice) is a boson, because Σ N_i = 2N_H + 2N_X is even. The verifier checks all 36 such isotopologues (A3).

**Counting rule.** Write an isotopologue as an ordered list of isotopes along the skeleton.
- H–X–X–H read from either end is the same molecule. So (h₁, x₁, x₂, h₂) and (h₂, x₂, x₁, h₁) are one isotopologue. The end-to-end reversal is a proper C₂ rotation of the skeleton. It does not exchange L and R. The L and R forms of one isotopologue are not counted separately.
- H–S–O–H has no such symmetry. Its two H sites are different (H on S, H on O). So HSOD and DSOH stay separate.
- Only reversal is divided out. For example, ¹H⁷⁸Se⁸⁰Se²H and ¹H⁸⁰Se⁷⁸Se²H are not related by reversal. They count as two.

**Corollary 1b (count).** Let h and x be the numbers of stable isotopes of H and X. The number of distinct H₂X₂ isotopologues is (h²x² + hx)/2. The number of bosonic ones is (h²x²/2 + hx)/2.

**Proof.** There are h²x² ordered lists. Reversal acts on them as a group of order 2. Its fixed lists have h₁ = h₂ and x₁ = x₂. These are the hx homo-isotopic lists. Burnside's lemma gives the first count. Here h = 2, and ¹H ↔ ²H at site 1 flips the parity of Σ N_i. So exactly half of the ordered lists are bosonic. Reversal does not change Σ N_i, and all hx fixed lists are bosonic (Corollary 1a). Burnside's lemma on the bosonic lists gives the second count. ∎

With h = 2 and x = 4, 6, 8: totals (64 + 8)/2 = 36, (144 + 12)/2 = 78, (256 + 16)/2 = 136. Bosonic: (32 + 8)/2 = 20, (72 + 12)/2 = 42, (128 + 16)/2 = 72. For HSOH the counts are 2·4·3·2 = 48 and 24.

**Census (A2, A5).** We use the stable isotopes and the IUPAC/CIAAW representative abundances of table TICE-2009 (Berglund and Wieser, Pure Appl. Chem. 83, 397 (2011)). Long-lived ⁸²Se, ¹²⁸Te, ¹³⁰Te are counted as stable. The abundance of an isotopologue is the sum over its equivalent ordered lists. So a mixed pair X ≠ X′ with two equal H isotopes has a factor 2: 2 p_H² p_X p_X′.

| species | distinct stable isotopologues | bosonic | boson fraction in natural abundance | most abundant boson overall (fraction) | most abundant homo-isotopic boson (fraction) |
|---|---|---|---|---|---|
| HSOH | 48 | 24 | 0.99190 | ¹H³²S¹⁶O¹H (0.9474) | not applicable |
| H₂S₂ | 36 | 20 | 0.98489 | ¹H³²S³²S¹H (0.9021) | same |
| H₂Se₂ | 78 | 42 | 0.85888 | ¹H⁸⁰Se⁸⁰Se¹H (0.2461) | same |
| H₂Te₂ | 136 | 72 | 0.85331 | **¹H¹²⁸Te¹³⁰Te¹H (0.2163)** | ¹H¹³⁰Te¹³⁰Te¹H (0.1161) |

**Two different questions.** "Most abundant boson overall" and "most abundant homo-isotopic boson" have different answers for H₂Te₂.
- *H₂Te₂.* The mixed molecule ¹H¹²⁸Te¹³⁰Te¹H has 2 × 0.3174 × 0.3408 × 0.999885² = 0.2163. This is 1.86 times the 0.1161 of ¹H¹³⁰Te¹³⁰Te¹H. The mixed bosons ¹H¹²⁶Te¹³⁰Te¹H (0.1284) and ¹H¹²⁶Te¹²⁸Te¹H (0.1196) are also above 0.1161. So the homo-isotopic ¹³⁰Te molecule is only fourth.
- *H₂Se₂.* The same factor 2 gives ¹H⁷⁸Se⁸⁰Se¹H 0.2358. This is just below the 0.2461 of ¹H⁸⁰Se⁸⁰Se¹H. The order does not change, but the two are close.
- *H₂S₂.* ¹H³²S³⁴S¹H has 0.0807. This is far below 0.9021.
- *HSOH.* No entries combine.

**Stability of this order (A5c).** Let p₁ ≥ p₂ be the two largest abundances of X. The homo pair leads iff p₁ > 2p₂. Otherwise the mixed pair (1, 2) leads. Within the quoted abundance uncertainties, 2p₂/p₁ lies in [0.084, 0.095] for S, [0.939, 0.978] for Se and [1.825, 1.902] for Te. The newer table TICE-2013 (Meija et al., Pure Appl. Chem. 88, 293 (2016)) has the same Te values. It revises Se to 0.4980(36) for ⁸⁰Se and 0.2369(22) for ⁷⁸Se. The Se range is then [0.936, 0.967]. So the order is the same with both tables.

The natural boson fraction does not depend on the counting rule, because it is a sum over all ordered lists. It equals (1 + Π_i (1 − 2p_i)) / 2, where p_i is the odd-N abundance of the element at site i. The verifier checks this closed form against brute-force enumeration (A2).

Named cases (A4): ¹H³²S¹⁶O¹H boson; HSOD fermion; DSOD boson; H³³SOH fermion; H³²S¹⁸OH boson; H₂⁸⁰Se⁸⁰Se boson; H₂⁸⁰Se⁷⁷Se fermion; H₂⁷⁸Se⁸⁰Se boson; H₂¹³⁰Te₂ boson; H₂¹³⁰Te¹²⁵Te fermion; HD¹²⁸Te¹³⁰Te fermion.

**Consequence for the experiment.** For HSOH and H₂S₂, natural samples are already > 98 % bosonic. The main isotopologue needs no enrichment. For H₂Se₂ and H₂Te₂, a natural sample spreads over many isotopologues. The most abundant boson is only 24.6 % (¹H₂⁸⁰Se₂) or 21.6 % (¹H¹²⁸Te¹³⁰Te¹H) of molecules. The most abundant homo-isotopic Te boson, ¹H₂¹³⁰Te₂, is only 11.6 %. A single-species condensate needs isotope-enriched Se or Te, or isotopologue-selective state preparation. The choice of Te target depends on the aim. Natural abundance favours ¹H¹²⁸Te¹³⁰Te¹H. A single nuclear-spin state favours ¹H₂¹³⁰Te₂ (§3). Different isotopologues are distinguishable particles, so they do not join one condensate.

---

## 3. Lemma 2 — nuclear-spin statistics of the J = 0 tunnelling doublet

**Setting.** Homo-isotopic H₂X₂ with nuclear spins I_H, I_X. The molecular-symmetry group with L↔R tunnelling feasible is G₄ = {E, P, E*, P*}, with P = (H₁H₂)(X₁X₂).

**Statement.** In the vibronic ground state, both J = 0 tunnelling components |±⟩ = (|L⟩ ± |R⟩)/√2 exist. Each has nuclear-spin weight
g = (number of nuclear-spin functions with P-eigenvalue σ_P), with σ_P = (−1)^{2I_H + 2I_X},
and g ≥ 1 for every isotope choice.

**Proof.**
1. P is feasible without tunnelling. Its equivalent rotation is the C₂ rotation about the molecular C₂ axis. The electronic ground state is closed-shell ¹A. The vibrational ground state is totally symmetric in C₂. A J = 0 rotational function is invariant under any rotation. So P|L⟩ = +|L⟩.
2. P commutes with E*. So P|R⟩ = P E*|L⟩ = E* P|L⟩ = +|R⟩. Hence both |±⟩ are P-even. They differ only in E*-parity (±).
3. A transposition of two identical nuclei multiplies the full wavefunction by +1 (integer spin) or −1 (half-integer spin). So the full wavefunction has P-eigenvalue σ_P = (−1)^{2I_H}(−1)^{2I_X}. The rovibronic part is P-even. So the nuclear-spin part must have P-eigenvalue σ_P.
4. For a pair of spins I with d = 2I + 1, there are d(d+1)/2 symmetric and d(d−1)/2 antisymmetric spin functions. Let S_H, A_H, S_X, A_X be these counts. The number of P-even functions is S_H S_X + A_H A_X. The number of P-odd functions is S_H A_X + A_H S_X.
5. g ≥ 1: if σ_P = +1, then g ≥ S_H S_X ≥ 1. If σ_P = −1, exactly one of the pairs has half-integer spin, so its A ≥ 1. The other pair has S ≥ 1. Then g ≥ 1. ∎

Values (A6–A7): ¹H₂⁸⁰Se₂ g = 1 (para-H₂ only); ²H₂⁸⁰Se₂ g = 6; ¹H₂⁷⁷Se₂ g = 10; ¹H₂¹²⁵Te₂ g = 10; same pattern for S and Te.

For HSOH, no permutation of identical nuclei is feasible (the two H sites differ). The MS group is {E, E*}. Every rovibronic level exists with full weight Π(2I_i + 1).

**Mixed-isotope H₂X₂ (A8).** Lemma 2 does not apply to ¹H¹²⁸Te¹³⁰Te¹H or ¹H⁷⁸Se⁸⁰Se¹H. The two X nuclei are different particles. So P = (H₁H₂)(X₁X₂) is not a permutation of identical nuclei. Exchange of the two H nuclei alone is not feasible, because it needs bond breaking. The MS group is {E, E*}, as for HSOH. Both J = 0 tunnelling components exist with the full weight g = 2 × 2 × 1 × 1 = 4. These are the four spin states of two inequivalent protons. So the mixed molecule is a boson with a tunnelling doublet, but its J = 0 level is not a single nuclear-spin state.

**Consequence.** No spin-statistics rule removes the ground tunnelling doublet. A condensate in the absolute ground level of ¹H₂⁸⁰Se₂ or ¹H₂¹³⁰Te₂ is in a single nuclear-spin state (para, g = 1). That is the cleanest target for "macroscopic occupation of one quantum state". ¹H₂⁸⁰Se₂ is also the most abundant H₂Se₂ boson overall. ¹H₂¹³⁰Te₂ is only the most abundant *homo-isotopic* H₂Te₂ boson (11.6 %). The most abundant H₂Te₂ boson overall, ¹H¹²⁸Te¹³⁰Te¹H (21.6 %), has g = 4. A condensate of it in one quantum state also needs preparation of one nuclear-spin state. Ortho and para H₂X₂ do not interconvert on experimental time scales; so ortho/para separation, not cooling, sets the spin purity.

---

## 4. Proposition 3 — two-mode mean-field theory of a chiral condensate

Assume all molecules share one spatial mode (uniform gas, or local-density approximation) and the internal space is the ground tunnelling doublet. Write N_L = N(1 + z)/2, N_R = N(1 − z)/2.

**(a) Interaction energy (B1).**
½ g n_L² + ½ g n_R² + g_LR n_L n_R = (n²/4)[(g + g_LR) + (g − g_LR) z²].
This is a polynomial identity of degree ≤ 2 in n and z and ≤ 1 in g and g_LR. The verifier checks it on a 3 × 3 × 2 × 2 grid of distinct points. That is a complete proof (a polynomial with these degree bounds that vanishes on such a grid is zero).

**(b) Energy per particle.** With Λ := n (g_LR − g) / Δ and the coherent-state relative phase φ,
e(z, φ) = −(Δ/2) √(1 − z²) cos φ − (ε/2) z − (ΛΔ/4) z² + const.
For Δ > 0 the minimum has cos φ = 1. Write e(z) = e(z, 0).

**(c) Derivatives.** e′(z) = (Δ z / 2)(1/√(1 − z²) − Λ) − ε/2 and
e″(z) = (Δ/2)(1 − z²)^{−3/2} − ΛΔ/2 ≥ (Δ/2)(1 − Λ).
Also e′(z) → ±∞ as z → ±1, so every minimiser is interior.

**(d) Λ < 1: unique, bounded response.** e is strongly convex with modulus μ = (Δ/2)(1 − Λ). So it has one minimiser z(ε). Strong convexity gives |z(ε) − 0| ≤ |e′(0)| / μ. Since e′(0) = −ε/2,
**|z(ε)| ≤ |ε| / (Δ (1 − Λ)).**
The implicit-function theorem at ε = 0 gives dz/dε = 1/(Δ(1 − Λ)). So the mean-field "amplification" over the single-molecule value ε/Δ is A = 1/(1 − Λ). Check B3 brackets the minimiser at five rational test points with exact interval arithmetic.

**(e) Λ > 1, ε = 0: spontaneous chirality.** e′(z) = (Δ z/2)(1/√(1 − z²) − Λ). On (0, 1) it is negative for z < z* and positive for z > z*, with z* = √(1 − 1/Λ²). So the two global minimisers are ±z*, and z = 0 is a local maximum (e″(0) = (Δ/2)(1 − Λ) < 0). Check B2 confirms the stationarity condition exactly and catches the wrong formula √(1 − 1/Λ) (NC3).

**(f) Λ > 1, ε ≠ 0.** The energies of the two branches differ by e(−z*) − e(z*) = ε z* per molecule to first order, that is N ε z* for the condensate. This extensive bias is the known mechanism behind "ultracold amplification" proposals. We do not claim it as new.

**Scope.** (a)–(f) are mean-field (Gross–Pitaevskii, single spatial mode) statements. Beyond mean field, for Λ > 1 the exact ground state at ε = 0 is a cat-like superposition, and its splitting is exponentially small in N. We do not use that regime.

---

## 5. Theorem 4 — dilute-gas bound on interaction-driven chirality (main new result)

**Statement.** In the two-mode mean-field model of §4, assume the gas is dilute with parameter η: n a_max³ ≤ η. Then
**Λ ≤ C(η) · k_B T_c(n) / Δ, with C(η) = 4 η^{1/3} ζ(3/2)^{2/3}.**

Rigorous constants (B4, interval arithmetic): ζ(3/2) ∈ [2.6123753431, 2.6123753543]; ζ(3/2)^{2/3} ≤ 1.89681; C(10⁻³) ≤ 0.7588; C(10⁻²) ≤ 1.6347; C(10⁻¹) ≤ 3.5217.

**Proof.**
1. Λ = n(g_LR − g)/Δ ≤ n |g_LR − g| / Δ = 4πħ² n |a_LR − a| / (m Δ).
2. |a_LR − a| ≤ |a_LR| + |a| ≤ 2 a_max. So Λ ≤ 8πħ² n a_max / (m Δ).
3. Diluteness gives a_max ≤ (η/n)^{1/3}. So Λ ≤ 8πħ² η^{1/3} n^{2/3} / (m Δ).
4. By the definition of T_c(n), n^{2/3} = ζ(3/2)^{2/3} m k_B T_c / (2πħ²). Substitute: 8πħ²/(m) · ζ^{2/3} m k_B T_c /(2πħ²) = 4 ζ^{2/3} k_B T_c. ∎

Step 4 is checked as a rational identity with π, ħ, m, k_B T_c, ζ^{2/3}, η^{1/3} as free symbols on a 2⁶ grid (B5); NC5 shows that a wrong prefactor fails.

**Interpretation.** The mean-field energy per molecule in a dilute gas cannot exceed a fixed multiple of k_B T_c(n). Tunnelling resists chiral localisation with strength Δ. So interactions can only localise the chirality, or amplify a PV bias, if Δ is comparable to or below k_B T_c. In a trap the bound holds pointwise with the local density, so it holds with the peak density.

**Corollary 4a (necessary condition).** Λ ≥ 1 (spontaneous chirality, or any divergence of the amplification) requires
Δ ≤ Δ_max := C(η) k_B T_c(n).
Upper bounds on Δ_max/h (B6, rigorous):

| η \ T_c | 100 nK | 1 µK | 10 µK |
|---|---|---|---|
| 10⁻³ | 1.58 kHz | 15.8 kHz | 158 kHz |
| 10⁻² | 3.41 kHz | 34.1 kHz | 341 kHz |
| 10⁻¹ | 7.34 kHz | 73.4 kHz | 734 kHz |

(For reference, existing molecular BECs have T_c well below 1 µK and η ≪ 10⁻².)

**Corollary 4b (amplification ceiling for Λ < 1).** A = 1/(1 − Λ) ≤ 1/(1 − C(η) k_B T_c / Δ) whenever the right side is positive. Together with §4(d), the condensate chirality obeys
|z| ≤ |ε| / (Δ − C(η) k_B T_c).

---

## 6. Corollary 5 — application to the named species

**Input datum (external, not proved here).** The measured ground-state torsional splitting of HSOH is 64.5 MHz for K_a = 0 and 62.9 MHz for K_a = 3 (Winnewisser et al., Chem. Eur. J. 2003, and later work of the same group). We only use the weaker bound Δ_HSOH / h ≥ 60 MHz.

**Result (B7).** For any dilute condensate of HSOH with η ≤ 0.1 and T_c ≤ 10 µK:
Λ ≤ 0.01223 and A ≤ 1.0124.
So HSOH cannot show interaction-driven chiral symmetry breaking or significant mean-field amplification in any realistic BEC. Its internal ground state stays a tunnelling (parity) eigenstate with chirality |z| ≤ 1.0124 |ε|/Δ. This is a no-go result for HSOH as an *amplification* platform. It does not forbid an HSOH BEC; such a BEC still satisfies the card's literal statement.

**H₂S₂, H₂Se₂, H₂Te₂ (B9).** We use the computed splittings relayed by Quack, Stohner and Willeke (Annu. Rev. Phys. Chem. 59, 741 (2008)) and by the posing paper: Δ/h ≈ 6×10⁴ Hz (H₂S₂), 3×10⁴ Hz (H₂Se₂), 9×10² Hz (H₂Te₂). These are computed values. They are order-of-magnitude inputs only. Rigorous ratios Δ_max/Δ follow:

| species | η = 10⁻², T_c = 100 nK | η = 10⁻², T_c = 1 µK | η = 10⁻¹, T_c = 10 µK |
|---|---|---|---|
| HSOH | 5.7×10⁻⁵ | 5.7×10⁻⁴ | 0.0122 |
| H₂S₂ | 0.057 | 0.57 | 12.2 |
| H₂Se₂ | 0.11 | 1.1 | 24.5 |
| H₂Te₂ | 3.8 | 37.8 | 815 |

Λ ≥ 1 is possible only where Δ_max/Δ ≥ 1. At the realistic corner (first column), only H₂Te₂ qualifies. Heavier hydrogen isotopes (D₂Te₂, T₂Te₂) tunnel more slowly. They pass more easily. For D₂Te₂, Δ is computed to be below ε, so parity violation already dominates the single molecule. Note: D₂¹³⁰Te₂ is bosonic by Corollary 1a.

In the regime Δ ≪ k_B T and Δ ≪ all experimental rates, the L and R forms behave as two separate, long-lived species. In this regime the L and R forms behave as two separate, long-lived species. A condensate prepared from a racemic sample is a two-component (L + R) BEC. Its miscibility is set by g_LR² vs g² (standard two-component result). An enantiopure condensate needs an enantiomer-selective preparation step before cooling.

**Design rule (new, from T4).** A chiral tetraatomic BEC is useful for interaction-assisted PV amplification only if Δ/h ≲ C(η) k_B T_c / h — that is, tens of kHz or less for realistic condensates. This excludes HSOH by a factor > 80 and favours H₂Se₂ and H₂Te₂, the heavier members suggested by the card.

---

## 6b. Lemma 6 — stationary-chirality bound, and a check of the posing paper

**Lemma 6.** Let h = A σ_x + B σ_z with A ≠ 0. Every eigenstate and every Gibbs state ρ ∝ exp(−βh), β ∈ [0, ∞], satisfies |⟨σ_z⟩| ≤ |B| / √(A² + B²) ≤ |B| / |A|.

**Proof.** h = r n̂·σ with r = √(A² + B²) and n̂ = (A, 0, B)/r. The eigenstates have ⟨σ⟩ = ±n̂. The Gibbs state has ⟨σ⟩ = −tanh(βr) n̂. In both cases |⟨σ_z⟩| ≤ |n̂_z| = |B|/r. ∎ (B8a checks the eigenvector identity exactly at A = 3, B = 4.)

**Self-consistent version.** In the posing paper (arXiv:2606.08717, Eqs. 15–21) the mean-field single-molecule Hamiltonian is h = δ σ_x + ε_eff σ_z with ε_eff = ε + (Λ/2) z and z = |a_L|² − |a_R|² (we assume normalised amplitudes, which is needed for ε_eff to be in Hz). Any stationary state of the self-consistent problem, at any temperature, is an eigenstate or Gibbs state of h. Lemma 6 gives |z| ≤ (|ε| + |Λ||z|/2)/|δ|. If |Λ|/2 < |δ|:
**|z| ≤ |ε| / (|δ| − |Λ|/2).**
In the notation of §4 this is |z| ≤ |ε|/(Δ − ΛΔ) = |ε|/(Δ(1 − Λ)). So P3(d) extends from the ground state to every temperature.

**Application (B8b).** We use the parameters of the paper's own Table 2 (δ, ε) = (6×10⁷, 1.2×10⁻²) Hz for HSOH, (3×10⁴, 6) Hz for H₂Se₂, and (9×10², 90) Hz for H₂Te₂. At Λ = 200 Hz every stationary state has
|z| ≤ 2.0×10⁻¹⁰ (HSOH), 2.0×10⁻⁴ (H₂Se₂), 0.1125 (H₂Te₂).
The paper states that Λ = 200 Hz gives complete enantiomeric excess for all three molecules. No stationary state of its own coherent mean-field Hamiltonian can give that. The paper reaches its result with classical rate equations (Eqs. 25–28): K_LR = δ exp(ε_eff/k_BT), K_RL = δ exp(−ε_eff/k_BT). These treat L and R as energy eigenstates with a Boltzmann ratio. When δ ≫ ε_eff, L and R are not energy eigenstates. They are nearly equal superpositions of the two eigenstates. NC10 shows the difference: the classical L/R Boltzmann picture at T = 1 nK has a self-consistent solution with z ≥ 1/2 for every molecule, and this violates the quantum bound.

**Remark (dynamics).** For Λ = 0 the Bloch vector precesses about n̂. Its time average is (s·n̂) n̂, so the time-averaged chirality is at most |ε|/√(δ² + ε²). Coherent dynamics can give large *instantaneous* |z|, but it oscillates at frequency ~δ (60 MHz for HSOH). For small Λ/δ the same picture holds approximately (no self-trapping below Λ ~ δ). We did not prove a rigorous dynamical bound for Λ ≠ 0. That is open.

**Scope of the criticism.** A non-equilibrium mechanism that measures or decoheres the L/R basis faster than 1/δ could, in principle, behave classically. For HSOH that needs L/R-resolving decoherence faster than ~6×10⁷ s⁻¹. That is far above ultracold collision rates (Hz–kHz). The paper itself says decoherence "is not expected to play a relevant role".

---

## 7. Honest gaps

1. **No experiment.** The card is a construction problem. Nothing here realises a condensate. This is a Partial Result only.
2. **Model.** P3–T4 are mean-field, two-mode, contact-interaction statements. Dipolar and anisotropic interactions, inelastic and reactive losses, three-body loss, rotational and hyperfine structure beyond the ground doublet, and trap effects other than local density are not included. T4 bounds only the contact mean-field part of Λ. If the dipolar mean field distinguishes L from R, a separate bound is needed. That is open.
3. **Scattering lengths.** a and a_LR for these molecules are unknown. T4 is useful exactly because it does not need them, only η.
4. **Literature data.** The HSOH splitting, the computed H₂X₂ splittings, and PV energies are external inputs. B7 uses the measured HSOH splitting as a conservative lower bound (60 MHz). If that datum were 100 times smaller, B7 would fail (NC9). Isotopic abundances are representative values for normal terrestrial material. A given sample can differ. A5c covers only the quoted uncertainties. B8 uses the posing paper's own table. B9 uses computed H₂X₂ splittings, which may be off by large factors. We did not check the original computational papers.
5. **Lemma 2** assumes a closed-shell ¹A electronic ground state and a totally symmetric vibrational ground state. Both are standard for H₂X₂.
6. **Novelty.** T1, L2, P3 and Lemma 6 use textbook methods; we give them as exact, machine-checked statements for these species. T4, C5 and the quantitative check of the posing paper (§6b) are, to our knowledge, new as stated. The PC-4499 page lists no submissions (checked 2026-12-31). We did not find this bound in the posing paper, but a full literature search was not possible.
7. **Conventions in the posing paper.** The paper does not state whether δ and ε are full or half splittings, or how amplitudes are normalised. A factor-2 change in either does not change the conclusion of §6b. In the worst combination (δ halved and ε doubled) the bounds become ≤ 8×10⁻¹⁰ (HSOH), ≤ 8.1×10⁻⁴ (H₂Se₂) and ≤ 0.52 (H₂Te₂). All stay below complete enantiomeric excess.
