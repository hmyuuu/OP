# PC-1278 — Partial Result

**Card.** PC-1278 (`PC-001278`): Relativistic coupled-cluster calibration of vibrational parity-violating shifts in heavy-metal chiral complexes.

**Contributor.** Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

**Type.** Partial Result. This is **not** a Full Solution. No relativistic coupled-cluster (CC) number for any oxorhenium complex is computed here. The card asks for that number. It needs a 4-component or X2C CC code (for example DIRAC/ExaCorr) and large computers. Neither was available.

**What this work gives instead.**

1. An exact theory (Theorems 1–2, Corollary 3) of the 1-D vibrational PV shift on a Morse potential. Every quantity is a rational function of the Morse parameter λ.
2. A proof that the second-order perturbation formula printed by Darquié et al. (2010) is **exact**, with no higher-order correction, when the PV energy is quadratic in the Morse variable u = 1 − e^(−aq).
3. An exact overtone test: ν_PV(0→2) = 2 ν_PV(0→1) for that class. The deviation measures the cubic and quartic content (Corollary 3).
4. A CC-ready stencil (Theorem 4). The shift equals a weighted sum of 3 (or 5) single-point CC PV expectation values, with exact rational weights. Noise amplification and truncation error are given in closed form.
5. A proof (Theorem 5) that the published HF/DFT discrepancies for compounds 5, 10, 10b and 12, and for all four modes of complex 4 in Saleh et al. (2018), **cannot** come from a uniform scale error of E_PV of the size seen in the CCSD benchmark of Sunaga & Saue (2021). They must come from the **shape** (the geometry dependence) of E_PV(q). For compound 10 the minimum shape error is 0.891 Hz.
6. An exact factorial decomposition (Proposition 6) of the Saleh et al. (2018) data, and a precision budget (Corollary 7) for a future CC calculation. For compound 10 each CC single point must be accurate to 0.185 Hz. To separate B3LYP from PBE it must be accurate to 0.011 Hz.

`verify_all.py` checks every exact statement with `fractions.Fraction`. It uses rigorous rational interval brackets only for √ and ln. It has 38 checks and 12 negative controls.

---

## 0. Setting and conventions

The source protocol (Darquié et al. 2010, §V; Saleh et al. 2013, §8; Saleh et al. 2018, "Computational details") works as follows:

- Take one normal mode q with reduced mass μ.
- Compute the potential V(q) and the PV expectation value E_PV(q) at single-point geometries along q.
- Solve the 1-D vibrational problem (Numerov–Cooley).
- Get the shift from Saleh et al. (2013), eq. (1):

  h Δν_{m→n} = 2 ( ⟨n|E_PV(q_R)|n⟩ − ⟨m|E_PV(q_R)|m⟩ ).                (0.1)

The factor 2 comes from E_PV^S(q) = −E_PV^R(q), with the same V(q) for both enantiomers. Intermode coupling is neglected (Darquié et al. 2010, p. 10). Eq. (0.1) is first order in the PV operator. The second-order PV terms are of size |E_PV|²/(vibrational spacing). For |E_PV|/h ≲ 10³ Hz and a spacing of about 3×10¹³ Hz, that is about 10⁻⁸ Hz, which is negligible. This order-of-magnitude estimate is not used in any theorem.

**Morse model.** V(q) = D(1 − e^(−aq))². Set x = aq, y = e^(−x), u = 1 − y and

λ = √(2μD)/(aħ),  ω = a√(2D/μ),  ħ/(μω) = 1/(λa²).                  (0.2)

Then ħω = 2D/λ and ω_e x_e = ħω/(4λ). So λ = ω_e/(2ω_e x_e). If the harmonic frequency ω_e and the fundamental ν₁ = ω_e − 2ω_e x_e are given, then λ = ω_e/(ω_e − ν₁). The dimensionless normal coordinate is Q = q√(μω/ħ) = x√λ.

We write m = n + ½ and t = 1/λ. Bound states n exist for λ − n − ½ > 0.

---

## 1. Exact Morse moments

Use units ħ²/(2μ) = 1 and a = 1. Then H = −d²/dx² + λ²(1 − y)², and E_n = 2λm − m².

**Lemma 1 (hypervirial identity).** For an eigenstate ψ with energy E and a smooth f with the boundary terms vanishing:

2⟨f′(E − V)⟩ + ½⟨f‴⟩ − ⟨f V′⟩ = 0.

*Proof.* Use ψ″ = (V − E)ψ. Then

d/dx [ f ψ′² − f′ψψ′ + ½ f″ψ² + f(E − V)ψ² ] = 2f′(E − V)ψ² + ½ f‴ψ² − f V′ψ².

All the other terms cancel in pairs. Integrate over ℝ. For f = y^k the boundary terms vanish: ψ ~ e^(−sx) as x → +∞ with s = λ − m > 0, and ψ ~ exp(−λe^(−x)) as x → −∞. ∎

Take f = y^k, so f′ = −k y^k, f‴ = −k³ y^k and V′ = 2D(y − y²) with D = λ². Write Y_k = ⟨y^k⟩. This gives

2D(k+1) Y_{k+2} = 2D(2k+1) Y_{k+1} + (2k(E − D) + k³/2) Y_k,  with E − D = −(λ − m)².   (1.1)

At k = 0 this gives Y₂ = Y₁.

**Lemma 2 (Hellmann–Feynman).** ∂H/∂λ = 2λ(1 − y)² and ∂E_n/∂λ = 2m. So ⟨(1 − y)²⟩ = m/λ. With Y₂ = Y₁ this gives 1 − Y₁ = m/λ, that is, Y₁ = 1 − m t. ∎

**Theorem 1 (closed forms).** For every bound state n:

- ⟨u⟩_n = ⟨u²⟩_n = m t
- ⟨u³⟩_n = t²(12m² − 1)/8 − t³ m(4m² − 1)/8
- ⟨u⁴⟩_n = t²(12m² + 3)/8 − t³ m(4m² + 3)/8

Every ⟨u^k⟩_n is a polynomial in (m, t). Define the transition moments Δ_k^{(0→1)} = ⟨u^k⟩₁ − ⟨u^k⟩₀ and Δ_k^{(0→2)} = ⟨u^k⟩₂ − ⟨u^k⟩₀. Then:

| k | Δ_k^{(0→1)} | Δ_k^{(0→2)} |
|---|---|---|
| 1 | t | 2t |
| 2 | t | 2t |
| 3 | 3t² − (3/2)t³ | 9t² − (15/2)t³ |
| 4 | 3t² − 2t³ | 9t² − (17/2)t³ |

*Proof.* Divide (1.1) by 2D:

(k+1)Y_{k+2} = (2k+1)Y_{k+1} + (−k(1 − mt)² + k³t²/4) Y_k.

This is a recursion with polynomial coefficients in (m, t), starting from Y₀ = 1 and Y₁ = 1 − mt. Then ⟨u^k⟩ = Σ_j C(k,j)(−1)^j Y_j. The verifier does this expansion in exact bivariate-polynomial arithmetic (check A1).

*Independent cross-check (check A2).* The exact eigenfunctions are ψ_n ∝ z^s e^(−z/2) L_n^{(2s)}(z), with z = 2λy and s = λ − m. Then

⟨y^k⟩ = Σ_p S_p Γ(2s+k+p) / [ (2λ)^k Σ_p S_p Γ(2s+p) ],

where S_p are the coefficients of (L_n^{(2s)})². The Gamma ratios are rising factorials, so they are rational for rational λ. Both routes agree exactly for k ≤ 8, n = 0, 1, 2 and seven values of λ (from 23/6 to 1000). ∎

*Remark on novelty.* Hypervirial and Hellmann–Feynman relations for the Morse oscillator are classical. We do not claim the moment identities as new. The new content is their use for PV shifts in §§2–5.

---

## 2. Exactness of the second-order formula

Darquié et al. (2010), p. 10 (citing Schwerdtfeger et al., PRA 71, 012103 (2005)) print:

Δν_PV ≈ (ħ/(μω_e)) [ P^[2] − (1/(μω_e²)) P^[1] V^[3] ].                (2.1)

Here P^[n] and V^[n] are called "MacLaurin expansion coefficients" of E_PV(q) and V(q). I read this formula from the rendered PDF page, not from the text extraction.

**Theorem 2.** Let V be a Morse potential. Let E_PV(q) = c₀ + c₁u + c₂u² with u = 1 − e^(−aq). Then (0.1) gives exactly

h Δν_{0→1} = 2(c₁ + c₂)/λ.                                         (2.2)

Eq. (2.1) gives the same value **exactly** if P^[n] and V^[n] are read as n-th derivatives at q = 0 and the left side is read as an energy (hΔν). Under the strict Taylor-coefficient reading (P^[n] = P^{(n)}/n!) the formula is not exact: the bracket would need the factors 2 and 6, that is, 2P₂ − 6P₁V₃/(μω²).

*Proof.* (2.2) follows from (0.1) and Δ₁ = Δ₂ = t. At q = 0:

- P′ = c₁a
- P″ = a²(2c₂ − c₁)
- V‴ = −6Da³
- μω² = 2Da²

Then −P′V‴/(μω²) = 3a²c₁. So the bracket is a²(2c₁ + 2c₂). With ħ/(μω) = 1/(λa²) from (0.2), (2.1) equals 2(c₁ + c₂)/λ. Check B1 confirms this for 128 rational parameter sets. Check B2 confirms that the strict-coefficient reading differs. ∎

**Meaning.** In dimensionless Q, (2.2) is h Δν = 2[p₂ + (3/(2√λ)) p₁], where p_i are the Taylor coefficients of E_PV in Q. The usual expansion in powers of q would add corrections at the next order. These come from the q³ and q⁴ parts of E_PV, from V^[4], and from (V^[3])². For E_PV quadratic in u, all of these corrections cancel exactly. Cubic and quartic terms in u add c₃·2Δ₃ + c₄·2Δ₄ = O(λ⁻²) (check B3). For λ = 511/6, the extra terms are 8.22×10⁻⁴ c₃ and 8.21×10⁻⁴ c₄.

**Corollary 3 (overtone test).** For E_PV of degree ≤ 4 in u:

h Δν_{0→2} − 2 h Δν_{0→1} = 2(c₃ + c₄)(3t² − (9/2)t³).

So ν_PV(0→2) = 2ν_PV(0→1) exactly when c₃ = c₄ = 0 (checks B4, B5, B6). The Paris experiment plans a two-photon v = 0 → v = 2 transition (Darquié et al. 2010, list of requirements, §VI). So this ratio is a direct consistency test. It applies both to computed shifts and to a future measurement. The coefficient 2(3t² − 9t³/2) is about 8.2×10⁻⁴ at λ = 85.

---

## 3. CC-ready stencil

E ↦ ⟨1|E|1⟩ − ⟨0|E|0⟩ is a **linear functional** L of the PV curve. L annihilates constants. A CC calculation gives E_PV only at a few geometries. So the question is which weights to use.

**Theorem 4.** Let u₀, …, u_{N−1} be distinct nodes. Let ℓ_j(u) = Σ_k ℓ_{j,k} u^k be the Lagrange basis polynomials. Set w_j = Σ_k ℓ_{j,k} Δ_k^{(0→1)}. Then for every E_PV that is a polynomial of degree ≤ N − 1 in u:

h Δν_{0→1} = 2 Σ_j w_j E_PV(u_j).                                  (3.1)

The w_j are rational functions of λ and the nodes. If each single point carries an error |δE_j| ≤ ε_j, then |δ(hΔν)| ≤ 2 Σ_j |w_j| ε_j.

**Three-point stencil** u ∈ {−r, 0, r}, 0 < r < 1 (checks C1–C3, C5):

- w_± = (±1/(2r) + 1/(2r²))/λ
- w₀ = −1/(λr²)
- Σ|w_j| = 2/(λr²)

Truncation error per unit c₃ is Δ₃ − r²Δ₁. Per unit c₄ it is Δ₄ − r²Δ₂.

With λr² = 1 (which means Q ≈ ±1, one zero-point amplitude), Σ|w| = 2. Then |δ(hΔν)| ≤ 4ε. The nodes u = ±r map to geometries Q_± = −√λ ln(1 ∓ r). For λ = 511/6 and r = 1/9, the interval enclosures are Q₊ = 1.08697003 and Q₋ = −0.97232782 (check C6).

A **five-point** stencil u ∈ {0, ±r, ±2r} is exact up to degree 4 (check C4).

*Proof.* Lagrange interpolation is exact on polynomials of degree ≤ N − 1. Apply L term by term and use Theorem 1. The noise bound is the triangle inequality. For 0 < r < 1 all three 3-point weights except w₀ are positive, so Σ|w| = w₊ + w₋ − w₀ = 2/(λr²). ∎

Three points is the minimum for exactness on {1, u, u²}, because there are three independent conditions.

**Scope.** The rational weights hold for the Morse model. For a numerical potential, L must use that potential's Numerov states. The structure stays the same: a linear functional, a few nodes and an explicit noise bound. Only the Δ_k change.

---

## 4. HF/DFT discrepancies are shape errors, not scale errors

**Hypothesis H(ε).** Along the mode, a method M (HF or a functional) and CC are related by E_M(q) = s_M E_CC(q) + c_M with |s_M − 1| ≤ ε, and both use the same vibrational functional L.

**Theorem 5.**

(a) Under H(ε), Δν_M = s_M Δν_CC.

(b) Two methods A and B can both satisfy H(ε) against one CC curve only if Δν_A/Δν_B > 0 and

max(Δν_A/Δν_B, Δν_B/Δν_A) ≤ (1+ε)/(1−ε).

Equivalently, ε ≥ ε* = (R − 1)/(R + 1) with R = max(ratio, 1/ratio).

(c) Allow shape residuals: E_M = s_M E_CC + c_M + R_M with the same bounded s_M. Then the residuals satisfy

|L[R_A]| + |L[R_B]| ≥ S(ε) = min over x real and s₁, s₂ ∈ [1−ε, 1+ε] of |Δν_A − s₁x| + |Δν_B − s₂x|.

If |Δν_A| > |Δν_B| and they have the same sign, S(ε) = |Δν_A|(1−ε)/(1+ε) − |Δν_B| when this is positive.

*Proof.* (a) L is linear and L[1] = 0. (b) Eliminate Δν_CC. (c) Each term is the distance from Δν_M to the segment {s x}. On each half-line in x, that distance is a maximum of linear functions, so it is convex and piecewise linear. The minimum is therefore at a breakpoint x ∈ {Δν_A/(1±ε), Δν_B/(1±ε)} or at x = 0. On the relevant branch the sum decreases with slope −(1+ε) and then increases with slope (1−ε), so the minimum is at x = Δν_A/(1+ε). ∎

**Benchmark size of ε.** Take Table 1 of Sunaga & Saue (2021): 8 methods × 5 H₂X₂ molecules, compared with CCSD at equilibrium. The largest |E_M/E_CCSD − 1| is ε_bench = 497/2166 ≈ 0.2295 (BLYP, H₂S₂). Allowing for the 4-digit rounding of the printed energies, it is still < 0.2300 (checks D2, D2b). All 40 printed "err" percentages are consistent with the printed energies under interval arithmetic (check D1). These are equilibrium values for H₂X₂, not for Re complexes. **Using ε_bench for the oxorhenium complexes is an assumption.** The compound-10 conclusion holds for every ε < 0.879, so it does not depend on the exact value.

**Application** (Darquié et al. 2010, Table II; checks E1–E4):

| cmpd | ν (cm⁻¹) | HF (Hz) | DFT (Hz) | ε* | at ε_bench | S(ε_bench) (Hz) |
|---|---|---|---|---|---|---|
| 5 | 884 | −3.085 | −1.152 | 0.4562 | excluded | 0.7815 |
| 6 | 1019 | −2.077 | −2.386 | 0.0692 | consistent | 0 |
| **10** | **1012** | **−1.585** | **−0.102** | **1483/1687 = 0.8791** | **excluded** | **0.8914** |
| 10b | 1012 | −1.021 | −0.084 | 0.8480 | excluded | 0.5559 |
| 12 | 1027 | +0.157 | +0.069 | 0.3894 | excluded | 0.0294 |

For compound 10, a pure scale explanation would need one method to be wrong in E_PV magnitude by ≥ 87.9%. That is almost four times the worst benchmark deviation. So under H(ε_bench), the HF and DFT curves together carry at least 0.891 Hz of shape error.

Darquié et al. (2010) do not say explicitly that the HF and DFT columns share the same potential. Their §V protocol fixes the potential at the DFT level, so we read it that way. The Saleh et al. (2018) rows below have the same potential and normal mode **by construction**, so there the hypothesis on L holds exactly:

| mode (hFF = aFF = B3LYP) | HF vs B3LYP: ε* | PBE vs B3LYP: ε* |
|---|---|---|
| 4-c1 asym | none (sign flip) | 0.3607 |
| 4-c1 sym | 0.5223 | 0.7751 |
| 4-c2 asym | none (sign flip) | 0.3315 |
| 4-c2 sym | 0.6128 | 0.5525 |

Two of four modes change sign between HF and B3LYP. No positive scale can explain that, for any ε < 1. None of the 8 pairs is scale-consistent at ε_bench (checks E5, E6). **Consequence:** an equilibrium-geometry CC benchmark, such as Sunaga & Saue (2021), cannot calibrate these shifts. A CC calibration must evaluate E_PV **along the mode**, which is exactly what Theorem 4 sets up.

---

## 5. Factorial decomposition and precision budget

**Proposition 6** (Saleh et al. 2018, Table 2; checks F0–F4). The rows (hFF, aFF, PV) telescope exactly:

total(HF,HF,HF − B3LYP,B3LYP,B3LYP) = [PV-method effect] + [aFF effect] + [hFF effect]

| mode | PV B3LYP→HF | PV B3LYP→PBE | aFF B3LYP→HF | hFF B3LYP→HF | total |
|---|---|---|---|---|---|
| 4-c1 asym | −0.906 | +0.088 | −0.005 | +0.622 | −0.289 |
| 4-c1 sym | +0.328 | −0.131 | −0.426 | +0.292 | +0.194 |
| 4-c2 asym | +0.955 | −0.118 | +0.003 | −0.620 | +0.338 |
| 4-c2 sym | −0.538 | +0.121 | +0.526 | +0.126 | +0.114 |

The effect of the PV method alone, at a fixed B3LYP vibration, is 0.328–0.955 Hz. This is larger than every B3LYP→PBE PV-method effect (≤ 0.131 Hz). The anharmonic lever 3/(2√λ) from Theorem 2, with λ = harm/(harm − fund), is 0.0955 (4-c1 asym), 0.1625 (4-c1 sym), 0.0956 (4-c2 asym) and 0.1557 (4-c2 sym). The decomposition is exact arithmetic on published numbers. The order of the three steps is a choice. A different order gives different partial effects with the same total.

**Corollary 7 (precision budget).** Use the 3-point stencil with λr² = 1, so |δ(hΔν)| ≤ 4ε for independent point errors ≤ ε (in Hz, E/h). Then:

- To decide whether CC lies nearer HF or DFT for compound 10 (half-gap 0.7415 Hz), we need ε < 1483/8000 = **0.185 Hz** per CC single point (check G1).
- To resolve the smallest B3LYP/PBE PV-method gap in Table 2 of Saleh et al. 2018 (0.088 Hz; half-gap 0.044 Hz), we need ε < **0.011 Hz** (check G2).

These are **differential** accuracies between neighbouring geometries. A smooth error that is common to all points cancels, because L[1] = 0. The tight convergence of the CC amplitude and Λ equations is the relevant numerical requirement, more than the absolute basis-set error.

---

## 6. Protocol for the open CC step

1. Fix the mode and the potential, for example B3LYP as in the source protocol. Get λ from harm/(harm − fund), or use Numerov states directly.
2. Choose nodes u = 0, ±r with λr² ≈ 1. Add ±2r if the 0→2 test (Corollary 3) or quartic control is needed. Convert to geometries with Q = −√λ ln(1 − u).
3. At each node, compute the analytic E_PV expectation value with relativistic CCSD (Sunaga & Saue 2021 use ExaCorr). Do the same with HF, B3LYP and PBE **at the same geometries**.
4. Compute Δν = 2Σ w_j E_j/h for every method. The differences between methods are then L[E_M − E_CC]. This is the calibration the card asks for, separated cleanly from vibrational effects.
5. Report the noise bound 2Σ|w_j|ε_j, the stencil truncation estimate (3-point vs 5-point) and the 0→2/0→1 ratio.

---

## 7. Open gaps (honest list)

- **G1 (main).** No CC value of Δν for compound 10 or any other complex is computed. The card stays open.
- **G2.** The rational weights assume a Morse potential. Real potentials need numerical L. The error of the Morse model is not bounded here.
- **G3.** Theorem 5 is conditional on H(ε). ε_bench comes from H₂X₂ at equilibrium, not from Re complexes. The compound-10 conclusion needs only ε < 0.879.
- **G4.** Darquié et al. (2010) do not say explicitly whether the HF and DFT columns share one potential. The Saleh et al. (2018) analysis does not need this assumption.
- **G5.** Intermode coupling, QED corrections (≤ 2.38% for H₂Po₂ in Sunaga & Saue), Breit interaction and triples are not treated.
- **G6.** The truncation error of the stencil is exact only for degree ≤ 4 in u. Higher terms are not bounded.

---

## 8. Sources (each checked directly in the primary text)

1. B. Darquié et al., "Progress toward the first observation of parity violation in chiral molecules by high-resolution laser spectroscopy", *Chirality* **22**, 870–884 (2010), doi:10.1002/chir.20911. Read in arXiv:1007.3352v1 (PDF, pp. 9–11 and 18–19; Table II; eq. on p. 10 read from the rendered page). Metadata checked on Crossref.
2. A. Sunaga, T. Saue, "Towards highly accurate calculations of parity violation in chiral molecules: relativistic coupled-cluster theory including QED-effects", *Mol. Phys.* **119**, e1974592 (2021), doi:10.1080/00268976.2021.1974592. Table 1 read from the arXiv:2107.00682 TeX source. Volume and article number checked on Crossref.
3. N. Saleh et al., "A chiral rhenium complex with predicted high parity violation effects…", *Phys. Chem. Chem. Phys.* **15**, 10952 (2013), doi:10.1039/C3CP50199J. Read in arXiv:1507.08900v1: eq. (1), Table 1, §8.
4. N. Saleh et al., "An oxorhenium complex bearing a chiral cyclohexane-1-olato-2-thiolato ligand…", *Chirality* **30**, 147–156 (2018), doi:10.1002/chir.22785. Read in arXiv:1803.02770v1: Table 2, "Computational details".
5. Cited, not used for numbers: F. De Montigny et al., *PCCP* **12**, 8792 (2010), doi:10.1039/b925050f. Darquié et al. cite it as ref. 64; the full text was not read.

All numbers come from the arXiv versions. The journal versions may differ in typesetting. The values on the card (−1.585 Hz, −0.102 Hz, 1012 cm⁻¹) match Darquié et al. Table II, compound 10.
