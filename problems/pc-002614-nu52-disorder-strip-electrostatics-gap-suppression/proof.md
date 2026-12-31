# PC-2614 (PC-002614) — Partial Result

**Remote-charge disorder and the ν = 5/2 activation gap: a fractional-charge strip law, exact landscape statistics, and a closed chain from donor disorder to the tunneling part of Γ**

Contributor: Huai-Ming Yu (Independent researcher, https://github.com/hmyuuu), sole contributor.

**Status: Partial Result. This is not a full solution.** Section 7 lists the open gaps. The largest gap is this: in the one sample where all inputs are known, most of Γ (0.60 K of 0.68 K) comes from the reduction of the saddle-point gap Δ_s below the clean gap Δ_h. This work does not derive that reduction.

---

## 0. The problem and what is claimed

The card defines the activation gap by R_xx(T) ∝ exp[−Δ_meas/(2k_BT)]. It writes Δ_meas = Δ_A − Γ. It asks how microscopic disorder sets Γ. Δ_A is the clean pair-creation gap. In d'Ambrumenil, Halperin and Morf (DHM, PRL 106, 126804 (2011)) this gap is called Δ_h. We use Δ_h below.

DHM give a transport model for smooth disorder. Each saddle point of the effective potential is a resistor. Quasiparticles (charge qe) cross it thermally or by tunneling. Two energies set the measured gap Δ_i:

* the saddle-point gap Δ_s, which is smaller than Δ_h;
* the saddle half-width a, in units of the quasiparticle length ℓ_q = ℓ_0/√q, through λ ≡ a/ℓ_q.

DHM give Δ_i = Δ_s·F(λ), with F a model function. They extract λ and Δ_s from Arrhenius data. They do not connect λ to the donor disorder in a quantitative way. They say only that the strip width is "fixed by the condition eδφ = Δ_s/q".

**This work adds the following.**

1. **Lemma 1 (exact).** For a fractional quantum Hall liquid we solve the incompressible-strip electrostatics exactly. This is the Chklovskii–Shklovskii–Glazman (CSG) problem with charge e* = qe. The half-width is a² = 4ε₀ε_rΔ/(π e e* g). Here g is the gradient of the screened reference density. In Coulomb units this becomes **λ² = δ_s/(π² g ℓ₀³)**, with δ_s = Δ_s/(e²/4πε₀ε_rℓ₀). The charge q and ε_r drop out.
2. **Lemma 2 (exact).** We give the statistics of g for a Poisson remote-donor landscape: ⟨|∇n|²⟩ = 3N/(16πd⁴). We also give the second-derivative moment, the background-impurity term, and the length weighting along contours (factor Γ(5/4)/Γ(3/2) = 1.0228).
3. **Proposition 3 (numerical).** We re-implement the DHM map λ ↦ (Δ_i/Δ_s, Δ_i/T_i) independently. It reproduces the published DHM values to the quoted digits.
4. **Theorem 4.** Lemmas 1–3 combine into a closed chain from (N_eff, d, n, ν, Δ_s) to Δ_meas and Γ. The chain has no adjustable parameter except Δ_s.
5. **Tests on published data.**
   * Lemma 1 predicts a parameter-free relation between the 5/2 and 7/2 extractions in one sample. The data satisfy it: R = 1.001, with rounding interval [0.877, 1.137].
   * The chain gives an effective uncorrelated charge density N_eff ≈ 2.1×10⁹ cm⁻² for that sample. This is 1.3 % of n.
   * **Negative finding:** the same strip law does **not** fit the lowest-Landau-level hierarchy data. The spread in inferred g is a factor 2.57.
   * **Negative finding:** naive pair attraction cannot explain Δ_s.

`verify_all.py` checks every formula and number below (Section 8).

---

## 1. Setting and assumptions

Units are SI unless marked "Gaussian". ν = nh/(eB), so ℓ₀² = ħ/(eB) = ν/(2πn) (check C0.3). E_C = e²/(4πε₀ε_rℓ₀). For ν = 5/2 and 7/2, q = 1/4 and ℓ_q = 2ℓ₀, as used by DHM.

* **A1 (reference density).** Without the quantum Hall gap, the 2DEG screens the remote charges perfectly at the wavevectors that matter, q ≲ 1/d. The screened density is n₀(r) = n̄ + δn(r). We neglect corrections of order 1/(q_TF d).
* **A2 (incompressible region).** Where the system is incompressible, the electron density is pinned. A strip lies between a quasiparticle-rich compressible region and a quasihole-rich compressible region. Both compressible regions are equipotentials for the electrochemical potential. At one edge, making a quasiparticle costs nothing. At the other edge, making a quasihole costs nothing. So e*·[φ] = Δ, where [φ] is the electrostatic jump across the strip.
* **A3 (local linearity).** Across the strip, δn is linear: δn ≈ g·x. Section 6 measures the size of this approximation.
* **A4 (geometry).** The 2DEG is a zero-thickness sheet in a uniform dielectric ε_r. There is no gate.
* **A5 (statistics).** The remote charges form a Poisson set of 2D density N_eff at distance d. With A1, δn is close to a stationary isotropic Gaussian field.
* **A6 (identification).** The DHM saddle half-width equals the strip half-width. Both are defined as the distance over which the quasiparticle potential changes by Δ_s/2 from the centre. DHM use √(U_xU_y) = Δ_s/(2a²), so W changes by Δ_s/2 at distance a when U_x = U_y. Any O(1) factor κ here would multiply λ² by κ².
* **A7 (DHM model).** We take the DHM transport model as given.

---

## 2. Lemma 1 — strip law for fractional charge (exact under A1–A4)

**Lemma 1.** Assume A1–A4. Let the uncompensated charge in the strip |x| < a be σ = e g x. Let the field vanish in the compressible regions |x| > a. Let the charge density stay bounded at x = ±a. Then:

1. The solution is unique. Its Cauchy transform is F(z) ≡ ∫σ(x′)/(z − x′)dx′ = −iπ e g (z − √(z² − a²)). The branch cut lies on [−a, a], and √(z² − a²) ~ z at infinity.
2. The charge density in the compressible regions is σ(x) = e g (x − sgn(x)√(x² − a²)). It is continuous at x = ±a.
3. Inside the strip, the field is E_x = −(2πeg/ε)√(a² − x²) (Gaussian). The potential jump is [φ] = π² e g a²/ε (Gaussian), which is [φ] = π e g a²/(4ε₀ε_r) in SI.
4. With A2 (e*[φ] = Δ, e* = qe):

  **a² = 4ε₀ε_rΔ / (π e e* g),  and  λ² ≡ (a/ℓ_q)² = δ_s/(π² g ℓ₀³),  δ_s ≡ Δ/E_C.**

*Proof.* Take a sheet in a uniform dielectric. The boundary value of F is F(x + i0) = P∫σ(x′)/(x − x′)dx′ − iπσ(x). The in-plane field is E_x = (2/ε)Re F(x + i0) (Gaussian). So we need a function F that is analytic in the upper half-plane and satisfies:

* Re F = 0 on |x| > a;
* Im F = −πegx on |x| < a;
* F → 0 at infinity.

The given F meets each condition:

* For |x| > a, √(x² − a²) is real, so F is purely imaginary.
* For |x| < a, √(x² − a²) = i√(a² − x²), so F = −iπegx − πeg√(a² − x²).
* At infinity, F ~ −iπega²/(2z) → 0.

For uniqueness, let D be the difference of two solutions. We assume finite electrostatic energy, so D = O(|z ∓ a|^{−1/2}) near the edges. D satisfies:

* Re D = 0 on |x| > a;
* Im D = 0 on |x| < a;
* D = O(1/z) at infinity.

Put H(z) = D(z)√(z² − a²). Then Re H = 0 on the whole real axis. By Schwarz reflection, iH extends to an entire function. It is bounded near ±a and O(1) at infinity, so it is a real constant. Hence D = iC(z² − a²)^{−1/2}, with C real. This term gives the charge density −C/(π√(x² − a²)) for |x| > a, which diverges at the edges. So a bounded edge density forces C = 0.

Item 2 is −Im F(x + i0)/π for |x| > a. At x = ±a it gives ±ega, which equals the strip charge at the edge.

For item 3: [φ] = −∫E_x dx = (2πeg/ε)(πa²/2). For SI, replace ε by 4πε₀ε_r.

For item 4: solve e*[φ] = Δ for a². Then put in ℓ_q² = ℓ₀²/q and E_C = e²/(4πε₀ε_rℓ₀). ∎

*Remarks.*

* For q = 1 and Δ = ħω_c, item 4 gives full width (2a)² = 4εħω_c/(π²e²g) (Gaussian). This is the integer-case strip problem of Chklovskii, Shklovskii and Glazman, PRB 46, 4026 (1992). We derived the formula ourselves above. We do not rely on a quoted CSG equation.
* The content that is new here is item 4 for fractional charge. Its dimensionless form shows that q and ε_r cancel in λ.

*Verification:* L1.1 compares the closed form F(z) with numerical Cauchy integrals of the full charge distribution at 6 complex points. The error is 1.6×10⁻¹⁵. L1.2–L1.6 check the boundary values, edge continuity, the π² prefactor, the SI form, and the dimensionless identity.

---

## 3. Lemma 2 — statistics of the remote-charge landscape (exact under A1, A5)

**Lemma 2.** Take Poisson point charges of 2D density N at distance d, screened as in A1. Then δn(k) = −δN(k)e^{−kd}, and

* ⟨δn²⟩ = N/(8πd²);
* ⟨|∇n|²⟩ = 3N/(16πd⁴);
* ⟨(∇²n)²⟩ = 15N/(16πd⁶).

Now take background charges of 3D density N_B, spread uniformly over |z| > z_c on both sides of the sheet. They add ⟨|∇n|²⟩_B = N_B/(8πz_c³).

*Proof.* Each moment has the form (N/2π)∫₀^∞ k^{2m+1}e^{−2kd}dk = (N/2π)(2m+1)!/(2d)^{2m+2}. Put in m = 0, 1, 2. For the background charges, integrate 3N_B dz/(16πz⁴) over |z| > z_c. ∎ (Checks L2.1–L2.5, exact in rational arithmetic, with an independent quadrature.)

**Lemma 2′ (length weighting).** Take a stationary isotropic Gaussian field n. Along a level set {n = c}, the length-weighted density of |∇n| is r·p(r)/E|∇n|. Here p is the Rayleigh density with E r² = g_rms². So the length-weighted mean of a ∝ g^{−1/2} equals a(g_rms)·Γ(5/4)/Γ(3/2) = 1.0228·a(g_rms).

*Proof.* The coarea (Kac–Rice) formula gives the expected level-set length per unit area with |∇n| ∈ S as E[|∇n|·1_S·δ(n − c)]. For a stationary field, E[n∂_i n] = ½∂_i E[n²] = 0, so n(r) and ∇n(r) are independent Gaussians. So the expectation factorises into p_n(c)·E[|∇n|·1_S]. The Rayleigh moments are E r^k = g_rms^k Γ(1 + k/2). ∎ (Check L2.6.)

This result has a practical use. Whether g is taken as the rms value or the contour-weighted value changes a by only 2 %. So that choice is not a significant source of ambiguity. We use g = g_rms = √(3N_eff/16π)/d².

---

## 4. Proposition 3 — the DHM saddle-network map (independent re-implementation)

DHM define the model as follows. Each saddle has height E_s, uniform on [0, Δ_s]. Its conductance is σ(E_s) = (qe)²/h·(1/kT)∫₀^{Δ_s}dE 𝒯(E − E_s)e^{−E/kT}. The transmission is 𝒯(ε) = [1 + exp(−πε/(ℓ_q²√(U_xU_y)))]⁻¹, with √(U_xU_y) = Δ_s/(2a²). So the exponent is −2πλ²ε/Δ_s. Dykhne's theorem gives ln σ_net = ⟨ln σ(E_s)⟩ + ln 2.

Δ_i is twice the largest slope of −ln σ_net against 1/T. T_i is the temperature where that slope is largest.

We compute d⟨ln σ⟩/dβ in closed form as ⟨1/β − M₁/M₀⟩, where M_k = ∫E^k𝒯e^{−βE}. We use composite Gauss–Legendre quadrature and golden-section search for the maximum.

**Proposition 3 (numerical, two resolutions agree to 3×10⁻⁸).**

| a/ℓ_q | Δ_i/Δ_s | Δ_i/T_i | DHM published |
|---|---|---|---|
| 0.84 | 0.2553 | 1.005 | 0.25 (=0.035/0.14), 1.0 (ν=7/2) |
| 1.7 | 0.8001 | 5.451 | 0.80 (=0.32/0.40), 5.4 (ν=5/2) |
| 6 | 0.9928 | — | → 1 (no tunneling) |

* Both quantities increase strictly with λ on the grid 0.8–3 (M3.4).
* At λ = 1.7, T_u/T_d = 2.22. Also β_i/(0.6β_u + 0.4β_d) = 1.004. DHM state "1/T_i ≈ 0.6/T_u + 0.4/T_d" (M3.5).

Three mutations each break the reproduction: dropping the factor 2 in α, removing tunneling, and using an arithmetic mean instead of Dykhne's log-mean (N6–N8). So the reproduction depends on the model as specified.

*Status.* This is high-precision numerics with a convergence check. It is not an interval certificate.

---

## 5. Theorem 4 — the chain from disorder to Γ (tunneling part)

**Theorem 4.** Assume A1–A7. Let Δ_s be the saddle-point gap of a state with charge q in a sample with remote-charge parameters (N_eff, d). Then the activation gap is Δ_meas = Δ_s·F(λ), with

  **λ² = 4 δ_s d² / (√3 π^{3/2} ℓ₀³ √N_eff),  δ_s = Δ_s/E_C,  ℓ₀² = ν/(2πn),**

and Γ ≡ Δ_h − Δ_meas = (Δ_h − Δ_s) + Δ_s[1 − F(λ)].

*Proof.* Put g = √(3N_eff/16π)/d² (Lemma 2) into λ² = δ_s/(π²gℓ₀³) (Lemma 1). Then use Δ_i = Δ_sF(λ) (A7). ∎

**Consequences.** Each one is conditional on A1–A7.

* (i) Remote disorder enters only through λ ∝ d·N_eff^{−1/4}·δ_s^{1/2}/ℓ₀^{3/2}. A scattering rate in the Born approximation is linear in N_eff. The tunneling part of Γ depends on N_eff^{−1/4} instead. So for a fixed sample family, a factor 16 in remote-charge density changes λ by a factor 2 only. This gives one quantitative mechanism for the card's observation that Δ_meas tracks mobility and quantum lifetime only weakly or indirectly.
* (ii) Mobility in modern samples is set mainly by background impurities. Lemma 2 shows that background impurities also add to g, through N_B/(8πz_c³). So mobility and Δ_meas are coupled through a quantity that is not mobility itself. This matches the card's word "indirectly". We have not shown it quantitatively.
* (iii) Correlations among donors reduce N_eff. Examples are excess electrons in doping wells (Sammon, Chen, Shklovskii, PRM 2, 104001) and screening by neutral shallow donors (Gamez & Muraki, PRB 88, 075308). Lower N_eff raises λ and raises Δ_meas towards Δ_s.

---

## 6. Tests on published data

DHM analysed one sample from Dean's thesis: n = 1.6×10¹¹ cm⁻², d = 160 nm, well width 40 nm. Their table gives:

| ν | Δ_i/T_i | Δ_i (K) | Δ_s (K) | Δ_h (K) | a/ℓ_q |
|---|---|---|---|---|---|
| 5/2 | 5.4 | 0.32 | 0.40 | 1.0 | 1.7 |
| 7/2 | 1.0 | 0.035 | 0.14 | 0.85 | 0.84 |

Rounding intervals are ± half a unit in the last digit.

**T1. Parameter-free 5/2 ↔ 7/2 relation.** In one sample, both states see the same landscape g and have the same q. So Lemma 1 predicts

  R ≡ (λ_{7/2}² ν_{7/2} Δ_{s,5/2}) / (λ_{5/2}² ν_{5/2} Δ_{s,7/2}) = 1.

* With DHM's rounded λ and Δ_s, R = 0.977. The exact rational interval is [0.868, 1.102] (T4.1).
* We also recompute λ and Δ_s from the measured (Δ_i, Δ_i/T_i) through our own map. Then R = 1.001, with interval [0.877, 1.137] (T4.2).
* Two mutations make the test fail: dropping the ν-dependence of ℓ₀ (N9), and inverting it (N10).

**This is a consistency check on one pair of states. It is not a confirmation.** The rounding interval is about ±13 % wide.

**T2. Inferred remote-charge density.** Invert Theorem 4:

* ν = 5/2: g = 4.35×10¹⁹ m⁻³, so N_eff = 2.08×10⁹ cm⁻².
* ν = 7/2: N_eff = 2.18×10⁹ cm⁻².

The two values agree to 5 %. This is T1 written another way, not an independent test (T4.3). N_eff/n = 0.013 (T4.4). So the smooth landscape in this sample matches only about 1 % of the electron density in uncorrelated charges. This is a quantitative measure of the donor correlation that A5 leaves open.

**T3. Counterfactual.** Suppose the same sample had uncorrelated charges with N = n. Then λ = 0.57 and F = 0.08 (T4.5). This is below the DHM validity range λ ≳ 0.7. So activated 5/2 transport would essentially disappear. This agrees qualitatively with Gamez & Muraki. They report that the 5/2 state appears only after the ionized remote-impurity potential is screened.

**T4. Γ split for the 5/2 state (T4.7).** Γ = Δ_h − Δ_i = 0.68 K. Of this, Δ_s(1 − F) = 0.08 K comes from tunneling, and Theorem 4 gives this part. The remaining Δ_h − Δ_s = 0.60 K is **not** derived here.

**T5. Size of the linear-gradient approximation (T4.8).** Lemma 2 gives the typical relative curvature over the strip as a·√⟨(∇²n)²⟩/√⟨|∇n|²⟩ = a√5/d. For the 5/2 strip (a = 53.6 nm) this is 0.75. A3 is therefore only marginal in this sample. Corrections of relative order (a√5/d)² cannot be excluded.

**T6. Negative finding — lowest-LL hierarchy (T4.6).** DHM's Fig. 3 table (Du et al., sample A, d = 80 nm) gives:

| ν | Δ_s (K) | a (nm) |
|---|---|---|
| 1/3 | 7.8 | 30 |
| 2/5 | 3.4 | 35 |
| 3/7 | 2.4 | 36 |
| 4/9 | 1.3 | 34 |
| 5/11 | 0.8 | 22 |

Lemma 1 with one g predicts a² ∝ Δ_s/q. The g values inferred from each state instead range from 7.9×10²⁰ to 2.0×10²¹ m⁻³, a factor 2.57. **The strip law, used with the single-electron discontinuity Δ_s/q, does not describe the hierarchy data.** Possible causes are:

* internal structure of the incompressible strips of hierarchy states, which have p composite-fermion levels;
* the DHM extraction errors at small Δ_i/Δ_s that DHM themselves note (for 5/11);
* failure of A3.

We do not resolve this.

**T7. Negative finding — pair attraction (T4.9).** A simple guess is Δ_s ≈ Δ_h − (e/4)²/(4πε₀ε_r·2a). At 5/2 this gives 0.25 K, against the extracted 0.40 K. At 7/2 the attraction term is 1.29 K, which is larger than Δ_h = 0.85 K. So point-charge attraction does not explain the size of Δ_h − Δ_s.

---

## 7. Open gaps (stated plainly)

1. **Δ_s/Δ_h is not derived.** In the test sample it is the largest part of Γ. DHM suggest two causes: finite separation of the pair across a saddle, and screening by nearby metallic puddles. T7 rules out the simplest point-charge version of the first. A many-body calculation of the gap next to compressible regions is still needed.
2. **Short-range channels are not modelled.** These are alloy disorder, interface roughness, and background impurities within about ℓ_q of the well. Kleinbaum et al. (PRB 102, 035140) find Γ = Γ^res + Γ^alloy(x), linear in x, with Γ^res ≫ Γ^alloy in their range. This is consistent with putting the smooth channel first. But it leaves Γ^alloy open.
3. **A3 is marginal** in the one sample analysed (T5). **A6** fixes an O(1) factor by matching definitions; it is not derived. **A5** (Gaussian, Poisson) hides all donor correlation in one number, N_eff. We do not compute N_eff from a growth recipe.
4. **The hierarchy-state data are not explained** (T6). So the 5/2 ↔ 7/2 agreement (T1) may be partly coincidental.
5. The DHM map is only computed numerically (with a convergence check). It is not interval-certified.
6. The only data used are DHM's extractions, rounded to two digits. No raw Arrhenius data were refitted.

---

## 8. Reproducibility

Run `OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py`. The script uses the standard library only and makes no network calls.

* It runs 30 positive checks. Exact checks use `fractions.Fraction`. Quadrature checks are run at two resolutions.
* It runs 12 negative-control mutations, N1–N12, and each one must be rejected.
* It exits with status 0 only if all checks pass and all mutations are rejected.

Two runs gave byte-identical stdout. `verification_output.txt` holds that stdout. README.md gives its SHA-256.

## 9. Sources (each checked online: arXiv source text or Crossref metadata; constants from NIST)

* Problem card: https://openrsi.foundation/openrsi-physics/commons/p/PC-002614/ (fetched 2026-12-31). The GitHub issue search for PC-2614 / PC-02614 / PC-002614 in OpenRSI-Foundation/physics-commons found no solution issue for this card.
* K. K. W. Ma, M. R. Peterson, V. W. Scarola, K. Yang, arXiv:2208.07908, Encyclopedia of Condensed Matter Physics, 2nd ed. (2023), doi:10.1016/B978-0-323-90800-9.00135-9. Card source; it is also the source for the e/4 charge of the candidate states.
* G. Gamez, K. Muraki, PRB 88, 075308 (2013), arXiv:1101.5856. Card source.
* N. d'Ambrumenil, B. I. Halperin, R. H. Morf, PRL 106, 126804 (2011), arXiv:1008.0969v3. Model, table values, Fig. 3 table (taken from the figure's embedded text).
* D. B. Chklovskii, B. I. Shklovskii, L. I. Glazman, PRB 46, 4026 (1992). Integer-case strip problem (metadata from Crossref).
* C. R. Dean et al., PRL 100, 146803 (2008), arXiv:0801.3312. ε = 12.9 for GaAs.
* N. Samkharadze et al., PRB 84, 121305 (2011), arXiv:1108.3142.
* E. Kleinbaum et al., PRB 102, 035140 (2020), arXiv:2009.01873.
* N. Deng et al., PRL 112, 116804 (2014), arXiv:1402.2989.
* Q. Qian et al., PRB 96, 035309 (2017), arXiv:1704.06213.
* Y. J. Chung et al., Nature Materials 20, 632 (2021), arXiv:2010.02283. Δ_{5/2} ≈ 820 mK.
* M. Sammon, T. Chen, B. I. Shklovskii, PRM 2, 104001 (2018), arXiv:1807.04827. M. Sammon, M. A. Zudov, B. I. Shklovskii, PRM 2, 064604 (2018), arXiv:1804.06936.
* R. R. Du et al., PRL 70, 2944 (1993). Sample A (metadata from Crossref; data only as quoted by DHM).
* CODATA values from physics.nist.gov: e = 1.602176634×10⁻¹⁹ C, h = 6.62607015×10⁻³⁴ J s, k_B = 1.380649×10⁻²³ J/K (all exact), ε₀ = 8.8541878188(14)×10⁻¹² F/m.
