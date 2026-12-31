# Revision 2 — PC-4013 (PC-004013) · Issue #15841

**Sole contributor:** Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

Reply to reviewer comments `pc-intake:revision-1` (three points). Nothing was posted online.

---

## 0. Primary sources checked online (2026-12-31)

**arXiv:2605.22318** (abs page and arXiv HTML of v1, v2, v3). Versions: v1 21 May 2026, v2 28 May 2026, v3 8 Sep 2026 (current).
* v3, main text: "… whereas the 4f⁶6s² ⁷F₀ → 4f⁶6s² ⁵D₀ transition is free from NSI-PV contributions to first order." v2 has the same sentence without "to first order".
* v2 and v3, Methods Sec. ".3" ("Nuclear-spin-dependent PV-interaction constant"), Eq. (29): κ = κ_A + κ_ax + κ_hfs, where "κ_hfs originates from the combined action of the spin-independent weak interaction and the hyperfine interaction". Eq. (35): κ_hfs = −(1/3) Q_W αμ/(m_p r₀ A^{1/3}) ≈ 2.5×10⁻⁴ A^{2/3} μ.
* v3 only: "The constant κ_hfs incorporates the contribution of high-energy single-particle electron excitations …". Then Eqs. (36)–(55) estimate the hyperfine mixing with ⁷F₁ (in ⁷F₀) and ⁵D₁ (in ⁵D₀): C = −1.02×10⁻⁴ μ (Eq. 46), ⟨⁷F₀|d_PV,z|⁵D₁⟩ = 9.30×10⁻¹³(−Q_W/N) i e a₀ (Eq. 52), and "effective δκ_hfs ≈ 0.004", with κ ≈ 0.08.
* Equation numbers (2), (3), (4), (21), (27), (29), (35) are the same in v2 and v3.
* **Important for Point 2:** v3 already contains the long-range ⁷F₁ and ⁵D₁ branches. So these branches are new only relative to v2, not relative to v3. The revision says this plainly and lists what is new relative to both versions.

**Lucas, Warrington, Stacey, Thompson, PRA 58, 3457 (1998)**, "Search for parity nonconserving optical rotation in atomic samarium" (abstract on the APS page; same text via OpenAlex). Verbatim:
* "The values of R are not significantly greater than those already reported for the heavy elements bismuth, lead, and thallium, and we conclude that the samarium transitions do not offer the prospect of a critical test of electroweak theory."
* "Upper limits on the matrix elements of H_PNC between the upper levels of the transitions and their close-lying opposite-parity neighbors are derived from the results."
* The five R values match our input table exactly.

---

## 1. Exact edits per file

### `verify_all.py`
* **Inputs:** new block `D["v3_*"]` with the printed v3 numbers. They are |C| = 1.02×10⁻⁴|μ| (bracket [1.015, 1.025]×10⁻⁴), 9.30×10⁻¹³, (−Q_W/N) = 0.93, δκ_hfs = 0.004 and κ = 0.08.
* **Section G (Point 1):**
  * The Cs value is now converted to a reduced amplitude: `k_cs_red = sqrt(6) × 0.8977e-11/78`. The factor uses the exact 3j symbol `threej(1,2,1,-1,0,1)`.
  * Each line now prints the bound and the threshold in units of the reduced Cs factor.
  * **G2** is rewritten: the threshold is > 7.4×10⁻¹³, and the ratio to the reduced Cs factor is in [2.5, 2.7]. The old test was "> 6× the component".
  * **New G3:** (½ 1 ½; −½ 0 ½)² = 1/6 exactly, and the reduced Cs factor is 2.82×10⁻¹³.
* **Section C (Point 3):**
  * New helper `linear_pump_oriented_rho_e()`.
  * **New C9:** linear ε = (3/5, 4/5, 0) and a ground state oriented along x give a nonzero first-order PV term in ρ(⁵D₀). The term has a nonzero ⟨I_z⟩ and a zero trace, so the PV rate is zero.
* **Section F (Point 2):**
  * **New F8:** the v3 value |C(¹⁴⁹Sm)| = [6.76, 6.86]×10⁻⁵ lies inside our Elliott–Stevens interval η_hf = [6.17, 13.19]×10⁻⁵.
  * **New F9:** our empirical R₆₂₈ ceiling, 2.24×10⁻¹⁰ e a₀, is about 149–150 times the v3 calculated ⁷F₀→⁵D₁ PV amplitude, √3 × 9.30×10⁻¹³ × 0.93.
* **Section H (Point 2):** **New H5.** With the v3 values δκ_hfs = 0.004 and κ = 0.08, the leakage residual in the isotope ratio r is [0.977, 1.03]×10⁻². This is more than 4 times the anapole-doubling shift (≤ 2.25×10⁻³).
* **Negative controls:**
  * **N10:** repeats the Revision-1 mismatch (reduced k₆₆₂ against the Cs m = ½ component). The ratio comes out 6.47, so the [2.5, 2.7] check fails, as expected.
  * **N11:** applies the unrestricted claim "linear light gives zero first-order PV term in ρ(⁵D₀)" to the oriented ground state of C9. The claim fails, as expected.
* **Totals:** 48/48 positive checks pass (was 43/43). 11/11 negative controls fail as expected (was 9/9).

### `proof.md`
* **Header:**
  * The status paragraph now says which two results correct arXiv:2605.22318 (§5 and §7).
  * It says that §6 refines that paper and does not refute it.
  * A new "Revision 2" paragraph summarises the three changes and the new checks.
* **§0:**
  * New version-pinning bullet for arXiv:2605.22318 (v1/v2/v3; the cited equation numbers are the same in v2 and v3; what v3 adds).
  * The Cs input row now names the m = ½ component and gives both the component value (1.151×10⁻¹³) and the reduced value (2.82×10⁻¹³).
  * New input row for the v3 close-level numbers.
* **§3 (Point 1):**
  * The header now lists G1–G3.
  * New table column: bound and threshold in units of the reduced Cs factor (662 nm: 4.1 / 2.6; 628 nm: 9.6 / 6.5).
  * New note: all table entries are reduced amplitudes, and R does not depend on the convention.
  * Prop. 3 is rewritten: the threshold is 2.6× the reduced Cs factor. A new "Like-for-like comparison" paragraph gives the √6 derivation and says what went wrong in Revision 1 (N10).
  * New "Relation to Lucas et al. (1998)" paragraph. It quotes both abstract sentences and credits the conclusion to them. It says that we read only the abstract. It lists four things our bounds add.
  * In the conditional conclusion, "several times" is now "2.6 or more times the reduced Cs value".
* **§5 (Point 3):**
  * The header now lists C1–C9.
  * Thm. 5(iii) now says "for unpolarised atoms".
  * New "Scope of the linear-light null result" paragraph. It names the two proved cases (C2: the rate, for any ρ_g; C3: every observable, for unpolarised atoms). It contrasts them with Thm. 5(iv): a first-order PV rotation with linear light and a polarised ground state (C4, C9, N11).
  * The "Consequence for the scheme" paragraph is restricted to the proved cases. It notes that the 5(iv) signal depends on the ground-state polarisation vector, not on invariants (3) and (4).
  * The suppression statement is restricted to linear light with unpolarised atoms. The linear-light rotation route with an oriented ⁷F₀ is added.
* **§6 (Point 2):**
  * The header now lists D1–D4, F2–F3 and F8–F9.
  * The opening sentence ("exact only at zeroth order in H_hfs") is replaced by a "What arXiv:2605.22318 says" paragraph. It quotes the v3 wording ("to first order") and the v2 wording. It quotes the κ_hfs definition (Eq. 29, Methods Sec. ".3", Eq. 35). It says that the paper already counts this term, and it withdraws "refutation".
  * κ_eff is now written as κ_A + κ_ax + κ_hf^Sm.
  * The class-A paragraph now cites the v3 estimate δκ_hfs ≈ 0.004.
  * New "What is new relative to κ_hfs" list:
    * Eq. (35) is the short-range FK term; our −4.69×10⁻³ matches its −0.0047.
    * The long-range ⁷F₁/⁵D₁ branches are new relative to v2 but not relative to v3.
    * Exact (ε·I) structure for every ordering and every component, inseparability, k = 2, 3 give zero, factor 1/3 for any I. This is new relative to both versions.
    * An independent Elliott–Stevens value for η_hf that contains the v3 C (F8).
    * The empirical ⁵D₁-branch bound, stated as weak (about 150 times above the v3 value, F9).
    * The leakage does not cancel in the isotope ratio (H5).
    * Class C and the 4f⁶6s5d admixtures stay open.
* **§7:** the quote "three orders of magnitude" is marked as v1/v2 Introduction; v3 reads "more than two orders of magnitude larger".
* **§8:** the header now lists H1–H5. The H3 bullet gives the H5 number, (0.97–1.03)×10⁻².
* **§10:**
  * Item 2: the R values and the credited statements come from the Lucas abstract, checked on the APS page; we did not read the full paper.
  * New item 10: the v3 numbers are used as printed, and F9 uses the √3 convention.
  * New item 11: the Cs comparison uses the Edmonds convention for both atoms.
* **§11:** the arXiv:2605.22318 entry gives v2 and v3 with dates and their roles. The Lucas entry gives the full title and the APS URL.

### `README.md`
* **Intro:** it says which two results correct the paper and that item 6 does not refute it. A new "Revision 2" line is added.
* **Item 3 (Point 1):**
  * It now lists G1–G3 and says "reduced amplitudes".
  * The comparison is now 2.6× the reduced Cs factor (2.82×10⁻¹³), with a note on the Revision-1 error.
  * It credits the Lucas abstract for the H_PNC upper limits and the electroweak conclusion, with a quote.
  * It lists what our bounds add.
* **Item 5 (Point 3):**
  * It now lists C1–C9.
  * The null result is restricted to the two proved cases (C2, C3).
  * It contrasts them with Thm. 5(iv), the first-order PV rotation with a polarised ground state (C4, C9, N11).
  * The J-mixing and circular-light statements are scoped to the proved cases and to unpolarised atoms.
* **Item 6 (Point 2):** rewritten. It says "to first order" (v3) and that κ already contains κ_hfs (Methods Sec. ".3", Eq. 35), so the item is not a refutation. It says the long-range J = 1 branches are new relative to v2 but estimated in v3. It lists four new points: (i) the exact structure, (ii) the Elliott–Stevens value with the F8 cross-check, (iii) the 628-nm bound, stated as weaker than v3 (F9), (iv) the isotope-ratio residual (H5).
* **Item 8:** now lists H1–H5 and adds the ≈ 1.0×10⁻² residual.
* **Open gaps:** Lucas-abstract-only caveat; new bullet on the v2/v3 pinning.
* **How to run:** expected summary is now 48/48 and 11/11. The negative-control list is now N1–N11 and describes N10 and N11.
* **Sources:** arXiv:2605.22318 v2 and v3 with their roles; the Lucas abstract contents are listed.

### `verification_output.txt`
Regenerated. 14550 bytes, SHA-256 `22ce7bf4adecbcd8a08c2571cea83fa66d82623c0e4a3e6bcc31d705c7903bef`.

### Reproducibility (Python 3.14.7, macOS)
```
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py > verification_output.txt
```
I ran it twice. Both runs exited 0. The outputs are byte-for-byte identical (`cmp` found no difference, same SHA-256). Last lines:
```
SUMMARY: 48/48 positive checks passed; 11/11 negative controls failed as expected.
OVERALL: ALL VERIFIED
```

---

## 2. Suggested issue title (optional)

The current title calls the hyperfine-leakage result a "correction". Suggested title:

> [PC-4013] Solution: Spectator-core theorem, 7F0→5D0 polarization and M1′-background corrections, exact hyperfine×NSI leakage structure, and data-driven bounds for neutral Sm APV (Partial Result)

---

## 3. Paste-ready revised `### Result` for #15841

```markdown
### Result

Proves exact operator/symmetry theorems and derives machine-verified quantitative bounds and corrections for parity violation in neutral Sm ($4f^6 6s^2$):

1. **NIST-confirmed line assignments (Prop. 1):** Uniquely identifies all five measured M1 lines inside $4f^6 6s^2$ to $< 0.5$ nm (next candidate $\ge 10.9$ nm away): `662 = 7F2->5D1`, `628 = 7F0->5D1`, `611 = 7F3->5D2`, `569 = 7F1->5D2`, `558 = 7F4->5D3`.
2. **Spectator-core theorem (Thm. 2):** With a closed $6s^2$ valence pair ($J_v=0$) and valence-only operators, the weak-charge (NSI) $E1_{\rm PV}$ amplitude between any two $4f^6 6s^2$ levels vanishes identically (and with a pure spectator $4f^6$ core, NSD also vanishes), proving every PV amplitude on these lines is a pure correlation effect (confirmed on an exact 32-state model).
3. **Data-driven bounds from the five Oxford $R$ values (Prop. 3):** All five measured $R$ values (Lucas et al. 1998) are consistent with zero. At 95% CL, $|k_{662}| \le 1.17\times 10^{-12}\, e a_0$ and $|k_{628}| \le 2.70\times 10^{-12}\, e a_0$ per unit $|Q_W|$ (reduced amplitudes). A $2\sigma$ Standard-Model $Q_W$ signal at 662 nm requires $|k_{662}| > 7.4\times 10^{-13}\, e a_0$. Like for like, this is $\approx 2.6\times$ the reduced Cs 6s–7s factor $\sqrt{6}\times 0.8977\times10^{-11}/78 = 2.82\times10^{-13}\, e a_0$ (the value $0.8977\times10^{-11}(-Q_W/N)$ is the $m=1/2$ component). The Lucas et al. abstract already reports upper limits on $H_{\rm PNC}$ matrix elements to the close-lying opposite-parity levels and already concludes that these lines "do not offer the prospect of a critical test of electroweak theory". Our bounds add: ceilings on the full electronic factor $k_\ell$ (all intermediate states, directly comparable with a CI output), normalised per unit $Q_W$ with an explicit $2\sigma$ threshold; a structural reason for the null result (Thm. 2); and the use of the 628 nm ceiling as an empirical bound on one hyperfine-leakage branch (item 5).
4. **Exact 7F0 -> 5D0 operator structure & polarization correction to `arXiv:2605.22318` (Thms. 4–5):** At zeroth order in hyperfine/field mixing, the full amplitude is $\alpha_0(\mathbf{E}\cdot\boldsymbol{\varepsilon})\mathbb{1} + \mathcal{D}(\boldsymbol{\varepsilon}\cdot\mathbf{I})$ ($\mathcal{D} = 2.673\times 10^{-14}\kappa\, e a_0$, 6j prefactor $\sqrt{14}$ for $I=7/2$). The PV-odd excitation is $\alpha_0\zeta(\mathbf{E}\times\mathbf{s})\cdot\mathbf{I}$. Hence, with linearly polarized light, there is **zero leading-order PV signal in two proved cases**: the excitation rate (for any ground-state preparation) and every observable for unpolarised atoms. This does **not** extend to a polarised ground state: Thm. 5(iv) gives a first-order PV rotation of the transferred nuclear polarisation with linear light (checks C4, C9; negative control N11). In the proved cases, Eqs. (3)–(4) of `arXiv:2605.22318` arise only via $J$-mixing ($10^{-4}$–$10^{-3}$ smaller); for unpolarised atoms a usable leading-order signal requires circular or elliptical light.
5. **Hyperfine$\times$NSI leakage structure & M1$'$ background correction to `arXiv:2605.22318`:** That paper states the line is free of NSI-PV "to first order" (v3) and already includes the combined hyperfine + weak-charge term $\kappa_{\rm hfs}$ in $\kappa$ (Methods Sec. ".3", Eq. (35), the short-range term); this is not a refutation. The long-range contributions of the low-lying $J=1$ levels ${}^7F_1$, ${}^5D_1$ are new relative to v2 and are estimated in v3 ($\delta\kappa_{\rm hfs}\approx 0.004$). New relative to both: (i) an exact proof that every hyperfine$\times$NSI ordering has the **same operator form** $(\boldsymbol{\varepsilon}\cdot\mathbf{I})$ as the NSD signal, so no polarization/Zeeman analysis can separate it (only the M1 hyperfine part contributes, exact branch factor $1/3$); (ii) an independent Elliott–Stevens ${}^7F_1$ admixture $\eta_{\rm hf}\in[6.17,13.19]\times10^{-5}$ that contains the v3 value; (iii) an empirical bound from the measured 628 nm rotation on the ${}^5D_1$ branch, $|\kappa| \le 0.040$ (model-independent, but $\sim150\times$ weaker than the v3 calculation); (iv) the leakage does not cancel in the ${}^{147}$Sm/${}^{149}$Sm ratio ($\approx 1\%$ with the v3 estimate, $>4\times$ the anapole sensitivity). Separately, hyperfine-induced M1$'$ is $10^3$–$5\times 10^3\times$ larger than the E2$'$ background analyzed in `arXiv:2605.22318`, reducing Sm's signal-to-background ratio (using the paper's own Cs numbers) to **0.30–1.29x Cs** rather than 100–1000x.
6. **Isotope-ratio sensitivity & CI benchmark:** The $^{147}\mathrm{Sm}/^{149}\mathrm{Sm}$ ratio changes by only $\approx 0.2\%$ upon doubling the anapole coupling (a 50% anapole determination requires $\mathcal{S}$ known to $\le 26\%$). The published CI places 5D0 on the wrong side of the $J=1$ states, flipping the sign of 4 of 5 energy denominators.
7. **What remains open:** New correlated many-body (CI+MBPT/CI+RPA) calculations of $k_\ell$, $\mathcal{S}$, $k_{701}/\mathcal{S}$, and the remaining hyperfine-leakage class (class C and $4f^6 6s5d$ admixtures); full paper check beyond the Lucas et al. (1998) abstract; going beyond pure-LS Elliott–Stevens hyperfine estimates.
```

**Also update in the issue body (not part of `### Result`):**
* **Checker verdict / Independent replay:** "exited `0` with byte-for-byte stdout match against `verification_output.txt` (`14550` bytes) — `48/48` checks passed and `11/11` negative controls caught."
* **Materials:** push the four revised files and replace the pinned commit `5fbbdb647e` with the new commit hash. I did not push anything, so there is no new hash yet.

---

## 4. Point-by-point reply to `pc-intake:revision-1` (paste-ready)

```markdown
Thank you for the careful review. All three points are fixed in `proof.md`, `README.md` and `verify_all.py`; the revised Result is above. The verifier now reports 48/48 checks and 11/11 negative controls (two runs, exit 0, byte-identical output, 14550 bytes).

**1. Cs comparison and Lucas et al. (1998).** Agreed. $0.8977\times10^{-11}(-Q_W/N)$ is the $m=1/2$ component $\langle 7s\,\tfrac12|d_z|6s\,\tfrac12\rangle$. With $(\tfrac12\,1\,\tfrac12;-\tfrac12\,0\,\tfrac12)^2 = 1/6$, the reduced Cs factor is $2.82\times10^{-13}\,e a_0$ per $|Q_W|$. So the 662 nm $2\sigma$ threshold $7.4\times10^{-13}$ is $2.6\times$ Cs, not $>6\times$ (95% ceiling: $4.1\times$; 628 nm: $6.5\times$ / $9.6\times$). New checks G2, G3; negative control N10 reproduces the old mismatch and fails. Prop. 3 and Result item 3 now credit the Lucas et al. abstract (checked on the APS page) for the upper limits on $H_{\rm PNC}$ matrix elements and for the conclusion that these lines "do not offer the prospect of a critical test of electroweak theory". What we add: ceilings on the full electronic factor $k_\ell$ (sum over all intermediate states, directly comparable with a CI output, no single-level mixing model), normalised per unit $Q_W$ with an explicit $2\sigma$ threshold; the structural reason for the null result (Thm. 2); and the use of the 628 nm ceiling as a leakage bound (§6).

**2. "Refutation" of arXiv:2605.22318.** Agreed; the word is withdrawn. §6 now quotes the paper: the line "is free from NSI-PV contributions to first order" (v3), and $\kappa = \kappa_A + \kappa_{\rm ax} + \kappa_{\rm hfs}$ already contains the combined hyperfine + weak-charge term (Methods Sec. ".3", Eqs. (29), (35)). Eq. (35) is the short-range term. One more point: v3 (8 Sep 2026) also estimates the long-range ${}^7F_1$ and ${}^5D_1$ branches (Eqs. (36)–(55), $\delta\kappa_{\rm hfs}\approx0.004$). So those branches are new only relative to v2, and we say so. New relative to both versions: (i) the exact proof that every ordering has the NSD operator form $(\boldsymbol\varepsilon\cdot\mathbf I)$, so polarisation or Zeeman analysis cannot separate it (factor $1/3$; $k=2,3$ give zero); (ii) an independent Elliott–Stevens ${}^7F_1$ admixture whose interval contains the v3 value (new check F8); (iii) the empirical 628 nm bound $|\kappa|\le0.040$ on the ${}^5D_1$ branch, which is model-independent but $\sim150\times$ weaker than the v3 calculation (new check F9); (iv) the leakage does not cancel in the isotope ratio ($\approx1\%$ with the v3 estimate, $>4\times$ the anapole sensitivity; new check H5). Class C and $4f^66s5d$ admixtures remain open.

**3. Linear polarisation.** Agreed. Result item 4, README item 5 and §5 now state the null result only for the two proved cases: the excitation rate (any ground state, C2) and all observables for unpolarised atoms (C3). Each place contrasts this with Thm. 5(iv): with a polarised ground state, linear light gives a first-order PV rotation of the transferred nuclear polarisation. New check C9 builds an explicit case (oriented ${}^7F_0$, linear $\boldsymbol\varepsilon$: nonzero first-order ${}^5D_0$ orientation, zero PV rate). Negative control N11 applies the unrestricted claim to that case and fails. The statements about Eqs. (3)–(4) and about circular/elliptical light are restricted to the proved cases.
```
