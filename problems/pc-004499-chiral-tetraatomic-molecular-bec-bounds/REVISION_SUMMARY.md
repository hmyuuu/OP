# Revision 2 summary: PC-4499, issue #15819

**Sole contributor:** Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

**Status:** Both review points are fixed. Nothing was posted online. The result is still a Partial Result.

**Verification:** `verify_all.py` ran twice with the required command. Both runs exited 0. The two outputs are byte-for-byte identical (SHA-256 `3a7074d2d388a8ec4cfc1175136d7a37a90ab9dc3f30cbf43e0bcf852d81158c`). It passes 24/24 checks and detects 14/14 planted mutations.

## 1. What changed in the results

| quantity | before | now |
|---|---|---|
| H₂S₂ bosonic/total | 32/64 | **20/36** |
| H₂Se₂ bosonic/total | 72/144 | **42/78** |
| H₂Te₂ bosonic/total | 128/256 | **72/136** |
| HSOH bosonic/total | 24/48 | 24/48 |
| most abundant H₂Te₂ boson overall | ¹H¹³⁰Te¹³⁰Te¹H, 11.6 % | **¹H¹²⁸Te¹³⁰Te¹H, 21.6 %** |
| most abundant homo-isotopic H₂Te₂ boson | not separated | ¹H¹³⁰Te¹³⁰Te¹H, 11.6 % (fourth overall) |
| most abundant H₂Se₂ boson | ¹H⁸⁰Se⁸⁰Se¹H, 24.6 % | same; ¹H⁷⁸Se⁸⁰Se¹H is second at 23.6 % |
| most abundant H₂S₂ boson | ¹H³²S³²S¹H, 90.2 % | same; ¹H³²S³⁴S¹H is second at 8.1 % |

Natural boson fractions do not change. Proposition 3, Theorem 4, Corollary 5 and Lemma 6 do not change.

## 2. One extra correction: the abundance source

The reviewer did not raise this. The old text cited Meija et al. (2016), table TICE-2013. The numbers in the code are the representative values of the earlier table TICE-2009 (Berglund and Wieser, Pure Appl. Chem. 83, 397 (2011)). I opened both tables and compared them.

- TICE-2009 matches every H, O, S, Se and Te value in the code.
- TICE-2013 has different Se values (⁸⁰Se 0.4980, ⁷⁸Se 0.2369). It gives intervals, not single values, for H, O and S. Its representative Te values are the same.

I corrected the citation and kept the numbers. Check A5c shows that the Se and Te rankings are the same with both tables. Nuclear spins now cite NUBASE2020 (Kondev et al., Chin. Phys. C 45, 030001 (2021)). I checked all 23 spins in the code against its data file.

## 3. Edits per file

**`proof.md`**
- §0: T1 row gives the new counts. L2 row points to A6–A8. The mutation count is 14.
- §2: new counting rule (reversal for H–X–X–H, none for HSOH, L and R not counted separately).
- §2: new Corollary 1b with proof: (h²x² + hx)/2 total and (h²x²/2 + hx)/2 bosonic.
- §2: the census table has new counts and two separate columns, "overall" and "homo-isotopic".
- §2: new text on the factor 2 for H₂Te₂, H₂Se₂, H₂S₂ and HSOH, and on the stability of the order. Corrected abundance source.
- §2, "Consequence for the experiment": 21.6 % and 11.6 % are now separate statements.
- §3: new paragraph on mixed-isotope H₂X₂ (g = 4). The "Consequence" paragraph separates the abundant target from the single-spin-state target.
- §7 item 4: representative abundances may differ from a given sample.

**`README.md`**
- Results 1 and 2: same corrections as above.
- Verification: 24 checks, 14 mutations.
- External inputs: separate rows for abundances, revised Se values and nuclear spins.

**`verify_all.py`**
- New `isotopologues()` merges a tuple with its reversal only when the skeleton is symmetric, and adds the abundances.
- A2 tests 24/48, 20/36, 42/78 and 72/136 against enumeration and an independent orbit count. The old A2 compared only the totals with a formula.
- A5 is now A5a (overall), A5b (homo-isotopic) and A5c (order within quoted uncertainties, both tables).
- New A8: an explicit spin basis reproduces all 36 homo-isotopic weights, and gives g = 4 for the mixed Te and Se molecules.
- New mutations:
  - NC11: ordered counting.
  - NC12: abundances not combined.
  - NC13: the two H sites of HSOH merged.
  - NC14: ¹²⁸Te and ¹³⁰Te treated as identical.
- Source comments corrected. Checks B1–B9 and NC1–NC10 are unchanged.

**`verification_output.txt`**: regenerated.

## 4. Issue title

No change is needed.

## 5. Paste-ready `### Result`

````markdown
### Result

Establishes six exact, `Fraction`-verified theoretical results constraining experimental realizations of chiral tetraatomic molecular BECs:

1. **Bosonic isotopologue census (Theorem 1):** A neutral molecule is a boson iff its total neutron number is even. We count distinct stable isotopologues. $\mathrm{H{-}X{-}X{-}H}$ read from either end is one molecule; HSOH has no such symmetry. Bosonic/total counts are HSOH 24/48, $\mathrm{H_2S_2}$ 20/36, $\mathrm{H_2Se_2}$ 42/78 and $\mathrm{H_2Te_2}$ 72/136.
   - **Most abundant boson overall** (equivalent positional entries combined): $^{1}\mathrm{H}^{32}\mathrm{S}^{16}\mathrm{O}^{1}\mathrm{H}$ (`94.7%`), $^{1}\mathrm{H_2}^{32}\mathrm{S_2}$ (`90.2%`), $^{1}\mathrm{H_2}^{80}\mathrm{Se_2}$ (`24.6%`) and the mixed $^{1}\mathrm{H}^{128}\mathrm{Te}^{130}\mathrm{Te}^{1}\mathrm{H}$ (`21.6%`).
   - **Most abundant homo-isotopic ($C_2$-symmetric) boson:** the same molecules for $\mathrm{H_2S_2}$ and $\mathrm{H_2Se_2}$, but $^{1}\mathrm{H_2}^{130}\mathrm{Te_2}$ (`11.6%`) for $\mathrm{H_2Te_2}$. For Se, the mixed $^{1}\mathrm{H}^{78}\mathrm{Se}^{80}\mathrm{Se}^{1}\mathrm{H}$ (`23.6%`) is a close second. This order holds within the quoted abundance uncertainties.
   - Se and Te species therefore require isotope enrichment or isotopologue-selective preparation.
2. **Nuclear-spin target states (Lemma 2):** Every homo-isotopic $\mathrm{H_2X_2}$ is a boson with both $J=0$ tunneling components allowed ($g \ge 1$). For $^{1}\mathrm{H_2}^{80}\mathrm{Se_2}$ and $^{1}\mathrm{H_2}^{130}\mathrm{Te_2}$, $g = 1$ (para only), yielding a single non-degenerate target condensate state. The more abundant mixed molecule $^{1}\mathrm{H}^{128}\mathrm{Te}^{130}\mathrm{Te}^{1}\mathrm{H}$ has no identical-X exchange symmetry and has $g = 4$, so it also needs preparation of one nuclear-spin state.
3. **Scattering-length-free dilute-gas chirality bound (Proposition 3, Theorem 4 & Corollary 5):** In two-mode contact mean-field theory, spontaneous chirality bifurcation occurs at $\Lambda = n(g_{LR}-g)/\Delta = 1$ with response bound $|z| \le |\varepsilon|/(\Delta(1-\Lambda))$. For any dilute ultracold gas with $n a_{\max}^3 \le \eta$,
   $$\Lambda \le 4\,\eta^{1/3}\,\zeta(3/2)^{2/3}\,\frac{k_B T_c(n)}{\Delta},$$
   independent of the unknown scattering lengths. Interaction-driven chirality ($\Lambda \ge 1$) therefore requires $\Delta/h \le 3.4\text{ kHz}$ at $(\eta=10^{-2}, T_c=100\text{ nK})$ and $\le 734\text{ kHz}$ even at $(\eta=10^{-1}, T_c=10\,\mu\text{K})$.
   - **HSOH** (measured $\Delta/h \approx 64.5\text{ MHz}$) is ruled out by a factor $> 80$ (maximum amplification $\le 1.0124$).
   - Among the named molecules (using literature computed splittings for $\mathrm{H_2S_2}, \mathrm{H_2Se_2}, \mathrm{H_2Te_2}$), only **$\mathrm{H_2Te_2}$** passes at $(\eta=10^{-2}, T_c=100\text{ nK})$.
4. **Quantitative audit of posing paper (`arXiv:2606.08717`, Lemma 6):** In self-consistent coherent mean-field theory, every stationary state at any temperature satisfies $|z| \le |\varepsilon|/(|\delta|-|\Lambda|/2)$. At the posing paper's own parameters ($\Lambda = 200\text{ Hz}$), this caps $|z|$ at $\le 2.0\times 10^{-10}$ (HSOH), $\le 2.0\times 10^{-4}$ ($\mathrm{H_2Se_2}$), and $\le 0.1125$ ($\mathrm{H_2Te_2}$, or $\le 0.52$ under worst-case factor-of-2 convention differences) — showing the posing paper's claim of complete enantiomeric excess stems from classical $L/R$ rate equations invalid when $|\delta| \gg |\varepsilon_{\rm eff}|$.
5. **What remains open:** Experimental realization of a tetraatomic chiral molecular BEC; dipolar interactions and non-stationary time-dependent bounds for $\Lambda \ne 0$; direct ab-initio/experimental verification of the computed $\mathrm{H_2S_2}/\mathrm{H_2Se_2}/\mathrm{H_2Te_2}$ tunneling splittings.
````

## 6. Other issue fields to update

- **Checker verdict** and **Notes:** `21/21` becomes `24/24`; `10/10` becomes `14/14`. The sandbox-replay statement must be true for the new files. I did not run a sandboxed replay; I ran the command directly.
- **Materials:** new pinned commit and file links.
- **Sources used:** replace the Meija line with these:
  - Berglund and Wieser, *Pure Appl. Chem.* **83**, 397 (2011) (TICE-2009 isotopic abundances)
  - Meija et al., *Pure Appl. Chem.* **88**, 293 (2016) (TICE-2013, revised Se abundances for the ranking test)
  - Kondev et al., *Chin. Phys. C* **45**, 030001 (2021) (NUBASE2020 nuclear spins)
- **Tools, AI models, AI trajectory, working time:** add this revision. The model was Claude Opus 5.6 (`claude-opus-5-6`). `trace.jsonl` was not in the revision folder, so I did not update it.

## 7. Point-by-point reply (not posted)

````markdown
Thank you. Both points are correct, and both are fixed.

1. **Isotopologue counts.** We had counted ordered isotope lists. H-X-X-H read from either end is now one molecule. The bosonic/total counts are 20/36 (H2S2), 42/78 (H2Se2) and 72/136 (H2Te2). HSOH stays 24/48 because its two ends differ. Section 2 of `proof.md` states the counting rule and proves the count (Corollary 1b). Check A2 tests all eight numbers by enumeration and by an independent orbit count. A new negative control (NC11) restores the old counting and is detected.

2. **Most abundant bosonic H2Te2.** Equivalent positional entries are now combined. 1H-128Te-130Te-1H is the most abundant boson at 21.6%. 1H-130Te-130Te-1H (11.6%) is only the most abundant homo-isotopic boson, and it is fourth overall. We applied the same correction to the other species. For H2Se2, 1H-80Se-80Se-1H (24.6%) stays ahead of 1H-78Se-80Se-1H (23.6%), also within the quoted abundance uncertainties. H2S2 and HSOH do not change. The table and text now separate "most abundant overall" from "most abundant homo-isotopic". This matters for Lemma 2: 1H2-130Te2 has a single nuclear-spin state (g = 1), but the mixed molecule has g = 4. Checks A5a-A5c and A8 and controls NC12 and NC14 cover this.

We also corrected a citation. The abundances are the TICE-2009 representative values (Berglund and Wieser, Pure Appl. Chem. 83, 397 (2011)), not those of Meija et al. (2016). The numbers used are unchanged, and the rankings are the same with the revised Se values of the 2016 paper.

The dilute-gas bound (Theorem 4), Corollary 5 and Lemma 6 are unaffected. The verifier passes 24/24 checks and detects 14/14 planted mutations.
````
