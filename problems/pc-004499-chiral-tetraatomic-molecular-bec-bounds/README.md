# PC-4499 (PC-004499) — Bose–Einstein condensate of tetraatomic chiral molecules

**Result type: Partial Result. This is not a full solution.**
The card asks for an experiment: a BEC of a bosonic, chiral four-atom molecule (HSOH, H₂Se₂, H₂Te₂, …). No experiment was done here. This submission gives exact, machine-checked theory results. They say which isotopologues qualify, which quantum state to aim for, and which species can work as a parity-violation amplifier. They also give a quantitative check of the posing paper.

**Contributor:** Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## Main results

1. **Theorem 1 (quantum statistics census).** A neutral molecule is a boson iff its total neutron number is even. We enumerate all distinct stable isotopologues. H–X–X–H read from either end is one molecule. Bosonic/total: HSOH 24/48, H₂S₂ 20/36, H₂Se₂ 42/78, H₂Te₂ 72/136. Every homo-isotopic H₂X₂ is a boson. The most abundant bosons overall are ¹H³²S¹⁶O¹H (94.7 % of natural HSOH), ¹H₂³²S₂ (90.2 %), ¹H₂⁸⁰Se₂ (24.6 %) and the mixed ¹H¹²⁸Te¹³⁰Te¹H (21.6 %). The most abundant *homo-isotopic* Te boson is ¹H₂¹³⁰Te₂ (11.6 %). For Se, the mixed ¹H⁷⁸Se⁸⁰Se¹H (23.6 %) is a close second. So Se and Te need isotope enrichment or isotopologue-selective preparation.
2. **Lemma 2 (nuclear-spin statistics).** For every homo-isotopic H₂X₂, both J = 0 tunnelling components exist, with spin weight g ≥ 1. For ¹H₂⁸⁰Se₂ and ¹H₂¹³⁰Te₂, g = 1 (para only). That gives a single, non-degenerate target ground state. The mixed ¹H¹²⁸Te¹³⁰Te¹H is more abundant than ¹H₂¹³⁰Te₂, but it has g = 4. So it also needs preparation of one nuclear-spin state.
3. **Proposition 3 (two-mode mean field).** Exact minimiser structure of the L/R condensate energy. Bifurcation at Λ = n(g_LR − g)/Δ = 1. Rigorous response bound |z| ≤ |ε|/(Δ(1 − Λ)).
4. **Theorem 4 (main new result: dilute-gas bound).** If n a_max³ ≤ η, then Λ ≤ 4 η^{1/3} ζ(3/2)^{2/3} k_B T_c(n)/Δ. The proof does not need the unknown scattering lengths.
5. **Corollary 5 (feasibility map).** Interaction-driven chirality (Λ ≥ 1) needs Δ/h ≤ 3.4 kHz at η = 10⁻², T_c = 100 nK, and ≤ 734 kHz even at η = 10⁻¹, T_c = 10 µK. HSOH (measured Δ/h ≈ 64.5 MHz) is excluded by a factor > 80. Its amplification factor is ≤ 1.0124. With computed splittings, only H₂Te₂ (and its heavier-hydrogen forms) passes at realistic condensate parameters.
6. **Lemma 6 and a check of the posing paper.** In self-consistent mean field, every stationary state at any temperature has |z| ≤ |ε|/(|δ| − |Λ|/2). With the posing paper's own parameters at Λ = 200 Hz, this gives |z| ≤ 2.0×10⁻¹⁰ (HSOH), 2.0×10⁻⁴ (H₂Se₂) and 0.1125 (H₂Te₂). The paper's claim of complete enantiomeric excess for all three comes from classical L/R rate equations. That picture is not valid when δ ≫ ε_eff.

Full statements, proofs and gaps: [`proof.md`](proof.md).

## Verification

```
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py
```

- Standard library only. No network. Single thread. Runs in a few seconds.
- Exact `fractions.Fraction` arithmetic. ζ(3/2), cube roots and square roots use rigorous rational enclosures built from integer square roots. Floats appear only in printed text.
- 24 checks (A1–A8, B1–B9, NC; some have parts a, b, c). Fourteen planted mutations (NC1–NC14) must make their checks fail, and they do.
- `verification_output.txt` is the exact stdout of the command above. It ends with `SUMMARY: 24/24 checks passed` and `ALL CHECKS PASSED`.

## External inputs (not proved here)

| datum | value used | source |
|---|---|---|
| isotopic abundances | IUPAC/CIAAW representative values, table TICE-2009 | Berglund and Wieser, Pure Appl. Chem. 83, 397 (2011) |
| revised Se abundances (only for the ranking test A5c) | ⁸⁰Se 0.4980(36), ⁷⁸Se 0.2369(22), table TICE-2013 | Meija et al., Pure Appl. Chem. 88, 293 (2016) |
| nuclear spins | ground-state values | NUBASE2020: Kondev et al., Chin. Phys. C 45, 030001 (2021) |
| HSOH torsional splitting | measured 64.5 MHz (K_a = 0); we use the lower bound 60 MHz | Winnewisser et al., Chem. Eur. J. (2003) (first detection), and later work of the same group |
| H₂S₂, H₂Se₂, H₂Te₂ splittings; PV energies | computed: Δ/h ≈ 6×10⁴, 3×10⁴, 9×10² Hz; ε/h (HSOH, H₂Se₂, H₂Te₂) ≈ 1.2×10⁻², 6, 90 Hz | Quack, Stohner, Willeke, Annu. Rev. Phys. Chem. 59, 741 (2008); Table 2 of arXiv:2606.08717 |
| constants h, k_B | exact SI 2019 values | — |

## Context

- Posing paper: D. Martínez-Gil, P. Bargueño, S. Miret-Artés, "Ultracold Amplification Proposal for Parity Violation in Chiral Molecules", arXiv:2606.08717 (Phys. Rev. Research 2026).
- State of the art (for scale): the first molecular BEC is NaCs, a diatomic (Bigagli et al., Nature 631, 289 (2024)). The coldest directly cooled polyatomic is CaOH at about 20 µK (PRL 130, 153202 (2023)). Optoelectrical Sisyphus cooling reached about 420 µK for H₂CO (Prehn et al., PRL 116, 063005 (2016)). No polyatomic gas has reached quantum degeneracy. No chiral molecule has been laser cooled.
- The PC-4499 page listed no submissions when checked (2026-12-31).

## Honest status

- **Not solved.** The construction (an actual condensate) is still open.
- The results are mean-field, two-mode, contact-interaction statements. Dipolar mean-field contributions to L/R discrimination are not bounded here. A rigorous dynamical (non-stationary) bound for Λ ≠ 0 is open.
- The H₂X₂ splittings are computed values. They may be off by large factors. The conclusions in Corollary 5 move with them in a transparent way (the table gives Δ_max/Δ).
- The posing paper does not fix its δ/ε conventions or amplitude normalisation. Our criticism survives every factor-2 choice (see `proof.md` §7, item 7).

## Files

- `README.md` — this summary.
- `proof.md` — statements, proofs, scope, gaps.
- `verify_all.py` — exact verifier with negative controls.
- `verification_output.txt` — its exact stdout.
