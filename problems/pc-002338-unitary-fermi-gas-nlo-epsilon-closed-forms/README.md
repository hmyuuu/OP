# PC-2338 (PC-002338) — Partial Result

**Card:** Controlled analytical expansion for the three-dimensional unitary Fermi gas across the superfluid transition
**Live page:** https://openrsi.foundation/openrsi-physics/commons/p/PC-002338/
**Field:** atomic_molecular / ultracold-gases
**Submission type:** **Partial Result** (not a Full Solution)

**Contributor (sole):** Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

---

## Title

The next-to-leading-order ε = 4 − d expansion of the unitary-Fermi-gas critical point in closed form:
C_P = 7ζ(3), C_N = 4 ln²2, exact T_c/ε_F, T_c/T_BEC and pressure at T_c, with a certified error analysis of the d = 3 resummation.

## What the card asks, and what this submission gives

The card asks for a controlled analytic expansion that works at and around T_c. It asks for a
control parameter, a way to estimate the truncation error at d = 3, and a demonstration on T_c/T_F
and on a thermodynamic quantity near T_c, for example the pressure at fixed density.

The known controlled expansion with these properties is the ε = 4 − d expansion of Nishida and Son.
Its control parameter is ε. Near T_c the fermion–boson coupling is g² = 8π²ε/m² and μ/T = O(ε).
Its NLO result for T_c and for the thermodynamics at T_c contained two two-loop constants that were
only known numerically: C_P ≈ 8.4144 and C_N ≈ 1.92181 (Nishida, PRA 75, 063618 (2007), eqs. (64),
(72)). The 2010/2012 review (Lect. Notes Phys. 836) still gives "D ≈ 1.92181".

### New results

1. **Theorem 1.** C_P = 7ζ(3) and C_N = 4 ln²2 (exact; elementary proof).
2. **Theorem 2.** The full NLO critical point in closed form:
   * T_c/ε_F = √(2/(3π²)) [1 − Kε], K = 3 ln A + (ln 3 − 5 ln 2 − 3)/8 − 2 ln²2/(3π²) (A = Glaisher's constant; γ and ln π cancel);
   * T_c/T_BEC = √(8/9) [1 + ε((1/8) ln(8/9) + 2 ln²2/(3π²))];
   * the density at T_c is the ideal Fermi–dimer mixture in d dimensions minus exactly 2ε ln²2 (mT/2π)^{d/2};
   * the pressure at T_c is the ideal-mixture pressure plus ε[(3π²/2) ln 2 − 7ζ(3)] T (mT/2π)^{d/2};
   * closed forms for P/(nε_F), E/(nε_F), μ/ε_F, S/N at T_c.
3. **Certified values** (rational interval arithmetic, width < 10⁻²⁰):

   | quantity at unitarity | LO | NLO coefficient of ε |
   |---|---|---|
   | T_c/ε_F | 0.25989893374455870263 | −0.01115475844093502606 |
   | T_c/T_BEC (relative) | √(8/9) | +0.01773049924609923606 |
   | P/(nε_F) at T_c | 0.11606498234676977067 | +0.01878354506693645815 |
   | E/(nε_F) at T_c | 0.232129964693… | −0.020465401040… |
   | μ/ε_F at T_c | 0 | +0.180148213155… |
   | S/N at T_c | 1.339732110569… | −0.642117605697… |

   They reproduce every published 3–4 digit value of Nishida's work.
4. **Truncation-error estimate at d = 3 (heuristic, clearly labelled).** With exact inputs we evaluate
   NLO-equivalent schemes and certify which two-point Padé interpolants are pole-free:
   * admissible two-sided interpolants: T_c/ε_F ∈ [0.1729, 0.1923]; the [1/1] Padé has a certified pole at ǭ = 1.8795 and is excluded;
   * admissible two-sided interpolants: P/(nε_F)|_{T_c} ∈ [0.1564, 0.1844];
   * all NLO-equivalent T_c schemes: [0.173, 0.249].

   Benchmarks: T_c/T_F = 0.167(13) (Ku et al. 2012), 0.152(7) (Burovski et al. 2006), 0.173(6) (Goulko–Wingate 2010),
   0.16(1) (Jensen–Gilbreth–Alhassid 2024); P/(nε_F)|_{T_c} = 0.207(7) (Burovski et al.), 0.184(9) (from Goulko–Wingate E).
   The T_c hull overlaps the 1σ windows of Ku et al. and Goulko–Wingate. It lies about 1–3σ above Burovski et al. and Jensen et al.

## Honest scope

* This is a **Partial Result**. It makes the existing controlled NLO expansion fully analytic and certified, and it quantifies the scheme dependence at d = 3.
* It does **not** prove convergence or Borel summability at ε = 1. It gives **no rigorous error bound** at d = 3. The interpolation spread is a heuristic.
* Theorem 1 evaluates the published two-loop integrals exactly. The NLO diagram set and power counting are taken from Nishida (we checked the statistical factors and the μ-derivative structure, and we reproduce the published numbers from the raw integrals).
* NNLO (O(ε²)) and the O(ǭ) correction at d = 2 + ǭ remain open. These are the inputs needed to shrink the d = 3 error.
* Below T_c we only restate the leading-order behaviour near T_c.

Full details and the list of open gaps: `proof.md`, Sections 7 and 9.

## Files

| file | content |
|---|---|
| `README.md` | this summary |
| `proof.md` | complete proofs (Lemmas 1–3, Theorems 1–2), certified numbers, resummation analysis, open gaps, references |
| `verify_all.py` | standalone verifier: stdlib only, no network, single thread, rational interval arithmetic, exact formal identity tests, 12 negative-control mutations |
| `verification_output.txt` | exact stdout of the verifier |

## How to verify

```
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py > out.txt; echo $?
cmp out.txt verification_output.txt
```

Expected: exit code 0, last lines `Summary: 45 main checks, 45 passed; 12 negative controls, 12 detected` and `ALL CHECKS PASSED`.
Runtime is about 3 s (Python 3.14.7 was used). Certified sections: B, C (except two lines marked "sanity only"), D, E, F, I.
Section H is a labelled floating-point heuristic.

## Primary sources used (each checked directly)

* Problem card: https://openrsi.foundation/openrsi-physics/commons/p/PC-002338/ (posed via arXiv:2408.16676)
* Y. Nishida, PRA 75, 063618 (2007), arXiv:cond-mat/0608321 — C_P ≈ 8.4144 (eq. 64), C_N ≈ 1.92181 (eq. 72), T_c (eq. 75), T_c/T_BEC (eq. 77), P at T_c (eq. 82)
* Y. Nishida, PhD thesis, arXiv:cond-mat/0703465 — eqs. (9.2)–(9.30), Table 9.1
* Y. Nishida, D. T. Son, PRA 75, 063617 (2007), arXiv:cond-mat/0607835 — d = 2 + ǭ gap with GMB factor
* Y. Nishida, D. T. Son, PRL 97, 050403 (2006), arXiv:cond-mat/0604500
* Y. Nishida, D. T. Son, Lect. Notes Phys. 836, 233 (2012), arXiv:1004.3597 — interpolants 0.173, 0.175, 0.192; "D ≈ 1.92181"
* E. Burovski et al., PRL 96, 160402 (2006), arXiv:cond-mat/0602224
* O. Goulko, M. Wingate, PRA 82, 053621 (2010), arXiv:1008.3348
* M. J. H. Ku et al., Science 335, 563 (2012), arXiv:1110.3309
* S. Jensen, C. N. Gilbreth, Y. Alhassid, arXiv:2408.16676
* NIST DLMF §§2.10, 5.4, 5.17, 24.9, 25.2, 25.6, 25.12

Search for prior closed forms: Nishida's PRA (2007), thesis (2007) and the review (2010/2012) give C_P and C_N only as decimals. A web search found no closed form. No Physics Commons GitHub issue or PR for PC-2338 / PC-02338 / PC-002338 was found.
