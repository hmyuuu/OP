# PC-2324 — Kinetic bounds on nuclear-spin-enhanced sticking in light bialkali complexes (Partial Result)

**Problem:** PC-2324 (`PC-002324`), *Species-trend paradox of nuclear-spin couplings in sticking-time enhancement of light ultracold bialkali complexes*.
https://openrsi.foundation/openrsi-physics/commons/p/PC-002324/

**Claim:** partial result. This is not a full solution.

**Contributor:**
Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## Result in brief

1. **Exact chopped-trap functional and two bounds (Theorems 1–3).** For any complex survival function `S`, the chopped-trap loss ratio is `L = D + (1/T)∫_0^{(1−D)T} S`. Suppose dissociation happens only from the spin-conserving manifold. Then nuclear-spin mixing can only lengthen survival (`S ≥ e^{-t/τ0}`). Also, `S ≤ κ/(1+κ) + e^{-(1+κ)t/τ0}/(1+κ)`, where `κ` is the spin-flip rate in units of the RRKM rate.
2. **Certified requirement (C3).** The published lower bounds from the bosonic chopped-trap experiments force **κ > 4.316 for ²³Na³⁹K** and **κ > 2.658 for ²³Na⁸⁷Rb**. In rates, k > 7.24×10⁵ s⁻¹ and k > 1.40×10⁵ s⁻¹. The nuclear spins must scramble faster than the complex dissociates.
3. **Phase space is not the bottleneck (Theorem 4).** Exact identity: `K_F = (2F+1)·∏(2i_k+1)`. RbCs (stretched): 21504. NaRb: 3328. NaK39: 2304–3328. The required lifetime gains are only about 59 and 78.
4. **RbCs caps the flip rate (Theorem 5, two-manifold detailed-balance model).** κ_RbCs ≤ 2.980 (0.82 ms envelope) or ≤ 6.485 (1.7 ms envelope).
5. **Premise check (P7).** The ⁸⁷Rb quadrupole constant in NaRb (−3.048 MHz) is 3.74–3.79 times that in RbCs (−0.809 MHz). The spin-averaged quadrupole strength is 14.0–14.4 times larger. So "hyperfine couplings are smaller in lighter species" is **false for NaRb**. It holds for NaK.
6. **Species selectivity (P8, conditional on the Man–Groenenboom–Karman scaling).** A hyperfine amplifier that explains NaK39 but not RbCs must favour NaK39 by a factor **≥ 180** (≥ 83 with the most generous RbCs envelope). For NaRb the factor is only ≥ 0.83: there is no trend inversion.
7. **Absolute shortfall (P9).** We calibrate with the RbCs value Ω ≈ 0.06 of Man et al. The established quadrupole mechanism is then ≥ 5.8×10³ times too slow for NaK39 and ≥ 26 times too slow for NaRb.
8. **Ordering that does work (O10).** Two dimensionless numbers split the systems exactly as the data do. The first is the resonance density per thermal energy, `ρk_BT`. The second is `T/E_vdW`. RbCs has 11.6 and 0.75 (dense, near E_vdW). NaRb, NaK40 and NaK39 have ≤ 0.198 and ≤ 0.175 (sparse, deep threshold regime). These numbers control the non-RRKM threshold mechanisms of Xu & Bohn (2026) and Jóźwiak & Karman (2026).

**Reading for the card's dichotomy.** Statistical nuclear-spin mixing cannot explain the light-species chopped-trap data unless an unknown mechanism raises spin-flip rates by more than three orders of magnitude. This rise must also be species-selective against the expected trend for NaK. The evidence therefore favours non-RRKM threshold or long-range scattering effects. Anomalously long nuclear-spin-mixed sticking times are not needed. This conclusion is reasoned, not proved. For NaRb the paradox in the form stated by the card does not exist.

## What is exact and what is not

* **Exact or certified:** Theorems 1–5, Lemmas 1b, 3b and 6, the counting identity, all interval numbers in `verification_output.txt`.
* **Model assumptions:** saturated photo-loss and quasi-static formation (A1–A2). These are the assumptions of the standard rate-equation model. The experimental `τ_lb`/`τ_max` statements are mapped to `L` bounds at the stated (f, D) points. The two-manifold detailed-balance model M2 is used for RbCs.
* **Conditional estimates:** P8–P9 rely on the free-molecule form of the quadrupole coupling, the golden rule, Man et al.'s correlation spectra, and the assumption `S_Y(NaRb) ≤ S_Y(RbCs)`.
* **Open:** the EFG inside the complex, the NaRb correlation spectrum, dark-loss channels, and a parameter-free threshold model. See `proof.md` §9.

## Files

* `proof.md` — statements, proofs, data tables, assumptions, open gaps, sources with short verified quotes.
* `verify_all.py` — standalone verifier. It uses only the Python standard library, makes no network calls and runs single-threaded. It uses exact rational arithmetic and outward-rounded interval arithmetic. It makes 34 claim checks and runs 12 negative-control mutations, each of which must fail.
* `verification_output.txt` — exact stdout of the command below.

## Reproduce

```
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py > out.txt; echo $?   # prints 0
cmp out.txt verification_output.txt                                                        # no output
```

Runtime is under 1 s with Python 3.

## Sources (primary, read online)

* Bause, Christianen, Schindewolf, Bloch, Luo, J. Phys. Chem. A 127, 729 (2023), https://arxiv.org/abs/2211.10223
* Jóźwiak, Karman, *Minimal model of sticky collisions in modulated optical traps*, https://arxiv.org/abs/2610.41075 (v2)
* Xu, Bohn, *Limits of Statistical Models of Ultracold Complex Lifetimes*, https://arxiv.org/abs/2604.12063 (v3)
* Gersema et al., PRL 127, 163401 (2021), https://arxiv.org/abs/2103.00510
* Gregory, Blackmore, Bromley, Cornish, PRL 124, 163402 (2020), https://arxiv.org/abs/2002.04431
* Christianen, Karman, Groenenboom, PRA 100, 032708 (2019), https://arxiv.org/abs/1905.06691
* Man, Groenenboom, Karman, PRL 129, 243401 (2022), https://arxiv.org/abs/2203.13598
* Jachymski, Gronowski, Tomza, PRA 106, L041301 (2022), https://arxiv.org/abs/2110.07501
* Aldegunde, Hutson, PRA 96, 042506 (2017), https://arxiv.org/abs/1708.05734
* Guo et al., PRA 97, 020501 (2018), https://arxiv.org/abs/1801.00108
* NIST CODATA 2022: https://physics.nist.gov/cuu/Constants/ ; NIST Atomic Weights and Isotopic Compositions: https://physics.nist.gov/cgi-bin/Compositions/stand_alone.pl

Earlier Commons submissions for PC-2324: none found (GitHub issue search for `PC-2324`, `PC-02324`, `PC-002324` and `data/commons_contributions.json`, checked 2026-12-31).

Tools: Claude Code (Claude Opus 5.5) and the Python 3 standard library.
