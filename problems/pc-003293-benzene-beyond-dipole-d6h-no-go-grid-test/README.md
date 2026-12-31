# PC-3293 (PC-003293) — Partial Result

**Card:** Selectivity of benzene's beyond-dipole magneto-optical cross-response near 290 eV
(https://openrsi.foundation/openrsi-physics/commons/p/PC-003293/).
Posed in Bonafé et al., Phys. Rev. B 111, 085114 (2025), arXiv:2409.08959. Progress in arXiv:2609.16441.

**Contributor:** Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

**Claim type:** Partial Result. This is not a full solution. The exact theorems are proven and
machine-checked. The link to the published curve uses by-eye readings of Bonafé Fig. 6. The final
mechanism is stated as a hypothesis, with tests that can decide it.

## Main results

1. **Theorem 1 (exact flux form factor).** The A2g part of the full-minimal-coupling plane-wave
   coupling x̂e^{iky}·p is (e/2m) B_z F(kr) L_z + V₆, with F(kr) = 2J₁(kr)/(kr). V₆ holds the
   m = ±6 Bessel harmonics. F is the disk average of e^{iky}. So the circulation ∮A·dl replaces the
   magnetic-dipole flux B_z πr². The MD run subtracts exactly the F = 1 term.
2. **Corollary 2 (no-go).** In any D6h-symmetric linear-response calculation (exact or adiabatic
   TDDFT), L_z − L_z^MD comes only from [F(kr) − 1] L_z ≈ −(k²r²/8) L_z plus V₆. The electric
   quadrupole (E2g), the electric dipole (E1u) and all even orders in k contribute **exactly zero**.
   So "electric-quadrupole selectivity" cannot be the explanation in an exact D6h calculation.
3. **Theorem 3 (final states).** β_xz and L_z^MD are both carried only by A2g C 1s → σ* states.
   The virtuals are a2g, b2u, e1u, e2g: the tangential C 2p set. The x-dipole spectrum also contains
   1s → σ*(a1g, b1u) (radial) states, which are L_z-dark. π* states are dark for both.
4. **Localized-core reduction (Props. 4–5, Thm. 6).** Because L_z φ_1s,a = −iR_C ∂_t φ_1s,a exactly,
   the core-channel β_xz equals (F(kR_C) − 1)(1 + μ/R_C²) times the MD angular spectrum, which is about
   −0.5 % in 270–290 eV. The only state dependence is an on-site 1s → d_rt term, bounded by
   |δ_n| ≤ 0.1417/λ_n (λ_n in bohr). So exact D6h physics predicts nearly equal weight at 278 and 290 eV.
5. **Comparison with Fig. 6 (by eye).** The published FMC−MD signal is ≥ 3.5× larger than predicted
   and does not share the L_z^MD envelope. Its 290/278 contrast (≥ 2.7) would need an on-site d_rt
   amplitude equal to the p_t amplitude within 0.36 bohr of the C nucleus. We judge this implausible.
   The leading explanation is a **D6h → D2h breaking of the Cartesian grid**. In D2h, L_z and the k¹
   quadrupole Q_xy are both B1g, so an O(k) leak opens. **A 90° rotation test**, ω-scaling, envelope and
   phase checks, and grid refinement can decide this (proof.md §7).

## Files

- `proof.md` — statements, proofs, sources (with verified quotes and constants), comparison, open gaps.
- `verify_all.py` — standalone, zero-network, single-threaded, stdlib-only. It uses exact
  Fraction/Q(√3) algebra and rational interval arithmetic. It runs 18 checks and 13 negative-control
  mutations, and each mutation must fail at least one check.
- `verification_output.txt` — exact stdout of the command below.

## Reproduce

```
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py
```

Exit code 0. Run time about 1 minute on a laptop. Output is byte-identical between runs.

## Open gaps

- No re-run of the Octopus calculation. The Fig. 6 numbers are visual estimates with wide intervals.
- Proposition 5 uses a one-centre model with a common radial factor. Its conclusion is a condition on λ_n.
- The mediant bound needs non-negative line shapes. Bonafé's post-processing is not given in the main text.
- Hypotheses H1–H3 (proof.md §7) are untested here.
