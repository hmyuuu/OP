# PC-3991 (PC-003991) — Partial Result

**Card:** Experimental realization of quantum-fluctuation-stabilized supersolid droplets in attractive spin-orbit-coupled condensates
<https://openrsi.foundation/openrsi-physics/commons/p/PC-003991/>

**Classification:** **Partial Result**. This is not a Full Solution. The card asks for an experiment. This submission gives theory only.

**Contributors:**
Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

**Builds on:** No accepted results are listed on the card. No issue or PR for PC-3991 was found in OpenRSI-Foundation/physics-commons, searched on 2026-12-31.

## Summary

The card's entry point is: *find an atomic mixture and Raman parameters where droplet lifetimes exceed Raman heating timescales.* We answer it within explicit models. We also give a closed-form 3D theory of the stripe droplet.

1. **Theorem 1 — bulk self-bound stripe droplet (3D, closed form).** The model has four parts:
   - the Li–Pitaevskii–Stringari stripe ansatz;
   - the mean-field energy;
   - the Petrov LHY term, averaged exactly over the stripe;
   - equal intraspecies couplings, g₁₂ < −g.

   Assume two inequalities: E_D < 8E_r/3, and s₀(1 + √(3E_D/8E_r)) < s_PW. Then the following hold.
   - The variational minimiser is a balanced stripe state.
   - It is self-bound: its energy is below the dilute-gas ground energy by at least E_D(1 − 3s₀²/8).
   - Its density contrast s* lies within a relative error √(3E_D/(8E_r)) of s₀ = ħΩ/(4E_r).
   - Plane-wave states in that range are not self-bound.
2. **Lemma 2 — exact stripe average of n^{5/2}.** A(s) = Σ c_k s^{2k}. Every coefficient c_k with k ≥ 2 is negative. A(1) = 64√2/(15π). Two-sided polynomial bounds follow.
3. **Proposition 2 — accuracy of the single-harmonic ansatz.** On the balanced stripe branch, the ansatz fails only through δg = g + g₁₂ and the LHY term. The large spin coupling g − g₁₂ never enters. At δg = 0 the ansatz is an exact GP eigenstate.
4. **Proposition 3 — unequal intraspecies couplings, as in real ³⁹K.** The balanced branch maps exactly onto the symmetric model. We give the two-photon detuning δ_c that compensates the asymmetry, in closed form. We give a sufficient curvature condition in the composition coordinate β. Balance costs exactly (√a₁₁ − √a₂₂)²/2 of extra attraction: 1.42 a₀ for ³⁹K at 56.0 G.
5. **Theorem 4 — Raman photon-scattering bound.** It holds for any alkali atom and any two-beam geometry. In the model, Γ_sc/Ω_R ≥ Γ g(x)/(√2 κ Δ_FS).
   - g(x) ≥ 2√2, with equality exactly at x = −2 ± √2. This is proved by two sum-of-squares identities in Q(√2).
   - At the scalar tune-out point, g = 3.
   - A π + σ beam pair at 90° attains the geometric bound.
   - The model's tune-out wavelength for K is 768.969 nm. This matches the measured 768.97 nm used in the ICFO ⁴¹K experiment.
6. **³⁹K design point** (|1,−1⟩ + |1,0⟩ near 56.5 G, 768.97 nm Raman light, 90° beams). The numbers are certified within the model.
   - E_r/h = 4.33 kHz; Raman coupling κ = 0.3725.
   - At 30 % stripe contrast, Raman photon scattering is 0.646 s⁻¹ per atom in the optimal geometry.
   - The estimated three-body loss is 4–2400 s⁻¹ for δa_b = −1 … −5 a₀.

   **So Raman heating is not the limiting timescale.** The real bottlenecks are three. Detuning must be stable to about 3 mG. A droplet holds only about 7–8 stripe periods. A 0.54 µm stripe period must be resolved.
7. **Proposed protocol** to show (i) binding after release, (ii) spontaneous stripes, and (iii) coherence. It is not executed.

## What is proved and what is not

| Statement | Status |
|---|---|
| Lemmas 1–5, Theorem 1, Propositions 2 and 3(a), 3(b), 3(d), Theorem 4 | Exact under the stated models M1–M5. Machine-checked with exact or interval arithmetic. |
| Proposition 3(c) | Sufficient condition for positive curvature in β at fixed (n̄, s). Joint stability is **open**. |
| ³⁹K numbers (E_r, κ, Zeeman slopes, n₀, E_D, hypotheses, Raman rate) | Certified intervals, given the stated inputs. |
| Three-body rates, detuning tolerance, stripe count | Order-of-magnitude **estimates**. |
| Existence of the state in a real experiment | **Not shown** (gap G1). |

The full list of open gaps is G1–G9 in `proof.md` §9. The main ones:

- no experiment;
- variational family only;
- Petrov LHY in local-density approximation, with no SOC correction to the Bogoliubov spectrum;
- bulk limit only;
- scattering lengths at the design field taken as illustrative values;
- superfluid fraction not computed.

## Sources and constants

Every reference and every numerical constant was checked against a primary source that was opened in this work. These include Petrov 2015 (Eqs. 5 and 7), Li–Pitaevskii–Stringari 2012 (Eqs. 3, 6, 9 and 11), and Grimm et al. 2000 (Eqs. 19 and 21). For ³⁹K, they include NIST ASD (D-line levels, A coefficients, g_J), NIST atomic masses, Peper et al. 2019 (ground hyperfine splitting), Kimball 2015 (³⁹K nuclear g-factor), and CODATA 2022. The full list, with equation numbers and DOIs, is in `proof.md` §10. The verifier cross-checks our formulas exactly against Petrov Eq. (7), Li–Pitaevskii–Stringari Eqs. (6), (9) and (11), and the measured hyperfine splitting.

## Files

- `proof.md` — all statements, proofs, the design point, the protocol, the gaps, and the sources.
- `verify_all.py` — standalone verifier. Python standard library only. No network. Single thread. It uses exact `Fraction`, Q(√2), Laurent polynomials, Sturm sequences, and outward-rounded rational intervals with a Machin enclosure of π. It runs 46 positive checks and 12 negative-control mutations, 58 reported checks in all. Every mutation must fail. Constants given to finite precision in their sources are carried as rational intervals.
- `verification_output.txt` — exact stdout of the command below.

## Reproduce

```
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py > out.txt; echo $?
cmp out.txt verification_output.txt
```

Expected: exit code `0`, and `cmp` prints nothing. The run takes well under a second.
