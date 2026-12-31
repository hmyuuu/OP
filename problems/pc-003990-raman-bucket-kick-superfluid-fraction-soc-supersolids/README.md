# PC-3990 (PC-003990) — Partial Result

**Problem:** Direct proof of superfluidity and measurement of the superfluid fraction in spin-orbit-coupled supersolids.
**Card:** https://openrsi.foundation/openrsi-physics/commons/p/PC-003990/
**Contributor:** Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver
**Claim type:** **Partial Result.** This is theory: a protocol, exact identities, and closed-form leading-order predictions. It contains no experimental data.
**Revision:** this version corrects the static pin calculation and the stripe-drift law `R`, and credits the two-fraction structure to Poli, Martone, Stringari and Recati, arXiv:2604.01751. See `REVISION_REPLY.md`.

## What is proposed
The proposal is a **"Raman-bucket" momentum-kick protocol** for Raman-SOC stripe supersolids:

1. Give the whole cloud a small spin-independent impulse `ħκ` along the stripe direction x.
2. Measure the bare (lab-frame) momentum `⟨P_lab(t)⟩`, either by spin-resolved TOF or as the centre-of-mass velocity. Use a window that is long compared with the Raman/spin gap time and short compared with the trap period.
3. The Raman field takes up momentum through spin flips, each transferring `2ħk_R`. The superfluid part keeps its momentum. The plateau `⟨P_lab⟩/(Nħκ)` is a superfluid fraction. Which one depends on whether the stripes can slide.

This measures a momentum response directly. It is not a collective-mode frequency.

A stripe supersolid has **two** x-superfluid fractions (already contained in arXiv:2604.01751), and the protocol measures both:

* `f_π` holds when the stripes can slide freely, so the canonical momentum is conserved. It is the plateau of the free kick (P1).
* `f_L` (Leggett) holds when the stripes are held at rest relative to the Raman beams. A weak lattice at rest, with its minima on the density maxima (P2), gives the plateau `f_L(V_0)`, which tends to `f_L` as `V_0 → 0`. A plateau that persists through a container at rest is the direct superfluidity test.
* The exact relation `f_L = f_π − R²/(m μ_c)` connects them. `R` is the stripe drift velocity per unit kick velocity, which is measurable with Bragg phase. `μ_c` is the crystal mobility. The exact relation `(1−R)²/(m μ_c) = 2E_R χ_M − (1−f_π)` replaces `μ_c` by the measurable spin susceptibility `χ_M`.

## Main results
| Result | Content | Status |
|---|---|---|
| Thm 1 | A common twist `e^{iqx}` = a boost plus a detuning shift `δ → δ − 2ħk_Rq/m` | exact, machine-checked |
| Thm 2 | `f_L = f_π − R²/(m μ_c) ≤ f_π`, with the stripe drift as the Lagrange multiplier | exact (Schur complement), machine-checked; equivalent to arXiv:2604.01751, Eqs. 8–11 |
| Thm 2′ | `f_L`, `f_π`, `R`, `μ_c` from three static responses; exact link to `χ_M` | exact, machine-checked |
| Lemma 4 | Kick response: `⟨P_lab(t)⟩ = Nħκ Σ w_n cos ω_n t`, `Σ w_n = 1`, with an explicit bound for the plateau window | exact sum rule; elementary bound |
| Thm 3 (corrected) | GP stripe phase with `w = ħΩ_R/4E_R`: `f_π = 1 − a w²`, `R = Γ w²`, `m μ_c = g̃_s − b_π w²`, `f_L = 1 − a w² − Γ²w⁴/(g̃_s − b_π w²)` | coefficients exact (rational identities); remainder `O(w⁴)` is formal |

The closed forms use `g̃_d = G_dd/2E_R` and `g̃_s = G_ss/2E_R`:
`a = (g̃_d²+2g̃_d+g̃_s+2)/(2(1+g̃_d)²(1+g̃_s))`,
`b = g̃_d(1+g̃_d+g̃_s)/(2(1+g̃_d)²(1+g̃_s))`,
`γ = g̃_d(1−g̃_dg̃_s)/(2(1+g̃_d)²(1+g̃_s))`,
`Γ = γ + a g̃_s`, `b_π = b + 2γg̃_s + a g̃_s²`.

The first version used `R = γw²`. That is correct only for `g̃_s → 0`. At `g̃_d = 0.6`, `g̃_s = 0.16`, `Γ/γ = 237/113 ≈ 2.10`.

**Consistency with the literature.** The second-order parts reproduce exactly four results of Martone & Stringari (SciPost Phys. 11, 092 (2021)): the superfluid density (Eq. 60), the magnetic susceptibility (Eq. 54), `k_1` (Eq. 21) and the contrast (Eq. 18).

**Relation to arXiv:2604.01751.** The two-fraction structure and Eq. (2) are **not** new. With `ρ_s/ρ_0 = f_L`, `ρ_fr/ρ_0 = R/(m μ_c)` and `γ_P = 1/R` (their `γ`), their `(ρ_s + ρ_fr/γ_P)/ρ_0` is `f_π`, and Theorem 2 is the same statement. At their Fig. 3 parameters we get 0.822, 0.414 and 24.4 (converged), against their 0.82, 0.42 and 24.2. With harmonics up to `±3k_1` we reproduce every printed digit.

**What this work adds** (as far as our literature search shows):
1. A short derivation of the structure from one constrained energy.
2. The exact relation between `f_π`, `R`, `μ_c` and `χ_M`. Their paper gives an `Ω_R → 0` relation.
3. Closed-form weak-coupling expressions for `R` and `μ_c`, i.e. for `1/γ_P` and `ρ_fr`. They include the crystal term `Γ²w⁴/(g̃_s − b_π w²)`, which is of the same order as `a w²` for small `g_ss`. At the stripe/plane-wave point with `g̃_s → 0`, its share relative to the `a w²` term is exactly `1/((1+g̃_d)(g̃_d²+2g̃_d+2))`.
4. The kick protocol, with its sum-rule justification: free stripes give `f_π`, pinned stripes give `f_L`.

## Numerical evidence
* Certified (interval Newton, in the verifier): `f_L`, `f_π`, `R` and `m μ_c` of the GP functional truncated at `±9k_1`. `R/(Γw²) → 1` as `w → 0`.
* Certified static pin, attractive at the density maximum (`g̃_d = 0.2`, `g̃_s = 0.01`, `w² = 0.08`): `f_L(V_0)` = 0.9200, 0.9221, 0.9222 at `|V_0|` = 0, 0.01, 0.02.
* Real-time GP (floating point), small kick, window up to `12000 ħ/2E_R`: pinned plateaus 0.9221 and 0.9223, in agreement with the static values. The free plateau is 0.9328 (`f_π = 0.9327`), and the stripe drift equals `R = 0.0060`.
* The first version reported a discrepancy at finite pin depth and a soft-mode hypothesis. Both came from a pin placed on a density minimum in two static scripts. They are withdrawn (proof.md §6c).

## Expected signals (certified GP; leading order in brackets)
* `G_dd = 1.2E_R`, `G_ss = 0.32E_R`, `w² = 0.3`: `f_π = 0.804` (0.812), `f_L = 0.778` (0.777), split 0.026 (0.036), `R = 0.047` (0.057). The Leggett density bound is 0.94.
* `G_dd = 0.4E_R`, `G_ss = 0.02E_R`, `w² = 0.08`: `f_π = 0.933` (0.933), `f_L = 0.920` (0.921), split 0.0127 (0.0118), `R = 0.0060` (0.0062).
* ⁸⁷Rb-like `g_ss/g_dd`: `1 − f ≲ 0.5%`, which is probably too small. A large `g_ss` is needed.

## Open gaps
There is no experiment. Thm 3 is formal perturbation theory with no rigorous remainder bound. The GP enclosures are rigorous only for the truncated functional. Everything is mean field at `T = 0`. Trap-averaging (a local-density approximation) and free stripe sliding in a harmonic trap are assumed, not proven. P2 needs a window longer than the pinned-crystal period (tens of ms in the example) and shorter than the trap period. No detailed design is given for a uniform spin-independent impulse. Details are in proof.md §8.

## Files
* `proof.md` — statements, proofs, derivations, numerics, protocol, gaps.
* `verify_all.py` — stdlib-only exact and interval-arithmetic verifier: 45 checks and 23 negative controls (about 7 s).
* `verification_output.txt` — the exact stdout of
  `OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py` (exit code 0).
* `scratch/` — supporting numerics (numpy, scipy; `pert.py` needs sympy). Run inside `scratch/`. Real-time runs: `python3 rt.py V0 T dt stripes kappa points_per_stripe`, for example `rt.py 0.01 12000 0.02 1 0.002 16` (one stripe period, small kick) and `rt.py 0.01 4000 0.02 32 0 16` (32-stripe ring, one winding).
* `REVISION_REPLY.md` — reply to the review of issue #15890.
