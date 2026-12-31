# PC-3990 (PC-003990) — Partial Result

**Problem:** Direct proof of superfluidity and measurement of the superfluid fraction in spin-orbit-coupled supersolids.
**Card:** https://openrsi.foundation/openrsi-physics/commons/p/PC-003990/
**Contributor:** Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver
**Claim type:** **Partial Result.** This is theory: a protocol, exact identities, and a new closed-form leading-order prediction. It contains no experimental data.

## What is proposed
The proposal is a **"Raman-bucket" momentum-kick protocol** for Raman-SOC stripe supersolids:

1. Give the whole cloud a small spin-independent impulse `ħκ` along the stripe direction x.
2. Measure the bare (lab-frame) momentum `⟨P_lab(t)⟩`, either by spin-resolved TOF or as the centre-of-mass velocity. Use a window that is long compared with the Raman/spin gap time and short compared with the trap period.
3. The Raman field takes up momentum through spin flips, each transferring `2ħk_R`. The superfluid part keeps its momentum. The plateau `⟨P_lab⟩/(Nħκ)` is the superfluid fraction.

This measures a momentum response directly. It is not a collective-mode frequency.

The analysis shows that a stripe supersolid has **two** x-superfluid fractions, and the protocol measures both:

* `f_π` holds when the stripes can slide freely, so the canonical momentum is conserved. It is the plateau of the free kick (P1).
* `f_L` (Leggett) holds when the stripes are held at rest relative to the Raman beams. It is the plateau with a weak pinning lattice at rest (P2), as `V_0 → 0`. A plateau that persists through a container at rest is the direct superfluidity test.
* The exact relation `f_L = f_π − R²/(m μ_c)` connects them. `R` is the stripe drift velocity per unit kick velocity, which is measurable with Bragg phase. `μ_c` is the crystal mobility, which follows from the static spin susceptibility.

## Main results
| Result | Content | Status |
|---|---|---|
| Thm 1 | A common twist `e^{iqx}` = a boost plus a detuning shift `δ → δ − 2ħk_Rq/m` | exact, machine-checked |
| Thm 2 | `f_L = f_π − R²/(m μ_c) ≤ f_π`, with the stripe drift as the Lagrange multiplier | exact (Schur complement), machine-checked |
| Lemma 4 | Kick response: `⟨P_lab(t)⟩ = Nħκ Σ w_n cos ω_n t`, `Σ w_n = 1`, with an explicit bound for the plateau window | exact sum rule; elementary bound |
| Thm 3 | GP stripe phase with `w = ħΩ_R/4E_R`: `f_π = 1 − a w²`, `R = γ w²`, `m μ_c = g̃_s − b w²`, `f_L = 1 − a w² − γ²w⁴/(g̃_s − b w²)` | coefficients exact (rational identities); remainder `O(w⁴)` is formal |

The closed forms use `g̃_d = G_dd/2E_R` and `g̃_s = G_ss/2E_R`:
`a = (g̃_d²+2g̃_d+g̃_s+2)/(2(1+g̃_d)²(1+g̃_s))`,
`b = g̃_d(1+g̃_d+g̃_s)/(2(1+g̃_d)²(1+g̃_s))`,
`γ = g̃_d(1−g̃_dg̃_s)/(2(1+g̃_d)²(1+g̃_s))`.

**Consistency with the literature.** The second-order parts reproduce exactly four results of Martone & Stringari (SciPost Phys. 11, 092 (2021)): the superfluid density (Eq. 60), the magnetic susceptibility (Eq. 54), `k_1` (Eq. 21) and the contrast (Eq. 18).

**What is new.** First, the two-fraction structure and its exact relation. Second, the resummed crystal-channel term `γ²w⁴/(g̃_s − b w²)`. For small `g_ss` this term is the same order as the second-order term. At the stripe/plane-wave point with `g̃_s → 0`, its share relative to the `a w²` term is exactly `1/((1+g̃_d)(g̃_d²+2g̃_d+2))`. Third, the kick protocol, with its sum-rule justification.

## Numerical evidence (floating point; not part of the certified verifier)
* Brute-force GP minimization (Fourier modes up to ±9k) matches Eq. (5) to 5 digits when `w` is small, including cases where the crystal term is visible.
* Real-time GP in a ring with 32 stripes (`g̃_d = 0.2`, `g̃_s = 0.01`, `w² = 0.08`):
  * free kick plateau **0.9320**, against GP `f_π = 0.9327`;
  * weak-pin plateau **0.920**, against GP `f_L = 0.9200`; with the pin, the stripe drift falls from 0.006 to about 0.
* Unresolved: at finite pin depth, the pinned plateau does not follow the static `f_L(V_0)` (proof.md §6c).
* The scripts are in `scratch/` (`gpnum.py`, `gpnum2.py`, `rt.py`, `pinschur.py`, `pinstatic.py`; they need numpy and scipy).

## Expected signals (leading order; verifier section E)
* `G_dd = 1.2E_R`, `G_ss = 0.32E_R`, `w² = 0.3`: `f_π ≈ 0.81` and `f_L ≈ 0.81`. GP gives 0.80 and 0.78. The Leggett density bound is 0.94.
* `G_dd = 0.4E_R`, `G_ss = 0.02E_R`, `w² = 0.08`: `f_π = 0.933`, `f_L = 0.924`, `R = 0.0055`.
* ⁸⁷Rb-like `g_ss/g_dd`: `1 − f ≲ 0.5%`, which is probably too small. A large `g_ss` is needed.

## Open gaps
There is no experiment. Thm 3 is formal perturbation theory with no rigorous remainder bound. Everything is mean field at `T = 0`. Trap-averaging (a local-density approximation) and free stripe sliding in a harmonic trap are assumed, not proven. The finite-pin dynamics in P2 are unresolved. No detailed design is given for a uniform spin-independent impulse. Details are in proof.md §8.

## Files
* `proof.md` — statements, proofs, derivations, numerics, protocol, gaps.
* `verify_all.py` — stdlib-only exact verifier: 22 checks and 12 negative controls.
* `verification_output.txt` — the exact stdout of
  `OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py` (exit code 0).
