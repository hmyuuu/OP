# PC-6220: sharp limits and a stationary test for the temperature of a moving nanosphere

**Card:** PC-6220 (`PC-006220`)
**Result type: PARTIAL RESULT.** The card asks for an experiment. No experiment was done. The card stays open.

**Contributor:** Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## What is shown

A sphere moves at speed v through blackbody radiation at temperature T. Its steady temperature is T̃.

1. **Sharp limits for every passive material and every sphere size (Theorem 1).**
   artanh(v)/(γv) < T̃/T < γ(1+v). Both limits are the best possible.
   The lower limit is stronger than the published T̃ > T/γ. The upper limit is added here.
   A sign rule follows: absorption above ħω ≈ 2.58 kT heats the sphere above the bath, and absorption below it does the opposite (low v).
2. **An exact stationary equivalent (Theorem 2).**
   A sphere at rest, inside black walls at T/[γ(1+v cosθ)], has the same T̃ as the moving sphere.
   Here θ is the angle between v and the photon's direction of travel.
   A few uniform wall zones give strict lower and upper limits on T̃. Two half-spheres are enough for a first test.
   These limits need no optical data of the sample.
3. **A minimum flight path (Theorem 3).** It follows from the number of electrons in the particle. γ cancels.
4. **A concrete target: SiC.** This answers the card's suggested first step for one good material.
   - At v = 0.5 the model gives T̃/T ≈ 1.19 at 150 K, 1.06 at 300 K and 0.97 at 1000 K.
   - The sign changes between 510 K and 530 K.
   - The relaxation time at 300 K is about 0.38 s. The flight path is then about 65 000 km.
   - So a direct laboratory flight is not realistic. The stationary version needs walls at about 365 K and 202 K (T = 300 K, v = 0.5).

## What is exact and what is not

| Item | Status |
|---|---|
| Theorems 1 and 2 | Exact under the assumptions in `proof.md` §0 (Kirchhoff's law, uniform internal temperature, no rotation) |
| Theorem 3 | Exact given the f-sum rule (cited, not proved here) |
| SiC and gold ratios | Interval-certified for the stated optical models. The models are approximate |
| Relaxation times | Interval-certified for the optical model with NIST heat-capacity and density data |
| Gas, stray-light and energy limits | Estimates |

The stationary version tests the radiative balance in a boosted photon field. It does **not** test a body in real motion.
All open gaps are listed in `proof.md` §6.

## Novelty and duplicate check

- A literature search (arXiv and web, 2026-12-31) found no earlier statement of the general window, the zone hierarchy or the path bound. The search was limited, so this is not proof of novelty.
- The live card page listed no accepted result on 2026-12-31.
- **Not completed:** a search of the Physics Commons issue tracker for competing submissions. Do this before any submission.

## Files

- `proof.md`: theorems, proofs, tables, estimates, gaps, sources.
- `verify_all.py`: verifier. Standard library only, no network, one thread, interval arithmetic. It has 40 positive checks and 13 negative controls.
- `verification_output.txt`: its exact output.

Run:

```
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py
```

It takes about 10 s and needs Python 3.8 or newer. It exits 0 only if all positive checks are certified true **and** all negative controls are certified false.
The script checks identities, numbers and grid instances. The general proofs are in `proof.md`.
