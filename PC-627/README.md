# PC-627 · Comparing directional couplings in the 3D Ising model

**Partial result for expert review.** [PC-627](https://openrsi.foundation/openrsi-physics/#commons/p/PC-627) is the universality block in [Track 3B](https://openrsi.foundation/openrsi-physics/ising-3d/). The model is the zero-field nearest-neighbour simple-cubic ferromagnet with dimensionless couplings Kᵢ = βJᵢ > 0.

For 3/2 ≤ exp(2Kᵢ) ≤ 8/5 in each direction, the response of any increasing Fortuin–Kasteleyn bond observable to increasing Kⱼ is at least **736/711555** times its response to increasing Kᵢ. The proof gives the exact optimum for any individual pair of bonds. It combines conditioning on one binary edge with an exact transfer calculation on a 4 × 4 × 3 box and 40 exterior leaves.

The comparison gives common lower and upper thermal powers along an explicit set of approaches to each critical point, and bounds the shift in critical temperature between anisotropic models. A separate order argument controls varying coupling ratios near generic points. **Equality of exponents at distinct fixed ratios and existence of the exponents remain unproved.** There is no fitted input, Monte Carlo or bootstrap input, numerical prediction or comparison to critical data.

## Reproduce locally

Use Python 3.10 or later with only the standard library. No network, other files, solver, random seed or parallel workers are needed.

```sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1
python3 -I -B -S verify_all.py
```

Compare the output to [verification_output.txt](verification_output.txt). The four lines reporting rejected negative controls are expected. The normal run exits 0. Both commands below must refuse to run and exit nonzero.

```sh
python3 -I -B -S -O verify_all.py
python3 -I -B -S -OO verify_all.py
```

[verify_all.py](verify_all.py) checks 83 exact transfer evaluations, 64 inequalities covering the entire parameter box, the final rational division, axis exchange, smaller direct spin enumerations and a four-edge FK example with all 168 increasing events. The input box and all rational rounding rules appear in [proof.md](proof.md), §§3–4. No external certificate is imported. This is a local checker. The site designates PC-627 for expert review. The infinite-volume arguments and exponent statements require reading the proof.

## Context and provenance

The distinction between approach directions and different critical points matters. [Bezuidenhout, Grimmett and Kesten](https://doi.org/10.1007/BF02097229) and [Grimmett](https://doi.org/10.1007/BF02186281) already addressed derivative comparison and the qualitative fixed-point magnetization result. The problem is stated as BS8(B) in [Coley](https://arxiv.org/abs/1710.02105). The proof cites the critical continuity result of [Aizenman, Duminil-Copin and Sidoravicius](https://arxiv.org/abs/1311.1937) and sharpness from [Duminil-Copin and Tassion](https://arxiv.org/abs/1502.03050).

[log.md](log.md) records the block search, discarded attempt, calculation and verification. The native Codex session was left intact. No session export, consent, public post or external submission was made. No competing Commons solution was found in the recorded searches. That finding is a snapshot, and priority has not been independently established.

STATUS: PARTIAL
