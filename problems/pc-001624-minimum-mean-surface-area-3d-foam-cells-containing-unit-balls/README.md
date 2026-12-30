# PC-1624 · Unequal cells on a close packing and a lower bound for arbitrary foams

**Partial Result** for [Physics Commons PC-001624](https://openrsi.foundation/openrsi-physics/commons/p/PC-001624/). The exact infimum, its attainment and the geometry of any minimizers remain open.

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

Let $\sigma$ be the infimum of the stipulated lower mean of clipped perimeters. The bounds proved here are

$$
\boxed{15.607283309475 < \sigma < 16.949764163673.}
$$

* **Upper bound.** The construction keeps the centers of a face-centered cubic packing fixed. It changes the interfaces around the octahedral holes, giving some cells more space than others. The four positions in a period have three different volumes. The certified mean is in $[16.949764163672,16.949764163673]$. This improves on the numerical value 16.95753 [reported at the end of §1 of the posing paper](https://arxiv.org/pdf/1111.3092#page=4) by more than 0.007765836327. The comparison uses that printed number only.
* **Lower bound.** A direction-dependent radial flux at each ball gives a certificate for arbitrary finite-perimeter cells. Its strongest constant uses the [local annulus inequality, Remark 4, equation (L12)](https://arxiv.org/pdf/1110.0402#page=5). A separate elementary packing estimate gives a bound above 15.135819644878 without that theorem.
* **Reduction.** The same infimum results from arbitrary finite clusters charged for their exterior interface and from cubic-periodic tilings with multiple cells per period. A cube-size estimate in the proof gives a rate of convergence uniform over the original class.

## Reproduction

Read [proof.md](proof.md) for definitions, the construction, the proofs, external inputs and the precise scope of verification. [verify_all.py](verify_all.py) contains the full rational mesh, including the connectivity rule. It uses Python 3.9+ standard-library integer and rational arithmetic in a single process. It needs no data files, network, optimizer or random seed.

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py
```

The expected stdout is [verification_output.txt](verification_output.txt). To compare without creating another file, in a shell with pipe failure propagation enabled, run

```sh
set -o pipefail
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py | cmp - verification_output.txt
```

Nine deliberately corrupted cases must be rejected. The finite checks cover the two polynomial expansions, constants, mesh incidence, orientation, volume, obstacle clearance and area enclosures. The analytic arguments and cited theorems require mathematical review.

## Public context

The [live card](https://openrsi.foundation/openrsi-physics/commons/p/PC-001624/) matched the supplied statement on 2026-12-30. A read-only search of the [public tracker](https://github.com/OpenRSI-Foundation/physics-commons/issues) under PC-1624, PC-001624, PC-0001624 and the foam title phrase found no competing submission for this card. [Issue 3485](https://github.com/OpenRSI-Foundation/physics-commons/issues/3485) concerns PC-90124 and references issue number 1624. This search cannot establish priority exhaustively.
