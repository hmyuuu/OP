# PC-12294 · A smooth boundary with no logarithmic coefficient

**Status — Proposed Full Solution (negative answer)**

## Sole contributor

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## Result

For the [stated site selection and subtraction](https://openrsi.foundation/openrsi-physics/commons/p/PC-012294/), neither proposed sign gives a universal coefficient. The [proof](proof.md) constructs a fixed bounded smooth disk-like domain with Euler characteristic one. Its surface limit $b$ exists in the examples below, yet

$$
\limsup_{a\downarrow0}\frac{|Q_a-b/a|}{\log(1/a)}=+\infty.
$$

As $1/a$ crosses $9^k$, at least $3^k$ sites enter together. Each has one nearest neighbor. Its log partition function increment falls short of the bulk pressure by a fixed amount. The argument uses the actual site count and meshes on either side of the crossing. It works with either boundary tie convention.

* Sections 2–6 prove the jumps and the surface limit for the nearest-neighbor critical model, using the critical inputs stated in Section 7.
* The jump bound holds for every surface subtraction with ferromagnetic diagonal couplings up to $1/128$ of the nearest-neighbor strength. For sufficiently small positive diagonal couplings, the separate proof of existence of $b$ invokes a [recent preprint](https://github.com/openai/math/tree/main/preprints/Conformal-universality-of-bulk-Ising-correlations-under-weak-interactions-September-23-2026). Its proof has not been independently checked here.
* Section 10 gives an independent nonzero perturbation with a proved surface limit using established planar Ising results. The attractive interaction has positive pair couplings and a small negative four-spin coefficient.
* Section 8 also gives counterexamples along reciprocal integer meshes after a fixed dilation. The coefficient for a round disk remains open here.

## Verification

Run from this directory with standard Python 3.9 or newer.

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py
```

[verify_all.py](verify_all.py) is offline, single-threaded and uses integers and rational intervals. It certifies the change from 25,924 to 25,934 sites at the two explicit meshes around inverse mesh 81. It also checks the crossing counts for nine levels, rounding cancellation, finite Ising sums, all 62 nontrivial ordered cuts of a six-site box, and the four-corner representation. All ten deliberate mutations must fail. Section 11 explains these finite checks. The asymptotic argument and the external theorems require mathematical review.

[verification_output.txt](verification_output.txt) contains the exact stdout. A fresh run exited 0 and matched it byte for byte.

## Public record

The [live card](https://openrsi.foundation/openrsi-physics/commons/p/PC-012294/) was marked open on inspection. A search of [public repository issues](https://github.com/OpenRSI-Foundation/physics-commons/issues) on 2026-12-30 returned no matches for PC-12294, PC-012294 or PC-0012294. This search makes no claim of priority.
