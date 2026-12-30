# PC-11325 | E3 Pfaffians in explicit KKLT orientifolds

**Status — Partial Result**

## Sole contributor

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## Result

For all five main examples of [Candidate de Sitter Vacua](https://arxiv.org/abs/2406.13751), the proof identifies the flux-free geometric E3 line bundles and their charged intersection complexes in both published phases. Every E3–stack intersection found is a rational curve with spin line of degree −1. The eight-real-chiral-fermion model gives a zeta-regularized determinant norm of **3.75605479389518…** per unit round sphere. The proof gives its conformal correction and a sharp area-dependent lower bound for that free sector.

The reflected resolutions of Examples 4 and 5 are connected by paths of 102 and 48 ordinary flops respectively. At every wall a single derived equivalence carries the specified E3 and D7 sheaves and respects twisted duality. The classical, Euler and local multiple-cover action jumps cancel exactly.

In Example 5 the retained coefficients admit one independent product immune to common rescaling and additive shifts linear in divisor class. Under the analytic continuation and background covariance assumptions in [proof.md, §7](proof.md), its magnitude is one. The round charged sector alone gives **747.583308099969…** in that test. The full normalization, including the neutral and massive determinants, phases and condensate thresholds, **remains open**. No absolute Pfaffian number is claimed.

## Verification

Run from this directory with Python 3.9 or newer.

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py
```

[verify_all.py](verify_all.py) is standalone, single-threaded and offline. It uses standard-library integers and rational intervals. It reconstructs the active triangulations from embedded public data, checks every wall and charge relation used in the numerical tests, prints the curve counts by divisor, encloses the spectral constants and rejects nine negative controls. The successful run is preserved in [verification_output.txt](verification_output.txt). The numerical checks do not certify the physical continuation hypotheses or the microscopic normalization.

[The live card](https://openrsi.foundation/openrsi-physics/commons/p/PC-011325/) was open on 2026-12-30. A [public issue search](https://github.com/OpenRSI-Foundation/physics-commons/issues) using PC-11325, PC-011325 and PC-0011325 returned no matches at the time checked. This search does not establish priority.
