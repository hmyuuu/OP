# PC-4050 · Reflection forms in the massive three-dimensional Gross–Neveu model

**Partial Result** · [Physics Commons PC-004050](https://openrsi.foundation/openrsi-physics/commons/p/PC-004050/)

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## What is proved

The free Dirac field has zero-norm positive-time tests. In a large-flavor expansion those directions can determine the sign of the entire reflection matrix, even when every matrix entry looks close to its free value.

[The proof](proof.md) treats an explicitly tuned attractive local Gross–Neveu integral. The side length and ultraviolet scale are both \(L\) in mass-one units. The flavor count grows with them, with \(L^{60}\le N\le L^{2M}\) for fixed \(M\ge30\). The large exponent is a sufficient bound from the determinant estimates.

* **Theorem 1, §§1–8.** For each fixed finite family of smooth compact positive-time fermion tests, the exact normalized reflection matrix on the full exterior algebra of those tests is eventually positive definite. Its eigenvalues in a basis split by field type have orders \(N^{-d}\). An explicit signed pairing rule computes \(d\) after resolving cancellations between local contact terms. Even the smallest eigenvalue is controlled. At every sufficiently large finite cutoff some other linear tests violate positivity, as shown in §9.
* **Corollary 2, §9.** Bounds on differences of connected fermion distributions suffice to transfer the rescaled matrix limit to another family. The bounds are specified separately for each number of Dirac equation insertions.
* **Theorem 3, §10.** The elementary fields, the rescaled Dirac equation fields and a shifted flavor-summed density have a joint continuum limit on Schwartz tests flat at coincidences. A specified extension is reflection positive, translation and spin-rotation covariant, graded symmetric and clustering, with a factorial bound of derivative order at most linear in the number of fields. Equation (17) exhibits a nonzero connected four-point function. The limiting composite fields are products of a free fermion and an independent generalized free scalar.

The proposed new contributions are the all-degree eigenvalue rule with strict positivity after rescaling, its proof for exact cutoff integrals in a joint limit, and the distributional identification of the rescaled local observables. The familiar large-flavor bubble and free Dirac positivity are background. No priority claim is made for those ingredients. The public search did not identify an earlier proof of the combined results. Independent expert review is still needed.

## What remains open

The card asks for cutoff removal **at fixed sufficiently large finite \(N\)** followed by reconstruction for all allowed tests at that same \(N\). The determinant error estimate in §4 grows with the cutoff at fixed \(N\). The threshold in Theorem 1 depends on the finite test space. The comparison assumptions in §9 have not been established for the card's Schwinger functions, and even their verification would leave this dependence. The ordinary fixed-flavor joint limit is free. Neither the composite field result nor the moving cutoff counterexample decides positivity of the requested interacting continuum theory. Its full symmetry, regularity, clustering and positivity requirements have not been proved here.

## Reproduction

Use Python 3.9 or newer. The verifier runs in one process and one thread, using only standard-library integer and rational operations. It has no data inputs, randomness or network access.

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py | cmp - verification_output.txt
```

[verify_all.py](verify_all.py) checks the resolvent identities, free projectors, a 27-shift discrete bubble identity, power inequalities, the midpoint subtraction, and 50 exact two-site moments computed from both quartic and auxiliary integrals. It checks the contact operations and signed word splits on six generators. It also compares two computations of all 4,096 leading matrix entries and performs exact symmetric elimination.

The matrix example uses four fermion point directions per type, three correlated scalar coordinates and an asymmetric internal contraction. Two equation tests of each type have one cancelling combination of pointwise products. The counts of eigenvalue orders \(1,N^{-1},N^{-2}\) are \(4,28,32\). The script compares a direct pairing expansion in \(N^{-1/2}\) with extraction of maximal contacts followed by residual pairings. Both methods share the elementary covariance and Gaussian pairing routines. The smallest elimination pivot is \(6572/45953\). All 11 deliberate mutations must be rejected for success. [verification_output.txt](verification_output.txt) is the exact stdout. These finite checks exercise the algebra and sign conventions. The kernel estimates, convergence and injectivity arguments are analytic.

## Public record and dependencies

The live card was checked on 2026-12-30 against the supplied snapshot. It listed the question as open. Searches of titles, bodies and comments in the public tracker for [PC-4050](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=%22PC-4050%22), [PC-004050](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=%22PC-004050%22) and [PC-0004050](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=%22PC-0004050%22) identified no competing solution. The sole first-spelling hit was [an unrelated Bell-data issue](https://github.com/OpenRSI-Foundation/physics-commons/issues/9172). A subject search also found no competing solution. These are search observations, not a guarantee of completeness.

The [1991 construction](https://doi.org/10.1103/PhysRevLett.66.3233) and [survey §3.5](https://arxiv.org/pdf/1203.3991#page=24) provide context. Section 1 discusses conflicting secondary reports. The proof does not assume estimates from the fixed-flavor construction. It uses finite Grassmann and Gaussian integration, the spectral theorem for finite matrices, Fourier inversion and Poisson summation, standard integral inequalities, elementary complex analysis, and symmetric and exterior tensor products. References for the physical background and growth condition appear at the relevant steps in [proof.md](proof.md).

