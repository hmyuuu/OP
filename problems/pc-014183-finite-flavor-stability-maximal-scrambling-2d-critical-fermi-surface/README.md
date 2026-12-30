# PC-14183 · Finite-flavor stability of maximal scrambling

**Status — Partial Result**

**Sole contributor**

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## Result

The [live problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-014183/) asks about the thermally regulated squared fermion anticommutator. The [source paper](https://arxiv.org/pdf/2202.01845) uses the retarded ladder to obtain a dispersion and the regular four-point function to extract the maximal pole. These observables have different thermal factors.

* For the exact charged-fermion traces, a positive thermal convolution and a finite-window inequality constrain the square without a large-flavor expansion. A pure maximal term in the convolution cancels from the bound on the square.
* For a specified continuum two-patch ladder, keeping the sample-dependent bubble, rainbow self-energy, rung and box, the zero-regulator limit at fixed flavor number rescales the inverse pole length by $A=M^{-1}\operatorname{Tr} W^{2/3}$, with $W$ the normalized Yukawa Gram matrix. Complex Hermitian Gaussian couplings give a mean relative shift $-M/(9N^2)+O(N^{-2})$ at fixed positive $M/N$.
* In that ladder, a certified strict slope inequality yields an open range of rays with temporal coefficient $2\pi k_B T/\hbar$ in the thermally convolved response. The underlying retarded response is exponentially smaller there. The proof gives its pointwise saddle asymptotic near the transition and treats the difference between averaging at fixed flavor number and on logarithmic time scales.

**Open gap.** The calculation leaves out other irreducible diagrams, the transverse inversion for a local probe, and the comparison to the actual charge-resolved square through the pre-saturation window. The calculated bias belongs to the retained diagrams. The full finite-flavor conjecture remains open.

See [proof.md](proof.md), especially Sections 2, 4–7 and 9. The public card was marked open on 2026-12-30. Searches of issues in [physics-commons](https://github.com/OpenRSI-Foundation/physics-commons/issues) and [openrsi-physics](https://github.com/OpenRSI-Foundation/openrsi-physics/issues) under PC-14183, PC-014183 and PC-0014183 returned no matches. These searches cannot establish priority.

## Verification

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py
```

[verify_all.py](verify_all.py) runs offline in a single process and thread using standard-library integers and fractions. It checks the continuum form bounds using 1,536 cells and analytical tails, the Gaussian trial inequality, Wick contractions through fourth order, and exact examples of the thermal and matrix identities. The modified form lower bound exceeds 0.018 before the perturbation allowance. All nine negative controls must fail their targeted checks.

The recorded run exited with code 0. [verification_output.txt](verification_output.txt) contains the exact stdout. The verifier checks the arithmetic in the proof. The analytic arguments and the scope of the physical approximation require expert review.

