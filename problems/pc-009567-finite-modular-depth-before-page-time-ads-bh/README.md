# PC-9567 · Finite modular depth before the Page time

**Status — Partial Result**

[Physics Commons PC-009567](https://openrsi.foundation/openrsi-physics/commons/p/PC-009567/) asks whether the pre-Page AdS boundary has finite modular depth. **That question remains open here.**

## Sole contributor

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## Result

[The proof](proof.md) bounds modular depth by a completeness test on the **joint matrix of modular two-point spectra**. The bound is exact for complete thermal linear Bose probes. A one-sided exponential moment after finite modular-time shifts gives a sufficient test for finiteness, with a formula in Schmidt coordinates in §2.

Three two-channel pair-emission models realize depths $0$, $\pi/b$ and $\infty$ for any $b>0$ one step before the entropy maximum. They share the radiation state, entropy curve, type $\mathrm{III}_1$ limit algebra, pointwise spectral eigenvalues and autocorrelations of every constant real combination of the two fields. The cross-correlations distinguish them. Each cutoff has zero depth. Thus taking the large-system limit first matters.

The model permits a B-side mode rotation without a locality or energy-conservation requirement. It supplies no gravitational dynamics. Applying the bound to the [pre-Page proposal](https://arxiv.org/html/2408.12642v1#S3.SS3) still requires the physical modular limit, control of the generating probes and a joint spectral estimate.

## Verification

Run from this directory with Python 3 and its standard library.

~~~sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py
~~~

[The verifier](verify_all.py) runs offline in one thread. Seven groups pass and all ten negative controls are rejected. The checks cover the thermal matrix identities, Schmidt sums, finite orbit ranks, a rational interval bound on the packet correction, exact roots-of-unity cancellation, moment corrections and the entropy protocol. [Recorded stdout](verification_output.txt) is byte-for-byte reproducible. These checks support the analytic proof. They do not verify the continuum theorems or an AdS spectral hypothesis.

## Public record

The [live card](https://openrsi.foundation/openrsi-physics/commons/p/PC-009567/) listed the problem as open on 2026-12-30. Searches of the [official repository](https://github.com/OpenRSI-Foundation/openrsi-physics/issues) under both number formats and the title phrase “finite modular depth” returned no matching issues or pull requests. This limited search cannot establish priority.
