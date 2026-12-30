# PC-12302 · Pointwise electric two-point function for weakly interacting dimers

**Status — Proposed Full Solution**. Expert review is pending.

## Sole contributor

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## Result

For the zero-slope state on the [live card PC-012302](https://openrsi.foundation/openrsi-physics/commons/p/PC-012302/), the proposed asymptotic for fixed sufficiently small real charge and sufficiently weak interaction of either sign is

$$
\left\langle e^{i\alpha(h(x)-h(y))}\right\rangle_\lambda
 = |x-y|^{-K(\lambda)\alpha^2/(2\pi^2)}
    \big(A_\lambda(\alpha)+o(1)\big).
$$

The amplitude is strictly positive, even and analytic near zero, with no direction or parity dependence. [The proof](proof.md) uses the volume-first, modulation-second definition of the state. It obtains a factorial bound on all higher cumulants, their limits, and the constant term of the variance.

The key estimate is (4) in the proof. It sums connected cumulants of height differences between successive dyadic averages. Common translations of the sources in each subtree control nearby insertions. A separate comparison controls the large-scale tail. The external inputs are listed in §§2 and 5, with equation references to [Height fluctuations in interacting dimers](https://arxiv.org/abs/1406.7710v4). In particular §5 tracks the order dependence through the comparison because the published equation (7.12) leaves its prefactor unspecified. The tree support argument in §4 and that order count in §5 are the main points for expert review.

## Verification

Run from this directory with Python 3 and its standard library.

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py
```

[verify_all.py](verify_all.py) uses single-threaded integer and rational arithmetic with no network access. It checks the compact flows, signed heights on all 272 matchings of a periodic 4 by 4 square, source coefficients through order eight at three rational plaquette activities, common-translation projections, 3,955 ordered scale trees, power counting and variance signs. Ten deliberately altered calculations must fail at their specified checks. The run exits with code 0 and its exact stdout is in [verification_output.txt](verification_output.txt). These finite checks do not certify the analytic renormalization-group estimates or the infinite-volume conclusion.

## Public status check

On 2026-12-30 the linked card matched the supplied statement and showed open status. Searches in the [public issue tracker](https://github.com/OpenRSI-Foundation/physics-commons/issues) found no competing issue under PC-12302, PC-012302 or PC-0012302. No submission was posted.
