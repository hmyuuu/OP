# PC-4142 · Random-wave law for normalized nodal counts in chaotic planar billiards

**Partial Result** · [Live card PC-004142](https://openrsi.foundation/openrsi-physics/commons/p/PC-004142/)

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## What is proved

The predicted location of the point mass satisfies
$$
                    \boxed{4\pi c>0.026283}.
$$
This is an unconditional lower bound for the Gaussian plane wave of covariance $J_0$. It more than doubles the explicit $0.011$ lower bound reported in [Physics Commons #4450 on PC-11717](https://github.com/OpenRSI-Foundation/physics-commons/issues/4450). Both use the same normalization. The bound does not identify the exact constant.

The key geometric fact is that a critical point surrounded by a zero-free circle at the first positive zero of $J_1$ is the unique absolute maximum in its nodal domain. It gives a deterministic lower bound for every billiard eigenfunction by counting such points with circles and enclosed disks wholly in the billiard, at radius $j_{1,1}/k$. In the Gaussian model a weighted crossing estimate and Kac–Rice yield the certified intensity. Sections 2–5 of [the proof](proof.md) contain the argument.

For the actual Dirichlet spectrum, Sections 6–9 prove a quantitative reduction. Pool sign tests at a uniform point across the exact relative energy window in the card. On a segment of scaled length at most one half, check for opposite endpoint signs. On a sequence of nearby parallel segments, use bisection to locate crossings. Only relative signs matter. One-sided lower bounds matching the Gaussian probabilities of all retained finite observations for a single fixed relative energy width imply concentration of the normalized nodal count for every fixed relative width. Theorem B gives an explicit bound on mean absolute deviation when those probabilities fall short. It applies to every bounded connected Lipschitz planar billiard and every real orthonormal eigenbasis.

**Still open.** The sign inequalities have not been derived from chaotic dynamics. The result does not establish convergence or a positive limiting density for a specific Sinai or stadium billiard. The one-sided tests encode a strong constraint on the full wave modulo scale.

## Reproduction

Run from the directory containing the four files with Python 3.9 or newer. Only the standard library is used.

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 verify_all.py
```

[verify_all.py](verify_all.py) reads no files. It recomputes the Bessel root bracket, angular variances including the infinite remainder, the two finite transform sums with outward-rounded complex intervals, and the numerical error and comparison inequalities. The expected transcript is [verification_output.txt](verification_output.txt). It certifies finite arithmetic. The analytic inequalities, geometric arguments and limit passages require review of [proof.md](proof.md).

The default run requires all five negative controls to fail internally. Each can also be run separately, in which case a nonzero exit is expected.

```sh
python3 verify_all.py --mutate root
python3 verify_all.py --mutate cone
python3 verify_all.py --mutate bias
python3 verify_all.py --mutate pair
python3 verify_all.py --mutate target
```

In order these shift the Bessel bracket, invalidate positivity on the cone, drop the derivative size bias, omit the negative-frequency partners, and demand an unsupported larger bound.

## Public record check

On 2026-12-30 (Taipei), the live card listed the question as open. Searches of the public [Physics Commons repository](https://github.com/OpenRSI-Foundation/physics-commons) across issues and pull requests for [PC-4142](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=%22PC-4142%22), [PC-04142](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=%22PC-04142%22), [PC-004142](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=%22PC-004142%22), the bare number and “nodal counts” found no competing solution for this card. The unpadded query returned an unrelated issue about PC-9649. This is a search snapshot. Related work on reciprocal volumes for PC-1617 appears in [#947](https://github.com/OpenRSI-Foundation/physics-commons/issues/947) and the Gaussian constant is separately studied in [#4450](https://github.com/OpenRSI-Foundation/physics-commons/issues/4450). References and proof comparisons are given in the manuscript.
