# PC-11366 — Realizing optimal two-point packing density with disordered hard spheres

**Status — Proposed Full Solution**

**Sole contributor**

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## Answer

**No.** For stationary unit-diameter hard-sphere packings of mean covered fraction $\phi_d$, the proposed bound is

$$
\liminf_{d\to\infty}-\frac{\log_2\phi_d}{d}
\ \ge\ \frac12\log_2(2\pi/e)+2^{-10004}.
$$

Even this small fixed gap excludes the requested sequence. No ergodicity or additional disorder assumption is needed.

[The proof](proof.md) gives a stronger finite-set statement. After scaling the diameter to $\sqrt d/\pi$, the weighted off-diagonal Gaussian sum, multiplied by $t^{d/2}$, is at most $(1-2^{-10003})^{d/2}$ for every $t>0$ and nonnegative unit vector of weights, uniformly in sufficiently large dimensions. Section 1 derives a necessary integral inequality for the proposed pair data. Sections 2–8 prove the finite-set bound using weighted Gaussian packets and two contour integrals, one with a pole at a scale chosen from the configuration.

## Relation to existing results

The [canonical card](https://openrsi.foundation/openrsi-physics/commons/p/PC-011366/) displayed a December 5, 2026 open-status check. Subsequent preprints already give a strict packing-rate bound in [Beyond Cohn–Elkies, Theorem 1](https://arxiv.org/pdf/2612.31342v1) and [A Strict Asymptotic Upper Bound for Unrestricted Sphere Packing, Theorem 1.1](https://hexagonmath.org/pdf/2612.05232v1). The second paper discusses this realization question explicitly. The proof credits the methods used and derives its quantitative bound without assuming either preprint's theorem. No priority claim is made for the negative answer.

On December 30, 2026, searches of the [public issues](https://github.com/OpenRSI-Foundation/physics-commons/issues) for PC-11366, PC-011366, PC-0011366 and the title found no competing submission. The match in issue 12752 referred to an unrelated issue number.

## Verification

Run from this directory with Python 3 and the standard library.

~~~sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py
~~~

[The verifier](verify_all.py) uses exact integer and rational arithmetic, runs offline in one thread and rejects 12 negative controls. [Recorded stdout](verification_output.txt) matches a separate run byte for byte, with exit code 0. The checks cover finite algebra, interval bounds and constant choices. The analytic argument requires expert review. No effective dimension threshold or optimal packing exponent is claimed.
