# PC-11432 · Differential conductivity in a Gaussian-thermostatted Lorentz gas

**Status — Partial Result**

## Sole contributor

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## Result

For a periodic planar gas with separated $C^5$ scatterers of positive curvature and strict finite horizon, [the proof](proof.md) gives a **log-Lipschitz bound** on the stationary flow current throughout a sufficiently small field ball. With $h=|F-E|$ and $L_h=1+\log(1/h)$, it gives

$$
 |J(F)-J(E)|\le C h L_h,\qquad
 |J(F)-J(E)-D(0)(F-E)|\le C h (|E|+|F|) L_h^2 .
$$

The second bound controls secants between two nonzero fields approaching equilibrium. A related total variation estimate controls the combined change in probabilities of collision words of any fixed length.

The argument fixes the first and last impact points of a finite orbit. Column dominance of the reflection equations bounds the motion of all intervening impacts. The field derivative includes a surface term from flights that just miss an obstacle. Equations (18)–(24) reduce the open question to these grazing integrals with comparable numbers of earlier and later collisions.

**Open gap.** The estimates allow logarithmic growth of difference quotients at a fixed nonzero field. Convergence of the remaining grazing contributions has neither been proved nor disproved. The argument uses the fixed-field spectral and growth theorems specified in §2. It does not address infinite horizon or zero curvature.

## Verification

Run from this directory with Python 3.

~~~sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py
~~~

[verify_all.py](verify_all.py) uses single-threaded standard-library rational and interval arithmetic, with no network access. It checks a concrete table, a nonzero-field grazing geometry, 36 comparisons of direct angular propagation against the endpoint matrix formulas, the triangular summation through 32 flights, and the finite Kawasaki identity on three reversible cycles. All ten negative controls must fail at their designated checks. [verification_output.txt](verification_output.txt) contains the exact stdout of a successful run. The program checks finite calculations. Expert review is required for the uniform estimates and limiting arguments.

## Problem and prior work

The [live Physics Commons card](https://openrsi.foundation/openrsi-physics/commons/p/PC-011432/) listed the problem as open on 2026-12-30. A [public repository search](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=is%3Aissue%20%22PC-011432%22) under PC-11432, PC-011432 and PC-0011432 found no matching competing issue. This search cannot certify priority.

The [original study](https://arxiv.org/abs/nlin/0002052) discusses possible nonsmoothness. The [equilibrium response theorem](https://arxiv.org/abs/chao-dyn/9302003) treats the derivative at zero. The [2026 survey, Problem 8.9](https://arxiv.org/pdf/2606.10155#page=41) asks about response and regularity at nonzero field.

