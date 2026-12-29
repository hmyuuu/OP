# Which Wilson correlations can distinguish thermodynamic limits?

**Partial Result for [PC-3716 / PC-003716](https://openrsi.foundation/openrsi-physics/commons/p/PC-003716/)**

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## Main result

For the fixed Wilson construction, **36 unordered pairs of curvature-quadratic components have full thermodynamic limit zero** against every smooth compact separated test. The pairs are specified in [§2 of the proof](proof.md). They include six pairings between the diagonal traceless Ricci block and a two-dimensional Weyl block, even at generic displacement. The result concerns the unselected Euclidean correlations.

At each radius the 21 quadratic labels have 231 unordered two-point entries. Their angular dependence can be recovered up to a uniformly vanishing error on compact annuli from 26 entries in one direction. Allowing nonlinear reconstruction reduces the inputs to **nine radial functions and three numbers**. Reflection positivity keeps the two denominators away from zero. Including one scalar expectation covers the unit and the one-point sector through weight four.

For arbitrary labels and arities, the proof gives two ways to detect potential nonuniqueness.

* One preassigned sequence of smooth tests suffices, with all pairwise separations escaping to infinity. Distinct limits would force an exponential lower bound on the oscillation of one pattern outside a set of spacings of finite reciprocal sum.
* At finite periods, distinct limits would force a majority of violations of an explicit bound on a logarithmic grid for infinitely many adjacent volume pairs. Comparing within dyadic blocks allows the weaker accuracy of an inverse power of the logarithm of the volume index.

**What remains open.** The proof does not establish convergence of the nine radial functions or the calibration data, or the required upper bounds for the full hierarchy. It does not decide uniqueness, clustering or the mass gap. Its inputs from the [15 November manuscript](https://github.com/yang-mills-group/OpenAI-informal-20261115) are listed in §1.

## Reproduce the finite certificates

Run with Python 3.8 or later from the directory containing the files.

~~~sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py
~~~

Compare stdout byte for byte with [verification_output.txt](verification_output.txt). The [verifier](verify_all.py) uses integers and exact rational arithmetic, a single thread, the standard library and no network or input files. It checks the finite representation and reconstruction calculations, spherical moments, a finite spectral example, the contour estimates' numerical constants and all 1,716 first-grid interpolation subsets. Ten deliberate corruptions must fail the relevant checks. The analytic arguments are given in [proof.md](proof.md).

## Public record

On 30 December 2026 the [live card](https://openrsi.foundation/openrsi-physics/commons/p/PC-003716/) displayed open status. Searches of [Physics Commons issues and pull requests](https://github.com/OpenRSI-Foundation/physics-commons/issues) in titles, bodies and comments found no match under [PC-3716](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=%22PC-3716%22), [PC-003716](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=%22PC-003716%22), [PC-0003716](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=%22PC-0003716%22) or the phrase “thermodynamic limit of continuum Wilson”. This check is limited to indexed public records.
