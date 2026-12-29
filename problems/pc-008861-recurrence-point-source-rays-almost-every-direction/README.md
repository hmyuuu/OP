# PC-8861 · Recurrence of point-source rays at shared times

**Partial Result** · [Live problem PC-008861](https://openrsi.foundation/openrsi-physics/commons/p/PC-008861/) · [Proof and dependencies](proof.md)

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## What is proved

On almost every unit-area translation surface in each stratum, **outside a set of regular sources of Hausdorff dimension at most one**, the joint distribution of launch angle and endpoint converges to uniform angle times normalized area as real time tends to infinity. This holds through all radii. For each such source and every sequence of times tending to infinity, **the directions returning to that source along the sequence have measure zero**.

This gives a negative answer for an area-typical marked point, including on surfaces without an affine circle factor. The [original question](https://arxiv.org/pdf/1510.05955#page=13) allows a specially chosen point. Two questions remain open here.

* Does any compact translation surface admit even one regular source with the stated common recurrence?
* Does almost every surface in a stratum admit some such exceptional source?

[Theorem 1](proof.md#1-results-and-quantifiers) also fixes an arbitrary surface and a prescribed source before varying the area-preserving linear deformation. The exceptional metrics have dimension at most one in the two-dimensional family modulo rotations. Section 9 gives a genus-two family with no affine circle factor.

The other results permit the source to depend on direction and time. In this table the fraction of directions admitting **any** such return tends to zero.

| Surfaces | Time allowed | Distance tolerance |
| --- | --- | --- |
| Almost every surface in each stratum | Each large real time $t$ | $o(t^{-1/3})$ |
| Every surface | A time chosen separately in $[T,2T]$ for each direction | $o(1/T)$ |

Equation (2) gives an additional time-window estimate on every surface. A separate conditional observation in (18) uses a recent preprint. None of the results above depends on that observation. The problem imposes no rate of convergence, so the distance restrictions matter.

## Approach and prior work

The [density-one result](https://arxiv.org/pdf/1510.05955#page=2) leaves sparse sequences of radii uncontrolled. Here inverse squared travel time on a linearly deformed surface is expressed using three coefficients of a quadratic form. The angular dependence places its Fourier transform on a cone. [Cone decoupling, Theorem 1.2](https://arxiv.org/pdf/1403.5335#page=3) then bounds the number of small parameter balls needed to cover large errors. Projecting away the radius deals with a whole block of times at once. Long-segment unique ergodicity handles low frequencies. A second argument counts possible periods of returning segments over all starting points.

The proof links the external results at the points of use. The claims are proposed for expert review. A public-source search found no prior proof of these conclusions. On 2026-12-30 in Taipei the live card displayed open status. Searches of the public tracker for [PC-8861](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=%22PC-8861%22), [PC-008861](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=%22PC-008861%22) and [PC-0008861](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=%22PC-0008861%22) returned no matching issues. This check cannot certify priority. Nothing was posted.

## Reproduce the finite checks

Run from this directory.

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py | cmp - verification_output.txt
```

[verify_all.py](verify_all.py) uses only the Python standard library, integers and rational arithmetic. It runs in one thread without data files or network access. [verification_output.txt](verification_output.txt) is the exact stdout. The six groups check polynomial identities, exponent and summability calculations, radial scales, straight-ray itineraries on three glued squares, clipped time intervals on a torus and the genus-two polygon. Twelve deliberately changed calculations must each fail at the intended check. The script does not establish the infinite-time conclusions or validate the external theorems.
