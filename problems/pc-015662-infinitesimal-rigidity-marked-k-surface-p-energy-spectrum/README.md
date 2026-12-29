# PC-15662 — Infinitesimal rigidity of the marked k-surface p-energy spectrum

**Partial Result** · Mathematical physics · Expert review

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## Result

At a hyperbolic base metric, the marked first variations at **one fixed power** $p>0$ determine the pointwise first variation of scalar curvature. The argument applies to every $0<k<1$ in curvature $-1$ and to the rescaled range in other constant negative curvatures. It works with all markings in any fixed neighborhood of the round circles in quasicircle dilatation.

In particular, if all derivatives vanish and the variation is conformal modulo a Lie derivative, it is a Lie derivative. For an unrestricted variation the argument reduces the kernel modulo Lie derivatives to a subspace of the transverse traceless tensors. Whether that subspace is zero remains unresolved here. The argument also leaves variable-curvature base metrics open.

A companion result proves injectivity of integration of smooth functions over the same family of marked surfaces at a hyperbolic metric.

## Proof guide

Read [proof.md](proof.md) for the statements and proof. Section 2 separates out a quadratic mean-curvature correction. Section 3 constructs four closed surfaces by changing the gluing on finite covers and proves a cancellation estimate independent of the total area. Sections 4–6 isolate a scalar Laplace eigenfunction, compute the mixed response to two bends and detect it by translating two radial tests. The main geometric point for review is the passage from closed surfaces to equation (5). The analytic point is the summable error after equation (15).

The [original rigidity discussion](https://arxiv.org/pdf/2412.14389) poses the infinitesimal question. The [work on surface Radon transforms](https://arxiv.org/pdf/2609.29470) treats balls and discusses closed manifolds in §1.7.6. The [Euclidean plane linearization](https://arxiv.org/abs/2606.24682) concerns minimal surfaces. The result here uses bent quasi-Fuchsian markings on a closed manifold. It makes no assertion of injectivity from just the totally umbilic surfaces.

## Reproduction

Run from the directory containing the four files, using Python 3.9 or later.

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py
```

[verify_all.py](verify_all.py) uses a single process and thread, standard-library rational arithmetic and sparse symbolic polynomials. It needs no network, installed packages or input files. Expected stdout is [verification_output.txt](verification_output.txt). A nonzero exit signals an unexpected identity failure or a surviving negative control.

The twelve checks include the determinant constraint, the conformal cancellation, the Jacobi equation, barrier margins, the normal graph expansion, the mixed coefficient, the Laplace substitution, the radial filter, its integrated mass including the threshold, the Wronskian and the angular kernel. Each check runs again with an intentional error. All twelve errors must be rejected. These checks cover algebra only. The geometric construction, PDE estimates and limiting arguments require expert review.

## Public status and overlap check

On 2026-12-30 the [live card PC-015662](https://openrsi.foundation/openrsi-physics/commons/p/PC-015662/) displayed PC-15662 as open, with expert review and a last-check date of 2026-12-19. Searches of public issue titles, bodies and comments in [Physics Commons](https://github.com/OpenRSI-Foundation/physics-commons/issues) returned no matching issue under `PC-15662`, `PC-015662`, `PC-0015662`, `15662`, `marked k-surface` or `marked energy spectrum`. This records the search outcome and does not establish priority.
