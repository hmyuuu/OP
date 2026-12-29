# PC-11777 · Short closed geodesics on finite-area planes and cylinders

**Partial Result** for [Physics Commons PC-011777](https://openrsi.foundation/openrsi-physics/commons/p/PC-011777/)

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## Results

For smooth complete metrics of finite area $A$, [proof.md](proof.md) gives the following upper bounds for the squared length of a nonconstant closed geodesic divided by $A$.

| Metric class | Prior general upper bound | Upper bound proved here |
|---|---:|---:|
| Plane | $32$ | $64/3$ |
| Open cylinder | $8$ | $400/(8+33\sqrt2)\approx 7.31675$ |
| Rotationally symmetric, either topology | Same general bounds | $\pi$ |

The inequalities for individual metrics are strict. In the last row the supremum is exactly $\pi$ on **each** topology. The proof includes complete smooth examples whose shortest length is $2\pi$ while their areas decrease to $4\pi$.

**Open boundary.** For unrestricted metrics, the question asks for $2\sqrt3\approx3.46410$ on both surfaces, or a counterexample on either. Both new general bounds remain above that value. This work proves neither universal sharpness nor a violation. The rotational result settles the symmetry case and cannot establish the unrestricted constant by itself.

## What changes in the proof

Sections 2–4 assign a label to a short loop under the assumption that there is no geodesic below a given length. On a plane it records winding on escape or zero on contraction. On a cylinder it records the end of escape. Minimizing over failures of label compatibility at a common point leads to four balanced unit vectors and hence a closed geodesic.

* Section 5 cuts a plane circle into two or three sectors. It forces incompatible labels by comparing the same circle with a shortest based loop, replacing the shorter arcs first.
* Section 6 cuts a cylinder along a line and uses crossing level arcs of two Lipschitz functions. A pointwise inequality for their gradients and Jacobian improves the area bound obtained from one family of levels.
* Section 7 is independent. A radial action diverges at zero angular momentum while its integral is exactly $A/4$. This forces a short periodic orbit unless a short geodesic parallel already exists.

The prior constants come from [the finite-area length bound](https://arxiv.org/abs/1912.07711). See also [the sharp estimates for three and four punctures](https://doi.org/10.4171/RMI/1362) and [the closed-sphere theorem for metrics of revolution](https://arxiv.org/abs/1808.06995). Section 8 explains the relation to these results and lists the standard mathematical inputs.

## Reproduction

Run in the directory containing the four files.

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py
```

Expected stdout is saved in [verification_output.txt](verification_output.txt). To compare without creating any other files, run

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py | cmp - verification_output.txt
```

The [verifier](verify_all.py) is a single-process, single-threaded Python standard-library program using integers and exact rational arithmetic. It accepts no inputs and uses no network or external data. It checks the following finite parts of the proof.

* Directed path cancellations in the two sector diagrams, including the choice of which two boundaries are used in each triangle.
* All vertices of the bounded linear constraint sets for the plane budgets. Homogeneity sets $h=1$. Since $r\ge 1/2$ and the upper budget has slope four, checking $r=1/2$ suffices. The split at the last arc length $1/2$ handles the minimum in the final radial triangle.
* Exact integrals of piecewise linear envelopes, the crossing obstruction in all sign and absolute-value cases, the Jacobian and gradient inequalities, and the algebra for the two general constants.
* Action and period coefficients, the area correction estimate after division by $\pi$, and the strict comparison $\pi<22/7<2\sqrt3$.
* Ten deliberate mutations. Each must fail its designated check. A surviving mutation, an unexpected failure or a failed positive check terminates the program with an error.

**Verification scope.** The code certifies these finite reductions. Expert review is needed for the geometric proof, especially equivalence of loops under shortening, the topology of the cuts and the passage to level arcs. The code does not simulate arbitrary metrics or formally verify the continuum theorems.

## Public status check

On 2026-12-30 (Asia/Taipei), the live card displayed open status. Searches of the [public tracker](https://github.com/OpenRSI-Foundation/physics-commons/issues) across titles, bodies and comments for `PC-11777`, `PC-011777`, `PC-0011777` and `Calabi-Croke` found no competing issue for this problem. The numerical match [issue 11777](https://github.com/OpenRSI-Foundation/physics-commons/issues/11777) concerns another card. The public checks and literature comparison support a proposal of novelty, subject to indexing limits and independent review. Nothing was posted.
