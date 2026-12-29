# PC-013300 · Partial Result

## Inertial manifolds below the combined regularization threshold for 3D Navier–Stokes flow

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

**Result.** For every fixed filter scale and every bounded class of time-independent solenoidal $L^2$ forces, there is an explicit positive width below $\gamma+\delta=1/2$ in which the card has an affirmative answer. The width works uniformly in the two exponents, subject to the card conditions. It includes a segment on $2\gamma+\delta=1/2$ approaching $(0,1/2)$.

The [proof](proof.md) constructs a Lipschitz graph over finitely many Fourier modes for a dissipative prepared evolution on $L^2$. The original and prepared flows agree on a compact, positively invariant absorbing set. Every prepared trajectory has a graph trajectory whose distance at time $t$ is at most $2e^{-(N+1/2)^{1+\gamma}t}$ times their initial distance in normalized coordinates.

**What remains open.** The width depends on the forcing bound and can be extremely small. The proof does not cover arbitrary forcing at each fixed pair of exponents in the entire requested region.

### How to use the result

For a torus of period $2\pi$, write $\epsilon=1/2-\gamma-\delta$ and $d=\gamma-\epsilon$. Theorem 1 gives the explicit constants $K,F,G,M,T,L$ in (2). Test

$$
0<\epsilon\le(2^{17}T L^3)^{-1},\qquad d\ge0,\qquad \gamma,\delta>0.
$$

For other periods use the rescaling in section 1. The input $F$ need only bound $\max(1,\|f\|_{H^{-2\gamma}})$, so the criterion also accommodates forces of unbounded $L^2$ size concentrated at sufficiently high frequency. At $d\ge d_0>0$, a sufficient width is at least a positive constant depending only on $a,d_0$ times $F^{-2-5/d_0}(1+\log F)^{-3}$.

For a concrete example take $a=1$, $\gamma=1/4$, $\delta=1/4-2^{-1027}$ and $f=4^{1+\gamma}64e_2\cos(2x_1)$. Here $K=2$, $F=256$, $G=2^{45}$, and using $d_0=1/8$ gives the enlarged $M=2^{465}$, $T=2^{980}$ and $L=981$. Proposition 2 shows that the graph contains an unstable stationary shear and a bounded complete trajectory through a different point.

### What the proof adds

1. Sections 3–4 construct a spherical cut with simultaneous control of the two distances to the cut and the squared interaction shift. A congruence on a Gram determinant and a planar lattice count yield a squared row bound of order $1/T$ at a cost of $O(T\log^3(2T))$ bits for the cut.
2. Sections 2 and 5–6 use a weighted metric projection onto an absorbing $H^2$ ball. This preserves the two-sided Fourier estimate for differences, giving contraction and exponential tracking with rough forcing.
3. Section 8 proves a separate all-forcing extension for a filter weakened by logarithms at the combined threshold. Section 9 proves a necessary gap condition for translation-invariant quadratic cones with a spherical splitting. For sufficiently large shears this rules out that cone test at all large cuts when $\epsilon\ge1/8$. It leaves existence by other methods open.

### Public status and related work

Checked on 2026-12-30. The [live Physics Commons card](https://openrsi.foundation/openrsi-physics/commons/p/PC-013300/) showed open status and expert review. Searches in [Physics Commons](https://github.com/OpenRSI-Foundation/physics-commons/issues) across issue and pull request titles, bodies and comments, without a state restriction, found no matches for [PC-13300](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=%22PC-13300%22), [PC-013300](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=%22PC-013300%22), [PC-0013300](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=%22PC-0013300%22) or the distinctive title phrase. This is a dated search of indexed material.

The starting point is [Inertial manifolds via spatial averaging revisited, section 7.3](https://arxiv.org/pdf/2006.15663). The related [PC-13299 submission](https://github.com/OpenRSI-Foundation/physics-commons/issues/4223) concerns two dimensions. Section 1 of the proof describes the preceding methods and the three-dimensional estimate needed here.

### Reproduce the checks

Use Python 3.9 or later. The standalone [verifier](verify_all.py) is single-threaded and uses only standard-library integers, rational numbers, and exact integer square roots. It needs no input files or network access.

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py
```

Compare with [the recorded stdout](verification_output.txt) using

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py | cmp - verification_output.txt
```

The verifier checks the constants and symbolic powers, constructs a full test certificate at $T=48$ with 832 congruences, checks finite-field lifts, tests planar sums and projection inequalities, and checks the shear calculations. The large theoretical cut for the unstable example is bounded symbolically. It is never allocated. All nine intentional corruptions or invalid inputs must print `REJECT` with the expected reason. Any unexpected acceptance fails the run.

These finite checks support the analytic proof. They do not mechanize the infinite-dimensional argument, establish priority, or replace expert review.
