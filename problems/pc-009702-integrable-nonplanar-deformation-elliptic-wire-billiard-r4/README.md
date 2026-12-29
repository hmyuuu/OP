# PC-9702 · Separatrix splitting for normal harmonics of an elliptic wire

**Claim — Partial Result**  
[Physics Commons problem PC-009702](https://openrsi.foundation/openrsi-physics/commons/p/PC-009702/)

**Sole contributor**

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## Result

For every noncircular ellipse and every fixed integer $m\ge2$, consider the four-dimensional wire

$$
 (a\cos\theta,\ b\sin\theta,\ B(\cos m\theta,\sin m\theta)^{\mathsf T}),
 \qquad a>b>0,\quad B\in\mathbb R^{2\times2}.
$$

For **all sufficiently small nonzero matrices** $B$, the stable and unstable branches of the major-axis two-cycle cross. Any continuous first integral varying on every open set must then have infinitely many distinct values at local extrema. This rules out ellipse-like integrability with finitely many critical levels when local extrema count as critical. It covers the direct analogue of the circular construction, all phases and axis ratios of the added harmonic, rank-one heights, and arbitrary paths through these matrices. The bound on size is locally uniform in the eccentricity after scaling the major semiaxis to one.

The worst-case order of splitting in $\|B\|_F$ on a compact focal arc is two, with two exceptions. At frequency four and squared eccentricity $1/3$ it is four. At frequency two it is **eight**. In the latter case the circular lift first splits at order four, but changing the anisotropy with amplitude can cancel both orders four and six. The proof exhibits that tuning and identifies a nonzero order-eight term which no further adjustment within the family can remove. These bounds also give stability under higher order smooth changes to any of the four coordinates.

For mixed normal deformations, [Theorem 2](proof.md#1-results) gives an open dense second-variation obstruction and an explicit Fourier criterion that allows simultaneous planar corrections. In particular, a trigonometric polynomial in one normal direction of any degree at least two suffices when the planar projection is fixed.

**What remains open.** General deformations can combine normal frequencies and modify the planar projection. The result neither constructs an integrable example nor rules out all such deformations. The conclusion about extrema is independent of how one defines a critical level. A definition allowing local extrema along curves to count as regular would need separate analysis.

## Proof and reproducibility

* [proof.md](proof.md) contains the theorems, the crossing argument for continuous first integrals, the perturbation analysis and the exact identities.
* [verify_all.py](verify_all.py) checks the finite algebra using integer and rational arithmetic with sparse polynomials. It requires only Python 3, runs in one thread and uses no network or input files.
* [verification_output.txt](verification_output.txt) is the unedited standard output of the following command.

~~~sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py
~~~

Success requires exit code zero and eight lines beginning with `REJECT`. Each such line records a deliberately corrupted identity that failed its designated check. The verifier checks symbolic recurrences and stationary expansions, including the two exceptional cases. The dynamical and analytic steps require mathematical review.

## Public status and prior work

On 2026-12-30 the [current public card source](https://github.com/OpenRSI-Foundation/openrsi-physics/blob/main/commons/p/PC-009702/index.html) marked the problem open and gave 2026-12-13 as the date of its own last literature check. Searches of the public Physics Commons issues and pull requests, including titles, bodies and comments, returned no matches under [PC-9702](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=%22PC-9702%22), [PC-009702](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=%22PC-009702%22) or [PC-0009702](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=%22PC-0009702%22). This is a dated search result, not a guarantee of priority.

The question appears in [Integrable Billiards and Related Topics, §9.7](https://doi.org/10.1137/25M1804078). The wire model and the circular examples are in [Wire billiards, the first steps](https://arxiv.org/abs/1905.13617). The perturbative method draws on [classical separatrix splitting for analytic maps and planar elliptic billiards](https://doi.org/10.1088/0951-7715/9/1/001). The related Commons submissions [#7109](https://github.com/OpenRSI-Foundation/physics-commons/issues/7109) and [#11942](https://github.com/OpenRSI-Foundation/physics-commons/issues/11942) concern rigidity under stronger global hypotheses or perturbations of rotation orbits. The proof here uses the focal separatrix of a noncircular ellipse and never assumes total integrability.

