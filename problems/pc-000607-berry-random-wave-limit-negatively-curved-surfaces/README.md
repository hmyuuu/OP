# A fourth-moment lower bound for Berry's random-wave conjecture

**Partial Result · [PC-607 / PC-000607](https://openrsi.foundation/openrsi-physics/commons/p/PC-000607/) · Spectral theory and quantum chaos**

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## Main result

Let $m$ be area divided by total area on a smooth closed connected negatively curved surface. For **every** sequence of real Laplace eigenfunctions in the card, normalized by $\int u_j^2\,dm=1$, the manuscript proves

$$
\liminf_{j\to\infty}\int_M u_j^4\,dm \ \ge\ 3.
$$

The number 3 is the fourth moment of the unit Gaussian. No equidistribution, arithmetic symmetry or spectral averaging is assumed in this bound. In fact, if fourth moments stay bounded, after extraction the excess over 3 has the form

$$
3\int_M(\rho-1)^2\,dm + b.
$$

Here $\rho$ is the weak limiting density of $u_j^2$ and $b\ge0$ is the mass of the measure in Theorem 2 on configurations in which the four directions lie on a single line.

If the complementary upper bound $\limsup\int u_j^4\,dm\le3$ holds along a sequence, all of its local moment functions through degree four converge to those of the Gaussian random wave, including derivatives. The same moments hold for every weak limit of the fields. **The upper bound and the full Gaussian law remain unresolved.** Weak convergence alone need not control fourth moments, and agreement through degree four does not prove convergence in law.

## Further results

* The first three moment functions converge for every sequence in the card. The three-point estimate extends a [scalar cubic estimate](https://arxiv.org/pdf/2610.16157) to all relative locations after frame averaging.
* Along any sequence equidistributed in phase space, the squared eigenfunction has an explicit limiting spectrum at frequencies strictly between zero and twice the original frequency. This applies to a density-one subsequence of every real eigenbasis. No bound on fourth moments is needed for this result.
* The fourth moment tends to 3 exactly when the variance of wavelength-scale spatial averages of intensity vanishes in the iterated limit of Theorem 3. For phase-space equidistributed sequences, Theorem 6 gives another equivalent test at twice the original frequency.

## Reading the argument

[proof.md](proof.md) contains the proofs and literature discussion. For the shortest proof of the lower bound, read §§2–4 and §9, especially §9.3. The two main steps are worth checking separately.

1. An invariant measure with square-integrable spatial density cannot assign positive conditional mass to a single direction on a set of positive area. The proof uses a crossing estimate, Lipschitz graphs and recurrence in negative curvature.
2. Two independent directions allow the two eigenfunction equations on the product surface to control both derivatives normal to the diagonal. This justifies restricting a quadratic pairing to the diagonal and computes the contribution from distinct directions.

Sections 5–8 handle the full four-point decomposition, equality and uniform integrability. Section 10 proves the unconditional three-point statement. Section 11 distinguishes the contribution from earlier work.

## Reproduction

Use Python 3.9 or later with the standard library. From the directory containing the four files run

~~~sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py
~~~

The expected stdout is [verification_output.txt](verification_output.txt). To compare it directly, run

~~~sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py | cmp - verification_output.txt
~~~

[verify_all.py](verify_all.py) is deterministic, single-threaded and offline. It checks polynomial identities, enumerates 1,950 ordered resonances of 26 rational unit vectors, compares two exact computations of radial moments through order 80, and encloses a spectral mass by rational bounds. Each of 13 altered inputs must fail its designated check. A different failure reason or a surviving mutation is an error.

These are finite checks of the mathematics in the manuscript. The proof of the limiting statements is analytic and requires expert review. The card lists a Lean checker for its full statement. This partial result makes no claim of formal verification.

## Public status and overlap

On 2026-12-30 the [live card](https://openrsi.foundation/openrsi-physics/commons/p/PC-000607/) displayed **open**. Searches in the public Physics Commons repository under [PC-607](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=%22PC-607%22), [PC-000607](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=%22PC-000607%22) and [PC-0000607](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=%22PC-0000607%22) returned no matching issue or pull request. Related submissions [#11144](https://github.com/OpenRSI-Foundation/physics-commons/issues/11144) and [#12707](https://github.com/OpenRSI-Foundation/physics-commons/issues/12707) discuss moment constraints for stationary fields under PC-1334. The argument here determines transverse fourth moments directly on the original surface. [#11032](https://github.com/OpenRSI-Foundation/physics-commons/issues/11032) studies intensity tests for a billiard problem. The search found no duplicate of the surface lower bound. Priority remains subject to independent review.
