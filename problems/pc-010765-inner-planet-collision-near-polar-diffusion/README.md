# PC-10765 · A secular decrease of periapsis ending in a spatial binary collision

**Partial Result** · [Physics Commons card](https://openrsi.foundation/openrsi-physics/commons/p/PC-010765/) · Mathematical physics and celestial mechanics

    Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## What is proved

For the full spatial Newtonian four-body problem with planetary masses $\rho b_j$, the [proof](proof.md) constructs near-polar orbits that begin with strictly disjoint inner radial ranges and end in an isolated 1–2 collision. The three initial Jacobi semimajor axes are fixed exactly, independently of $\rho$. The result includes an explicit family in the moderately hierarchical regime.

The second eccentricity increases enough to clear the initial radial gap when measured against the initial axes and inner apoapsis. Both measurements are made far from impact. A separate singular endpoint argument proves the actual collision. The proof accounts for the third planet's secular torque and the energy exchange during repeated near misses.

| Result | Main conclusion |
| --- | --- |
| Theorem 1, Sections 1–6 | For pairwise irrational reference period ratios and the stated size bounds, the two apsidal radii have a uniform first-order drift law. The minimum physical separation before the last half-period is of order $1/N$ over $N-1$ complete returns. |
| Theorem 2, Section 7 | For almost every allowed middle axis, the time to collision is $\rho^{-1/3+o(1)}$ and the initial gap and eccentricity gain are of order $\rho^{2/3+o(1)}$. Endpoint changes of the axes are smaller than the gain in the chosen units. |
| Theorem 3, Section 8 | On the 15-dimensional fixed-axis section a local collision family is a graph over 13 elements. Varying the first mean anomaly and second eccentricity gives two independent controls. |

**What remains open.** The constructed initial eccentricity approaches a radial-contact value. The gap shrinks as the masses decrease. The result does not prove that a secular-resonance Arnold-diffusion chain from a gap bounded away from zero reaches this graph. Section 9 checks proximity to the circular saddle in the inner quadrupole model. Its persistence in the close-encounter region is not assumed. Section 10 compares the result with the [finite-itinerary diffusion theorem](https://arxiv.org/pdf/2210.11311#page=6) and related work.

## Verification

Run the standalone [verifier](verify_all.py) with standard Python 3.

~~~sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py
~~~

Expected stdout is supplied in [verification_output.txt](verification_output.txt). The program uses only integer and rational arithmetic, runs in a single thread and needs no network, input files or external packages. It exits unsuccessfully on a failed positive check, a surviving mutation or an unexpected reason for rejecting a mutation.

* Polynomial identities check the binary endpoint equations, the apsidal defect, the projected work coefficient, the forward-time sign, orbital moments, the torque tensor, the saddle reduction and the two collision controls.
* Rational inequalities check the tidal remainder, strict rate and inclination bounds, and an explicit fixed choice of orbital scales.
* The continued fraction example uses two lower convergents and an intervening upper one. For each, every return is enclosed. The verifier bounds $\pi$ by an arctangent identity and evaluates sine and cosine with rational Taylor remainders and outward rounding. The printed intervals enclose $10^9 S_N/N$ in the notation of (17).
* Ten negative controls deliberately corrupt signs, constants, hierarchy assumptions or the side of a convergent. Each line marked REJECT is an expected failure of the altered claim.

The verifier checks finite identities and inequalities. The contraction, continuation, equidistribution, measure and implicit-function arguments are analytic and require mathematical review. No finite integration of trajectories is used as evidence of an exact impact. The asymptotic proof gives no numerical cutoff for sufficiently small $\rho$.

## Public status check

On 2026-12-30 the [live card](https://openrsi.foundation/openrsi-physics/commons/p/PC-010765/) displayed open status and expert verification. Searches in the [public repository](https://github.com/OpenRSI-Foundation/physics-commons) returned no matching issues for [PC-10765](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=%22PC-10765%22), [PC-010765](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=%22PC-010765%22), [PC-0010765](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=%22PC-0010765%22) or the title phrases “near-polar diffusion” and “Inner-planet collision”. A search of pull requests also found no match. These searches cannot establish priority.
