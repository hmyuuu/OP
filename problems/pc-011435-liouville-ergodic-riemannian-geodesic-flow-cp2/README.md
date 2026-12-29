# PC-11435 · Partial Result

## Uniform angular estimates for smooth geodesic flows on the complex projective plane

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

**Question.** Does $\mathbb{CP}^2$ admit a smooth Riemannian metric whose geodesic flow is ergodic for Liouville measure?

**Result.** We construct smooth metrics for which the initial position predicts membership in any invariant set with arbitrarily small maximal correlation. This holds uniformly over all spatial resolutions and all set sizes. More precisely, fix any $\alpha>0$. For one smooth metric, simultaneously for every invariant set of Liouville probability $b$, the fraction $b(x)$ of directions at $x$ in the set satisfies

$$
\int |b(x)-b|^2\,d\nu_g(x)\le \alpha^2 b(1-b)
$$

where $\nu_g$ is normalized position volume. The stronger theorem controls approximate eigenfunctions of the flow at **every** temporal frequency and all angular harmonics up to any prescribed degree. The metrics have uniform two-sided comparison with a fixed smooth metric and a common lower sectional curvature bound. Real analytic examples also satisfy the angular estimates.

**What remains open.** The metric can depend on the tolerance and the angular degree. The proof gives no single smooth metric with trivial invariant sigma-algebra. Section 7 exhibits a modified family with the same estimates and a positive-measure invariant set of probability comparable to the fourth power of the smoothing radius. This rules out inferring ergodicity from the limiting estimates alone.

## Main steps

1. Impose a factor-exchange symmetry on the four-coordinate construction of [the product-of-spheres preprint](https://arxiv.org/abs/2610.30464v1). The quotient gives mixing on the complement of a conic in the standard smooth projective plane. The conic carries a cone angle of $\pi$. Appendix A treats visits to a cap that extend infinitely far in just one time direction.
2. Smooth the metric in a shrinking disk bundle. A radial multiplier bounds angular averages near the conic even for functions with large mass there. Holonomy gives a matching lower bound on the curvature cost of filling this tube.
3. Away from the conic, compactness of a short-time averaging operator and oscillatory cancellation at high frequencies give a uniform estimate. This leads to a bound on long-time mean-square correlations with no upper time cutoff.

The proposed contribution is the symmetric construction together with the uniform estimates for **smooth** fillings. The dynamical criterion used upstairs is from [the 1994 product-manifold paper](https://doi.org/10.1515/crll.1994.450.1). These results require expert mathematical review.

## Reproduction

Read [proof.md](proof.md) for Theorem 1, Corollary 2, the proofs and references. Run the standalone verifier with Python 3.

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py
```

Expected standard output is recorded in [verification_output.txt](verification_output.txt). The verifier is single-threaded and uses only standard-library exact arithmetic. It needs no network, input files or third-party packages. The 13 negative controls must each fail at their designated mathematical check. An accepted control, an unexpected failure or a failed positive test exits unsuccessfully.

| Check | Scope |
| --- | --- |
| Symmetry and cuts | Affine identities modulo periods, cap centers, tube separation and inheritance of the auxiliary velocity conditions under edge deletion |
| Cap and conic | Profile derivatives, collar matching, squared coordinates, discriminant and the Cartesian disk identity |
| Curvature and multiplier | Symbolic exterior algebra for all connection curvature entries and exact rational bounds for the model radial multiplier |
| Angular averages | Multiplicity, change of variables, dyadic decay and the integrable kernel exponent |
| Trapping | Dual coordinates, Poisson brackets on a polynomial test metric and a strict unit-shell witness |

The program checks these finite parts. It does not certify the global dynamical theorem, analytic compactness or passage to the limit. Those arguments are in the proof.

## Public status check

On 2026-12-30 (Taipei), the [live card](https://openrsi.foundation/openrsi-physics/commons/p/PC-011435/) displayed **open**, evidence E1, last checked by the registry on 2026-12-05. Searches of the public Physics Commons repository for [PC-11435](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=%22PC-11435%22), [PC-011435](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=%22PC-011435%22) and [PC-0011435](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=%22PC-0011435%22) returned no matching issues or pull requests. This records a search result and does not establish priority.
