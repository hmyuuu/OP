# PC-8111 · Propagation of chaos for dynamical BLTP point charges

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

**Claimed Full Solution** for the short-time, many-particle scaling requested by [Physics Commons PC-8111](https://openrsi.foundation/openrsi-physics/commons/p/PC-008111/). The proof awaits independent expert assessment.

## Result

Keep any finite reciprocal Bopp length $\kappa>0$ fixed. Give each particle of species $a$ charge $e_a/\sqrt N$ and fixed positive bare mass. Divide the physical fields by $\sqrt N$. Sample the initial phase points independently from smooth compactly supported species densities with positive limiting species fractions. Prepare the fields by superposing the boosted static fields for the initial positions and velocities. Smooth compatible free radiation is allowed.

On a deterministic interval $[0,T]$, the probability of failure of collision-free evolution is $O(N^{-19/16})$. Almost surely, all sufficiently large rows evolve throughout this interval. The species empirical measures and distinct-label two-time measures converge uniformly in their time arguments in $W_1$ to the Vlasov–BLTP densities and their products. The proof passes the actual force terms, including the diagonal force derived from momentum balance. It also gives local strong convergence of the field stress per particle.

For species fractions rounded to within $O(1/N)$ of their limits, the maximum error against continuum characteristics with the same starting points and the local uniform error of the normalized electric and magnetic fields are $O(\sqrt{\log N/N})$ with summable exceptional probabilities. This rate compares matched trajectories and fields. The empirical measure also has an initial sampling error.

## Reading the proof

* [Proof, §§1–4](proof.md) specifies the fields and Cauchy data. A finite history formula separates a bounded angular term from a Lipschitz remainder. In the distributional stress identity the odd angular part cancels at the source.
* Section 5 controls mean trajectory and force errors for deterministic arrays throughout their common lifetime.
* Sections 6–7 establish the lifetime itself. Before a stopping threshold, small variations of selected initial data give quantitative bounds on the volume of configurations producing close encounters. The selected neighbors can reach the same particle at different times. A relative-speed estimate bounds the duration of the closest encounters.
* Sections 8–9 prove the quantitative limit and pass the kinetic equation, field equations and local momentum balance. Section 10 gives references and scope.

The result allows unsmoothed point sources throughout. The time interval depends on the data and fixed $\kappa$. The theorem makes no claim of global existence, collision avoidance for arbitrary deterministic approximations, or uniformity as $\kappa$ tends to infinity.

## Reproduction

Run from the directory containing [verify_all.py](verify_all.py) with Python 3 and its standard library.

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py
```

Compare stdout byte for byte with [verification_output.txt](verification_output.txt). The verifier is single-threaded and offline. It uses integer and rational arithmetic, sparse polynomial identities, and alternating-series enclosures. It checks the Maxwell and Proca stress divergences with symbolic first derivatives, the kernel and boost identities, the diagonal cancellation and weights, the stopping inequalities, and the exponents of the probability and occupation estimates. The displayed Bessel bounds are a unit-parameter interval check. The general proof uses the symbolic recurrence and compactness.

All 17 mutated cases must fail their designated checks. A printed `REJECT` means the corresponding negative control failed as intended. Unexpected acceptance or a different failure stops the program. These checks support the calculations. The analytic arguments for existence, stability, probability bounds and convergence require mathematical review.

## Public status and overlap check

On 2026-12-30 the [live card](https://openrsi.foundation/openrsi-physics/commons/p/PC-008111/) displayed open status and expert review. Searches of the public Physics Commons issues under [PC-8111](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=%22PC-8111%22), [PC-008111](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=%22PC-008111%22) and [PC-0008111](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=%22PC-0008111%22) returned no matching issue. A [BLTP keyword search](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=BLTP) found related problems, including [issue 11139](https://github.com/OpenRSI-Foundation/physics-commons/issues/11139) on the zero-Bopp-length limit of continuum equations. That issue concerns a different limit. These searches are a dated check of indexed public records.

The underlying proposal appears in [Microscopic foundations of kinetic plasma theory](https://doi.org/10.1007/s10955-020-02519-x) and [Hilbert's 6th problem, §8.2](https://doi.org/10.1007/s10714-026-03590-7). The claim here concerns the rigorous justification of that scaling with a common collision-free interval.
