# PC-8110 · Relativistic Vlasov–Maxwell from BLTP point charges

**Proposed Full Solution** for the [Physics Commons question PC-008110](https://openrsi.foundation/openrsi-physics/commons/p/PC-008110/). The proof requires expert review. This package is local and has not been submitted.

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## Result

[The proof](proof.md) gives a common positive time interval for a finite mixture of species with positive bare masses, charges of either sign and smooth compactly supported six-dimensional probability densities. The initial phase points are independent within each system. The fields are the boosted fields of the initial tangent lines plus smooth, compactly supported Maxwell radiation data. The physical charges are $e_a/\sqrt N$ and the fields are divided by $\sqrt N$.

One explicit choice of Bopp length is $(\log N)^{-1/8}$ in fixed units. More generally the reciprocal length $\kappa_N$ can tend to infinity with $\kappa_N^6=o(\log N)$. The same proof covers the intermediate fixed-length limit. The particle equations retain the diagonal force required by local conservation of total momentum.

* For all sufficiently large $N$, the probability of failure of the stated comparison or separation is $O(N^{-3/2})$. On success the true point trajectories stay more than $N^{-2}$ apart throughout the interval.
* Along any one prescribed sequence in the stated regime the convergence holds almost surely. The species empirical error in Wasserstein distance $W_1$ is $O(N^{-1/10}+\kappa_N^{-2})$ relative to relativistic Vlasov–Maxwell.
* The scaled electric and magnetic fields converge uniformly and in spatial $L^2$. The proof also treats first field derivatives, both auxiliary fields and the field stress per particle in local norms. The distinction matters because the auxiliary fields of individual point charges have inverse-square singularities.

The claim concerns the card's request to identify admissible data and a nontrivial scaling. It does not settle arbitrary initial field preparations, fixed physical charges, power-law shrinking lengths, global evolution or a zero probability of collision at each fixed $N$.

## How the two limits fit together

1. Sections 2–3 subtract the straight continuation of each source. This keeps the history integral finite in time. The only angular jump is odd to leading order at the source. Applying conservation to the locally integrable field stress determines the force on the world line.
2. Section 4 estimates the massive field with precisely the initial data obtained by averaging those moving point fields. The continuum error is quadratic in the length, with no frequency cutoff.
3. Sections 5–7 prove a particle estimate that allows the reciprocal length to grow. Up to two stopping thresholds, varying one initial phase point gives an inverse Lipschitz estimate on the final relative position and velocity of a pair. This controls the volume of slow encounters. For fast encounters, projection on a relative velocity bounds the time integral of inverse separation. The probability bounds control both stopping events on the continuum interval.
4. Section 8 handles the singular auxiliary fields and the jump of retarded acceleration at the initial light cone. The estimates apply also to overlapping phase densities and nonzero currents.

## Public context and dependencies

The [2020 formulation, §§2, 4–5](https://arxiv.org/pdf/1910.11951) describes the scaling and the two formal limits. The [retarded Green functions and momentum-balance treatment](https://arxiv.org/pdf/1902.06386) give useful conventions for comparison. The [rigid-charge approximation](https://arxiv.org/abs/1602.07251) uses spatially extended particles.

The live card was open when checked on 2026-12-30 (Taipei). Searches of the [public tracker](https://github.com/OpenRSI-Foundation/physics-commons/issues) under `PC-8110`, `PC-008110`, `PC-0008110`, the number in titles and BLTP keywords found no competing solution explicitly for this ID. The two hits for the short ID referred to GitHub issue 8110 on a different problem. The search cannot establish priority. Related public contributions include [PC-8111, issue 14204](https://github.com/OpenRSI-Foundation/physics-commons/issues/14204) on the fixed-length particle limit, [PC-8113, issue 11139](https://github.com/OpenRSI-Foundation/physics-commons/issues/11139) on continuum convergence for a different preparation, and [PC-1619, issue 14242](https://github.com/OpenRSI-Foundation/physics-commons/issues/14242) on first collisions. The simultaneous estimate here addresses compatibility of the preparations and uniformity of the time interval. It uses none of those tracker claims as a lemma.

The mathematical inputs are standard wave and Klein–Gordon fundamental solutions, Bessel identities, Fourier and Sobolev estimates, linear transport by characteristics, elementary measure theory, contraction and Gronwall estimates, concentration for independent bounded variables and the first Borel–Cantelli lemma. The local continuum construction, line balance, stopped stability and limit estimates are given in the proof. In particular no external many-particle noncollision or kinetic-limit theorem is assumed.

## Offline verification

Run from this directory with Python 3.

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py | cmp - verification_output.txt
```

[verify_all.py](verify_all.py) is single-threaded and uses only the Python standard library, integers, rational numbers and sparse polynomials. It reads no input files and uses no network. [verification_output.txt](verification_output.txt) is its literal stdout. The comparison should be silent and exit successfully.

| Checks | Proof location |
| --- | --- |
| Moving endpoint, curl and tail signs, Bessel coefficients, boost and angular parity | §2, (7)–(11) |
| Four components of the divergence on general constrained first derivatives, stress polarization and mechanical power | §3, (12)–(15) |
| Massive Fourier datum, charge scaling, derivative counts and velocity inverse | §§1, 4, 6 |
| Coefficient bounds after forward and backward Gronwall, volume factor | §6, (26)–(29) |
| Exact powers for concentration, both stops and excised field errors | §§5, 7–8 |

The 15 negative controls change formulas or exponents and must fail the expected check. An unexpected failure or a surviving mutation terminates the script with an error. The output powers are exponents before subpower losses. This is a finite consistency check. It cannot establish existence, justify the analytic limits, or certify the proof as a whole.

