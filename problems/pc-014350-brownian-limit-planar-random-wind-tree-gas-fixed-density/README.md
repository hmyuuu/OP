# PC-14350 · Hidden periodic orbits and escape bounds in the planar wind-tree gas

**Partial Result** for [Physics Commons PC-014350](https://openrsi.foundation/openrsi-physics/commons/p/PC-014350/). Expert review requested. No claim of a full solution.

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## Main finding

Finite-range dependence and a uniform positive gap between squares **do not suffice** for the proposed annealed Brownian limit at a prescribed nonaxial velocity. For every positive integer $k$ there is a stationary ergodic counterexample that agrees with a standard hard-core Poisson thinning on **the entire joint law of the first $k$ flights**. A positive fraction of free starts in the counterexample are periodic. Their rescaled paths force an atom at the zero path in every subsequential limit.

The comparison is stronger than matching finite trajectories. Choose any finite strip width in advance. For every union of $k$ infinite strips of that width, in any orientations, the two center processes have identical restricted laws. The dependence range can be bounded independently of $k$ and width. The counterexample can change with these parameters. One law can target countably many velocities bounded away from the axes.

The reference process retains precisely the points of a homogeneous Poisson process of intensity $\lambda>0$ that have no other point within sup distance $d>1$. Its squares have side one and its center intensity is $\lambda e^{-4d^2\lambda}$. All comparisons are at fixed density and scale. No obstacles move after sampling.

| Result | What it establishes | Proof |
| --- | --- | --- |
| Hidden periodicity | A constraint on many centers closes a real billiard orbit. Each center uses only nearby random marks. Every allowed strip observation misses at least one term of the constraint. | §§5–7 and the corollary in §1 |
| Escape | For any stationary gas with a positive gap, at most countably many absolute slopes allow a positive probability of bounded motion. Local factorial densities exclude this for each fixed velocity. Local $L^p$ densities for $p>1$ yield polynomial upper tails for each fixed box. | §§2–4 |
| Infinite mean in the reference gas | Exit from every fixed box occurs almost surely. For every sufficiently large box a near-periodic event gives a tail at least $c/T$, hence infinite mean exit time. | §§4, 5, 8 |
| Slow escape without permanent trapping | Laws mutually absolutely continuous with the reference gas on each bounded window can have arbitrarily slow decay of the probability of remaining in a fixed box. The strip comparisons still hold. | §§7–8 |
| Temporal dependence | For the reference gas, strong mixing coefficients of full displacement records over equal time blocks are bounded below by $c/j$ at lag $j$. Even a binary observation has nonsummable coefficients. | §9 |

**What remains open.** No checkable placement law is proved here to have the requested positive-definite Brownian limit. In particular that question remains open here for the reference thinning. Infinite mean exit time and nonsummable temporal mixing do not by themselves disprove weak convergence. The periodic obstruction concerns prescribed directions and does not settle the case of an independently sampled continuous angle.

## Reviewing the result

Read [proof.md](proof.md) for the theorems, proofs, dependencies and context. The new claims most in need of scrutiny are the close-ray estimate in §3, the scale argument in §4 and the local construction in §§5–7. Section 10 links the related literature. The probabilistic arguments are analytic and self-contained apart from standard elementary results listed there.

The [live card](https://openrsi.foundation/openrsi-physics/commons/p/PC-014350/) displayed open status on 2026-12-30 in Taipei. Searches of titles, bodies and comments in the [public issue tracker](https://github.com/OpenRSI-Foundation/physics-commons/issues) found no matches for [PC-14350](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=%22PC-14350%22), [PC-014350](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=%22PC-014350%22) or [PC-0014350](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=%22PC-0014350%22). Keyword searches also found work on a different, quenched question. These searches cannot certify priority.

## Reproducing the finite checks

Run in this directory using Python 3.10 or newer.

    OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py

Compare standard output with [verification_output.txt](verification_output.txt) byte for byte.

    OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py | cmp - verification_output.txt

[verify_all.py](verify_all.py) uses only integers, exact fractions and standard-library iterators. It runs in a single thread, with no random sampling, network, input files or third-party packages. The checks include

* reverse and forward ray tracing of singular inputs, interval probes and an integrated collision count on a five-obstacle table,
* a 28-reflection example in which a signed first flight in the affine estimate is negative,
* scale counting, conditional probability of a near resonance, mixture weights and temporal mixing recursions,
* every partial functional graph through four vertices and every subset of its rows, using binary rank to test the cycle criterion,
* exhaustive next-obstacle scans along 96 circuits on 12 small templates, including displaced and drifting orbits,
* a 4,098-obstacle strip example, using row clearance inequalities and checking the prescribed face intersections and closure in linear time.

Twelve deliberate mutations must each fail their designated check. An unexpected pass or a different failure aborts the run. A successful run tests finite instances and algebraic identities. It does not formally verify the infinite-volume probability laws or the limiting arguments.

No material was posted online.
