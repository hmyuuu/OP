# Thin sets of first collisions in relativistic BLTP electrodynamics

**[Physics Commons PC-1619 (PC-001619)](https://openrsi.foundation/openrsi-physics/commons/p/PC-001619/) · Partial Result**

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## Answer obtained

**No open set of collisions exists for any number of particles when the bare masses all have one sign and the charge-to-mass ratio is common.** For two particles with a common ratio, either mass sign is allowed independently. In these regimes a residual set of initial data gives global collision-free evolution. This holds even when the initial particle data are fixed and only the smooth vacuum remainder varies.

For arbitrary nonzero signed masses and charges, the general question remains open. The following results apply to the full coupled problem in the card's topology.

* A finite endpoint forces contact. Momentum and acceleration stay bounded on finite time intervals up to the first collision, even as gaps close.
* All first collisions where particles meeting at the same point have different limiting velocities form a meagre set. This includes simultaneous contacts. The result extends to contacts with equal arrival velocities when each such pair has a nonzero limiting separation vector after division by $(T-t)^2$.
* This family has a countable cover with a quantitative restriction. In each piece one can choose at least three independent vacuum directions in which the possible hits, with the remaining coordinates fixed, lie on a Lipschitz curve. One can also choose an arbitrarily small random smooth vacuum perturbation law that avoids the whole family almost surely for any fixed starting datum.
* For two particles, every collision outside the covered family must have unequal charge-to-mass ratios, have a gap $o((T-t)^2)$ and satisfy the exact balance $|a|=|b|$ in [§6.3 of the proof](proof.md#63-a-class-of-two-with-arbitrary-masses). The field in that condition depends on the histories. We have not excluded an open set of such exceptional hits.
* Actual early binary hits exist for every choice of the parameters. Locally they can be realized by solving for two transverse initial position coordinates, with no symmetry imposed on the vacuum.

## Reading the argument

[proof.md](proof.md) gives the statements in §1 and derives the force from local momentum balance in §2. The essential control argument in §§3–5 combines a density theorem for Maxwell-wave traces with comparison of two colliding histories at equal remaining time. A weighted linear equation near contact gives a finite-dimensional restriction without assuming smooth dependence through collision. Section 6 uses a rescaled energy and analyzes when the quadratic profile must exist. Section 7 constructs a family of short-time hits. Section 8 identifies what is left unresolved.

The starting points are the [N-particle momentum balance, §VI](https://arxiv.org/pdf/1907.11239) and the [retarded world-line force, Theorem 14](https://arxiv.org/pdf/1902.06386). The force reduction here includes a smooth vacuum and a possible acceleration jump where the uniform past is joined.

## Reproduction

Only Python 3 and its standard library are needed. Run

~~~sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py
~~~

[verify_all.py](verify_all.py) uses exact rational coefficients, formal polynomials and coefficientwise inequality certificates. It reads no data, uses no network, and creates no workers. The expected stdout is [verification_output.txt](verification_output.txt). To compare it byte for byte, run

~~~sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py | cmp - verification_output.txt
~~~

The seven groups test the momentum flux, Bessel recurrence, cone and boost identities, wave polarization, spectral pairing and control span, absorption bounds, and rescaled energy calculations. Each of 11 mutations must fail its check. Successful rejection prints `REJECT`. An unexpected acceptance terminates the verifier with an error. The analytic proof, including the trace-density argument, uniform estimates and category conclusion, requires mathematical review.

## Public status check

On 2026-12-30 the [live card](https://openrsi.foundation/openrsi-physics/commons/p/PC-001619/) displayed open status. Searches of the [public Physics Commons issue tracker](https://github.com/OpenRSI-Foundation/physics-commons/issues) covered open and closed records under PC-1619, PC-001619, PC-0001619 and the distinctive title phrase. No matching issue or pull request was found. The nearby [PC-8111 submission](https://github.com/OpenRSI-Foundation/physics-commons/issues/14204) treats a many-particle limit on a short time interval. These searches do not establish priority.

