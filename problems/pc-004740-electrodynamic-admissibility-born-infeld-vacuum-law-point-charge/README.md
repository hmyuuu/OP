# PC-4740 · Electrodynamic admissibility of the Born–Infeld vacuum law

**Proposed Full Solution** to the [Physics Commons question PC-004740](https://openrsi.foundation/openrsi-physics/commons/p/PC-004740/) in the topology stated below. Expert review is needed.

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## Result

For real analytic subluminal trajectories, including freely prescribed acceleration, [the proof](proof.md) constructs a short-time distributional Maxwell–Born–Infeld solution on all of space. The fields are locally Lipschitz off the line. Energy stays finite, the momentum density is continuous in time into $L^1$, and the total field momentum is $C^1$ up to the initial time from the right. Equation (2) gives the force by an angular integral.

The topology is part of the claim. In units with light speed and field scale one, take positive charge, initial location zero, initial velocity $V$ and $x=s\omega$. The initial fields near zero have the form

$$
D=s^{-2}f\omega+s^{-1}u,\qquad
B=\frac{V\times\omega}{\sqrt{1-|V\times\omega|^2}}+s\,w .
$$

Use fixed-domain analytic norms for the profiles and path and an exterior $H^m$ norm, $m\ge4$. Impose the two Gauss constraints, fixed charge flux and tangency of $u$. Positivity of $f(0,\cdot)$ is open. At fixed initial velocity, the initial fields and the acceleration history can vary independently. For variable initial velocity the displayed magnetic term is prescribed by $V$. Negative charge follows by sign reversal. Section 1 gives the precise space, its free profiles and the units.

This result concerns an open class in that weighted topology. Openness in unrestricted finite-energy data, arbitrary limiting magnetic fields, uniqueness among weak solutions and self-consistent charge motion remain outside the claim.

## Why the corner matters

The [related PC-8109 construction](https://github.com/OpenRSI-Foundation/physics-commons/issues/5911) requires all-order compatibility for one analytic germ. Here the energy flow supplies material coordinates in which the equations are regular at the collapsed sphere. The exterior Cauchy germ determines an outgoing characteristic. A second convergent series solves the inner problem with zero material velocity in the rest frame at the charge. The traces match even when first derivatives differ. In particular the construction admits Coulomb and zero magnetic initial data from rest with nonzero prescribed acceleration.

The main review points are the characteristic matching and majorant in §5, the homogeneous constraint argument in §6.2, and the moving surface flux in §8. The proof uses ordinary analytic Cauchy theory and symmetric hyperbolic local existence, with references and hypotheses in the text.

## Reproduction

Run from this directory with Python 3.

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py
```

[verify_all.py](verify_all.py) is single-threaded, deterministic and standard-library only. It reads no files, uses no network and performs integer polynomial and rational arithmetic. Compare its stdout directly to [verification_output.txt](verification_output.txt).

| Check | Scope |
|---|---|
| constitutive, material, surface | Polynomial identities for the fields, cofactor and moving stress flux |
| symbol, defects | General symbolic wave matrix and all four propagation identities with independent first derivatives |
| boosts | 100 rational combinations of velocity and direction, with angular radicals scaled out |
| wedge, compatibility | Integral coefficients through input degree 24 and exact rank of the homogeneous boundary system through degree 32 |
| corner | Initial dipole force and first force derivative for acceleration from electrostatic data |

Each of 12 deliberate mutations must fail at its designated check. Unexpected failures and surviving mutations stop the run. These tests do not establish convergence, existence or the validity of the proof as a whole.

## Public record check

On 2026-12-30 the live card displayed open. Public tracker searches for [PC-4740](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=%22PC-4740%22), [PC-004740](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=%22PC-004740%22) and [PC-0004740](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=%22PC-0004740%22) found no competing submission for this card. The issue numbered [4740](https://github.com/OpenRSI-Foundation/physics-commons/issues/4740) concerns another problem. Related work and limits are discussed in §9. The search cannot establish priority. Nothing was submitted or posted.

