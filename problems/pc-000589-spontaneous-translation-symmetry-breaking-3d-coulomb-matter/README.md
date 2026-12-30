# PC-589 · Spontaneous translation symmetry breaking in three-dimensional Coulomb matter

**Proposed Full Solution** to the [card as stated](https://openrsi.foundation/openrsi-physics/commons/p/PC-000589/), via alternative (ii) at zero temperature. The argument awaits independent mathematical review.

## Contributor

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## Result

Take quantum spin-½ electrons and optimized classical nuclei of unit charge. At a positive density obtained as a derivative of the zero-temperature pressure, the construction selects a limit of exact neutral joint ground states in expanding, translated hard balls. Each ball has the required volume. The walls recede from every fixed observation region. Both species have the prescribed macroscopic density in the selected state.

A **bounded electron observable** distinguishes translations. Some smooth, compactly supported, normalized spin orbital has a nonconstant occupation probability when translated. The proof also gives a nuclear witness. It makes no assumption about the positions of minimizing nuclei.

The main argument in [proof.md](proof.md) has three parts.

1. Sections 2–4 retain positive electrostatic energy across large length scales, recover exact neutrality and choose a single bulk limit. Using all translated views as a mixture would hide the broken symmetry.
2. Section 5 passes the ground-state inequality to local number-preserving tests and finite nuclear moves. It controls the field of distant charges with a specified sequence of smooth cutoffs.
3. Section 6 tests the one-body equation with a shrinking bump at a nucleus. Under translation invariance the kinetic term vanishes. The nuclear singularity contributes at order $\epsilon^2$ and the electron pair term is bounded by $O(\epsilon^{41/20})$. Their different powers give a contradiction.

The temperature choice is exactly $T=0$, as allowed for optimized nuclei. The density is selected nonconstructively. Section 7 also treats arbitrary positive container densities, with possible phase coexistence left open there. Hard walls include their surfaces for classical positions. Section 1 states the open-container approximation precisely.

This does not settle positive temperature, long-range crystalline order, periodicity, diagonal electron-density modulation, or homogeneous jellium. The card's scoped Lean milestone concerns a boundary-source gap **in jellium**. This solution follows the other branch of the question and makes no claim to pass that checker. It uses the card's weak-* equilibrium criterion and local-observable definition of broken translations.

## Reproduction

Run in the directory containing these four files.

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py | cmp - verification_output.txt
```

[verify_all.py](verify_all.py) uses exact integers and rational numbers, one thread, the Python standard library, no input data and no network. [verification_output.txt](verification_output.txt) is its captured stdout. The comparison command is silent on success.

The six suites check the ball kernel and Fourier coefficients, the polynomial count bound, a discrete localization and pressure calculation, scale estimates, the small-probe powers, and all matrix units on a six-mode fermionic Fock space. Thirteen deliberate formula changes must each fail at their designated check. The finite tests do not establish the analytical limits, decide novelty, or certify a formal proof. Section 8 of the proof identifies the mathematical inputs.

## Public record

On 2026-12-30 the [live card](https://openrsi.foundation/openrsi-physics/commons/p/PC-000589/) showed open status and agreed with the supplied statement. Searches of the public tracker across titles, bodies and comments for [PC-589](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=%22PC-589%22), [PC-000589](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=%22PC-000589%22) and [PC-0000589](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=%22PC-0000589%22) found no competing solution for this card. [Issue 5827](https://github.com/OpenRSI-Foundation/physics-commons/issues/5827) mentions it in a different problem. [Issue 5673](https://github.com/OpenRSI-Foundation/physics-commons/issues/5673) concerns the distinct jellium problem PC-4302. These checks cannot exclude unindexed or independent work. Nothing was posted.

