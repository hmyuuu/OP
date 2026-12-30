# PC-5228 · Local distinguishability of Moore–Read quasiholes

**Partial Result** for [PC-005228](https://openrsi.foundation/openrsi-physics/commons/p/PC-005228/)

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## What is proved

For four quasiholes at the vertices of an equatorial square, the worst local error **strictly decreases at every even step from 2 through 12 electrons**, simultaneously for every geodesic disk radius $0<r\le\ell_B/4$. The minimum hole separation is $(\pi/2)\sqrt{(2N-1)/2}\,\ell_B$. The error takes a supremum over all disk centers and all number-conserving contractions supported before projection, and minimizes over complex scalars separately for each compression.

At radius $\ell_B/4$ the certified bounds are

| Electrons | Lower bound | Upper bound |
|---:|---:|---:|
| 2 | 0.03540305 | 0.03691862 |
| 4 | 0.01249119 | 0.01304196 |
| 6 | 0.00624601 | 0.00674063 |
| 8 | 0.00552808 | 0.00594240 |
| 10 | 0.00316942 | 0.00363068 |
| 12 | 0.00264832 | 0.00312302 |

These are bounds on the full operator optimization. A restricted coherent orbital supplies the lower bound. The upper bound controls the trace norm in all local particle sectors using two angular derivatives of the one-body matrix and an explicit multiparticle remainder. Exact polynomial subdivision covers all centers.

A separate **all-size theorem** reduces the full conjecture at fixed $M$ to one scalar test per center at one arbitrarily small fixed chart radius. Compare expectations of the same bounded function of two local point configurations under two sampling laws. One uses different rows of a squared wavefunction determinant and the other uses independent rows from independent draws. Both integrals have nonnegative weights and stay bounded away from zero. If their difference is $\Delta$, the local operator error on any fixed concentric disk is bounded by $\sqrt\Delta$ times a factor growing slower than any power of $1/\Delta$ as $\Delta\to0$. The converse bound and sharp order of loss over general fermionic lowest-Landau-level codes are proved as well.

**Open step.** No estimate here forces $\Delta\to0$ for separated Moore–Read holes. The finite ordering gives rigorous evidence for the four-hole milestone. There is no extrapolation beyond 12 electrons and no claim to the affirmative full-scope Lean checker.

## Files and reproduction

* [proof.md](proof.md) contains the analytic proofs, the exact Slater recurrence, the continuum certificate and the literature context.
* [verify_all.py](verify_all.py) recomputes the finite-size certificate from the two-electron polynomial and checks selected algebraic identities.
* [verification_output.txt](verification_output.txt) is the unedited standard output of the command below.

Run in this directory with Python 3.10 or newer. The recorded run used Python 3.14.7.

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py
```

The program is offline and single-threaded, with only standard-library integer, rational and outward-rounded interval calculations. Allow several minutes for the 12-electron case. Seven negative controls must fail as indicated by the `REJECT` lines. They change the exchange factor, coincidence sign, spherical harmonic frequency, seed sign, one recovered coefficient, orbital normalization and a selection rule. An accepted mutation or a failed bound terminates the run with an error. Modular evaluation is only an independent cross-check of the Pfaffian at the two largest sizes. All extrema and final comparisons use unreduced exact arithmetic. The analytic arguments require human review.

## Scope and public record

The [live card](https://openrsi.foundation/openrsi-physics/commons/p/PC-005228/) was listed as open when checked on 2026-12-30. A search of titles, bodies and comments in the public Physics Commons issue tracker for [PC-5228](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=is%3Aissue+%22PC-5228%22), [PC-05228](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=is%3Aissue+%22PC-05228%22) and [PC-005228](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=is%3Aissue+%22PC-005228%22) found only a related [bosonic gap proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/4113) mentioning the first spelling. No competing submission was found in that search. The [context discussion](proof.md#6-context-dependencies-and-remaining-question) distinguishes the claims here from existing overlap, particle-reduction and braiding results. This check cannot establish priority exhaustively.
