# PC-13572 · Local Plancherel law and bounded columns

**Partial Result** for [PC-013572](https://openrsi.foundation/openrsi-physics/commons/p/PC-013572/) on reconstruction of quantum boundary spaces for SL⁺_b(2,ℝ), [Conjecture 8.29](https://arxiv.org/pdf/2611.06907v1#page=99).

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## What the equations force

[The proof](proof.md) establishes two results under the boundary associativity hypotheses, allowing complementary labels and finite multiplicities.

1. **An exact local law for three-point coefficients.** Fix finitely many ordered pairs of nonvacuum copies. Form a matrix with those pairs as columns and the intermediate copies in a high principal-series window as rows. Normalize the coefficients by equation (1) of the proof. As the window moves to infinity at fixed positive width, the Gram matrix tends to the width times the identity. Every such window must contain a growing number of distinct coupled labels. Comparing a pair with its reversal also rules out nontrivial solutions with all coefficients real.
2. **Bounded multiplication on each input copy.** Fix an analytic first input. On any one irreducible copy in the second input, the product extends boundedly to the whole Hilbert space of that copy, with the sum over **all** intermediate copies in the output norm. For fixed nonvacuum inputs, a uniform upper bound on normalized squared coefficient mass in unit windows is necessary and sufficient for this estimate. The local law supplies it.

Section 7 proves closability, weak left-right commutation, a lower bound on the distance of each nonvacuum column from the compact operators, and uniqueness of any realization. **Existence remains open.** The missing estimate must control arbitrary finite sums of input columns with a constant independent of the finite set. The paper makes no claim of constructing the underlying quantum group in unproved parameter regimes.

## Proof guide

- Sections 2–3 derive a separation limit from crossing and control fixed output maps, including coincident poles.
- Section 4 locates the large-output wave packets in three explicit regions. Both projections of these regions enter the norm estimate.
- Section 5 takes the translation limit first and the frequency limit second. The residues give Gaussian tests that determine the matrix measure.
- Section 6 uses the two projections to sum the output norms with Schur's inequality.
- The appendix checks the fixed-label conventions against the [hyperbolic beta integral](https://arxiv.org/pdf/math/0607250#page=14). The discussion of prior work in Section 1 distinguishes the results from existing boundary and bulk arguments.

## Reproduction

Run from the directory containing the four files with Python 3.9 or newer. The [verifier](verify_all.py) uses standard-library integers and rational arithmetic in a single process and thread. It reads no external data and needs no network connection.

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py
```

To compare the exact stdout with the [reference transcript](verification_output.txt), run

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py | cmp - verification_output.txt
```

A successful comparison is silent. The verifier checks quadratic phases, two beta substitutions, contour and pole calculations, the piecewise linear envelope, and the stationary sets. For the last check it enumerates extreme rays in 168 closed polyhedral cases and verifies that all rays of each nonzero cone satisfy the same graph equations. The pole multiplicity examples supplement the general sumset proof. Nine deliberate mutations must fail their designated checks. An undetected mutation or an unexpected failure causes a nonzero exit.

These are finite checks. The analytic continuation, uniform estimates, measure limits and operator arguments require mathematical review of the proof.

## Public record check

On 2026-12-30 the [live Physics Commons card](https://openrsi.foundation/openrsi-physics/commons/p/PC-013572/) displayed PC-13572 as provisionally open, last checked by the site on 2026-12-18. Searches of titles, bodies and comments across open and closed issues and pull requests in the linked repository returned no matches for [PC-13572](https://github.com/search?q=repo%3AOpenRSI-Foundation%2Fphysics-commons+in%3Atitle%2Cbody%2Ccomments+%22PC-13572%22&type=issues), [PC-013572](https://github.com/search?q=repo%3AOpenRSI-Foundation%2Fphysics-commons+in%3Atitle%2Cbody%2Ccomments+%22PC-013572%22&type=issues) or [PC-0013572](https://github.com/search?q=repo%3AOpenRSI-Foundation%2Fphysics-commons+in%3Atitle%2Cbody%2Ccomments+%22PC-0013572%22&type=issues).

Searches by title fragments and source identifier surfaced two particularly relevant records. [PC-13570, issue 14016](https://github.com/OpenRSI-Foundation/physics-commons/issues/14016) treats the boundary correspondence and gives a conditional reconstruction criterion. [PC-13574, issue 11175](https://github.com/OpenRSI-Foundation/physics-commons/issues/11175) concerns bulk reconstruction with braided commutativity. Neither record claims the general boundary converse. This check covers the indexed public record at the time of search and cannot establish priority.
