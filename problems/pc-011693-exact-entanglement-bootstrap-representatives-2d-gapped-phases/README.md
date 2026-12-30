# PC-11693 · Exact bootstrap representatives from local perimeter interactions

**Status — Partial Result**

## Sole contributor

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## Theorem

For a class of two-dimensional projected entangled pair states (PEPS), a condition on the tensor of **one sufficiently large block size** implies the existence of an exact gappable-boundary bootstrap representative in the same phase. The virtual symmetry is the regular action of any finite group. After scalar normalization the tensor Gram operator must agree up to a small relative error with the exponential of a local perimeter Hamiltonian on the invariant subspace, with the specified kernel. Equations (1)–(3) of [the proof](proof.md) give the precise bounds. Fixed finite-range perimeter interactions may be noncommuting and arbitrarily strong, with the required side length depending on their strength.

The proof constructs a uniformly gapped path on tori and terminated disks, allowing fixed blocking and product ancillas. It also proves a gap for the ordinary two-by-two PEPS parent along a direct filter interpolation. At the finite-group endpoint, explicit disk states satisfy the bulk and physical-edge entropy equalities and agree jointly on shared interiors and coincident boundary segments. An interacting example has nonzero correlations at every separation before deformation.

**Open gap.** No argument here puts every homogeneous gapped phase with a gappable boundary into this tensor class. The result gives neither a universal proof nor a counterexample. The size bound is sufficient and can be very large. The mathematical claims are proposed for expert review.

## Verification

Run from this directory using Python 3.10 or newer.

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py
```

[The verifier](verify_all.py) uses only standard-library integer and rational arithmetic, runs on one thread and needs no network or data files. [Recorded stdout](verification_output.txt) includes the following checks.

- A sufficient-size witness with group order 6 and 131,584 cells per side, plus the dimension-independent commutator budget for the auxiliary path.
- Nonabelian frame and patch checks for the permutation group on three letters, direct partial traces on overlapping disks and 36 binary entropy identities.
- A 64-chunk transfer calculation, three rational matrix tests of the gap identity and a periodic 16-spin covariance calculation.
- Eleven deliberately invalid controls, each rejected by its intended check.

Small instances check individual steps. The large-size witness checks inequalities without constructing the exponentially large tensor. The analytic proof establishes the all-size statements under its hypotheses.

## Problem and overlap check

The [canonical live card](https://openrsi.foundation/openrsi-physics/commons/p/PC-011693/) listed the problem as open. A 2026-12-30 search of the [public issue tracker](https://github.com/OpenRSI-Foundation/physics-commons/issues) under PC-11693, PC-011693, PC-0011693 and the title found no competing submission for this card. Issue number 11693 concerns a different problem. This search cannot establish priority. The proof gives links to the definitions and related work.
