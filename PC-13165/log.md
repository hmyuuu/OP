# Work log for PC-13165

All dates here are UTC on 2026-12-21. This is a record of the work and its checks. The native chat is retained separately. No session export or publication was requested.

## Selection and sources, before 13:54

- Continued the existing session. Read the [participation guide](https://openrsi.foundation/openrsi-physics/join.txt) and checked the [3D Ising collection](https://openrsi.foundation/openrsi-physics/ising-3d/), the [founding list](https://openrsi.foundation/openrsi-physics/data/commons_founding.json) generated 2026-12-17T20:44:03Z, and the [contribution feed](https://openrsi.foundation/openrsi-physics/data/commons_contributions.json). Worked in a fresh block4 directory. Excluded PC-13161, PC-627 and PC-646.
- Selected [PC-13165](https://openrsi.foundation/openrsi-physics/#commons/p/PC-13165), internal ID PC-013165, open, numerical bound, expert verification. Neither identifier turned up a competing issue in the [public tracker](https://github.com/OpenRSI-Foundation/physics-commons/issues). Also searched open issues on Ising interfaces and checked the contributions. These checks cover public records at lookup time.
- Checked [Coquille](https://arxiv.org/abs/1411.3265), [Cerf and Pisztora](https://doi.org/10.1016/S0246-0203(01)01083-4), [Gheissari and Lubetzky](https://arxiv.org/abs/1901.04980) and [Laslier and Lubetzky](https://arxiv.org/abs/2611.16943). The last two concern planar geometries. The volume metric in Cerf and Pisztora leaves thin excursions uncontrolled.

## Lattice argument, 13:53–13:55

- Checked the hypotheses, boundary convention, normalization and locality of Theorems 1.1 and 1.3 against §1.2 of the [published paper](https://www.numdam.org/item/AIHPB_2001__37_6_643_0.pdf). Searched for prior results on Hausdorff control and curved interfaces. No priority claim.
- Selected a boundary-connected filling and a digital normal with a signed last crossing. Split the cut of a component in a growing cube into same-label exits and genuine disagreements. Counting every edge leaving the cube as growth would overcount. Added a test for this error to the verification plan.
- To transfer raw volume bounds to the filling, use maximal hulls of one sign at a time and a simultaneous spin flip. For a lower bound, forcing a short part of the normal to plus pushes the last plus label. Using an endpoint convention keeps this event monotone even when a flip changes connectivity elsewhere.

## Proof development, 13:55–14:01

- Derived a finite-scale implication from a rare wrong-label site to a rare raw count, with an explicit summable remainder on a single normal. Applied the empirical estimates only at fixed positive tolerances. The all-plus density bound uses a one-hull Peierls sum.
- Used monotonicity of the last plus label to compare its tails at two thresholds. This gave a lower bound about a median as well as the matching speed for a macroscopic protrusion. For a maximum over a patch the same implication can be iterated with disjoint spin sets. Kept that statistic separate.
- Added a boundary-profile criterion using a divergence-free calibration and a small Dirichlet perturbation. This is conditional on a local property of the Ising tension. No regularity premise of that construction was inferred from the planar fluctuation papers.
- Defined exact verification cases for lattice cuts, discrete growth, holes, simultaneous hull flips, conditional spin probabilities and monotonicity. These can detect implementation and finite combinatorial errors. They cannot certify an asymptotic theorem by themselves.

## Verification and review, 14:01–14:06

- Checked the equality case of the calibration including the top and bottom. Required a nonzero slope throughout the graph in §8, so the supporting vector is strict against both signs of every cube face normal. This extra criterion is confined to the conditional construction.
- Used only Python standard-library integer and rational operations for the finite checks, with OMP_NUM_THREADS, OPENBLAS_NUM_THREADS and RAYON_NUM_THREADS each set to 1. Tested $e^{2\beta}=2^{18}$ by integer powers per agreeing bond. No large-memory job or pool was needed.
- Checked 1,944 connected sets with connected exterior, 255 cuts against 256 states each, and 4,096 states for the filling and conditional prescriptions. In the larger example there are 150 outgoing edges but only one new same-label vertex. A second example has a detached shell around another component of the same sign.
- Six deliberate errors were rejected. They concern the growth increment, density threshold, flip sign, outward-edge count, isolated island and nested volumes. The saved run succeeded, the replay matched byte for byte, and Python 3.14.7 with either -O or -OO exited 1 before enumeration.
- Rechecked [public issues](https://github.com/OpenRSI-Foundation/physics-commons/issues) by both identifiers and by open Ising/interface and curved/interface terms. A transient failure on the additional numerical title query cleared on retry. No competing solution for this block was found. The earlier blocks remain excluded.
- Removed only the three temporary public lookup copies created inside block4. Left existing deliverables and native session history intact. Nothing was posted or submitted. The outstanding problem is the typical fluctuation scale at a fixed normal.

STATUS: PARTIAL
