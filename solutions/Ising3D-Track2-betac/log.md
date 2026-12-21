# Work record for the fifth block

Times are UTC on 2026-12-21. The native session is retained separately. This note is a work log, not a session export.

## 14:11–14:15 · Selection and literature

Continued the checkpoint after reading the [OpenRSI guide](https://openrsi.foundation/openrsi-physics/join.txt) earlier in this session. Created a new block5 directory. Excluded PC-13161, PC-627, PC-646 and PC-13165. Checked the live [3D Ising collection](https://openrsi.foundation/openrsi-physics/ising-3d/) and [issue tracker](https://github.com/OpenRSI-Foundation/physics-commons/issues). The surface-pinning and exact-data entries have live solution issues. The titled Track 2 row “Narrower certified βc interval” is open and has no separate PC identifier on the page. Searches for Ising with critical coupling, cubic, certified, connective constant and 3D Ising titles found no live competing solution to that row. The slow founding-list transfer was stopped after the collection itself established the unnumbered target.

Read [Qiu, arXiv:2611.31872v1](https://arxiv.org/abs/2611.31872v1) including the comparison in §1, the normalization and prism estimates in §3, the transfer inequalities in §§4–5 and the infrared approach in §6. The older walk constant in the collection is disputed in Qiu's footnote 1. Exclude that constant entirely. Use the rational interval in Qiu's Theorem 1.1 as the comparison. Use no simulation or bootstrap data.

## 14:15–14:16 · Approach

Strengthen the local integral on the disordered side. Extend the comparison graph in the four transverse directions to include additional returns. Keep the ten specified occupation bits and the five shape weights so the large published transfer estimate can be applied as a lemma. Contract the new finite spin sum as a cycle of four small matrices. Use nonnegative polynomial coefficients for a rigorous panel bound and exact integer checks on every pattern and local allocation. No fitted input or point prediction.

## 14:16–14:21 · Inputs and finite reductions

- A direct GET of the 10 MB community contributions feed timed out after 75 seconds. The open status and absence of an apparent live competitor are based on the public collection and live issue searches. No claim is made about unindexed activity.
- Verified the correction of the older 4.7114 value in [Clisby, Liang and Slade, §7.2](https://doi.org/10.1088/1751-8113/40/36/003). The main argument uses [Qiu's preprint](https://arxiv.org/abs/2611.31872v1) and [certificate archive](https://doi.org/10.5281/zenodo.24487984). Looked up the archive's public source files via the GitHub connector. Executed no downloaded code.
- Tested a 44-site graph with an outer ladder on each ray. Replaced simple endpoint panel estimates by Cauchy–Schwarz, a moment lower rule and Simpson's upper rule for polynomials with nonnegative coefficients. Found rational half-edge allocations by a small exact dictionary simplex calculation. The resulting charges are checked directly, so no optimizer is required for replay.
- On the ordered side, inspected the high caps for all field words, the endpoint residual radius and the multiplier groups. The six frozen odds used in the preprint are unnecessary for the new high-cap-only comparison. Identified nine exterior spins whose favorable indicators dominate a product law even with the eight sources fixed.

## 14:21–14:27 · Improving the estimates

- Computed the 512-term corner average exactly and used 7/100 as the uniform source odds. Optimized a 14-class bound, then retained only 13 nonnegative integer multipliers for direct verification. Used energy fluctuations conditioned on the center for tighter slopes.
- Applied the path growth argument in both directions and used Cauchy–Schwarz for its geometric mean. Extended the comparison from 44 to 52 sites with full four-spin corner columns, then to 100 with four outward squares. All decisions used proved inequalities or their rational slack. No critical estimates from simulations or bootstrap were used to tune the choices.
- Selected 187/877 as the interpolation reference from the preceding convergence tests and used seven panels. Recomputed the entire table with integer spin sums. Rounded the allocation down and allowed slack on the vertex threshold. Derived the decimal endpoints using the 24-term atanh bound after the rational inequalities had been fixed.

## 14:27–14:35 · Checks and documentation

- A new scale test initially expected a free global spin. The contraction fixes the left hub, so there are 99 free spins at zero weight and the correct factor is $2^{99}D^{202}$. Corrected the test. The uniform factor cancels in (5). A separate zero-panel enumeration then agreed on all 123 orbits. Also checked the 34-site star geometry, the shared exterior sites and absence of unintended source factors.
- Reran all 6,400 path, 676 chord and 240 vertex comparisons. All passed. Five deliberately incorrect claims were rejected. Python 3.14.7 replayed the saved output byte for byte. Both -O and -OO returned 1 immediately. All computations were single-threaded with OMP_NUM_THREADS, OPENBLAS_NUM_THREADS and RAYON_NUM_THREADS set to 1. No large-memory transfer job was launched.
- Compared the embedded 120 absolute numerators, their common denominator, the 14 upper field caps and the exact error radius directly with A's two source data files. Verified that all class transitions of the original archived flow are compatible with the cube labeling used here. The large transfer and field enumerations in A remain cited inputs.
- Rechecked the public tracker using the preprint identifier, “Narrower certified”, “3D Ising” with “Track 2”, and Ising with “critical temperature”. No competing live solution to this row was found. Removed only the three temporary downloads in block5. Preserved the native session, previous root files, block3 and block4. No publication, posting or registration occurred.

STATUS: COMPLETE
