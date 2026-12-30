# PC-8015 · Curvature, sector weights and contact bounds for the two-body Moore–Read-like state

**Partial Result** for [Physics Commons PC-008015](https://openrsi.foundation/openrsi-physics/commons/p/PC-008015/)

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## Main result

One can remove spherical curvature from a growing family of low-energy comparisons with explicit error bounds. A separate argument prevents the exact edge blocks from disappearing in the fixed-cap-particle thermodynamic limit. **Whether the two disk Hamiltonians agree remains open.**

Let \(n=N_A\), \(Q=(N-2)/2\), and choose the area fraction \(n/N\). The sectors are \(K=nQ-L_z^A=\lfloor(n-1)^2/2\rfloor+s\) for bounded nonnegative offsets \(s\). The circumference in magnetic lengths grows as \(\sqrt n\) for \(n\le N/2\).

* **A quantitative comparison.** If \(n\to\infty\) and \(n^4/N\to0\), replacing the sphere by a disk with the same full orbital amplitudes changes the projected weighted pair contact by \(O(n^4/N)\) in operator norm in the units of [§2](proof.md). The exact reduced-state eigenvalues down to \(e^{-n^2}\) change by \(o(1)\) on the **log** scale. Relative spectral gaps control the eigenprojections. The proof also controls bounded spatial observables after coordinate identification.
* **A nonvanishing theorem.** For a rotationally invariant two-body ground-state sequence, the largest unconditioned Schmidt probability in each such fixed \(n,K\) block has positive liminf. The proof uses a sharp threshold on the order of vanishing of dense symmetric polynomials, followed by a rotation argument with the outside-orbital probabilities retained. No bulk gap is assumed. We have no proof of singlet character at every size.
* **One limiting input.** Along a subsequence with sufficiently slowly growing cuts, the low entanglement energies and isolated cluster projections can be compared using a single limiting plane state. This uses the nonvanishing theorem. No rate for convergence of the ground-state amplitudes is claimed.
* **Fixed-angle information.** For sufficiently large \(n\), up to and including a hemisphere, the weighted pair contact is bounded below by \(10^{-5}n\) throughout the indicated sectors. At least \(\lfloor n/5\rfloor\) BW levels are bounded above by \(128n\) in the normalization of §2. This controls an integrated local observable for both sets of states. It leaves the finer level splittings undetermined.

## What the finite certificates show

At \(N=8,\ n=4,\ L_z^A=6\), the three lowest levels give the following rigorous intervals. Write \(r=(E_2-E_1)/(E_3-E_1)\), which is unchanged by any positive affine energy fit.

| Quantity | Enclosure |
|---|---|
| Exact entanglement \(r\) | [0.681232509, 0.681232510] |
| Projected BW \(r\) | [0.734177619, 0.734177620] |
| Mean overlap of the two rank-three projections, \(\mathrm{Tr}(P_H P_B)/3\) | [0.967880225, 0.967880226] |
| Squared overlap of the two lowest eigenvectors | [0.791319679, 0.791319680] |
| Excess weighted contact of the lowest entanglement state, in BW gaps | [0.280274791, 0.280274792] |

The high overlap of the two spaces conceals an appreciable difference between the leading states. The [full certificate](verification_output.txt) covers six sectors at \(N=6,8\), certifies the two unique full-sphere singlet ground states, and detects a contribution from the extended cap band in the last sector. The finite discrepancies do not imply a discrepancy at infinite size.

## Reproduction

Run from this directory with Python 3.10 or newer.

~~~sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py
~~~

[The verifier](verify_all.py) is single-threaded, offline and standard-library only. It constructs the physical and BW matrices, propagates outward integer intervals, checks spectral inertia and residuals, and requires six deliberate mutations to fail. [The recorded output](verification_output.txt) is the exact stdout. The numerical verifier checks finite certificates and supporting identities. The unbounded-size theorems rely on the arguments in [proof.md](proof.md).

## Relation to prior work

The [posing paper](https://arxiv.org/html/2312.07604v2) supplies the lowest-band convention, the area-matched cut, and finite-size evidence for the realistic two-body state. It leaves the scaling question open in Sec. IV B. The proposed advances here are the relative log-spectrum and eigenprojection estimates, the density-to-Schmidt-probability theorem, the joint reduction, the contact bounds, and the interval comparisons of individual levels and vectors. They use standard real-space orbital splitting and polynomial clustering ideas. References and the dependence of each claim on symmetry are detailed in the proof.

The live card showed open status on 2026-12-30. Searches of the [public issue tracker](https://github.com/OpenRSI-Foundation/physics-commons/issues) for PC-8015, PC-08015 and PC-008015 returned no matches. That search cannot establish priority.

