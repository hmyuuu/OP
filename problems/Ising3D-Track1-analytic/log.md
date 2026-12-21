# Work record · Track 1, Analytic understanding

All times below are UTC on 2026-12-21. The native conversation remains separate and intact. No external posting was authorized or performed.

## 14:43–14:45 · Selection

Continued the existing session after reading the [participation guide](https://openrsi.foundation/openrsi-physics/join.txt) earlier. Created a fresh block6 directory. Rechecked the [live 3D Ising collection](https://openrsi.foundation/openrsi-physics/ising-3d/). Track 3A lists proved foundations, the page ends after Track 3, and Track 1 invites exact Ising-specific analytic statements. Selected its “Analytic understanding” goal. It has no separate PC identifier.

Searched [Physics Commons issues](https://github.com/OpenRSI-Foundation/physics-commons/issues) including open and closed status filters for 3D Ising with Track 1, Ising with OPE and Lee–Yang, and unrestricted searches for analytic understanding, Lebowitz and Ising CFT titles. [Issue 4312](https://github.com/OpenRSI-Foundation/physics-commons/issues/4312) concerns the different PC-10886 target and direct bootstrap bounds. Avoided using its data or targeting that question. No matching submission on spherical spin averages, current intersections and radial spectral tails was found.

## 14:45–14:49 · Analytic route

- Consulted the [recent construction preprint](https://hexagonmath.org/pdf/2612.02399v2), especially Theorem 1.1. Treat the required continuum properties as explicit hypotheses. No independent certification of the construction.
- Examined direct bounds on a scalar three-point coefficient. Chose a broader question linking a pair-state spectrum and a cubic-state spectrum to a lattice random-current probability, using the shell rather than a point insertion. The shell average is a well-defined variable for spin dimension below one.
- Derived the leading short-time contribution of a close pair on opposite spheres. The small-angle density on the two-sphere gives the exponent from the codimension-two integral. The key technical tasks are to control the configurations with more than one close pair and to prove a one-sided finite spectral-cutoff error before any possible numerical application.
- Checked [Aizenman and Duminil-Copin](https://arxiv.org/abs/1912.07973) for the current identity and [Newman and Wu](https://arxiv.org/abs/1708.08820) for Lee–Yang closure and factorization. Decided to recover the imaginary zeros from the same radial data. No numerical CFT data, fits or numerical predictions are needed.

## 14:49–14:54 · Proof

- Normalized the uniform spin average using the exact chord density on the two-sphere. Integrated the finite-volume random-current identity before taking any limits. The resulting probability involves no hypothesized continuum cluster law.
- Bounded the derivative of a separated correlation by reflecting the exterior in a sphere around one insertion. Used the pairing bound on the resulting norm. Under each normalized pairing measure, angular chords within a pair and between two different pairs have different laws. This gives the double-collision estimate (13).
- Used the identity term in a single spin-pair collision to obtain (10). Passed to a sharp tail by Laplace transforms and monotonicity. Squared increments supply a positive tilted measure for the extension to exponential insertions.
- Derived the Lee–Yang constraints, first-zero bounds and finite spectral-cutoff allowance. The cutoff estimate bounds moment sums even in the absence of a finite-energy remainder for the asymptotic ratio. No critical data were evaluated. The preprint's publisher describes only partial human verification. Its claims remain explicit assumptions here.

## 14:54–15:01 · Exact checks and refinement

- Computed spin moments on a free eight-spin cube with rational weights and independently summed the two-current union by empty, odd and positive-even edge types. Cross-checked 256 source masks, all 531,441 union patterns and two nonnegative profiles. Verified the roots of both finite fugacity polynomials using rational Sturm chains and tested the zero-power constraints through the sixth power sum.
- Derived the linear spectral series and checked its remainder for 42 rational cases. The test parameters exercise the algebra and are not critical estimates. Also checked 169 cross-pair and weighted increment coefficients and 96 cutoff specializations.
- Added the level-two and level-four scalar terms. The level-two term can vanish, so checked that the level-four term then survives throughout the allowed range. Confirmed the polynomial identities on a degree-determining grid and added the sixth negative control.
- Rechecked the tracker, including status-specific spherical, radial spectrum, current and Lee–Yang searches. Two intermittent connection failures cleared on retry. Found no matching solution. This is a public-record check and carries no priority guarantee.
- Used Python 3.14.7 in isolated mode with OMP_NUM_THREADS, OPENBLAS_NUM_THREADS and RAYON_NUM_THREADS all set to 1. The final verifier passed with six expected rejections. Its saved output replayed byte for byte. Both -O and -OO exited 1 before computation. Only the five requested files were produced in this directory.

The completed item is the conditional analytic relation in Track 1. The construction of the continuum theory is outside this claim. Nothing was posted, registered, submitted or sent externally.

STATUS: COMPLETE
