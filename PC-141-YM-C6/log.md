# Research log for PC-141

Times are UTC, 21 December 2026. This is a working log. Keep the original session separately for export and redact it before any release. No publication or other external write was made. Shell work uses OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1 and Python isolated from site packages with bytecode writes disabled.

## 12:02–12:05 — Intake and choice

* Opened join.txt first. The web reader could not resolve the page and the first wrapper assumed the wrong result shape. Direct sandbox DNS also failed. A read-only HTTPS GET with network permission succeeded. Read the site's data/commons_founding.json filtered on no == 141 and data/commons_contributions.json filtered on problem == "PC-141" with curl and python3 -ISB. Both identify #693 and #1760. The parent is open and expert-reviewed.
* The pretty collection URL gave an empty reply and the Zenodo API response did not parse as JSON. Read the live site index to locate data/yangmills.json and fetched the public site repository's default-branch file via the GitHub connector. Blob 9035db5f66de20039c0f98c65f9c1bb7b682f8d6, marked 2026-12-19, 83 blocks. Read the open targets and compared the lattice, perturbative and spectral options. GitHub search of OpenRSI-Foundation/physics-commons for "PC-141" across states returned 25 hits including unrelated matches. B18, C1, C7, C9, C11, D12 and R11 already have active submissions. For "YM-C6" only #4208 and #4220 appeared, both challenges. Read the relevant challenges and decisions, including the distinction between a lattice limit and physical scaling. C6 explicitly invites a spectral or variational upper estimate.
* Read #693 and #1760, their decision threads and the lattice manuscripts at 1ea97df7f0575841cb8b8a5344927349856627cc and ceec9ffaa50292dff130e81c7c1a2108f2b07d85. Their coupling regimes or assumptions differ. Opened Chatterjee arXiv:1803.01950 Problem 5.1 and Shen–Zhu–Zhu arXiv:2204.12737. The DOI reader for the older transfer paper failed. Searched for weak-coupling plaquette correlations, Gaussian limits and vanishing lattice mass. No priority inference from missing search results.

## 12:05–12:07 — Approaches to YM-C6

* First considered a subsequential Gaussian curvature limit via compact link variations and closedness. A possible random harmonic component makes naive Wick substitution unsafe. A pressure comparison and site chessboard bound should give the uniform moments even for translation-invariant Gibbs components.
* Considered a truncated heat-kernel decomposition. Controlling the residual covariance by slow variation alone would require very long smoothing times. Switched to a spatial difference test. Its high-order cancellation should make the infinite-volume inverse Laplacian summable with weights. Compute the mixed pairing of a squared difference with the actual plaquette by two integrations by parts. Use a reflected positive matrix to transfer the estimate, with the test self-pairing at the same separation as denominator.

## 12:07–12:09 — Replacing the spatial test by time differences

* A spatial mixed test would give a logarithmic loss from comparison to the norm at time zero. A better route uses the same cancellation on the straight time line. Along it, changing the root only conjugates every field by the same matrix. Color moments are rotation invariant by local gauge invariance. A third difference in one field makes the weighted Hodge kernel summable, with cost proportional to the square of the step. Subtract the actual two-point contractions to get this estimate for a fourth cumulant. Five differences of the two coincident arguments force three on one argument.
* The two-point remainder after the Maxwell kernel may have an unknown constant. Recover its first differences by interpolation. For the squared plaquette pairing at separations n, 2n, 4n the leading two profiles after fifth differences should therefore be powers -8 and -4. Positivity at 4n controls cancellation at 2n. Comparison with n bounds the spectral edge without a log. Balancing n² / sqrt(beta) with n^-8 gives n of order beta^(1/20). Need to verify constants, the weighted kernel, and the disintegration argument.
* Also read the Clay statement, the Springer abstract for Lüscher (1977), and Chatterjee arXiv:1602.01222 for context. No finite-volume strict-positivity inference will be used.

## 12:09–12:10 — Quantitative checks

* Derived a heat-kernel estimate from the Poisson shift identity. Split the large-time heat kernel into four factors and apply one coordinate derivative to each, including three from the cancelling stencil. Weighted first moment cost per output is at most 88 + 256 in units of h². Four outputs suffice.
* Proposed the bounds 9/100 to 14/100 for n⁴ K(n) at n >= 100. Ran a python3 -ISB fractions.Fraction check of the negative terms in the fifth difference. Lower estimates for the filtered K and K² after scaling were 4217/103680 and 829239599/107495424000. The low-momentum upper estimate with pi > 3 was 73205/524288. A tail allowance of 0.001 would be too loose, so use 0.0001. The proposed second scale gives a lower intercept of 12099/5000000.
* Tracked the link-dependent generator at vertices reached by a negative last step. It acts by a right translation in that case, so no divergence correction is discarded. For closedness use the six cyclic adjacent swaps of three directions. The cumulant error uses the actual pairings and a third difference, with the remaining two differences estimated by triangle inequality.

## 12:10–12:12 — State scope and live cross-check

* A direct read of the deployed data/yangmills.json failed during TLS setup. A limited retry with curl --compressed succeeded. Its 219614 bytes give Git blob 9035db5f66de20039c0f98c65f9c1bb7b682f8d6, matching the repository. Confirmed the exact YM-C6 wording, the count of 32 open nodes, and the three listed sources. The issue search "plaquette correlation" returned zero matches. Read the #4220 outcome on group comparisons.
* Drafted the state and moment arguments. Translation-invariant conditioning needs the full half-space inequality because the conditioning variables can involve temporal links. Kept a proof at both cut types. Used the exponential moment of a count to transfer a torus estimate to arbitrary invariant Gibbs states. The bound is uniform after the infinite-volume limit at each fixed coupling.
* Strengthened the goal to spectral weight between two positive energies. The ratio of the second and first filtered moments controls the high energies. The third versus second ratio controls the near-zero energies. This avoids interpreting a possible vacuum atom as mass going to zero.


## 12:13–12:14 — Metric correction

* While writing the Poisson bound I noticed that the earlier first-moment estimate used Euclidean distance where the weight is the sum of coordinate distances. Cauchy–Schwarz gives sqrt(32), bounded by 6, instead of sqrt(8). Updated the two integrals to 112 and 448, giving 2240 across four slots. Use 2500 in (9). The next bound 10^15 remains valid. This correction is checked in the verifier.


## 12:14–12:16 — Completing the derivation

* Used the one-sided three-point derivative at dyadically doubling scales. Its error is a third difference divided by step size. Averaging the forward and backward derivatives at adjacent sites recovers a first difference up to a third difference. This gives the modulus 10^16 |t| beta^(-1/4).
* Wrote the three-scale argument with a sufficient condition n^10 / sqrt(beta) <= 10^-60, i.e. beta >= 10^120 n^20. Chose cuts x=lambda^n in [2^-18,1/2]. The two rejected tails of the second filtered moment cost at most 5/16 and 1/3. The remaining mass gives beta² nu(window) >= 10^-6 n^-8. This is a sufficient bound with large constants, with no extrapolation to ordinary couplings.


## 12:16–12:19 — First verification and an all-coupling extension

* Ran the tree, cubical stencil, free-word and quaternion probes individually by python3 -ISB. Ran python3 -ISB verify_all.py and python3 -ISB -O verify_all.py. The first full check passed and the optimized run refused with exit 1. The three faulty controls were rejected for the intended reasons.
* Reviewed the component conditioning, time alignment of the transported fields, the weighted inverse, Fourier normalization and five-difference calculation against the draft.
* For a separate fixed-coupling argument first considered controlling multiplication by a plaquette in all boundary representations. In fact one rank-one kernel suffices. Retain the constant and degree (1,1,1,1) features on the four edges in the cut kernel. The squared coefficient cost for P-m is at most 1+64/beta^4. Gauge averaging across the cut preserves this inequality on the whole slice. The resulting integrand contains two squared plaquettes and the other edge kernels, and pointwise domination then costs only exp(-4 beta). Far half-space multipliers should pass the inequality to components. Conditioning one link per plaquette gives an explicit positive lower bound.

## 12:19–12:21 — Sharp amplitude

* Added (2a). For the cut-kernel proof average over endpoint gauge transformations on both variables. The one-sided temporal Haar integration agrees with this average. Chose nonnegative invariant event approximants to justify pointwise comparison after the replacement.
* Revisited Chatterjee arXiv:1602.01222, especially the small-box discussion and boundary treatment. Search on Gaussian plaquette correlations and weak-coupling free energy found related free-energy, Higgs and anisotropic results. Decided to isolate an additional SU(2) estimate using tiling by reflected free boxes with matched boundary bins. A coupling ratio cancels the determinant, so no limit of Gaussian determinants is required.
* Parameters for the extra argument are block side L=floor(beta^(1/20)), curvature cap L² log(beta) after rescaling, and tree link size O(r L³ log(beta)). The per-site action error is O(r L^9 log³(beta)). Plan to use the mean energy to fix the zero-frequency constant for all six orientations. Averaging one argument of the cumulant then controls it even at coincident points.


## 12:21–12:24 — Additional results and audit

* Finished the pressure comparison by applying the conditional tangent inequality at the original coupling on a much larger box, taking its size to infinity through multiples of the block side. This avoids presuming differentiability of the limiting pressure. The mean energy per vertex approaches 9/2. Positivity of the variance of a line average gives six lower bounds on the residual constants. Their sum is small, determining each separately. Averaging one cumulant slot gives a uniform absolute error of order beta^(-1/80) log(beta)^(3/4).
* Repeated the GitHub connector searches for "PC-141" and "YM-C6". Same counts, 25 and 2. Highest returned PC-141 solution number was #4435. The two C6 mentions were the same challenges. Checked the three canonical arXiv abstract pages used in the bibliography.
* Added exact checks of the 256 quaternion monomials for the cut, reflected block geometry and scaling powers. The fourth negative control omits reflections. Ran python3 -ISB verify_all.py and observed all intended rejections.
* Included the limiting energy convolution. Two exact integrations give the same factor 2203992115/5376 multiplying (log 2)^8/pi^4, with n going to infinity after beta. This proves optimality of the lower-bound power in n without making a claim of an optimal exponent in beta.
* On rereading the tail estimate in Section 7 I found that the pointwise prefactor can exceed 1/2. Replaced that unsupported factor by 1 in both the proof and verifier. The result still lies below 1/10000. Reran the program against the pre-correction output and the printed certificate was unchanged. Made the ergodic conditioning, signed cube faces, choice of root and summation by parts explicit.


## 12:25 — Final reproduction

* Ran the following from the workspace root with all three thread counts set to 1.

```sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1
python3 -ISB verify_all.py > verification_output.txt
python3 -ISB verify_all.py | diff -u verification_output.txt -
python3 -ISB -O verify_all.py
python3 -ISB -OO verify_all.py
```

* The capture exited zero and diff produced no output. A separate subprocess check matched all 1608 bytes, empty stderr, and four expected negative controls. Both optimized invocations exited 1 with the expected refusal. Checked the five filenames, source URL forms, math delimiters and absence of personal paths in the files. No temporary data files were used.
* The unresolved issue is a strictly positive lower bound on the infinite-volume plaquette rate at each fixed sufficiently large coupling. No extrapolation from the upper estimates establishes it. The package is a partial result for review. Preserve the full native session separately. Its raw tool output can contain environment paths and transient web parameters, which require redaction before sharing.

## 12:25 — Route A coordination

* Updated the opening of proof.md to name the open YM-C6 block and the Route A reflection-positivity and transfer-matrix strategy at fixed lattice spacing. The results and verifier are unchanged. Reran python3 -ISB verify_all.py piped to diff -u verification_output.txt - with pipefail enabled. Exit zero and no differences.
