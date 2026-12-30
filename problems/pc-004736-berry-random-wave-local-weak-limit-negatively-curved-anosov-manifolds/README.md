# Angular energy in local limits of individual surface eigenfunctions

**Partial Result** for [PC-4736 / PC-004736](https://openrsi.foundation/openrsi-physics/commons/p/PC-004736/)

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## Main result

A high-frequency eigenfunction can have a different directional spectrum at different typical observations. Even if averaging gives a uniform spectrum, a single plane wave with a random direction shows why that alone says little about the field law.

[The proof](proof.md) bounds these fluctuations for **every subsequential local limit of real normalized eigenfunctions on a closed surface**. No fourth-moment bound, spectral averaging, or assumption of quantum unique ergodicity enters the main estimate. The key comparison is equation (3). Conditional on the base and frame, the expected product of energies in disjoint bands of directions is at most the product supplied by the absolutely continuous base part of the semiclassical measure. The estimate deliberately excludes coincident directions.

Three consequences are worth separating.

1. **A fourth-moment bound for the diffuse part.** Along microlocally equidistributed sequences, split a limiting field into its individual plane waves and the part with continuous directional spectrum. The latter has fourth moment at most three at a point. The whole fourth moment equals $3/2$ times the expected sum of squared individual directional energies plus a remainder between zero and three. This applies to limits along a density-one subsequence of any real orthonormal eigenbasis on an Anosov surface. It concerns moments of the limiting law. Rare peaks on the original modes can escape weak convergence.
2. **A bounded test on actual eigenfunctions.** Divide a semicircle into $N$ angular bands and form the finite-jet observable $A_N$ of (1), a product of inverse factors in $[0,1]$. In the limit with frequency first, its expectation has lower bound $1/\mathrm{e}$. Formula (2) gives the exact excess in each local limit. On Anosov surfaces, saturation in the sense of (6) is equivalent to agreement through degree four with the Gaussian random wave in every patch limit. It also forces microlocal equidistribution. This step uses the [uniform-projection theorem, Theorem 1.1](https://arxiv.org/pdf/2611.18817), a preprint.
3. **A criterion for the full surface conclusion.** In addition to saturation, it suffices and is necessary that the next angular increment have vanishing first-order prediction against bounded exponentials of preceding increments, as specified in (7). Section 9 separately determines the full limit after a common random phase is applied to each band. That modification is for comparison only.

## Exact open boundary

The work does **not** prove or disprove Berry convergence. Neither the universal saturation in (6) nor the prediction identities (7) have been proved here for the original eigenfunctions. The argument does not settle the card's curvature $-1$ surface milestone or the higher-dimensional conjecture. The proof is mathematical prose. No Lean verification is claimed.

## Reading guide

| Where | Content |
| --- | --- |
| [Proof §§1–2](proof.md) | Statements, normalization, field topology and conditional angular spectrum |
| §§3–4 | Transverse products at Lebesgue points of possibly singular measures, spectral orthogonality, diffuse fourth bound |
| §§5–6 | Scalar defect, explicit finite-band error and stability, rigidity |
| §§7–8 | Prediction criterion and return to every fixed patch and frame |
| §§9–10 | Random phase comparison, examples, prior results and limitations |

## Reproduce the checks

From this directory run

~~~sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py
~~~

Compare stdout byte for byte with [verification_output.txt](verification_output.txt), for example with

~~~sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py | cmp - verification_output.txt
~~~

[verify_all.py](verify_all.py) is deterministic, single-process and single-threaded. It reads no data files and uses no network or third-party packages. It uses rational arithmetic, exact polynomial coefficients and rational bounds for series tails. It checks finite identities and examples, including ten deliberately false variants that must be rejected. The analytic trace argument, disintegration, limit passages and external inputs require mathematical review.

## Public comparison

The [live card](https://openrsi.foundation/openrsi-physics/commons/p/PC-004736/) was marked open when checked on 2026-12-30. Searches of the [public tracker](https://github.com/OpenRSI-Foundation/physics-commons/issues) across titles, bodies and comments under PC-4736, PC-004736 and PC-0004736 located no competing submission for this card. Two short-ID hits referred to GitHub issue number 4736 in unrelated PC-141 work.

Related public work includes [#14209](https://github.com/OpenRSI-Foundation/physics-commons/issues/14209) on fourth moments of actual modes and transverse traces, [#14282](https://github.com/OpenRSI-Foundation/physics-commons/issues/14282) on positive fourth-order observables, and [#12707](https://github.com/OpenRSI-Foundation/physics-commons/issues/12707) on stationary fields with finite fourth moments. The present argument adapts the graph trace, proves the absolutely continuous density comparison without a regular projection hypothesis, and controls the random angular energies in the weak laws before assuming fourth integrability. Section 10 states the proposed advances and comparisons. The search cannot certify priority. No public submission was made.
