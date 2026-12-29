# PC-015753 · Partial Result

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

[Problem card](https://openrsi.foundation/openrsi-physics/commons/p/PC-015753/) · [Mathematical argument](proof.md) · [Exact checks](verify_all.py) · [Recorded stdout](verification_output.txt)

## Claim for review

For a periodic array in **three dimensions with spherical scatterers**, the manuscript proposes a proof of the weak invariance principle and the single-cell local limit theorem, both at collisions and in continuous time. It assumes disjoint closed lifts of finitely many balls per unit cell and that every straight line hits a ball interior. It imposes no singularity-complexity bound.

The stronger local statement in §7 tracks the lattice shift, the flight-time sum in a fixed real interval, and the initial and final collision states together. It gives a bound summable over atypical collision counts. Section 8 uses both endpoint states to handle balls cut by cell faces and to normalize the two incomplete flights under Liouville probability. If the collision covariance is $V$ and the mean flight time is $a$, the flow covariance is $V/a$.

**Open boundary.** This leaves both questions for general nonspherical tables in dimension three and for all dimensions at least four. It makes no assertion for a weaker horizon convention that permits a full straight line avoiding every obstacle interior. The proof gives the absolutely convergent collision Green–Kubo series and the triangularly weighted flow formula. It does not establish absolute integrability of the continuous velocity correlation.

## What the proof uses and adds

The principal external input is [*Sinai billiards and the Lorentz gas in dimension three*, arXiv:2612.34990v1](https://arxiv.org/abs/2612.34990v1). Section 2 of the manuscript itemizes the results used. They include the standard-family estimates and the uniform CLT in the proof of Proposition 11.1. For the arithmetic argument, qualitative mixing is used on every cubic finite cover, invoking Remark 2.4 after scaling. If one assumes only the conditional theorems of the preprint, this mixing is an additional input.

| Manuscript | Contribution proposed here |
| --- | --- |
| §3 | A weighted block argument for the joint path limit and a reversal estimate for tightness |
| §4 | Exclusion of measurable lattice and clock phase relations by crossing wave fronts, a circulation calculation and finite covers |
| §§5–6 | A Fourier estimate from cancellation of two phase groups, with summable corrections when the geometric coupling changes partners |
| §§7–8 | Joint local inversion, a local bound away from the mean clock, and the passage to physical cells at fixed time |

The key steps for expert review are the transfer of measurable phases to the two surface families in §4.2 and estimates (15)–(18) for the moving partner in §6.2. The second step uses the construction inside the preprint's coupling proof. The present argument has no independent formal or peer review.

## Reproduction

Run in this directory with Python 3.

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py | cmp - verification_output.txt
```

The second command is silent on an exact match. The single-threaded verifier uses only standard-library rational arithmetic and sparse polynomial identities. It reads no files and makes no network requests. It checks signs and constants in the path, circulation, phase and renewal arguments. It also integrates 121 rectangles in the two age variables for a rational example with flights crossing cell faces. The example tests the cell accounting only. Ten mutations must each fail at their designated check.

These checks cover finite calculations. They do not validate the external billiard theorems, certify the limiting arguments or resolve the expert-review question.

## Public record

On 2026-12-30 in Taipei, the live card was open and designated for expert review. Searches in the [public tracker](https://github.com/OpenRSI-Foundation/physics-commons/issues) over titles, bodies and comments returned no matches for [PC-15753](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=%22PC-15753%22), [PC-015753](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=%22PC-015753%22) or [PC-0015753](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=%22PC-0015753%22). This is a search snapshot. Priority has not been independently established. No material was posted.

