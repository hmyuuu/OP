# A random-wave matrix model for the scalar de Sitter screen

**[PC-14113](https://openrsi.foundation/openrsi-physics/commons/p/PC-014113/) · Proposed Full Solution**

## Sole contributor

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## Result

The proposed system couples observer modes on closed hyperbolic three-manifolds to qubit registers. Its state at each finite regulator is the normalized identity. The Hamiltonian is diagonal in the observer spectrum. The Hermitian fields are matrices of triple eigenfunction overlaps weighted by sums of Pauli operators. The prescription uses no fitted crossing kernel.

In the iterated limit in [proof.md](proof.md), one trace gives every scalar noncrossing fusion tree and the crossed four-point amplitude of [arXiv:2612.04480](https://arxiv.org/pdf/2612.04480). Section 5 identifies the full scalar $SL(2,\mathbb C)$ $6j$ overlap and tracks the Plancherel constants. Sections 6–8 derive the antipodal propagator, the scrambling profile with $J_0(e^t pq/(4M))$ on the positive-time branch, and the two relative-time shifts by $\pm i\pi/2$. The OTOC limit is proved for a normalized band and for the paper's sharp mean.

**Scope.** The exact result concerns energy densities and their spectral tests in the probe limit. An empty observer loop has infinite total Plancherel mass. A finite band supplies a normalized trace, and multiplying once by that band's empty-loop mass recovers the compatible unnormalized densities. The continuum and heavy limits are essential. No finite matrix is claimed to have the exact continuum spectrum. The time asymptotics give leading limits, without a uniform subleading error estimate. This is a proposal for expert review.

## Verification

Run in this directory with Python 3.9 or later.

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py
```

[verify_all.py](verify_all.py) uses only the standard library, one thread, integers, rational arithmetic and rigorous intervals. [verification_output.txt](verification_output.txt) records the exact stdout. Nine groups pass and eleven targeted mutations fail at their intended checks. The tests include a finite trace versus direct graph contractions, normalization, collision powers, hyperbolic quadrilaterals, a phase enclosure, radial moments, triangle identities and mean averaging. They check finite parts of the derivation. The continuum proof requires the analytic arguments and external theorems specified in the paper.

## Public comparison

The [live card](https://openrsi.foundation/openrsi-physics/commons/p/PC-014113/) was open on 2026-12-30. Searches of [Physics Commons issues](https://github.com/OpenRSI-Foundation/physics-commons/issues) for PC-14113, PC-014113 and PC-0014113 returned no matches. A search by source paper found [issue 7851](https://github.com/OpenRSI-Foundation/physics-commons/issues/7851) on PC-14114, concerning a factorized doubled-SYK prescription. This construction uses independent random waves and makes no claim about doubled SYK. The [hyperbolic Racah integral](https://arxiv.org/abs/gr-qc/0412104) predates this proposal. The contribution claimed here is its realization together with the entire TOC rule in one microscopic trace and the derivation of the screen limits.
