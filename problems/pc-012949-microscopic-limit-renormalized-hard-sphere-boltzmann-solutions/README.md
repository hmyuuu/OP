# PC-12949 · Microscopic limit for renormalized hard-sphere Boltzmann solutions

**Partial Result** · [Live problem PC-012949](https://openrsi.foundation/openrsi-physics/commons/p/PC-012949/) · [Proof and references](proof.md)

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## What is settled here

The answer depends on what is assumed about preparation of the particles. If chaos means convergence of every fixed marginal to a product, **the universal assertion is false**. If the gas is drawn from a product conditioned only on initial nonoverlap, the manuscript gives positive results with a precise remaining gap. That second interpretation motivates the partial classification.

| Preparation and data | Claim in the manuscript |
| --- | --- |
| Conditioned products, general physical bounds, either geometry | **C, §7** gives all-time compactness uniformly against each bounded test, strong initial trace, a free-transport estimate and strong spacetime compactness of velocity averages, including averages after Lipschitz renormalization. |
| Conditioned products in expanding open space | **A, §§2–5** gives uniform-in-time strong one-particle convergence to a mild and renormalized solution with entropy production. The extra assumption (1) is a small spatial envelope integrated with a Gaussian weight in the relative velocity $v-x$, and a finite full integral with that weight. The example has infinite third physical velocity moment. |
| Conditioned products on the torus | **B, §6** controls the first $L$ terms of the Boltzmann expansion with error $O(t^L)$ after taking the particle limit under a spatial envelope with finite $L$-th velocity moment. At $L=2$ this includes every homogeneous datum with the physical bounds. Formula (5a) identifies the initial renormalized response, taking the particle limit first. |
| Arbitrary chaotic densities on the torus | **D, §8** gives exact initial one-particle density, independent initial velocities and $O(k^2/N)$ total variation error from a stationary product for a fixed time interval. A heavy-tailed example violates the renormalized equation. The construction correlates positions to exclude future hits. |

A–C cover both the fixed-particle and grand canonical preparations specified in §1. The canonical datum has unit mass. Theorem D uses the fixed-particle model. Its forward exclusion mechanism has a [published precursor, §4](https://arxiv.org/pdf/1612.03722). The quantitative velocity-ordered construction prescribes the input velocity law, including unbounded speeds. The ordered-tree method builds on [the path expansion in §§II–IV](https://arxiv.org/pdf/2205.04110). The manuscript states its dependencies and supplies the modified estimates. These are proposed analytic results for expert review. No priority or independent validation is asserted.

**Open boundary.** For general conditioned products, identifying a renormalized solution on a positive time interval under only the physical bounds remains open here. Compactness does not identify correlations at incoming contact or commute a nonlinear renormalization with weak convergence. The finite expansion cannot be restarted from a correlated positive-time law. No selection result is claimed.

## Reproduce the checks

Run from this directory with Python 3 and its standard library.

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py
```

The exact expected stdout is [verification_output.txt](verification_output.txt). To compare it directly in a shell with pipeline failure propagation, run

```sh
set -o pipefail
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py | cmp - verification_output.txt
```

[The verifier](verify_all.py) uses integer and rational arithmetic, one thread, no data files and no network. It checks the moving contact law and flux, graph recursion against direct inclusion-exclusion, paired signed collision histories, cut multiplicities, bounds and a finite model of the conditional covariance identity. Ten mutations must each fail their check. The tests do not certify the continuum arguments, in particular the change of variables through collision histories, null sets, strong convergence or entropy passage.

## Public status check

On 2026-12-30 the [live card](https://openrsi.foundation/openrsi-physics/commons/p/PC-012949/) showed open. Searches of the [public issue tracker](https://github.com/OpenRSI-Foundation/physics-commons/issues) across titles, bodies and comments under PC-12949, PC-012949, PC-0012949 and the exact title found no competing submission. The sole match, [issue 5781](https://github.com/OpenRSI-Foundation/physics-commons/issues/5781), cross-references the card in a different problem about inelastic spheres. This is a search snapshot. Nothing was posted.
