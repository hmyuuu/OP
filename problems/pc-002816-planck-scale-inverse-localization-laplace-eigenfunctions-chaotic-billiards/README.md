# PC-2816 · Exact vertical waves in circular Dirichlet stadia

**Partial Result** for [Physics Commons PC-002816](https://openrsi.foundation/openrsi-physics/commons/p/PC-002816/)

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## What the proof gives

Fix a stadium with semicircle radius $r$ and straight rectangle $(-rt,rt)\times(-r,r)$. Outside an exceptional set of positive aspect ratios $t$ of Hausdorff dimension at most $1-1/12000$, the proposed proof gives the following affirmative cases using single real unit Dirichlet eigenfunctions of arbitrarily high energy.

* At a point $z_0$ of the patch in the closed rectangle, use the physical vertical direction in the prescribed frame, $d=E_{z_0}^{T}(0,1)^T$. Every target $a\sin(d\cdot X+\beta)$ with $|a|\le 1/(r\sqrt t)$ and arbitrary phase occurs to any required tolerance on a positive-area set of nearby centers.
* The zero target works in every interior patch, including either wing.
* For fixed $t$ as above, even the center can be prescribed outside a set of dimension at most $2-1/4800$, with the same regional restrictions on targets. The proof supplies rates on growing rescaled balls and a limiting distribution of profiles along the selected eigenfunctions.

The aspect ratio is fixed before taking the high-energy limit. Each approximation uses one eigenfunction at its own eigenvalue, without local amplitude rescaling. The results apply to every closed ball and every lower cutoff.

**Open boundary.** General entire Helmholtz waves, other directions or larger amplitudes, nonzero targets confined to wing patches, arbitrary exceptional lengths, exterior Neumann stadia and closed hyperbolic surfaces remain unresolved here. The proof does not identify whether a particular given number such as $t=1$ belongs to the exceptional set. The estimates are asymptotic with unspecified constants. They do not specify a practical energy cutoff. The result gives no counterexample to full inverse localization.

## Why the quantitative estimate matters

The key step of [the proof](proof.md) is §3, a power estimate $O(n^{-1/80})$ on a resolvent trace at the threshold of a semi-infinite strip closed by a circular cap. Comparing the flux of a fourth horizontal derivative with the flux of an angularly averaged wave at the arc bounds the energy of outgoing channels. Sections 4–5 turn this into a simple eigenvalue and a squared norm error $O(n^{-1/2000})$ for every horizontal index $1\le k\le n^{1/2000}$, for a density-one set of vertical integers $n$ with a quantitative exceptional count. Section 6 passes from these exact eigenfunctions to positive area and prescribed centers. The appendices address possible loss of mass at the joining diameters.

The [original source](https://arxiv.org/abs/2502.01291) motivates the problem. [A related preprint](https://arxiv.org/abs/2609.36501) studies stretching that also deforms the caps. The argument builds on [PC-7256](https://github.com/OpenRSI-Foundation/physics-commons/issues/9442) and [the proof linked from PC-6797](https://github.com/OpenRSI-Foundation/physics-commons/issues/14349). In particular the latter already gives qualitative norm approximation along a subsequence for fixed horizontal indices in a range of lengths. The proposed advances are the power bound, the growing family of simple levels in every large dyadic block, dimension estimates and quantitative profile statements. Section 1 identifies the pinned sources, and the proof develops the specialized arguments it uses. These public submissions and this manuscript are subject to mathematical review.

On 2026-12-30 the live card matched the supplied snapshot and displayed open status. Searches of the [public tracker](https://github.com/OpenRSI-Foundation/physics-commons/issues) using PC-2816, PC-002816, PC-0002816 and the title phrase found no competing submission for this card. This search cannot establish priority. Nothing was posted.

## Reproduce the finite checks

Run from this directory in a shell with pipeline failure reporting enabled.

~~~sh
set -o pipefail
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py | cmp - verification_output.txt
~~~

A successful comparison is silent. The [verifier](verify_all.py) uses integer and rational arithmetic, runs in one process and one thread, and reads no data files or network resources. Only the comparison command reads the [saved stdout](verification_output.txt). It expands the polar differential operators through order five, checks rational channel identities, the probe bound, exponent balances, projection estimates, grid counts and wall signs. Twelve deliberate mutations must fail at their named checks. The verifier exits unsuccessfully if a mutation survives or fails for a different reason.

The analytic proof requires human review. The script checks finite parts of the argument and supplies no formal verification of the PDE estimates, limiting statements or novelty. The card lists Lean as its checker. No Lean proof was produced or checker verdict obtained.

