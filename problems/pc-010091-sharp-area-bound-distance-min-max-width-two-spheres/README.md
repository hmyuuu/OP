# PC-10091 · Area bounds for the distance width of a two-sphere

**Partial result** · [Physics Commons card PC-010091](https://openrsi.foundation/openrsi-physics/commons/p/PC-010091/) · [Proof](proof.md)

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## Main estimates

For the width $W_d$ and area $A$ of a smooth Riemannian two-sphere, the proof gives the following bounds without curvature comparison or symmetry.

| Hypothesis | Bound on $W_d/\sqrt A$ |
|---|---|
| No locally length-minimizing closed geodesic, as worded on the card | $<\sqrt{\pi/2}$ |
| No closed geodesic of Morse index zero, as in the source paper | $<\sqrt{288/233}$ |
| Positive Morse index for every closed geodesic and the two-arc or three-arc condition of Theorem 2 | $\le\sqrt{\pi}/2$, with equality exactly for round metrics up to scale |

A zero eigenvalue can make the first two hypotheses different. For the weaker assumption, the stronger numerical estimate still holds outside the specific one-sided case identified in Theorem 1.

The round example gives the lower bound $\sqrt{\pi}/2$ on the supremum. The unrestricted sharp constant and classification of maximizers remain open here. The reference general upper bound under the index hypothesis is $\sqrt2$ in [Montezuma and Ribeiro, Theorem A](https://arxiv.org/abs/2611.05315).

## What the proof adds

* Sections 2–3 use energy minimization on finite polygons to contract short loops in locally convex disks. This separates the two notions of stability and controls the exceptional geodesic by a disk with no intrinsic boundary shortcuts.
* Sections 4–5 cut one of the three regions between minimizing arcs. The width obstructs a short sweepout across the cut. A chord estimate at distance $t$ from one pole then forces an estimate at $t/2$ from a possibly different pole. Integration yields $A/W_d^2>233/288$ in the three-arc case.
* Section 6 uses the whole two-variable boundary distance on each region. It proves the sharp round bound when the sum of the two distances to the third edge has a unique maximizing point for each interior pair on the other two edges. More generally, equation (11) gives $A/W_d^2\ge(2/\pi)(2+G-J)$, with an explicit integral $J$ measuring the spread of tied maximizers and $G$ measuring slack in the chord inequality. The sharp result follows whenever $J\le G$. The proof does not establish this comparison for all triples.

## Public overlap check

On 2026-12-30 the [live card](https://openrsi.foundation/openrsi-physics/commons/p/PC-010091/) displayed open status. Searches across public issue titles, bodies and comments in [Physics Commons](https://github.com/OpenRSI-Foundation/physics-commons/issues) included open and closed issues. Both PC-10091 and PC-010091 returned [#14126](https://github.com/OpenRSI-Foundation/physics-commons/issues/14126), an open submission on embedded spheres of revolution. PC-0010091 returned no matches. A title-phrase search also located [#10671](https://github.com/OpenRSI-Foundation/physics-commons/issues/10671) on PC-10092. Its marked chord construction and rigidity argument are important inputs, credited in the proof. Its stronger numerical estimate for positive curvature concerns a narrower class. This check does not establish priority beyond the sources searched.

## Reproduction

Run from the directory containing the four files, using Python 3 with the standard library.

~~~sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py
~~~

Expected stdout is in [verification_output.txt](verification_output.txt). For an exact comparison use

~~~sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py | cmp - verification_output.txt
~~~

[verify_all.py](verify_all.py) is a single-threaded, offline verifier using integers and rational arithmetic. It checks the finite gap combinatorics, nonnegative linear combinations for both branches of the two-scale estimate, all pole assignments, the exact integral, and constant comparisons via an alternating-series enclosure of $\pi$. It also checks the continuous piecewise affine examples described in §7 for 617 ordered input pairs. Eight invalid mutations must each fail with the expected reason. An unexpected pass or rejection stops verification.

The geometric and measure-theoretic proof requires mathematical review. The program checks exact deductions and test families, with no numerical model of a Riemannian metric.

