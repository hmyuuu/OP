# PC-7524 · Partial Result

**Strong packing stability for convex and polyhedral moment regions, and a span bound for stabilized thin ends**

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## What is proved

[Physics Commons PC-7524](https://openrsi.foundation/openrsi-physics/commons/p/PC-007524/) asks for one bounded connected open target in real dimension at least six with infinitely many strict equal-ball packing deficits. **The unrestricted existence question remains open in this work.**

[The proof](proof.md) gives three results. Capacities are $\pi$ times squared radii. All embeddings extend over neighborhoods of the closed balls.

* **Theorem A, §§2–5.** If a bounded open convex moment region in dimension $n\ge2$ has volume $V$ and contains a closed axis-parallel cube of side $L$, every finite list of balls of capacities below $L/4$ packs under the strict volume bound. Thus $p_k=1$ for $k\ge\lceil n!V(4/L)^n\rceil$. Convexity here is in action coordinates. No regularity of the boundary or rationality of the supporting planes is assumed.
* **Theorem B, §6.** Strong stability also holds with a region-dependent positive threshold for connected open polyhedral moment regions with a finite conforming triangulation as specified in the theorem. This allows reentrant corners.
* **Theorem C, §7.** For the four-dimensional power-law end $y<(1+x)^{-p}$, $p>1$, times $n-2$ unit-area disks, the deficit has a sharp leading term when the range of the long action $x$ on each image is constrained. Write $t=(n!V/k)^{1/n}$. For allowed spans $5t\le D_k=o(t^{-1/p})$ the deficit is asymptotic to $t^{(p-1)/p}$. Without the restriction this gives an upper bound on the deficit. Inequality (9) also quantifies how many individual balls must extend far along the end to improve on that rate. The coordinate can be carried to a bounded realization. Its range there is still unbounded.

Theorem A uses the [Hamiltonian rearrangement and surface packing lemmas of the September 2026 ball-packing preprint](https://github.com/openai/math/tree/fd4aeeb2ee4fc729c18d98444fed42fd0529eeeb/preprints/Symplectic-Ball-Packings-in-Higher-Dimensions-September-23-2026/build). The new step constructs the required surface inside a sloping subgraph using a cyclic three-sheeted cover. A flow cancels the extra terms from rotating fiber sectors. A movable cut creates the slope on both sides while permitting exact volume allocation. Theorem B uses paired cones with movable apices. Theorem C combines the resulting estimate for thin boxes with nonsqueezing. See §§2, 7 and 8 for the literature and the distinction from known results.

## How to verify

Run in the directory containing [verify_all.py](verify_all.py) with Python 3.9 or newer.

~~~sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py
~~~

The expected stdout is [verification_output.txt](verification_output.txt). The standalone program uses one thread, no network, no input files, and only standard-library integer and rational arithmetic. Square roots are enclosed with integer square roots. A successful run exits with status zero after rejecting 15 deliberately invalid variants. A different rejection reason or acceptance of any such variant is fatal.

The verifier checks polynomial differential-form identities, monodromy, the exterior and puncture inequalities, the cut constants, and the following finite certificates.

| Example | Certificate |
| --- | --- |
| Shifted action cube $(1,2)^3$ | 384 balls of capacity $2499/10000$, split 145 and 239 using $\lambda=192/145$. The auxiliary capacity is $4999/20000$. The two compact rectangles in §4 have respective bounds $u\le(1-10^{-5})\min(1,1/\lambda')/3$, $b\le1-10^{-5}$ for $\lambda'=\lambda,1/\lambda$. Both integrated surpluses are positive. |
| Nonconvex three-dimensional moment region | Two tetrahedra share the triangle with vertices $0,(3/4,0,0),(0,2/3,0)$ and have opposite tips $(-3/4,0,\pm1)$. Translate all actions by two. The program assigns 999,999,937 balls of capacity $1/1000$ using integer prefix counts. It checks each moved cone, the shared cell's convexity, and cube containment by exact determinants. |
| Stabilized end, $n=3$, $p=3/2$ | At $t=1/64$, 192 slabs suffice for the constructive bound in §7. Separately the count in (9) is checked for a hypothetical packing of 3,145,727 balls of capacity $1/64$. |

The finite checks do not certify smooth embeddings, the cited theorems, or limiting arguments. Those require expert review of the proof. In particular, unbounded spans remain possible in a sequence approaching a supremum for a fixed ball count.

## Public status check

On 30 December 2026 the [live card](https://openrsi.foundation/openrsi-physics/commons/p/PC-007524/) displayed open status and a last-checked date of 13 December 2026. Searches of the public Physics Commons issue and pull-request index for [PC-7524](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=%22PC-7524%22), [PC-007524](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=%22PC-007524%22), and [PC-0007524](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=%22PC-0007524%22) found no matching submissions. This is a dated search result and gives no guarantee of priority.
