# PC-7507 · Spectral intervals at both edges of the Penrose Robinson-triangle Laplacian

**Partial Result** · [Live problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-007507/) · [Proof](proof.md) · [Exact verifier](verify_all.py) · [Expected stdout](verification_output.txt)

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## What the result establishes

Suppose a spectral gap lies entirely within distance $r$ of either edge of the infinite triangle graph. For sufficiently small $r$ its width is at most **$C r^{3/2}$**, with a constant independent of the tiling and the gap. Equivalently, every window wider than this bound in either edge layer contains spectrum. The two edges are 0 and 6.

More precisely, for the density of states $\nu$ normalized per triangle and the cell conductivity $a>0$ defined in §3 of the proof, every interval $I\subset[0,r]$ or $I\subset[6-r,6]$ satisfies
$$
       \left|\nu(I)-\frac{|I|}{4\pi a}\right|\le C_1 r^{3/2}.
$$
The constants are existential. **Arbitrarily narrow gaps could still accumulate at both edges.** Whether a whole interval is present remains unresolved.

## Contribution and prior work

The public [PC-7508 submission #14031](https://github.com/OpenRSI-Foundation/physics-commons/issues/14031) gives a power improvement with an unspecified exponent. Its [cell argument](https://github.com/gitchw/physics-commons-contributions/blob/975ea15b681ab55849d0ac568ac79cdfce96000a/pc7508/proof.md) is credited and included in the proof. The edge reflection is also prior work, recorded in the [correction to #13933](https://github.com/gitchw/physics-commons-contributions/blob/ddf58b6fbd48c669286be77ec3f0227c3cf2a2bd/pc7509/proof.md).

The new estimate compares the graph and continuum operators on their low-energy spectral subspaces to order $k^3$ in wave number, equation (2). It transfers spectral windows in both directions, equation (36). The proof uses an exactly verified bound on how many triangles disagree after specific translations, then controls the harmonic coordinate and its conjugate one frequency band at a time. This gives the explicit exponent $3/2$ without a logarithmic factor.

The [card](https://openrsi.foundation/openrsi-physics/commons/p/PC-007507/) and [companion problem](https://clopen.solutions/OP-00027/) were open when checked on 2026-12-30. All-state searches of the public repository for [PC-7507](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=%22PC-7507%22), [PC-007507](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=%22PC-007507%22) and [PC-0007507](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=%22PC-0007507%22) found no matching issues or pull requests. A subject search identified the related submissions above. These are search results, with no claim of exhaustive priority or independent review.

## Reproduction

Use Python 3 with its standard library. The verifier runs single-threaded with integer arithmetic and reads no external data. To reproduce the saved output, run

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py
```

For a byte comparison, run

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py | cmp - verification_output.txt
```

A successful comparison prints nothing. The verifier checks all 40 orientations and hands, directed seam words, the rotation indices for tensor mixing, the close-pair closure, and the 187-state overlap recurrence. It checks squared distances and strict interior intersections by two exact formulas each. The recurrence is tested as a vector equality, so multiplication by the same transition matrix propagates it to every greater depth.

The seven expected rejections cover a reversed seam, a missing child, an omitted close pair, a deleted transition, an early recurrence, an altered count and a wrong translation chord. The process fails if any corrupted case passes or fails for an unexpected reason.

The program verifies the finite claims in §§2–3. The passage to the infinite graph, elliptic estimates and spectral argument require mathematical review of [proof.md](proof.md). No finite-patch eigenvalue extrapolation is used.
