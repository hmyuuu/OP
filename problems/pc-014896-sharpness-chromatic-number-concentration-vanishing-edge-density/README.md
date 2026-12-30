# PC-14896 · Sharpness of chromatic-number concentration for vanishing edge density

**Partial Result · proposed proof for expert review · 2026-12-30**

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

[Problem card PC-014896](https://openrsi.foundation/openrsi-physics/commons/p/PC-014896/) · [Proof](proof.md) · [Verifier](verify_all.py) · [Recorded output](verification_output.txt)

## Main results

The proposed results give very different widths within the card's density range. Write $L=\log n$ using natural logs. All concentration intervals are chosen before sampling the graph.

**Two consecutive integers suffice** with high probability if $p\gg n^{-1/2+\delta}$ and
$$
       L^2(p-2/L)-17\log L\longrightarrow-\infty .
$$
In particular this includes every fixed power $p=n^{-\beta}$ with $0<\beta<1/2$, choosing $\delta<1/2-\beta$. For the smooth family $p=2/L+K\log L/L^2$, the coefficient 17 is sharp for this conclusion. At $K=17$ there is a rounded normal subsequential limit with unbounded support after integer centering. For fixed $K>17$ there is a normal subsequential limit on scale $L^{(K-17)/4}$. See Theorem D.

**The peak width at $p=c/L$**, for fixed $2<c<8/3$, has scale
$$
                 n^{1/2-1/c}L^{-17/4}.
$$
Any diverging multiple suffices on the full sequence. On one subsequence, intervals carrying probability tending to one must have length divided by this scale tending to infinity. On another subsequence two consecutive values suffice. For example, $c=5/2$ gives the power $1/10$, whereas both scales in the card have power $1/2$ here. See Theorems A and C. Section 5 also gives normal subsequences beyond this range.

**Nearly square-root fluctuations occur at some vanishing densities.** For $N$ a power of two and $N\le n<2N$, set $p=1-\exp[-1/(20\log\log N)]$. Theorem B gives an $n$ in every sufficiently large block for which every interval of probability at least $0.9$ has length at least a constant times
$$
         \sqrt N\,(\log N)^{-45/2}(\log\log N)^{-7/4}.
$$
This matches $p\sqrt n$ up to logarithmic powers infinitely often. This example by itself does not distinguish the card's two scales, since they differ by a sublogarithmic factor here.

## How the argument works

The proof counts unlabelled colour partitions and reweights by the edge count. Conditioning on the exact list of independent sets of one exceptional size exposes the random shift in the threshold. Its magnitude depends on how many subsets of the list could serve as colour classes. The overlap calculation keeps track of pairs of colourings choosing different subsets. For smaller $p$, expanding the common edges into connected components keeps the error small even for large colour classes. A separate planting comparison gives the blockwise lower bound.

For review, the main estimates are (13) for the two regions of the overlap matrix, (22)–(26) for conditioning on rare events, and (28)–(31) for the half-unit correction to the threshold. The random center in (2) is an intermediate estimate. Section 5 derives the deterministic interval conclusions.

## Open boundary and prior work

The optimal width for arbitrary prescribed densities in the entire range remains open in this work. In particular the proof does not give the full-sequence peak upper bound at $p=c/L$ for $c\ge8/3$, nor a matching width law for general $p\gg1/L$ tending to zero. Theorem B uses a density held fixed within each block. Formula (2) leaves rounding probabilities unresolved when the center is extremely close to an integer.

The [source paper](https://arxiv.org/abs/2201.00906) gives the benchmark upper bound. A [December 2026 manuscript](https://hexagonmath.org/2612.08071v1) already reports two-point concentration below $(2-\varepsilon)/L$ and a breakdown of certain moment methods above this scale. The overlap with that claim is acknowledged. The proposed advances here include the second-order transition, the conditional rounding formula above the leading threshold, and upper and lower bounds for the actual chromatic number. None of the recent manuscripts is used as a theorem. Section 7 of the proof records the literature and elementary dependencies. Priority and the asymptotic proof require independent review.

The live card displayed open status. Read-only searches of the [public tracker](https://github.com/OpenRSI-Foundation/physics-commons/issues) using [PC-14896](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=%22PC-14896%22), [PC-014896](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=%22PC-014896%22) and [PC-0014896](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=%22PC-0014896%22) found no competing issues under these spellings at the time of review. No material was posted.

## Reproduction

Run this in the directory containing the four files.

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py | cmp - verification_output.txt
```

The first command prints the expected transcript. The second is silent on a byte-for-byte match. The verifier is standalone, single-threaded Python using the standard library, integers and exact fractions. It reads no data files, uses no network, and needs no random seed.

* It enumerates all unordered partitions through nine vertices and checks generating-function, multiplicity and diagonal identities. It also sums overlap tables with unequal underlying vertex sets, enumerates connected graph weights through six vertices and checks the joint deficit and subset counts.
* It checks the tilted first and second moments by summing a seven-vertex conditional graph experiment in two orders. A separate exhaustive six-vertex experiment checks planting, variance and disjoint-list multiplicities.
* It brackets actual crossings of independent-set expectations for $p=5/(2L)$ and the $K=17$ family. Logarithms use 152-bit outward integer bounds, range reduction and the positive odd-power series for twice the inverse hyperbolic tangent with a geometric remainder. The brackets concern expectation crossings only.
* Eleven deliberately incorrect variants must each fail at the named check. The verifier fails if a mutation survives or fails for an unexpected reason.

These are finite consistency checks. They neither certify estimates at infinity nor establish novelty.

