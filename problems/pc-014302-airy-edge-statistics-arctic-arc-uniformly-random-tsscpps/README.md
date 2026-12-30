# PC-14302 · Airy statistics on the open TSSCPP arc

**Proposed Full Solution** · 2026-12-30 · For expert review

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

[Physics Commons card PC-014302](https://openrsi.foundation/openrsi-physics/commons/p/PC-014302/) · [Proof](proof.md) · [Exact finite checks](verify_all.py) · [Recorded stdout](verification_output.txt)

## Claim

For a uniformly random totally symmetric self-complementary plane partition of order \(n\), the edge paths about each fixed interior point of the circular arc converge to the Airy line ensemble. Theorem (1) gives convergence in the topology of uniform convergence on compact time intervals for finitely many lines. Formula (2) gives the pointwise lattice local limit for path-site correlations at any finite set of scaled times, with distinct spatial arguments on a common row. It includes the spatial lattice factor for each site.

The proof gives the arc \(X^2+Y^2=4\), the tangent and curvature, and both scale constants in an explicit Bernoulli path chart. Centering on the circle gives the stationary ensemble. Centering on its tangent subtracts a parabola. This addresses the open arc in the card. Free-boundary crossover, contact with the outer side, coalescing observation times on finer scales, and entrywise asymptotics of a chosen matrix representation are outside the claim.

## Review guide

1. **Geometry and ordinary input, §§1–3.** Two mirror conditions turn the symmetric cube into walks with staggered starts and free ends. A one-row spectral calculation identifies the ordinary circle, the density near its edge and a bound for ranks up to \(C\log n\).
2. **Height transfer, §4.** On the diameter, alternating sites in a sorted union of two independent samples of consecutive sizes have the ordinary hole law. A mean comparison separates the two samples. Two conditional height comparisons give uniform \(n^\epsilon\) rigidity in the sector.
3. **Outliers and line convergence, §§5–6.** Height errors alone permit isolated particles in the frozen region. Resampling around the largest excursion rules them out, including when the resampling window reaches the free end. The top lines then fit between those of two slightly different ordinary hexagons on a growing time window.
4. **Local probabilities, §7.** Shifted min-max inequalities give concavity for labelled masses. A quantitative lower bound for raising a prefix supplies enough spread to control lattice atoms uniformly over logarithmically many ranks. This permits summation of the labelled local limits.

The main outside asymptotic inputs are [Edge Statistics for Lozenge Tilings of Polygons, II](https://doi.org/10.1017/fmp.2024.16), Theorem 3.10 and Proposition 3.13 for **ordinary** hexagons, and [Brownian Gibbs property for Airy line ensembles](https://arxiv.org/abs/1108.2291), Theorem 3.1. In the first article's printed equation (2.10), the path argument includes a time multiplier that the tangent subtraction omits. The normalization paragraph in proof §1 uses its variable-side proposition with multiplier \(1+O(1/N)\), making the displayed discrepancy negligible. The argument requires no Pfaffian asymptotic or free-end fluctuation theorem.

The proposed advance is the quantitative transfer, outlier control and resulting two edge limits. Prior work already discusses the macroscopic prediction in [Asymptotic shapes with free boundaries, §5.2.4](https://arxiv.org/pdf/0908.1630) and [Correlations in totally symmetric self-complementary plane partitions, Conjecture 3.5](https://arxiv.org/pdf/2012.12623). The proof identifies which ordinary-tiling comparison method it adapts. Expert review of the analytic arguments remains necessary.

## Reproduction

From this directory, run

~~~sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py | cmp - verification_output.txt
~~~

The verifier uses one Python process, standard-library integer and rational arithmetic, no network, no files as input and no random choices. A silent successful comparison means exact byte agreement. The checks cover

- independent enumeration of symmetric cube ideals and sector paths through order five, comparing entire configurations
- packed path counts, complementary Vandermondes, tilted transition probabilities and bridge avoidance bounds
- 243,336 independent sample pairs for the diameter identity, with a separate mean comparison
- spectral-projector diagonal entries against forward and reverse path counts
- conditional laws for 6,553 bridge and 858 free-exit exterior data sets
- 219,805 shifted sorting inequalities, count tails, rational circle points, density and scaling constants, and comparison exponents.

Twelve deliberate mutations must each fail their designated check. An unexpected failure or an undetected mutation terminates the run. These finite tests do not prove convergence or verify the cited theorems.

## Public status check

On 2026-12-30 the live card matched the supplied problem and listed it as open. Public issue searches in [physics-commons](https://github.com/OpenRSI-Foundation/physics-commons/issues) and [openrsi-physics](https://github.com/OpenRSI-Foundation/openrsi-physics/issues) returned no matches for PC-14302, PC-014302, PC-0014302 or TSSCPP in titles, bodies and comments. Search visibility and indexing limit this check. No submission was made.
