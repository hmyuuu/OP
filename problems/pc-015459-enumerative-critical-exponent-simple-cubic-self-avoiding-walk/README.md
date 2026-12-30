# PC-15459 · Counting self-avoiding walks on the simple-cubic lattice

**Partial Result** · Proposed proof for expert review · 2026-12-30

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## Result

Let $c_n$ count rooted nearest-neighbour self-avoiding step sequences in $\mathbb Z^3$ with free endpoint, let $\mu$ be their exponential growth rate, and let $b_n$ count bridges in the first coordinate. The proposed bound, uniform over lengths $n\ge2$, is

$$
 0\le \log(c_n/\mu^n)\le C(n\log n)^{7/19},
 \qquad
 0\le \log(\mu^n/b_n)\le C(n\log n)^{7/19}.
$$

This improves the power in the [classical three-dimensional upper estimate](https://link.springer.com/article/10.1007/s00440-021-01046-4) from $2/5$ to $7/19$, a difference of $3/95$. The same proof gives a finite-scale comparison with explicit constants in [proof.md, equation (10)](proof.md#5-erasing-intersections-and-retaining-all-the-information). The constants are large. The gain is asymptotic.

The proposed advance is a way to translate a bridge far from the endpoint of a half-space walk while retaining enough distinct connecting paths. Pairs of independently chosen bridges keep each straight portion of the route in a narrow tube. At each scale the displacement from the preceding scale spreads out the next portion. This bounds contacts with the original walk along the route as well as at the final translation. Erased loops are stored as pairs of bridges, which also gives the lower estimate at prescribed lengths.

**What remains open.** The problem asks whether $\log(c_n/\mu^n)-(\gamma-1)\log n$ tends to a finite constant $\log A$, and asks for $\gamma$. The new upper bound still grows faster than $\log n$. Even existence of a finite limit of $\log(c_n/\mu^n)/\log n$ is unresolved here. No value for $\gamma$ or $A$ is claimed.

## Reading and reproducing the work

- [proof.md](proof.md) contains the argument for all lengths. Section 2 supplies the blocks. Sections 3–4 control the length, weight and intersections of the connector. Sections 5–6 give the reversible counting argument and the exact-length comparison. All mathematical ingredients needed for the inequalities are proved there.
- [verify_all.py](verify_all.py) is a deterministic, single-process Python standard-library audit. It uses integers and exact fractions, with no network, data files, numerical estimate of $\mu$, random sampling or external packages.
- [verification_output.txt](verification_output.txt) is the captured standard output. From this directory, run

    ~~~sh
    OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py
    OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py | cmp - verification_output.txt
    ~~~

The verifier checks the rational power balances and constant inequalities, then tests the dyadic bounds at 68 choices of $k$ up to 256. It exhausts the 102,763 walks of lengths zero through seven and tests both unfolding and the full record-based reconstruction with a small connector and a fixed padding budget. It checks 343,872 combinations of a half-space walk, a bridge and a connector, including 20,508 cases with erasure. The geometric tests use two distinct equal-endpoint blocks, 216 displacements for four-run stages and an exact average over an earlier displacement box.

Nine deliberate mutations must fail for their specified reasons. These change the extremum rule, reflection, cyclic root, replay order, support of a displacement, two scale choices and two padding choices. Unexpected exceptions or surviving mutations stop the run. These finite tests audit the constructions and arithmetic. The argument for arbitrarily large lengths requires the written proof.

## Scope and source checks

The [Physics Commons card](https://openrsi.foundation/openrsi-physics/commons/p/PC-015459/) identifies an improvement to the three-dimensional correction bound as an entry point. The live [statistical physics index](https://openrsi.foundation/openrsi-physics/commons/fields/statistical/4/) listed the problem as open. The standalone page was unavailable to the web reader. Its [official public HTML source](https://github.com/OpenRSI-Foundation/openrsi-physics/blob/main/commons/p/PC-015459/index.html) matched the supplied statement and open status, with file blob SHA c8a98dbb3808040adce3eb1615ad7ad81bd50613. Searches of the [public issue tracker](https://github.com/OpenRSI-Foundation/physics-commons/issues) under PC-15459, PC-015459 and PC-0015459 returned no matching issues on the check date.

The literature comparison uses [the 1964 counting paper](https://doi.org/10.1063/1.1704216), [the 2019 survey](https://pmc.ncbi.nlm.nih.gov/articles/PMC6364616/) and [the historical review, Theorem 5.1(b)](https://link.springer.com/article/10.1007/s00440-021-01046-4). A [recent square-lattice preprint](https://arxiv.org/pdf/2612.12470) uses planar separation in its paired-reflection argument. Its results are not assumed here. The [Monte Carlo estimate linked by the card](https://arxiv.org/abs/1701.08415) is also independent of the proof. The search found no equivalent three-dimensional bound. Priority and correctness remain subject to independent review.
