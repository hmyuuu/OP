# PC-11613 · The correlated-tuple bound follows from the single-permutation bound

**Full Solution** · [Physics Commons PC-011613](https://openrsi.foundation/openrsi-physics/commons/p/PC-011613/)

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## Result

**Yes.** Suppose the one-permutation conjecture holds with a positive exponent $\alpha$ on the density parameter. Write $n=\sum_i N_i$ and $L=\lceil\log_2(2n)\rceil$. For a jointly $\delta$-dense tuple, a coherent $T$-query algorithm with access to the permutations and their inverses has bias against independent uniform permutations at most

$$
 \operatorname{poly}(1+T,L)\,\delta^{\min(\alpha,1/2)} .
$$

The component sizes may differ arbitrarily. For fixed tuple length, $L$ is bounded by a constant plus the largest individual logarithm. The conclusion is conditional on the single-permutation conjecture, as requested in the [source question in §4.3](https://arxiv.org/pdf/2411.14416#page=21).

## How the reduction works

The [proof](proof.md) starts with a pair of permutations for which the joint density parameter tends to zero while revealing one component determines the other. It then avoids conditioning on a full component.

1. Independent random swaps on sparse graphs produce a nearly uniform tuple. Reweighting the complete experiment gives the target joint law exactly, including its correlations.
2. The central estimate, equation (10), controls the reweighting when any $k$ edge schedules are prescribed. The proof doubles a moment at each step and bounds the number of extra positions that must be fixed to retain a well-mixing graph.
3. One permutation supplies the finite random bits by comparisons of disjoint pairs. Every restriction of $r$ images affects at most $r$ edge schedules. The estimate therefore controls the density of the single permutation at every restriction size.
4. Following a card forward or backward decodes an oracle answer. A common good event covers every input in both directions, including coherent choices of a component.

In the range $\delta\ge n^{-2}$, the reduction uses a permutation of size $O(nL^9)$, with density parameter $O(\delta L^2)$ and $O(TL^{14})$ queries. When the parameter exceeds one the desired estimate is trivial. Smaller $\delta$ is handled by total variation. The bounds concern query complexity, with unrestricted computation between calls.

## Reproduction

Run in the directory containing these files with Python 3 and its standard library.

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py
```

The [verifier](verify_all.py) runs on one thread, uses no network or input files, and computes with integers, fractions and rational interval bounds. Compare with [the recorded stdout](verification_output.txt) using

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py | cmp - verification_output.txt
```

A successful comparison is silent. Each `REJECT` line records an intentionally incorrect variant that failed its designated check. A surviving variant or an unexpected failure terminates the verifier with an error.

| Part of proof | Independent checks |
| --- | --- |
| §§1–3 | Parameter inequalities, the matching-sign example in both orientations, walk weights, path transpositions and congestion |
| §4 | Conditional moments of orders 2, 4, 8 and 16 on $S_4\times S_3$, including a marked edge, an extra conditioning step and interval bounds for entropy |
| §5 | Two-half convolution and exact joint reweighting in a finite model, Poisson quantile cells, chronological and reverse evaluation |
| §6 | All 13,327 partial bijections of six symbols in each direction, including restrictions that touch a single member of a comparison pair |

The eleven negative controls test the parameter choices, density, routing, moment bound, likelihood denominator, decoding direction and comparison independence. The finite models isolate individual proof steps and use small parameters for exhaustive enumeration. The general implication rests on the mathematical argument in [proof.md](proof.md).
