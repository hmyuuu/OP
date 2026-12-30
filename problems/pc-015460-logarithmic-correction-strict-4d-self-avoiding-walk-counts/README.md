# PC-15460 · Strict four-dimensional self-avoiding-walk counts

**Partial Result · proposed theorem for expert review**

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

For the exact model in [Physics Commons PC-015460](https://openrsi.foundation/openrsi-physics/commons/p/PC-015460/), the [proof](proof.md) gives the following bound at **every** length $n\ge2$.

$$
 0\le \log(c_n/\mu^n)\le C(n\log n)^{5/17}.
$$

The power of $n$ in the upper bound decreases from $1/3$ to $5/17$. This is a power saving for the logarithm of the normalized count. The same argument reduces the power from $2/5$ to $7/19$ in three dimensions. The classical comparison is [On the Number of Self-Avoiding Walks. II](https://doi.org/10.1063/1.1704216), summarized in [Lectures on Self-Avoiding Walks, equations (1.23) and (1.26)](https://arxiv.org/abs/1206.2092).

**What remains open.** The card asks whether $\log(c_n/\mu^n)-\frac14\log\log n$ converges to a finite real number. The estimate leaves room for much larger corrections and does not prove divergence of $c_n/\mu^n$. Section 8 gives an upper bound for the strict susceptibility that also leaves its predicted logarithmic factor unresolved.

## What changes in the proof

The main new step replaces a short straight translation by a sequence of random auxiliary bridges with increasing displacement scales. The walk can spend many steps on a translation while the number of possible realizations pays for most of those steps in the count.

- **Section 3** stops the walk when its largest unfolded coordinate span first reaches $q$. The span increases by at most one per step. Unfolding in all coordinates produces a family in one box with common endpoint and length, of total critical weight at least $\exp(-C\sqrt q)$.
- **Sections 4–5** construct an explicit probability distribution on translations. The proof bounds both the probability of each endpoint and the probability of each entire path.
- **Sections 6–7** use the preceding random displacement to control intersections over a whole new stage. A short initial random bridge supplies this displacement for the first stage. Recording erased loops and factor lengths recovers the original walk.

The proof is self-contained. No weak-walk theorem, numerical estimate of $\mu$, or scaling assumption enters it.

## Reproduction

Run from the directory containing these files.

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py
```

For a direct comparison with the [saved stdout](verification_output.txt), run

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py | cmp - verification_output.txt
```

The [verifier](verify_all.py) uses Python standard-library integer and rational arithmetic, one thread, no data files and no network. It exhausts the scalar words through ten steps, strict walks through six steps in both dimensions, the complete $q=2$ stopping families, and paths with the required endpoint extrema through seven steps for loop erasure. It also checks finite translation laws, including 240,000 four-dimensional stage realizations, exact contact averages, inverse maps and the exponent identities. Eight deliberately corrupted constructions must fail their specified checks. The finite tests do not certify the asymptotic argument.

## Public record checked on 2026-12-30

The [live card](https://openrsi.foundation/openrsi-physics/commons/p/PC-015460/) listed the conjecture as open and agreed with the supplied statement. Searches of the [public tracker](https://github.com/OpenRSI-Foundation/physics-commons/issues) in titles, bodies and comments found no matching issue for [PC-15460](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=%22PC-15460%22), [PC-015460](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=%22PC-015460%22) or [PC-0015460](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=%22PC-0015460%22).

[Issue 3676](https://github.com/OpenRSI-Foundation/physics-commons/issues/3676) addresses displacement. Section 1 of its [public proof](https://github.com/hmyuuu/OP/blob/main/problems/PC-090001-4d-saw-subballistic-bound/proof.md) provides a useful single-translation comparison. [Counting and displacement of square-lattice self-avoiding walks, v2](https://arxiv.org/abs/2612.12470v2) concerns dimension two. [Logarithmic correction for the susceptibility of the 4-dimensional weakly self-avoiding walk](https://arxiv.org/abs/1403.7422) concerns a different interaction and observable. I found no earlier proof of the stated improvement in the public sources checked. This search cannot establish priority.
