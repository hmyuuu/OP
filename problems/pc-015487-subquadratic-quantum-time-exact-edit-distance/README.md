# Exact edit distance near its maximum

**Partial Result for [PC-15487 / PC-015487](https://openrsi.foundation/openrsi-physics/commons/p/PC-015487/)**

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

**The worst-case quantum time question remains open.** This paper gives an exact algorithm for a large-distance regime and shows how a faster maximum-distance test could settle the general problem. The results use the character oracle, count elementary gates and classical RAM operations, and require no working QRAM.

## Main results

Let $n$ be the longer length, $k$ the unit-cost edit distance, and $d=n-k$. For equal lengths let $b$ count occurrences outside a chosen pair of letters, summed across both inputs.

| Setting | Result | Location in [proof.md](proof.md) |
|---|---|---|
| Binary, any lengths | Exact bounded-error quantum time $\widetilde O(\sqrt{n(1+d)}+d^2)$ without knowing $d$ | Theorem 2 |
| Equal lengths, any fixed alphabet | The same algorithmic bound with $d+b$ in place of $d$ | Theorem 2 |
| Ternary, $b\le B$, distance promised to be $n$ or $n-1$ | Quantum query complexity $\widetilde\Theta(\sqrt{n(1+B)})$ for $0\le B\le 2n$ | Theorem 3 |
| Exact distance over $q$ letters | Reduces to testing maximum distance over $q+1$ letters with linear growth in length and polylogarithmic time overhead | Theorem 6 and Corollary 7 |
| Ternary two-value promise | A truly subquadratic randomized classical algorithm would refute the randomized Orthogonal Vectors hypothesis | Theorem 8 |

For example, binary inputs with $k\ge n-n^{2/3}$ take $\widetilde O(n^{4/3})$ time. The small-distance algorithm in [SODA 2024, Theorem 1.1](https://arxiv.org/pdf/2311.01793) has a quadratic term in $k$. The proof here uses the fact that few matches on two neighboring diagonals force few runs. The distinction between two and three letters matters even at the last unit of distance.

## Why the reduction matters

For two length-$m$ inputs $a,b$ and an integer $0\le K\le m$, the construction gives length-$N$ strings $X,Y$ with $N=841m$ and

$$
N-\operatorname{ed}(X,Y)=\max(0,m-\operatorname{ed}(a,b)-K).
$$

A maximum-distance test therefore answers a threshold question about arbitrary input strings. Binary search recovers the exact value. No letter of $X$ matches a letter of $Y$ within $N/100$ positions of the same index. The proof accounts for alignments that use only part of a marker block or match markers in the opposite direction.

This time reduction needs correctness for every distance on its constructed inputs. The promise of just two possible distances in Theorems 3 and 8 is narrower. Theorem 3 bounds quantum queries, and Theorem 8 is conditional and classical. Neither gives a quadratic quantum time lower bound.

## Reproduce the checks

Run in the directory containing the files with Python 3 and the standard library.

~~~sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py
~~~

To compare a fresh run with the saved stdout, use

~~~sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py | cmp - verification_output.txt
~~~

The [verifier](verify_all.py) uses integers and exact rational numbers, with no network, subprocesses, threads or random samples. The [recorded output](verification_output.txt) ends in `PASS`. Nine deliberately false variants must each be rejected. A surviving variant or a failed positive check raises an error.

The suite compares a scalar edit recurrence with bit-vector distance on 21,806 small pairs. It separately enumerates match chains, checks the binary run bounds, evaluates search probabilities, tests both padding identities, and checks the sparse ternary construction. It exhausts all thresholds for binary sources through length four and three-letter sources through length two, including the empty diagonal band. Eight expanded instances also use the scalar recurrence. Other checks cover partial anchor costs, a composed threshold search and the isolated-column argument. These finite tests supplement the proofs. They do not establish asymptotic complexity or verify the cited subroutines in full.

## Sources and scope

[Research notes](research.md) record the live card, repository searches under all three requested spellings and primary sources for the surrounding bounds. The proposed contributions are the deficit analysis, the query tradeoff and the reductions. The run-length distance algorithm and the alignment theorem used for the classical consequence are prior results cited where they enter [the proof](proof.md). No priority claim follows from the search alone.

