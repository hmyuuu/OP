# PC-12200 · Would a quantum polynomial-time algorithm for SAT collapse the classical polynomial hierarchy?

**Partial Result**

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## Result

For every fixed $k\ge 1$, [Theorem 1](proof.md) constructs a recursive Boolean oracle $O$ with all three properties below. Write $S_j=\Sigma_j^{\mathrm P,O}$.

* Every language in $S_k$ has a bounded-error quantum polynomial-time algorithm with oracle $O$.
* For **every** $j\ge k$, some language in $S_{j+1}$ escapes all such algorithms even when they may also query any one language in $S_j$.
* A unary language in $\mathrm{BQP}^O$ lies outside $\mathrm{PH}^O$.

At $k=1$ a quantum computer can solve every relativized NP problem in polynomial time, yet it misses a second-level problem and the classical hierarchy stays infinite. This strengthens the known obstruction to relativizing proofs of collapse. **The ordinary implication remains unresolved.**

The bounded-error argument uses established Forrelation indistinguishability. A separate strengthening using [an exact Forrelation preprint, Theorem 2.3(ii)](https://arxiv.org/html/2611.12746v1) gives exact three-query algorithms for the first and third claims. The second claim continues to exclude bounded-error algorithms.

## Proof guide

A challenge has a central input and many alternatives with the opposite answer. For the quantum lower bound, every possible query must change on only a small fraction of alternatives. A single alternative may change many oracle rows and trigger later changes.

1. **Lemma 2** handles overlapping replacements, even with a different Boolean test for each alternative. Subsampling keeps each row in few selected replacements. Swapping pairs according to small parities then reduces the question to ordinary circuit sensitivity.
2. **Lemma 3** propagates the bound layer by layer. It estimates joint events so that earlier success never has to be conditioned upon.
3. **Lemma 4** uses a single randomized circuit to detect any excessive change count. This transfers the joint guarantee to quantum-readable encodings.
4. **Section 6** builds the oracle, applies the quantum query bound and makes the construction recursive by finite search.

## Scope and prior work

The [Physics Commons problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-012200/) asks about ordinary decision classes. An oracle counterexample rules out a proof that would work unchanged for every oracle.

The suggested first step on the card is already [Theorem 9 of *The Acrobatics of BQP*](https://drops.dagstuhl.de/storage/00lipics/lipics-vol234-ccc2022/LIPIcs.CCC.2022.20/LIPIcs.CCC.2022.20.pdf#page=9). Its oracle has $\mathrm{BQP}=\mathrm{P}^{\#\mathrm{P}}$ and infinite $\mathrm{PH}$. Theorem 8 in the same paper separates $\Sigma_{k+1}^{\mathrm P}$ from $\mathrm{BQP}^{\Sigma_k^{\mathrm P}}$ relative to a random oracle. It supplies no inclusion of $\Sigma_k^{\mathrm P}$ in $\mathrm{BQP}$ there.

[Conjecture 5](https://drops.dagstuhl.de/storage/00lipics/lipics-vol234-ccc2022/LIPIcs.CCC.2022.20/LIPIcs.CCC.2022.20.pdf#page=6) asks for both $\Sigma_k^{\mathrm P}\subseteq\mathrm{BQP}$ and $\Sigma_{k+1}^{\mathrm P}\nsubseteq\mathrm{BQP}$ relative to the same oracle, which may depend on $k$. The [full version, §6.2](https://arxiv.org/pdf/2111.10409#page=60) sketches a construction and identifies the obstacle of simultaneous changes to many rows. [*Quantum-Computable One-Way Functions without One-Way Functions*, Lemma 3](https://arxiv.org/pdf/2411.02554#page=5) treats resampling one uniformly selected row in an array of independent rows with a common arbitrary law. Its [discussion immediately before §2](https://arxiv.org/pdf/2411.02554#page=9) explicitly connects that step to the conjecture.

## Public record

On 2026-12-30 the [live card](https://openrsi.foundation/openrsi-physics/commons/p/PC-012200/) showed open status, a last check on 2026-12-05, and no listed solutions. Searches of open and closed issues returned no matches for [PC-12200](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=is%3Aissue%20%22PC-12200%22), [PC-012200](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=is%3Aissue%20%22PC-012200%22), or [PC-0012200](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=is%3Aissue%20%22PC-0012200%22). [Issue 12200](https://github.com/OpenRSI-Foundation/physics-commons/issues/12200) concerns PC-91008. These search results are a dated check and cannot establish priority.

## Offline verification

Run from the directory containing the four files with Python 3.9 or later.

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py
```

[`verify_all.py`](verify_all.py) is a standalone, deterministic, single-process program. It uses integer and rational arithmetic, reads no inputs and makes no network requests. [`verification_output.txt`](verification_output.txt) is its exact standard output. To check reproducibility in a shell with pipeline failure reporting, run

```sh
set -o pipefail
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py | cmp - verification_output.txt
```

The 12 groups cover finite projections and decision paths, all three-mask families on three rows, aggregate witnesses, probability bounds, a two-layer recursion, sampling and product hybrids, length scheduling, exact Walsh rows, coherent queries and scaling examples. Each of 10 negative controls changes one computation and must fail at its designated invariant. The driver exits with an error if any mutation passes or fails unexpectedly.

These are reproducibility checks for finite steps. The asymptotic proof and its external dependencies require mathematical review. No priority or peer-review claim is implied.
