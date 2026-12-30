# PC-14518 · A one-switch obstruction for random regular hypergraphs

**Partial Result** · [Physics Commons card PC-014518](https://openrsi.foundation/openrsi-physics/commons/p/PC-014518/) · Expert review requested

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## Result

Fix $r\ge2$, $\varepsilon\in(0,1)$, and sufficiently large fixed $d$. Let $H$ be uniform among simple $(r+1)$-uniform $d$-regular hypergraphs on $n$ labelled vertices, with $n$ tending to infinity through admissible orders. Put $g=(\log d/(rd))^{1/r}$.

**Any algorithm that reaches $(1+\varepsilon)gn$ with probability bounded away from zero must change a linear number of output memberships in expectation under one random incidence switch.** This holds even under an optimal coupling of the two output distributions. A switch exchanges two independently uniform incidence ends, rejecting invalid moves. The conclusion concerns the distribution of the whole set. The bound permits a small linear number of edits to the tentative answer.

[The proof](proof.md) gives the following upper bounds on success probability. Positive constants $c,C$ may depend on $r,d,\varepsilon$. Independent randomness is allowed.

| Algorithm class | Upper bound |
| --- | --- |
| Degree-$D$ real edge polynomials with expected squared norm at most $\Gamma n$, using the usual low-degree rounding with at most $\varepsilon gn/128$ errors | $C\Gamma D/n+C e^{-cn}$ |
| Degree-$D$ scores in $[0,1]$ on every allowed input, including exact Boolean outputs | Also $C\exp(-cn/(1+D^2))$ |
| Signs of degree-$D$ polynomials with unrestricted coefficients and no margin | $CD/\sqrt n+C e^{-cn}$, using one external theorem |
| Radius-$R$ neighborhood rules, with vertex identities | $C\exp(-cn/(dr)^R)$ |
| Each membership uses at most $t$ adaptive incident-list queries and $b_0$ shared bits of input-dependent advice | $C\,2^{b_0}\exp(-cn/(1+t))$ |

Thus normalized scores of degree $o(n)$ have vanishing success probability. A bounded-radius truncation of priority greedy reaches $(1-\varepsilon)gn$ with high probability and has bounded-degree Boolean membership polynomials for fixed $r,d,\varepsilon$. The leading constant is sharp in these restricted classes. The proofs also cover the additional condition of linearity and the graph case $r=1$.

**Open boundary.** The [original question](https://arxiv.org/pdf/2611.20167#page=156) concerns unrestricted polynomial time. A polynomial-time algorithm can be sensitive to a single switch and can inspect the entire input. We neither construct an algorithm above the greedy scale nor rule out all polynomial-time algorithms. Constants here are for fixed $d$ and give no uniform guarantee for growing $d$.

## What changes in the regular model

The [independent-edge hypergraph result](https://arxiv.org/pdf/2404.03842) motivates the use of several large independent sets with prescribed numbers of fresh vertices. In the regular ensemble the edge indicators are dependent. The proof uses three steps.

1. Count forbidden tuples uniformly over deterministic rearrangements of a single random stub assignment. Exact type counts enforce regularity. Repeated blocks at different times are handled by mutually exclusive events.
2. Couple the permutation walk to within a small linear number of mismatched slots of a uniform configuration in linear time. A reversible transition argument turns the path obstruction into a bound on the success probability, including for rare successes.
3. Partition simultaneous switches into groups with disjoint vertex supports. The valid orientations within each group form a Boolean cube. The polynomial estimates use only values on the promised simple inputs.

The only specialized external theorem used in the proofs is [Average sensitivity of polynomial threshold functions, Theorem 1](https://github.com/openai/math/blob/main/preprints/Average-Sensitivity-of-Polynomial-Threshold-Functions-September-25-2026/main.pdf), for the unrestricted-sign row. The core switch theorem, the normalized and bounded polynomial bounds, adaptive access, and the matching local construction are proved independently of it.

## Reproduction

Run in this directory with Python 3.

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py | cmp - verification_output.txt
```

[verify_all.py](verify_all.py) uses integer and rational arithmetic, the Python standard library and one thread. It needs no data files or network access. [verification_output.txt](verification_output.txt) is the captured standard output. A successful comparison prints nothing.

The diagnostics include small configuration counts, the midpoint inequality, exact slot-type conditioning, overlapping flag probabilities, coupling drift, valid switch orientations, Boolean Fourier normalization, trimming, and the full switch matrices on the six-vertex 2-regular triple systems. They also exercise adaptive queries and the priority recursion. Eight negative controls deliberately break the tuple length, count conditioning, fresh-label rule, coupling, conflict coloring, Fourier factor, trimming order and reversibility. Each must fail at its designated check. These are finite diagnostics. The asymptotic argument and its novelty require expert review.

## Public-source check

On 2026-12-30 the live card matched the supplied problem and displayed open status. Searches of the [public tracker](https://github.com/OpenRSI-Foundation/physics-commons/issues) across issue states, titles, bodies and comments for `PC-14518`, `PC-014518`, `PC-0014518` and the phrase “Polynomial-time independent sets above the greedy scale” returned no matching issue. No equivalent result was identified in the literature checked. These searches cannot establish priority. Nothing was submitted or posted.
