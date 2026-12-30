# PC-14517 · Partial Result

**A sharp sensitivity barrier for independent sets in linear regular hypergraphs**

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

[Live problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-014517/) · [Proof](proof.md) · [Exact verifier](verify_all.py) · [Recorded stdout](verification_output.txt)

## Result in brief

A method that reliably beats the current constant must be very sensitive to a small change in the input. Even when just two incidences are exchanged, it must change a linear number of output vertices on average. The bound allows randomized algorithms and the best possible coupling of their output distributions separately for every pair of inputs.

Fix $r\ge2$, $\epsilon>0$ and sufficiently large **fixed** $d$. Take $n$ large with $(r+1)\mid nd$. Sample uniformly from labelled linear $d$-regular $(r+1)$-uniform hypergraphs. Write $\rho=(\log d/(rd))^{1/r}$ and let $p$ be the probability of returning an independent set of size at least $(1+\epsilon)\rho n$. The input walk holds with probability one half. Otherwise it exchanges two uniformly sampled incidence endpoints, retaining the old input if the exchange violates the promise. For the expected optimal Hamming coupling cost $S$ of this step, the main bound is

$$
p\le C S/n+e^{-cn}.
$$

The constants depend on $r,d,\epsilon$. Three consequences give explicit limits on familiar algorithm classes.

| Model | Consequence above the target |
| --- | --- |
| Radius-$t$ local or message-passing algorithms, one hyperedge per hop | Success at most $\exp(-c n/[r(d-1)]^t)$ when $[r(d-1)]^t=o(n)$ |
| Degree-$D$ polynomial scores with $\mathbb E\lVert F\rVert_2^2\le \xi n$ on the promise, under the rounding conditions in Theorem 2 | Success at most $C\xi D/n+e^{-cn}$ |
| Polynomial-size unbounded fan-in AND/OR circuits with negated literals | Constant success requires depth at least $(1-o(1))\log n/\log\log n$ |

For the first two models, a fixed-radius truncation of random greedy attains $(1-\epsilon)\rho n$ with probability tending to one. The proof supplies the construction and a Boolean polynomial representation for fixed parameters.

**Exact open boundary.** No general polynomial-time algorithm exceeding the constant is constructed, and no impossibility for unrestricted polynomial time is established. Global algorithms may have linear sensitivity. The proof gives no extremal family with independence number asymptotic to the benchmark. The card remains unresolved.

## What the proof adds

The [Bernoulli hypergraph obstruction](https://arxiv.org/pdf/2404.03842) and the [strong hardness method for reversible walks](https://arxiv.org/pdf/2501.06427) motivate the approach. The main technical issue is that the degree and linearity constraints couple all the edges. The proposed advances are as follows.

1. A bound on tuples of independent sets from the regular switch walk holds uniformly over the times between observations. It controls repeated and partially shared blocks of slots.
2. Looking at successive returns to successful states gives a bound linear in the mean squared change per ordinary step. It permits rare successes and long runs of failures.
3. Disjoint switches whose every subset is legal give Boolean cubes entirely inside the promise. They transfer bounds for polynomials and circuits without any norm control on invalid inputs.

The proof includes the probabilistic and combinatorial arguments it uses. No computational hardness assumption is made. Literature links and the order of limits appear in [§1](proof.md#1-statement). The novelty assessment is based on a targeted public search and is subject to independent review.

## Reproduction

Run from this directory with Python 3.9 or newer.

~~~sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py | cmp - verification_output.txt
~~~

The second command is silent on a byte match. The verifier uses integer and rational arithmetic, no random draws, no third-party packages, no data files, no network and no parallelism. It runs ten suites and requires fourteen deliberately incorrect mutations to fail at their designated checks. An unexpected error or a surviving mutation fails the run.

The checks enumerate small configurations, valid switch families, permutation couplings, block overlaps, return probabilities, restriction encodings and greedy priority orders. They also certify strict inequalities in the limiting exponents at illustrative parameters, using bounds on $\log 2$ and keeping an enormous degree symbolic. They do not constitute a machine proof of the asymptotic theorems.

## Public status check

On 2026-12-30 the [live card](https://openrsi.foundation/openrsi-physics/commons/p/PC-014517/) displayed open status. Read-only searches of the public Physics Commons tracker returned no matching issues under [PC-14517](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=%22PC-14517%22), [PC-014517](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=%22PC-014517%22), or [PC-0014517](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=%22PC-0014517%22). Search coverage can change. Nothing was posted.
