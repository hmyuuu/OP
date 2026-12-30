# PC-14519 · Degree information and the greedy barrier

**Partial Result** for [Physics Commons PC-014519](https://openrsi.foundation/openrsi-physics/commons/p/PC-014519/).

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## What is proved

For a labelled graph drawn from $G(n,d/n)$, set $L=n\log(d)/d$. Fix an improvement $\varepsilon>0$ and take $d$ sufficiently large and fixed, then $n$ large. All three results allow the algorithm to know every vertex degree, see all neighbor lists for atypical degrees, and inspect a further small constant times $L$ whole neighbor lists adaptively. The exact cutoffs appear in [the proof](proof.md#1-results).

**The main bound is $C\exp(-cn/q)$** for finding an independent set of size at least $(1+\varepsilon)L$ when the positive membership decisions have total certificate cost at most $nq$. The constants depend only on $d,\varepsilon$. A certificate for a positive bit can consist of neighbor lists that force that answer on the other successful inputs with the same common transcript. The proof allows fractional certificates and a small number of prediction errors.

For example, suppose each vertex has its own procedure that can inspect $\sqrt n$ additional neighbor lists at arbitrary labels. The procedures can share randomness and the common transcript. The chance of success is at most $C\exp(-c\sqrt n)$, even if each procedure has unlimited computation. Selecting the best result from any polynomial number of such attempts still gives vanishing success.

Two further results concern scores computed after the common observations.

| Predictions | Bound or regime |
| --- | --- |
| Sums of functions of at most $D$ rows per term, with unit margin and bounded mean squared score | Success is $O((D/n)\log(en/D))$ for $D=o(n)$. A uniform bound on the squared norm also gives an exponential bound in $n/(1+D^2)$. |
| Signs of such sums, with arbitrary coefficients and no margin | Success vanishes for $D=o(\log\log n)$. |
| A linear classifier of $p$ such features, with weights chosen using the entire input | Even existence of a successful fit has vanishing probability for $pD=o(\log\log n)$. An external sensitivity estimate extends this to $pD=o(\sqrt{\log n/\log\log n})$. |

**Open boundary.** A polynomial-time algorithm can read the graph once and compute unrestricted shared state. Neither the certificate budget nor the score restrictions follow from polynomial time. The card's unrestricted existence question remains open.

## Why condition on degrees

Resampling independent edges can change a global statistic available to every coordinate, such as the parity of the edge count. The proof freezes the degrees and exposed rows, then runs a reversible walk that switches the endpoints of disjoint pairs of slots. Two estimates in §3 show that a successful algorithm must change many membership decisions even in a short block of switches. The rest of the argument bounds how often the restricted computations can do that. The classifier proof in §7 reduces the choice of arbitrary real weights to a short list of polynomial score formulas using a random sample of vertices.

The sequential overlap argument builds on [arXiv:2010.06563, Proposition 2.3](https://arxiv.org/abs/2010.06563). Vanishing success for the earlier product-input low-degree model was already proved in [arXiv:2501.06427v2, Corollary 3.16](https://arxiv.org/abs/2501.06427v2). The proposed advances concern conditional input classes, the exponential one-sided certificate bound, and the fitted classifier extension. The main proofs are self-contained. Only the stronger optional sensitivity rates use [arXiv:1210.1283, Theorem 2](https://arxiv.org/pdf/1210.1283).

## Reproduce the finite checks

Use Python 3.10 or newer from this directory.

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py | cmp - verification_output.txt
```

[verify_all.py](verify_all.py) runs single-threaded using only the standard library, integers and rational arithmetic. It uses no network, external data, random draws or input files. The second command compares its stdout with [verification_output.txt](verification_output.txt) byte for byte. A successful comparison is silent.

| Check groups | Connection to [proof.md](proof.md) |
| --- | --- |
| 1–3 | Scalar bounds, adaptive transcript replay, pairing counts and the exact birth and death probabilities |
| 4–6 | Repeated edges in the overlap estimate, prefix truncation, conditional resampling and the even path inequality |
| 7–8 | Safety of orientation subcubes, affected rows and transfer of fractional certificates |
| 9–11 | Sign influence identities, conditional means, finite differences of the refresh polynomial and signed-basis reconstruction |

Eleven deliberate mutations must fail their designated checks. A surviving mutation or a failure for the wrong reason stops the program. These finite checks test proof ingredients. The asymptotic estimates and quantifiers require the mathematical argument in [proof.md](proof.md).

## Public status check

On 2026-12-30 the [live card](https://openrsi.foundation/openrsi-physics/commons/p/PC-014519/) displayed open status. Read-only searches of the public tracker for [PC-14519](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=%22PC-14519%22), [PC-014519](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=%22PC-014519%22), [PC-0014519](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=%22PC-0014519%22) and the distinctive title phrase returned no matches. The literature and tracker checks cannot certify priority. This is a proposed partial result awaiting independent mathematical review. No submission was posted.
