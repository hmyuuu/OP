# PC-15458 · Square-lattice self-avoiding walks

**Partial Result** for [PC-015458](https://openrsi.foundation/openrsi-physics/commons/p/PC-015458/)

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## Result

For the rooted, ordered, strict square-lattice walks of the question, [the proof](proof.md) obtains the following bound at every length \(n\ge3\), with an absolute constant \(C\).

\[
0\le \log\frac{c_n}{\mu^n}
 \le C(\log n)^{5/2}(1+\log\log n)^2
 =o((\log n)^3).
\]

The stronger statement in §1 bounds the logarithm of the sum of critical weights over **all lengths** at bounded horizontal span. Section 11 also gives a uniform estimate for a truncated bridge law and an upper bound of order \((\log n)^{7/2}(1+\log\log n)^2\) on \(-\log(b_n/\mu^n)\) for the bridge counts.

**Open boundary.** A polynomial upper bound for \(c_n/\mu^n\) remains open here. The question asks whether \(\log(c_n/\mu^n)-(11/32)\log n\) converges to a finite real number. The work neither proves nor refutes that limit. It gives no value for the amplitude and assumes no scaling limit.

## Comparison and method

[Counting and displacement, v2](https://arxiv.org/abs/2612.12470v2) gives an \(\exp(C\sqrt{\log n})\) bound on the logarithm. The sharper comparison for this work is Lemma 3.1 of [Growth of the renewal function for square-lattice bridges, v2](https://zenodo.org/records/25478353), which gives the fifth power of the logarithm for bounded span. That preprint is linked from the [ratio-limit manuscript](https://zenodo.org/records/25477912). Sections 2–5 give proofs of the preparatory estimates, including the planar matching argument. No unverified ratio or renewal growth assertion enters the main theorem.

The new step in §§6–10 is to classify a turn between consecutive branches by how much bridge renewal mass occurs below its shorter height. When that mass is small, one independent bridge height approximates the longer arm and the shorter arm can be omitted within a controlled error. The proof bounds the probability of close pairs that could obscure the strict order. It combines two ways to select independent branch heights and sums the better bound over scales using a telescoping renewal estimate. This is a proposed research advance over the cited estimates. It has not been independently refereed, and the literature check cannot establish priority.

## Reproduction

Run in this directory with Python 3.

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py | cmp - verification_output.txt
```

The [verifier](verify_all.py) uses only the Python standard library, integer arithmetic and exact fractions. It is single-threaded and reads no data files or network resources. The second command compares fresh stdout with the [saved output](verification_output.txt). A successful comparison is silent.

| Checks | Scope |
| --- | --- |
| Walks and bridges | Exhaustive rooted walks through length 10, first-minimum splitting, decreasing heights, unique cuts and piece polynomials |
| Planar matching | Two-reflection cases, greedy matching, fixed-prefix recovery, both reading conventions and secondary renewal windows |
| Renewal and marking | Exact finite height laws, interval masses, stopping polynomials, sampled middle blocks and scale products |
| Order and independence | All 21,845 assignments through eight branches, 96,972 finite arrays and 25,250 mixed-exponent checks |
| Negative controls | Nine deliberate changes must fail their specified checks, including reuse of a shared block and discarding overshoots |

These tests check finite examples and algebraic identities. The infinite bounds depend on the mathematical proof. The verifier does not estimate an exponent by fitting counts.

## Public status check

On 2026-12-30 the live card was open. Searches of [the public tracker](https://github.com/OpenRSI-Foundation/physics-commons/issues) in titles, bodies and comments returned no matches under the three strings `PC-15458`, `PC-015458` and `PC-0015458`. The related [proposal #5711](https://github.com/OpenRSI-Foundation/physics-commons/issues/5711) and [submission #10364](https://github.com/OpenRSI-Foundation/physics-commons/issues/10364) concern PC-90722, the logarithmic avoidance exponent. The latter gives a sparse sampling criterion. Searches were read-only. No submission was posted.
